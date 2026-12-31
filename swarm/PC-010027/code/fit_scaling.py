"""
PC-010027 Scaling, Isotropy Diagnostics, Crossover Re_cr(St),
Cross-Dataset Comparison & Figure Generator.

Reads:
  - data/dns_analysis_all11.json (or specified --dns-json)
  - data/ibc16_fig22b_digitized.csv & ibc16_fig22b_curves.csv
  - data/bec06_R185_digitized.csv

Computes:
  1. Gradient-tensor isotropy diagnostic I_diag = 5 * sum_i <A_ii_hat^2>
     (exact continuum HIT target = 1.000; strictly isotropic criterion |I_diag - 1| <= 0.05).
  2. Low-Re_lambda effective scaling exponent delta in
     alpha_weak/St^2 = E_phi_hat(0)/|lam3_hat| ~ Re_lambda^delta
     on strictly isotropic runs (Re_lambda = 30.8..78.0, both individual 7 runs and
     5 unique-viscosity pooled levels), plus explicit sensitivity comparisons showing
     how including forcing-anisotropic runs (Re14_N64, Re20_N64, Re25_N64) inflates delta
     via artificial T_phi_hat growth.
  3. Crossover Re_cr(St) where relative excess (alpha_weak - alpha_Lyap)/alpha_Lyap
     crosses 0.20, 0.35, 0.45, compared directly against Falkovich & Pumir (2004)
     (~4% at Re_lambda=21, 45% at Re_lambda=47 for St~0.1).
  4. Cross-dataset comparison across Re_lambda = 9.7 -> 597 combining present DNS,
     Bec06 (R_lam=185), IBC16 (R_lam=88..597 total-RDF c_1), and Codispoti25 (R_lam=418),
     explicitly quantifying the tracer Lyapunov mismatch vs Bec06 (no non-monotonicity claim)
     and documenting C_KY < c_1 < 2*C_KY.
  5. Three publication-grade figures saved in figs/.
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
            'p_ols': float(lr.pvalue),
        }
    else:
        return {
            'C': float(np.exp(lr.intercept)),
            'delta': float(lr.slope),
            'delta_ols_se': float(lr.stderr),
            'delta_ols_ci95': [float(lr.slope - tcrit * lr.stderr), float(lr.slope + tcrit * lr.stderr)],
            'r2_ols': float(lr.rvalue ** 2),
            'p_ols': float(lr.pvalue),
        }


def compute_i_diag(run_entry):
    """I_diag = 5 * sum_{i=1}^3 <A_ii_hat^2>; exact continuum HIT target = 1.000."""
    return float(5.0 * sum(run_entry['fluid']['A_ii_sq_hat']))


def inv_var_pool(vals, ses):
    vals = np.asarray(vals, dtype=float)
    ses = np.asarray(ses, dtype=float)
    w = 1.0 / np.maximum(ses, 1e-12) ** 2
    mean = float(np.sum(w * vals) / np.sum(w))
    se = float(1.0 / np.sqrt(np.sum(w)))
    return mean, se


def fit_from_arrays(Re, wc, wc_se, E0, E0_se, phi2, Tphi, l3, s4, w4, s2w2, labels):
    return {
        'runs': labels,
        'Re_lambda': [float(v) for v in Re],
        'alpha_weak_over_St2': wls_powerlaw(Re, wc, wc_se),
        'E_phi_hat': wls_powerlaw(Re, E0, E0_se),
        'phi2_hat': wls_powerlaw(Re, phi2),
        'T_phi_hat': wls_powerlaw(Re, Tphi),
        'abs_lam3_hat': wls_powerlaw(Re, l3),
        's4_hat': wls_powerlaw(Re, s4),
        'w4_hat': wls_powerlaw(Re, w4),
        's2w2_hat': wls_powerlaw(Re, s2w2),
    }


def main():
    script_dir = os.path.dirname(os.path.abspath(__file__))
    default_data = os.path.normpath(os.path.join(script_dir, '..', 'data'))
    default_figs = os.path.normpath(os.path.join(script_dir, '..', 'figs'))

    parser = argparse.ArgumentParser()
    parser.add_argument('--dns-json', default=os.path.join(default_data, 'dns_analysis_all11.json'))
    parser.add_argument('--data-dir', default=default_data)
    parser.add_argument('--out-json', default=os.path.join(default_data, 'scaling_summary_all11.json'))
    parser.add_argument('--fig-dir', default=default_figs)
    args = parser.parse_args()

    os.makedirs(args.fig_dir, exist_ok=True)
    dns = json.load(open(args.dns_json))

    # Isotropy summary for every run
    all_sorted = sorted(dns.keys(), key=lambda k: dns[k]['meta_summary']['Re_lambda'])
    isotropy_table = {}
    strictly_iso = []
    for k in all_sorted:
        idiag = compute_i_diag(dns[k])
        is_iso = abs(idiag - 1.0) <= 0.05
        isotropy_table[k] = {
            'Re_lambda': dns[k]['meta_summary']['Re_lambda'],
            'nu': dns[k]['meta_summary']['nu'],
            'N': dns[k]['meta_summary']['N'],
            'I_diag': round(idiag, 4),
            'strictly_isotropic_5pct': is_iso,
        }
        if is_iso:
            strictly_iso.append(k)

    # Replicate runs (same nu as a primary run)
    replicate_runs = {'Re32_N96_conv', 'Re46_N96_s2', 'Re58_N128_s2'}
    primary_names = [k for k in all_sorted if k not in replicate_runs]

    def fit_subset(names):
        Re = [dns[k]['meta_summary']['Re_lambda'] for k in names]
        wc = [dns[k]['fluid']['weak_coeff_E0_over_lam3'] for k in names]
        wc_se = [dns[k]['fluid']['weak_coeff_se'] for k in names]
        E0 = [dns[k]['fluid']['E_phi_hat_raw'] for k in names]
        E0_se = [dns[k]['fluid']['E_phi_hat_se'] for k in names]
        phi2 = [dns[k]['fluid']['phi2_hat_mean'] for k in names]
        Tphi = [dns[k]['fluid']['T_phi_hat'] for k in names]
        l3 = [dns[k]['fluid']['abs_lam3_hat'] for k in names]
        s4 = [dns[k]['fluid']['s4_hat_mean'] for k in names]
        w4 = [dns[k]['fluid']['w4_hat_mean'] for k in names]
        s2w2 = [dns[k]['fluid']['s2w2_hat_mean'] for k in names]
        return fit_from_arrays(Re, wc, wc_se, E0, E0_se, phi2, Tphi, l3, s4, w4, s2w2, names)

    # Pool strictly isotropic runs by unique viscosity nu (so no nu level is double-counted)
    by_nu = {}
    for k in strictly_iso:
        nu_key = round(dns[k]['meta_summary']['nu'], 6)
        by_nu.setdefault(nu_key, []).append(k)
    nu_levels = sorted(by_nu.keys(), reverse=True)  # increasing Re_lambda
    p_Re, p_wc, p_wc_se, p_E0, p_E0_se = [], [], [], [], []
    p_phi2, p_Tphi, p_l3, p_s4, p_w4, p_s2w2, p_labels = [], [], [], [], [], [], []
    pooled_summary = {}
    for nu_k in nu_levels:
        grp = by_nu[nu_k]
        Re_g = float(np.mean([dns[k]['meta_summary']['Re_lambda'] for k in grp]))
        wc_g, wc_se_g = inv_var_pool(
            [dns[k]['fluid']['weak_coeff_E0_over_lam3'] for k in grp],
            [dns[k]['fluid']['weak_coeff_se'] for k in grp],
        )
        E0_g, E0_se_g = inv_var_pool(
            [dns[k]['fluid']['E_phi_hat_raw'] for k in grp],
            [dns[k]['fluid']['E_phi_hat_se'] for k in grp],
        )
        phi2_g = float(np.mean([dns[k]['fluid']['phi2_hat_mean'] for k in grp]))
        Tphi_g = float(np.mean([dns[k]['fluid']['T_phi_hat'] for k in grp]))
        l3_g = float(np.mean([dns[k]['fluid']['abs_lam3_hat'] for k in grp]))
        s4_g = float(np.mean([dns[k]['fluid']['s4_hat_mean'] for k in grp]))
        w4_g = float(np.mean([dns[k]['fluid']['w4_hat_mean'] for k in grp]))
        s2w2_g = float(np.mean([dns[k]['fluid']['s2w2_hat_mean'] for k in grp]))
        lbl = '+'.join(grp)
        p_Re.append(Re_g); p_wc.append(wc_g); p_wc_se.append(wc_se_g)
        p_E0.append(E0_g); p_E0_se.append(E0_se_g)
        p_phi2.append(phi2_g); p_Tphi.append(Tphi_g); p_l3.append(l3_g)
        p_s4.append(s4_g); p_w4.append(w4_g); p_s2w2.append(s2w2_g)
        p_labels.append(lbl)
        pooled_summary[lbl] = {
            'runs': grp, 'nu': nu_k, 'Re_lambda_mean': Re_g,
            'E_phi_hat_pooled': E0_g, 'E_phi_hat_se_pooled': E0_se_g,
            'weak_coeff_pooled': wc_g, 'weak_coeff_se_pooled': wc_se_g,
            'phi2_hat_mean': phi2_g, 'T_phi_hat_mean': Tphi_g, 'abs_lam3_hat_mean': l3_g,
        }

    # Subsets: strictly isotropic primary fits first, then explicit anisotropic-inclusion sensitivity
    iso_n96_s1 = [k for k in strictly_iso if k not in ('Re32_N64', 'Re46_N96_s2', 'Re58_N128_s2')]
    iso_n64_s1 = [k for k in strictly_iso if k not in ('Re32_N96_conv', 'Re46_N96_s2', 'Re58_N128_s2')]
    incl_re25 = (['Re25_N64'] if 'Re25_N64' in dns else []) + strictly_iso
    incl_re20 = [k for k in all_sorted if k != 'Re14_N64']
    orig_round1_subset = [k for k in ['Re20_N64', 'Re32_N96_conv', 'Re46_N96', 'Re58_N128'] if k in dns]

    scaling = {
        'iso_all_strict': fit_subset(strictly_iso),
        'iso_pooled_by_nu': fit_from_arrays(p_Re, p_wc, p_wc_se, p_E0, p_E0_se, p_phi2, p_Tphi, p_l3, p_s4, p_w4, p_s2w2, p_labels),
        'iso_unique_N96at32_s1': fit_subset(iso_n96_s1),
        'iso_unique_N64at32_s1': fit_subset(iso_n64_s1),
        'sensitivity_incl_Re25_mild_aniso': fit_subset(incl_re25),
        'sensitivity_incl_Re20_aniso_all': fit_subset(incl_re20),
        'sensitivity_round1_4run_with_Re20': fit_subset(orig_round1_subset),
        'sensitivity_all_runs': fit_subset(all_sorted),
    }

    # Lag-cutoff sensitivity of isotropic delta across T_max = 5, 8, 10, 15, 20 tau_eta
    lag_cutoff_sens = {}
    for Tkey in ['T=5', 'T=8', 'T=10', 'T=15', 'T=20']:
        sub_k = [k for k in strictly_iso if Tkey in dns[k]['fluid']['E_phi_plateau']]
        if len(sub_k) >= 3:
            Re_s = [dns[k]['meta_summary']['Re_lambda'] for k in sub_k]
            val_s = [dns[k]['fluid']['E_phi_plateau'][Tkey] / dns[k]['fluid']['abs_lam3_hat'] for k in sub_k]
            fit_s = wls_powerlaw(Re_s, val_s)
            fit_s['n_runs'] = len(sub_k)
            fit_s['runs'] = sub_k
            lag_cutoff_sens[Tkey] = fit_s
    scaling['lag_cutoff_sensitivity_isotropic'] = lag_cutoff_sens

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

    # Crossover Re_cr(St) on primary runs excluding strongly anisotropic Re14_N64
    cross_runs = [k for k in primary_names if k != 'Re14_N64']
    st_keys = ['St=0.05', 'St=0.1', 'St=0.15', 'St=0.2', 'St=0.3']
    crossover = {}
    for thresh in [0.20, 0.35, 0.45]:
        pts = []
        for sk in st_keys:
            Re_l, dev_l, st_act_l = [], [], []
            for rn in cross_runs:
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

    # Global excess scaling fit on strictly isotropic runs (Re_lambda >= 30.8, St >= 0.10)
    def fit_global_dev(run_list, label):
        rows_X, rows_y = [], []
        for rn in run_list:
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
        return {
            'subset': label,
            'A': float(np.exp(beta[0])),
            'p_St': float(beta[1]),
            'q_Re': float(beta[2]),
            'r2_log': r2_dev,
            'implied_kappa_p_over_q': kappa_global,
            'n_points': len(y),
        }

    dev_scaling = {
        'isotropic_only_Re31_to_78': fit_global_dev(strictly_iso, 'strictly isotropic runs (Re >= 30.8, St >= 0.10)'),
        'all_Re15_to_78': fit_global_dev(incl_re20, 'all runs Re >= 15.1, St >= 0.10'),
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
        'note': 'Tracer Lyapunov exponents already differ by ~14-16% (13-18% across runs) due to different forcing/numerical setup; cross-dataset offsets vs Bec06 cannot be used to claim non-monotonicity in Re_lambda.',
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
        'all_runs_sorted': all_sorted,
        'primary_runs': primary_names,
        'strictly_isotropic_runs': strictly_iso,
        'isotropy_table': isotropy_table,
        'pooled_isotropic_levels': pooled_summary,
        'scaling_fits': scaling,
        'crossover_Re_cr': crossover,
        'global_deviation_scaling': dev_scaling,
        'cross_dataset_comparison': cross_comp,
    }
    with open(args.out_json, 'w') as f:
        json.dump(summary, f, indent=2)

    # --- Print concise summary ---
    print('=== ISOTROPY DIAGNOSTIC (I_diag = 5 * sum <A_ii_hat^2>, target = 1.000) ===')
    for k in all_sorted:
        t = isotropy_table[k]
        print(f'  {k:14s} N={t["N"]:3d} Re={t["Re_lambda"]:5.2f} I_diag={t["I_diag"]:.4f} iso={t["strictly_isotropic_5pct"]}')

    print('\n=== SCALING FITS (alpha_weak/St^2, E_phi, <phi^2>, T_phi) ===')
    for tag in ['iso_all_strict', 'iso_pooled_by_nu', 'iso_unique_N96at32_s1', 'iso_unique_N64at32_s1',
                'sensitivity_incl_Re25_mild_aniso', 'sensitivity_round1_4run_with_Re20']:
        sc = scaling[tag]
        dw = sc['alpha_weak_over_St2']
        de = sc['E_phi_hat']
        dp = sc['phi2_hat']
        dt = sc['T_phi_hat']
        print(f'[{tag}] ({len(sc["runs"])} pts, Re={min(sc["Re_lambda"]):.1f}..{max(sc["Re_lambda"]):.1f}):')
        print(f'  alpha_w/St^2: WLS={dw["delta"]:+.3f} (rawSE={dw["delta_se_wls"]:.3f}, chi2/dof={dw["chi2_red"]:.2f}, inflSE={dw["delta_se_wls_inflated"]:.3f}, boot95={np.round(dw["delta_ci95_boot"],3)}), OLS={dw["delta_ols"]:+.3f}+/-{dw["delta_ols_se"]:.3f} (95CI {np.round(dw["delta_ols_ci95"],3)})')
        print(f'  E_phi_hat   : WLS={de["delta"]:+.3f} (inflSE={de["delta_se_wls_inflated"]:.3f}), OLS={de["delta_ols"]:+.3f}+/-{de["delta_ols_se"]:.3f}')
        print(f'  <phi^2>     : OLS={dp["delta"]:+.3f}+/-{dp["delta_ols_se"]:.3f} (95CI {np.round(dp["delta_ols_ci95"],3)}, R2={dp["r2_ols"]:.3f})')
        print(f'  T_phi_hat   : OLS={dt["delta"]:+.3f}+/-{dt["delta_ols_se"]:.3f} (95CI {np.round(dt["delta_ols_ci95"],3)}, R2={dt["r2_ols"]:.3f})')
    print('Bridge E_phi -> IBC16 R_lam=597:', scaling['bridge_E_phi_to_IBC16_R597'])
    print('\n=== TRACER MISMATCH VS BEC06 ===')
    print(tracer_mismatch)
    print('\n=== GLOBAL DEVIATION FIT ===')
    print(json.dumps(dev_scaling, indent=2))
    print('\n=== CROSSOVER Re_cr(St) ===')
    for th, cv in crossover.items():
        print(th, [(p['St_nom'], p['mode'], round(p['Re_cr'], 1)) for p in cv['points']],
              'fit:', cv['powerlaw_fit'] and round(cv['powerlaw_fit']['kappa'], 3))

    # --- Generate 3 clean publication-grade figures ---
    plt.rcParams.update({'font.size': 10, 'axes.grid': True, 'grid.alpha': 0.25})
    Re_p = np.array([dns[rn]['meta_summary']['Re_lambda'] for rn in primary_names])

    # Fig 1: alpha_Lyap vs alpha_weak across Re_lambda, with FP04 benchmark points
    fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.6))
    for ax in axes:
        ax.axvspan(8.5, 29.0, color='#f0f0f0', alpha=0.75, zorder=0)
    axes[0].text(10.0, 7.0, 'Forcing-anisotropic\n($I_{\\mathrm{diag}}<0.95$)', fontsize=7.5, color='#555555', va='top')
    for sk, col, mk in [('St=0.05', '#1f77b4', 'o'), ('St=0.1', '#d62728', 's'), ('St=0.2', '#2ca02c', '^'), ('St=0.3', '#9467bd', 'D')]:
        a6 = np.array([dns[rn]['inertial'][sk]['alpha_full'] for rn in primary_names])
        se = np.array([dns[rn]['inertial'][sk]['alpha_se_combined'] for rn in primary_names])
        aw = np.array([dns[rn]['inertial'][sk]['alpha_weak_fluid'] for rn in primary_names])
        axes[0].errorbar(Re_p, a6, yerr=se, fmt=mk + '-', color=col, ms=5, capsize=3, label=f'{sk} ($\\alpha_{{\\mathrm{{Lyap}}}}$)')
        axes[0].plot(Re_p, aw, mk + '--', color=col, alpha=0.65, ms=4, label=f'{sk} ($\\alpha_{{\\mathrm{{weak}}}}$)')
    for rep in replicate_runs:
        if rep in dns:
            rr = dns[rep]
            for sk, col, mk in [('St=0.1', '#d62728', 's'), ('St=0.2', '#2ca02c', '^'), ('St=0.3', '#9467bd', 'D')]:
                axes[0].plot(rr['meta_summary']['Re_lambda'], rr['inertial'][sk]['alpha_full'], mk, mfc='none', mec=col, ms=7, mew=1.3)
    axes[0].set_xscale('log'); axes[0].set_yscale('log')
    axes[0].set_xlim(8.5, 90.0); axes[0].set_ylim(2e-3, 12.0)
    axes[0].set_xlabel(r'$Re_\lambda$'); axes[0].set_ylabel(r'Clustering exponent $\alpha$')
    axes[0].set_title(r'(a) $\alpha_{\mathrm{Lyap}}$ vs corrected Eq. (S32/SUr) $\alpha_{\mathrm{weak}}$')
    axes[0].legend(fontsize=6.6, ncol=2, loc='lower right', framealpha=0.92)

    for sk, col, mk in [('St=0.05', '#1f77b4', 'o'), ('St=0.1', '#d62728', 's'), ('St=0.15', '#ff7f0e', 'v'), ('St=0.2', '#2ca02c', '^'), ('St=0.3', '#9467bd', 'D')]:
        dv = np.array([dns[rn]['inertial'][sk]['rel_dev_weak_vs_lyap'] for rn in primary_names])
        axes[1].plot(Re_p, dv * 100, mk + '-', color=col, ms=5, label=sk)
    for rep in replicate_runs:
        if rep in dns:
            rr = dns[rep]
            for sk, col, mk in [('St=0.1', '#d62728', 's'), ('St=0.15', '#ff7f0e', 'v'), ('St=0.2', '#2ca02c', '^'), ('St=0.3', '#9467bd', 'D')]:
                axes[1].plot(rr['meta_summary']['Re_lambda'], rr['inertial'][sk]['rel_dev_weak_vs_lyap'] * 100,
                             mk, mfc='none', mec=col, ms=7, mew=1.3)
    # Plot Falkovich & Pumir (2004) prior benchmark points (as quoted in BFW23 SI)
    axes[1].plot([21.0, 47.0], [4.0, 45.0], '*', color='black', ms=11, mfc='gold', mec='k', mew=0.9, zorder=10,
                 label=r'FP04 prior ($St\approx 0.1$: 4% at 21, 45% at 47)')
    axes[1].axhline(45.0, color='k', ls=':', lw=0.9, alpha=0.6)
    axes[1].axhline(0.0, color='gray', lw=0.8)
    axes[1].set_xscale('log')
    axes[1].set_xlim(8.5, 90.0)
    axes[1].set_xlabel(r'$Re_\lambda$'); axes[1].set_ylabel(r'$(\alpha_{\mathrm{weak}}-\alpha_{\mathrm{Lyap}})/\alpha_{\mathrm{Lyap}}$ (%)')
    axes[1].set_title(r'(b) Low-$Re_\lambda$ check & extension of weak-formula breakdown')
    axes[1].legend(fontsize=7.3, loc='upper left', framealpha=0.92)
    fig.tight_layout()
    fig.savefig(os.path.join(args.fig_dir, 'fig1_crossover_weak_vs_lyap.png'), dpi=160)
    plt.close(fig)

    # Fig 2: Cross-dataset comparison across Re_lambda = 9.7..597 (explicitly NOT like-for-like)
    fig, ax = plt.subplots(figsize=(9.0, 5.2))
    for st_val, sk, col, mk in [(0.05, 'St=0.05', '#1f77b4', 'o'), (0.10, 'St=0.1', '#d62728', 's'),
                                (0.20, 'St=0.2', '#2ca02c', '^'), (0.30, 'St=0.3', '#9467bd', 'D')]:
        a6 = np.array([dns[rn]['inertial'][sk]['alpha_full'] for rn in primary_names])
        se = np.array([dns[rn]['inertial'][sk]['alpha_se_combined'] for rn in primary_names])
        ax.errorbar(Re_p, a6, yerr=se, fmt=mk + '-', color=col, ms=5.2, capsize=3, label=f'Present DNS $2C_{{KY}}$ ({sk})')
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
    for rep in replicate_runs:
        if rep in dns:
            rr = dns[rep]
            for st_val, sk, col, mk in [(0.10, 'St=0.1', '#d62728', 's'), (0.20, 'St=0.2', '#2ca02c', '^'), (0.30, 'St=0.3', '#9467bd', 'D')]:
                ax.plot(rr['meta_summary']['Re_lambda'], rr['inertial'][sk]['alpha_full'], mk, mfc='white', mec=col, ms=7.2, mew=1.3)
    ax.axvline(83.0, color='gray', ls=':', lw=0.9, alpha=0.6)
    ax.text(88.0, 0.92, 'Different simulations (not like-for-like):\n'
            f'Bec06 tracer $|\\hat\\lambda_3|$ is {tracer_mismatch["rel_diff_abs_lam3_pct"]:+.1f}% vs {top_run};\n'
            'IBC16 $c_1$ fits total RDF on $[0.75, 2.75]\\eta$',
            fontsize=7.3, va='top', bbox=dict(boxstyle='round,pad=0.3', fc='white', ec='gray', alpha=0.9))
    ax.set_xscale('log')
    ax.set_xlim(8.5, 800); ax.set_ylim(0, 0.98)
    ax.set_xlabel(r'$Re_\lambda$'); ax.set_ylabel(r'Exponent ($2C_{KY}$ or total-RDF $c_1=3-D_2$)')
    ax.set_title(r'Cross-dataset comparison: Present HIT DNS ($Re_\lambda \leq 78$), Bec06, IBC16 & Codispoti25')
    ax.legend(fontsize=7.0, ncol=2, loc='center left', bbox_to_anchor=(1.01, 0.5), frameon=True)
    fig.tight_layout()
    fig.savefig(os.path.join(args.fig_dir, 'fig2_synthesis_Re13_to_597.png'), dpi=160, bbox_inches='tight')
    plt.close(fig)

    # Fig 3: Scaling of E_phi_hat(0), <phi^2>, T_phi (highlighting isotropy boundary) + preferential sampling ratio
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.5))
    axes[0].axvspan(12.0, 29.0, color='#f0f0f0', alpha=0.8, zorder=0)
    axes[0].axvline(29.0, color='gray', ls=':', lw=0.9)
    axes[0].text(13.0, 10.5, 'Anisotropic\n($I_{\\mathrm{diag}}<0.95$)', fontsize=7.5, color='#555555', va='top')
    mask = np.array([rn != 'Re14_N64' for rn in primary_names])
    Re_c = Re_p[mask]
    E0_c = np.array([dns[rn]['fluid']['E_phi_hat_raw'] for rn in primary_names])[mask]
    E0_se_c = np.array([dns[rn]['fluid']['E_phi_hat_se'] for rn in primary_names])[mask]
    phi2_c = np.array([dns[rn]['fluid']['phi2_hat_mean'] for rn in primary_names])[mask]
    Tphi_c = np.array([dns[rn]['fluid']['T_phi_hat'] for rn in primary_names])[mask]
    axes[0].errorbar(Re_c, E0_c, yerr=E0_se_c, fmt='o-', color='#d62728', capsize=3, label=r'$\hat{E}_\phi(0)$ (primary DNS)')
    axes[0].plot(Re_c, phi2_c, 's-', color='#1f77b4', label=r'$\langle \hat{\phi}^2 \rangle$')
    axes[0].plot(Re_c, Tphi_c, '^-', color='#2ca02c', label=r'$\hat{T}_\phi$ (flat $\approx 4.0$ for $Re_\lambda \geq 31$)')
    first_rep = True
    for rep in sorted(replicate_runs):
        if rep in dns:
            rr = dns[rep]
            rval = rr['meta_summary']['Re_lambda']
            axes[0].errorbar(rval, rr['fluid']['E_phi_hat_raw'], yerr=rr['fluid']['E_phi_hat_se'],
                             fmt='o', mfc='none', mec='#d62728', ecolor='#d62728', capsize=2.5, ms=7.2, mew=1.3,
                             label=r'Replicate / grid-conv runs' if first_rep else None)
            axes[0].plot(rval, rr['fluid']['phi2_hat_mean'], 's', mfc='none', mec='#1f77b4', ms=7.2, mew=1.3)
            axes[0].plot(rval, rr['fluid']['T_phi_hat'], '^', mfc='none', mec='#2ca02c', ms=7.2, mew=1.3)
            first_rep = False
    axes[0].plot(597.0, ct2_597_E, '*', color='#d62728', ms=12, mec='k', label=r'IBC16 CT2-implied $\hat{E}_\phi(0)$ ($R_\lambda=597$)')
    rr_line = np.linspace(30.0, 650.0, 60)
    axes[0].plot(rr_line, E0_c[-1] * (rr_line / Re_c[-1]) ** 0.39, 'k--', lw=1.0, label=r'$\propto Re_\lambda^{0.39}$ (BP26 $\langle\Sigma^2\rangle$ ref)')
    axes[0].set_xscale('log'); axes[0].set_yscale('log')
    axes[0].set_xlim(12.0, 750.0); axes[0].set_ylim(0.28, 13.0)
    axes[0].set_xlabel(r'$Re_\lambda$'); axes[0].set_ylabel('Kolmogorov units')
    axes[0].set_title(r'(a) Components of $\alpha_{\mathrm{weak}}/St^2 = 2\langle\hat{\phi}^2\rangle\hat{T}_\phi/|\hat{\lambda}_3|$')
    axes[0].legend(fontsize=7.1, loc='lower right', framealpha=0.92)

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
