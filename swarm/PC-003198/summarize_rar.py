#!/usr/bin/env python3
"""Print clean Markdown summary tables from results/rar_results.json."""
import os
import sys
import json
import math
import numpy as np

def fmt_pm(m, s, d=4):
    if m is None or (isinstance(m, float) and math.isnan(m)):
        return '—'
    if s is None or (isinstance(s, float) and math.isnan(s)):
        return f'{m:.{d}f}'
    return f'{m:.{d}f} +/- {s:.{d}f}'

def main():
    default_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results', 'rar_results.json')
    path = sys.argv[1] if len(sys.argv) > 1 else default_path
    d = json.load(open(path))
    print(f"Runtime: {d.get('runtime_sec')}s | N_mc={d['meta']['n_mc']} | SPARC N_gal={d['meta']['sparc_n_gal']}, N_pts={d['meta']['sparc_n_pts']}\n")

    print('## 1. SPARC Benchmarks & Subsets (Simple IF unless noted)')
    sp = d['sparc']
    print(f"- Fixed-nuisance MLS:    a0_rms={sp['fixed_mls']['a0_rms']:.3f}, rms_tot={sp['fixed_mls']['rms_tot']:.4f} dex, sig_eiv={sp['fixed_mls']['sigma_int_eiv']:.4f} dex")
    print(f"- Fixed-nuisance Simple: a0_rms={sp['fixed_simple']['a0_rms']:.3f}, rms_tot={sp['fixed_simple']['rms_tot']:.4f} dex, sig_eiv={sp['fixed_simple']['sigma_int_eiv']:.4f} dex")
    for k, lbl in [('joint_simple', 'SPARC Q<=2 Simple'), ('joint_mls', 'SPARC Q<=2 MLS'),
                   ('joint_gp', 'SPARC Q<=2 + GP(5.1,1.9)'), ('joint_q1', 'SPARC Q=1 Gold'),
                   ('joint_q3', 'SPARC Q<=3 All'), ('joint_mass_matched_eagle', 'SPARC Mass-Matched EAGLE'),
                   ('joint_mass_matched_fire2', 'SPARC Mass-Matched FIRE2')]:
        x = sp[k]
        print(f"- {lbl:26s} (N={x['n_gal']:3d}, pts={x['n_pts']:4d}): a0={fmt_pm(x['a0_mean'], x['a0_sd'], 4)}, sig_int={fmt_pm(x['sig_int_mean'], x['sig_int_sd'], 4)}")
    print(f"- Per-gal a0 hierarchy (ind): sigma_log_a0={sp['per_gal_a0_ind']['sigma_log_a0']:.3f}, beta_SB={sp['per_gal_a0_ind']['beta_SB']:+.3f}+/-{sp['per_gal_a0_ind']['beta_SB_se']:.3f}")
    print(f"- Per-gal a0 hierarchy (GP) : sigma_log_a0={sp['per_gal_a0_gp']['sigma_log_a0']:.3f}, beta_SB={sp['per_gal_a0_gp']['beta_SB']:+.3f}+/-{sp['per_gal_a0_gp']['beta_SB_se']:.3f}")
    print(f"- Hooks (SPARC): {sp['hooks']}\n")

    print('## 2. Injection-Recovery Calibration (Zero-Scatter & Known-Scatter)')
    for k, v in d['calibration'].items():
        print(f"- True sig={v['sig_true']:.3f}: rec a0={v['a0_rec_med']:.4f}+/-{v['a0_rec_sd']:.4f}, rec sig={v['sig_rec_med']:.4f}+/-{v['sig_rec_sd']:.4f}, fixed rms={v['rms_fix_med']:.4f}")

    print('\n## 3. Hydrodynamical Simulations (Raw vs SPARC-Matched Mock Joint Inference)')
    print('| Suite / Mode | N | Raw a0 | Raw RMS | Between | Within | Mock Fixed RMS | Mock Joint a0 | Mock Joint sig_int [16-84%] | Mock GP sig_int | Hook frac |')
    print('|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|')
    for tag, m in d['mock_hydro'].items():
        r = d['raw_hydro'].get(tag, {})
        iqr = m['mock_sig_int_joint_16_84']
        print(f"| {tag:30s} | {m['n_gal_sim']:2d} | {r.get('a0_best', float('nan')):5.2f} | {r.get('rms_best', float('nan')):6.4f} | {r.get('between_gal_std', float('nan')):6.4f} | {r.get('mean_within_rms', float('nan')):6.4f} | {m['mock_rms_fix_med']:6.4f} | {m['mock_a0_joint_med']:5.2f} | {m['mock_sig_int_joint_med']:.4f} [{iqr[0]:.4f}-{iqr[1]:.4f}] | {m['mock_sig_int_gp_med']:.4f} | {r.get('hook_frac_010', float('nan')):.2f} |")

    if 'hi_cut_and_ad_sensitivity' in d.get('convergence', {}):
        print('\n## 3b. FIRE-2 HI Surface-Density & Asymmetric-Drift Sensitivity')
        print('| Config | Core sig_int (a0) | MHD+ sig_int (a0) | CR sig_int (a0) |')
        print('|---|---|---|---|')
        for cname, suites_d in d['convergence']['hi_cut_and_ad_sensitivity'].items():
            cols = []
            for sk in ['FIRE2_Core', 'FIRE2_MHD', 'FIRE2_CR']:
                sv = suites_d.get(sk, {})
                cols.append(f"{sv.get('mock_sig_int_joint_med', float('nan')):.4f} ({sv.get('mock_a0_joint_med', float('nan')):.2f})")
            print(f"| {cname:24s} | " + " | ".join(cols) + " |")

    print('\n## 4. Large-N=149 Semi-Empirical LCDM Feedback Ladder')
    print('| Prescription | Raw a0 | Raw RMS | Between | Within | Mock Fixed RMS | Mock Joint a0 | Mock Joint sig_int | f_abs | Mock GP sig_int | sig_log_a0(GP) | beta_SB(GP) |')
    print('|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|')
    for p, v in d['semiempirical_ladder'].items():
        print(f"| {p:12s} | {v['noiseless_a0']:5.2f} | {v['noiseless_rms']:6.4f} | {v['noiseless_between_std']:6.4f} | {v['noiseless_within_rms']:6.4f} | {v['mock_rms_fix_med']:6.4f} | {v['mock_a0_joint_med']:5.2f} | {v['mock_sig_int_joint_med']:.4f}+/-{v['mock_sig_int_joint_sd']:.4f} | {v['nuisance_absorption_frac']:.2f} | {v['mock_sig_int_gp']:.4f} | {v['sigma_log_a0_gp']:.3f} | {v['beta_SB_gp']:+.3f} |")

    print('\n## 5. Residual Correlations (Slope dDelta/dlogX [95% Block-Bootstrap CI])')
    def show_rc(lbl, rc_fix, rc_post):
        parts = []
        for p in ['log_Reff', 'log_Mbar', 'log_SBeff', 'f_gas_fid', 'log_R_Reff']:
            f = rc_fix[p]; q = rc_post[p]
            parts.append(f"{p}: fix={f['slope']:+.3f}[{f['slope_ci95'][0]:+.3f},{f['slope_ci95'][1]:+.3f}] post={q['slope']:+.3f}[{q['slope_ci95'][0]:+.3f},{q['slope_ci95'][1]:+.3f}]")
        print(f"- {lbl}:")
        for s in parts: print('    ' + s)
    show_rc('SPARC Full (N=149)', sp['resid_corr_fix'], sp['resid_corr_post'])
    show_rc('SPARC Low-Acc Gas-Dom', sp['resid_corr_lowacc_gas_fix'], sp['resid_corr_lowacc_gas_post'])
    for tag in ['EAGLE_Recal25_sph', 'FIRE2_Core_mid', 'FIRE2_CR_mid']:
        if tag in d['mock_hydro'] and 'resid_corr_fix' in d['mock_hydro'][tag]:
            show_rc(f'Mock {tag}', d['mock_hydro'][tag]['resid_corr_fix'], d['mock_hydro'][tag]['resid_corr_post'])
    for p in ['NFW', 'AC_NFW', 'DC14', 'coreNFW']:
        show_rc(f'LCDM Ladder {p}', d['semiempirical_ladder'][p]['resid_corr_fix'], d['semiempirical_ladder'][p]['resid_corr_post'])

    print('\n## 6. Convergence Tables')
    print(json.dumps(d['convergence'], indent=2))

if __name__ == '__main__':
    main()
