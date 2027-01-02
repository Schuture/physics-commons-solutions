#!/usr/bin/env python3
"""
One-line offline reproduction runner for PC-005791:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 run_all.py

Runs physics_kernel.py (limiting cases, Jones bolometric IC energy conservation, exact
bin-boundary boxcar averaging, Gould-Schreder/Dmytriiev+25/Meyer+19/Christie+19/
Beloborodov 2017 exact tensor & sigma-cancellation benchmarks, tau_gg & kinetic PDE convergence
ladders across esc=20, closed-island, and shock-advection regimes) and
flare_mechanisms_analysis.py (strictly equal-terms, mechanism-specific 400x400 / 128x256
confrontation on flare-matched opacity limits and measured 6-hour Welsh LCCF correlation peaks
across 28 & 26 flares + variability-consistent & light-crossing injection + centroid calibration
+ Model B & C ablations + multi-plasmoid 6-hr LCCF audit + Beloborodov 2017 drag phase
diagram, refined 1/30 GeV flux map, and free-Alfven vs mu=60 plasmoid-frame drag thresholds
+ Kundu+25 check) 100% offline from data/*.csv.

Pass --check-only to validate existing kernel_benchmarks.json and analysis_results.json
without recomputing.
"""
import argparse, json, os, subprocess, sys, time

ROOT = os.path.dirname(os.path.abspath(__file__))


def validate_strict_json(path):
    raw = open(path, 'r', encoding='utf-8').read()
    for bad in ('NaN', 'Infinity', '-Infinity'):
        if bad in raw:
            raise AssertionError(f"Non-RFC8259 token {bad!r} found in {path}")
    return json.loads(raw)


def verify_outputs():
    kb = validate_strict_json(os.path.join(ROOT, 'kernel_benchmarks.json'))
    ar = validate_strict_json(os.path.join(ROOT, 'analysis_results.json'))

    # 1. Kernel benchmark, bolometric IC conservation, bin-boundary & convergence assertions
    assert abs(kb['gould_schreder']['sigma_peak_over_sigmaT'] - 0.25564) < 1e-4
    assert abs(kb['gould_schreder']['E_th_Lya_z0_GeV'] - 25.60) < 0.01
    assert kb['jones_bolometric_conservation']['max_rel_err'] < 1e-3
    assert kb['bin_average_boundary_check']['flux_cons_rel_err'] < 1e-12
    assert kb['bin_average_boundary_check']['coarse_const_err'] < 1e-12
    assert kb['radiation_limits']['rel_err_u0'] < 1e-4
    assert kb['radiation_limits']['rel_err_comoving_boost'] < 1e-4
    c19 = kb['christie19_and_kinetic_limits']
    assert c19['rel_err_c19'] < 1e-10
    assert c19['beloborodov_iso_err'] < 1e-13
    assert c19['beloborodov_headon0_err'] < 1e-13
    assert c19['beloborodov_headon90_err'] < 1e-13
    assert abs(c19['D_sig30_over_sig10'] - 0.969) < 0.01
    assert c19['kinetic_cons_err_BLR'] < 1e-10
    assert c19['kinetic_cons_err_DT'] < 1e-10
    t128, t256 = kb['conv_tau'][-2], kb['conv_tau'][-1]
    assert abs(t256['E_tau1_GeV'] - t128['E_tau1_GeV']) / t256['E_tau1_GeV'] < 0.005
    k400, k800 = kb['conv_kin'][-2], kb['conv_kin'][-1]
    assert abs(k800['beta_LP'] - k400['beta_LP']) / k800['beta_LP'] < 0.01
    assert abs(k800['lccf_6hr_hr'] - k400['lccf_6hr_hr']) / k800['lccf_6hr_hr'] < 0.02
    kcl400, kcl800 = kb['conv_kin_closed'][-2], kb['conv_kin_closed'][-1]
    assert abs(kcl800['lccf_6hr_hr'] - kcl400['lccf_6hr_hr']) / kcl800['lccf_6hr_hr'] < 0.02
    assert abs(kcl800['cent_lag_hr'] - kcl400['cent_lag_hr']) / kcl800['cent_lag_hr'] < 0.04
    ksh400, ksh800 = kb['conv_kin_shock'][-2], kb['conv_kin_shock'][-1]
    assert abs(ksh800['lccf_6hr_hr'] - ksh400['lccf_6hr_hr']) / ksh800['lccf_6hr_hr'] < 0.03
    assert ar['production_resolutions'] == {'tau_gg': [128, 256], 'kinetic_pde': [400, 400], 'mc_draws': 8000}

    # 2. Legacy shared jet-scale baseline reproduction (fixed Jones kernel)
    jb = ar['shared_jetscale_baseline_vlba']
    assert abs((jb['C_28_cd_eqlag'] - jb['C_28_cd_orig']) - 39.95) < 0.15
    assert abs(jb['C_28_cd_b1'] - jb['C_28_cd_orig']) < 0.05
    assert abs(jb['C_28_cd_nocaus'] - jb['C_28_cd_orig']) < 0.05
    assert jb['Bpf_26_nocd'] - jb['C_26_nocd'] < 2.0

    # 3. Primary equal-terms mechanism-specific comparison (strict flare-matched opacity + 6-hr Welsh LCCF)
    for key in ('eval_vlba', 'eval_invG', 'eval_canon'):
        ev = ar[key]
        assert ev['lag_mode'] == 'lccf_6hr_tauobs' and ev['opacity_mode'] == 'strict_matched'
        for subkey, n28_exp, n26_exp in (('observed_only', 58, 54), ('with_cd_prior', 86, 80)):
            sub = ev[subkey]
            assert sub['n_flares'] == 28 and sub['n_flares_26'] == 26
            assert sub['n_constraints'] == n28_exp and sub['n_constraints_26'] == n26_exp
            assert sub['n_active_flares_26'] == 18
            t28 = sub['tot_chi2_28']
            t26 = sub['tot_chi2_26']
            # Exact nested monotonicity chi2_{B,pf} <= chi2_{B,glob} <= chi2_A
            assert t28['B_pinch_perflare'] <= t28['B_pinch_global'] + 1e-6 <= t28['A_conical'] + 1e-6
            assert t26['B_pinch_perflare'] <= t26['B_pinch_global'] + 1e-6 <= t26['A_conical'] + 1e-6
            # Equal negative-lag penalty (+39.95 on all single-zone models A, B, C!)
            assert abs((t28['C_fast_closed'] - t26['C_fast_closed']) - 39.95) < 0.15
            # Closed-island confinement beats open shock escape across all brackets on measured 6-hr LCCF peaks
            assert t26['C_fast_esc3'] - t26['C_fast_closed'] > 9.0
            # Model C beats Models A and B on strictly observed-only and CD-prior comparisons
            assert t26['B_pinch_perflare'] - t26['C_fast_closed'] > 18.0
            assert t26['A_conical'] - t26['C_fast_closed'] > 40.0
            for fl in sub['flares']:
                assert fl['chi2_B_perflare'] <= fl['chi2_A'] + 1e-6

    # Companion t_lc and window-matched opacity checks
    for key in ('eval_vlba_tlc', 'eval_invG_tlc', 'eval_canon_tlc'):
        sub = ar[key]['observed_only']
        assert sub['tot_chi2_26']['C_fast_esc3'] - sub['tot_chi2_26']['C_fast_closed'] > 20.0
    for key in ('eval_vlba_window_matched', 'eval_invG_window_matched', 'eval_canon_window_matched'):
        sub = ar[key]['observed_only']
        assert sub['n_constraints'] == 61 and sub['n_constraints_26'] == 56

    # 4. MC convergence (8000 -> 16000)
    m8, m16 = ar['mc_convergence'][-2], ar['mc_convergence'][-1]
    assert abs(m16['mean_p_feas_C'] - m8['mean_p_feas_C']) < 0.005

    # 5. Beloborodov (2017) three-regime drag phase diagram & refined 1/30 GeV flux map (fixed Jones)
    dm = ar['compton_drag_phase_map']
    rows_by_tag = {r['tag']: r for r in dm['drag_transition_table']}
    fid10 = rows_by_tag['fiducial_sig10_mu60_th90']
    fid15 = rows_by_tag['fiducial_sig15_mu60_th90']
    fid30 = rows_by_tag['fiducial_sig30_mu60_th90']
    ep = rows_by_tag['pure_ep_mu1836_th90']
    pair = rows_by_tag['pure_pair_mu1_th90']
    assert fid15['quenched_in_BLR'] and 1.3 < fid15['d_drag_over_RBLR'] < 3.0 and fid15['D_at_05RDT'] < 1.0
    assert abs(fid30['D_max_BLR'] / fid10['D_max_BLR'] - 0.969) < 0.02
    assert (not ep['quenched_in_BLR']) and ep['D_max_BLR'] < 0.5
    assert pair['quenched_in_BLR'] and pair['D_at_05RDT'] > 10.0
    assert dm['critical_dtheta_align_deg_30GeV']['5'] == 0.0
    assert 2.0 < dm['critical_dtheta_align_deg_30GeV']['15'] < 6.0
    assert 7.0 < dm['critical_dtheta_align_deg_30GeV_mu30_sig15'] < 13.0
    assert all(r['d_peak_BLR_1GeV'] > 0.031 and r['d_peak_BLR_30GeV'] > 0.5 for r in dm['phase_map'])

    # 6. Extended audits: stochastic chains, variability-consistent 6-hr LCCF growth check, B/p_inj robustness, free-Alfven vs mu=60 drag
    for src in ('4C 21.35', 'CTA 102'):
        mp = ar['multi_plasmoid_negative_lag_audit'][src]
        assert mp['same_site_common_inj']['frac_neg_below_minus2hr'] < 0.02
        assert mp['same_site_random_spectral_scatter']['frac_within_3hr_of_obs'] < 0.02
    for r in ar['lccf_6hr_growth_injection_check']:
        vc = r['variability_bound_consistent']
        assert vc['tinj25']['closed_lccf_6hr_hr'] > 3.5 and vc['tinj25']['open_lccf_6hr_hr'] < 0.05
        fx = r['fixed_fp05_unconstrained_diag']
        assert fx['closed_tinj25']['lccf_6hr_hr'] > 8.0 and fx['closed_tinj25']['sig_over_tau_obs'] > 4.0
    for r in ar['magnetic_field_and_slope_robustness']:
        assert r['obs26']['Bpf'] - r['obs26']['C'] > 24.0
        assert r['obs26']['C_esc3'] - r['obs26']['C'] > 35.0
    pk5 = ar['plasmoid_frame_kn_drag_relief']['root_uniqueness_curves_fp05']
    pk6 = ar['plasmoid_frame_kn_drag_relief']['root_uniqueness_curves_fp06']
    assert pk5['BLR_08RBLR']['strictly_monotonic'] and pk5['DT_05RDT']['strictly_monotonic']
    assert abs(pk5['BLR_08RBLR']['mu_crit_at_uA'] - 13.955) < 0.01
    assert abs(pk5['DT_05RDT']['mu_crit_at_uA'] - 5.672) < 0.01
    assert pk6['BLR_08RBLR']['strictly_monotonic'] and pk6['DT_05RDT']['strictly_monotonic']

    print("\n=== PC-005791 REVISED VERIFICATION SUMMARY ===")
    print(f"  Kernel   : Jones bolometric max err={kb['jones_bolometric_conservation']['max_rel_err']:.2e}; bin-boundary err={kb['bin_average_boundary_check']['flux_cons_rel_err']:.1e}; Beloborodov D(30)/D(10)={c19['D_sig30_over_sig10']:.4f}")
    print(f"             Conv (400->800): closed lccf6 {kcl400['lccf_6hr_hr']:.3f}->{kcl800['lccf_6hr_hr']:.3f} hr; shock lccf6 {ksh400['lccf_6hr_hr']:.3f}->{ksh800['lccf_6hr_hr']:.3f} hr")
    for lbl, key in (('VLBA ', 'eval_vlba'), ('1/Gam', 'eval_invG'), ('Canon', 'eval_canon')):
        o = ar[key]['observed_only']; c = ar[key]['with_cd_prior']
        print(f"  {lbl} OBS : 26-fl (N=54) (A, Bg, Bpf, C, C_b1, C_e20, C_e3) = ({o['tot_chi2_26']['A_conical']:.2f}, {o['tot_chi2_26']['B_pinch_global']:.2f}, {o['tot_chi2_26']['B_pinch_perflare']:.2f}, {o['tot_chi2_26']['C_fast_closed']:.2f}, {o['tot_chi2_26']['C_b1_closed']:.2f}, {o['tot_chi2_26']['C_fast_esc20']:.2f}, {o['tot_chi2_26']['C_fast_esc3']:.2f}) | 28-fl C={o['tot_chi2_28']['C_fast_closed']:.2f} | PGS16: {o['tot_chi2_26']['C_fast_pgs16']:.2f} vs {o['tot_chi2_26']['C_b1_pgs16']:.2f}")
        print(f"  {lbl} CD2 : 26-fl (N=80) (A, Bg, Bpf, C, C_b1)              = ({c['tot_chi2_26']['A_conical']:.2f}, {c['tot_chi2_26']['B_pinch_global']:.2f}, {c['tot_chi2_26']['B_pinch_perflare']:.2f}, {c['tot_chi2_26']['C_fast_closed']:.2f}, {c['tot_chi2_26']['C_b1_closed']:.2f})")
    print(f"  Drag Map : Fiducial (sig=15, G=18, mu=60, th=90): mu_crit_jet(BLR/DT)=({fid15['mu_crit_BLR']}/{fid15['mu_crit_05RDT']}); plasmoid u_A(fp=0.05)={pk5['BLR_08RBLR']['mu_crit_at_uA']}/{pk5['DT_05RDT']['mu_crit_at_uA']}; crit 30 GeV cone(mu=60)={dm['critical_dtheta_align_deg_30GeV']} (mu=30 sig=15: {dm['critical_dtheta_align_deg_30GeV_mu30_sig15']} deg)")
    print("ALL ASSERTIONS PASSED.")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--check-only', action='store_true', help='Only validate existing JSON outputs')
    args = ap.parse_args()

    env = os.environ.copy()
    for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
        env.setdefault(k, '1')

    if not args.check_only:
        t0 = time.time()
        for script in ('physics_kernel.py', 'flare_mechanisms_analysis.py'):
            cmd = [sys.executable, os.path.join(ROOT, script)]
            print(f"\n>>> Running {' '.join(cmd)} ...", flush=True)
            subprocess.run(cmd, cwd=ROOT, env=env, check=True)
        print(f"\nFull PC-005791 pipeline completed in {time.time() - t0:.1f} s.", flush=True)

    verify_outputs()


if __name__ == '__main__':
    main()
