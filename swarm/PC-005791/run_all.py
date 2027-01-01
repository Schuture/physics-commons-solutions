#!/usr/bin/env python3
"""
One-line offline reproduction runner for PC-005791:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 run_all.py

Runs physics_kernel.py (limiting cases, Gould-Schreder/Dmytriiev+25/Meyer+19/Christie+19/
Beloborodov 2017 exact tensor & sigma-cancellation benchmarks, tau_gg & kinetic PDE convergence
ladders across esc=20, closed-island, and shock-advection regimes) and
flare_mechanisms_analysis.py (strictly equal-terms, mechanism-specific 400x400 / 128x256
confrontation across 28 & 26 flares + shared jet-scale baseline reproduction + plasmoid
mechanism & Model B physical ablations + multi-plasmoid 6-hr LCCF audit + Beloborodov 2017
drag phase diagram & kinetic 1/30 GeV flux map + Kundu+25 check) 100% offline from data/*.csv.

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

    # 1. Kernel benchmark & convergence assertions
    assert abs(kb['gould_schreder']['sigma_peak_over_sigmaT'] - 0.25564) < 1e-4
    assert abs(kb['gould_schreder']['E_th_Lya_z0_GeV'] - 25.60) < 0.01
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
    assert abs(k800['R_gam_opt'] - k400['R_gam_opt']) / k800['R_gam_opt'] < 0.02
    kcl400, kcl800 = kb['conv_kin_closed'][-2], kb['conv_kin_closed'][-1]
    assert abs(kcl800['cent_lag_hr'] - kcl400['cent_lag_hr']) / kcl800['cent_lag_hr'] < 0.04
    ksh400, ksh800 = kb['conv_kin_shock'][-2], kb['conv_kin_shock'][-1]
    assert abs(ksh800['cent_lag_hr'] - ksh400['cent_lag_hr']) / ksh800['cent_lag_hr'] < 0.04
    assert ar['production_resolutions'] == {'tau_gg': [128, 256], 'kinetic_pde': [400, 400], 'mc_draws': 8000}

    # 2. Shared jet-scale baseline reproduction assertions (matches review audit!)
    jb = ar['shared_jetscale_baseline_vlba']
    assert abs(jb['C_28_cd_orig'] - 5.43) < 0.15
    assert abs(jb['C_28_cd_eqlag'] - 45.38) < 0.15
    assert abs(jb['C_28_cd_b1'] - jb['C_28_cd_orig']) < 0.05
    assert abs(jb['C_28_cd_nocaus'] - jb['C_28_cd_orig']) < 0.05
    assert abs(jb['Bpf_26_nocd'] - 6.24) < 0.15

    # 3. Equal-terms, nested-monotonic mechanism-specific comparison assertions
    for key in ('eval_vlba', 'eval_invG', 'eval_canon'):
        ev = ar[key]
        for subkey, n28_exp, n26_exp in (('observed_only', 76, 70), ('with_cd_prior', 104, 96)):
            sub = ev[subkey]
            assert sub['n_flares'] == 28 and sub['n_flares_26'] == 26
            assert sub['n_constraints'] == n28_exp and sub['n_constraints_26'] == n26_exp
            t28 = sub['tot_chi2_28']
            t26 = sub['tot_chi2_26']
            # Exact nested monotonicity chi2_{B,pf} <= chi2_{B,glob} <= chi2_A
            assert t28['B_pinch_perflare'] <= t28['B_pinch_global'] + 1e-6 <= t28['A_conical'] + 1e-6
            assert t26['B_pinch_perflare'] <= t26['B_pinch_global'] + 1e-6 <= t26['A_conical'] + 1e-6
            # Equal negative-lag penalty (+39.95 on all single-zone models A, B, C!)
            assert abs((t28['C_fast_closed'] - t26['C_fast_closed']) - 39.95) < 0.15
            # Closed-island confinement beats open shock escape across all brackets
            assert t26['C_fast_esc3'] - t26['C_fast_closed'] > 15.0
            # Model C beats Models A and B on strictly observed-only and CD-prior comparisons
            assert t26['B_pinch_perflare'] - t26['C_fast_closed'] > 25.0
            assert t26['A_conical'] - t26['C_fast_closed'] > 75.0
            for fl in sub['flares']:
                assert fl['chi2_B_perflare'] <= fl['chi2_A'] + 1e-6

    # 4. MC convergence (8000 -> 16000)
    m8, m16 = ar['mc_convergence'][-2], ar['mc_convergence'][-1]
    assert abs(m16['mean_p_feas_C'] - m8['mean_p_feas_C']) < 0.005

    # 5. Beloborodov (2017) three-regime drag phase diagram & 1/30 GeV flux map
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
    assert 4.0 < dm['critical_dtheta_align_deg_30GeV']['15'] < 15.0
    assert all(r['d_peak_BLR_1GeV'] > 0.031 and r['d_peak_BLR_30GeV'] > 0.5 for r in dm['phase_map'])

    # 6. Extended audits: stochastic p_i chains, 6-hr Welsh LCCF growth-time lags, B/p_inj robustness, plasmoid-frame KN drag uniqueness
    for src in ('4C 21.35', 'CTA 102'):
        mp = ar['multi_plasmoid_negative_lag_audit'][src]
        assert mp['same_site_common_inj']['frac_neg_below_minus2hr'] < 0.02
        assert mp['same_site_random_spectral_scatter']['frac_within_3hr_of_obs'] < 0.02
    lg_rows = ar['lccf_6hr_growth_injection_check']
    assert any(r['closed_tinj10']['lccf_6hr_hr'] > 10.0 and r['open_esc3_tinj10']['lccf_6hr_hr'] < 2.0 for r in lg_rows)
    for r in ar['magnetic_field_and_slope_robustness']:
        assert r['obs26']['Bpf'] - r['obs26']['C'] > 20.0
        assert r['obs26']['C_esc3'] - r['obs26']['C'] > 50.0
    pkd = ar['plasmoid_frame_kn_drag_relief']['root_uniqueness_curves_fp05']
    assert pkd['BLR_08RBLR']['strictly_monotonic'] and pkd['DT_05RDT']['strictly_monotonic']
    assert pkd['BLR_08RBLR']['mu_crit_at_uA'] > pkd['DT_05RDT']['mu_crit_at_uA'] > 2.0

    print("\n=== PC-005791 REVISED VERIFICATION SUMMARY ===")
    print(f"  Kernel   : Gould-Schreder pk={kb['gould_schreder']['sigma_peak_over_sigmaT']:.5f} sigma_T, E_th={kb['gould_schreder']['E_th_Lya_z0_GeV']:.2f} GeV, free-plasmoid err={c19['rel_err_c19']:.2e}, Beloborodov D(30)/D(10)={c19['D_sig30_over_sig10']:.4f}")
    print(f"             Conv (400->800): closed lag {kcl400['cent_lag_hr']:.2f}->{kcl800['cent_lag_hr']:.2f} hr; shock lag {ksh400['cent_lag_hr']:.2f}->{ksh800['cent_lag_hr']:.2f} hr")
    print(f"  Baseline : Shared jet-scale VLBA: C_orig={jb['C_28_cd_orig']:.2f}, C_eqlag={jb['C_28_cd_eqlag']:.2f}, Bpf_26_nocd={jb['Bpf_26_nocd']:.2f} vs C_26_nocd={jb['C_26_nocd']:.2f}")
    for lbl, key in (('VLBA ', 'eval_vlba'), ('1/Gam', 'eval_invG'), ('Canon', 'eval_canon')):
        o = ar[key]['observed_only']
        c = ar[key]['with_cd_prior']
        print(f"  {lbl} OBS : 26-fl (A, Bg, Bpf, C, C_b1, C_esc3) = ({o['tot_chi2_26']['A_conical']:.2f}, {o['tot_chi2_26']['B_pinch_global']:.2f}, {o['tot_chi2_26']['B_pinch_perflare']:.2f}, {o['tot_chi2_26']['C_fast_closed']:.2f}, {o['tot_chi2_26']['C_b1_closed']:.2f}, {o['tot_chi2_26']['C_fast_esc3']:.2f}) | 28-fl C={o['tot_chi2_28']['C_fast_closed']:.2f} | PGS16 C={o['tot_chi2_26']['C_fast_pgs16']:.2f} vs C_b1={o['tot_chi2_26']['C_b1_pgs16']:.2f}")
        print(f"  {lbl} CD2 : 26-fl (A, Bg, Bpf, C, C_b1)         = ({c['tot_chi2_26']['A_conical']:.2f}, {c['tot_chi2_26']['B_pinch_global']:.2f}, {c['tot_chi2_26']['B_pinch_perflare']:.2f}, {c['tot_chi2_26']['C_fast_closed']:.2f}, {c['tot_chi2_26']['C_b1_closed']:.2f})")
    print(f"  Drag Map : Fiducial (sig=15, G=18, mu=60, th=90, B''_p=sqrt(2)B'_0): D_BLR={fid15['D_max_BLR']}, D(0.5RDT)={fid15['D_at_05RDT']}, d_drag={fid15['d_drag_over_RBLR']} R_BLR, mu_crit(BLR/DT)=({fid15['mu_crit_BLR']}/{fid15['mu_crit_05RDT']})")
    print(f"             Critical alignment cone (mu=60, DT wins): 1 GeV={dm['critical_dtheta_align_deg_1GeV']}, 30 GeV={dm['critical_dtheta_align_deg_30GeV']}")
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
