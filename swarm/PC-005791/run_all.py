#!/usr/bin/env python3
"""
One-line offline reproduction runner for PC-005791:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-005791/run_all.py

Runs physics_kernel.py (limiting cases, Gould-Schreder/Dmytriiev+25/Meyer+19/Christie+19/
Beloborodov 2017 exact tensor & sigma-cancellation benchmarks, tau_gg & kinetic PDE convergence
ladders) and flare_mechanisms_analysis.py (strictly fair, nested-monotonic Model A/B/C
confrontation across 28 flares & 26 ex-negative-lag flares + 37 Kundu+25 flare pairs at exact
128x256 and 400x400 production resolutions, MC convergence ladder, recollimation power-scaling
test, exact Beloborodov 2017 three-regime composition phase diagram, and exact kinetic
Jones-KN 1 GeV & 30 GeV flux dominance landscape) 100% offline from submission/PC-005791/data/*.csv.

Pass --check-only to validate existing kernel_benchmarks.json and analysis_results.json
without recomputing (~4.0 min full run on 1 CPU core).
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

    # Kernel benchmark & exact Beloborodov (2017) tensor / sigma-cancellation assertions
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
    # Quadrature & kinetic convergence (relied-on 128x256 / 400x400 -> 2x finer)
    t128, t256 = kb['conv_tau'][-2], kb['conv_tau'][-1]
    assert abs(t256['E_tau1_GeV'] - t128['E_tau1_GeV']) / t256['E_tau1_GeV'] < 0.005
    k400, k800 = kb['conv_kin'][-2], kb['conv_kin'][-1]
    assert abs(k800['beta_LP'] - k400['beta_LP']) / k800['beta_LP'] < 0.01
    assert abs(k800['R_gam_opt'] - k400['R_gam_opt']) / k800['R_gam_opt'] < 0.02
    assert ar['production_resolutions'] == {'tau_gg': [128, 256], 'kinetic_pde': [400, 400], 'mc_draws': 8000}

    # Fair, nested-monotonic mechanism comparison assertions (28 flares AND 26 ex-neg-lag flares)
    for key in ('eval_vlba', 'eval_canon', 'eval_invG'):
        ev = ar[key]
        assert ev['n_flares'] == 28 and ev['n_flares_26'] == 26
        tc = ev['tot_chi2']
        tc26 = ev['tot_chi2_26_exNegLag']
        assert tc['B_pinch_perflare'] <= tc['B_pinch_global'] + 1e-6 <= tc['A_conical'] + 1e-6
        assert tc26['B_pinch_perflare'] <= tc26['B_pinch_global'] + 1e-6 <= tc26['A_conical'] + 1e-6
        assert tc['C_plasmoid'] < 10.0 and tc26['C_plasmoid'] < 10.0
        assert tc['A_conical'] - tc['C_plasmoid'] > 130.0
        assert tc26['B_pinch_perflare'] - tc26['C_plasmoid'] > 60.0
        for fl in ev['flares']:
            assert fl['chi2_B_perflare'] <= fl['chi2_A'] + 1e-6

    # MC convergence (8000 -> 16000)
    m8, m16 = ar['mc_convergence'][-2], ar['mc_convergence'][-1]
    assert abs(m16['mean_p_feas_C'] - m8['mean_p_feas_C']) < 0.005

    # Exact Beloborodov (2017) three-regime composition map & kinetic 1/30 GeV phase map assertions
    dm = ar['compton_drag_phase_map']
    rows_by_tag = {r['tag']: r for r in dm['drag_transition_table']}
    fid10 = rows_by_tag['fiducial_sig10_mu60_th90']
    fid15 = rows_by_tag['fiducial_sig15_mu60_th90']
    fid30 = rows_by_tag['fiducial_sig30_mu60_th90']
    ep = rows_by_tag['pure_ep_mu1836_th90']
    pair = rows_by_tag['pure_pair_mu1_th90']
    assert fid15['quenched_in_BLR'] and 1.5 < fid15['d_drag_over_RBLR'] < 3.0 and fid15['D_at_05RDT'] < 1.0
    assert abs(fid30['D_max_BLR'] / fid10['D_max_BLR'] - 0.969) < 0.02  # exact sigma cancellation!
    assert (not ep['quenched_in_BLR']) and ep['D_max_BLR'] < 0.5
    assert pair['quenched_in_BLR'] and pair['D_at_05RDT'] > 10.0
    assert 4.0 < dm['critical_dtheta_align_deg_30GeV']['15'] < 15.0
    # Verify interior peaks (never pinned to lower grid boundary 0.03 R_BLR!)
    assert all(r['d_peak_BLR_1GeV'] > 0.031 and r['d_peak_BLR_30GeV'] > 0.5 for r in dm['phase_map'])

    print("\n=== PC-005791 VERIFICATION SUMMARY ===")
    print(f"  Kernel   : Gould-Schreder pk={kb['gould_schreder']['sigma_peak_over_sigmaT']:.5f} sigma_T, E_th={kb['gould_schreder']['E_th_Lya_z0_GeV']:.2f} GeV, free-plasmoid err={c19['rel_err_c19']:.2e}, Beloborodov D(30)/D(10)={c19['D_sig30_over_sig10']:.4f}")
    print(f"             Conv (relied-on -> 2x): E_(tau=1) {t128['E_tau1_GeV']:.4f}->{t256['E_tau1_GeV']:.4f} GeV; beta_LP {k400['beta_LP']:.5f}->{k800['beta_LP']:.5f}")
    print(f"  Models   : VLBA  28-flare chi2 (A, Bg, Bpf, C) = ({ar['eval_vlba']['tot_chi2']['A_conical']:.2f}, {ar['eval_vlba']['tot_chi2']['B_pinch_global']:.2f}, {ar['eval_vlba']['tot_chi2']['B_pinch_perflare']:.2f}, {ar['eval_vlba']['tot_chi2']['C_plasmoid']:.2f}) | 26 ex-neg: ({ar['eval_vlba']['tot_chi2_26_exNegLag']['A_conical']:.2f}, {ar['eval_vlba']['tot_chi2_26_exNegLag']['B_pinch_global']:.2f}, {ar['eval_vlba']['tot_chi2_26_exNegLag']['B_pinch_perflare']:.2f}, {ar['eval_vlba']['tot_chi2_26_exNegLag']['C_plasmoid']:.2f})")
    print(f"             1/Gam 28-flare chi2 (A, Bg, Bpf, C) = ({ar['eval_invG']['tot_chi2']['A_conical']:.2f}, {ar['eval_invG']['tot_chi2']['B_pinch_global']:.2f}, {ar['eval_invG']['tot_chi2']['B_pinch_perflare']:.2f}, {ar['eval_invG']['tot_chi2']['C_plasmoid']:.2f})")
    print(f"             Canon 28-flare chi2 (A, Bg, Bpf, C) = ({ar['eval_canon']['tot_chi2']['A_conical']:.2f}, {ar['eval_canon']['tot_chi2']['B_pinch_global']:.2f}, {ar['eval_canon']['tot_chi2']['B_pinch_perflare']:.2f}, {ar['eval_canon']['tot_chi2']['C_plasmoid']:.2f})")
    print(f"  Drag Map : Fiducial (sig=15, G=18, mu=60, th=90): D_BLR={fid15['D_max_BLR']}, D(0.5RDT)={fid15['D_at_05RDT']}, d_drag={fid15['d_drag_over_RBLR']} R_BLR, mu_crit(BLR/DT)=({fid15['mu_crit_BLR']}/{fid15['mu_crit_05RDT']})")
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
        repo_root = os.path.abspath(os.path.join(ROOT, '..', '..'))
        for script in ('physics_kernel.py', 'flare_mechanisms_analysis.py'):
            cmd = [sys.executable, os.path.join(ROOT, script)]
            print(f"\n>>> Running {' '.join(cmd)} ...", flush=True)
            subprocess.run(cmd, cwd=repo_root, env=env, check=True)
        print(f"\nFull PC-005791 pipeline completed in {time.time() - t0:.1f} s.", flush=True)

    verify_outputs()

if __name__ == '__main__':
    main()
