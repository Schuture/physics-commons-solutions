#!/usr/bin/env python3
"""
One-line offline reproduction runner for PC-004785:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 run_all.py

Runs Part I (EIV theorem, Fan+17 benchmark, split-catalog IV & hierarchical MLE,
HSP Doppler-crisis energetics, beaming-free anchors, synthetic recovery) and
Part II (4LAC-DR3 smooth importance-weighted forward population synthesis,
5-model + 4 refitted-ablation comparison, 5-level MC convergence ladder, 5M brute-force
unweighted check, full all-parameter profile-deviance scans, end-to-end closure test)
purely from the self-contained CSV catalogs in data/.

Pass --check-only to validate existing part1_results.json and part2_results.json
without re-running the full computation.
"""
import argparse, json, math, os, subprocess, sys, time

ROOT = os.path.dirname(os.path.abspath(__file__))

def validate_strict_json(path):
    raw = open(path, 'r', encoding='utf-8').read()
    for bad in ('NaN', 'Infinity', '-Infinity'):
        if bad in raw:
            raise AssertionError(f"Non-RFC8259 token {bad!r} found in {path}")
    return json.loads(raw)

def verify_outputs():
    p1 = validate_strict_json(os.path.join(ROOT, 'part1_results.json'))
    p2 = validate_strict_json(os.path.join(ROOT, 'part2_results.json'))

    # Part I assertions
    f17 = p1['fan17_benchmark']
    assert f17['obs_Lp_nu']['n'] == 86 and abs(f17['obs_Lp_nu']['slope'] - (-0.3015)) < 0.002
    assert abs(f17['obs_LG_nu']['slope'] - (-0.5795)) < 0.002

    dec = p1['doppler_error_decomp']
    assert dec['fsrq_all']['n'] == 177 and dec['fsrq_all']['noise_frac_d1'] > 0.85
    assert dec['bll_all']['n'] == 77 and dec['bll_all']['r12'] > 0.55

    fsrq_iv = p1['main_iv_mle']['Lsyn_vs_nu_blob4']['FSRQ']['iv_s0']
    bll_iv = p1['main_iv_mle']['Lsyn_vs_nu_blob4']['BLL']['iv_s0']
    assert fsrq_iv['n'] == 173 and abs(fsrq_iv['b_yx_iv'] - (-0.0493)) < 0.01
    assert bll_iv['n'] == 71 and abs(bll_iv['b_yx_iv'] - 0.7820) < 0.01

    hsp = p1['hsp_doppler_crisis']
    assert hsp['classes']['HSP']['log_LradTot_Pkin_d1']['med'] > 0.30
    assert hsp['classes']['HSP']['log_PradTot_exact_Pkin']['med'] > 0.10
    assert hsp['classes']['LSP']['log_PradTot_exact_Pkin']['n'] == 24
    assert hsp['implied_delta_ratio_HSP_over_LSP_syn'] > 4.0

    bf = p1['beaming_free_anchors']
    assert bf['BLL']['nu_rest_vs_Lext']['slope'] < -0.55
    assert bf['BLL']['CD_obs_vs_Lext']['slope'] > 0.10
    assert bf['FSRQ']['Gamma_vs_Lext']['slope'] > 0.10

    # Part II assertions
    ev = p2['evals']
    assert ev['M0_giommi']['G_all'] > 4000.0
    assert ev['M1_dichot_flat']['G_cls'] > 1500.0
    assert ev['M2_full_blob']['G_cls'] < 950.0
    assert ev['M2_full_cont']['G_cls'] < 950.0
    assert ev['M3_pos_constr']['G_cls'] - ev['M2_full_blob']['G_cls'] > 450.0
    assert ev['M2_full_blob']['n_eff_f'] > 8000 and ev['M2_full_blob']['n_eff_b'] > 30000
    for k_abl in ('M2_noFermiGrad_refit', 'M2_noMissingZ_refit', 'M2_noECboost_refit', 'M2_noBeaming_refit'):
        assert k_abl in ev and ev[k_abl]['G_cls'] > ev['M2_full_blob']['G_cls'] - 5.0
    assert len(p2['profile_bll']) >= 10 and 'G_z' in p2['profile_bll'][0]
    assert len(p2['profile_fsrq']) >= 8

    # Convergence check between N=1e6 and N=2e6
    c1m = [r for r in p2['convergence'] if r['N_sim'] == 1000000][0]
    c2m = [r for r in p2['convergence'] if r['N_sim'] == 2000000][0]
    assert abs(c2m['all_Ls'] - c1m['all_Ls']) < 0.015
    assert abs(c2m['bll_CD'] - c1m['bll_CD']) < 0.01
    assert abs(c2m['f_z'] - c1m['f_z']) < 0.01

    pf2, pb2 = p2['params']['M2_fsrq'], p2['params']['M2_bll']
    pf2c, pb2c = p2['params']['M2c_fsrq'], p2['params']['M2c_bll']
    print("\n=== PC-004785 VERIFICATION SUMMARY ===")
    print(f"  Part I  : Fan+17 N=86 reproduced (obs Lp~nu={f17['obs_Lp_nu']['slope']:+.3f}, LG~nu={f17['obs_LG_nu']['slope']:+.3f})")
    print(f"            MOJAVE x OVRO FSRQ (N=177): r12={dec['fsrq_all']['r12']:.3f}, noise_frac={dec['fsrq_all']['noise_frac_d1']*100:.1f}%, IV L'syn~nu'={fsrq_iv['b_yx_iv']:+.3f} [{fsrq_iv['b_yx_iv_p16']:+.3f},{fsrq_iv['b_yx_iv_p84']:+.3f}]")
    print(f"            MOJAVE x OVRO BLL  (N=77) : r12={dec['bll_all']['r12']:.3f}, IV L'syn~nu'={bll_iv['b_yx_iv']:+.3f} [{bll_iv['b_yx_iv_p16']:+.3f},{bll_iv['b_yx_iv_p84']:+.3f}] -> HSP Lrad_tot/Pkin={10**hsp['classes']['HSP']['log_LradTot_Pkin_d1']['med']*100:.1f}% (exact 4/3 G^2/d^4={10**hsp['classes']['HSP']['log_PradTot_exact_Pkin']['med']*100:.1f}%, delta_syn/delta_R={hsp['implied_delta_ratio_HSP_over_LSP_syn']:.2f}x)")
    print(f"            Beaming-free L_ext : BLL nu~Lext={bf['BLL']['nu_rest_vs_Lext']['slope']:+.3f}+/-{bf['BLL']['nu_rest_vs_Lext']['se']:.3f}, CD~Lext={bf['BLL']['CD_obs_vs_Lext']['slope']:+.3f}+/-{bf['BLL']['CD_obs_vs_Lext']['se']:.3f}; FSRQ Gamma~Lext={bf['FSRQ']['Gamma_vs_Lext']['slope']:+.3f}+/-{bf['FSRQ']['Gamma_vs_Lext']['se']:.3f}")
    print(f"  Part II : G_all: M0={ev['M0_giommi']['G_all']:.1f}, M1={ev['M1_dichot_flat']['G_all']:.1f}, M2={ev['M2_full_blob']['G_all']:.1f}, M3(pos)={ev['M3_pos_constr']['G_all']:.1f}, M2_cont={ev['M2_full_cont']['G_all']:.1f}")
    print(f"            G_cls: M1={ev['M1_dichot_flat']['G_cls']:.1f}, M2={ev['M2_full_blob']['G_cls']:.1f}, M3(pos)={ev['M3_pos_constr']['G_cls']:.1f}, M2_cont={ev['M2_full_cont']['G_cls']:.1f}")
    print(f"            M2 jet-frame slopes (blob p=4): FSRQ beta_nuL={pf2['beta_nuL']:+.3f}, beta_CD_com={pf2['beta_CDL']:+.3f} (beta_CD_AGN={pf2['beta_CDL']-2*pf2['kappa_G']:+.3f}); BLL beta_nuL={pb2['beta_nuL']:+.3f}, beta_CDL={pb2['beta_CDL']:+.3f}")
    print(f"            M2 jet-frame slopes (cont p=3): FSRQ beta_nuL={pf2c['beta_nuL']:+.3f}, beta_CD_com={pf2c['beta_CDL']:+.3f} (beta_CD_AGN={pf2c['beta_CDL']-2*pf2c['kappa_G']:+.3f}); BLL beta_nuL={pb2c['beta_nuL']:+.3f}, beta_CDL={pb2c['beta_CDL']:+.3f}")
    print(f"            MC convergence (1M -> 2M): all_Ls {c1m['all_Ls']:+.4f} -> {c2m['all_Ls']:+.4f}, G_cls {c1m['G_cls']:.1f} -> {c2m['G_cls']:.1f}")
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
        for script in ('part1_eiv_analysis.py', 'part2_forward_population.py'):
            cmd = [sys.executable, os.path.join(ROOT, script)]
            print(f"\n>>> Running {' '.join(cmd)} ...", flush=True)
            subprocess.run(cmd, cwd=ROOT, env=env, check=True)
        print(f"\nFull pipeline completed in {time.time() - t0:.1f} s.", flush=True)

    verify_outputs()

if __name__ == '__main__':
    main()
