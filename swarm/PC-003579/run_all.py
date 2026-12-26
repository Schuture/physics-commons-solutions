#!/usr/bin/env python3
"""
End-to-end reproducible driver for PC-003579:
  Part I:   2+1D Landau-level large-N field theory of bidirectional charge-2e PDW bosons
  Part II:  Exact 2D Matsubara/real-frequency self-energy, Luttinger count & nodal-antinodal dichotomy
  Part III: Converged Peierls Hofstadter RGF + Onsager-DSL quantum oscillations, LK damping & field onset

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
      python3 submission/PC-003579/run_all.py
"""
import json
import os
import subprocess
import sys
import time


def main():
    t0 = time.time()
    base_dir = os.path.dirname(os.path.abspath(__file__))
    code_dir = os.path.join(base_dir, 'code')
    data_dir = os.path.join(base_dir, 'data')
    os.makedirs(data_dir, exist_ok=True)

    env = os.environ.copy()
    for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
        env[k] = '1'
    env['PC003579_OUTDIR'] = data_dir

    scripts = [
        'part1_boson_landau_field_theory.py',
        'part2_fermion_self_energy_luttinger.py',
        'part3_hofstadter_qo_damping.py',
    ]
    for sc in scripts:
        print(f'\n==================== RUNNING {sc} ====================', flush=True)
        ts = time.time()
        proc = subprocess.run([sys.executable, os.path.join(code_dir, sc)], env=env, check=True)
        assert proc.returncode == 0
        print(f'[{sc} finished in {time.time() - ts:.1f} s]', flush=True)

    # Automated sanity & theorem assertions on produced JSON outputs
    with open(os.path.join(data_dir, 'part1_results.json')) as f:
        p1 = json.load(f)
    with open(os.path.join(data_dir, 'part2_results.json')) as f:
        p2 = json.load(f)
    with open(os.path.join(data_dir, 'part3_results.json')) as f:
        p3 = json.load(f)

    # Part I assertions
    for r in p1['universal_channel_ratios']:
        assert 0.5 < r['Pi_4e_over_Pi_CDW'] < 1.0, f"4e/CDW bound violated: {r}"
    for a in p1['anisotropic_4e_LLL']:
        assert a['convergence']['64']['err'] < 1e-12, f"Anisotropic 4e theorem err: {a}"
    for k in p1['kappa_gamma_LLL_scan']:
        if k['gamma_over_M0'] == 0.0:
            assert abs(k['ratio_4e_over_CDW'] - k['exact_formula_gamma0']) < 1e-6
    for row in p1['largeN_field_evolution']['sweep_B_quantum_vortex_tail']:
        if row['ordered_CDW']:
            assert row['delta_F'] < row['delta_F_uni'] < 0.0

    # Part II assertions
    assert p2['bdg_static_limit_check']['convergence_sigma_q']['0.0025']['rel_err'] < 2e-3
    assert p2['ordered_PDW_DSL_1906_01656_benchmark']['single_gapless_pocket_verified'] is True
    for lbl in ('Delta_b_15meV', 'Delta_b_2.5meV'):
        r = p2['self_energy_regimes'][lbl]
        assert r['matsubara_crosscheck_T1K']['rel_diff_TIP'] < 1e-6
        assert r['thresholds']['pocket_global_min_Omega_th_meV'] > 70.0
        g15 = [g['Gamma_TIP_meV'] for g in r['Gamma_vs_T'] if g['T_K'] == 15.0][0]
        assert g15 < 1e-15

    # Part III assertions
    qo = p3['hofstadter_QO_and_LK']
    assert qo['Hofstadter_vs_Onsager_rel_diff'] < 0.005
    conv_lx = p3['hofstadter_rgf_convergence']['Lx_at_B25T_T1K']
    assert abs(conv_lx['420'] - conv_lx['620']) / abs(conv_lx['620']) < 1e-6
    assert abs(qo['Hofstadter_PDW_vestigial_CDW']['lowT_LK_slope_vs_X2'] - 1.0 / 6.0) < 0.015
    assert abs(qo['Onsager_PDW_vestigial_CDW']['lowT_LK_slope_vs_X2'] - 1.0 / 6.0) < 0.015
    assert qo['Hofstadter_BPT_over_PDW_at_T0'] < 0.01
    env30 = [e for e in p3['field_onset_envelope_ModelB'] if abs(e['B_T'] - 30.0) < 1e-6][0]
    assert env30['R_tot_PDW_vestigialCDW_pinned150'] / env30['R_tot_uniform_dSC_BPT'] > 150.0

    print(f'\nALL ASSERTIONS PASSED! Total end-to-end runtime: {time.time() - t0:.1f} s')


if __name__ == '__main__':
    main()
