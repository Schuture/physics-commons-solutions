#!/usr/bin/env python3
"""
End-to-end reproducible driver for PC-003579:
  Part I:   2+1D Landau-level large-N field theory of bidirectional charge-2e PDW bosons
  Part II:  Exact 2D Matsubara/real-frequency self-energy, Luttinger count & nodal-antinodal dichotomy
  Part III: Converged Peierls Hofstadter RGF + Onsager-DSL quantum oscillations, LK damping & field onset

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
      python3 run_all.py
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

    # Point 1 & Point 2 automated assertions
    kb = p1['allLL_kappa_and_bounds']
    for rc in kb['residue_formula_checks']:
        assert rc['cdw_err'] < 1e-13 and rc['4e_err'] < 1e-13
    ce12 = kb['counterexample_B12T_g1.5']
    assert abs(ce12['g_cdw_Pi_CDW_sym'] - 0.8283) < 1e-3
    assert abs(ce12['g_4e_Pi_4e_sym'] - 1.0884) < 1e-3
    cd = p1['coupled_cdw_4e_phase_diagram']
    vlv = cd['vortex_lattice_verification']
    assert vlv['pi4e_allLL_N8_bloch_vs_exact_diff'] < 1e-11
    assert vlv['matched_tail_deriv_rel_err'] < 1e-5
    assert abs(vlv['beta_A_triangular'] - 1.159595) < 1e-4
    # Verify pure 4e never wins across all Model B slices
    for b_key, sl in cd['modelB_coupling_slices'].items():
        for geom in ('triangular', 'flat_band'):
            for pt in sl[geom]:
                assert not pt['phase'].startswith('pure_4e'), f"Unexpected pure_4e at B={b_key}: {pt}"
    # Verify g4e/gcdw = 0.05 stays purely vestigial (rho_2e == 0) across 14..60 T in triangular lattice (including 22 T bottleneck)
    sw005_tri = {pt['B_T']: pt for pt in cd['modelB_fixed_coupling_sweeps']['0.05']['triangular']}
    for pt in sw005_tri.values():
        assert pt['rho_2e'] == 0.0, f"Unexpected 2e condensation at g4e/gcdw=0.05: {pt}"
    assert sw005_tri[22.0]['E_Bog_min_meV'] > 0.14
    # Verify g4e/gcdw = 0.10 condenses 2e PDW across 16..35 T (sweep) / ~15.2..38.0 T (continuous) in triangular lattice
    sw010_tri = {pt['B_T']: pt for pt in cd['modelB_fixed_coupling_sweeps']['0.1']['triangular']}
    for b_cond in (16.0, 18.0, 20.0, 22.0, 24.0, 30.0, 35.0):
        assert sw010_tri[b_cond]['phase'] == 'COEX_2e_cond' and sw010_tri[b_cond]['rho_2e'] > 0.0
    for b_vest in (14.0, 40.0, 45.0):
        assert sw010_tri[b_vest]['phase'] == 'COEX_vestigial' and sw010_tri[b_vest]['rho_2e'] == 0.0
    for b_pure in (50.0, 60.0):
        assert sw010_tri[b_pure]['phase'] == 'pure_CDW' and sw010_tri[b_pure]['rho_2e'] == 0.0
    w010 = cd['modelB_g0.10_2e_window_tri']
    assert 15.0 < w010['B_2e_lo_T'] < 15.6 and 37.5 < w010['B_2e_hi_T'] < 38.2
    # Verify pure-CDW light-branch closing at gamma = 0 (14..50 T) and continuous melting before closing at B = 60 T
    b_map = {r['B_T']: r for r in kb['modelB_field_bounds']}
    assert abs(b_map[14.0]['kappa_2e_CDW_meV'] - 9.0966) < 1e-2
    assert abs(b_map[20.0]['kappa_2e_CDW_meV'] - 5.3293) < 1e-2
    assert abs(b_map[30.0]['kappa_2e_CDW_meV'] - 6.4715) < 1e-2
    assert abs(b_map[50.0]['kappa_2e_CDW_meV'] - 13.0597) < 1e-2
    assert b_map[60.0]['kappa_2e_CDW_meV'] is None
    assert abs(b_map[60.0]['kappa_melt_CDW_meV'] - 29.4506) < 1e-2
    assert abs(b_map[60.0]['M_minus_min_CDW_meV'] - 4.6864) < 0.05
    # Verify bidirectional coexistence beats unidirectional coexistence at B = 20 T
    for rg_s in ('0.05', '0.1'):
        bvu = cd['bidirectional_vs_unidirectional_B20T'][rg_s]
        assert bvu['delta_F_bi'] < 2.0 * bvu['delta_F_uni'] < 0.0
    # Verify finite-gamma LLL crossings, logarithmic tadpole slope, and all-LL finite-gamma B=20 T check
    kgc = p1['kappa_gamma_LLL_crossings']
    assert kgc['finite_gamma_log_tadpole_check']['rel_err'] < 1e-3
    ag20 = kgc['allLL_finite_gamma_B20T']
    assert ag20['closed_form_vs_quad_cdw_err'] < 1e-13 and ag20['closed_form_vs_quad_4e_err'] < 1e-13
    # Verify exact first-shell spatially inhomogeneous vortex-lattice check at B = 20 T
    inh = cd['inhomogeneous_vortex_lattice_B20T']
    assert inh['bloch_W_verification']['hermiticity_err'] < 1e-15
    assert inh['bloch_W_verification']['tr2_err'] < 1e-15
    assert abs(inh['stationarity_check_rg0.05']['dF_dm1']) < 1e-7
    assert abs(inh['stationarity_check_rg0.05']['dF_ds1']) < 1e-7
    assert inh['tri_vs_sq_optimized']['0.03']['F_tri_minus_F_sq'] < 0.0
    assert inh['tri_vs_sq_optimized']['0.05']['F_tri_minus_F_sq'] < 0.0
    assert inh['r_2e_tri_inhom'] > 0.0552 and inh['r_2e_sq_inhom'] > 0.0381

    # Part II assertions
    assert p2['bdg_static_limit_check']['convergence_sigma_q']['0.0025']['rel_err'] < 2e-3
    assert p2['ordered_PDW_DSL_1906_01656_benchmark']['single_gapless_pocket_verified'] is True
    for lbl in ('Delta_b_15meV', 'Delta_b_2.5meV', 'Coex_Ebog_0.28meV'):
        r = p2['self_energy_regimes'][lbl]
        tol_m = 1e-4 if lbl == 'Coex_Ebog_0.28meV' else 1e-6
        assert r['matsubara_crosscheck_T1K']['rel_diff_TIP'] < tol_m
        assert r['thresholds']['pocket_global_min_Omega_th_meV'] > 70.0
        g15 = [g['Gamma_TIP_meV'] for g in r['Gamma_vs_T'] if g['T_K'] == 15.0][0]
        assert g15 < 1e-15
    assert p2['coexistence_bogoliubov_checks']['two_branch_Bogoliubov_B20T_g0.05']['Gamma_TIP_15K_meV'] < 1e-15
    assert p2['coexistence_bogoliubov_checks']['single_branch_0.05meV']['Gamma_TIP_15K_meV'] < 1e-15

    # Part III assertions
    qo = p3['hofstadter_QO_and_LK']
    assert qo['Hofstadter_vs_Onsager_rel_diff'] < 0.005
    conv_lx = p3['hofstadter_rgf_convergence']['Lx_at_B25T_T1K']
    assert abs(conv_lx['420'] - conv_lx['620']) / abs(conv_lx['620']) < 1e-6
    assert abs(qo['Hofstadter_PDW_vestigial_CDW']['lowT_LK_slope_vs_X2'] - 1.0 / 6.0) < 0.015
    assert abs(qo['Hofstadter_PDW_coex_CDW_4e_1loop']['lowT_LK_slope_vs_X2'] - 1.0 / 6.0) < 0.015
    assert abs(qo['Onsager_PDW_vestigial_CDW']['lowT_LK_slope_vs_X2'] - 1.0 / 6.0) < 0.015
    assert abs(qo['Onsager_PDW_coex_CDW_4e_1loop']['lowT_LK_slope_vs_X2'] - 1.0 / 6.0) < 0.015
    assert qo['Hofstadter_BPT_over_PDW_at_T0'] < 0.01
    env30 = [e for e in p3['field_onset_envelope_ModelB'] if abs(e['B_T'] - 30.0) < 1e-6][0]
    assert env30['R_tot_PDW_vestigialCDW_pinned150'] / env30['R_tot_uniform_dSC_BPT'] > 150.0

    print(f'\nALL ASSERTIONS PASSED! Total end-to-end runtime: {time.time() - t0:.1f} s')


if __name__ == '__main__':
    main()
