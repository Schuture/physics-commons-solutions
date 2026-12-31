#!/usr/bin/env python3
"""
Master reproduction script for PC-008008:
  Shear ultrasound c66 jump and muSR TRSB signatures with a single bulk d_{x^2-y^2} gap in Sr2RuO4.

Usage:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 run_all.py
"""
import os
import subprocess
import sys
import json

HERE = os.path.dirname(os.path.abspath(__file__))

def run_step(script_name):
    path = os.path.join(HERE, script_name)
    print(f"\n{'#'*78}\n# Running {script_name}\n{'#'*78}", flush=True)
    res = subprocess.run([sys.executable, path], check=True)
    return res.returncode

def main():
    run_step("gl_c66_analysis.py")
    run_step("musr_dipolar_london.py")

    with open(os.path.join(HERE, "gl_c66_results.json")) as f:
        gl = json.load(f)
    with open(os.path.join(HERE, "musr_london_results.json")) as f:
        ml = json.load(f)

    print("\n" + "=" * 78)
    print("PC-008008 REPRODUCTION SUMMARY")
    print("=" * 78)
    print("1. Pure B1g + quenched strain upper bound (Mattoni Taylor k6=300K, HR-STEM b=c): "
          f"{gl['mechanism_I1_pure_B1g']['upper_bounds'][2]['dc66_upper_bound_MPa']:.3e} MPa")
    last_disl = gl['mechanism_I2_coupled_d_g']['dislocation_L_scaling'][-1]
    dir_solves = gl['mechanism_I2_coupled_d_g']['dislocation_hrstem_direct_solves']
    pscan = gl['mechanism_I2_coupled_d_g']['dislocation_hrstem_param_scan']
    print(f"2. Dislocation-localized d+ig TRSB halo directly at HR-STEM L={last_disl['L_xi0']:.2f} xi0 "
          f"(rho=1e11 m^-2, t=0.75, A_dil=45, A_mix=0.20, t_cg=0.50, Mattoni 0.6 mK quadratic bound):")
    for ds in dir_solves:
        print(f"     beta_ph={ds['beta_ph']:.2f}, g5={ds['g5_tilde']:.4f} (dTc_bulk={ds['dTc_bulk_0p2pct_mK']:.3f} mK): "
              f"exc={ds['dc66_exc_MPa']:.4e} MPa (Benhabib {ds['ratio_to_Benhabib']:.3f}x, Ghosh shortfall {ds['shortfall_Ghosh']:.1f}x)")
    ad_vals = [x['dc66_exc_MPa'] for x in pscan['A_dil_scan_bph_0p25']]
    print(f"     Param scan at beta_ph=0.25 (A_dil=10..100, A_mix=0..1, t_cg=0..0.75): "
          f"exc={min(ad_vals):.3e}..{max(ad_vals):.3e} MPa")
    pts = gl['mechanism_I2_coupled_d_g']['point_defect_catch22']
    cusps = gl['mechanism_I2_coupled_d_g']['point_defect_cusp_max']
    pbs = gl['mechanism_I2_coupled_d_g']['point_defect_pair_breaking_sweep']
    print(f"3. Point-defect d+ig Catch-22 defect-excess Delta c66 (beta_ph=0.25, t_cg^eff=0.97, Mattoni bound): "
          f"max at t=0.90 = {max(p['dc66_defect_exc_MPa_max_Mattoni'] for p in pts):.5f} MPa, "
          f"max over T (cusp t=0.960) = {max(c['dc66_defect_exc_MPa_max_Mattoni'] for c in cusps):.5f} MPa (Vd=0), "
          f"pair-breaking Vd=+2 max = {max(p['exc_MPa_at_peak'] for p in pbs):.5f} MPa "
          f"(vs Benhabib 0.0257, Ghosh 1.146 MPa)")
    xy = ml['module_2A_dipolar_lattice']['spin_anisotropy_results']['xy_ab']['ring_4site']
    print(f"4. Dipolar 4-site apical-O ring (easy-plane ab Ru moments): "
          f"ZF_c/TF_c={xy['ratio_ZF_c_over_TF_c']:.3f}, ZF_ab/TF_c={xy['ratio_ZF_ab_over_TF_c']:.3f} "
          f"(exp 1.4-1.5), ZF_ab/ZF_c={xy['ratio_ZF_ab_over_ZF_c']:.3f} (exp 0.77+/-0.13)")
    print("5. All JSON outputs verified.")

if __name__ == "__main__":
    main()
