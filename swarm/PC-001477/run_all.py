#!/usr/bin/env python3
"""
Master self-contained reproduction script for PC-001477:
  Role of sub-kelvin inhomogeneity in heat transport of EtMe3Sb[Pd(dmit)2]2.

Run command (single-threaded, < 500 MB RAM, ~7 min wall time):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
      python3 run_all.py && \
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
      python3 subkelvin_thresholds_check.py

Executes all three modules sequentially, asserts all exact analytical/limiting-case
checks, prints headline quantitative tables, and writes:
  summary_results.json
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

from nmr_inhomogeneity import run_module1
from spinon_localization import run_module2
from phonon_transport_bte import run_module3


def main():
    t0 = time.time()
    print("=== PC-001477 Master Reproduction Suite ===", flush=True)

    print("\n[1/3] Running Module 1: NMR stretched-exponential inversion & exact local Korringa calibration...", flush=True)
    m1 = run_module1()
    q06 = m1["levy_inversion"]["quantiles_by_beta"]["0.60"]
    av = m1["algorithmic_verification"]
    print(f"  Levy beta=0.5 err={m1['levy_inversion']['beta_0.5_max_rel_err']:.2e}, "
          f"beta=0.6 Laplace err={m1['levy_inversion']['beta_0.6_max_laplace_abs_err']:.2e}", flush=True)
    print(f"  RGF single-E vs ED L=16 err={av['rgf_single_E_vs_dense_L16_max_rel_err']:.2e}, "
          f"trap-E Nq=65 err={av['trap_quadrature_convergence_L16'][-1]['max_rel_err_W_i']:.2e}, "
          f"TRS err={av['trs_twist_identity_max_abs_err']:.2e}", flush=True)
    print(f"  beta=0.60 rate spread: IQR={q06['iqr_75_25']:.2f}, 90/10={q06['decile_90_10']:.2f}, "
          f"95/5={q06['ratio_95_05']:.1f}, sigma_lnW={q06['sigma_lnW_exact']:.3f}", flush=True)
    for gk in ["gamma_0.004", "gamma_0.008", "gamma_0.015", "gamma_0.027"]:
        v = m1["calibrated_W_for_beta_0.60"][gk]
        print(f"  Korringa {gk}: SFS W_site(0.008/0.002/0)={v['sfs_onsite_eta0.008']:.3f}/{v['sfs_onsite_eta0.002']:.3f}/{v['sfs_onsite_eta0.000']:.3f}, "
              f"W_bond={v['sfs_bond_eta0.008']:.3f}/{v['sfs_bond_eta0.002']:.3f}; "
              f"Dirac W_site={v['dirac_onsite_eta0.008']}, W_bond={v['dirac_bond_eta0.008']}", flush=True)
    print(f"  Macroscopic wall control (xi=1 um, w=5 a0, 10x contrast): beta={m1['macroscopic_wall_control'][1]['beta_eff_10x_contrast']:.5f}", flush=True)

    print("\n[2/3] Running Module 2: 2D spinon localization, domain walls, Landauer kappa_0/T & 10 T field check...", flush=True)
    m2 = run_module2()
    cb = m2["clean_band"]
    kd = m2["dirac_kubo_verification"][-1]
    print(f"  Dirac universal kappa_0/T: analytic xx={cb['kappa_dirac_univ_xx_mW_K2_cm']:.5f}, yy={cb['kappa_dirac_univ_yy_mW_K2_cm']:.5f} "
          f"(Kubo Nk={kd['Nk']}: {kd['kappa_xx_mW_K2_cm']:.5f}, {kd['kappa_yy_mW_K2_cm']:.5f}) mW/K^2/cm", flush=True)
    print(f"  Domain walls (xi=5 um): strong wall (-15%) T_wall={m2['macroscopic_walls']['wall_sweep'][1]['T_wall']:.4f} "
          f"-> kappa={m2['macroscopic_walls']['wall_sweep'][1]['kappa_xi5um']:.3f} mW/K^2/cm; "
          f"required T_wall(Fudan 0.004)={m2['macroscopic_walls']['required_T_wall_bounds']['Fudan_0.004_xi5um']:.2e}", flush=True)
    for tag in ["sfs_onsite", "sfs_bond", "dirac_onsite", "dirac_bond"]:
        rows = m2["localization_and_landauer"]["scaling_extrapolation_0.5um"][tag]
        print(f"  2D scaling {tag}: " + ", ".join(
            f"{list(r.values())[0]}->k64={r['kappa0_T_L64']:.4f},k(0.5um)={r['kappa0_T_at_0.5um']:.2e}" for r in rows
        ), flush=True)

    print("\n[3/3] Running Module 3: Spectral Callaway/BTE phonon transport, XRD & 10 T bounds, extrapolation audit...", flush=True)
    m3 = run_module3()
    v3 = m3["verification"]
    d3 = m3["dislocation_xrd_bound_debye"]
    df3 = m3["dislocation_xrd_bound_fujiyama"]
    print(f"  BTE limits: Debye err={v3['debye_boundary_max_rel_err']:.2e}, "
          f"quad(800->1600)={v3['quad_rel_diff_800_vs_1600']:.2e}", flush=True)
    print(f"  XRD dislocation exclusion (gamma_G=3): Debye {d3['by_gruneisen'][1]['ratio_to_XRD_random_bound']:.0f}x above XRD bound "
          f"(max allowed suppr {d3['max_suppression_pct_at_XRD_bound_gammaG3']:.3f}%); "
          f"Fujiyama v=1104 m/s {df3['by_gruneisen'][1]['ratio_to_XRD_random_bound']:.0f}x above bound "
          f"(max allowed {df3['max_suppression_pct_at_XRD_bound_gammaG3']:.3f}%)", flush=True)
    c1m = m3["phonon_decomposition_debye"]["Sherbrooke_C1_model_comparison"]
    print(f"  Sherbrooke C1 (0.08-5 K): boundary rms={c1m['boundary_only']['rms_rel_err']:.3f} (c={c1m['boundary_only']['c_eff_subkelvin']:.2f}), "
          f"pippard_dirty_spinon rms={c1m['pippard_dirty_spinon']['rms_rel_err']:.3f} (c={c1m['pippard_dirty_spinon']['c_eff_subkelvin']:.2f}, "
          f"ell_s={c1m['pippard_dirty_spinon']['implied_ell_s_nm']:.2f} nm), "
          f"soft_tls rms={c1m['soft_tls_plus_T2']['rms_rel_err']:.3f} (c={c1m['soft_tls_plus_T2']['c_eff_subkelvin']:.2f})", flush=True)
    att = m3["phonon_decomposition_debye"]["attribution_summary"]
    att_f = m3["phonon_decomposition_fujiyama"]["attribution_summary"]
    print(f"  Attribution (Debye / Fujiyama v=1104): #1 slow suppr={att['slow_#1_intrinsic_suppression_vs_clean_boundary']:.2f}x / {att_f['slow_#1_intrinsic_suppression_vs_clean_boundary']:.2f}x, "
          f"#1 cooling jump={att['same_crystal_#1_cooling_jump_ratio']:.2f}x / {att_f['same_crystal_#1_cooling_jump_ratio']:.2f}x, "
          f"C1 suppr={att['C1_total_suppression_vs_clean_boundary']:.1f}x / {att_f['C1_total_suppression_vs_clean_boundary']:.1f}x", flush=True)
    c1e = m3["extrapolation_bias_audit"]["Crystal_#1_slow"]
    print(f"  Extrapolation audit #1: linear a={c1e['linear_intercept_mW_K2_cm']:.3f} (rms={c1e['linear_rms']:.4f}) "
          f"vs a=0 power law c={c1e['zero_intercept_powerlaw_c']:.3f} (rms={c1e['zero_intercept_powerlaw_rms']:.4f}), "
          f"pure-phonon BTE spurious a={c1e['pure_phonon_BTE_spurious_linear_intercept']:.3f}", flush=True)

    summary = {
        "problem_id": "PC-001477",
        "module1_nmr": m1,
        "module2_spinon": m2,
        "module3_phonon": m3,
        "total_elapsed_s": time.time() - t0,
    }
    out_path = os.path.join(HERE, "summary_results.json")
    with open(out_path, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\nALL ASSERTIONS PASSED. Saved {out_path} in {summary['total_elapsed_s']:.1f} s.", flush=True)


if __name__ == "__main__":
    main()
