#!/usr/bin/env python3
"""
Master reproduction script for PC-008163:
  "What powers the rest-optical light of JWST Little Red Dots?"

Runs all five coupled physical + population-level statistical modules in sequence
with strict single-thread execution and writes all verified outputs to
submission/PC-008163/outputs/.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
    python3 submission/PC-008163/run_all.py
"""

import os
import time

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMBA_NUM_THREADS", "1")

import rt_atmosphere
import balmer_kinematics
import xray_transfer
import population_bounds
import joint_degeneracy


def main():
    base = os.path.dirname(os.path.abspath(__file__))
    t0 = time.time()

    print("[1/5] Running Module 1: Photospheric & Reprocessing Radiative Transfer...")
    r1 = rt_atmosphere.run_convergence_and_grid(base)
    print(f"      Done in {time.time()-t0:.1f}s | A-star D_B(4050/3550)={r1['astar_benchmark']['D_B_4050_3550']:.3f} "
          f"| Sun+26 Median tension={r1['flux_weighted_gravity_sun26'][0]['tension_sigma_hydrostatic']:.1f} sigma")

    t1 = time.time()
    print("[2/5] Running Module 2: Balmer Energetics, OI 8446, Kinematics & MC Electron Scattering...")
    r2 = balmer_kinematics.run_module2(base)
    s2 = r2["spectroscopic_lrd_summary"]
    print(f"      Done in {time.time()-t1:.1f}s | N_spec={s2['N_total']}, "
          f"frac(FWHM>v_esc,5000K)={s2['frac_FWHM_gt_vesc_5000K']:.3f}, "
          f"frac(FWHM>v_esc,7000K)={s2['frac_FWHM_gt_vesc_7000K']:.3f}")

    t2 = time.time()
    print("[3/5] Running Module 3: 3D Spherical MC X-Ray Photoelectric + Compton Transfer...")
    r3 = xray_transfer.run_module3(base)
    print(f"      Done in {time.time()-t2:.1f}s | Sacchi+25 thermal min logNH(Z=0.1)={r3['sacchi25_390Ms_tests'][0]['min_log_NH_spherical_BHstar']['Z_0.1']}")

    t3 = time.time()
    print("[4/5] Running Module 4: Cosmological GR-Instability & Soltan Remnant Bounds...")
    r4 = population_bounds.run_module4(base)
    print(f"      Done in {time.time()-t3:.1f}s | Akins+24 median dust shift={r4['median_delta_logL_dust_Akins24']:.3f} dex")

    t4 = time.time()
    print("[5/5] Running Module 5: Joint Multi-Observable Degeneracy Map & Mixture Posteriors...")
    r5 = joint_degeneracy.run_module5(base)
    print(f"      Done in {time.time()-t4:.1f}s | Total elapsed: {time.time()-t0:.1f}s")

    print("\n=== ALL 5 MODULES COMPLETE ===")
    print("Outputs written to:", os.path.join(base, "outputs"))


if __name__ == "__main__":
    main()
