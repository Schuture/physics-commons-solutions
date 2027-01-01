"""
Master deterministic offline reproduction script for PC-004789:
  Weak GeV Cascades and Tentative Pair Halos from EBL-Attenuated TeV Blazars.

Run command (100% offline; set PC4789_WORKERS=1 or 2 for bit-for-bit identical output):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
    python3 -u run_all.py

Outputs:
  results_summary.json (in the script directory)
"""
import os
import sys
import json
import time
from concurrent.futures import ProcessPoolExecutor

# Ensure script directory is on sys.path regardless of working directory
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)

from cascade_mc import CascadeEngine
from analysis_populations import (
    run_benchmarks_and_limiting_cases,
    run_analysis_A_tension_resolution,
    run_analysis_B_lld_plasma,
    run_analysis_C_discriminants,
    run_analysis_D_convergence_and_ebl,
)


def _run_sec_B(_):
    t_sec = time.time()
    eng_s21 = CascadeEngine("saldana21", E_split_tev=0.00045)
    res = run_analysis_B_lld_plasma(eng_s21)
    print(f"--> Section B finished in {time.time() - t_sec:.1f} s", flush=True)
    return res


def _run_sec_CD(_):
    t_sec = time.time()
    eng_s21 = CascadeEngine("saldana21", E_split_tev=0.00045)
    eng_d11 = CascadeEngine("dominguez11", E_split_tev=0.00045)
    eng_f17 = CascadeEngine("fran17", E_split_tev=0.00045)
    res_c = run_analysis_C_discriminants(eng_s21)
    print(f"--> Section C finished in {time.time() - t_sec:.1f} s", flush=True)
    t_d = time.time()
    res_d = run_analysis_D_convergence_and_ebl(eng_s21, eng_d11, eng_f17)
    print(f"--> Section D finished in {time.time() - t_d:.1f} s", flush=True)
    return res_c, res_d


def main():
    t0 = time.time()
    n_workers = max(1, min(2, int(os.environ.get("PC4789_WORKERS", "1"))))
    print("=" * 78)
    print(f"PC-004789: Two-Population 3D Cascade, Jet-Geometry & Self-Consistent LLD Suite (workers={n_workers})")
    print("=" * 78)

    eng_s21 = CascadeEngine("saldana21", E_split_tev=0.00045)
    eng_d11 = CascadeEngine("dominguez11", E_split_tev=0.00045)
    eng_f17 = CascadeEngine("fran17", E_split_tev=0.00045)
    print(f"Initialized 3 EBL+BW+KN engines (Saldana21, Dominguez11, Fran17) in {time.time()-t0:.2f} s")

    results = {}

    t_sec = time.time()
    results["section0_benchmarks"] = run_benchmarks_and_limiting_cases(eng_s21, eng_d11, n_workers=n_workers)
    print(f"--> Section 0 finished in {time.time() - t_sec:.1f} s")

    t_sec = time.time()
    results["sectionA_tension"] = run_analysis_A_tension_resolution(eng_s21, eng_d11, n_workers=n_workers)
    print(f"--> Section A finished in {time.time() - t_sec:.1f} s")

    if n_workers >= 2:
        t_bcd = time.time()
        with ProcessPoolExecutor(max_workers=2) as ex:
            fut_b = ex.submit(_run_sec_B, None)
            fut_cd = ex.submit(_run_sec_CD, None)
            results["sectionB_lld_plasma"] = fut_b.result()
            results["sectionC_discriminants"], results["sectionD_convergence_ebl"] = fut_cd.result()
        print(f"--> Sections B+C+D finished concurrently in {time.time() - t_bcd:.1f} s")
    else:
        t_sec = time.time()
        results["sectionB_lld_plasma"] = run_analysis_B_lld_plasma(eng_s21)
        print(f"--> Section B finished in {time.time() - t_sec:.1f} s")

        t_sec = time.time()
        results["sectionC_discriminants"] = run_analysis_C_discriminants(eng_s21)
        print(f"--> Section C finished in {time.time() - t_sec:.1f} s")

        t_sec = time.time()
        results["sectionD_convergence_ebl"] = run_analysis_D_convergence_and_ebl(eng_s21, eng_d11, eng_f17)
        print(f"--> Section D finished in {time.time() - t_sec:.1f} s")

    total_s = time.time() - t0
    results["meta"] = {
        "runtime_seconds": round(total_s, 2),
        "workers": n_workers,
        "default_ebl": "saldana21",
        "ebl_brackets": ["saldana21", "dominguez11", "fran17"],
    }

    out_path = os.path.join(SCRIPT_DIR, "results_summary.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print("\n" + "=" * 78)
    print(f"PC-004789 FULL SUITE COMPLETE in {total_s:.1f} s -> {out_path}")
    print("=" * 78)


if __name__ == "__main__":
    main()
