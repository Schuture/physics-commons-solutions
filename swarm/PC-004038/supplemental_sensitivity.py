#!/usr/bin/env python3
"""
supplemental_sensitivity.py — Fast (~60 s on 2 cores) 10-seed (100,000-seed/variant)
supplemental sensitivity study on M2b_photo_shell_Kiyuna (eta_p = 0) quantifying:
  1. Enforcing Kiyuna (2026)'s stricter dynamical BH-trapping capture criterion (Eqs. 29-32,
     v_eff = max(v_rel, v_esc)) alone and combined with Eq. (24) clump-lifetime cap
     (T <= 6500 K) and Eq. (5) mass-doubling reservoir (M_cl >= M_BH).
  2. Turbulent gas motion / relative velocity scaling (v_rel scaled 0.5x and 2.0x).
  3. Surrounding-star supernova feedback scaling (external SN rate 0x and 3x).

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
      PC004038_WORKERS=2 python3 supplemental_sensitivity.py
"""
import json
import os
import time
from concurrent.futures import ProcessPoolExecutor

import pop3_population_study as pps

BASE_DIR = os.path.dirname(os.path.abspath(__file__))


def main():
    t0 = time.time()
    n_workers = max(1, min(2, int(os.environ.get("PC004038_WORKERS", str(min(2, os.cpu_count() or 1))))))
    seeds = pps.SENS_SEEDS_10
    base = dict(n_seeds=10000, n_steps=pps.BASELINE_N_STEPS, model="M2b_photo_shell_Kiyuna", eps_0_ref=0.10, spin_mode="fixed_0.68", eta_wind_p=0.0, bh_evac_mode="physical")

    specs = [
        ("M2b_Kiyuna_vesc_capture",   {**base, "kiyuna_strict_mode": "vesc_only"},  seeds),
        ("M2b_Kiyuna_full_3cond",     {**base, "kiyuna_strict_mode": "full_3cond"}, seeds),
        ("M2b_Kiyuna_vel_0.5x",       {**base, "vel_scale": 0.5},                   seeds),
        ("M2b_Kiyuna_vel_2.0x",       {**base, "vel_scale": 2.0},                   seeds),
        ("M2b_Kiyuna_extSN_0x",       {**base, "ext_sn_scale": 0.0},                seeds),
        ("M2b_Kiyuna_extSN_3x",       {**base, "ext_sn_scale": 3.0},                seeds),
    ]
    with ProcessPoolExecutor(max_workers=n_workers) if n_workers > 1 else pps._DummyExec() as ex:
        res = pps.run_multiseed_batch(specs, executor=(ex if n_workers > 1 else None))

    out_path = os.path.join(BASE_DIR, "supplemental_sensitivity.json")
    with open(out_path, "w") as fp:
        json.dump(res, fp, indent=2)
    print(f"[PC-004038] Supplemental sensitivity complete in {time.time()-t0:.1f}s -> {out_path}")
    for k, v in res.items():
        p10 = v["snapshots_pooled"]["z10"]
        r10 = v["per_10k_realization_stats"]["z10"]
        print("%-26s: f_SE=%.3f%% [%.3f,%.3f]  f_x2=%.3f%% [%.3f,%.3f]  Mmax_med=%.0f [%.0f..%.0f]  duty=%.2e" % (
            k, p10["f_SE_ever"]*100, p10["f_SE_ever_ci95"][0]*100, p10["f_SE_ever_ci95"][1]*100,
            p10["f_doubled"]*100, p10["f_doubled_ci95"][0]*100, p10["f_doubled_ci95"][1]*100,
            r10["M_final_max_Msun"]["median"], r10["M_final_max_Msun"]["min"], r10["M_final_max_Msun"]["max"],
            p10["duty_cycle_SE_all"]
        ))


if __name__ == "__main__":
    main()
