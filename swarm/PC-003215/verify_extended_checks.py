#!/usr/bin/env python3
"""
verify_extended_checks.py
-------------------------
Fast (~45 s on 2 cores) companion stress-test script for PC-003215 on the converged
(260, 340) kinetic grid (`k_max=10`), using the refined adaptive B' search (`n_B_scan=28`)
and direct band-integrated primary high-energy comparisons (while also reporting conditional
monochromatic single-energy ratios).

Tests two critical boundary regimes:
  1. BL Lac at delta = 7.2 (Gomez+16 kinematic Doppler factor) across:
     - exact-peak geometry with varying p in {2.0, 2.5, 3.0}, gamma_min in {200, 300, 500},
       gamma_max in {500, 1000, 5000}, cooled_maxw, cooled_tk (t_esc = 10 R'/c), and
       uncooled static_tk;
     - Marscher uniform-sphere geometry (2.246x T_b dilution) with gamma_min=300 and cooled_tk.
  2. 3C 273 high-gamma_min (gamma_min=300) sensitivity to spectral index p in {2.0, 3.0}
     and upper cutoff gamma_max = 1000 (bridging broadband power laws to narrow pile-ups).

Writes: extended_checks.json (deterministic offline output).
"""
import json
import os
import time
from concurrent.futures import ProcessPoolExecutor

import stage2_kinetic_ssc as s2
import stage3_analysis as s3


def _run_one(job):
    label, src, delta, mode, p_inj, g_min, g_max, geom, t_esc = job
    gamma, dgamma, x_grid, dx_grid = s2.make_grids(260, 340, g_min=1.05, g_max=1e5, x_min=1e-15, x_max=1e6)
    r = s3.optimize_incoherent_model_at_delta(
        src, delta, gamma, dgamma, x_grid, dx_grid,
        mode=mode, p_inj=p_inj, g_min_inj=g_min, g_max_inj=g_max,
        geometry=geom, k_max=10, t_esc_factor=t_esc, n_B_scan=28,
        eval_mode="band_integrated"
    )
    if r is None:
        return label, {
            "source": src, "delta": delta, "mode": mode, "geometry": geom,
            "p_inj": p_inj, "g_min_inj": g_min, "g_max_inj": g_max, "t_esc_factor": t_esc,
            "solution_found": False, "viable": False,
        }
    he = r["he_eval"]
    mr = float(he["max_ratio"])
    return label, {
        "source": src, "delta": delta, "mode": mode, "geometry": geom,
        "p_inj": p_inj, "g_min_inj": g_min, "g_max_inj": g_max, "t_esc_factor": t_esc,
        "solution_found": True,
        "viable": bool(mr <= 1.0),
        "max_he_ratio": mr,
        "worst_band": he["worst_band"],
        "band_ratios": {k: float(v) for k, v in he["band_ratios"].items()},
        "mono_max_ratio": float(he["mono_max_ratio"]) if he["mono_max_ratio"] is not None else None,
        "mono_worst_band": he["mono_worst_band"],
        "B_G": float(r["B_G"]),
        "L_ic_over_L_syn": float(r["L_ic_over_L_syn"]),
        "U_e_over_U_B": float(r["U_e_over_U_B"]),
        "nu_syn_peak_GHz": float(r["nu_syn_peak_GHz"]),
        "submm_Jy": {k: float(v) for k, v in r["submm_Jy"].items()},
    }


def main():
    t0 = time.time()
    n_workers = max(1, min(2, int(os.environ.get("PC_WORKERS", "2"))))
    jobs = [
        # 1. BL Lac at delta=7.2 in exact-peak geometry
        ("BLLac_d7.2_exact_p2.0_g200_g5000",   "BL Lac", 7.2, "continuous_pl", 2.0, 200.0, 5000.0, "exact_peak", 1.0),
        ("BLLac_d7.2_exact_p3.0_g300_g5000",   "BL Lac", 7.2, "continuous_pl", 3.0, 300.0, 5000.0, "exact_peak", 1.0),
        ("BLLac_d7.2_exact_p2.5_g300_g1000",   "BL Lac", 7.2, "continuous_pl", 2.5, 300.0, 1000.0, "exact_peak", 1.0),
        ("BLLac_d7.2_exact_p2.5_g200_g500",    "BL Lac", 7.2, "continuous_pl", 2.5, 200.0, 500.0,  "exact_peak", 1.0),
        ("BLLac_d7.2_exact_p2.5_g500_g5000",   "BL Lac", 7.2, "continuous_pl", 2.5, 500.0, 5000.0, "exact_peak", 1.0),
        ("BLLac_d7.2_exact_cooled_maxw",       "BL Lac", 7.2, "cooled_maxw",   2.5, 50.0,  5000.0, "exact_peak", 1.0),
        ("BLLac_d7.2_exact_cooled_tk_t10",     "BL Lac", 7.2, "cooled_tk",     2.5, 50.0,  5000.0, "exact_peak", 10.0),
        ("BLLac_d7.2_exact_static_tk",         "BL Lac", 7.2, "static_tk",     2.5, 50.0,  5000.0, "exact_peak", 1.0),
        # 2. BL Lac at delta=7.2 in Marscher uniform-sphere geometry (2.246x T_b dilution)
        ("BLLac_d7.2_marscher_g300_g5000",     "BL Lac", 7.2, "continuous_pl", 2.5, 300.0, 5000.0, "marscher", 1.0),
        ("BLLac_d7.2_marscher_cooled_tk",      "BL Lac", 7.2, "cooled_tk",     2.5, 50.0,  5000.0, "marscher", 1.0),
        # 3. 3C 273 high-gamma_min sensitivity to p and gamma_max
        ("3C273_d15_exact_p2.0_g300_g5000",    "3C 273", 15.0, "continuous_pl", 2.0, 300.0, 5000.0, "exact_peak", 1.0),
        ("3C273_d15_exact_p3.0_g300_g5000",    "3C 273", 15.0, "continuous_pl", 3.0, 300.0, 5000.0, "exact_peak", 1.0),
        ("3C273_d15_exact_p2.5_g300_g1000",    "3C 273", 15.0, "continuous_pl", 2.5, 300.0, 1000.0, "exact_peak", 1.0),
        ("3C273_d12.6_exact_p2.5_g300_g1000",  "3C 273", 12.6, "continuous_pl", 2.5, 300.0, 1000.0, "exact_peak", 1.0),
        ("3C273_d12.6_exact_p3.0_g300_g5000",  "3C 273", 12.6, "continuous_pl", 3.0, 300.0, 5000.0, "exact_peak", 1.0),
    ]
    out = {"grid": [260, 340], "k_max": 10, "eval_mode": "band_integrated", "n_B_scan": 28, "checks": {}}
    if n_workers > 1:
        with ProcessPoolExecutor(max_workers=n_workers) as ex:
            for label, val in ex.map(_run_one, jobs):
                out["checks"][label] = val
                print(f"  {label:36s}: viable={val['viable']}, found={val['solution_found']}, "
                      f"band={val.get('max_he_ratio')}, mono={val.get('mono_max_ratio')}", flush=True)
    else:
        for job in jobs:
            label, val = _run_one(job)
            out["checks"][label] = val
            print(f"  {label:36s}: viable={val['viable']}, found={val['solution_found']}, "
                  f"band={val.get('max_he_ratio')}, mono={val.get('mono_max_ratio')}", flush=True)
    out["runtime_s"] = time.time() - t0
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "extended_checks.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {out_path} in {out['runtime_s']:.1f}s")


if __name__ == "__main__":
    main()
