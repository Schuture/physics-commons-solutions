#!/usr/bin/env python3
"""
Master 1D GTF suite for PC-015783:
  1. Conductivity calibration comparison across sigma_tilde in [0.01, 20.0]:
       - Harmonic (alpha=1.0, beta=0.75)  [Balberg+2002 / Yang+2024 / 2610.31881]
       - Harmonic (alpha=1.0, beta=0.90)  [matched LMFP beta only]
       - vdbT26   (alpha=0.5, beta=0.90)  [van den Bosch & Tokayer 2026 Eq. 27]
     vs exact Eq. (28)-(29) Table 2 fit of 2610.28890!
  2. Tidal truncation suite: r_t / r_s in {1, 2, 5, inf} using smooth taper
     (1 + r/r_t)^(-5) (2610.31881), across sigma_tilde in {0.05, 0.2, 0.5, 1.0, 2.0, 5.0}.
  3. Explicit GTF convergence tables in (n_shells, r_min, eps_u) — pushing
     one step beyond the relied-upon setting (n_shells=600, r_min=2e-4, eps_u=2.5e-4)!
  4. Static Hernquist baryonic potential check comparing GTF+Hernquist against
     BaryonicPSIDM (2611.27249) BM10_c and BM11_c parameter regimes!
  5. Saves compact JSON/NPZ outputs in results/ for
     downstream lensing projection and audit.

Max 2 worker processes when run in parallel, OMP_NUM_THREADS=1 inside each.
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gtf_solver as gtf
import lensing_utils as lu

OUT_DIR = Path(__file__).resolve().parent / "results"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def _compact_snap(s: dict) -> dict:
    return {
        "t_t0": float(s["t_t0"]),
        "rho0": float(s["rho0"]),
        "r_core": float(s["r_core"]),
        "v_core": float(s["v_core"]),
        "r_c": s["r_c"].tolist(),
        "rho": s["rho"].tolist(),
        "v": s["v"].tolist(),
    }


def _run_job(job: dict) -> dict:
    kind = job["kind"]
    t0 = time.time()
    kw = dict(
        sigma_tilde=job["sigma_tilde"],
        alpha=job["alpha"],
        beta=job["beta"],
        n_shells=job.get("n_shells", 300),
        r_min=job.get("r_min", 5e-4),
        r_max=job.get("r_max", 200.0),
        rt=job.get("rt", None),
        Mb=job.get("Mb", 0.0),
        rH=job.get("rH", 0.1),
        eps_u=job.get("eps_u", 1e-3),
        target_rhoc=job.get("target_rhoc", 1e5),
        max_t0=job.get("max_t0", 3000.0),
        max_steps=job.get("max_steps", 400000),
        save_rhoc_targets=job.get("save_rhoc_targets", [1e1, 1e2, 3e2, 1e3, 1e4]),
        save_tau_targets=job.get("save_tau_targets", [0.18, 0.5, 0.8, 1.0, 1.1, 1.2]),
        tau_t0_norm=job.get("tau_t0_norm", 451.35),
    )
    res = gtf.run_gtf(**kw)
    elapsed = time.time() - t0
    out = {
        "kind": kind,
        "key": job["key"],
        "elapsed_s": elapsed,
        "sigma_tilde": job["sigma_tilde"],
        "alpha": job["alpha"],
        "beta": job["beta"],
        "n_shells": kw["n_shells"],
        "r_min": kw["r_min"],
        "r_max": kw["r_max"],
        "rt": job.get("rt", None),
        "Mb": kw["Mb"],
        "rH": kw["rH"],
        "eps_u": kw["eps_u"],
        "steps": res["steps"],
        "reached_collapse": res["reached_collapse"],
        "t_end_t0": res["t_end_t0"],
        "rho0_min": res["rho0_min"],
        "t_max_core_t0": res["t_max_core_t0"],
        "tn_t0": {str(k): float(v) for k, v in res["tn_t0"].items()},
        "max_abs_dE_E0": res["max_abs_dE_E0"],
        "snap_min_core": _compact_snap(res["snap_min_core"]),
        "snap_final": _compact_snap(res["snap_final"]),
        "saved_rhoc": {str(k): _compact_snap(v) for k, v in res["saved_rhoc"].items()},
        "saved_tau": {str(k): _compact_snap(v) for k, v in res["saved_tau"].items()},
    }
    return out


def main():
    t_all = time.time()
    jobs = []

    # 1. Conductivity sweep (untruncated NFW, r_max=200 r_s)
    sig_grid = [0.01, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0, 10.0]
    models = [
        ("harm075", 1.0, 0.75),
        ("harm090", 1.0, 0.90),
        ("vdbt26", 0.5, 0.90),
    ]
    for mname, alpha, beta in models:
        for st in sig_grid:
            # Cap max_t0 cleanly so large sigma_tilde completes fast up to rho_c=1e4
            mt0 = 4000.0 if st >= 5.0 else 1500.0
            trho = 1e4 if st >= 5.0 else 1e5
            jobs.append({
                "kind": "cond_sweep",
                "key": f"{mname}_s{st}",
                "sigma_tilde": st,
                "alpha": alpha,
                "beta": beta,
                "n_shells": 300,
                "r_min": 5e-4,
                "r_max": 200.0,
                "eps_u": 1e-3,
                "target_rhoc": trho,
                "max_t0": mt0,
                "tau_t0_norm": 451.3517,  # 2610.31881 Eq. 1 tau=t/t_c (C=0.75)
                "save_tau_targets": [0.18, 0.5, 0.8, 0.95, 1.0, 1.1, 1.2],
            })

    # 2. Tidal truncation suite: rt/rs in {1, 2, 5, inf}
    for rt in [1.0, 2.0, 5.0]:
        for mname, alpha, beta in [("harm075", 1.0, 0.75), ("vdbt26", 0.5, 0.90)]:
            for st in [0.05, 0.2, 0.5, 1.0, 2.0, 5.0]:
                jobs.append({
                    "kind": "tidal",
                    "key": f"{mname}_rt{rt}_s{st}",
                    "sigma_tilde": st,
                    "alpha": alpha,
                    "beta": beta,
                    "rt": rt,
                    "n_shells": 300,
                    "r_min": 5e-4,
                    "r_max": max(50.0, 30.0 * rt),
                    "eps_u": 1e-3,
                    "target_rhoc": 1e5,
                    "max_t0": 2500.0,
                    "tau_t0_norm": 451.3517,
                    "save_tau_targets": [0.18, 0.5, 0.8, 1.0, 1.1],
                })

    # 3. Convergence table (at sigma_tilde = 0.2 and 1.0, vdbT26; pushing one step beyond relied-upon!)
    conv_cfgs = [
        ("n150", 150, 5e-4, 200.0, 1e-3),
        ("n300", 300, 5e-4, 200.0, 1e-3),
        ("n600", 600, 5e-4, 200.0, 1e-3),
        ("rmin2e3", 300, 2e-3, 200.0, 1e-3),
        ("rmin2e4", 300, 2e-4, 200.0, 1e-3),
        ("rmax400", 300, 5e-4, 400.0, 1e-3),
        ("eps2e3", 300, 5e-4, 200.0, 2e-3),
        ("eps5e4", 300, 5e-4, 200.0, 5e-4),
        ("eps25e5", 300, 5e-4, 200.0, 2.5e-4),
    ]
    for st in [0.2, 1.0]:
        for cname, ns, rmin, rmax, eu in conv_cfgs:
            jobs.append({
                "kind": "conv",
                "key": f"conv_{cname}_s{st}",
                "sigma_tilde": st,
                "alpha": 0.5,
                "beta": 0.90,
                "n_shells": ns,
                "r_min": rmin,
                "r_max": rmax,
                "eps_u": eu,
                "target_rhoc": 1e5,
                "max_t0": 1500.0,
                "tau_t0_norm": 451.3517,
                "save_tau_targets": [0.18, 0.8, 1.0],
            })

    # 4. Baryonic static Hernquist potential suite (subhalo-scaled + BM10_c / BM11_c!)
    # Recall code units: M_s = 4 pi, r_s = 1, rho_s = 1.
    # For BaryonicPSIDM BM10_c: rhoH/rhoss = 237314011.448/36977584.436 = 6.4178, rH/rss = 1.40526/3.8 = 0.3698
    # Mb = 2 pi rhoH rH^3 -> Mb/M_s = 0.5 * (rhoH/rhos) * (rH/rs)^3 -> Mb_code = 2 pi * (rhoH/rhos) * (rH/rs)^3
    bary_cases = [
        ("dmo_ref", 0.0, 0.1, 0.2),
        ("dwarf_weak_mb005_r02", 0.05 * 4.0 * math.pi, 0.2, 0.2),
        ("dwarf_compact_mb005_r005", 0.05 * 4.0 * math.pi, 0.05, 0.2),
        ("dwarf_strong_mb02_r01", 0.20 * 4.0 * math.pi, 0.1, 0.2),
        ("BM10_c_s05", 2.0 * math.pi * (237314011.448 / 36977584.43603558) * (1.4052631578947368 / 3.8) ** 3, 1.4052631578947368 / 3.8, 0.5),
        ("BM11_c_s05", 2.0 * math.pi * (616590000.0 / 11700000.0) * (0.7 / 7.0) ** 3, 0.7 / 7.0, 0.5),
        ("BM10_c_s02", 2.0 * math.pi * (237314011.448 / 36977584.43603558) * (1.4052631578947368 / 3.8) ** 3, 1.4052631578947368 / 3.8, 0.2),
        ("BM11_c_s02", 2.0 * math.pi * (616590000.0 / 11700000.0) * (0.7 / 7.0) ** 3, 0.7 / 7.0, 0.2),
        ("BM10_c_s02348_nfw", 2.0 * math.pi * (237314011.448 / 36977584.43603558) * (1.4052631578947368 / 3.8) ** 3, 1.4052631578947368 / 3.8, 8.0 / ((1.0 / (36977584.43603558 * 3.8)) * 4.78833e9)),
    ]
    for bname, Mb_v, rH_v, st in bary_cases:
        jobs.append({
            "kind": "baryon",
            "key": bname,
            "sigma_tilde": st,
            "alpha": 0.5,
            "beta": 0.90,
            "Mb": Mb_v,
            "rH": rH_v,
            "n_shells": 300,
            "r_min": 5e-4,
            "r_max": 200.0,
            "eps_u": 1e-3,
            "target_rhoc": 1e5,
            "max_t0": 1500.0,
            "tau_t0_norm": 451.3517,
            "save_tau_targets": [0.1073, 0.18, 0.5, 0.8, 1.0],
        })

    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=2)
    args = ap.parse_args()
    print(f"Launching {len(jobs)} GTF runs on {args.workers} workers...")
    results = {}
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        for out in ex.map(_run_job, jobs):
            results[out["key"]] = out
            t3 = out["tn_t0"].get("3", float("nan"))
            t4 = out["tn_t0"].get("4", float("nan"))
            print(
                f"  [{out['kind']:10s}] {out['key']:28s}  t3/t0={t3:7.2f}  t4/t0={t4:7.2f}  "
                f"rho_min={out['rho0_min']:6.3f}  |dE/E|={out['max_abs_dE_E0']:.2e}  {out['elapsed_s']:.1f}s",
                flush=True,
            )

    # Save full profiles compactly (only snapshots + metadata)
    out_path = OUT_DIR / "gtf_suite.json"
    with open(out_path, "w") as f:
        json.dump(results, f)
    print(f"\nSaved {len(results)} GTF runs to {out_path} ({out_path.stat().st_size/1e6:.2f} MB) in {time.time()-t_all:.1f}s")


if __name__ == "__main__":
    main()
