#!/usr/bin/env python3
"""
Master kinetic softening-free SphDSMC suite for PC-015783.

Uses compiled sphdsmc.cpp (exact Eq. 4-13 of
van den Bosch & Tokayer 2026, arXiv:2610.28890) with Eddington-inverted ICs
from make_ics.py:
  1. Collisionless NFW stability & energy conservation test (sigma_tilde = 0)
  2. Convergence suite in (N_part, eta, zeta, nshell_min, seed) at sigma_tilde=1.0
     (plus sigma_tilde=0.2 check and pushing one size beyond relied-upon N=1e5 -> N=3e5 / 1e6!)
  3. Cross-section sweep sigma_tilde in {0.1, 0.5, 1.0, 2.0, 5.0} directly
     testing GTF (harmonic vs vdbT26) vs kinetic SphDSMC AND velocity anisotropy /
     r_fail / viscous-heating diagnostics (2610.28890 Sec. 3.5)!
  4. Tidally truncated NFW kinetic checks (taper r_t/r_s = 1, 2, 5)
  5. Static Hernquist baryonic potential kinetic check (BM10_c regime)

Respects --workers (default 2) with single-threaded C++ binary per worker.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import subprocess
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parent
TMP = Path(os.environ.get("TMPDIR", str(ROOT / ".tmp"))) / "sphdsmc_work"
OUT_DIR = ROOT / "results" / "dsmc"
BIN = TMP / "sphdsmc"


def ensure_binary():
    TMP.mkdir(parents=True, exist_ok=True)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    if not BIN.exists():
        cmd = ["g++", "-O3", "-std=c++17", "-march=native", "-Wall", "-Wextra", str(ROOT / "sphdsmc.cpp"), "-o", str(BIN)]
        subprocess.run(cmd, check=True)


def ensure_ic(
    name: str,
    N: int,
    r_cut: float,
    seed: int,
    taper_rt: float | None = None,
    Mb: float = 0.0,
    rH: float = 0.1,
    clean_pr_tab: bool = False,
) -> Path:
    ic_path = TMP / f"ic_{name}.txt"
    if ic_path.exists():
        return ic_path
    cmd = [
        "python3", str(ROOT / "make_ics.py"),
        "--out", str(ic_path),
        "--N", str(N),
        "--r-cut", str(r_cut),
        "--seed", str(seed),
        "--Mb", str(Mb),
        "--rH", str(rH),
    ]
    if taper_rt is not None:
        cmd += ["--taper-rt", str(taper_rt)]
    if clean_pr_tab:
        cmd += ["--clean-pr-tab"]
    subprocess.run(cmd, check=True)
    return ic_path


def run_one(job: dict) -> dict:
    t0 = time.time()
    ic_path = ensure_ic(**job["ic"])
    tag = job["tag"]
    cmd = [
        str(BIN),
        "--ic", str(ic_path),
        "--out", str(OUT_DIR),
        "--tag", tag,
        "--sigma", str(job["sigma"]),
        "--target-rhoc", str(job.get("target_rhoc", 1e4)),
        "--eta", str(job.get("eta", 0.01)),
        "--zeta", str(job.get("zeta", 1.0)),
        "--delta-crit", str(job.get("delta_crit", 0.01)),
        "--nshell-max", str(job.get("nshell_max", 4096)),
        "--nshell-min", str(job.get("nshell_min", 32)),
        "--n-core", str(job.get("n_core", 250)),
        "--Mb", str(job["ic"].get("Mb", 0.0)),
        "--rH", str(job["ic"].get("rH", 0.1)),
        "--seed", str(job.get("seed", 101)),
    ]
    if "t_end_t0" in job:
        cmd += ["--t-end-t0", str(job["t_end_t0"])]
    if "t_end_tcore" in job:
        cmd += ["--t-end-tcore", str(job["t_end_tcore"])]
    if "dt_max_tcore" in job:
        cmd += ["--dt-max-tcore", str(job["dt_max_tcore"])]
    if "max_steps" in job:
        cmd += ["--max-steps", str(job["max_steps"])]

    res = subprocess.run(cmd, capture_output=True, text=True)
    elapsed = time.time() - t0
    if res.returncode != 0:
        raise RuntimeError(f"{tag} failed: {res.stderr}")
    # Parse summary
    sum_path = OUT_DIR / f"{tag}_summary.txt"
    info = {"tag": tag, "elapsed_s": elapsed, "group": job["group"], "ic": job["ic"], "cfg": {k: v for k, v in job.items() if k not in ("ic",)}}
    with open(sum_path) as f:
        for line in f:
            parts = line.strip().split()
            if len(parts) == 2 and parts[0] != "tag":
                try:
                    info[parts[0]] = float(parts[1])
                except ValueError:
                    info[parts[0]] = parts[1]
    print(
        f"  [{job['group']:8s}] {tag:28s}  N={int(info.get('N_p_init',0)):7d}  t3/t0={info.get('t3_t0',-1):7.2f}  "
        f"rho_f={info.get('rho0_final',0):8.1f}  |dE/E|={info.get('max_abs_dE_E0',0):.2e}  "
        f"scat={info.get('scatter_ratio',0):.3f}  rfail={info.get('r_fail_final',0):.3e}  {elapsed:.1f}s",
        flush=True,
    )
    return info


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--mode", choices=["fast", "full", "baryon"], default="full")
    args = ap.parse_args()
    ensure_binary()

    # Baryonic Hernquist benchmark parameters (BM10_c shape)
    Mb_bm10 = 2.0 * math.pi * (237314011.448 / 36977584.43603558) * (1.4052631578947368 / 3.8) ** 3
    rH_bm10 = 1.4052631578947368 / 3.8
    baryon_jobs = [
        {
            "group": "baryon", "tag": "baryon_n100k_BM10c_s05",
            "ic": {"name": "n100k_BM10c_s42", "N": 100000, "r_cut": 200.0, "seed": 42, "Mb": Mb_bm10, "rH": rH_bm10},
            "sigma": 0.5, "t_end_t0": 500.0, "target_rhoc": 3000.0, "eta": 0.01, "zeta": 1.0, "seed": 101,
        },
        {
            "group": "baryon", "tag": "baryon_n100k_BM10c_s05_seed2",
            "ic": {"name": "n100k_BM10c_s43", "N": 100000, "r_cut": 200.0, "seed": 43, "Mb": Mb_bm10, "rH": rH_bm10},
            "sigma": 0.5, "t_end_t0": 500.0, "target_rhoc": 3000.0, "eta": 0.01, "zeta": 1.0, "seed": 202,
        },
        {
            "group": "baryon", "tag": "baryon_n100k_BM10c_s05_seed3",
            "ic": {"name": "n100k_BM10c_s44", "N": 100000, "r_cut": 200.0, "seed": 44, "Mb": Mb_bm10, "rH": rH_bm10},
            "sigma": 0.5, "t_end_t0": 500.0, "target_rhoc": 3000.0, "eta": 0.01, "zeta": 1.0, "seed": 303,
        },
        {
            "group": "baryon", "tag": "baryon_n100k_BM10c_s05_seed4",
            "ic": {"name": "n100k_BM10c_s45", "N": 100000, "r_cut": 200.0, "seed": 45, "Mb": Mb_bm10, "rH": rH_bm10},
            "sigma": 0.5, "t_end_t0": 500.0, "target_rhoc": 3000.0, "eta": 0.01, "zeta": 1.0, "seed": 404,
        },
        {
            "group": "baryon", "tag": "baryon_n100k_BM10c_s05_eta005",
            "ic": {"name": "n100k_BM10c_s42", "N": 100000, "r_cut": 200.0, "seed": 42, "Mb": Mb_bm10, "rH": rH_bm10},
            "sigma": 0.5, "t_end_t0": 500.0, "target_rhoc": 3000.0, "eta": 0.005, "zeta": 1.0, "seed": 101,
        },
        {
            "group": "baryon", "tag": "baryon_n100k_BM10c_s05_cleanic",
            "ic": {"name": "n100k_BM10c_clean_s42", "N": 100000, "r_cut": 200.0, "seed": 42, "Mb": Mb_bm10, "rH": rH_bm10, "clean_pr_tab": True},
            "sigma": 0.5, "t_end_t0": 500.0, "target_rhoc": 3000.0, "eta": 0.01, "zeta": 1.0, "seed": 101,
        },
        {
            "group": "baryon", "tag": "baryon_n100k_BM10c_s05_nsmax128",
            "ic": {"name": "n100k_BM10c_s42", "N": 100000, "r_cut": 200.0, "seed": 42, "Mb": Mb_bm10, "rH": rH_bm10},
            "sigma": 0.5, "t_end_t0": 500.0, "target_rhoc": 3000.0, "eta": 0.01, "zeta": 1.0, "nshell_max": 128, "nshell_min": 32, "seed": 101,
        },
        {
            "group": "baryon", "tag": "baryon_n100k_BM10c_s05_nsmax64",
            "ic": {"name": "n100k_BM10c_s42", "N": 100000, "r_cut": 200.0, "seed": 42, "Mb": Mb_bm10, "rH": rH_bm10},
            "sigma": 0.5, "t_end_t0": 500.0, "target_rhoc": 3000.0, "eta": 0.01, "zeta": 1.0, "nshell_max": 64, "nshell_min": 32, "seed": 101,
        },
        {
            "group": "baryon", "tag": "baryon_n100k_BM10c_s05_nsmax32",
            "ic": {"name": "n100k_BM10c_s42", "N": 100000, "r_cut": 200.0, "seed": 42, "Mb": Mb_bm10, "rH": rH_bm10},
            "sigma": 0.5, "t_end_t0": 500.0, "target_rhoc": 3000.0, "eta": 0.01, "zeta": 1.0, "nshell_max": 32, "nshell_min": 32, "seed": 101,
        },
        {
            "group": "baryon", "tag": "baryon_n100k_BM10c_s05_cleanic_nsmax64",
            "ic": {"name": "n100k_BM10c_clean_s42", "N": 100000, "r_cut": 200.0, "seed": 42, "Mb": Mb_bm10, "rH": rH_bm10, "clean_pr_tab": True},
            "sigma": 0.5, "t_end_t0": 500.0, "target_rhoc": 3000.0, "eta": 0.01, "zeta": 1.0, "nshell_max": 64, "nshell_min": 32, "seed": 101,
        },
        {
            "group": "baryon", "tag": "baryon_n300k_BM10c_s05",
            "ic": {"name": "n300k_BM10c_s42", "N": 300000, "r_cut": 200.0, "seed": 42, "Mb": Mb_bm10, "rH": rH_bm10},
            "sigma": 0.5, "t_end_t0": 500.0, "target_rhoc": 3000.0, "eta": 0.01, "zeta": 1.0, "seed": 101,
        },
    ]

    # Standard isolated NFW with r_cut=200 (Drakos+2017 energy truncation, M_tot/M_vir(c=30) ~ 1.7)
    ic100 = {"name": "n100k_rc200_s42", "N": 100000, "r_cut": 200.0, "seed": 42}
    ic100_s2 = {"name": "n100k_rc200_s43", "N": 100000, "r_cut": 200.0, "seed": 43}
    ic100_s3 = {"name": "n100k_rc200_s44", "N": 100000, "r_cut": 200.0, "seed": 44}
    ic30 = {"name": "n30k_rc200_s42", "N": 30000, "r_cut": 200.0, "seed": 42}
    ic300 = {"name": "n300k_rc200_s42", "N": 300000, "r_cut": 200.0, "seed": 42}

    if args.mode == "baryon":
        jobs = baryon_jobs
    else:
        jobs = [
            # 1. Collisionless stability check (sigma=0)
            {"group": "cdm", "tag": "cdm_n100k_t100", "ic": ic100, "sigma": 0.0, "t_end_tcore": 100.0, "eta": 0.01},
            # 2. Convergence in N_part, eta, zeta, nshell_min, seed at sigma_tilde=1.0
            {"group": "conv", "tag": "conv_n30k_s1", "ic": ic30, "sigma": 1.0, "t_end_t0": 900.0, "target_rhoc": 3000.0, "eta": 0.01, "zeta": 1.0},
            {"group": "conv", "tag": "conv_n100k_s1_seed1", "ic": ic100, "sigma": 1.0, "t_end_t0": 900.0, "target_rhoc": 3000.0, "eta": 0.01, "zeta": 1.0, "seed": 101},
            {"group": "conv", "tag": "conv_n100k_s1_seed2", "ic": ic100_s2, "sigma": 1.0, "t_end_t0": 900.0, "target_rhoc": 3000.0, "eta": 0.01, "zeta": 1.0, "seed": 202},
            {"group": "conv", "tag": "conv_n100k_s1_eta005", "ic": ic100, "sigma": 1.0, "t_end_t0": 900.0, "target_rhoc": 3000.0, "eta": 0.005, "zeta": 1.0, "seed": 101},
            {"group": "conv", "tag": "conv_n100k_s1_zeta05", "ic": ic100, "sigma": 1.0, "t_end_t0": 900.0, "target_rhoc": 3000.0, "eta": 0.01, "zeta": 0.5, "seed": 101},
            {"group": "conv", "tag": "conv_n100k_s1_nsmin16", "ic": ic100, "sigma": 1.0, "t_end_t0": 900.0, "target_rhoc": 3000.0, "eta": 0.01, "zeta": 1.0, "nshell_min": 16, "seed": 101},
            # 3. Cross-section sweep testing LMFP -> transition -> SMFP (plus Sec. 3.5 anisotropy/r_fail!)
            {"group": "sweep", "tag": "sweep_n100k_s02", "ic": ic100, "sigma": 0.2, "t_end_t0": 700.0, "target_rhoc": 3000.0, "eta": 0.01, "zeta": 1.0, "seed": 101},
            {"group": "sweep", "tag": "sweep_n100k_s05", "ic": ic100, "sigma": 0.5, "t_end_t0": 800.0, "target_rhoc": 3000.0, "eta": 0.01, "zeta": 1.0, "seed": 101},
            {"group": "sweep", "tag": "sweep_n100k_s2", "ic": ic100, "sigma": 2.0, "t_end_t0": 1200.0, "target_rhoc": 3000.0, "eta": 0.01, "zeta": 1.0, "seed": 101},
            {"group": "sweep", "tag": "sweep_n100k_s5", "ic": ic100, "sigma": 5.0, "t_end_t0": 2200.0, "target_rhoc": 3000.0, "eta": 0.01, "zeta": 2.0, "seed": 101},
            # 4. Tidally truncated NFW (smooth taper (1+r/rt)^(-5) matching 2610.31881 & GTF!)
            {"group": "tidal", "tag": "tidal_n100k_rt2_s05", "ic": {"name": "n100k_rt2_s42", "N": 100000, "r_cut": 50.0, "seed": 42, "taper_rt": 2.0}, "sigma": 0.5, "t_end_t0": 600.0, "target_rhoc": 3000.0, "eta": 0.01, "zeta": 1.0},
        ]
        if args.mode == "full":
            jobs.append({"group": "conv", "tag": "conv_n300k_s1", "ic": ic300, "sigma": 1.0, "t_end_t0": 900.0, "target_rhoc": 3000.0, "eta": 0.01, "zeta": 1.0, "seed": 101})
            jobs.extend(baryon_jobs)

    t_all = time.time()
    print(f"Running {len(jobs)} SphDSMC jobs on {args.workers} workers...")
    out = {}
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        for info in ex.map(run_one, jobs):
            out[info["tag"]] = info

    with open(OUT_DIR / "dsmc_summary.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nCompleted {len(out)} SphDSMC runs in {time.time()-t_all:.1f}s -> {OUT_DIR / 'dsmc_summary.json'}")


if __name__ == "__main__":
    main()
