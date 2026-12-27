#!/usr/bin/env python3
"""
run_simulations.py: Reproducible simulation driver for PC-001856.

Compiles sim2d.cpp (if needed) and executes the exact MD runs with fixed seeds that produce
all input data read by analyze_and_plot.py:
  - msd       : 7 homogeneous repulsive transverse MSD_y runs (Lx=Ly=16) for D_1 and nu
  - banding   : 16 large-box banding/size/lever-rule/k_minus/convergence runs (Ly=10..140)
  - protocols : 6 matched-seed transient-vs-permanent, persistence, and seeded-healing runs
  - ensemble  : 12 additional multi-seed checks (2 extra Ly=80 seeds + 2 extra seeds per low-rate MSD)
  - all_inputs: msd + banding + protocols + ensemble (41 runs total)

Outputs compact ASCII/CSV inputs directly into data/{msd,profiles,timeseries,spacetime_traces}/
(storing full raw spacetime.dat only in a temporary build directory to keep the repository compact).

Usage examples:
  python3 run_simulations.py --suite inputs --jobs 2          # reproduces msd + banding + protocols (~26 min on 2 cores)
  python3 run_simulations.py --only msd,lever_g2.0e-03,size_ly140 --jobs 2   # fast check of D_1, xi_gdot, Table 1 (~5 min)
  python3 run_simulations.py --list                           # print all exact commands and seeds without running
"""

import argparse
import concurrent.futures
import csv
import json
import os
import shutil
import subprocess
import sys
import time
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(SCRIPT_DIR, "data")


def get_msd_jobs():
    """7 homogeneous repulsive runs (Lx=Ly=16, phi=1.0) measuring transverse MSD_y."""
    specs = [
        ("rep_g6e-04", 6e-4,  20.0,  5.0, 101),
        ("rep_g1e-03", 1e-3,  25.0,  5.0, 102),
        ("rep_g2e-03", 2e-3,  25.0,  5.0, 103),
        ("rep_g4e-03", 4e-3,  30.0, 10.0, 104),
        ("rep_g8e-03", 8e-3,  30.0, 10.0, 105),
        ("rep_g2e-02", 1.5e-2, 30.0, 10.0, 106),
        ("rep_g3e-02", 3e-2,  30.0, 10.0, 107),
    ]
    jobs = []
    for name, g, gam, gavg, seed in specs:
        jobs.append({
            "name": name,
            "group": "msd",
            "gdot": g,
            "gamma_avg": gavg,
            "args": [
                "--Lx", "16", "--Ly", "16", "--gdot", f"{g:g}",
                "--gamma", f"{gam:g}", "--gamma_avg", f"{gavg:g}",
                "--dt", "0.04", "--kp", "0", "--km", "0",
                "--write_profiles", "0", "--measure_msd", "1",
                "--out_every", "0.5", "--seed", str(seed),
            ],
        })
    return jobs


def get_banding_jobs():
    """16 large-box banding, finite-size L_y, lever-rule, k_minus, and convergence runs."""
    # Each entry: (name, Lx, Ly, kp, km, gdot, gamma, gavg, dt, nbins, seed, extra_args)
    specs = [
        # Primary lever-rule series at Ly=80, kp=5e-4, km=0
        ("lever_g2.0e-03", 20,  80, 5e-4, 0.0,  2.0e-3, 75, 25, 0.04, 40, 301, []),
        ("lever_g1.0e-03", 20,  80, 5e-4, 0.0,  1.0e-3, 45, 15, 0.04, 40, 302, []),
        ("lever_g3.5e-03", 20,  80, 5e-4, 0.0,  3.5e-3, 90, 30, 0.04, 40, 303, []),
        ("lever_g5.5e-03", 20,  80, 5e-4, 0.0,  5.5e-3, 90, 30, 0.04, 40, 304, []),
        ("lever_g1.2e-02", 20,  80, 5e-4, 0.0,  1.2e-2, 90, 30, 0.04, 40, 305, []),
        # Finite-size L_y sweep at gdot=2e-3, kp=5e-4, km=0
        ("size_ly10",      20,  10, 5e-4, 0.0,  2.0e-3, 75, 25, 0.04,  5, 306, []),
        ("size_ly16",      20,  16, 5e-4, 0.0,  2.0e-3, 75, 25, 0.04,  8, 307, []),
        ("size_ly24",      20,  24, 5e-4, 0.0,  2.0e-3, 75, 25, 0.04, 12, 308, []),
        ("size_ly40",      20,  40, 5e-4, 0.0,  2.0e-3, 75, 25, 0.04, 20, 309, []),
        ("size_ly140",     20, 140, 5e-4, 0.0,  2.0e-3, 60, 20, 0.04, 70, 310, []),
        # Arrested-to-creeping k_minus sweep at Ly=80, kp=5e-4
        ("km5e-5_g2e-3",   20,  80, 5e-4, 5e-5, 2.0e-3, 65, 20, 0.04, 40, 321, []),
        ("km1e-4_g2e-3",   20,  80, 5e-4, 1e-4, 2.0e-3, 65, 20, 0.04, 40, 312, []),
        ("km2e-4_g1.5e-3", 20,  80, 5e-4, 2e-4, 1.5e-3, 60, 20, 0.04, 40, 313, []),
        # Transverse width, timestep, and higher-kp checks
        ("size_lx30_ly80", 30,  80, 5e-4, 0.0,  2.0e-3, 60, 20, 0.04, 40, 314, []),
        ("banded_dt02",    20,  80, 5e-4, 0.0,  3.5e-3, 70, 25, 0.02, 40, 315, []),
        ("kp2e-3_g4e-3",   20,  80, 2e-3, 0.0,  4.0e-3, 75, 25, 0.04, 40, 316, []),
    ]
    jobs = []
    for name, Lx, Ly, kp, km, g, gam, gavg, dt, nbins, seed, extra in specs:
        jobs.append({
            "name": name,
            "group": "banding",
            "Ly": Ly,
            "gdot": g,
            "gamma_avg": gavg,
            "save_spacetime_trace": name.startswith("lever_"),
            "args": [
                "--Lx", str(Lx), "--Ly", str(Ly), "--gdot", f"{g:g}",
                "--gamma", f"{gam:g}", "--gamma_avg", f"{gavg:g}",
                "--dt", f"{dt:g}", "--kp", f"{kp:g}", "--km", f"{km:g}",
                "--write_profiles", "1", "--nbins", str(nbins),
                "--out_every", "1.0", "--seed", str(seed),
            ] + extra,
        })
    return jobs


def get_protocol_jobs():
    """6 matched-seed transient-vs-permanent, protocol-independence, and seeded-healing runs."""
    specs = [
        # Matched-seed startup from identical bonded state alpha(0)=1 at Ly=40 (out_every=0.25 captures startup peak)
        ("trans_kp0_ly40",     20, 40, 0.0,  0.0, 0, 4.0e-3, 120, 60, 20, 505, 0.25,
         ["--init", "relaxed", "--init_bonded", "1"]),
        ("perm_kp5e4_ly40",    20, 40, 5e-4, 0.0, 0, 4.0e-3, 120, 60, 20, 505, 0.25,
         ["--init", "relaxed", "--init_bonded", "1"]),
        # Protocol independence at Ly=80, gdot=3.5e-3 (pre-fluidized quench & seeded band)
        ("persist_prefluid",   20, 80, 5e-4, 0.0, 0, 3.5e-3, 160, 40, 40, 317, 1.0,
         ["--init", "prefluidized", "--pre_gdot", "0.05", "--pre_gamma", "10"]),
        ("persist_seeded",     20, 80, 5e-4, 0.0, 0, 3.5e-3, 160, 40, 40, 318, 1.0,
         ["--init", "seeded_band", "--seed_band_frac", "0.35"]),
        # Seeded-band healing above k_{+,c}
        ("heal_static_seeded", 20, 80, 0.0,  0.0, 1, 3.5e-3,  70, 25, 40, 319, 1.0,
         ["--init", "seeded_band", "--seed_band_frac", "0.35"]),
        ("heal_kp5e2_seeded",  20, 80, 5e-2, 0.0, 0, 3.5e-3,  50, 20, 40, 506, 1.0,
         ["--init", "seeded_band", "--seed_band_frac", "0.35"]),
    ]
    jobs = []
    for name, Lx, Ly, kp, km, sb, g, gam, gavg, nbins, seed, out_ev, extra in specs:
        jobs.append({
            "name": name,
            "group": "protocols",
            "Ly": Ly,
            "gdot": g,
            "gamma_avg": gavg,
            "save_spacetime_trace": True,
            "args": [
                "--Lx", str(Lx), "--Ly", str(Ly), "--gdot", f"{g:g}",
                "--gamma", f"{gam:g}", "--gamma_avg", f"{gavg:g}",
                "--dt", "0.04", "--kp", f"{kp:g}", "--km", f"{km:g}",
                "--static_bonds", str(sb),
                "--write_profiles", "1", "--nbins", str(nbins),
                "--out_every", f"{out_ev:g}", "--seed", str(seed),
            ] + extra,
        })
    return jobs


def get_ensemble_jobs():
    """12 multi-seed ensemble runs: 2 extra Ly=80 primary seeds + 2 extra seeds per low-rate MSD."""
    jobs = [
        {
            "name": "lever_g2.0e-03_s331", "group": "ensemble", "Ly": 80, "gdot": 2e-3, "gamma_avg": 25,
            "save_spacetime_trace": False,
            "args": ["--Lx", "20", "--Ly", "80", "--gdot", "0.002", "--gamma", "75", "--gamma_avg", "25",
                     "--dt", "0.04", "--kp", "0.0005", "--km", "0", "--write_profiles", "1", "--nbins", "40",
                     "--out_every", "1.0", "--seed", "331"],
        },
        {
            "name": "lever_g2.0e-03_s332", "group": "ensemble", "Ly": 80, "gdot": 2e-3, "gamma_avg": 25,
            "save_spacetime_trace": False,
            "args": ["--Lx", "20", "--Ly", "80", "--gdot", "0.002", "--gamma", "75", "--gamma_avg", "25",
                     "--dt", "0.04", "--kp", "0.0005", "--km", "0", "--write_profiles", "1", "--nbins", "40",
                     "--out_every", "1.0", "--seed", "332"],
        },
        {
            "name": "size_ly140_s340", "group": "ensemble", "Ly": 140, "gdot": 2e-3, "gamma_avg": 20,
            "save_spacetime_trace": False,
            "args": ["--Lx", "20", "--Ly", "140", "--gdot", "0.002", "--gamma", "60", "--gamma_avg", "20",
                     "--dt", "0.04", "--kp", "0.0005", "--km", "0", "--write_profiles", "1", "--nbins", "70",
                     "--out_every", "1.0", "--seed", "340"],
        },
    ]
    msd_specs = [(6e-4, 20.0, 5.0), (1e-3, 25.0, 5.0), (2e-3, 25.0, 5.0), (4e-3, 30.0, 10.0), (8e-3, 30.0, 10.0)]
    for rep_idx, base_seed in [(2, 201), (3, 301)]:
        for k, (g, gam, gavg) in enumerate(msd_specs):
            jobs.append({
                "name": f"msd_g{g:.0e}_r{rep_idx}", "group": "ensemble", "gdot": g, "gamma_avg": gavg,
                "is_msd": True,
                "args": ["--Lx", "16", "--Ly", "16", "--gdot", f"{g:g}", "--gamma", f"{gam:g}",
                         "--gamma_avg", f"{gavg:g}", "--dt", "0.04", "--kp", "0", "--km", "0",
                         "--write_profiles", "0", "--measure_msd", "1", "--out_every", "0.5",
                         "--seed", str(base_seed + k)],
            })
    return jobs


def summarize_spacetime_to_csv(st_path, out_csv_path):
    """Compress full spacetime.dat into per-frame summary CSV (gamma, sigma, alpha, g_hi, g_lo, C, fwhm_frac, y_peak)."""
    arr = np.loadtxt(st_path)
    nb = int(np.max(arr[:, 1])) + 1
    nf = len(arr) // nb
    arr = arr[: nf * nb].reshape(nf, nb, -1)
    with open(out_csv_path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["gamma", "sigma", "alpha", "g_hi", "g_lo", "C", "fwhm_frac", "y_peak", "a_max20", "g_min20"])
        for fr in arr:
            gam = float(fr[0, 0])
            gd = fr[:, 4]
            al = fr[:, 5]
            sx = fr[:, 7]
            gbar = float(np.mean(gd))
            og = np.argsort(gd)
            k_hi = max(2, nb // 10)
            k_lo = max(2, nb // 3)
            k_20 = max(2, nb // 5)
            g_hi = float(np.mean(gd[og[-k_hi:]]))
            g_lo = float(np.mean(gd[og[:k_lo]]))
            C = (g_hi - g_lo) / max(abs(gbar), 1e-12)
            fwhm_frac = float(np.mean(gd > 0.5 * np.max(gd))) if np.max(gd) > 0 else 0.0
            y_peak = float(fr[int(np.argmax(gd)), 2])
            a_max20 = float(np.mean(np.sort(al)[-k_20:]))
            g_min20 = float(np.mean(gd[og[:k_20]]))
            w.writerow([
                f"{gam:.4f}", f"{float(np.mean(sx)):.6f}", f"{float(np.mean(al)):.5f}",
                f"{g_hi:.5e}", f"{g_lo:.5e}", f"{C:.4f}", f"{fwhm_frac:.4f}",
                f"{y_peak:.2f}", f"{a_max20:.5f}", f"{g_min20:.5e}",
            ])


def parse_summary_line(stdout_text):
    """Parse SUMMARY key=value line printed by sim2d."""
    for line in reversed(stdout_text.splitlines()):
        if line.startswith("SUMMARY "):
            out = {}
            for tok in line.split()[1:]:
                k, v = tok.split("=", 1)
                try:
                    out[k] = int(v) if k in ("N", "sb", "rebuilds") else float(v)
                except ValueError:
                    out[k] = v
            return out
    return {}


def compile_sim(bin_path):
    src = os.path.join(SCRIPT_DIR, "sim2d.cpp")
    os.makedirs(os.path.dirname(bin_path), exist_ok=True)
    if os.path.exists(bin_path) and os.path.getmtime(bin_path) >= os.path.getmtime(src):
        return
    cmd = ["g++", "-O3", "-march=native", "-std=c++20", src, "-o", bin_path]
    print("Compiling:", " ".join(cmd), flush=True)
    subprocess.run(cmd, check=True)


def run_one_job(job, bin_path, scratch_dir, data_dir):
    name = job["name"]
    t0 = time.time()
    out_prefix = os.path.join(scratch_dir, name)
    cmd = [bin_path] + job["args"] + ["--out", out_prefix]
    env = os.environ.copy()
    for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        env[k] = "1"
    res = subprocess.run(cmd, capture_output=True, text=True, env=env, check=True)
    dt_wall = time.time() - t0
    summary = parse_summary_line(res.stdout)
    summary["name"] = name
    summary["group"] = job["group"]
    summary["wall_sec"] = round(dt_wall, 2)
    summary["cmd"] = " ".join(["./sim2d"] + job["args"] + ["--out", name])

    # Copy compact outputs into data_dir
    if job["group"] == "msd" or job.get("is_msd"):
        d_msd = os.path.join(data_dir, "msd")
        os.makedirs(d_msd, exist_ok=True)
        shutil.copy2(out_prefix + "_msd.dat", os.path.join(d_msd, f"{name}_msd.dat"))
    else:
        d_prof = os.path.join(data_dir, "profiles")
        d_ts = os.path.join(data_dir, "timeseries")
        os.makedirs(d_prof, exist_ok=True)
        os.makedirs(d_ts, exist_ok=True)
        if os.path.exists(out_prefix + "_profile.dat"):
            shutil.copy2(out_prefix + "_profile.dat", os.path.join(d_prof, f"{name}_profile.dat"))
        if os.path.exists(out_prefix + "_ts.dat"):
            shutil.copy2(out_prefix + "_ts.dat", os.path.join(d_ts, f"{name}_ts.dat"))
        if job.get("save_spacetime_trace") and os.path.exists(out_prefix + "_spacetime.dat"):
            d_st = os.path.join(data_dir, "spacetime_traces")
            os.makedirs(d_st, exist_ok=True)
            summarize_spacetime_to_csv(
                out_prefix + "_spacetime.dat",
                os.path.join(d_st, f"{name}_trace.csv"),
            )
    # Remove large raw spacetime.dat from scratch once compressed
    if os.path.exists(out_prefix + "_spacetime.dat"):
        os.remove(out_prefix + "_spacetime.dat")

    print(
        f"[DONE {dt_wall:6.1f}s] {name:18s} sig={summary.get('sigma', float('nan')):.5f} "
        f"alpha={summary.get('alpha', float('nan')):.4f}",
        flush=True,
    )
    return summary


def main():
    ap = argparse.ArgumentParser(description="Reproducible MD simulation driver for PC-001856")
    ap.add_argument("--suite", choices=["inputs", "msd", "banding", "protocols", "ensemble", "all_inputs", "quick"], default="inputs",
                    help="Which suite of runs to execute (default: inputs = msd + banding + protocols)")
    ap.add_argument("--only", type=str, default="",
                    help="Comma-separated list of specific job names or groups (overrides --suite)")
    ap.add_argument("--jobs", type=int, default=2, help="Max concurrent 1-core sim2d workers (default: 2)")
    ap.add_argument("--scratch", type=str, default=os.path.join(SCRIPT_DIR, ".sim_scratch"),
                    help="Scratch directory for compiled binary and temporary raw spacetime files")
    ap.add_argument("--list", action="store_true", help="List exact commands and seeds without running")
    args = ap.parse_args()

    core_jobs = get_msd_jobs() + get_banding_jobs() + get_protocol_jobs()
    ens_jobs = get_ensemble_jobs()
    all_jobs = core_jobs + ens_jobs
    if args.only:
        want = set(x.strip() for x in args.only.split(",") if x.strip())
        selected = [j for j in all_jobs if j["name"] in want or j["group"] in want]
    elif args.suite == "quick":
        want = {"msd", "lever_g2.0e-03", "size_ly140"}
        selected = [j for j in core_jobs if j["name"] in want or j["group"] in want]
    elif args.suite == "inputs":
        selected = core_jobs
    elif args.suite == "all_inputs":
        selected = all_jobs
    else:
        selected = [j for j in all_jobs if j["group"] == args.suite]

    if args.list:
        for j in selected:
            print(f"[{j['group']:9s}] {j['name']:18s}: ./sim2d {' '.join(j['args'])} --out {j['name']}")
        print(f"Total jobs: {len(selected)}")
        return

    os.makedirs(args.scratch, exist_ok=True)
    bin_path = os.path.join(args.scratch, "sim2d")
    compile_sim(bin_path)

    print(f"Launching {len(selected)} jobs with --jobs {args.jobs}...", flush=True)
    t_start = time.time()
    summaries = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.jobs) as ex:
        futs = [ex.submit(run_one_job, j, bin_path, args.scratch, DATA_DIR) for j in selected]
        for fut in concurrent.futures.as_completed(futs):
            summaries.append(fut.result())

    # Merge with existing manifest if partial run
    manifest_path = os.path.join(DATA_DIR, "run_manifest.json")
    existing = {}
    if os.path.exists(manifest_path):
        try:
            for item in json.load(open(manifest_path)):
                existing[item["name"]] = item
        except Exception:
            pass
    for s in summaries:
        existing[s["name"]] = s
    merged = [existing[k] for k in sorted(existing.keys())]
    with open(manifest_path, "w") as f:
        json.dump(merged, f, indent=2)

    print(f"All {len(selected)} jobs completed in {time.time() - t_start:.1f}s. Manifest saved to {manifest_path}", flush=True)


if __name__ == "__main__":
    main()
