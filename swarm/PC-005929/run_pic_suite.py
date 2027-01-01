#!/usr/bin/env python3
"""
run_pic_suite.py
Reproducible driver for Pillar 2 of PC-005929:
Compiles and executes all 4 converged, completed-flare 2D3V radiative relativistic PIC suites
using <= 3 CPU cores total (3 concurrent single-threaded workers for zero OpenMP barrier overhead):
  - Suite 1: Cooling strength chi_cool = sigma_c / gamma_syn in {0.5, 1, 2, 4, 8}
             for cold (theta0=0.05) and relativistically hot (theta0=2.0, 4.0) upstream pair plasma
             over a consistent onset-aligned completed-flare window [t_onset, t_onset + 1.20 L_x/c].
  - Suite 2: Extended guide-field scan b_g in {0.0, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0, 1.5}
             (hot upstream theta0=2.0, chi_cool=4.0, run past full nonlinear eruption/saturation).
  - Suite 3: System-size scaling & global observability L_x / d_{e,rel} in {35, 56, 70, 91, 112}
             (L_x=112 is one size beyond L_x=91; fixed dx=0.35, cfl=0.25, nppc=16, diag=8).
  - Suite 4: Matched-window numerical convergence table (dx in {0.50, 0.35, 0.25}, cfl in {0.25, 0.15},
             nppc in {16, 32}, rad_stride in {4, 1}, n_ang in {288, 1152}).

All reported metrics (including psi_max, onset/peak times, L4pi_pk_160_over_P, Liso_pk_160_over_P,
B160_act_median, B160_act_max, B160_cum_160MeV, fsky_B3_act, fsky_B10_act, interpolated FWHM)
are computed directly in pic2d3v_rad.cpp and written into pillar2_pic_results.json and pillar2_pic_summary.csv.
"""

from concurrent.futures import ProcessPoolExecutor, as_completed
import csv
import json
import os
import shutil
import subprocess
import time

SUB_DIR = os.path.dirname(os.path.abspath(__file__))
BIN_PATH = ".tmp/PC-005929/pic2d3v_rad"
SRC_PATH = os.path.join(SUB_DIR, "pic2d3v_rad.cpp")
TMP_DIR = ".tmp/PC-005929/suite"


def compile_binary():
    os.makedirs(TMP_DIR, exist_ok=True)
    os.makedirs(SUB_DIR, exist_ok=True)
    cmd = ["g++", "-O3", "-march=native", "-fopenmp", "-std=c++17", SRC_PATH, "-o", BIN_PATH, "-lm"]
    print("Compiling:", " ".join(cmd), flush=True)
    subprocess.run(cmd, check=True)


def run_case(spec):
    name, suite, args_dict, threads_per_job = spec
    out_prefix = os.path.join(TMP_DIR, name)
    summary_path = out_prefix + "_summary.json"
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(threads_per_job)
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"

    cmd = [BIN_PATH]
    for k, v in args_dict.items():
        cmd.extend([f"--{k}", str(v)])
    cmd.extend(["--out", out_prefix])

    t0 = time.time()
    res = subprocess.run(cmd, env=env, capture_output=True, text=True, check=True)
    dt_wall = time.time() - t0
    line = res.stdout.strip().splitlines()[-1] if res.stdout.strip() else ""
    print(f"[{suite}] {line}", flush=True)

    with open(summary_path) as f:
        data = json.load(f)
    data["name"] = name
    data["suite"] = suite
    data["wall_driver_s"] = dt_wall
    return data


def main():
    t_start = time.time()
    total_cores = max(1, min(3, int(os.environ.get("OMP_NUM_THREADS", "3"))))
    compile_binary()

    # Run automated unit tests first
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(total_cores)
    test_res = subprocess.run([BIN_PATH, "--test"], env=env, capture_output=True, text=True, check=True)
    print(test_res.stdout, flush=True)

    # Common base parameters for Suites 1, 2, 4 (Lx = 56 d_{e,rel}, Lz = 35 d_{e,rel})
    # Onset-aligned completed-flare window: Delta T_act = 1.20 L_x/c + 0.20 L_x/c post-window pad; diag=8 for resolved FWHM!
    base56 = dict(Nx=160, Nz=100, dx=0.35, cfl=0.25, nppc=16, sigma_h=25.0, bg=0.0,
                  tmax=3.2, act_win=1.20, post_pad=0.20, psi_onset=0.02,
                  diag=8, rad_stride=4, smooth=2, seed=42)

    # Canonical output order
    ordered_specs = []

    # ---- SUITE 1: Cooling-strength & Cold vs Hot Upstream Scaling ----
    for tag, th in [("cold", 0.05), ("hot2", 2.0)]:
        for chi, cfl_use, tmax_use in [(0.5, 0.40, 3.6), (1.0, 0.40, 3.6), (2.0, 0.35, 3.4),
                                       (4.0, 0.25, 3.2), (8.0, 0.18, 2.8)]:
            p = dict(base56, theta0=th, gsyn_sc=1.0 / chi, cfl=cfl_use, tmax=tmax_use)
            ordered_specs.append((f"S1_{tag}_chi{chi:g}", "Suite1_cooling_temp", p))

    # Hotter upstream invariance check: theta0 = 4.0 (h0 = 16.12, sigma_c = 403.0), matched onset-aligned window
    p_hot4 = dict(Nx=224, Nz=140, dx=0.25, cfl=0.22, nppc=16, theta0=4.0, sigma_h=25.0,
                  bg=0.0, gsyn_sc=0.25, tmax=3.2, act_win=1.20, post_pad=0.20, psi_onset=0.02,
                  diag=8, rad_stride=4, smooth=2, seed=42)
    ordered_specs.append(("S1_hot4_chi4", "Suite1_cooling_temp", p_hot4))

    # ---- SUITE 2: Extended Guide-Field Scan (Hot Upstream theta0=2.0, chi=4.0, b_g = 0.0..1.5) ----
    for bg, tmax_bg in [(0.1, 3.2), (0.2, 3.2), (0.3, 3.2), (0.5, 3.6), (0.75, 4.0), (1.0, 4.2), (1.5, 4.2)]:
        p = dict(base56, theta0=2.0, gsyn_sc=0.25, bg=bg, tmax=tmax_bg)
        bg_tag = f"{int(round(bg * 100)):03d}" if int(round(bg * 100)) % 10 != 0 else f"{int(round(bg * 10)):02d}"
        ordered_specs.append((f"S2_hot2_bg{bg_tag}", "Suite2_guide_field", p))

    # ---- SUITE 4: Matched-Window Numerical Convergence Table (Lx = 56, theta0=2.0, chi=4.0) ----
    conv_specs = [
        ("S4_dx050",     dict(base56, Nx=112, Nz=70,  dx=0.50, theta0=2.0, gsyn_sc=0.25)),
        ("S4_dx025",     dict(base56, Nx=224, Nz=140, dx=0.25, theta0=2.0, gsyn_sc=0.25, diag=8)),
        ("S4_cfl015",    dict(base56, cfl=0.15, theta0=2.0, gsyn_sc=0.25, diag=12)),
        ("S4_nppc32",    dict(base56, nppc=32, theta0=2.0, gsyn_sc=0.25)),
        ("S4_radstride1",dict(base56, rad_stride=1, theta0=2.0, gsyn_sc=0.25)),
        ("S4_ang1152",   dict(base56, n_mu=24, n_phi=48, theta0=2.0, gsyn_sc=0.25)),
    ]
    for cname, cp in conv_specs:
        ordered_specs.append((cname, "Suite4_convergence", cp))

    # ---- SUITE 3: System-Size Scaling & Global Observability (+ ONE SIZE BEYOND!) ----
    size_specs = [
        ("S3_Lx35",  dict(Nx=100, Nz=64,  dx=0.35, cfl=0.25, nppc=16, theta0=2.0, sigma_h=25.0, bg=0.0, gsyn_sc=0.25, tmax=3.6, act_win=1.20, post_pad=0.20, psi_onset=0.02, diag=8, rad_stride=4, smooth=2, seed=42)),
        ("S3_Lx70",  dict(Nx=200, Nz=126, dx=0.35, cfl=0.25, nppc=16, theta0=2.0, sigma_h=25.0, bg=0.0, gsyn_sc=0.25, tmax=3.0, act_win=1.20, post_pad=0.20, psi_onset=0.02, diag=8, rad_stride=4, smooth=2, seed=42)),
        ("S3_Lx91",  dict(Nx=260, Nz=162, dx=0.35, cfl=0.25, nppc=16, theta0=2.0, sigma_h=25.0, bg=0.0, gsyn_sc=0.25, tmax=2.8, act_win=1.20, post_pad=0.20, psi_onset=0.02, diag=8, rad_stride=4, smooth=2, seed=42)),
        ("S3_Lx112", dict(Nx=320, Nz=200, dx=0.35, cfl=0.16, nppc=16, theta0=2.0, sigma_h=25.0, bg=0.0, gsyn_sc=0.25, tmax=2.6, act_win=1.20, post_pad=0.20, psi_onset=0.02, diag=12, rad_stride=4, smooth=2, seed=42)),
    ]
    for sname, sp in size_specs:
        ordered_specs.append((sname, "Suite3_box_size", sp))

    # Longest-Processing-Time-First scheduling across total_cores workers (1 thread per worker -> strictly <= total_cores!)
    def est_cost(item):
        p = item[2]
        return p["Nx"] * p["Nz"] * p["nppc"] * (p["tmax"] / (p["cfl"] * p["dx"]))

    dispatch = [(n, s, p, 1) for (n, s, p) in sorted(ordered_specs, key=est_cost, reverse=True)]
    print(f"\nDispatching {len(dispatch)} PIC runs across {total_cores} workers (1 thread/worker, total <= {total_cores} cores)...", flush=True)

    results_by_name = {}
    with ProcessPoolExecutor(max_workers=total_cores) as ex:
        futs = [ex.submit(run_case, sp) for sp in dispatch]
        for fut in as_completed(futs):
            d = fut.result()
            results_by_name[d["name"]] = d

    runs = [results_by_name[n] for (n, _, _) in ordered_specs]

    out_json = os.path.join(SUB_DIR, "pillar2_pic_results.json")
    with open(out_json, "w") as f:
        json.dump({
            "unit_tests_stdout": test_res.stdout,
            "total_wall_s": time.time() - t_start,
            "runs": runs,
        }, f, indent=2)

    out_csv = os.path.join(SUB_DIR, "pillar2_pic_summary.csv")
    fields = [
        "name", "suite", "Nx", "Nz", "Lx", "dx", "cfl", "nppc", "theta0", "h0", "sigma_h", "sigma_c",
        "bg", "chi_cool", "rad_stride", "diag_every", "dt_diag_lc", "n_ang", "wall_s",
        "gauss_max_err", "max_abs_energy_err", "psi_init", "psi_max",
        "onset_reached", "win_completed", "t_onset_lc", "t_win_end_lc", "t_peak_160_lc", "t_end_lc",
        "g_up_far_init", "g_up_far_final", "eps_peak_MeV", "eps_cut_MeV", "eps_cut_peak_MeV",
        "eta_rad_tot", "eta_gt_rad", "eta_gt_160", "E160_over_dUem", "frac_gt_160_of_rad",
        "L4pi_pk_160_over_P", "Liso_pk_160_over_P", "Llos_peak_160_over_P",
        "B160_p95_mean", "B160_p99_mean", "B160_act_median", "B160_act_max", "B160_cum_160MeV",
        "fsky_B3_act", "fsky_B10_act",
        "fwhm_4pi_160_lc", "dt2_4pi_160_lc", "fwhm_los_160_lc", "dt2_los_160_lc"
    ]
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        for r in runs:
            r_copy = dict(r)
            r_copy["cfl"] = round(r["dt"] * (2.0**0.5) / r["dx"], 4)
            w.writerow(r_copy)

    # Copy compact representative lightcurves & spectra of key runs into submission/PC-005929/
    for rep in ["S1_cold_chi4", "S1_hot2_chi4", "S2_hot2_bg03", "S2_hot2_bg05", "S2_hot2_bg10", "S3_Lx91", "S3_Lx112"]:
        for suffix in ["_lightcurves.csv", "_spectrum.csv"]:
            src = os.path.join(TMP_DIR, rep + suffix)
            if os.path.exists(src):
                shutil.copy2(src, os.path.join(SUB_DIR, rep + suffix))

    print(f"\nALL {len(runs)} PIC RUNS COMPLETE in {(time.time()-t_start)/60.0:.2f} min!", flush=True)


if __name__ == "__main__":
    main()
