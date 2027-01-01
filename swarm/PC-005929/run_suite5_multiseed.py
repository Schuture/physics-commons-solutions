#!/usr/bin/env python3
"""
run_suite5_multiseed.py
Reproducible driver for Suite 5 (matched-resolution, multi-seed 2D3V radiative PIC ensembles)
of PC-005929 at finer resolution dx = 0.25 d_{e,rel}, cfl = 0.25 (Nx = 224, Nz = 140, Lx = 56 d_{e,rel},
sigma_h = 25, chi_cool = 4.0, nppc = 16, diag = 8, rad_stride = 4, smooth = 2):

  - Group hot2_bg00: theta0 = 2.0, b_g = 0.0, seeds {42, 43, 44, 45}  (common baseline, dx = 0.25)
  - Group hot4_bg00: theta0 = 4.0, b_g = 0.0, seeds {42, 43, 44, 45}  (matched-resolution enthalpy test, dx = 0.25)
  - Group hot2_bg03: theta0 = 2.0, b_g = 0.3, seeds {42, 43, 44, 45}  (matched-resolution moderate-b_g test, dx = 0.25)
  - Group quench_dx035: theta0 = 2.0, b_g in {0.5, 1.0}, seed 43 at dx = 0.35 (second-seed quenching verification)

Outputs suite5_multiseed_results.json and suite5_multiseed_summary.csv in the same directory.
"""

from concurrent.futures import ProcessPoolExecutor, as_completed
import argparse
import csv
import itertools
import json
import math
import os
import statistics
import subprocess
import time
from scipy import stats

SUB_DIR = os.path.dirname(os.path.abspath(__file__))
SRC_PATH = os.path.join(SUB_DIR, "pic2d3v_rad.cpp")
BIN_PATH = ".tmp/PC-005929/pic2d3v_rad"
TMP_DIR = ".tmp/PC-005929/suite5"


def compile_binary():
    os.makedirs(os.path.dirname(BIN_PATH), exist_ok=True)
    os.makedirs(TMP_DIR, exist_ok=True)
    cmd = ["g++", "-O3", "-march=native", "-fopenmp", "-std=c++17", SRC_PATH, "-o", BIN_PATH, "-lm"]
    print("Compiling:", " ".join(cmd), flush=True)
    subprocess.run(cmd, check=True)


def run_case(spec):
    name, group, args_dict, resume = spec
    out_prefix = os.path.join(TMP_DIR, name)
    summary_path = out_prefix + "_summary.json"
    if resume and os.path.isfile(summary_path):
        with open(summary_path) as f:
            data = json.load(f)
        data["name"] = name
        data["suite"] = "Suite5_multiseed_dx025"
        data["group"] = group
        data["seed"] = args_dict["seed"]
        print(f"[REUSED {group}] {name} eta160={data['eta_gt_160']:.3e}", flush=True)
        return data

    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"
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
    print(f"[{group}] {line}", flush=True)

    with open(summary_path) as f:
        data = json.load(f)
    data["name"] = name
    data["suite"] = "Suite5_multiseed_dx025"
    data["group"] = group
    data["seed"] = args_dict["seed"]
    data["wall_driver_s"] = dt_wall
    return data


def summarize_group(runs):
    metrics = [
        "eta_gt_160", "E160_over_dUem", "eta_rad_tot", "eps_cut_MeV", "eps_cut_peak_MeV",
        "L4pi_pk_160_over_P", "Liso_pk_160_over_P", "B160_p99_mean", "B160_act_median",
        "B160_cum_160MeV", "fsky_B10_act", "max_abs_energy_err", "psi_max"
    ]
    out = {"n_seeds": len(runs), "seeds": [r["seed"] for r in runs]}
    for m in metrics:
        vals = [float(r[m]) for r in runs]
        n = len(vals)
        mean_v = statistics.mean(vals)
        std_v = statistics.stdev(vals) if n > 1 else 0.0
        sem_v = std_v / math.sqrt(n) if n > 1 else 0.0
        med_v = statistics.median(vals)
        pos = [v for v in vals if v > 0.0]
        if len(pos) == n and n > 0:
            log_vals = [math.log(v) for v in pos]
            gmean_v = math.exp(statistics.mean(log_vals))
            gstd_v = math.exp(statistics.stdev(log_vals)) if n > 1 else 1.0
        else:
            gmean_v = None
            gstd_v = None
        out[m] = {
            "mean": mean_v,
            "sd": std_v,
            "sem": sem_v,
            "median": med_v,
            "min": min(vals),
            "max": max(vals),
            "gmean": gmean_v,
            "gsd_factor": gstd_v,
        }
    return out


def build_specs(seeds_main):
    base = dict(
        Nx=224, Nz=140, dx=0.25, cfl=0.25, nppc=16, sigma_h=25.0, gsyn_sc=0.25,
        tmax=3.2, act_win=1.20, post_pad=0.20, psi_onset=0.02,
        diag=8, rad_stride=4, smooth=2
    )
    # Interleave seeds across the three core groups so partial checkpoints stay balanced
    specs = []
    for sd in seeds_main:
        specs.append((f"S5_hot2_bg00_s{sd}", "hot2_bg00", dict(base, theta0=2.0, bg=0.0, seed=sd)))
        specs.append((f"S5_hot4_bg00_s{sd}", "hot4_bg00", dict(base, theta0=4.0, bg=0.0, seed=sd)))
        specs.append((f"S5_hot2_bg03_s{sd}", "hot2_bg03", dict(base, theta0=2.0, bg=0.3, seed=sd)))
    # Second-seed strong guide-field quenching check at Suite 2 resolution (dx = 0.35)
    base35 = dict(
        Nx=160, Nz=100, dx=0.35, cfl=0.25, nppc=16, theta0=2.0, sigma_h=25.0, gsyn_sc=0.25,
        act_win=1.20, post_pad=0.20, psi_onset=0.02, diag=8, rad_stride=4, smooth=2
    )
    specs.append(("S5_quench_bg05_dx035_s43", "quench_dx035", dict(base35, bg=0.5, tmax=3.6, seed=43)))
    specs.append(("S5_quench_bg10_dx035_s43", "quench_dx035", dict(base35, bg=1.0, tmax=4.2, seed=43)))
    return specs


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=int(os.environ.get("OMP_NUM_THREADS", "2")))
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--seeds", type=str, default="42,43,44,45")
    args = parser.parse_args()

    t_start = time.time()
    workers = max(1, min(2, args.workers))
    seeds_main = [int(x) for x in args.seeds.split(",") if x.strip()]
    compile_binary()

    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(workers)
    test_res = subprocess.run([BIN_PATH, "--test"], env=env, capture_output=True, text=True, check=True)
    print(test_res.stdout, flush=True)

    specs = build_specs(seeds_main)
    dispatch = [(n, g, p, args.resume) for (n, g, p) in specs]
    print(f"Dispatching {len(dispatch)} Suite 5 runs across {workers} workers...", flush=True)

    results_by_name = {}
    with ProcessPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(run_case, sp) for sp in dispatch]
        for fut in as_completed(futs):
            d = fut.result()
            results_by_name[d["name"]] = d
            # Incrementally checkpoint completed results after each run
            write_outputs(specs, results_by_name, test_res.stdout, time.time() - t_start)

    print(f"\nALL {len(results_by_name)} SUITE 5 RUNS COMPLETE in {(time.time() - t_start)/60.0:.2f} min!", flush=True)


def write_outputs(specs, results_by_name, test_stdout, wall_s):
    ordered_runs = []
    # Group ordering for clean presentation
    group_order = ["hot2_bg00", "hot4_bg00", "hot2_bg03", "quench_dx035"]
    by_group = {g: [] for g in group_order}
    for (name, grp, _) in specs:
        if name in results_by_name:
            by_group[grp].append(results_by_name[name])
    for grp in group_order:
        by_group[grp].sort(key=lambda r: r["seed"])
        ordered_runs.extend(by_group[grp])

    group_stats = {grp: summarize_group(rs) for grp, rs in by_group.items() if rs}

    # Pairwise ratios and finite-sample statistical tests against hot2_bg00 baseline
    def exact_perm_p(xs, ys):
        obs = abs(statistics.mean(xs) - statistics.mean(ys))
        pool = list(xs) + list(ys)
        n = len(xs)
        ge, tot = 0, 0
        for idxs in itertools.combinations(range(len(pool)), n):
            sidx = set(idxs)
            a = [pool[i] for i in idxs]
            b = [pool[i] for i in range(len(pool)) if i not in sidx]
            if abs(statistics.mean(a) - statistics.mean(b)) >= obs - 1e-15:
                ge += 1
            tot += 1
        return ge / tot

    comparisons = {}
    if "hot2_bg00" in group_stats:
        base_eta = group_stats["hot2_bg00"]["eta_gt_160"]
        base_vals = [float(r["eta_gt_160"]) for r in by_group["hot2_bg00"]]
        base_logs = [math.log(v) for v in base_vals if v > 0.0]
        for grp in ["hot4_bg00", "hot2_bg03", "hot2_bg05", "hot2_bg10"]:
            if grp in group_stats:
                g_eta = group_stats[grp]["eta_gt_160"]
                g_vals = [float(r["eta_gt_160"]) for r in by_group[grp]]
                g_logs = [math.log(v) for v in g_vals if v > 0.0]
                comp = {
                    "mean_ratio": g_eta["mean"] / base_eta["mean"] if base_eta["mean"] > 0 else None,
                    "median_ratio": g_eta["median"] / base_eta["median"] if base_eta["median"] > 0 else None,
                    "gmean_ratio": (g_eta["gmean"] / base_eta["gmean"]) if (g_eta["gmean"] and base_eta["gmean"]) else None,
                }
                if len(g_vals) >= 2 and len(base_vals) >= 2:
                    _, p_welch_lin = stats.ttest_ind(g_vals, base_vals, equal_var=False)
                    _, p_welch_log = stats.ttest_ind(g_logs, base_logs, equal_var=False)
                    _, p_mw = stats.mannwhitneyu(g_vals, base_vals, alternative="two-sided")
                    comp["p_welch_linear"] = float(p_welch_lin)
                    comp["p_welch_log"] = float(p_welch_log)
                    comp["p_mannwhitney"] = float(p_mw)
                    if len(g_vals) + len(base_vals) <= 12:
                        comp["p_perm_linear"] = exact_perm_p(g_vals, base_vals)
                        comp["p_perm_log"] = exact_perm_p(g_logs, base_logs)
                comparisons[f"{grp}_over_hot2_bg00"] = comp

    out_json = os.path.join(SUB_DIR, "suite5_multiseed_results.json")
    with open(out_json, "w") as f:
        json.dump({
            "unit_tests_stdout": test_stdout,
            "total_wall_s": wall_s,
            "group_summary": group_stats,
            "comparisons": comparisons,
            "runs": ordered_runs,
        }, f, indent=2)

    out_csv = os.path.join(SUB_DIR, "suite5_multiseed_summary.csv")
    fields = [
        "name", "group", "seed", "Nx", "Nz", "Lx", "dx", "cfl", "nppc", "theta0", "h0",
        "sigma_h", "sigma_c", "bg", "chi_cool", "rad_stride", "diag_every", "dt_diag_lc",
        "n_ang", "wall_s", "gauss_max_err", "max_abs_energy_err", "psi_init", "psi_max",
        "onset_reached", "win_completed", "t_onset_lc", "t_win_end_lc", "t_peak_160_lc",
        "t_end_lc", "g_up_far_init", "g_up_far_final", "eps_peak_MeV", "eps_cut_MeV",
        "eps_cut_peak_MeV", "eta_rad_tot", "eta_gt_rad", "eta_gt_160", "E160_over_dUem",
        "frac_gt_160_of_rad", "L4pi_pk_160_over_P", "Liso_pk_160_over_P",
        "B160_p95_mean", "B160_p99_mean", "B160_act_median", "B160_act_max",
        "B160_cum_160MeV", "fsky_B3_act", "fsky_B10_act",
        "fwhm_4pi_160_lc", "dt2_4pi_160_lc", "fwhm_los_160_lc", "dt2_los_160_lc"
    ]
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        for r in ordered_runs:
            rc = dict(r)
            rc["cfl"] = round(r["dt"] * (2.0 ** 0.5) / r["dx"], 4)
            w.writerow(rc)


if __name__ == "__main__":
    main()
