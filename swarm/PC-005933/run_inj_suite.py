#!/usr/bin/env python3
"""
run_inj_suite.py
Reproducible driver for PC-005933 (39-run 2D3V relativistic multi-species PIC suite, <=2 CPU cores):
  - Suite A (8 runs): Pair plasma (mu=1, theta_e=0.36, Lx=100 d_e) magnetization scan
                      sigma_pair in {12, 25, 50} at bg=0 (sigma_pair=50 extended to tmax=2.35 Lx/c
                      to cover a full 1.000-Lx/c window after first E>B) and guide-field scan bg in {0.2, 0.5, 1.0}.
  - Suite B (7 runs): Electron-proton (e-p) fixed-sigma_e=50 mass-ratio scan mu in {4, 16, 25, 64}
                      (note: mu=64 has sigma_i=0.78 < 1, outside magnetically dominated regime)
                      and guide-field scan bg in {0.2, 0.5, 1.0} at mu=25 (sigma_i=2.0).
  - Suite C (5 runs): System-size scaling for pair (sigma_pair=12, Lx/d_e in {60, 100, 140, 180})
                      and e-p (mu=25, sigma_e=50, Lx/d_e in {60, 100, 140, 160} -> Lx/d_i in {12..32}).
  - Suite D (8 runs): Numerical convergence table (Lx=60 d_e, dx in {0.50, 0.375, 0.25},
                      cfl in {0.65, 0.40}, nppc in {16, 32, 64}, smooth_V in {2, 4, 8}).
  - Suite E (6 runs): Magnetically dominated high-sigma_i e-p suite (sigma_i in [4.0, 6.25],
                      sigma_tot in [3.94, 5.88] > 1) evaluated at exact fitted lower spectral edges
                      in defined separatrix-reconnected populations with trajectory kinematic audits:
                      mu=16 (sigma_i=6.25), mu=25 (sigma_i=6.00, bg in {0, 0.5}, plus seed=137),
                      and mu=64 (sigma_i=4.00, ff and Harris).
  - Suite F (5 runs): Pair benchmark reconciliation vs arXiv:2610.22118 (sigma_pair=50 force-free
                      Lx in {140, 200} d_e extended to tmax in {2.25, 2.30} for full 1.000-Lx/c
                      post-E>B windows, Harris Lx in {100, 200} d_e, and sigma_pair=12 Harris Lx=100 d_e).
"""

from concurrent.futures import ProcessPoolExecutor, as_completed
import csv
import json
import math
import os
import shutil
import subprocess
import sys
import time

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
BIN_PATH = os.path.join(".tmp", "PC-005933", "pic2d3v_inj")
SRC_PATH = os.path.join(SCRIPT_DIR, "pic2d3v_inj.cpp")
TMP_DIR = os.path.join(".tmp", "PC-005933", "suite")
SUB_DIR = SCRIPT_DIR


def compile_binary():
    os.makedirs(TMP_DIR, exist_ok=True)
    os.makedirs(SUB_DIR, exist_ok=True)
    cmd = ["g++", "-O3", "-march=native", "-fopenmp", "-std=c++17", SRC_PATH, "-o", BIN_PATH, "-lm"]
    print("Compiling:", " ".join(cmd), flush=True)
    subprocess.run(cmd, check=True)


def run_case(spec):
    name, suite, args_dict, threads_per_job, resume = spec
    out_prefix = os.path.join(TMP_DIR, name)
    summary_path = out_prefix + "_summary.json"
    if resume and os.path.exists(summary_path) and os.path.getsize(summary_path) > 100:
        with open(summary_path) as f:
            data = json.load(f)
        data["name"] = name
        data["suite"] = suite
        data["wall_driver_s"] = data.get("wall_s", 0.0)
        print(f"[{suite}] [CACHED] {name} (wall={data['wall_s']:.1f}s)", flush=True)
        return data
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
    wall = time.time() - t0
    line = res.stdout.strip().splitlines()[-1] if res.stdout.strip() else ""
    print(f"[{suite}] {line}", flush=True)

    with open(summary_path) as f:
        data = json.load(f)
    data["name"] = name
    data["suite"] = suite
    data["wall_driver_s"] = wall
    return data


def get_ordered_specs():
    base100 = dict(Nx=200, Nz=126, dx=0.5, cfl=0.65, nppc=16, theta_e=0.36,
                   eps_pert=0.25, smooth_J=2, smooth_V=4, tracers=15000, diag=20, seed=42, sheet="ff")
    ordered_specs = []

    # ---- SUITE A: Pair Plasma (mu=1) Magnetization & Guide-Field Scan ----
    for spair in [12.0, 25.0, 50.0]:
        tmax_a = 2.35 if spair == 50.0 else 2.0
        extra = dict(edge_e=2.32566, edge_i=4.12513) if spair == 12.0 else {}
        p = dict(base100, mu=1.0, sigma_e=2.0 * spair, bg=0.0, tmax=tmax_a, **extra)
        ordered_specs.append((f"SA_pair_s{int(spair)}_bg00", "SuiteA_pair", p))
    for bg in [0.2, 0.5, 1.0]:
        extra = dict(edge_e=2.0738) if abs(bg - 1.0) < 1e-6 else {}
        p = dict(base100, mu=1.0, sigma_e=24.0, bg=bg, tmax=2.2, **extra)
        ordered_specs.append((f"SA_pair_s12_bg{int(round(bg*10)):02d}", "SuiteA_pair", p))
    for bg in [0.5, 1.0]:
        p = dict(base100, mu=1.0, sigma_e=50.0, bg=bg, tmax=2.2)
        ordered_specs.append((f"SA_pair_s25_bg{int(round(bg*10)):02d}", "SuiteA_pair", p))

    # ---- SUITE B: Electron-Proton (e-p) Fixed sigma_e=50 Scan ----
    for mu in [4.0, 16.0, 25.0, 64.0]:
        tmax_u = 2.2 if mu <= 25.0 else 2.5
        extra = {}
        if mu == 25.0:
            extra = dict(edge_e=2.79424)
        elif mu == 64.0:
            extra = dict(edge_e=4.05091, edge_i=2.79424)
        p = dict(base100, mu=mu, sigma_e=50.0, bg=0.0, tmax=tmax_u, **extra)
        ordered_specs.append((f"SB_ep_mu{int(mu)}_bg00", "SuiteB_ep", p))
    for bg in [0.2, 0.5, 1.0]:
        p = dict(base100, mu=25.0, sigma_e=50.0, bg=bg, tmax=2.3)
        ordered_specs.append((f"SB_ep_mu25_bg{int(round(bg*10)):02d}", "SuiteB_ep", p))

    # ---- SUITE D: Numerical Convergence Table (Lx=60 d_e, pair sigma=12, bg=0) ----
    base60 = dict(Nx=120, Nz=76, dx=0.5, cfl=0.65, nppc=16, mu=1.0, sigma_e=24.0,
                  theta_e=0.36, bg=0.0, eps_pert=0.25, tmax=2.0, smooth_J=2, smooth_V=4,
                  tracers=15000, diag=20, seed=42, sheet="ff")
    conv_specs = [
        ("SD_base_dx050", dict(base60)),
        ("SD_dx0375",     dict(base60, Nx=160, Nz=100, dx=0.375)),
        ("SD_dx025",      dict(base60, Nx=240, Nz=150, dx=0.25)),
        ("SD_cfl040",     dict(base60, cfl=0.40)),
        ("SD_nppc32",     dict(base60, nppc=32)),
        ("SD_nppc64",     dict(base60, nppc=64)),
        ("SD_smV2",       dict(base60, smooth_V=2)),
        ("SD_smV8",       dict(base60, smooth_V=8)),
    ]
    for cname, cp in conv_specs:
        ordered_specs.append((cname, "SuiteD_convergence", cp))

    # ---- SUITE C: System-Size Scaling (Pair & e-p) ----
    for nx, nz in [(280, 176), (360, 226)]:
        lx = int(round(nx * 0.5))
        p = dict(base100, Nx=nx, Nz=nz, mu=1.0, sigma_e=24.0, bg=0.0, tmax=2.0)
        ordered_specs.append((f"SC_pair_Lx{lx}", "SuiteC_size", p))
    for nx, nz in [(120, 76), (280, 176), (320, 200)]:
        lx = int(round(nx * 0.5))
        p = dict(base100, Nx=nx, Nz=nz, mu=25.0, sigma_e=50.0, bg=0.0, tmax=(3.5 if lx == 60 else 2.2))
        ordered_specs.append((f"SC_ep25_Lx{lx}", "SuiteC_size", p))

    # ---- SUITE E: Magnetically Dominated High-sigma_i e-p Suite (sigma_i >= 4, sigma_tot >= 3.94) ----
    baseE = dict(dx=0.5, nppc=12, theta_e=0.36, eps_pert=0.25, smooth_J=2, smooth_V=4,
                 tracers=15000, diag=25, seed=42)
    ordered_specs.append(("SE_ep_mu16_si6_Lx140", "SuiteE_high_sigma_i",
                          dict(baseE, sheet="ff", share_J=0, Nx=280, Nz=176, cfl=0.55, mu=16.0, sigma_e=100.0, bg=0.0, tmax=2.2,
                               edge_e=3.24363, edge_i=2.17999)))
    ordered_specs.append(("SE_ep_mu25_si6_Lx140", "SuiteE_high_sigma_i",
                          dict(baseE, sheet="ff", share_J=0, Nx=280, Nz=176, cfl=0.50, mu=25.0, sigma_e=150.0, bg=0.0, tmax=2.2,
                               edge_e=3.80511, edge_i=13.1193)))
    ordered_specs.append(("SE_ep_mu25_si6_seed137_Lx140", "SuiteE_high_sigma_i",
                          dict(baseE, sheet="ff", share_J=0, Nx=280, Nz=176, cfl=0.50, mu=25.0, sigma_e=150.0, bg=0.0, tmax=2.2, seed=137,
                               edge_e=3.805109, edge_i=8.684172)))
    ordered_specs.append(("SE_ep_mu25_si6_bg05_Lx140", "SuiteE_high_sigma_i",
                          dict(baseE, sheet="ff", share_J=0, Nx=280, Nz=176, cfl=0.50, mu=25.0, sigma_e=150.0, bg=0.5, tmax=2.2,
                               edge_e=2.8901, edge_i=2.19513)))
    ordered_specs.append(("SE_ep_mu64_si4_ff_Lx160", "SuiteE_high_sigma_i",
                          dict(baseE, sheet="ff", share_J=0, delta0=6.0, Nx=320, Nz=200, cfl=0.45, mu=64.0, sigma_e=256.0, bg=0.0, tmax=2.4,
                               edge_e=54.5085)))
    ordered_specs.append(("SE_ep_mu64_si4_harris_Lx140", "SuiteE_high_sigma_i",
                          dict(baseE, sheet="harris", delta0=3.0, Nx=280, Nz=176, cfl=0.45, mu=64.0, sigma_e=256.0, bg=0.0, tmax=2.2,
                               edge_e=8.36162, edge_i=54.5085)))

    # ---- SUITE F: Pair Benchmark Reconciliation (Force-Free Lx=140,200 extended & Harris Lx=100,200) ----
    ordered_specs.append(("SF_pair_s50_ff_Lx140", "SuiteF_benchmark_s50",
                          dict(baseE, sheet="ff", Nx=280, Nz=176, cfl=0.65, mu=1.0, sigma_e=100.0, bg=0.0, tmax=2.25)))
    ordered_specs.append(("SF_pair_s50_ff_Lx200", "SuiteF_benchmark_s50",
                          dict(baseE, sheet="ff", Nx=400, Nz=250, cfl=0.65, mu=1.0, sigma_e=100.0, bg=0.0, tmax=2.30)))
    ordered_specs.append(("SF_pair_s50_harris_Lx100", "SuiteF_benchmark_s50",
                          dict(base100, sheet="harris", delta0=2.5, mu=1.0, sigma_e=100.0, bg=0.0, tmax=2.2,
                               edge_e=1.90954, edge_i=1.67264)))
    ordered_specs.append(("SF_pair_s50_harris_Lx200", "SuiteF_benchmark_s50",
                          dict(baseE, sheet="harris", delta0=2.5, Nx=400, Nz=250, cfl=0.65, mu=1.0, sigma_e=100.0, bg=0.0, tmax=2.2)))
    ordered_specs.append(("SF_pair_s12_harris_Lx100", "SuiteF_benchmark_s50",
                          dict(base100, sheet="harris", delta0=2.0, mu=1.0, sigma_e=24.0, bg=0.0, tmax=2.0,
                               edge_e=2.32566, edge_i=2.6081)))

    return ordered_specs


def write_summary_csv(runs, out_csv):
    fields = [
        "name", "suite", "sheet", "species", "thresh_mode", "k", "ek_thresh_me",
        "has_tail", "ek_inj_spec", "ek_hi_spec", "tail_decades", "p_spec",
        "Lx", "dx", "nppc", "mu", "sigma_e", "sigma_i", "sigma_tot", "sigma_pair", "bg", "smooth_V",
        "delta0", "t_end_lc", "t_onset_EB_lc", "win1lc_span_lc", "median_min_By_B0",
        "gauss_max_err", "max_abs_energy_err", "psi_max", "eta_rec_peak", "n_inj",
        "frac_no_EgtB", "sh_unmag", "sh_remag", "sh_mag",
        "sh_direct", "sh_fermi", "sh_pickup", "sh_dir_mhd", "sh_fer_mhd", "sh_pik_mhd",
        "w_direct", "w_ni_mhd", "w_par", "w_fermi", "w_pickup", "w_pickup_mhd", "w_gradB",
        "w_unmag", "w_remag", "w_mag",
        "sh_dir_given_noEB", "sh_fer_given_noEB", "sh_pik_given_noEB",
        "sh_dir_given_EB", "sh_fer_given_EB", "sh_pik_given_EB",
    ]
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        for r in runs:
            base_meta = {k: r.get(k) for k in ["name", "suite", "Lx", "dx", "nppc", "mu", "sigma_e", "sigma_i",
                                               "sigma_tot", "sigma_pair", "bg", "smooth_V", "delta0",
                                               "t_end_lc", "t_onset_EB_lc", "win1lc_span_lc", "median_min_By_B0",
                                               "gauss_max_err", "max_abs_energy_err", "psi_max", "eta_rec_peak"]}
            base_meta["sheet"] = r.get("sheet", "ff")
            for sp_key, sp_label, ch in [("electrons", "e", "e"), ("ions", "i", "i")]:
                arr = r[sp_key]
                kb = r.get(f"k_bench_{ch}", 2)
                ht = r.get(f"has_tail_{ch}", None)
                ek_sp = r.get(f"ek_inj_spec_{ch}", None)
                modes = [("bench_k", kb, arr)]
                if sp_key + "_reconn" in r:
                    modes.append(("bench_reconn_end", kb, r[sp_key + "_reconn"]))
                if ht is True and ek_sp is not None and ek_sp > 0:
                    k_spec = min(range(len(arr)),
                                 key=lambda idx: abs(math.log(arr[idx]["ek_thresh_me"] / ek_sp)) if arr[idx]["n_inj"] >= 50 else 1e9)
                    modes.append(("spectral_edge", k_spec, arr))
                if sp_key + "_win1lc" in r:
                    modes.append(("bench_win1lc", kb, r[sp_key + "_win1lc"]))
                for mode, k_use, src_arr in modes:
                    row = dict(base_meta)
                    row.update(src_arr[k_use])
                    row["species"] = sp_label
                    row["thresh_mode"] = mode
                    row["has_tail"] = ht
                    row["ek_inj_spec"] = ek_sp
                    row["ek_hi_spec"] = r.get(f"ek_hi_spec_{ch}")
                    row["tail_decades"] = r.get(f"tail_decades_{ch}")
                    row["p_spec"] = r.get(f"p_spec_{ch}")
                    w.writerow(row)
                ee = r.get(f"exact_edge_{ch}")
                if isinstance(ee, dict):
                    for pop_k in ["reconn_end", "reconn_insep_cross", "reconn_inj_and_end", "all_post_onset"]:
                        if pop_k in ee and len(ee[pop_k]) >= 2:
                            row = dict(base_meta)
                            row.update(ee[pop_k][1])
                            row["k"] = -1
                            row["species"] = sp_label
                            row["thresh_mode"] = f"exact_edge_{pop_k}"
                            row["has_tail"] = ht
                            row["ek_inj_spec"] = ek_sp
                            row["ek_hi_spec"] = r.get(f"ek_hi_spec_{ch}")
                            row["tail_decades"] = r.get(f"tail_decades_{ch}")
                            row["p_spec"] = r.get(f"p_spec_{ch}")
                            w.writerow(row)


def main():
    t_start = time.time()
    resume = ("--resume" in sys.argv)
    total_cores = max(1, min(2, int(os.environ.get("OMP_NUM_THREADS", "2"))))
    if not (resume and os.path.exists(BIN_PATH)):
        compile_binary()

    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(total_cores)
    test_res = subprocess.run([BIN_PATH, "--test"], env=env, capture_output=True, text=True, check=True)
    print(test_res.stdout, flush=True)

    ordered_specs = get_ordered_specs()

    def est_cost(item):
        p = item[2]
        return p["Nx"] * p["Nz"] * p["nppc"] * (p["tmax"] / (p["cfl"] * p["dx"]))

    dispatch = [(n, s, p, 1, resume) for (n, s, p) in sorted(ordered_specs, key=est_cost, reverse=True)]
    print(f"\nDispatching {len(dispatch)} PC-005933 runs across {total_cores} workers (<= {total_cores} cores)...", flush=True)

    results_by_name = {}
    with ProcessPoolExecutor(max_workers=total_cores) as ex:
        futs = [ex.submit(run_case, sp) for sp in dispatch]
        for fut in as_completed(futs):
            d = fut.result()
            results_by_name[d["name"]] = d

    runs = [results_by_name[n] for (n, _, _) in ordered_specs]

    out_json = os.path.join(SUB_DIR, "pic_injection_results.json")
    with open(out_json, "w") as f:
        json.dump({
            "unit_tests_stdout": test_res.stdout,
            "total_wall_s": time.time() - t_start,
            "runs": runs,
        }, f, indent=2, allow_nan=False)

    write_summary_csv(runs, os.path.join(SUB_DIR, "pic_injection_summary.csv"))

    rep_list = [
        "SA_pair_s12_bg00", "SA_pair_s50_bg00", "SA_pair_s12_bg10",
        "SB_ep_mu25_bg00", "SB_ep_mu25_bg10", "SB_ep_mu64_bg00",
        "SC_pair_Lx180", "SC_ep25_Lx160",
        "SE_ep_mu16_si6_Lx140", "SE_ep_mu25_si6_Lx140", "SE_ep_mu25_si6_seed137_Lx140",
        "SE_ep_mu25_si6_bg05_Lx140", "SE_ep_mu64_si4_ff_Lx160", "SE_ep_mu64_si4_harris_Lx140",
        "SF_pair_s50_ff_Lx140", "SF_pair_s50_ff_Lx200", "SF_pair_s50_harris_Lx100",
        "SF_pair_s50_harris_Lx200", "SF_pair_s12_harris_Lx100",
    ]
    for rep in rep_list:
        src = os.path.join(TMP_DIR, rep + "_spectra.csv")
        if os.path.exists(src):
            shutil.copy2(src, os.path.join(SUB_DIR, rep + "_spectra.csv"))

    print(f"\nALL {len(runs)} PC-005933 PIC RUNS COMPLETE in {(time.time()-t_start)/60.0:.2f} min!", flush=True)


if __name__ == "__main__":
    main()
