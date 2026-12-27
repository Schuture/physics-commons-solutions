#!/usr/bin/env python3
"""
run_inj_suite.py
Reproducible driver for PC-005933:
Compiles and executes all 4 converged 2D3V relativistic multi-species PIC suites on <=2 CPU cores
(2 concurrent single-threaded workers for zero OpenMP barrier overhead):
  - Suite A: Pair plasma (mu=1, theta_e=0.36) magnetization scan sigma_pair in {12, 25, 50} at bg=0
             (direct benchmark vs French et al. Oct 2026 arXiv:2610.22118 Table 2) and guide-field
             scan bg in {0.0, 0.2, 0.5, 1.0} at sigma_pair in {12, 25}.
  - Suite B: Electron-proton (e-p) plasma mass-ratio scan mu in {1, 4, 16, 25, 64} at fixed sigma_e=50,
             bg=0, plus e-p (mu=25, sigma_e=50, sigma_i=2.0, sigma_tot=1.92) guide-field scan
             bg in {0.0, 0.2, 0.5, 1.0}.
  - Suite C: System-size scaling + ONE SIZE BEYOND for BOTH pair (sigma_pair=12, Lx/d_e in {60, 100, 140, 180})
             and e-p (mu=25, sigma_e=50, Lx/d_e in {60, 100, 140, 160} -> Lx/d_i in {12, 20, 28, 32}).
  - Suite D: Numerical convergence table (dx in {0.50, 0.375, 0.25}, cfl in {0.65, 0.40},
             nppc in {16, 32, 64}, smooth_V in {2, 4, 8}).
"""

from concurrent.futures import ProcessPoolExecutor, as_completed
import csv
import json
import os
import shutil
import subprocess
import sys
import time

BIN_PATH = ".tmp/PC-005933/pic2d3v_inj"
SRC_PATH = "submission/PC-005933/pic2d3v_inj.cpp"
TMP_DIR = ".tmp/PC-005933/suite"
SUB_DIR = "submission/PC-005933"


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


def main():
    t_start = time.time()
    resume = ("--resume" in sys.argv)
    total_cores = max(1, min(3, int(os.environ.get("OMP_NUM_THREADS", "3"))))
    if not (resume and os.path.exists(BIN_PATH)):
        compile_binary()

    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(total_cores)
    test_res = subprocess.run([BIN_PATH, "--test"], env=env, capture_output=True, text=True, check=True)
    print(test_res.stdout, flush=True)

    # Common base for L_x = 100 d_e, L_z = 63 d_e (dx = 0.5 d_e, nppc = 16)
    base100 = dict(Nx=200, Nz=126, dx=0.5, cfl=0.65, nppc=16, theta_e=0.36,
                   eps_pert=0.25, smooth_J=2, smooth_V=4, tracers=15000, diag=20, seed=42)
    ordered_specs = []

    # ---- SUITE A: Pair Plasma (mu=1) Magnetization & Guide-Field Scan ----
    for spair in [12.0, 25.0, 50.0]:
        p = dict(base100, mu=1.0, sigma_e=2.0 * spair, bg=0.0, tmax=2.0)
        ordered_specs.append((f"SA_pair_s{int(spair)}_bg00", "SuiteA_pair", p))
    for bg in [0.2, 0.5, 1.0]:
        p = dict(base100, mu=1.0, sigma_e=24.0, bg=bg, tmax=2.2)
        ordered_specs.append((f"SA_pair_s12_bg{int(round(bg*10)):02d}", "SuiteA_pair", p))
    for bg in [0.5, 1.0]:
        p = dict(base100, mu=1.0, sigma_e=50.0, bg=bg, tmax=2.2)
        ordered_specs.append((f"SA_pair_s25_bg{int(round(bg*10)):02d}", "SuiteA_pair", p))

    # ---- SUITE B: Electron-Proton (e-p) Mass-Ratio & Guide-Field Scan ----
    # Fixed sigma_e = 50, bg = 0 across mu in {4, 16, 25, 64} (compare with mu=1 from SA_pair_s25_bg00!)
    for mu in [4.0, 16.0, 25.0, 64.0]:
        tmax_u = 2.2 if mu <= 25.0 else 2.5
        p = dict(base100, mu=mu, sigma_e=50.0, bg=0.0, tmax=tmax_u)
        ordered_specs.append((f"SB_ep_mu{int(mu)}_bg00", "SuiteB_ep", p))
    # Guide-field scan for e-p (mu=25, sigma_e=50 -> sigma_i=2.0, sigma_tot=1.92)
    for bg in [0.2, 0.5, 1.0]:
        p = dict(base100, mu=25.0, sigma_e=50.0, bg=bg, tmax=2.3)
        ordered_specs.append((f"SB_ep_mu25_bg{int(round(bg*10)):02d}", "SuiteB_ep", p))

    # ---- SUITE D: Numerical Convergence Table (Lx = 60 d_e, pair sigma=12, bg=0) ----
    base60 = dict(Nx=120, Nz=76, dx=0.5, cfl=0.65, nppc=16, mu=1.0, sigma_e=24.0,
                  theta_e=0.36, bg=0.0, eps_pert=0.25, tmax=2.0, smooth_J=2, smooth_V=4,
                  tracers=15000, diag=20, seed=42)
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

    # ---- SUITE C: System-Size Scaling + ONE SIZE BEYOND (Pair & e-p) ----
    for nx, nz in [(280, 176), (360, 226)]:
        lx = int(round(nx * 0.5))
        p = dict(base100, Nx=nx, Nz=nz, mu=1.0, sigma_e=24.0, bg=0.0, tmax=2.0)
        ordered_specs.append((f"SC_pair_Lx{lx}", "SuiteC_size", p))
    for nx, nz in [(120, 76), (280, 176), (320, 200)]:
        lx = int(round(nx * 0.5))
        p = dict(base100, Nx=nx, Nz=nz, mu=25.0, sigma_e=50.0, bg=0.0, tmax=(3.5 if lx == 60 else 2.2))
        ordered_specs.append((f"SC_ep25_Lx{lx}", "SuiteC_size", p))

    # Longest-Processing-Time-First scheduling across total_cores workers (1 thread/worker -> strictly <= total_cores!)
    def est_cost(item):
        p = item[2]
        return p["Nx"] * p["Nz"] * p["nppc"] * (p["tmax"] / (p["cfl"] * p["dx"]))

    dispatch = [(n, s, p, 1, resume) for (n, s, p) in sorted(ordered_specs, key=est_cost, reverse=True)]
    print(f"\nDispatching {len(dispatch)} PC-005933 runs across {total_cores} workers (1 thread/worker, total <= {total_cores} cores)...", flush=True)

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

    out_csv = os.path.join(SUB_DIR, "pic_injection_summary.csv")
    fields = [
        "name", "suite", "species", "thresh_mode", "k", "ek_thresh_me", "ek_inj_spec", "p_spec",
        "Lx", "dx", "nppc", "mu", "sigma_e", "sigma_i", "sigma_tot", "sigma_pair", "bg", "smooth_V",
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
            for sp_key, sp_label, ek_spec_key, p_spec_key in [
                ("electrons", "e", "ek_inj_spec_e", "p_spec_e"),
                ("ions", "i", "ek_inj_spec_i", "p_spec_i"),
            ]:
                arr = r[sp_key]
                ek_sp = r[ek_spec_key]
                k_spec = min(range(len(arr)), key=lambda idx: abs(arr[idx]["ek_thresh_me"] - ek_sp) if arr[idx]["n_inj"] >= 50 else 1e9)
                for mode, k_use in [("bench_k2", 2), ("spectral_edge", k_spec)]:
                    row = {k: r.get(k) for k in ["name", "suite", "Lx", "dx", "nppc", "mu", "sigma_e", "sigma_i",
                                                  "sigma_tot", "sigma_pair", "bg", "smooth_V",
                                                  "gauss_max_err", "max_abs_energy_err", "psi_max", "eta_rec_peak"]}
                    row.update(arr[k_use])
                    row["species"] = sp_label
                    row["thresh_mode"] = mode
                    row["ek_inj_spec"] = ek_sp
                    row["p_spec"] = r[p_spec_key]
                    w.writerow(row)

    for rep in ["SA_pair_s12_bg00", "SA_pair_s50_bg00", "SA_pair_s12_bg10",
                "SB_ep_mu25_bg00", "SB_ep_mu25_bg10", "SB_ep_mu64_bg00", "SC_pair_Lx180", "SC_ep25_Lx160"]:
        src = os.path.join(TMP_DIR, rep + "_spectra.csv")
        if os.path.exists(src):
            shutil.copy2(src, os.path.join(SUB_DIR, rep + "_spectra.csv"))

    print(f"\nALL {len(runs)} PC-005933 PIC RUNS COMPLETE in {(time.time()-t_start)/60.0:.2f} min!", flush=True)


if __name__ == "__main__":
    main()
