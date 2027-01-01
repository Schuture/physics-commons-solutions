#!/usr/bin/env python3
"""
Master reproducible simulation driver for PC-006659.
Compiles submission/PC-006659/sim_reconnection.cpp and executes:
  1. Limiting-case benchmarks (Mallet+2026 + carrier lift, Buchner-Zelenyi, Maxwell/conservation/GC limit)
  2. Proton full-orbit Boris + paired Littlejohn GC suite (MMS-calibrated plasma-frame turbulence,
     band ablation, component ablation, guide-field scan, turbulence amplitude scan, distance-from-X-line slabs)
  3. Electron full-orbit Boris + paired Littlejohn GC suite (m_i/m_e = 400 full ablation/guide-field suite
     + mass-ratio scaling 100 -> 400 -> physical 1836.15 with Band II/III/IV ablation at m_i/m_e = 1836.15)
  4. Full 4-axis convergence tables (dt, N_k, N_p, L_x + seed uncertainty) including ONE SIZE BEYOND production.

Uses OMP_NUM_THREADS=3 (respecting swarm CPU budget).
Outputs:
  - submission/PC-006659/sim_results.json
  - submission/PC-006659/convergence_tables.csv
  - submission/PC-006659/slab_partition.csv
"""
import csv
import json
import os
import subprocess
import time

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
BIN = "./.tmp/PC-006659/sim_reconnection"
RUN_DIR = "./.tmp/PC-006659/runs"
SRC = os.path.join(SCRIPT_DIR, "sim_reconnection.cpp")
OUT_JSON = os.path.join(SCRIPT_DIR, "sim_results.json")
OUT_CONV_CSV = os.path.join(SCRIPT_DIR, "convergence_tables.csv")
OUT_SLAB_CSV = os.path.join(SCRIPT_DIR, "slab_partition.csv")

# Exact cross-event median plasma-frame MMS calibration from submission/PC-006659/mms_calibration.json
MMS_DB = ["0.553", "0.176", "0.00608", "0.00047"]
MMS_DE = ["0.428", "0.540", "0.332", "0.0175"]


def compile_solver():
    os.makedirs(os.path.dirname(BIN), exist_ok=True)
    os.makedirs(RUN_DIR, exist_ok=True)
    cmd = [
        "g++", "-O3", "-march=native", "-fno-math-errno", "-fno-trapping-math",
        "-std=c++17", "-fopenmp", SRC, "-o", BIN
    ]
    print("Compiling:", " ".join(cmd), flush=True)
    subprocess.run(cmd, check=True)


def run_case(name, extra_args):
    cache_file = os.path.join(RUN_DIR, f"{name}.json")
    if os.path.exists(cache_file) and os.path.getsize(cache_file) > 50:
        with open(cache_file) as f:
            return json.load(f)
    env = os.environ.copy()
    env.setdefault("OMP_NUM_THREADS", str(min(os.cpu_count() or 2, 3)))
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    env["NUMEXPR_NUM_THREADS"] = "1"
    cmd = [BIN] + extra_args
    t0 = time.time()
    out = subprocess.check_output(cmd, env=env, text=True)
    dt = time.time() - t0
    data = json.loads(out)
    data["_wall_sec"] = round(dt, 2)
    with open(cache_file, "w") as f:
        json.dump(data, f, indent=2)
    # Compact live progress line
    if "boris" in data:
        b = data["boris"]
        g = data.get("gc", {})
        print(f"  [OK {dt:5.1f}s] {name:28s} | Boris dE={b['mean_dE']:.4f} Wmu={b['work']['W_mu']:.4f} "
              f"Wnonad={b['work']['W_nonad']:.4f} rmslnmu={b['mu_breaking']['rms_lnmu']:.2f} "
              f"| GC dE={g.get('mean_dE', float('nan')):.4f} | err={b['max_E_id_err']:.1e}", flush=True)
    else:
        print(f"  [OK {dt:5.1f}s] {name}", flush=True)
    return data


def base_p(N_p=16000, N_k=64, dt_omega=0.02, T_max=50.0, L_x=40.0, b_g=0.10,
           turb_scale=1.0, band_mask=15, field_mode=0, seed=42, run_gc=1, omega_cap=0.0):
    args = [
        "--mode", "run", "--species", "proton",
        "--beta_i", "0.20", "--beta_e", "0.05",
        "--b_g", str(b_g), "--b_z0", "0.15", "--b_hall", "0.15", "--E_rec", "0.10",
        "--L_x", str(L_x), "--turb_scale", str(turb_scale),
        "--band_mask", str(band_mask), "--field_mode", str(field_mode),
        "--N_k", str(N_k), "--N_p", str(N_p),
        "--dt_omega", str(dt_omega), "--T_max", str(T_max),
        "--seed", str(seed), "--run_gc", str(run_gc), "--diag_stride", "1",
        "--dB"] + MMS_DB + ["--dE_perp"] + MMS_DE
    if omega_cap > 0:
        args += ["--omega_cap", str(omega_cap)]
    return args


def base_e(mass_ratio=400.0, N_p=2000, N_k=64, dt_omega=0.05, T_max=3.5, L_x=40.0, b_g=0.10,
           turb_scale=1.0, band_mask=15, field_mode=0, seed=42, run_gc=1, diag_stride=4):
    return [
        "--mode", "run", "--species", "electron", "--mass_ratio", str(mass_ratio),
        "--beta_i", "0.20", "--beta_e", "0.05",
        "--b_g", str(b_g), "--b_z0", "0.15", "--b_hall", "0.15", "--E_rec", "0.10",
        "--L_x", str(L_x), "--turb_scale", str(turb_scale),
        "--band_mask", str(band_mask), "--field_mode", str(field_mode),
        "--N_k", str(N_k), "--N_p", str(N_p),
        "--dt_omega", str(dt_omega), "--T_max", str(T_max),
        "--seed", str(seed), "--run_gc", str(run_gc), "--diag_stride", str(diag_stride),
        "--dB"] + MMS_DB + ["--dE_perp"] + MMS_DE


def main():
    t_start = time.time()
    compile_solver()
    results = {"benchmarks": {}, "proton": {}, "electron": {}, "convergence": {}}

    print("\n=== 1. LIMITING-CASE BENCHMARKS ===", flush=True)
    results["benchmarks"]["mallet"] = run_case("bench_mallet", ["--mode", "bench_mallet"])
    results["benchmarks"]["buchner_zelenyi"] = run_case("bench_bz", ["--mode", "bench_bz"])
    results["benchmarks"]["conservation"] = run_case(
        "bench_conservation", ["--mode", "bench_conservation", "--N_k", "64", "--dB"] + MMS_DB + ["--dE_perp"] + MMS_DE
    )

    print("\n=== 2. PROTON PRODUCTION, ABLATION & PARAMETER SCANS ===", flush=True)
    # Flagship production: N_p=16000, N_k=64, dt_omega=0.02, L_x=40, T_max=50
    results["proton"]["base_full"] = run_case("p_base_full", base_p())
    results["proton"]["laminar"] = run_case("p_laminar", base_p(turb_scale=0.0))
    # Band ablations (Band I MHD, Band II Ion-Kinetic, Band III low-LH resolved at dt=0.005)
    results["proton"]["band1_MHD"] = run_case("p_band1_MHD", base_p(band_mask=1, run_gc=0))
    results["proton"]["band2_IonKin"] = run_case("p_band2_IonKin", base_p(band_mask=2, run_gc=0))
    results["proton"]["band3_LH"] = run_case("p_band3_LH", base_p(band_mask=4, N_p=8000, dt_omega=0.005, omega_cap=80.0, run_gc=0))
    # Component ablations
    results["proton"]["EM_only"] = run_case("p_EM_only", base_p(field_mode=1, run_gc=0))
    results["proton"]["ES_only"] = run_case("p_ES_only", base_p(field_mode=2, run_gc=0))
    results["proton"]["no_Epar"] = run_case("p_no_Epar", base_p(field_mode=3, run_gc=0))
    # Guide-field scan (both laminar and turbulent, testing Theorem 3 crossover!)
    for bg, tag in [(0.0, "bg0p0"), (0.3, "bg0p3"), (1.0, "bg1p0")]:
        results["proton"][f"turb_{tag}"] = run_case(f"p_turb_{tag}", base_p(b_g=bg, turb_scale=1.0, run_gc=1))
        results["proton"][f"lam_{tag}"] = run_case(f"p_lam_{tag}", base_p(b_g=bg, turb_scale=0.0, run_gc=1))
    # Turbulence amplitude scan (0.0 already done as laminar, 1.0 as base_full)
    results["proton"]["scale_0p5"] = run_case("p_scale_0p5", base_p(turb_scale=0.5, run_gc=1))
    results["proton"]["scale_1p5"] = run_case("p_scale_1p5", base_p(turb_scale=1.5, run_gc=1))

    print("\n=== 3. PROTON 4-AXIS CONVERGENCE SUITE (+ ONE SIZE BEYOND) ===", flush=True)
    # Time step: 0.04, 0.02 (prod), 0.01, 0.005 (beyond)
    results["convergence"]["p_dt_0p04"] = run_case("conv_p_dt_0p04", base_p(dt_omega=0.04, run_gc=0))
    results["convergence"]["p_dt_0p01"] = run_case("conv_p_dt_0p01", base_p(dt_omega=0.01, run_gc=0))
    results["convergence"]["p_dt_0p005"] = run_case("conv_p_dt_0p005", base_p(dt_omega=0.005, run_gc=0))
    # Spectral modes N_k: 32, 64 (prod), 128, 256 (beyond)
    results["convergence"]["p_Nk_32"] = run_case("conv_p_Nk_32", base_p(N_k=32, run_gc=0))
    results["convergence"]["p_Nk_128"] = run_case("conv_p_Nk_128", base_p(N_k=128, run_gc=0))
    results["convergence"]["p_Nk_256"] = run_case("conv_p_Nk_256", base_p(N_k=256, run_gc=0))
    # Particle count N_p: 4000, 16000 (prod), 32000, 64000 (beyond)
    results["convergence"]["p_Np_4000"] = run_case("conv_p_Np_4000", base_p(N_p=4000, run_gc=0))
    results["convergence"]["p_Np_32000"] = run_case("conv_p_Np_32000", base_p(N_p=32000, run_gc=0))
    results["convergence"]["p_Np_64000"] = run_case("conv_p_Np_64000", base_p(N_p=64000, run_gc=0))
    # System size L_x: 20, 40 (prod), 60 (beyond)
    results["convergence"]["p_Lx_20"] = run_case("conv_p_Lx_20", base_p(L_x=20.0, run_gc=0))
    results["convergence"]["p_Lx_60"] = run_case("conv_p_Lx_60", base_p(L_x=60.0, T_max=75.0, run_gc=0))
    # Independent random turbulence realizations (seeds 137, 2026)
    results["convergence"]["p_seed_137"] = run_case("conv_p_seed_137", base_p(seed=137, run_gc=0))
    results["convergence"]["p_seed_2026"] = run_case("conv_p_seed_2026", base_p(seed=2026, run_gc=0))

    print("\n=== 4. ELECTRON PRODUCTION, ABLATION, GUIDE FIELD & PHYSICAL m_i/m_e=1836.15 ===", flush=True)
    # Production electron suite at m_i/m_e = 400 (all 4 bands resolved!)
    results["electron"]["base_400"] = run_case("e_base_400", base_e(mass_ratio=400.0, run_gc=1))
    results["electron"]["laminar_400"] = run_case("e_laminar_400", base_e(mass_ratio=400.0, turb_scale=0.0, run_gc=1))
    # Individual band ablations for electrons
    results["electron"]["band1_MHD_400"] = run_case("e_band1_400", base_e(mass_ratio=400.0, band_mask=1, run_gc=0))
    results["electron"]["band2_IonKin_400"] = run_case("e_band2_400", base_e(mass_ratio=400.0, band_mask=2, run_gc=0))
    results["electron"]["band3_LHWhist_400"] = run_case("e_band3_400", base_e(mass_ratio=400.0, band_mask=4, run_gc=0))
    results["electron"]["band4_ElecKin_400"] = run_case("e_band4_400", base_e(mass_ratio=400.0, band_mask=8, run_gc=0))
    # Component ablations for electrons
    results["electron"]["EM_only_400"] = run_case("e_EM_only_400", base_e(mass_ratio=400.0, field_mode=1, run_gc=0))
    results["electron"]["ES_only_400"] = run_case("e_ES_only_400", base_e(mass_ratio=400.0, field_mode=2, run_gc=0))
    results["electron"]["no_Epar_400"] = run_case("e_no_Epar_400", base_e(mass_ratio=400.0, field_mode=3, run_gc=0))
    # Guide-field scan for electrons (testing low-B neutral sheet resonance & crossover!)
    for bg, tag in [(0.0, "bg0p0"), (0.3, "bg0p3"), (1.0, "bg1p0")]:
        results["electron"][f"turb_{tag}_400"] = run_case(f"e_turb_{tag}_400", base_e(mass_ratio=400.0, b_g=bg, run_gc=1))
        results["electron"][f"lam_{tag}_400"] = run_case(f"e_lam_{tag}_400", base_e(mass_ratio=400.0, b_g=bg, turb_scale=0.0, run_gc=1))

    # Electron convergence table (dt_omega, N_k, N_p, diag_stride, L_x + ONE SIZE BEYOND)
    print("\n=== 5. ELECTRON CONVERGENCE & PHYSICAL MASS RATIO m_i/m_e = 1836.15 ===", flush=True)
    results["convergence"]["e_dt_0p10"] = run_case("conv_e_dt_0p10", base_e(mass_ratio=400.0, dt_omega=0.10, run_gc=0))
    results["convergence"]["e_dt_0p025"] = run_case("conv_e_dt_0p025", base_e(mass_ratio=400.0, dt_omega=0.025, run_gc=0))
    results["convergence"]["e_stride_1"] = run_case("conv_e_stride_1", base_e(mass_ratio=400.0, diag_stride=1, run_gc=0))
    results["convergence"]["e_Nk_32"] = run_case("conv_e_Nk_32", base_e(mass_ratio=400.0, N_k=32, run_gc=0))
    results["convergence"]["e_Nk_128"] = run_case("conv_e_Nk_128", base_e(mass_ratio=400.0, N_k=128, run_gc=0))
    results["convergence"]["e_Np_4000"] = run_case("conv_e_Np_4000", base_e(mass_ratio=400.0, N_p=4000, run_gc=0))
    results["convergence"]["e_Lx_60_fixedT"] = run_case("conv_e_Lx_60_fixedT", base_e(mass_ratio=400.0, L_x=60.0, T_max=3.5, run_gc=0))
    results["convergence"]["e_Lx_60_extT"] = run_case("conv_e_Lx_60_extT", base_e(mass_ratio=400.0, L_x=60.0, T_max=5.0, run_gc=0))
    results["convergence"]["e_seed_137"] = run_case("conv_e_seed_137", base_e(mass_ratio=400.0, seed=137, run_gc=0))

    # Mass-ratio scaling: m_i/m_e = 100 -> 400 -> PHYSICAL 1836.15!
    results["electron"]["mr_100_full"] = run_case("e_mr100_full", base_e(mass_ratio=100.0, T_max=7.0, run_gc=1))
    results["electron"]["mr_1836_full"] = run_case("e_mr1836_full", base_e(mass_ratio=1836.15, N_p=1500, dt_omega=0.08, T_max=1.8, diag_stride=6, run_gc=1))
    results["electron"]["mr_1836_laminar"] = run_case("e_mr1836_lam", base_e(mass_ratio=1836.15, N_p=1500, dt_omega=0.08, T_max=1.8, turb_scale=0.0, diag_stride=6, run_gc=1))
    results["electron"]["mr_1836_band2"] = run_case("e_mr1836_band2", base_e(mass_ratio=1836.15, N_p=1500, dt_omega=0.08, T_max=1.8, band_mask=2, diag_stride=6, run_gc=0))
    results["electron"]["mr_1836_band3"] = run_case("e_mr1836_band3", base_e(mass_ratio=1836.15, N_p=1500, dt_omega=0.08, T_max=1.8, band_mask=4, diag_stride=6, run_gc=0))
    results["electron"]["mr_1836_band4"] = run_case("e_mr1836_band4", base_e(mass_ratio=1836.15, N_p=1500, dt_omega=0.08, T_max=1.8, band_mask=8, diag_stride=6, run_gc=0))

    with open(OUT_JSON, "w") as f:
        json.dump(results, f, indent=2)

    # Export compact CSV tables for easy physicist inspection
    with open(OUT_CONV_CSV, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["case", "species", "mass_ratio", "dt_omega", "N_k", "N_p", "L_x", "seed",
                    "mean_dE", "W_mu", "W_nonad", "W_demag", "W_fermi", "W_parturb", "rms_lnmu", "frac_nt5_E", "max_E_id_err"])
        conv_list = [
            ("p_dt_0p04", results["convergence"]["p_dt_0p04"]),
            ("p_prod_base", results["proton"]["base_full"]),
            ("p_dt_0p01", results["convergence"]["p_dt_0p01"]),
            ("p_dt_0p005_beyond", results["convergence"]["p_dt_0p005"]),
            ("p_Nk_32", results["convergence"]["p_Nk_32"]),
            ("p_Nk_128", results["convergence"]["p_Nk_128"]),
            ("p_Nk_256_beyond", results["convergence"]["p_Nk_256"]),
            ("p_Np_4000", results["convergence"]["p_Np_4000"]),
            ("p_Np_32000", results["convergence"]["p_Np_32000"]),
            ("p_Np_64000_beyond", results["convergence"]["p_Np_64000"]),
            ("p_Lx_20", results["convergence"]["p_Lx_20"]),
            ("p_Lx_60_beyond", results["convergence"]["p_Lx_60"]),
            ("p_seed_137", results["convergence"]["p_seed_137"]),
            ("p_seed_2026", results["convergence"]["p_seed_2026"]),
            ("e_dt_0p10", results["convergence"]["e_dt_0p10"]),
            ("e_prod_400", results["electron"]["base_400"]),
            ("e_dt_0p025_beyond", results["convergence"]["e_dt_0p025"]),
            ("e_stride_1", results["convergence"]["e_stride_1"]),
            ("e_Nk_32", results["convergence"]["e_Nk_32"]),
            ("e_Nk_128_beyond", results["convergence"]["e_Nk_128"]),
            ("e_Np_4000_beyond", results["convergence"]["e_Np_4000"]),
            ("e_Lx_60_fixedT_beyond", results["convergence"]["e_Lx_60_fixedT"]),
            ("e_Lx_60_extT", results["convergence"]["e_Lx_60_extT"]),
            ("e_seed_137", results["convergence"]["e_seed_137"]),
        ]
        for label, d in conv_list:
            p = d["params"]; b = d["boris"]
            w.writerow([label, p["species"], p["mass_ratio"], p["dt_omega"], p["N_k"], p["N_p"], p["L_x"], p["seed"],
                        f"{b['mean_dE']:.5f}", f"{b['work']['W_mu']:.5f}", f"{b['work']['W_nonad']:.5f}",
                        f"{b['work']['W_demag']:.5f}", f"{b['work']['W_fermi']:.5f}", f"{b['work']['W_parturb']:.5f}",
                        f"{b['mu_breaking']['rms_lnmu']:.4f}", f"{b['final_dist']['frac_nt5_E']:.4f}", f"{b['max_E_id_err']:.2e}"])

    with open(OUT_SLAB_CSV, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["case", "model", "x_lo", "x_hi", "n_samp", "u_x", "E_bulk", "E_th_core", "E_nt_core",
                    "frac_bulk", "frac_th_core", "frac_nt_core", "frac_nt5_E", "frac_nt10_E",
                    "W_tot", "W_mu", "W_nonad", "W_demag", "W_fermi", "W_parturb", "rms_lnmu", "frac_kappa_lt3"])
        for cname, d in [
            ("p_base_full", results["proton"]["base_full"]),
            ("p_laminar", results["proton"]["laminar"]),
            ("p_Lx_60", results["convergence"]["p_Lx_60"]),
            ("e_base_400", results["electron"]["base_400"]),
            ("e_laminar_400", results["electron"]["laminar_400"]),
            ("e_mr1836_full", results["electron"]["mr_1836_full"]),
        ]:
            for mdl in ["boris", "gc"]:
                if mdl not in d:
                    continue
                for s in d[mdl]["slabs"]:
                    w.writerow([cname, mdl, s["x_lo"], s["x_hi"], s["n_samp"], f"{s['u_x']:.4f}",
                                f"{s['E_bulk']:.5f}", f"{s['E_th_core']:.5f}", f"{s['E_nt_core']:.5f}",
                                f"{s['frac_bulk']:.4f}", f"{s['frac_th_core']:.4f}", f"{s['frac_nt_core']:.4f}",
                                f"{s['frac_nt5_E']:.4f}", f"{s['frac_nt10_E']:.4f}",
                                f"{s['W_tot']:.5f}", f"{s['W_mu']:.5f}", f"{s['W_nonad']:.5f}",
                                f"{s['W_demag']:.5f}", f"{s['W_fermi']:.5f}", f"{s['W_parturb']:.5f}",
                                f"{s['rms_lnmu']:.4f}", f"{s['frac_kappa_lt3']:.4f}"])

    print(f"\nALL DONE in {(time.time() - t_start)/60:.1f} min -> {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()
