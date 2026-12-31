#!/usr/bin/env python3
"""
Pillar 3 Master Reproducible Simulation Driver for PC-002662:
Compiles rb_seeding_model.cpp (in the same directory) and executes:
  1. Three exact limiting-case benchmarks:
       - Pure dipole relativistic drift period & invariant conservation (bench_dipole)
       - Exact 3-pulse Faraday law & relativistic adiabatic betatron identity (bench_betatron)
       - Exact Fokker-Planck power-law amplification & detailed balance (bench_fp_mu)
  2. Multi-BBF substorm train (n_pulses = 1, 2, 3, 4) paired Adiabatic (turb_scale=0) vs.
     Parameterized Flow-Braking Turbulence (turb_scale=1.0) radiation-belt seeding runs.
  3. Braking turbulence amplitude scan (turb_scale = 0.0, 0.25, 0.5, 1.0, 1.5, 2.0) and
     physical sensitivity scans (dB_DF_nT, r_brake, mlt_width, Te_ps_keV, g_pitch).
  4. Full 4-axis convergence suite (+ ONE SIZE BEYOND production):
       - dt: 2.0 -> 1.0 -> 0.5 (prod) -> 0.25 (beyond) s (+ 0.125 s at 20k)
       - N_p: 10k -> 20k -> 40k (prod) -> 80k (beyond)
       - n_Lbins: 6 -> 12 (prod) -> 24 (beyond)
       - 3 independent random seeds (42, 137, 2026)

Uses OMP_NUM_THREADS=2 (strictly within <=2 CPU core budget).
Outputs (written into the directory containing this script):
  - seeding_results.json
  - seeding_convergence.csv
  - seeding_L_profiles.csv
"""
import csv
import json
import os
import subprocess
import time

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(SCRIPT_DIR, "rb_seeding_model.cpp")
BIN = "./.tmp/PC-002662/rb_seeding_model"
RUN_DIR = "./.tmp/PC-002662/seeding_runs"
OUT_JSON = os.path.join(SCRIPT_DIR, "seeding_results.json")


def compile_bin():
    os.makedirs(os.path.dirname(BIN), exist_ok=True)
    os.makedirs(RUN_DIR, exist_ok=True)
    cmd = [
        "g++", "-O3", "-march=native", "-fno-math-errno", "-fno-trapping-math",
        "-std=c++17", "-fopenmp", SRC, "-o", BIN
    ]
    print("Compiling:", " ".join(cmd), flush=True)
    subprocess.run(cmd, check=True)


def run_case(name, args):
    cpath = os.path.join(RUN_DIR, f"{name}.json")
    if os.path.exists(cpath) and os.path.getsize(cpath) > 50:
        with open(cpath) as f:
            return json.load(f)
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "2"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    t0 = time.time()
    out = subprocess.check_output([BIN] + args, env=env, text=True)
    dt_s = time.time() - t0
    data = json.loads(out)
    data["_wall_sec"] = round(dt_s, 2)
    with open(cpath, "w") as f:
        json.dump(data, f, indent=2)
    if "summary" in data:
        s = data["summary"]
        print(f"  [OK {dt_s:5.1f}s] {name:26s} | rms_lnmu={s['rms_lnmu']:.2f} | "
              f"L4.5-6.5: seed={s['trapped_L4p5_6p5_seed_frac']:.5f} seed100={s['trapped_L4p5_6p5_seed100_frac']:.5f} "
              f"E={s['trapped_L4p5_6p5_seed_E_TJ']:.3f}TJ ({s['trapped_L4p5_6p5_seed_power_GW']:.2f}GW) | "
              f"L4.5-7.5: E={s['trapped_L4p5_7p5_seed_E_TJ']:.3f}TJ", flush=True)
    else:
        print(f"  [OK {dt_s:5.1f}s] {name}", flush=True)
    return data


def base_args(N_p=40000, dt=0.5, n_pulses=3, dB_DF_nT=24.0, r_brake=5.0, w_r=1.6,
              mlt_width=2.2, turb_scale=1.0, nu0_turb=0.005, Te_ps_keV=1.5,
              kappa_ps=5.0, n_ps_cm3=0.35, g_pitch=1.0, n_Lbins=12, seed=42):
    return [
        "--mode", "run", "--N_p", str(N_p), "--dt", str(dt),
        "--n_pulses", str(n_pulses), "--dB_DF_nT", str(dB_DF_nT),
        "--r_brake", str(r_brake), "--w_r", str(w_r), "--mlt_width", str(mlt_width),
        "--turb_scale", str(turb_scale), "--nu0_turb", str(nu0_turb),
        "--Te_ps_keV", str(Te_ps_keV), "--kappa_ps", str(kappa_ps),
        "--n_ps_cm3", str(n_ps_cm3), "--g_pitch", str(g_pitch),
        "--n_Lbins", str(n_Lbins), "--seed", str(seed),
    ]


def main():
    t_all = time.time()
    compile_bin()
    res = {"benchmarks": {}, "multi_pulse": {}, "turb_scan": {}, "sensitivity": {}, "convergence": {}}

    print("\n=== 1. LIMITING-CASE BENCHMARKS ===", flush=True)
    res["benchmarks"]["pure_dipole"] = run_case("bench_dipole", ["--mode", "bench_dipole"])
    res["benchmarks"]["faraday_betatron"] = run_case("bench_betatron", ["--mode", "bench_betatron"])
    res["benchmarks"]["fp_mu_diffusion"] = run_case("bench_fp_mu", ["--mode", "bench_fp_mu"])

    print("\n=== 2. MULTI-BBF SUBSTORM TRAIN: ADIABATIC vs. TURBULENT BRAKING ===", flush=True)
    for npul in [1, 2, 3, 4]:
        res["multi_pulse"][f"p{npul}_ad"] = run_case(f"mp_p{npul}_ad", base_args(n_pulses=npul, turb_scale=0.0))
        res["multi_pulse"][f"p{npul}_turb"] = run_case(f"mp_p{npul}_turb", base_args(n_pulses=npul, turb_scale=1.0))

    print("\n=== 3. BRAKING TURBULENCE AMPLITUDE SCAN (FLAGSHIP n_pulses=3) ===", flush=True)
    res["turb_scan"]["ts_0p0"] = res["multi_pulse"]["p3_ad"]
    res["turb_scan"]["ts_1p0"] = res["multi_pulse"]["p3_turb"]
    for ts, tag in [(0.25, "0p25"), (0.5, "0p5"), (1.5, "1p5"), (2.0, "2p0")]:
        res["turb_scan"][f"ts_{tag}"] = run_case(f"ts_{tag}", base_args(n_pulses=3, turb_scale=ts))

    print("\n=== 4. PHYSICAL PARAMETER SENSITIVITY SCANS (n_pulses=3, N_p=40k) ===", flush=True)
    for label, kw in [
        ("dB16_ad",   dict(dB_DF_nT=16.0, turb_scale=0.0)),
        ("dB16_turb", dict(dB_DF_nT=16.0, turb_scale=1.0)),
        ("dB32_ad",   dict(dB_DF_nT=32.0, turb_scale=0.0)),
        ("dB32_turb", dict(dB_DF_nT=32.0, turb_scale=1.0)),
        ("rbrk4p5_ad",   dict(r_brake=4.5, turb_scale=0.0)),
        ("rbrk4p5_turb", dict(r_brake=4.5, turb_scale=1.0)),
        ("rbrk6p0_ad",   dict(r_brake=6.0, turb_scale=0.0)),
        ("rbrk6p0_turb", dict(r_brake=6.0, turb_scale=1.0)),
        ("mlt1p5_turb",  dict(mlt_width=1.5, turb_scale=1.0)),
        ("mlt3p5_turb",  dict(mlt_width=3.5, turb_scale=1.0)),
        ("Te1p0_ad",     dict(Te_ps_keV=1.0, turb_scale=0.0)),
        ("Te1p0_turb",   dict(Te_ps_keV=1.0, turb_scale=1.0)),
        ("Te2p5_ad",     dict(Te_ps_keV=2.5, turb_scale=0.0)),
        ("Te2p5_turb",   dict(Te_ps_keV=2.5, turb_scale=1.0)),
        ("gpitch0p85_ad",   dict(g_pitch=0.85, turb_scale=0.0)),
        ("gpitch0p85_turb", dict(g_pitch=0.85, turb_scale=1.0)),
    ]:
        res["sensitivity"][label] = run_case(f"sens_{label}", base_args(N_p=20000, n_pulses=3, **kw))

    print("\n=== 5. 4-AXIS CONVERGENCE SUITE (+ ONE SIZE BEYOND PRODUCTION) ===", flush=True)
    # Production reference: N_p=40000, dt=0.5, n_Lbins=12, seed=42 (already computed as mp_p3_turb)
    res["convergence"]["prod_ref"] = res["multi_pulse"]["p3_turb"]
    res["convergence"]["dt_2p0"] = run_case("conv_dt_2p0", base_args(dt=2.0))
    res["convergence"]["dt_1p0"] = run_case("conv_dt_1p0", base_args(dt=1.0))
    res["convergence"]["dt_0p25_beyond"] = run_case("conv_dt_0p25", base_args(dt=0.25))
    res["convergence"]["dt_0p125_20k"] = run_case("conv_dt_0p125", base_args(N_p=20000, dt=0.125))
    res["convergence"]["Np_10k"] = run_case("conv_Np_10k", base_args(N_p=10000))
    res["convergence"]["Np_20k"] = run_case("conv_Np_20k", base_args(N_p=20000))
    res["convergence"]["Np_80k_beyond"] = run_case("conv_Np_80k", base_args(N_p=80000))
    res["convergence"]["Lbins_6"] = run_case("conv_Lbins_6", base_args(n_Lbins=6))
    res["convergence"]["Lbins_24_beyond"] = run_case("conv_Lbins_24", base_args(n_Lbins=24))
    res["convergence"]["seed_137"] = run_case("conv_seed_137", base_args(seed=137))
    res["convergence"]["seed_2026"] = run_case("conv_seed_2026", base_args(seed=2026))

    with open(OUT_JSON, "w") as f:
        json.dump(res, f, indent=2)

    # Export convergence CSV
    with open(os.path.join(SCRIPT_DIR, "seeding_convergence.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["case", "dt_s", "N_p", "n_Lbins", "seed", "mean_Ef_keV", "rms_lnmu",
                    "trap_L4p5_6p5_frac", "seed_L4p5_6p5_frac", "seed100_L4p5_6p5_frac",
                    "seed_L4p5_6p5_E_TJ", "seed_L4p5_6p5_GW", "seed_L4p5_7p5_E_TJ"])
        for label in ["dt_2p0", "dt_1p0", "prod_ref", "dt_0p25_beyond", "dt_0p125_20k",
                      "Np_10k", "Np_20k", "Np_80k_beyond",
                      "Lbins_6", "Lbins_24_beyond", "seed_137", "seed_2026"]:
            d = res["convergence"][label]
            p = d["params"]; s = d["summary"]
            w.writerow([label, p["dt"], p["N_p"], p["n_Lbins"], p["seed"],
                        f"{s['mean_Ef_keV']:.4f}", f"{s['rms_lnmu']:.4f}",
                        f"{s['trapped_L4p5_6p5_frac']:.5f}", f"{s['trapped_L4p5_6p5_seed_frac']:.5f}",
                        f"{s['trapped_L4p5_6p5_seed100_frac']:.5f}",
                        f"{s['trapped_L4p5_6p5_seed_E_TJ']:.4f}", f"{s['trapped_L4p5_6p5_seed_power_GW']:.4f}",
                        f"{s['trapped_L4p5_7p5_seed_E_TJ']:.4f}"])

    # Export radial L-shell profiles for flagship adiabatic vs turbulent runs
    with open(os.path.join(SCRIPT_DIR, "seeding_L_profiles.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["case", "L_lo", "L_hi", "trapped_frac", "seed_frac", "E_all_TJ", "E_seed_TJ", "mean_E_trapped_keV"])
        for cname, d in [
            ("p1_ad", res["multi_pulse"]["p1_ad"]),
            ("p1_turb", res["multi_pulse"]["p1_turb"]),
            ("p3_ad", res["multi_pulse"]["p3_ad"]),
            ("p3_turb", res["multi_pulse"]["p3_turb"]),
            ("p4_ad", res["multi_pulse"]["p4_ad"]),
            ("p4_turb", res["multi_pulse"]["p4_turb"]),
        ]:
            for row in d["L_profile"]:
                w.writerow([cname, f"{row['L_lo']:.3f}", f"{row['L_hi']:.3f}",
                            f"{row['trapped_frac']:.5f}", f"{row['seed_frac']:.5f}",
                            f"{row['E_all_TJ']:.4f}", f"{row['E_seed_TJ']:.4f}", f"{row['mean_E_trapped_keV']:.2f}"])

    print(f"\nALL PILLAR 3 SEEDING RUNS DONE in {(time.time()-t_all)/60:.1f} min -> {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()
