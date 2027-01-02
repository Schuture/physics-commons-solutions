#!/usr/bin/env python3
"""
Proton Band III full-frequency-range controls (42.85 - 1836.15 Omega_ci) and
quantitative reversibility diagnostics for PC-006659.

Runs:
  1. Unmodified `sim_reconnection.cpp` full-Band-III controls covering the entire
     claimed frequency range [omega_lh, Omega_ce] = [42.85, 1836.15] Omega_ci
     (dt_omega = 0.00018 -> omega_nyq_safe = 1944 > 1836.15, diag_stride = 1)
     for both baseline (E_rec = 0.10, turb_scale = 1.0) and weak-drive
     (E_rec = 0.05, turb_scale = 0.25), each paired with matched-dt laminar runs.
  2. `band3_diagnostics.cpp` sub-band stress controls ([42.85, 80], [80, 400],
     [400, 1836.15], and full [42.85, 1836.15] Omega_ci) measuring BOTH total-v_E
     (mu_E, W_mu_E) and background-v_{E,0} (mu_bg, W_mu_bg) diagnostics plus
     paired particle-by-particle differences against identical-IC laminar orbits.
  3. Exact Maxwell-consistent smooth temporal ramp-on / plateau / ramp-off
     reversibility tests (a(t): 0 -> 1 -> 0) comparing Band III (43-80, 80-400,
     and full 43-1836.15 Omega_ci) directly against irreversible Band II
     (1-42.85 Omega_ci) in uniform B_0, strong guide-field sheet (b_g = 1.0),
     and baseline magnetotail sheet (b_g = 0.10).

Outputs (written beside this script):
  - band3_proton_controls.json
  - band3_proton_controls.csv
"""
import csv
import json
import os
import subprocess
import time

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.dirname(SCRIPT_DIR) if os.path.basename(SCRIPT_DIR) == "submission" else SCRIPT_DIR
TMP_DIR = os.path.join(ROOT_DIR, ".tmp", "PC-006659")
CACHE_DIR = os.path.join(TMP_DIR, "b3_runs")

SIM_SRC = os.path.join(SCRIPT_DIR, "sim_reconnection.cpp")
SIM_BIN = os.path.join(TMP_DIR, "sim_reconnection")
DIAG_SRC = os.path.join(SCRIPT_DIR, "band3_diagnostics.cpp")
DIAG_BIN = os.path.join(TMP_DIR, "band3_diagnostics")

OUT_JSON = os.path.join(SCRIPT_DIR, "band3_proton_controls.json")
OUT_CSV = os.path.join(SCRIPT_DIR, "band3_proton_controls.csv")

MMS_DB = ["0.553", "0.176", "0.00608", "0.00047"]
MMS_DE = ["0.428", "0.540", "0.332", "0.0175"]
N_THREADS = str(min(os.cpu_count() or 2, 2))


def compile_if_needed(src, bin_path):
    os.makedirs(TMP_DIR, exist_ok=True)
    os.makedirs(CACHE_DIR, exist_ok=True)
    if os.path.isfile(bin_path) and os.path.getmtime(bin_path) >= os.path.getmtime(src):
        return
    cmd = [
        "g++", "-O3", "-march=native", "-fno-math-errno", "-fno-trapping-math",
        "-std=c++17", "-fopenmp", src, "-o", bin_path
    ]
    print("Compiling:", " ".join(cmd), flush=True)
    subprocess.run(cmd, check=True)


def run_cached(name, bin_path, extra_args):
    cache_file = os.path.join(CACHE_DIR, f"{name}.json")
    if os.path.isfile(cache_file) and os.path.getsize(cache_file) > 50:
        with open(cache_file) as f:
            data = json.load(f)
        print(f"  [CACHED] {name}", flush=True)
        return data
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = N_THREADS
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    env["NUMEXPR_NUM_THREADS"] = "1"
    t0 = time.time()
    out = subprocess.check_output([bin_path] + extra_args, env=env, text=True)
    dt = time.time() - t0
    data = json.loads(out)
    data["_wall_sec"] = round(dt, 2)
    with open(cache_file, "w") as f:
        json.dump(data, f, indent=2)
    if "boris" in data:
        b = data["boris"]
        print(f"  [OK {dt:5.1f}s] {name:26s} | dE={b['mean_dE']:.5f} Wmu={b['work']['W_mu']:.5f} "
              f"Wband3={b['work']['W_band'][2]:.2e} rms_lnmu={b['mu_breaking']['rms_lnmu']:.4f} "
              f"err={b['max_E_id_err']:.1e}", flush=True)
    else:
        w = data["wave"]
        l = data["laminar"]
        p = data["params"]
        print(f"  [OK {dt:5.1f}s] {name:26s} | w=[{p['w_min']:.1f},{p['w_max']:.1f}] "
              f"dE={w['mean_dE_fin']:.5f} (lam {l['mean_dE_fin']:.5f}) "
              f"lnmuE: {w['rms_lnmu_E_mid']:.3f}->{w['rms_lnmu_E_fin']:.4f} "
              f"lnmubg: {w['rms_lnmu_bg_mid']:.3f}->{w['rms_lnmu_bg_fin']:.4f} (lam {l['rms_lnmu_bg_fin']:.4f}) "
              f"Wmu_bg={w['W_mu_bg']:.5f} (lam {l['W_mu_bg']:.5f})", flush=True)
    return data


def sim_p_args(N_p, dt_omega, E_rec=0.10, turb_scale=1.0, band_mask=4, omega_cap=0.0, diag_stride=1, seed=42,
               N_k=64, dB_list=None, dE_list=None):
    dB_use = dB_list if dB_list is not None else MMS_DB
    dE_use = dE_list if dE_list is not None else MMS_DE
    args = [
        "--mode", "run", "--species", "proton",
        "--beta_i", "0.20", "--beta_e", "0.05",
        "--b_g", "0.10", "--b_z0", "0.15", "--b_hall", "0.15", "--E_rec", str(E_rec),
        "--L_x", "40", "--turb_scale", str(turb_scale), "--band_mask", str(band_mask),
        "--field_mode", "0", "--N_k", str(N_k), "--N_p", str(N_p),
        "--dt_omega", str(dt_omega), "--T_max", "50", "--seed", str(seed),
        "--run_gc", "0", "--diag_stride", str(diag_stride),
        "--dB"] + dB_use + ["--dE_perp"] + dE_use
    if omega_cap > 0.0:
        args += ["--omega_cap", str(omega_cap)]
    return args


def diag_args(field_type="sheet", b_g=0.10, E_rec=0.10, turb_scale=1.0, band_mask=4,
              N_k=64, N_p=1000, dt_omega=0.005, T_max=50.0, T_ramp=0.0, allow_exit=1,
              omega_cap=0.0, w_lo=0.0, w_hi=0.0, diag_stride=1, seed=42):
    args = [
        "--field_type", field_type, "--b_g", str(b_g), "--E_rec", str(E_rec),
        "--L_x", "40", "--turb_scale", str(turb_scale), "--band_mask", str(band_mask),
        "--N_k", str(N_k), "--N_p", str(N_p), "--dt_omega", str(dt_omega),
        "--T_max", str(T_max), "--T_ramp", str(T_ramp), "--allow_exit", str(allow_exit),
        "--diag_stride", str(diag_stride), "--seed", str(seed), "--paired_laminar", "1"
    ]
    if omega_cap > 0.0:
        args += ["--omega_cap", str(omega_cap)]
    if w_lo > 0.0:
        args += ["--w_lo", str(w_lo)]
    if w_hi > 0.0:
        args += ["--w_hi", str(w_hi)]
    return args


def main():
    t0 = time.time()
    compile_if_needed(SIM_SRC, SIM_BIN)
    compile_if_needed(DIAG_SRC, DIAG_BIN)

    results = {
        "unmodified_sim_full_band3": {},
        "subband_and_frame_diagnostics": {},
        "reversibility_ramp_diagnostics": {},
        "synergy_multiseed_and_dt_controls": {},
    }

    print("\n=== 1. UNMODIFIED sim_reconnection.cpp FULL BAND III (42.85 - 1836.15 Omega_ci) ===", flush=True)
    results["unmodified_sim_full_band3"]["baseline_b3_full_1836"] = run_cached(
        "sim_b3_full_1836_base", SIM_BIN, sim_p_args(N_p=800, dt_omega=0.00018, E_rec=0.10, turb_scale=1.0, band_mask=4)
    )
    results["unmodified_sim_full_band3"]["baseline_lam_matched"] = run_cached(
        "sim_lam_1836_base", SIM_BIN, sim_p_args(N_p=800, dt_omega=0.00018, E_rec=0.10, turb_scale=0.0, band_mask=4)
    )
    results["unmodified_sim_full_band3"]["weak_b3_full_1836"] = run_cached(
        "sim_b3_full_1836_weak", SIM_BIN, sim_p_args(N_p=500, dt_omega=0.00018, E_rec=0.05, turb_scale=0.25, band_mask=4)
    )
    results["unmodified_sim_full_band3"]["weak_lam_matched"] = run_cached(
        "sim_lam_1836_weak", SIM_BIN, sim_p_args(N_p=500, dt_omega=0.00018, E_rec=0.05, turb_scale=0.0, band_mask=4)
    )

    print("\n=== 2. SUB-BAND STRESS CONTROLS & mu_E vs mu_bg DIAGNOSTICS (b_g=0.10, T_max=50) ===", flush=True)
    results["subband_and_frame_diagnostics"]["sheet_b3_43_80_Np8000"] = run_cached(
        "sheet_b3_43_80_Np8000", DIAG_BIN,
        diag_args(field_type="sheet", b_g=0.10, band_mask=4, N_p=8000, dt_omega=0.005, omega_cap=80.0, T_max=50.0, allow_exit=1)
    )
    results["subband_and_frame_diagnostics"]["sheet_b3_80_400_Np1000"] = run_cached(
        "sheet_b3_80_400_Np1000", DIAG_BIN,
        diag_args(field_type="sheet", b_g=0.10, band_mask=4, N_p=1000, dt_omega=0.0008, w_lo=80.0, w_hi=400.0, T_max=50.0, allow_exit=1)
    )
    results["subband_and_frame_diagnostics"]["sheet_b3_400_1836_Np500"] = run_cached(
        "sheet_b3_400_1836_Np500", DIAG_BIN,
        diag_args(field_type="sheet", b_g=0.10, band_mask=4, N_p=500, dt_omega=0.00018, w_lo=400.0, w_hi=1836.15, T_max=50.0, allow_exit=1)
    )
    results["subband_and_frame_diagnostics"]["sheet_b3_43_1836_full_Np500"] = run_cached(
        "sheet_b3_43_1836_full_Np500", DIAG_BIN,
        diag_args(field_type="sheet", b_g=0.10, band_mask=4, N_p=500, dt_omega=0.00018, T_max=50.0, allow_exit=1)
    )

    print("\n=== 3. SMOOTH RAMP-ON / PLATEAU / RAMP-OFF REVERSIBILITY DIAGNOSTICS ===", flush=True)
    # (a) Uniform B_0 (zero curvature mu-breaking, zero chaos)
    results["reversibility_ramp_diagnostics"]["uniform_band2_irreversible"] = run_cached(
        "rev_unif_band2", DIAG_BIN,
        diag_args(field_type="uniform", band_mask=2, N_p=2000, dt_omega=0.005, T_max=20.0, T_ramp=5.0, allow_exit=0)
    )
    results["reversibility_ramp_diagnostics"]["uniform_b3_43_80"] = run_cached(
        "rev_unif_b3_43_80", DIAG_BIN,
        diag_args(field_type="uniform", band_mask=4, N_p=2000, dt_omega=0.005, omega_cap=80.0, T_max=20.0, T_ramp=5.0, allow_exit=0)
    )
    results["reversibility_ramp_diagnostics"]["uniform_b3_80_400"] = run_cached(
        "rev_unif_b3_80_400", DIAG_BIN,
        diag_args(field_type="uniform", band_mask=4, N_p=500, dt_omega=0.0008, w_lo=80.0, w_hi=400.0, T_max=20.0, T_ramp=5.0, allow_exit=0)
    )
    results["reversibility_ramp_diagnostics"]["uniform_b3_43_1836"] = run_cached(
        "rev_unif_b3_43_1836", DIAG_BIN,
        diag_args(field_type="uniform", band_mask=4, N_p=400, dt_omega=0.00018, T_max=16.0, T_ramp=4.0, allow_exit=0)
    )
    # (b) Strong guide-field reconnection sheet b_g = 1.0 (laminar curvature mu-breaking off)
    results["reversibility_ramp_diagnostics"]["bg1_band2_irreversible"] = run_cached(
        "rev_bg1_band2", DIAG_BIN,
        diag_args(field_type="sheet", b_g=1.0, band_mask=2, N_p=1000, dt_omega=0.005, T_max=20.0, T_ramp=5.0, allow_exit=0)
    )
    results["reversibility_ramp_diagnostics"]["bg1_b3_43_80"] = run_cached(
        "rev_bg1_b3_43_80", DIAG_BIN,
        diag_args(field_type="sheet", b_g=1.0, band_mask=4, N_p=1000, dt_omega=0.005, omega_cap=80.0, T_max=20.0, T_ramp=5.0, allow_exit=0)
    )
    results["reversibility_ramp_diagnostics"]["bg1_b3_43_1836"] = run_cached(
        "rev_bg1_b3_43_1836", DIAG_BIN,
        diag_args(field_type="sheet", b_g=1.0, band_mask=4, N_p=400, dt_omega=0.00018, T_max=16.0, T_ramp=4.0, allow_exit=0)
    )
    # (c) Baseline magnetotail sheet b_g = 0.10
    results["reversibility_ramp_diagnostics"]["bg01_band2_irreversible"] = run_cached(
        "rev_bg01_band2", DIAG_BIN,
        diag_args(field_type="sheet", b_g=0.10, band_mask=2, N_p=2000, dt_omega=0.005, T_max=20.0, T_ramp=4.0, allow_exit=0)
    )
    results["reversibility_ramp_diagnostics"]["bg01_b3_43_80"] = run_cached(
        "rev_bg01_b3_43_80", DIAG_BIN,
        diag_args(field_type="sheet", b_g=0.10, band_mask=4, N_p=2000, dt_omega=0.005, omega_cap=80.0, T_max=20.0, T_ramp=4.0, allow_exit=0)
    )
    results["reversibility_ramp_diagnostics"]["bg01_b3_43_1836"] = run_cached(
        "rev_bg01_b3_43_1836", DIAG_BIN,
        diag_args(field_type="sheet", b_g=0.10, band_mask=4, N_p=400, dt_omega=0.00018, T_max=16.0, T_ramp=4.0, allow_exit=0)
    )

    print("\n=== 4. COMBINED BAND I+II+III SYNERGY, MULTI-SEED & FINER-dt CONTROLS (UP TO 1836 Omega_ci) ===", flush=True)
    # Paired Band I+II+full Band III vs Band I+II only (band_mask=7, N_k=48 -> exact identical Band I+II modes!)
    dB_noB3 = [MMS_DB[0], MMS_DB[1], "0.0", MMS_DB[3]]
    dE_noB3 = [MMS_DE[0], MMS_DE[1], "0.0", MMS_DE[3]]
    results["synergy_multiseed_and_dt_controls"]["b123_full_1836_Np400"] = run_cached(
        "sim_b123_full_1836", SIM_BIN,
        sim_p_args(N_p=400, dt_omega=0.00018, band_mask=7, N_k=48, seed=42)
    )
    results["synergy_multiseed_and_dt_controls"]["b12_only_paired_1836_Np400"] = run_cached(
        "sim_b12_paired_1836", SIM_BIN,
        sim_p_args(N_p=400, dt_omega=0.00018, band_mask=7, N_k=48, seed=42, dB_list=dB_noB3, dE_list=dE_noB3)
    )
    # Multi-seed full Band III (seeds 137, 2026 paired with matched-dt laminar; complements seed=42 above)
    for sd in [137, 2026]:
        results["synergy_multiseed_and_dt_controls"][f"b3_full_1836_s{sd}"] = run_cached(
            f"sim_b3_full_1836_s{sd}", SIM_BIN,
            sim_p_args(N_p=400, dt_omega=0.00018, band_mask=4, N_k=64, seed=sd)
        )
        results["synergy_multiseed_and_dt_controls"][f"lam_matched_1836_s{sd}"] = run_cached(
            f"sim_lam_1836_s{sd}", SIM_BIN,
            sim_p_args(N_p=400, dt_omega=0.00018, turb_scale=0.0, band_mask=4, N_k=64, seed=sd)
        )
    # Finer time-step convergence control at 1836 Omega_ci (dt_omega = 0.00010 -> w_max*dt = 0.18 rad)
    results["synergy_multiseed_and_dt_controls"]["b3_full_1836_dt1e4"] = run_cached(
        "sim_b3_full_1836_dt1e4", SIM_BIN,
        sim_p_args(N_p=250, dt_omega=0.00010, band_mask=4, N_k=64, seed=42)
    )
    results["synergy_multiseed_and_dt_controls"]["lam_matched_1836_dt1e4"] = run_cached(
        "sim_lam_1836_dt1e4", SIM_BIN,
        sim_p_args(N_p=250, dt_omega=0.00010, turb_scale=0.0, band_mask=4, N_k=64, seed=42)
    )
    # Spectral-resolution control (N_k = 128 across 1.63-decade Band III [42.85, 1836.15] Omega_ci)
    results["synergy_multiseed_and_dt_controls"]["b3_full_1836_Nk128"] = run_cached(
        "sim_b3_full_1836_Nk128", SIM_BIN,
        sim_p_args(N_p=250, dt_omega=0.00018, band_mask=4, N_k=128, seed=42)
    )
    results["synergy_multiseed_and_dt_controls"]["lam_matched_1836_Nk128"] = run_cached(
        "sim_lam_1836_Nk128", SIM_BIN,
        sim_p_args(N_p=250, dt_omega=0.00018, turb_scale=0.0, band_mask=4, N_k=128, seed=42)
    )

    with open(OUT_JSON, "w") as f:
        json.dump(results, f, indent=2)

    # Compact CSV summary
    with open(OUT_CSV, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow([
            "category", "case", "field_type", "b_g", "band_mask", "w_min", "w_max", "N_p", "dt_omega",
            "T_max", "T_ramp", "wave_dE_mid", "wave_dE_fin", "lam_dE_fin", "W_wave",
            "rms_lnmu_E_mid", "rms_lnmu_E_fin", "rms_lnmu_bg_mid", "rms_lnmu_bg_fin", "lam_rms_lnmu_bg_fin",
            "W_mu_E", "W_mu_bg", "lam_W_mu_bg", "rms_ddE_all", "rms_ddE_kb_gt2", "max_E_id_err"
        ])
        for cat in ["subband_and_frame_diagnostics", "reversibility_ramp_diagnostics"]:
            for cname, d in results[cat].items():
                p = d["params"]; wv = d["wave"]; lm = d["laminar"]; pd = d["paired_diff"]
                w.writerow([
                    cat, cname, p["field_type"], p["b_g"], p["band_mask"],
                    f"{p['w_min']:.2f}", f"{p['w_max']:.2f}", p["N_p"], p["dt_omega"],
                    p["T_max"], p["T_ramp"],
                    f"{wv['mean_dE_mid']:.6f}", f"{wv['mean_dE_fin']:.6f}", f"{lm['mean_dE_fin']:.6f}",
                    f"{wv['W_wave']:.6e}",
                    f"{wv['rms_lnmu_E_mid']:.5f}", f"{wv['rms_lnmu_E_fin']:.5f}",
                    f"{wv['rms_lnmu_bg_mid']:.5f}", f"{wv['rms_lnmu_bg_fin']:.5f}", f"{lm['rms_lnmu_bg_fin']:.5f}",
                    f"{wv['W_mu_E']:.6f}", f"{wv['W_mu_bg']:.6f}", f"{lm['W_mu_bg']:.6f}",
                    f"{pd['rms_ddE_all']:.6e}", f"{pd['rms_ddE_kb_gt2']:.6e}", f"{wv['max_E_id_err']:.2e}"
                ])

    print(f"\nALL BAND III CONTROLS & REVERSIBILITY DIAGNOSTICS DONE in {(time.time() - t0)/60:.1f} min -> {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()
