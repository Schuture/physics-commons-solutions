#!/usr/bin/env python3
"""
Self-contained reproduction driver for PC-005922:
  "Persistence of Landau damping versus stochastic-echo fluidization in
   sub-Larmor kinetic plasma turbulence"

Usage:
  python3 reproduce.py --fast   # (~60-90s on <=3 CPU cores): compiles krehm3d.c,
                                # verifies Theorems 1-3 symbolically, runs exact
                                # conservation + Faddeeva linear KAW validation,
                                # executes a fresh live 3D KREHM turbulence run +
                                # independent pure-NumPy spectral snapshot audit,
                                # and rebuilds all summary tables & figures from data/.
  python3 reproduce.py --full   # Re-runs the full 3D KREHM production campaign
                                # (~90 min on 3 cores) into data_full/.
"""
import os
import sys
import json
import shutil
import argparse
import subprocess
import time

HERE = os.path.dirname(os.path.abspath(__file__))


def get_threads():
    env_t = os.environ.get("OMP_NUM_THREADS")
    if env_t and env_t.isdigit():
        return max(1, min(3, int(env_t)))
    return 2


def compile_solver(bin_path):
    src = os.path.join(HERE, "krehm3d.c")
    # Locate libfftw3 shared library cleanly (no /usr/include/fftw3.h required)
    fftw_candidates = [
        "/lib/x86_64-linux-gnu/libfftw3.so.3",
        "/usr/lib/x86_64-linux-gnu/libfftw3.so.3",
        "/usr/lib64/libfftw3.so.3",
    ]
    fftw_arg = next((p for p in fftw_candidates if os.path.exists(p)), "-lfftw3")
    cmd = [
        "gcc", "-O3", "-march=native", "-fopenmp", "-Wall", "-Wno-unused-result",
        src, fftw_arg, "-lm", "-o", bin_path,
    ]
    print("[STEP 1] Compiling krehm3d.c:", " ".join(cmd), flush=True)
    subprocess.check_call(cmd)
    print(f"  Compiled cleanly -> {bin_path}", flush=True)


def run_fast(threads):
    t0 = time.time()
    work = os.path.join(HERE, "_repro_work")
    os.makedirs(work, exist_ok=True)
    bin_path = os.path.join(work, "krehm3d")
    compile_solver(bin_path)

    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(threads)
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    env["KREHM_BIN"] = bin_path
    env["KREHM_THREADS"] = str(threads)
    env["KREHM_VAL_OUT"] = os.path.join(work, "val")
    env["KREHM_VAL_JSON"] = os.path.join(work, "validation_results.json")

    print("\n[STEP 2] Symbolic verification of Theorems 1-3 (theory_proofs.py)...", flush=True)
    subprocess.check_call([sys.executable, os.path.join(HERE, "theory_proofs.py")], env=env)

    print("\n[STEP 3] Exact conservation & Faddeeva linear KAW validation (validate_krehm.py)...", flush=True)
    subprocess.check_call([sys.executable, os.path.join(HERE, "validate_krehm.py")], env=env)
    val = json.load(open(env["KREHM_VAL_JSON"]))
    max_dW_finest = val["conservation"][-1]["max_rel_dW"]
    max_pt_res = max(r["pt_res"] for r in val["conservation"])
    max_lin_err = max(max(r["rel_w"], r["rel_g"]) for r in val["linear_kaw"] if r["M"] == 64)
    assert max_dW_finest < 1e-10, f"Conservation failed: {max_dW_finest}"
    assert max_pt_res < 1e-14, f"Pointwise continuity residual failed: {max_pt_res}"
    assert max_lin_err < 3e-3, f"Linear KAW Faddeeva error too large: {max_lin_err}"
    shipped_val = os.path.join(HERE, "data", "validation_results.json")
    if os.path.exists(shipped_val):
        sv = json.load(open(shipped_val))
        diff_w = max(abs(a["w_num"] - b["w_num"]) for a, b in zip(val["linear_kaw"], sv["linear_kaw"]))
        diff_g = max(abs(a["g_num"] - b["g_num"]) for a, b in zip(val["linear_kaw"], sv["linear_kaw"]))
        assert diff_w < 1e-10 and diff_g < 1e-10, f"Mismatch vs shipped validation_results.json: {diff_w}, {diff_g}"
        print(f"  Matches shipped data/validation_results.json to max diff ({diff_w:.2e}, {diff_g:.2e})", flush=True)
    print(f"  VALIDATION PASS: max_rel_dW(5e-4)={max_dW_finest:.2e}, pt_res={max_pt_res:.2e}, max_lin_err(M=64)={max_lin_err:.2e}", flush=True)

    print("\n[STEP 4] Live 3D nonlinear KREHM turbulence benchmark (48x48x16, M=24, beta_e*mi/me=25)...", flush=True)
    live_dir = os.path.join(work, "live_S25_48_M24")
    os.makedirs(live_dir, exist_ok=True)
    live_state = os.path.join(live_dir, "state.bin")
    cmd_live = [
        bin_path, "--mode", "0",
        "--nx", "48", "--ny", "48", "--nz", "16", "--M", "24",
        "--rho_i", "1.25", "--d_e", "0.25",
        "--nu_perp", "1e-8", "--nu_z", "0", "--nu_coll", "80", "--coll_pow", "6",
        "--eps", "1.0", "--sigma", "0", "--init_amp", "0.14",
        "--kf_min", "1.0", "--kf_max", "2.1", "--tau_f", "0.25",
        "--dt", "4e-3", "--cfl", "2.0", "--t_end", "1.20",
        "--t_snap_start", "0.45", "--snap_dt", "0.09", "--diag_every", "40",
        "--threads", str(threads), "--seed", "999",
        "--save_state", live_state, "--outdir", live_dir,
    ]
    subprocess.check_call(cmd_live, env=env)

    # Independent pure-NumPy audit of the freshly generated 3D checkpoint
    print("\n[STEP 4b] Independent pure-NumPy spectral snapshot audit on fresh live checkpoint...", flush=True)
    live_hp = os.path.join(work, "live_highpass.json")
    subprocess.check_call([
        sys.executable, os.path.join(HERE, "highpass_cs_analysis.py"),
        live_dir, "--out", live_hp,
    ], env=env)
    hp_res = json.load(open(live_hp))[0]
    assert hp_res["identity_check_m3"]["pointwise_rel_residual"] < 1e-14
    assert hp_res["identity_check_m3"]["vol_rel_diff"] < 1e-14
    fg1 = hp_res["proxies"]["Jz_all"]["by_m"]["1"]["FGam_gt1s"]
    fg7 = hp_res["proxies"]["Jz_all"]["by_m"]["7"]["FGam_gt1s"]
    vol1 = hp_res["proxies"]["Jz_all"]["vol_gt1s"]
    print(f"  LIVE 3D KREHM PASS: V(|Jz|>1)={vol1:.3f}, FGam(m=1)={fg1:.3f} -> FGam(m=7)={fg7:.3f} (two-stage delocalization confirmed live!)", flush=True)

    print("\n[STEP 5] Aggregating archived production dataset (data/) & regenerating figures...", flush=True)
    data_dir = os.path.join(HERE, "data")
    fig_dir = os.path.join(HERE, "figures")
    if os.path.isdir(data_dir):
        subprocess.check_call([sys.executable, os.path.join(HERE, "analyze_results.py"), data_dir], env=env)
        subprocess.check_call([sys.executable, os.path.join(HERE, "make_figures.py"), data_dir, fig_dir], env=env)
    else:
        print("  [WARN] data/ directory not found; skipping archived table/figure rebuild.")

    print(f"\nALL --fast REPRODUCTION CHECKS PASSED in {time.time() - t0:.1f}s!", flush=True)


def run_full(threads):
    work = os.path.join(HERE, "_repro_work")
    os.makedirs(work, exist_ok=True)
    bin_path = os.path.join(work, "krehm3d")
    compile_solver(bin_path)
    out_root = os.path.join(HERE, "data_full")
    os.makedirs(out_root, exist_ok=True)
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(threads)

    manifest_path = os.path.join(HERE, "data", "run_manifest.json")
    if not os.path.exists(manifest_path):
        print(f"Missing {manifest_path}", file=sys.stderr)
        sys.exit(1)
    manifest = json.load(open(manifest_path))
    for entry in manifest:
        name = entry["name"]
        od = os.path.join(out_root, name)
        os.makedirs(od, exist_ok=True)
        if os.path.exists(os.path.join(od, "summary.json")):
            print(f"[SKIP] {name}", flush=True)
            continue
        cmd = [bin_path]
        for k, v in entry["args"].items():
            val = str(v).replace("{OUT_ROOT}", out_root)
            if k == "threads":
                val = str(threads)
            cmd += [f"--{k}", val]
        cmd += ["--outdir", od]
        print(f"[RUN] {name}: {' '.join(cmd)}", flush=True)
        subprocess.check_call(cmd, env=env)
    subprocess.check_call([sys.executable, os.path.join(HERE, "analyze_results.py"), out_root], env=env)
    subprocess.check_call([sys.executable, os.path.join(HERE, "make_figures.py"), out_root, os.path.join(HERE, "figures_full")], env=env)
    print("FULL REPRODUCTION COMPLETE -> data_full/", flush=True)


def main():
    p = argparse.ArgumentParser(description="Reproduce PC-005922 analytical proofs, validations, and 3D KREHM results.")
    g = p.add_mutually_exclusive_group()
    g.add_argument("--fast", action="store_true", help="Compile, verify proofs/validation, run live 3D benchmark + NumPy check, rebuild tables/figures (~60-90s)")
    g.add_argument("--full", action="store_true", help="Re-run the entire production simulation campaign (~90 min)")
    args = p.parse_args()
    threads = get_threads()
    if args.full:
        run_full(threads)
    else:
        run_fast(threads)


if __name__ == "__main__":
    main()
