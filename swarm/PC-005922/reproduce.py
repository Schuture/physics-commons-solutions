#!/usr/bin/env python3
"""
Self-contained reproduction driver for PC-005922:
  "Persistence of Landau damping versus stochastic-echo fluidization in
   sub-Larmor kinetic plasma turbulence"

Usage:
  python3 reproduce.py --fast   # (~2 min on <=2 CPU cores): compiles krehm3d.c,
                                # verifies Theorems 1-4 symbolically (incl. Gaussian
                                # baseline), runs exact conservation + Faddeeva linear
                                # KAW validation, executes live low-kurtosis sub-ion and
                                # intermittent current-sheet 3D KREHM benchmarks with
                                # independent pure-NumPy surrogate_baseline.py +
                                # highpass_cs_analysis.py audits, and rebuilds all
                                # summary tables & figures from data/.
  python3 reproduce.py --full   # Re-runs the full 3D KREHM production campaign
                                # recorded in data/run_manifest.json into data_full/.
"""
import os
import sys
import json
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

    print("\n[STEP 2] Symbolic verification of Theorems 1-4 (theory_proofs.py)...", flush=True)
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

    print("\n[STEP 4a] Live low-kurtosis sub-ion benchmark (48x48x16, M=24, beta=25) + surrogate check...", flush=True)
    live_dir = os.path.join(work, "live_S25_48_M24")
    os.makedirs(live_dir, exist_ok=True)
    live_state = os.path.join(live_dir, "state.bin")
    subprocess.check_call([
        bin_path, "--mode", "0",
        "--nx", "48", "--ny", "48", "--nz", "16", "--M", "24",
        "--rho_i", "1.25", "--d_e", "0.25",
        "--nu_perp", "1e-8", "--nu_z", "0", "--nu_coll", "80", "--coll_pow", "6",
        "--eps", "1.0", "--sigma", "0", "--init_amp", "0.14",
        "--kf_min", "1.0", "--kf_max", "2.1", "--tau_f", "0.25",
        "--dt", "4e-3", "--cfl", "2.0", "--t_end", "1.20",
        "--t_snap_start", "0.45", "--snap_dt", "0.09", "--diag_every", "40",
        "--threads", str(threads), "--n_surr", "4", "--seed", "999",
        "--save_state", live_state, "--outdir", live_dir,
    ], env=env)

    print("\n[STEP 4b] Live intermittent current-sheet benchmark (64x64x16, M=16, mode=4, rho_i=0.12, d_e=0.03)...", flush=True)
    live_cs_dir = os.path.join(work, "live_CS_OT_64_M16")
    os.makedirs(live_cs_dir, exist_ok=True)
    live_cs_state = os.path.join(live_cs_dir, "state.bin")
    subprocess.check_call([
        bin_path, "--mode", "4",
        "--nx", "64", "--ny", "64", "--nz", "16", "--M", "16",
        "--rho_i", "0.12", "--d_e", "0.03",
        "--nu_perp", "5e-11", "--h_perp", "4", "--nu_z", "0", "--nu_coll", "50", "--coll_pow", "6",
        "--eps", "0", "--init_amp", "1.0",
        "--dt", "5e-3", "--cfl", "2.0", "--t_end", "1.28",
        "--t_snap_start", "0.98", "--snap_dt", "0.15", "--diag_every", "40",
        "--threads", str(threads), "--n_surr", "4", "--seed", "42",
        "--save_state", live_cs_state, "--outdir", live_cs_dir,
    ], env=env)

    print("\n[STEP 4c] Independent pure-NumPy spectral & phase-randomized surrogate audit...", flush=True)
    live_hp = os.path.join(work, "live_highpass.json")
    subprocess.check_call([
        sys.executable, os.path.join(HERE, "highpass_cs_analysis.py"),
        live_dir, "--out", live_hp,
    ], env=env)
    hp_res = json.load(open(live_hp))[0]
    assert hp_res["identity_check_m3"]["pointwise_rel_residual"] < 1e-14
    assert hp_res["identity_check_m3"]["vol_rel_diff"] < 1e-14

    live_surr = os.path.join(work, "live_surrogates.json")
    subprocess.check_call([
        sys.executable, os.path.join(HERE, "surrogate_baseline.py"),
        live_dir, live_cs_dir, "--n_surr", "8", "--out", live_surr,
    ], env=env)
    sr = json.load(open(live_surr))
    for item in sr:
        assert item["parseval_rel_err_Gamma"] < 1e-13
        assert item["parseval_rel_err_Dcoll"] < 1e-13
    cs_item = sr[1]
    assert cs_item["true"]["kurt"] > 5.0, f"Expected intermittent kurtosis > 5, got {cs_item['true']['kurt']}"
    assert cs_item["true"]["by_m"]["7"]["FG_q10"] - cs_item["surrogate_S2"]["by_m"]["7"]["FG_q10"] > 0.05
    assert cs_item["true"]["Fd_q10"] - cs_item["surrogate_S2"]["Fd_q10"] > 0.04
    print(f"  LIVE SURROGATE PASS: low-K excess(m=1,q10)={sr[0]['true']['by_m']['1']['FG_q10']-sr[0]['surrogate_S2']['by_m']['1']['FG_q10']:+.3f}; "
          f"intermittent K={cs_item['true']['kurt']:.2f}, excess(m=7,q10)={cs_item['true']['by_m']['7']['FG_q10']-cs_item['surrogate_S2']['by_m']['7']['FG_q10']:+.3f}, "
          f"excess(Fd,q10)={cs_item['true']['Fd_q10']-cs_item['surrogate_S2']['Fd_q10']:+.3f}", flush=True)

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
    g.add_argument("--fast", action="store_true", help="Compile, verify proofs/validation, run live 3D benchmarks + NumPy surrogate audits, rebuild tables/figures (~2 min)")
    g.add_argument("--full", action="store_true", help="Re-run the entire production simulation campaign")
    args = p.parse_args()
    threads = get_threads()
    if args.full:
        run_full(threads)
    else:
        run_fast(threads)


if __name__ == "__main__":
    main()
