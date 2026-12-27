#!/usr/bin/env python3
"""
Step 5 (Production Run 3) for PC-014955 (UNCLIPPED BOXES):
  Part A: Exhaustive Grid & Box-Size Convergence Tables at 4 representative states,
          strictly including TWO FULL RESOLUTIONS BEYOND production
          (96x32x24 -> 128x36x28 -> 160x40x32 [prod] -> 192x48x40 -> 240x60x48!)
          and box-size scaling 1.00x -> 1.25x -> 1.50x at fixed grid spacing.
  Part B: Real-Time Dynamical Ellipticity Ramps xi(t): 0 -> 4.25 / 3.75 deg
          (t_ramp = 50 ms, 200 ms, with time-step convergence n_steps = 1000 vs 2000)
          comparing metastable quench fragmentation in the Columbia trap (15,27,53 Hz) vs.
          adiabatic equilibrium supersolid preparation in the tight-y trap (15,100,53 Hz).

Runs 4 parallel single-threaded workers (strictly within 4-core budget).
"""
import os
import sys
import json
import time
import subprocess
from concurrent.futures import ThreadPoolExecutor
import numpy as np

os.makedirs("./scratch_tmp/step5", exist_ok=True)
EXE = "./egpe3d"

with open("./nacs_scattering_dense.json") as f:
    scatt_data = json.load(f)["table"]

def get_scatt(xi_deg):
    xis = np.array([r["xi_deg"] for r in scatt_data])
    as_a = np.array([r["as_aniso_a0"] for r in scatt_data])
    ad2 = 53100.0 * np.sin(2.0 * np.radians(xi_deg))
    return float(np.interp(xi_deg, xis, as_a)), float(ad2)

def run_egpe(tag, args):
    out_json = f"./scratch_tmp/step5/{tag}.json"
    cmd = [EXE] + [str(x) for x in args] + ["--out_json", out_json, "--verbose", "0"]
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    p = subprocess.run(cmd, capture_output=True, text=True, env=env)
    if p.returncode != 0:
        raise RuntimeError(f"Job {tag} failed:\n{p.stderr}\n{p.stdout}")
    with open(out_json) as f:
        d = json.load(f)
    d["tag"] = tag
    return d

if __name__ == "__main__":
    n_workers = 4
    if "--workers" in sys.argv:
        n_workers = int(sys.argv[sys.argv.index("--workers") + 1])
    t_all = time.time()

    # === PART A: Grid & Box-Size Convergence Suite ===
    conv_jobs = []
    grids = [
        ("g0_96x32x24",   96, 32, 24),
        ("g1_128x36x28", 128, 36, 28),
        ("g2_160x40x32", 160, 40, 32),  # Production grid
        ("g3_192x48x40", 192, 48, 40),  # 1st resolution beyond production
        ("g4_240x60x48", 240, 60, 48),  # 2nd resolution strictly beyond production!
    ]
    test_states = [
        ("S1_col_SD_4p25",   27.0, 4.25, 34.0, 26.0, 15.0, "droplet", 1.5, 3.0, 1.7, 3.0),
        ("S2_col_arr2_4p25", 27.0, 4.25, 34.0, 26.0, 15.0, "array2",  4.0, 2.4, 1.4, 6.0),
        ("S3_ss_fy100_3p75",100.0, 3.75, 44.0, 14.0, 16.0, "gas",     5.5, 1.1, 1.5, 3.0),
        ("S4_col_ss_3p50",   27.0, 3.50, 34.0, 26.0, 15.0, "gas",     4.0, 2.4, 1.4, 3.0),
    ]
    for sname, fy, xi, Lx, Ly, Lz, seed, sx, sy, sz, sep in test_states:
        as_v, ad2_v = get_scatt(xi)
        mi = 600 if "arr2" in sname else 650
        for glbl, Nx, Ny, Nz in grids:
            conv_jobs.append((f"grid_{sname}_{glbl}", [
                "--Nx", Nx, "--Ny", Ny, "--Nz", Nz, "--Lx", Lx, "--Ly", Ly, "--Lz", Lz,
                "--N", 1200, "--fx", 15.0, "--fy", fy, "--fz", 53.0,
                "--as", as_v, "--ad0", 0.0, "--ad2", ad2_v, "--lhy_mode", 0, "--r_core", 0.0,
                "--init", seed, "--init_sx", sx, "--init_sy", sy, "--init_sz", sz, "--init_sep", sep,
                "--max_iter", mi, "--tol_res", 1e-7, "--tol_dE", 1e-11, "--compute_sf", 1
            ]))

    # Box-size convergence at fixed grid spacing (1.00x -> 1.25x -> 1.50x) for S1 and S3
    for sname, fy, xi, Lx0, Ly0, Lz0, seed, sx, sy, sz, sep in [test_states[0], test_states[2]]:
        as_v, ad2_v = get_scatt(xi)
        for blbl, fac, Nx, Ny, Nz in [("b1_1p00x", 1.00, 160, 40, 32),
                                      ("b2_1p25x", 1.25, 200, 50, 40),
                                      ("b3_1p50x", 1.50, 240, 60, 48)]:
            conv_jobs.append((f"box_{sname}_{blbl}", [
                "--Nx", Nx, "--Ny", Ny, "--Nz", Nz,
                "--Lx", Lx0*fac, "--Ly", Ly0*fac, "--Lz", Lz0*fac,
                "--N", 1200, "--fx", 15.0, "--fy", fy, "--fz", 53.0,
                "--as", as_v, "--ad0", 0.0, "--ad2", ad2_v, "--lhy_mode", 0, "--r_core", 0.0,
                "--init", seed, "--init_sx", sx, "--init_sy", sy, "--init_sz", sz, "--init_sep", sep,
                "--max_iter", 700, "--tol_res", 1e-7, "--tol_dE", 1e-12, "--compute_sf", 1
            ]))

    print(f"=== Running Part A: {len(conv_jobs)} Grid & Box Convergence Jobs on {n_workers} cores ===", flush=True)
    conv_res = {}
    with ThreadPoolExecutor(max_workers=n_workers) as ex:
        for d in ex.map(lambda j: run_egpe(*j), conv_jobs):
            conv_res[d["tag"]] = d
            print(f"  [CONV] {d['tag']:35s}: E/N={d['E_per_N_nK']:+8.5f} nK, pk={d['n_peaks']}, C={d['contrast']:.4f}, fs_tw={d['fs_twist']:.4f}, n_pk={d['n_peak']:.3f}, edge={d['n_edge_ratio']:.1e}, res={d['res_norm']:.1e}, dt={d['elapsed_s']:.1f}s", flush=True)

    # === PART B: Real-Time Dynamical Ramps xi(t) on Unclipped Boxes ===
    print("\n=== Running Part B: Real-Time Dynamical Ramps on 4 cores ===", flush=True)
    as0, _ = get_scatt(0.0)
    init_jobs = [
        ("ramp_init_fy27", [
            "--Nx", 128, "--Ny", 36, "--Nz", 32, "--Lx", 36.0, "--Ly", 26.0, "--Lz", 15.0,
            "--N", 1200, "--fx", 15.0, "--fy", 27.0, "--fz", 53.0, "--as", as0, "--ad0", 0.0, "--ad2", 0.0,
            "--lhy_mode", 0, "--init", "gas", "--init_sx", 4.7, "--init_sy", 2.7, "--init_sz", 1.4,
            "--max_iter", 600, "--tol_res", 1e-8, "--compute_sf", 0, "--save_psi", "./scratch_tmp/step5/psi0_fy27.bin"
        ]),
        ("ramp_init_fy100", [
            "--Nx", 144, "--Ny", 32, "--Nz", 32, "--Lx", 44.0, "--Ly", 14.0, "--Lz", 16.0,
            "--N", 1200, "--fx", 15.0, "--fy", 100.0, "--fz", 53.0, "--as", as0, "--ad0", 0.0, "--ad2", 0.0,
            "--lhy_mode", 0, "--init", "gas", "--init_sx", 6.0, "--init_sy", 1.1, "--init_sz", 1.7,
            "--max_iter", 600, "--tol_res", 1e-8, "--compute_sf", 0, "--save_psi", "./scratch_tmp/step5/psi0_fy100.bin"
        ]),
    ]
    with ThreadPoolExecutor(max_workers=2) as ex:
        for d in ex.map(lambda j: run_egpe(*j), init_jobs):
            print(f"  [INIT] {d['tag']}: E/N={d['E_per_N_nK']:.4f} nK, edge={d['n_edge_ratio']:.1e}", flush=True)

    def write_ramp_table(path, t_ms, xi_end, hold_ms=15.0):
        with open(path, "w") as f:
            for k in range(101):
                frac = k / 100.0
                xi_t = xi_end * frac
                as_v, ad2_v = get_scatt(xi_t)
                f.write(f"{t_ms * frac:.6f} {as_v:.4f} 0.0 {ad2_v:.4f}\n")
            if hold_ms > 0:
                as_v, ad2_v = get_scatt(xi_end)
                f.write(f"{t_ms + hold_ms:.6f} {as_v:.4f} 0.0 {ad2_v:.4f}\n")
        return path

    ramp_jobs = []
    for t_ms, n_st, tag_s in [(50.0, 400, "col_50ms"), (200.0, 1000, "col_200ms_n1000"), (200.0, 2000, "col_200ms_n2000")]:
        rtab = write_ramp_table(f"./scratch_tmp/step5/rtab_{tag_s}.dat", t_ms, 4.25, hold_ms=15.0)
        as_e, ad2_e = get_scatt(4.25)
        ramp_jobs.append((f"ramp_{tag_s}", [
            "--Nx", 128, "--Ny", 36, "--Nz", 32, "--Lx", 36.0, "--Ly", 26.0, "--Lz", 15.0,
            "--N", 1200, "--fx", 15.0, "--fy", 27.0, "--fz", 53.0, "--as", as_e, "--ad0", 0.0, "--ad2", ad2_e,
            "--lhy_mode", 0, "--init", "file", "--init_file", "./scratch_tmp/step5/psi0_fy27.bin",
            "--mode", "ramp", "--ramp_table", rtab, "--t_ms", t_ms + 15.0, "--n_steps", n_st,
            "--noise", 0.005, "--seed", 123, "--compute_sf", 1,
            "--save_proj", f"./proj_ramp_{tag_s}.txt"
        ]))
    for t_ms, n_st, tag_s in [(50.0, 400, "ss100_50ms"), (200.0, 1000, "ss100_200ms_n1000"), (200.0, 2000, "ss100_200ms_n2000")]:
        rtab = write_ramp_table(f"./scratch_tmp/step5/rtab_{tag_s}.dat", t_ms, 3.75, hold_ms=15.0)
        as_e, ad2_e = get_scatt(3.75)
        ramp_jobs.append((f"ramp_{tag_s}", [
            "--Nx", 144, "--Ny", 32, "--Nz", 32, "--Lx", 44.0, "--Ly", 14.0, "--Lz", 16.0,
            "--N", 1200, "--fx", 15.0, "--fy", 100.0, "--fz", 53.0, "--as", as_e, "--ad0", 0.0, "--ad2", ad2_e,
            "--lhy_mode", 0, "--init", "file", "--init_file", "./scratch_tmp/step5/psi0_fy100.bin",
            "--mode", "ramp", "--ramp_table", rtab, "--t_ms", t_ms + 15.0, "--n_steps", n_st,
            "--noise", 0.005, "--seed", 123, "--compute_sf", 1,
            "--save_proj", f"./proj_ramp_{tag_s}.txt"
        ]))

    ramp_res = {}
    with ThreadPoolExecutor(max_workers=n_workers) as ex:
        for d in ex.map(lambda j: run_egpe(*j), ramp_jobs):
            ramp_res[d["tag"]] = d
            print(f"  [RAMP] {d['tag']:26s}: E/N={d['E_per_N_nK']:+8.4f} nK, pk={d['n_peaks']}, C={d['contrast']:.4f}, fs_tw={d['fs_twist']:.4f}, n_pk={d['n_peak']:.2f}, edge={d['n_edge_ratio']:.1e}, dt={d['elapsed_s']:.1f}s", flush=True)

    with open("./step5_ramps_and_convergence.json", "w") as f:
        json.dump({"convergence": conv_res, "ramps": ramp_res}, f, indent=2)
    print(f"\nALL STEP 5 DONE in {(time.time()-t_all)/60.0:.2f} min! Saved ./step5_ramps_and_convergence.json")
