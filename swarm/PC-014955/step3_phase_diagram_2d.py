#!/usr/bin/env python3
"""
Step 3 (Production Run 1) for PC-014955:
Full 2D (xi, omega_y) equilibrium vs. metastable phase diagram for doubly microwave-shielded
23Na133Cs (N=1200, fx=15 Hz, fz=53 Hz, ad0=0) on physics-matched unclipped boxes
(n_edge / n_peak < 1e-8 across the entire diagram) with exact 2x-zero-padded Ewald DDI.

Compares competing branches at every (xi, fy):
  - gas_fwd: forward adiabatic continuation from xi=2.50 -> 4.30 deg (with tiny 2e-3 perturbation)
  - drop_bwd: backward single-droplet branch from xi=4.30 -> 3.25 deg
  - array2, array3 (plus array4 for fy >= 60 Hz): explicit multi-droplet seeds for xi >= 3.60 deg

Runs 4 parallel single-threaded workers (strictly within 4-core budget).
"""
import os
import json
import time
import subprocess
from concurrent.futures import ThreadPoolExecutor
import numpy as np

os.makedirs("./scratch_tmp/step3", exist_ok=True)
EXE = "./egpe3d"

with open("./nacs_scattering_dense.json") as f:
    scatt_data = json.load(f)["table"]

def get_scatt(xi_deg):
    xis = np.array([r["xi_deg"] for r in scatt_data])
    as_a = np.array([r["as_aniso_a0"] for r in scatt_data])
    ad2 = 53100.0 * np.sin(2.0 * np.radians(xi_deg))
    return float(np.interp(xi_deg, xis, as_a)), float(ad2)

# Unclipped box sizes (>= 2.8 * R_TF on every axis, guaranteeing n_edge / n_peak < 1e-8)
# and optimal FFTW-radix anisotropic grids (dx <= 0.25 um for sharp disc droplets along x)
BOX_GRID = {
    15.0:  (32.0, 34.0, 15.0, 160, 48, 32),
    21.0:  (32.0, 28.0, 15.0, 160, 40, 32),
    27.0:  (34.0, 26.0, 15.0, 160, 40, 32),
    35.0:  (36.0, 22.0, 15.0, 160, 40, 32),
    45.0:  (38.0, 18.0, 15.0, 160, 40, 32),
    60.0:  (40.0, 16.0, 16.0, 160, 36, 32),
    80.0:  (42.0, 14.0, 16.0, 160, 36, 32),
    100.0: (44.0, 14.0, 16.0, 192, 36, 32),
    130.0: (46.0, 12.0, 16.0, 192, 36, 32),
    160.0: (48.0, 12.0, 16.0, 192, 36, 32),
}

def run_egpe(tag, args):
    out_json = f"./scratch_tmp/step3/{tag}.json"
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

FY_LIST = [15.0, 21.0, 27.0, 35.0, 45.0, 60.0, 80.0, 100.0, 130.0, 160.0]
XI_LIST = [2.50, 3.00, 3.25, 3.40, 3.50, 3.60, 3.75, 3.90, 4.00, 4.15, 4.30]

def run_fy_slice(fy):
    t0 = time.time()
    Lx, Ly, Lz, Nx, Ny, Nz = BOX_GRID[fy]
    sy0 = float(np.clip(2.4 * np.sqrt(27.0 / fy), 0.7, 4.0))
    sx0 = float(np.clip(4.0 * (fy / 27.0)**0.2, 3.5, 6.2))

    base_args = [
        "--Nx", Nx, "--Ny", Ny, "--Nz", Nz,
        "--Lx", Lx, "--Ly", Ly, "--Lz", Lz,
        "--N", 1200, "--fx", 15.0, "--fy", fy, "--fz", 53.0,
        "--ad0", 0.0, "--lhy_mode", 0, "--r_core", 0.0,
        "--tol_res", 1e-6, "--tol_dE", 1e-10, "--compute_sf", 1
    ]

    slice_res = {f"{xi:.2f}": {} for xi in XI_LIST}

    # 1. Forward gas/modulated continuation sweep: xi = 2.50 -> 4.30
    prev_psi = None
    for xi in XI_LIST:
        as_v, ad2_v = get_scatt(xi)
        psi_path = f"./scratch_tmp/step3/psi_fy{int(fy)}_xi{xi:.2f}_gas.bin"
        args = base_args + ["--as", as_v, "--ad2", ad2_v, "--save_psi", psi_path, "--max_iter", 550]
        if prev_psi is None:
            args += ["--init", "gas", "--init_sx", sx0, "--init_sy", sy0, "--init_sz", 1.4]
        else:
            args += ["--init", "file", "--init_file", prev_psi, "--noise", 0.002, "--seed", int(100*xi + fy)]
        d = run_egpe(f"fy{int(fy)}_xi{xi:.2f}_gas_fwd", args)
        slice_res[f"{xi:.2f}"]["gas_fwd"] = d
        prev_psi = psi_path

    # 2. Backward single-droplet continuation sweep: xi = 4.30 -> 3.25
    prev_psi = None
    for xi in reversed([x for x in XI_LIST if x >= 3.25]):
        as_v, ad2_v = get_scatt(xi)
        psi_path = f"./scratch_tmp/step3/psi_fy{int(fy)}_xi{xi:.2f}_drop.bin"
        args = base_args + ["--as", as_v, "--ad2", ad2_v, "--save_psi", psi_path, "--max_iter", 550]
        if prev_psi is None:
            args += ["--init", "droplet", "--init_sx", 1.5, "--init_sy", sy0 * 1.4, "--init_sz", 1.7]
        else:
            args += ["--init", "file", "--init_file", prev_psi]
        d = run_egpe(f"fy{int(fy)}_xi{xi:.2f}_drop_bwd", args)
        slice_res[f"{xi:.2f}"]["drop_bwd"] = d
        prev_psi = psi_path

    # 3. Independent multi-droplet seeds at xi >= 3.60 (checks low- and mid-droplet-count competitors)
    seed_list = ["array2", "array3"] if fy < 60.0 else ["array2", "array3", "array4"]
    for xi in [x for x in XI_LIST if x >= 3.60]:
        as_v, ad2_v = get_scatt(xi)
        for seed in seed_list:
            nd = int(seed[-1])
            sep = 5.6 if nd == 2 else (4.0 if nd == 3 else 3.4)
            args = base_args + [
                "--as", as_v, "--ad2", ad2_v, "--max_iter", 450,
                "--init", seed, "--init_sx", sx0, "--init_sy", sy0, "--init_sz", 1.4, "--init_sep", sep
            ]
            d = run_egpe(f"fy{int(fy)}_xi{xi:.2f}_{seed}", args)
            slice_res[f"{xi:.2f}"][seed] = d

    out_slice = f"./scratch_tmp/step3/slice_fy{int(fy)}.json"
    with open(out_slice, "w") as f:
        json.dump(slice_res, f, indent=2)
    for fn in os.listdir("./scratch_tmp/step3"):
        if fn.startswith(f"psi_fy{int(fy)}_") and fn.endswith(".bin"):
            os.remove(os.path.join("./scratch_tmp/step3", fn))

    max_edge = max(d["n_edge_ratio"] for xk in slice_res for d in slice_res[xk].values())
    dt = time.time() - t0
    print(f"[DONE] fy = {fy:5.1f} Hz (aspect={fy/15.0:.2f}, L=({Lx:.0f},{Ly:.0f},{Lz:.0f}), max_edge={max_edge:.1e}) in {dt:.1f}s", flush=True)
    return fy, slice_res

if __name__ == "__main__":
    # Clean old step3 json files from canceled run
    for fn in os.listdir("./scratch_tmp/step3"):
        os.remove(os.path.join("./scratch_tmp/step3", fn))

    t_start = time.time()
    print(f"Launching UNCLIPPED 2D phase diagram ({len(FY_LIST)} fy x {len(XI_LIST)} xi) on 4 workers...", flush=True)
    all_res = {}
    with ThreadPoolExecutor(max_workers=4) as ex:
        for fy, sres in ex.map(run_fy_slice, FY_LIST):
            all_res[f"{fy:.1f}"] = sres

    summary = {}
    print("\n=== 2D EQUILIBRIUM PHASE DIAGRAM SUMMARY (N=1200 NaCs, fx=15, fz=53 Hz, Model A: Re[Q5]) ===")
    print("Legend: GAS (unmodulated), SS<k> (ESS, fs_tw>=0.05), ID<k> (EID, fs_tw<0.05), SD (single droplet)")
    print("        '*' on SD indicates a metastable multi-droplet array exists above SD (E_arr > E_SD)\n")

    header = "fy\\xi | " + " ".join(f"{xi:6.2f}" for xi in XI_LIST)
    print(header)
    print("-" * len(header))

    max_edge_all = 0.0
    for fy in FY_LIST:
        fk = f"{fy:.1f}"
        summary[fk] = {}
        row_str = f"{fy:5.0f} | "
        for xi in XI_LIST:
            xk = f"{xi:.2f}"
            branches = all_res[fk][xk]
            for v in branches.values():
                max_edge_all = max(max_edge_all, v["n_edge_ratio"])
            best_name, best = min(branches.items(), key=lambda kv: kv[1]["E_per_N_nK"])
            single_b = [v for v in branches.values() if v["n_peaks"] == 1]
            multi_b  = [v for v in branches.values() if v["n_peaks"] >= 2]
            E_single = min((v["E_per_N_nK"] for v in single_b), default=None)
            E_multi  = min((v["E_per_N_nK"] for v in multi_b), default=None)

            if best["n_peaks"] == 1:
                if best["sig_x"] < 1.3 or best["n_peak"] > 8.0:
                    phase = "SD"
                else:
                    phase = "GAS"
            else:
                if best["fs_twist"] >= 0.05 and best["contrast"] > 0.05:
                    phase = "ESS"
                elif best["contrast"] <= 0.05:
                    phase = "GAS"
                else:
                    phase = "EID"

            meta_arr = (phase == "SD" and E_multi is not None)
            if phase == "ESS":
                lbl = f"SS{best['n_peaks']}"
            elif phase == "EID":
                lbl = f"ID{best['n_peaks']}"
            else:
                lbl = phase + ("*" if meta_arr else "")
            row_str += f"{lbl:>6s} "

            summary[fk][xk] = {
                "phase": phase,
                "best_branch": best_name,
                "E_gs_nK": best["E_per_N_nK"],
                "n_peaks": best["n_peaks"],
                "contrast": best["contrast"],
                "fs_twist": best["fs_twist"],
                "fs_leggett_1d": best["fs_leggett_1d"],
                "fs_leggett_3d": best["fs_leggett_3d"],
                "fs_rot_z": best["fs_rot_z"],
                "n_peak": best["n_peak"],
                "n_peak_as3": best["n_peak_as3"],
                "n_peak_ad2_3": best["n_peak_ad2_3"],
                "sig_x": best["sig_x"], "sig_y": best["sig_y"], "sig_z": best["sig_z"],
                "E_single_nK": E_single,
                "E_multi_nK": E_multi,
                "dE_multi_minus_single_nK": (E_multi - E_single) if (E_multi is not None and E_single is not None) else None,
                "res_norm": best["res_norm"],
                "n_edge_ratio": best["n_edge_ratio"],
            }
        print(row_str)

    print(f"\nGlobal max n_edge_ratio across ALL runs: {max_edge_all:.2e}")
    with open("./step3_phase_diagram_2d.json", "w") as f:
        json.dump({"fy_list": FY_LIST, "xi_list": XI_LIST, "summary": summary, "raw": all_res}, f, indent=2)
    print(f"Total elapsed: {(time.time() - t_start)/60.0:.2f} min. Saved ./step3_phase_diagram_2d.json")
