#!/usr/bin/env python3
"""
Step 5b (2-core parallel companion to Step 4):
  1. CFL-stable real-time dynamical ellipticity ramps xi(t) starting from adiabatic xi=3.0 deg gas:
     - Columbia trap (15,27,53 Hz): 3.00 -> 4.25 deg over 30 ms (dt=0.025ms & dt=0.0125ms check) and 80 ms (dt=0.025ms)
     - Tight-y trap (15,100,53 Hz): 3.00 -> 3.85 deg over 30 ms (dt=0.020ms & dt=0.010ms check) and 80 ms (dt=0.020ms)
  2. Zhang et al. (2506.23820) trap family (20, fy, 80 Hz) at xi=4.00 deg (N=1200 and N=200)
  3. Dipolar compensation detuning scan (a_d0 in [-1500, -750, +750, +1500] a0) at xi=3.75 deg
  4. Unclipped CFL-stable Benchmark B4 (Kwak 2608.19180 20 ms TOF) + Step 1 r_max convergence (250..1600)
"""
import os
import json
import time
import subprocess
from concurrent.futures import ThreadPoolExecutor
import numpy as np

os.makedirs("./scratch_tmp/step5b", exist_ok=True)
EXE = "./egpe3d"

with open("./nacs_scattering_dense.json") as f:
    scatt_data = json.load(f)["table"]

def get_scatt(xi_deg):
    xis = np.array([r["xi_deg"] for r in scatt_data])
    as_a = np.array([r["as_aniso_a0"] for r in scatt_data])
    ad2 = 53100.0 * np.sin(2.0 * np.radians(xi_deg))
    return float(np.interp(xi_deg, xis, as_a)), float(ad2)

def run_egpe(tag, args):
    out_json = f"./scratch_tmp/step5b/{tag}.json"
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

def write_ramp_table(path, xi_start, xi_end, t_ms, hold_ms=10.0):
    with open(path, "w") as f:
        for k in range(101):
            frac = k / 100.0
            xi_t = xi_start + (xi_end - xi_start) * frac
            as_v, ad2_v = get_scatt(xi_t)
            f.write(f"{t_ms * frac:.6f} {as_v:.4f} 0.0 {ad2_v:.4f}\n")
        if hold_ms > 0:
            as_v, ad2_v = get_scatt(xi_end)
            f.write(f"{t_ms + hold_ms:.6f} {as_v:.4f} 0.0 {ad2_v:.4f}\n")
    return path

if __name__ == "__main__":
    t_all = time.time()

    # === 1. CFL-STABLE REAL-TIME RAMPS ===
    print("=== 1. CFL-Stable Real-Time Ramps (2 workers) ===", flush=True)
    as3, ad2_3 = get_scatt(3.0)
    init_jobs = [
        ("init_col_xi3", [
            "--Nx", 96, "--Ny", 32, "--Nz", 24, "--Lx", 34.0, "--Ly", 26.0, "--Lz", 15.0,
            "--N", 1200, "--fx", 15.0, "--fy", 27.0, "--fz", 53.0, "--as", as3, "--ad0", 0.0, "--ad2", ad2_3,
            "--lhy_mode", 0, "--init", "gas", "--init_sx", 4.1, "--init_sy", 3.1, "--init_sz", 1.4,
            "--max_iter", 500, "--tol_res", 1e-8, "--compute_sf", 0, "--save_psi", "./scratch_tmp/step5b/psi3_col.bin"
        ]),
        ("init_ss100_xi3", [
            "--Nx", 128, "--Ny", 32, "--Nz", 24, "--Lx", 44.0, "--Ly", 14.0, "--Lz", 16.0,
            "--N", 1200, "--fx", 15.0, "--fy", 100.0, "--fz", 53.0, "--as", as3, "--ad0", 0.0, "--ad2", ad2_3,
            "--lhy_mode", 0, "--init", "gas", "--init_sx", 6.0, "--init_sy", 1.1, "--init_sz", 1.6,
            "--max_iter", 500, "--tol_res", 1e-8, "--compute_sf", 0, "--save_psi", "./scratch_tmp/step5b/psi3_ss100.bin"
        ]),
    ]
    with ThreadPoolExecutor(max_workers=2) as ex:
        for d in ex.map(lambda j: run_egpe(*j), init_jobs):
            print(f"  [INIT] {d['tag']}: E/N={d['E_per_N_nK']:.4f} nK, edge={d['n_edge_ratio']:.1e}", flush=True)

    ramp_jobs = []
    # Columbia (fy=27): ramp 3.00 -> 4.25 deg
    for t_r, hold, n_st, tag_s in [
        (30.0, 10.0, 1600, "col_30ms_dt025"),
        (30.0, 10.0, 3200, "col_30ms_dt0125"),
        (80.0, 10.0, 3600, "col_80ms_dt025"),
    ]:
        rtab = write_ramp_table(f"./scratch_tmp/step5b/rtab_{tag_s}.dat", 3.0, 4.25, t_r, hold)
        as_e, ad2_e = get_scatt(4.25)
        ramp_jobs.append((f"ramp_{tag_s}", [
            "--Nx", 96, "--Ny", 32, "--Nz", 24, "--Lx", 34.0, "--Ly", 26.0, "--Lz", 15.0,
            "--N", 1200, "--fx", 15.0, "--fy", 27.0, "--fz", 53.0, "--as", as_e, "--ad0", 0.0, "--ad2", ad2_e,
            "--lhy_mode", 0, "--init", "file", "--init_file", "./scratch_tmp/step5b/psi3_col.bin",
            "--mode", "ramp", "--ramp_table", rtab, "--t_ms", t_r + hold, "--n_steps", n_st,
            "--noise", 0.003, "--seed", 123, "--compute_sf", 1,
            "--save_proj", f"./proj_ramp_{tag_s}.txt"
        ]))
    # Tight-y (fy=100): ramp 3.00 -> 3.85 deg (into ESS ground state!)
    for t_r, hold, n_st, tag_s in [
        (30.0, 10.0, 2000, "ss100_30ms_dt020"),
        (30.0, 10.0, 4000, "ss100_30ms_dt010"),
        (80.0, 10.0, 4500, "ss100_80ms_dt020"),
    ]:
        rtab = write_ramp_table(f"./scratch_tmp/step5b/rtab_{tag_s}.dat", 3.0, 3.85, t_r, hold)
        as_e, ad2_e = get_scatt(3.85)
        ramp_jobs.append((f"ramp_{tag_s}", [
            "--Nx", 128, "--Ny", 32, "--Nz", 24, "--Lx", 44.0, "--Ly", 14.0, "--Lz", 16.0,
            "--N", 1200, "--fx", 15.0, "--fy", 100.0, "--fz", 53.0, "--as", as_e, "--ad0", 0.0, "--ad2", ad2_e,
            "--lhy_mode", 0, "--init", "file", "--init_file", "./scratch_tmp/step5b/psi3_ss100.bin",
            "--mode", "ramp", "--ramp_table", rtab, "--t_ms", t_r + hold, "--n_steps", n_st,
            "--noise", 0.003, "--seed", 123, "--compute_sf", 1,
            "--save_proj", f"./proj_ramp_{tag_s}.txt"
        ]))

    ramp_res = {}
    with ThreadPoolExecutor(max_workers=2) as ex:
        for d in ex.map(lambda j: run_egpe(*j), ramp_jobs):
            ramp_res[d["tag"]] = d
            print(f"  [RAMP] {d['tag']:24s}: E/N={d['E_per_N_nK']:+8.4f} nK, pk={d['n_peaks']}, C={d['contrast']:.4f}, fs_tw={d['fs_twist']:.4f}, n_pk={d['n_peak']:.2f}, edge={d['n_edge_ratio']:.1e}, dt={d['elapsed_s']:.1f}s", flush=True)

    # === 2. ZHANG ET AL. (2506.23820) TRAP FAMILY (20, fy, 80 Hz) AT xi=4.00 deg ===
    print("\n=== 2. Zhang et al. Trap Family (20, fy, 80 Hz) at xi=4.00 deg ===", flush=True)
    BOX_Z1200 = {
        20.0:  (30.0, 30.0, 13.0, 144, 48, 32),
        40.0:  (32.0, 20.0, 13.0, 160, 40, 32),
        60.0:  (34.0, 16.0, 14.0, 160, 36, 32),
        100.0: (38.0, 12.0, 14.0, 160, 36, 32),
        180.0: (42.0, 12.0, 14.0, 192, 32, 32),
    }
    BOX_Z200 = {
        20.0:  (24.0, 24.0, 11.0, 128, 40, 32),
        60.0:  (26.0, 12.0, 11.0, 144, 32, 32),
        100.0: (28.0, 10.0, 11.0, 144, 32, 32),
        180.0: (32.0, 10.0, 12.0, 160, 32, 32),
    }
    as4, ad2_4 = get_scatt(4.0)
    z_jobs = []
    for Nm, bmap in [(1200, BOX_Z1200), (200, BOX_Z200)]:
        for fy, (Lx, Ly, Lz, Nx, Ny, Nz) in bmap.items():
            sy0 = float(np.clip(2.0 * np.sqrt(40.0 / fy), 0.55, 3.0))
            sx0 = float(np.clip(3.6 * (fy / 40.0)**0.2, 2.8, 5.5))
            base = [
                "--Nx", Nx, "--Ny", Ny, "--Nz", Nz, "--Lx", Lx, "--Ly", Ly, "--Lz", Lz,
                "--N", Nm, "--fx", 20.0, "--fy", fy, "--fz", 80.0, "--as", as4, "--ad0", 0.0, "--ad2", ad2_4,
                "--lhy_mode", 0, "--r_core", 0.0, "--tol_res", 1e-6, "--tol_dE", 1e-10, "--compute_sf", 1, "--max_iter", 420
            ]
            for seed, extra in [
                ("gas",     ["--init", "gas", "--init_sx", sx0, "--init_sy", sy0, "--init_sz", 1.1]),
                ("droplet", ["--init", "droplet", "--init_sx", 1.2, "--init_sy", sy0*1.4, "--init_sz", 1.3]),
                ("array2",  ["--init", "array2", "--init_sx", sx0, "--init_sy", sy0, "--init_sz", 1.1, "--init_sep", 4.6]),
            ]:
                z_jobs.append((f"N{Nm}_fy{int(fy)}_xi4.00", seed, f"zhang_N{Nm}_fy{int(fy)}_{seed}", base + extra))
    zhang_res = {}
    with ThreadPoolExecutor(max_workers=2) as ex:
        for (key, seed, _, _), d in zip(z_jobs, ex.map(lambda j: run_egpe(j[2], j[3]), z_jobs)):
            zhang_res.setdefault(key, {})[seed] = d
    for k, br in sorted(zhang_res.items()):
        bk, bv = min(br.items(), key=lambda kv: kv[1]["E_per_N_nK"])
        print(f"  [ZHANG] {k:18s}: GS={bk:7s} pk={bv['n_peaks']} E={bv['E_per_N_nK']:+7.3f} C={bv['contrast']:.3f} fs={bv['fs_twist']:.3f} edge={bv['n_edge_ratio']:.1e}", flush=True)

    # === 3. DIPOLAR COMPENSATION DETUNING (a_d0) SCAN AT xi=3.75 deg ===
    print("\n=== 3. Dipolar Compensation Detuning (a_d0) Scan at xi=3.75 deg ===", flush=True)
    as375, ad2_375 = get_scatt(3.75)
    BOX_MAIN = {27.0: (34.0, 26.0, 15.0, 160, 40, 32), 100.0: (44.0, 14.0, 16.0, 192, 36, 32)}
    ad0_jobs = []
    for fy in [27.0, 100.0]:
        Lx, Ly, Lz, Nx, Ny, Nz = BOX_MAIN[fy]
        sy0 = float(np.clip(2.4 * np.sqrt(27.0 / fy), 0.7, 3.0))
        sx0 = float(np.clip(4.0 * (fy / 27.0)**0.2, 3.5, 6.2))
        for ad0_v in [-1500.0, -750.0, 750.0, 1500.0]:
            base = [
                "--Nx", Nx, "--Ny", Ny, "--Nz", Nz, "--Lx", Lx, "--Ly", Ly, "--Lz", Lz,
                "--N", 1200, "--fx", 15.0, "--fy", fy, "--fz", 53.0, "--as", as375, "--ad0", ad0_v, "--ad2", ad2_375,
                "--lhy_mode", 0, "--r_core", 0.0, "--tol_res", 1e-6, "--tol_dE", 1e-10, "--compute_sf", 1, "--max_iter", 420
            ]
            for seed, extra in [
                ("gas",     ["--init", "gas", "--init_sx", sx0, "--init_sy", sy0, "--init_sz", 1.4]),
                ("droplet", ["--init", "droplet", "--init_sx", 1.5, "--init_sy", sy0*1.4, "--init_sz", 1.7]),
                ("array2",  ["--init", "array2", "--init_sx", sx0, "--init_sy", sy0, "--init_sz", 1.4, "--init_sep", 5.6]),
            ]:
                ad0_jobs.append((f"fy{int(fy)}_ad0{int(ad0_v)}", seed, f"ad0_fy{int(fy)}_{int(ad0_v)}_{seed}", base + extra))
    ad0_res = {}
    with ThreadPoolExecutor(max_workers=2) as ex:
        for (key, seed, _, _), d in zip(ad0_jobs, ex.map(lambda j: run_egpe(j[2], j[3]), ad0_jobs)):
            ad0_res.setdefault(key, {})[seed] = d
    for k, br in sorted(ad0_res.items()):
        bk, bv = min(br.items(), key=lambda kv: kv[1]["E_per_N_nK"])
        print(f"  [AD0] {k:16s}: GS={bk:7s} pk={bv['n_peaks']} E={bv['E_per_N_nK']:+7.3f} C={bv['contrast']:.3f} fs={bv['fs_twist']:.3f} edge={bv['n_edge_ratio']:.1e}", flush=True)

    # === 4. UNCLIPPED BENCHMARK B4 (Kwak 2608.19180 20 ms TOF) ===
    print("\n=== 4. Unclipped CFL-Stable Benchmark B4 (Kwak 20 ms TOF) ===", flush=True)
    b4_res = {}
    for xi_l, as_v, ad2_v in [("0p5", 2000.0, 1000.0), ("3p0", 1600.0, 5900.0)]:
        psi_p = f"./scratch_tmp/step5b/b4_{xi_l}.bin"
        d_gs = run_egpe(f"b4_{xi_l}_gs", [
            "--Nx", 96, "--Ny", 96, "--Nz", 48, "--Lx", 56.0, "--Ly", 56.0, "--Lz", 32.0,
            "--N", 1700, "--fx", 21.0, "--fy", 21.0, "--fz", 48.0, "--as", as_v, "--ad0", 0.0, "--ad2", ad2_v,
            "--lhy_mode", 1, "--init", "gas", "--init_sx", 3.5, "--init_sy", 3.5, "--init_sz", 1.7,
            "--max_iter", 400, "--tol_res", 1e-7, "--compute_sf", 0, "--save_psi", psi_p
        ])
        d_tof = run_egpe(f"b4_{xi_l}_tof20", [
            "--Nx", 96, "--Ny", 96, "--Nz", 48, "--Lx", 56.0, "--Ly", 56.0, "--Lz", 32.0,
            "--N", 1700, "--fx", 21.0, "--fy", 21.0, "--fz", 48.0, "--as", as_v, "--ad0", 0.0, "--ad2", ad2_v,
            "--lhy_mode", 1, "--init", "file", "--init_file", psi_p, "--mode", "tof", "--tof", 1,
            "--t_ms", 20.0, "--n_steps", 400, "--compute_sf", 0
        ])
        ar_raw = d_tof["sig_y"] / d_tof["sig_x"]
        # Kwak imaging PSF sigma_psf = 2.0 um (Fig. 3c caption)
        ar_conv = np.sqrt(d_tof["sig_y"]**2 + 4.0) / np.sqrt(d_tof["sig_x"]**2 + 4.0)
        b4_res[xi_l] = {"gs": d_gs, "tof20": d_tof, "AR_raw": ar_raw, "AR_conv_2um": ar_conv}
        print(f"  [B4] xi={xi_l}: in-trap sig=({d_gs['sig_x']:.2f},{d_gs['sig_y']:.2f},{d_gs['sig_z']:.2f}) edge={d_gs['n_edge_ratio']:.1e} | 20ms TOF sig=({d_tof['sig_x']:.2f},{d_tof['sig_y']:.2f},{d_tof['sig_z']:.2f}) AR_raw={ar_raw:.3f} AR_conv={ar_conv:.3f} edge={d_tof['n_edge_ratio']:.1e}", flush=True)

    with open("./step5b_ramps_zhang_ad0.json", "w") as f:
        json.dump({"ramps": ramp_res, "zhang_slice": zhang_res, "ad0_scan": ad0_res, "b4_unclipped": b4_res}, f, indent=2)
    print(f"\nALL STEP 5b DONE in {(time.time()-t_all)/60.0:.2f} min! Saved ./step5b_ramps_zhang_ad0.json")
