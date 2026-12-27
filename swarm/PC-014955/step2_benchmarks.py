#!/usr/bin/env python3
"""
Step 2 for PC-014955: Comprehensive benchmark & validation suite for egpe3d.
Runs up to 4 parallel 1-thread egpe3d jobs (strictly within 4-core budget).
"""
import os
import json
import subprocess
from concurrent.futures import ThreadPoolExecutor
import numpy as np

os.makedirs("./scratch_tmp/bench", exist_ok=True)
EXE = "./egpe3d"

def run_job(tag, args):
    out_json = f"./scratch_tmp/bench/{tag}.json"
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

jobs = []

# Benchmark 1: Non-interacting 3D anisotropic harmonic oscillator (15, 27, 53 Hz)
jobs.append(("b1_ho", [
    "--Nx", 64, "--Ny", 48, "--Nz", 48, "--Lx", 20.0, "--Ly", 16.0, "--Lz", 12.0,
    "--N", 1200, "--fx", 15, "--fy", 27, "--fz", 53, "--as", 0, "--ad0", 0, "--ad2", 0,
    "--lhy_mode", 2, "--init", "gas", "--init_sx", 2.0, "--init_sy", 1.5, "--init_sz", 1.1,
    "--max_iter", 600, "--tol_res", 1e-10
]))

# Benchmark 2: Ciardi et al. (2606.30589 Fig. 6) xi=0 BEC, N=1200, (15, 27, 53 Hz), as=2163 a0
jobs.append(("b2_ciardi_xi0_gpe", [
    "--Nx", 64, "--Ny", 48, "--Nz", 48, "--Lx", 26.0, "--Ly", 18.0, "--Lz", 12.0,
    "--N", 1200, "--fx", 15, "--fy", 27, "--fz", 53, "--as", 2163.0, "--ad0", 0, "--ad2", 0,
    "--lhy_mode", 2, "--init", "gas", "--init_sx", 3.5, "--init_sy", 2.0, "--init_sz", 1.1,
    "--max_iter", 600, "--tol_res", 1e-9
]))
jobs.append(("b2_ciardi_xi0_egpe", [
    "--Nx", 64, "--Ny", 48, "--Nz", 48, "--Lx", 26.0, "--Ly", 18.0, "--Lz", 12.0,
    "--N", 1200, "--fx", 15, "--fy", 27, "--fz", 53, "--as", 2163.0, "--ad0", 0, "--ad2", 0,
    "--lhy_mode", 0, "--init", "gas", "--init_sx", 3.5, "--init_sy", 2.0, "--init_sz", 1.1,
    "--max_iter", 600, "--tol_res", 1e-9
]))

# Benchmark 3: Baillie (2510.04634 PRR 2026) free-space droplets, N=5000, physical=0 (a_s=1)
# Fig. 3c: eps0=0, eps2=sqrt(3) -> ad0=0, ad2=3*sqrt(3)=5.1961524227
# Baillie Fig. 3c shows half-widths: x ~ 40 a_s, y ~ 260 a_s, z ~ 140 a_s -> box (200, 900, 500)
jobs.append(("b3_baillie_3c", [
    "--physical", 0, "--Nx", 64, "--Ny", 96, "--Nz", 64, "--Lx", 240.0, "--Ly", 1000.0, "--Lz", 560.0,
    "--N", 5000, "--fx", 0, "--fy", 0, "--fz", 0, "--as", 1.0, "--ad0", 0.0, "--ad2", 3.0 * np.sqrt(3.0),
    "--lhy_mode", 0, "--init", "droplet", "--init_sx", 80.0, "--init_sy", 140.0, "--init_sz", 90.0,
    "--max_iter", 800, "--tol_res", 1e-7, "--compute_sf", 0
]))
# Fig. 3b: eps0=-1.5, eps2=0 -> ad0=-4.5, ad2=0 (oblate in x-y, narrow in z; Baillie Fig. 3b: x,y~150, z~20)
jobs.append(("b3_baillie_3b", [
    "--physical", 0, "--Nx", 80, "--Ny", 80, "--Nz", 48, "--Lx", 600.0, "--Ly", 600.0, "--Lz", 120.0,
    "--N", 5000, "--fx", 0, "--fy", 0, "--fz", 0, "--as", 1.0, "--ad0", -4.5, "--ad2", 0.0,
    "--lhy_mode", 0, "--init", "gas", "--init_sx", 100.0, "--init_sy", 100.0, "--init_sz", 12.0,
    "--max_iter", 800, "--tol_res", 1e-7, "--compute_sf", 0
]))

# Benchmark 4: Kwak et al. (2608.19180 Aug 2026) Electrostriction in round trap (21,21,48 Hz), N=1700
# At xi = 3.0 deg (ad2 = 5900, as = 1600 in Kwak Fig. 3b): check in-situ + 20 ms TOF!
# First compute ground state saved to psi, then run 20 ms TOF (we do ground state here and TOF right after)
for xi_lbl, as_v, ad2_v, lm in [("kwak_0p5", 2000.0, 1000.0, 1), ("kwak_3p0_Qp", 1600.0, 5900.0, 1), ("kwak_3p0_Re", 1600.0, 5900.0, 0)]:
    jobs.append((f"b4_{xi_lbl}", [
        "--Nx", 80, "--Ny", 80, "--Nz", 48, "--Lx", 36.0, "--Ly", 36.0, "--Lz", 18.0,
        "--N", 1700, "--fx", 21, "--fy", 21, "--fz", 48, "--as", as_v, "--ad0", 0, "--ad2", ad2_v,
        "--lhy_mode", lm, "--init", "gas", "--init_sx", 2.5, "--init_sy", 2.5, "--init_sz", 1.2,
        "--max_iter", 800, "--tol_res", 1e-8, "--compute_sf", 0,
        "--save_psi", f"./scratch_tmp/bench/b4_{xi_lbl}.bin"
    ]))

# Benchmark 5: Exploratory check at Columbia trap (15, 27, 53 Hz) vs tight-y trap (15, 100, 53 Hz), N=1200, xi=3.75 deg
# From step1: xi=3.75 -> as=1142.8, ad2=6931; xi=4.0 -> as=983.6, ad2=7390
for fy, xi_lbl, as_v, ad2_v in [(27.0, "3p75", 1142.8, 6931.0), (27.0, "4p00", 983.6, 7390.0),
                                 (100.0, "3p75", 1142.8, 6931.0), (100.0, "4p00", 983.6, 7390.0)]:
    Ly = 14.0 if fy < 50 else 8.0
    for seed_name in ["gas", "droplet", "array2", "array3"]:
        jobs.append((f"b5_fy{int(fy)}_xi{xi_lbl}_{seed_name}", [
            "--Nx", 96, "--Ny", 64, "--Nz", 48, "--Lx", 24.0, "--Ly", Ly, "--Lz", 10.0,
            "--N", 1200, "--fx", 15, "--fy", fy, "--fz", 53, "--as", as_v, "--ad0", 0, "--ad2", ad2_v,
            "--lhy_mode", 0, "--init", seed_name, "--init_sx", 3.5, "--init_sy", 1.8 if fy < 50 else 0.9, "--init_sz", 1.1,
            "--init_sep", 3.0, "--max_iter", 1000, "--tol_res", 1e-7
        ]))

print(f"Running {len(jobs)} benchmark jobs on 4 parallel workers...")
with ThreadPoolExecutor(max_workers=4) as ex:
    results = {d["tag"]: d for d in ex.map(lambda j: run_job(*j), jobs)}

# Now run 20 ms TOF on Kwak benchmark states (on 4 workers)
tof_jobs = []
for xi_lbl, as_v, ad2_v, lm in [("kwak_0p5", 2000.0, 1000.0, 1), ("kwak_3p0_Qp", 1600.0, 5900.0, 1), ("kwak_3p0_Re", 1600.0, 5900.0, 0)]:
    tof_jobs.append((f"b4_{xi_lbl}_tof20", [
        "--Nx", 80, "--Ny", 80, "--Nz", 48, "--Lx", 36.0, "--Ly", 36.0, "--Lz", 18.0,
        "--N", 1700, "--fx", 21, "--fy", 21, "--fz", 48, "--as", as_v, "--ad0", 0, "--ad2", ad2_v,
        "--lhy_mode", lm, "--init", "file", "--init_file", f"./scratch_tmp/bench/b4_{xi_lbl}.bin",
        "--mode", "tof", "--tof", 1, "--t_ms", 20.0, "--n_steps", 200, "--compute_sf", 0
    ]))
with ThreadPoolExecutor(max_workers=4) as ex:
    for d in ex.map(lambda j: run_job(*j), tof_jobs):
        results[d["tag"]] = d

# === Print Detailed Benchmark Comparison ===
HBAR, AMU, KB = 1.054571817e-34, 1.66053906660e-27, 1.380649e-23
M_NACS = 155.89 * AMU
E0_nK = (HBAR**2 / (M_NACS * 1e-12)) / KB * 1e9

print("\n=== BENCHMARK 1: Exact 3D Anisotropic Harmonic Oscillator (15, 27, 53 Hz) ===")
d = results["b1_ho"]
E_ho_exact_nK = 0.5 * HBAR * 2 * np.pi * (15 + 27 + 53) / KB * 1e9
sx_ex = np.sqrt(HBAR / (2 * M_NACS * 2 * np.pi * 15)) * 1e6
sy_ex = np.sqrt(HBAR / (2 * M_NACS * 2 * np.pi * 27)) * 1e6
sz_ex = np.sqrt(HBAR / (2 * M_NACS * 2 * np.pi * 53)) * 1e6
fs_rz_ex = 4 * sx_ex**2 * sy_ex**2 / (sx_ex**2 + sy_ex**2)**2
print(f"  E/N: num={d['E_per_N_nK']:.8f} nK vs exact={E_ho_exact_nK:.8f} nK (rel_err={abs(d['E_per_N_nK']-E_ho_exact_nK)/E_ho_exact_nK:.2e})")
print(f"  sig: num=({d['sig_x']:.6f},{d['sig_y']:.6f},{d['sig_z']:.6f}) vs exact=({sx_ex:.6f},{sy_ex:.6f},{sz_ex:.6f})")
print(f"  fs_rot_z: num={d['fs_rot_z']:.6f} vs exact Stringari={fs_rz_ex:.6f} (err={abs(d['fs_rot_z']-fs_rz_ex):.2e})")

print("\n=== BENCHMARK 2: Ciardi et al. (2606.30589 Fig. 6) xi=0 NaCs BEC (N=1200, as=2163 a0) ===")
omega_bar = 2 * np.pi * (15 * 27 * 53)**(1/3)
a_ho = np.sqrt(HBAR / (M_NACS * omega_bar))
as_m = 2163.0 * 5.29177210903e-11
mu_TF = 0.5 * HBAR * omega_bar * (15.0 * 1200.0 * as_m / a_ho)**(2/5)
E_TF_nK = (5.0 / 7.0) * mu_TF / KB * 1e9
for k in ["b2_ciardi_xi0_gpe", "b2_ciardi_xi0_egpe"]:
    d = results[k]
    print(f"  {k}: E/N = {d['E_per_N_nK']:.4f} nK (TF={E_TF_nK:.4f} nK), mu={d['mu']*E0_nK:.4f} nK, n_pk={d['n_peak']:.3f} um^-3, sig=({d['sig_x']:.3f},{d['sig_y']:.3f},{d['sig_z']:.3f}) um, res={d['res_norm']:.1e}")

print("\n=== BENCHMARK 3: Baillie (2510.04634 PRR 2026) Free-Space Droplets (N=5000, a_s=1) ===")
# Analytic thermodynamic limit (Baillie Eqs. 8 & 10) for eps_lim=3:
# Q5(0, sqrt3) = 5.0891 -> E/(N E0) = -50*pi^2*(2)^3 / (3*(64*5.0891)^2) = -0.01240, 1000*n_pk = 2.96
# Q5(-1.5, 0)  = 3.6156 -> E/(N E0) = -50*pi^2*(2)^3 / (3*(64*3.6156)^2) = -0.02457, 1000*n_pk = 5.86
for k, desc in [("b3_baillie_3c", "eps0=0, eps2=sqrt(3) [Baillie Fig 3c/4b,d,f]"),
                ("b3_baillie_3b", "eps0=-1.5, eps2=0    [Baillie Fig 3b/4a,c,e]")]:
    d = results[k]
    print(f"  {desc}:")
    print(f"    1000*E/N = {1000*d['E_per_N']:.4f}, 1000*n_pk = {1000*d['n_peak']:.4f}, sig=({d['sig_x']:.2f},{d['sig_y']:.2f},{d['sig_z']:.2f}), ly/lz={d['sig_y']/d['sig_z']:.4f}, edge={d['n_edge_ratio']:.1e}, res={d['res_norm']:.1e}")

print("\n=== BENCHMARK 4: Kwak et al. (2608.19180 Fig. 3c) Electrostriction (21,21,48 Hz, N=1700) ===")
for k in ["b4_kwak_0p5", "b4_kwak_3p0_Qp", "b4_kwak_3p0_Re"]:
    d0 = results[k]
    dt = results[k + "_tof20"]
    # Note: Kwak Fig. 3c plots Gaussian-convolved (3.5 um) 20 ms TOF aspect ratio!
    # Raw aspect ratio = sig_y / sig_x; with 3.5 um Gaussian PSF: sqrt(sig^2 + 3.5^2)
    # Wait: Kwak's 1/sqrt(e) radius IS sigma! (exp(-r^2/(2*sigma^2)) has 1/sqrt(e) at r=sigma!)
    ar_in = d0["sig_y"] / d0["sig_x"]
    ar_raw = dt["sig_y"] / dt["sig_x"]
    ar_conv = np.sqrt(dt["sig_y"]**2 + 3.5**2) / np.sqrt(dt["sig_x"]**2 + 3.5**2)
    print(f"  {k}: in-situ sig=({d0['sig_x']:.2f},{d0['sig_y']:.2f}) AR={ar_in:.3f} | 20ms TOF sig=({dt['sig_x']:.2f},{dt['sig_y']:.2f}) um, AR_raw={ar_raw:.3f}, AR_conv(3.5um)={ar_conv:.3f} (Kwak Fig 2c/3c ~1.0 for 0.5deg, ~1.8-2.0 for 3.0deg), pk={d0['n_peaks']}")

print("\n=== BENCHMARK 5: Exploratory Columbia (fy=27 Hz) vs Tight-y (fy=100 Hz) Multi-Seed Check (N=1200) ===")
for fy in [27, 100]:
    for xi_lbl in ["3p75", "4p00"]:
        print(f"  --- Trap (15, {fy}, 53) Hz, xi={xi_lbl.replace('p','.')} deg ---")
        for seed_name in ["gas", "droplet", "array2", "array3"]:
            d = results[f"b5_fy{fy}_xi{xi_lbl}_{seed_name}"]
            print(f"    seed={seed_name:7s}: E/N={d['E_per_N_nK']:+8.4f} nK | pk={d['n_peaks']} C={d['contrast']:.4f} | fs_tw={d['fs_twist']:.4f} fs_L1={d['fs_leggett_1d']:.4f} fs_rz={d['fs_rot_z']:.4f} | n_pk={d['n_peak']:6.2f} n*ad2^3={d['n_peak_ad2_3']:.3f} | res={d['res_norm']:.1e} dt={d['elapsed_s']:.1f}s")

with open("./step2_benchmarks.json", "w") as f:
    json.dump(results, f, indent=2)
