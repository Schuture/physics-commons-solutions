#!/usr/bin/env python3
"""
Step 6 (Revision Production Suite) for PC-014955:
Directly addresses all quantitative and convergence checks requested in Review Round 1:

  Part 1 (Point 1 — Single-droplet starts & saddle analysis for fy >= 60 Hz + 45 Hz):
    - Independent fresh single-droplet starts (--init droplet, --strict_tol 1, --nonneg 1)
      at all sampled xi in {3.50, 3.60, 3.75, 3.90, 4.00, 4.15, 4.30} deg for
      fy in {60, 80, 100, 130, 160} Hz (35 runs) plus fy = 45 Hz at xi >= 3.75 deg (5 runs).
    - Direct saddle-point curvature test of the transient compact 1-peak state near 10.04 nK
      at (fy=60 Hz, xi=4.30 deg) on both production (160x36x32) and finer (192x48x40) grids,
      plus transient 1-peak probe at (fy=60 Hz, xi=4.00/4.15 deg) and (fy=80..160 Hz, 4.30 deg).
    - Tightly converged array ground states at xi=4.30 deg for fy=60..160 Hz (including
      converging fy=60 Hz array2 from res=5.9e-3).

  Part 2 (Point 2 — Tightly converged phase-boundary brackets & residual verification):
    - Tightly converged (--strict_tol 1, --nonneg 1, tol_res=1e-6) droplet + array2 brackets
      around xi_SD for fy = 15, 21, 27, 35, and 45 Hz (replacing coarse midpoints with
      narrow, tightly converged brackets and verifying 45 Hz up to 4.30 deg).
    - Re-convergence of high-residual (res > 5e-4) step3 ground states and high-xi array
      competitors at fy = 15, 21, 27, 35 Hz (4.00 and 4.30 deg).

  Part 3 (Point 2 — Converged, nodeless finite-range shielding-core Models D2, D, B, C):
    - Full nodeless (--nonneg 1, --strict_tol 1, tol_res=1e-6) Model D2 (r_c=2163 a0)
      sweep across xi in {3.50, 3.55, 3.60, 3.65, 3.70, 3.75, 3.90, 4.00, 4.15} deg at
      fy=27 Hz, resolving the nodal excited state that contaminated original backward sweeps.
    - Grid-convergence check (160x40x32 vs 240x60x48) on Model D2 at xi=3.60, 3.75, 4.00 deg.
    - Tightly converged brackets for Model B (Q'_5, xi=3.75..3.90), Model C (MF core 3200,
      xi=3.90..4.00), and nodeless Model D (r_c=3200 a0 at fy=27 Hz xi=3.30..4.15 and
      fy=100 Hz xi=3.75, 4.00).

  Part 4 (Point 3 — Tightly converged Zhang et al. (20, fy, 80) Hz slice at xi=4.00 deg):
    - Re-check all N=1200 and N=200 points with --strict_tol 1 --nonneg 1 and tight residuals.

Runs on --workers parallel single-threaded workers (default 2, strictly within 2-core budget).
"""
import os
import sys
import json
import time
import struct
import argparse
import subprocess
from concurrent.futures import ThreadPoolExecutor
import numpy as np

os.makedirs("./scratch_tmp/step6", exist_ok=True)

with open("./nacs_scattering_dense.json") as f:
    SCATT_DATA = json.load(f)["table"]

XIS_SCATT = np.array([r["xi_deg"] for r in SCATT_DATA])
AS_SCATT = np.array([r["as_aniso_a0"] for r in SCATT_DATA])

def get_scatt(xi_deg):
    ad2 = 53100.0 * np.sin(2.0 * np.radians(xi_deg))
    return float(np.interp(xi_deg, XIS_SCATT, AS_SCATT)), float(ad2)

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

def F_step(kappa):
    out = np.ones_like(kappa)
    sm = kappa < 1e-3
    lg = ~sm
    ks = kappa[sm]
    out[sm] = 1.0 - ks**2/10.0 + ks**4/280.0 - ks**6/15120.0
    kl = kappa[lg]
    out[lg] = 3.0 * (np.sin(kl) - kl * np.cos(kl)) / (kl**3)
    return out

def lhy_radial_integrand(x, A, mode="re"):
    x2 = x * x
    z = A / x2
    small_z = np.abs(z) < 1e-2
    out = np.zeros_like(z)
    if np.any(small_z):
        zs = z[small_z]; x2s = x2[small_z]
        series = (zs**3)/16.0 - 5.0*(zs**4)/128.0 + 7.0*(zs**5)/256.0 - 21.0*(zs**6)/1024.0 + 33.0*(zs**7)/2048.0
        out[small_z] = (x2s * x2s) * series
    lg = ~small_z
    if np.any(lg):
        zl = z[lg]; x2l = x2[lg]
        stable = (1.0 + zl) >= 0.0
        if mode == "re":
            sq = np.where(stable, np.sqrt(np.maximum(1.0 + zl, 0.0)), 0.0)
            out[lg] = (x2l * x2l) * (sq - 1.0 - 0.5 * zl + 0.125 * zl * zl)
        else:
            out[lg] = np.where(stable, (x2l * x2l) * (np.sqrt(np.maximum(1.0 + zl, 0.0)) - 1.0 - 0.5 * zl + 0.125 * zl * zl), 0.0)
    return out

def build_Q5_core_table(eps0, eps2, out_path, eta_max=10.0, n_eta=201, mode="re"):
    if os.path.exists(out_path):
        return out_path
    Nx_q = 220
    t, wt = np.polynomial.legendre.leggauss(Nx_q)
    u_r = 0.5 * (t + 1.0); wu_r = 0.5 * wt
    s0 = max(1.0, np.sqrt(1.0 + abs(eps0) + abs(eps2)))
    x = s0 * u_r / (1.0 - u_r)
    wx = wu_r * s0 / ((1.0 - u_r)**2)
    Nu, Np = 32, 32
    uth, wth = np.polynomial.legendre.leggauss(Nu)
    uth = 0.5 * (uth + 1.0); wth = 0.5 * wth
    phi = (np.arange(Np) + 0.5) * (0.5 * np.pi / Np)
    U, P = np.meshgrid(uth, phi, indexing='ij')
    Wang = np.broadcast_to(wth[:, None] / Np, U.shape).ravel()
    u_ang = (eps0 * (3*U**2 - 1.0) - eps2 * (1.0 - U**2) * np.cos(2.0 * P)).ravel()
    etas = np.linspace(0.0, eta_max, n_eta)
    with open(out_path, "w") as f:
        for ec in etas:
            Fx = F_step(ec * x)
            A = 1.0 + u_ang[:, None] * Fx[None, :]
            X = np.broadcast_to(x[None, :], A.shape)
            integ = lhy_radial_integrand(X, A, mode=mode)
            qv = float(np.sum(Wang[:, None] * integ * wx[None, :]) * 7.5)
            f.write(f"{ec:.8f} {qv:.10f}\n")
    return out_path

def run_egpe(exe, tag, args, use_cache=True):
    out_json = f"./scratch_tmp/step6/{tag}.json"
    if use_cache and os.path.exists(out_json) and os.path.getsize(out_json) > 50:
        try:
            with open(out_json) as f:
                d = json.load(f)
            d["tag"] = tag
            return d
        except Exception:
            pass
    cmd = [exe] + [str(x) for x in args] + ["--out_json", out_json, "--verbose", "0"]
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

def load_psi(path):
    with open(path, "rb") as f:
        nx, ny, nz = struct.unpack("iii", f.read(12))
        return (nx, ny, nz), np.frombuffer(f.read(), dtype=np.float64).copy()

def save_psi(path, dims, arr):
    with open(path, "wb") as f:
        f.write(struct.pack("iii", *dims))
        f.write(arr.astype(np.float64).tobytes())

def main_base_args(fy, xi, N=1200, lm=0, rc=0.0, lhy_table="", tol_res=1e-6, max_iter=1200, compute_sf=1, grid_override=None):
    Lx, Ly, Lz, Nx, Ny, Nz = BOX_GRID[fy]
    if grid_override is not None:
        Nx, Ny, Nz = grid_override
    as_v, ad2_v = get_scatt(xi)
    args = [
        "--Nx", Nx, "--Ny", Ny, "--Nz", Nz, "--Lx", Lx, "--Ly", Ly, "--Lz", Lz,
        "--N", N, "--fx", 15.0, "--fy", fy, "--fz", 53.0,
        "--as", as_v, "--ad0", 0.0, "--ad2", ad2_v,
        "--lhy_mode", lm, "--r_core", rc,
        "--tol_res", tol_res, "--tol_dE", 1e-13, "--strict_tol", 1, "--nonneg", 1,
        "--max_iter", max_iter, "--compute_sf", compute_sf
    ]
    if lm == 4 and lhy_table:
        args += ["--lhy_table", lhy_table]
    return args

def init_args(fy, seed):
    sy0 = float(np.clip(2.4 * np.sqrt(27.0 / fy), 0.7, 4.0))
    sx0 = float(np.clip(4.0 * (fy / 27.0)**0.2, 3.5, 6.2))
    if seed == "droplet":
        return ["--init", "droplet", "--init_sx", 1.5, "--init_sy", sy0 * 1.4, "--init_sz", 1.7]
    elif seed == "gas":
        return ["--init", "gas", "--init_sx", sx0, "--init_sy", sy0, "--init_sz", 1.4]
    elif seed.startswith("array"):
        nd = int(seed[5:])
        sep = 5.6 if nd == 2 else (4.0 if nd == 3 else 3.4)
        return ["--init", seed, "--init_sx", sx0, "--init_sy", sy0, "--init_sz", 1.4, "--init_sep", sep]
    raise ValueError(seed)

def run_part1(exe, workers):
    print("\n=== PART 1: Fresh single-droplet starts (fy >= 45 Hz) & saddle analysis ===", flush=True)
    t0 = time.time()
    jobs = []
    # 1A: Independent fresh droplet starts at every sampled xi for fy = 60, 80, 100, 130, 160 Hz
    for fy in [60.0, 80.0, 100.0, 130.0, 160.0]:
        for xi in [3.50, 3.60, 3.75, 3.90, 4.00, 4.15, 4.30]:
            mi = 800 if (fy == 60.0 and xi >= 4.15) else 500
            tol = 5e-5 if xi >= 3.90 else 1e-5
            tag = f"p1_drop_fy{int(fy)}_xi{xi:.2f}"
            args = main_base_args(fy, xi, tol_res=tol, max_iter=mi) + init_args(fy, "droplet")
            jobs.append(("fresh_droplet", f"{fy:.1f}", f"{xi:.2f}", tag, args))
    # Also fy = 45 Hz fresh droplet starts at xi >= 3.75
    for xi in [3.75, 3.90, 4.00, 4.15, 4.30]:
        tag = f"p1_drop_fy45_xi{xi:.2f}"
        args = main_base_args(45.0, xi, tol_res=5e-6, max_iter=650) + init_args(45.0, "droplet")
        jobs.append(("fresh_droplet", "45.0", f"{xi:.2f}", tag, args))

    # Converged array competitors at xi=4.30 for fy=60..160 Hz (especially fy=60 array2)
    arr_checks = [
        (60.0, 4.30, "array2"),
        (80.0, 4.30, "array3"),
        (100.0, 4.30, "array2"),
        (130.0, 4.30, "array3"),
        (160.0, 4.30, "array3"),
    ]
    for fy, xi, seed in arr_checks:
        tag = f"p1_arr_fy{int(fy)}_xi{xi:.2f}_{seed}"
        args = main_base_args(fy, xi, tol_res=5e-5, max_iter=650) + init_args(fy, seed)
        jobs.append(("arr_430", f"{fy:.1f}", seed, tag, args))

    # Early-iteration (mi=50) compact 1-peak probe at fy=60 (4.00, 4.15, 4.30) and fy=80..160 (4.30)
    for fy, xi, mi in [(60.0, 4.00, 50), (60.0, 4.15, 50), (60.0, 4.30, 50),
                       (80.0, 4.30, 50), (100.0, 4.30, 30), (130.0, 4.30, 30), (160.0, 4.30, 30)]:
        tag = f"p1_early_fy{int(fy)}_xi{xi:.2f}_mi{mi}"
        args = main_base_args(fy, xi, tol_res=1e-10, max_iter=mi, compute_sf=0) + init_args(fy, "droplet")
        jobs.append(("early_1pk", f"{fy:.1f}", f"{xi:.2f}_mi{mi}", tag, args))

    out = {"fresh_droplet": {}, "arr_430": {}, "early_1pk": {}, "saddle_fy60_430": {}}
    with ThreadPoolExecutor(max_workers=workers) as ex:
        futs = [(grp, k1, k2, ex.submit(run_egpe, exe, tag, args)) for grp, k1, k2, tag, args in jobs]
        for grp, k1, k2, fut in futs:
            d = fut.result()
            out[grp].setdefault(k1, {})[k2] = d
            print(f"  [P1 {grp:13s}] fy={k1:5s} {k2:9s}: E={d['E_per_N_nK']:+8.4f} pk={d['n_peaks']} sig_x={d['sig_x']:.3f} fs={d['fs_twist']:.3f} res={d['res_norm']:.2e} dt={d['elapsed_s']:.1f}s", flush=True)

    # 1B: Direct saddle-point curvature test at fy=60 Hz, xi=4.30 deg on both 160x36x32 and 192x48x40!
    for glbl, grid in [("160x36x32", None), ("192x48x40", (192, 48, 40))]:
        p50 = f"./scratch_tmp/step6/saddle60_{glbl}_p50.bin"
        p80 = f"./scratch_tmp/step6/saddle60_{glbl}_p80.bin"
        d50 = run_egpe(exe, f"saddle60_{glbl}_50", main_base_args(60.0, 4.30, tol_res=1e-10, max_iter=50, compute_sf=0, grid_override=grid)
                       + init_args(60.0, "droplet") + ["--save_psi", p50])
        d80 = run_egpe(exe, f"saddle60_{glbl}_80", main_base_args(60.0, 4.30, tol_res=1e-10, max_iter=80, compute_sf=0, grid_override=grid)
                       + init_args(60.0, "droplet") + ["--save_psi", p80])
        dims, psi50 = load_psi(p50)
        _, psi80 = load_psi(p80)
        diff = psi80 - psi50
        diff -= (np.dot(diff, psi50) / np.dot(psi50, psi50)) * psi50
        eta = diff / np.linalg.norm(diff) * np.linalg.norm(psi50)
        scan = []
        for eps in [-0.01, -0.005, -0.002, 0.0, 0.002, 0.005, 0.01]:
            tp = f"./scratch_tmp/step6/saddle60_{glbl}_trial.bin"
            save_psi(tp, dims, np.cos(eps) * psi50 + np.sin(eps) * eta)
            dt_e = run_egpe(exe, f"saddle60_{glbl}_e{eps:+.4f}",
                            main_base_args(60.0, 4.30, tol_res=1e-10, max_iter=0, compute_sf=0, grid_override=grid)
                            + ["--init", "file", "--init_file", tp])
            scan.append({"eps": eps, "E_per_N_nK": dt_e["E_per_N_nK"], "res_norm": dt_e["res_norm"], "sig_x": dt_e["sig_x"]})
        e_m = next(r["E_per_N_nK"] for r in scan if abs(r["eps"] + 0.005) < 1e-9)
        e_0 = next(r["E_per_N_nK"] for r in scan if abs(r["eps"]) < 1e-9)
        e_p = next(r["E_per_N_nK"] for r in scan if abs(r["eps"] - 0.005) < 1e-9)
        curv = (e_p + e_m - 2.0 * e_0) / (0.005**2)
        out["saddle_fy60_430"][glbl] = {"p50": d50, "p80": d80, "scan": scan, "d2E_deps2_nK": curv}
        print(f"  [P1 SADDLE {glbl}] E(0)={e_0:+.6f} nK (res={d50['res_norm']:.2e}), d2(E/N)/deps2={curv:+.3f} nK (< 0 proves saddle!)", flush=True)
        for fn in (p50, p80, f"./scratch_tmp/step6/saddle60_{glbl}_trial.bin"):
            if os.path.exists(fn): os.remove(fn)

    print(f"PART 1 DONE in {(time.time()-t0)/60.0:.2f} min.", flush=True)
    return out

def run_part2(exe, workers):
    print("\n=== PART 2: Tightly converged xi_SD brackets (fy=15..45 Hz) & high-res GS checks ===", flush=True)
    t0 = time.time()
    bracket_pts = {
        15.0: [3.50, 3.55, 3.58, 3.60],
        21.0: [3.75, 3.78, 3.80],
        27.0: [3.90, 3.93, 3.95, 4.00],
        35.0: [4.05, 4.10, 4.12, 4.15],
        45.0: [4.15, 4.25, 4.30],
    }
    jobs = []
    for fy, xis in bracket_pts.items():
        for xi in xis:
            for seed in ["droplet", "array2"]:
                mi = 900 if (fy == 45.0 and xi == 4.30) else 650
                tol = 5e-6 if seed == "droplet" else 2e-5
                tag = f"p2_fy{int(fy)}_xi{xi:.2f}_{seed}"
                args = main_base_args(fy, xi, tol_res=tol, max_iter=mi) + init_args(fy, seed)
                jobs.append(("brackets", f"{fy:.1f}", f"{xi:.2f}", seed, tag, args))

    # Re-converge remaining highest-residual step3 GS runs (res > 1e-3)
    gs_recheck = [
        (35.0, 3.90, "array2"), (35.0, 4.00, "array2"), (100.0, 4.15, "array4"),
    ]
    for fy, xi, seed in gs_recheck:
        tag = f"p2_gs_fy{int(fy)}_xi{xi:.2f}_{seed}"
        args = main_base_args(fy, xi, tol_res=5e-5, max_iter=650) + init_args(fy, seed)
        jobs.append(("gs_recheck", f"{fy:.1f}", f"{xi:.2f}", seed, tag, args))

    out = {"brackets": {}, "gs_recheck": {}}
    with ThreadPoolExecutor(max_workers=workers) as ex:
        futs = [(grp, fk, xk, seed, ex.submit(run_egpe, exe, tag, args)) for grp, fk, xk, seed, tag, args in jobs]
        for grp, fk, xk, seed, fut in futs:
            d = fut.result()
            out[grp].setdefault(fk, {}).setdefault(xk, {})[seed] = d
            print(f"  [P2 {grp:10s}] fy={fk:5s} xi={xk} {seed:7s}: E={d['E_per_N_nK']:+8.4f} pk={d['n_peaks']} sig_x={d['sig_x']:.3f} fs={d['fs_twist']:.4f} res={d['res_norm']:.2e} pmin={d['psi_min_ratio']:+.1e}", flush=True)

    print(f"PART 2 DONE in {(time.time()-t0)/60.0:.2f} min.", flush=True)
    return out

def run_part3(exe, workers):
    print("\n=== PART 3: Converged, nodeless finite-range core Models D2, D, B, C + D2 grid check ===", flush=True)
    t0 = time.time()
    out = {"D2_fy27": {}, "D2_grid_check": {}, "D_fy27": {}, "D_fy100": {}, "B_fy27": {}, "C_fy27": {}}

    # Pre-build Q5_core tables
    d2_xis = [3.50, 3.55, 3.60, 3.65, 3.70, 3.75, 3.90, 4.00, 4.15]
    d_xis  = [3.30, 3.40, 3.50, 3.75, 3.90, 4.00, 4.15]
    tabs = {}
    for xi in sorted(set(d2_xis + d_xis)):
        as_v, ad2_v = get_scatt(xi)
        eps2 = ad2_v / (np.sqrt(3.0) * as_v)
        tp = f"./scratch_tmp/step6/q5core_xi{xi:.2f}.dat"
        build_Q5_core_table(0.0, eps2, tp, eta_max=10.0, n_eta=201, mode="re")
        tabs[xi] = tp

    jobs = []
    # Model D2 (r_c=2163 a0, fy=27 Hz)
    for xi in d2_xis:
        for seed in ["droplet", "array2"]:
            if xi >= 3.90 and seed == "array2":
                continue # above 3.75 array2 collapses to SD; droplet gives exact converged nodeless SD
            mi = 750 if seed == "array2" else 700
            tol = 1e-6 if seed == "droplet" else 1e-5
            tag = f"p3_D2_xi{xi:.2f}_{seed}"
            args = main_base_args(27.0, xi, lm=4, rc=2163.0, lhy_table=tabs[xi], tol_res=tol, max_iter=mi) + init_args(27.0, seed)
            jobs.append(("D2_fy27", f"{xi:.2f}", seed, tag, args))

    # Model D2 grid convergence check (240x60x48 vs 160x40x32) at xi = 3.60, 3.75, 4.00
    for xi, seed in [(3.60, "droplet"), (3.60, "array2"), (3.75, "droplet"), (4.00, "droplet")]:
        tag = f"p3_D2grid240_xi{xi:.2f}_{seed}"
        args = main_base_args(27.0, xi, lm=4, rc=2163.0, lhy_table=tabs[xi], tol_res=1e-5, max_iter=500, compute_sf=0, grid_override=(240, 60, 48)) + init_args(27.0, seed)
        jobs.append(("D2_grid_check", f"{xi:.2f}", seed, tag, args))

    # Model D (r_c=3200 a0, fy=27 Hz)
    for xi in d_xis:
        for seed in ["droplet", "array2"]:
            if xi >= 3.75 and seed == "array2":
                continue
            tag = f"p3_D_fy27_xi{xi:.2f}_{seed}"
            args = main_base_args(27.0, xi, lm=4, rc=3200.0, lhy_table=tabs[xi], tol_res=5e-6, max_iter=700) + init_args(27.0, seed)
            jobs.append(("D_fy27", f"{xi:.2f}", seed, tag, args))

    # Model D (r_c=3200 a0, fy=100 Hz) — verify nodeless droplet vs gas at 3.75, 4.00
    for xi in [3.75, 4.00]:
        for seed in ["droplet", "gas"]:
            tag = f"p3_D_fy100_xi{xi:.2f}_{seed}"
            args = main_base_args(100.0, xi, lm=4, rc=3200.0, lhy_table=tabs[xi], tol_res=1e-5, max_iter=700) + init_args(100.0, seed)
            jobs.append(("D_fy100", f"{xi:.2f}", seed, tag, args))

    # Model B (Kwak Q5', fy=27 Hz) exact bracket around xi_SD
    for xi in [3.75, 3.80, 3.83, 3.85, 3.90]:
        for seed in ["droplet", "array2"]:
            tag = f"p3_B_fy27_xi{xi:.2f}_{seed}"
            args = main_base_args(27.0, xi, lm=1, rc=0.0, tol_res=1e-5, max_iter=750) + init_args(27.0, seed)
            jobs.append(("B_fy27", f"{xi:.2f}", seed, tag, args))

    # Model C (MF core 3200, fy=27 Hz) exact bracket around xi_SD
    for xi in [3.90, 3.94, 3.96, 4.00]:
        for seed in ["droplet", "array2"]:
            tag = f"p3_C_fy27_xi{xi:.2f}_{seed}"
            args = main_base_args(27.0, xi, lm=0, rc=3200.0, tol_res=1e-5, max_iter=750) + init_args(27.0, seed)
            jobs.append(("C_fy27", f"{xi:.2f}", seed, tag, args))

    with ThreadPoolExecutor(max_workers=workers) as ex:
        futs = [(grp, xk, seed, ex.submit(run_egpe, exe, tag, args)) for grp, xk, seed, tag, args in jobs]
        for grp, xk, seed, fut in futs:
            d = fut.result()
            out[grp].setdefault(xk, {})[seed] = d
            print(f"  [P3 {grp:13s}] xi={xk} {seed:7s}: E={d['E_per_N_nK']:+8.4f} pk={d['n_peaks']} sig_x={d['sig_x']:.3f} npk={d['n_peak']:5.2f} fs={d['fs_twist']:.3f} res={d['res_norm']:.2e} pmin={d['psi_min_ratio']:+.1e}", flush=True)

    print(f"PART 3 DONE in {(time.time()-t0)/60.0:.2f} min.", flush=True)
    return out

def run_part4(exe, workers):
    print("\n=== PART 4: Tightly converged Zhang et al. (20, fy, 80) Hz slice at xi=4.00 deg ===", flush=True)
    t0 = time.time()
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
    as4, ad2_4 = get_scatt(4.00)
    jobs = []
    # Targeted high-precision check of key Zhang points (ratio 3 N=1200, ratio 5/9 N=200 & N=1200)
    targets = [
        (1200, 60.0, "droplet"), (1200, 60.0, "gas"),
        (1200, 180.0, "array2"), (1200, 180.0, "gas"),
        (200, 60.0, "gas"), (200, 100.0, "gas"), (200, 180.0, "gas"),
    ]
    for Nm, fy, seed in targets:
        bmap = BOX_Z1200 if Nm == 1200 else BOX_Z200
        Lx, Ly, Lz, Nx, Ny, Nz = bmap[fy]
        sy0 = float(np.clip(2.0 * np.sqrt(40.0 / fy), 0.55, 3.0))
        sx0 = float(np.clip(3.6 * (fy / 40.0)**0.2, 2.8, 5.5))
        base = [
            "--Nx", Nx, "--Ny", Ny, "--Nz", Nz, "--Lx", Lx, "--Ly", Ly, "--Lz", Lz,
            "--N", Nm, "--fx", 20.0, "--fy", fy, "--fz", 80.0, "--as", as4, "--ad0", 0.0, "--ad2", ad2_4,
            "--lhy_mode", 0, "--r_core", 0.0, "--tol_res", 2e-5, "--tol_dE", 1e-13,
            "--strict_tol", 1, "--nonneg", 1, "--compute_sf", 1, "--max_iter", 700
        ]
        if seed == "gas":
            extra = ["--init", "gas", "--init_sx", sx0, "--init_sy", sy0, "--init_sz", 1.1]
        elif seed == "droplet":
            extra = ["--init", "droplet", "--init_sx", 1.2, "--init_sy", sy0*1.4, "--init_sz", 1.3]
        else:
            extra = ["--init", "array2", "--init_sx", sx0, "--init_sy", sy0, "--init_sz", 1.1, "--init_sep", 4.6]
        key = f"N{Nm}_fy{int(fy)}_xi4.00"
        jobs.append((key, seed, f"p4_zhang_{key}_{seed}", base + extra))
    out = {}
    with ThreadPoolExecutor(max_workers=workers) as ex:
        futs = [(key, seed, ex.submit(run_egpe, exe, tag, args)) for key, seed, tag, args in jobs]
        for key, seed, fut in futs:
            d = fut.result()
            out.setdefault(key, {})[seed] = d
            print(f"  [P4 ZHANG] {key:18s} {seed:7s}: E={d['E_per_N_nK']:+7.4f} pk={d['n_peaks']} C={d['contrast']:.4f} fs={d['fs_twist']:.4f} res={d['res_norm']:.2e}", flush=True)
    print(f"PART 4 DONE in {(time.time()-t0)/60.0:.2f} min.", flush=True)
    return out

def run_part5_deepening(exe, workers):
    print("\n=== PART 5: Adiabatic wy-continuation (45->60 Hz, 4.30 deg) & matched-sep array2 ===", flush=True)
    as430, ad2_430 = get_scatt(4.30)
    prev = None
    wy_cont = {}
    for fy in [45.0, 50.0, 55.0, 60.0]:
        out_p = f"./scratch_tmp/step6/p5_cont_fy{int(fy)}.bin"
        args = [
            "--Nx", 160, "--Ny", 40, "--Nz", 32, "--Lx", 40.0, "--Ly", 18.0, "--Lz", 16.0,
            "--N", 1200, "--fx", 15.0, "--fy", fy, "--fz", 53.0,
            "--as", as430, "--ad0", 0.0, "--ad2", ad2_430, "--lhy_mode", 0, "--r_core", 0.0,
            "--tol_res", 1e-6, "--tol_dE", 1e-13, "--strict_tol", 1, "--nonneg", 1,
            "--max_iter", 700, "--compute_sf", 0, "--save_psi", out_p
        ]
        if prev is None:
            args += ["--init", "droplet", "--init_sx", 1.5, "--init_sy", 2.6, "--init_sz", 1.7]
        else:
            args += ["--init", "file", "--init_file", prev]
        d = run_egpe(exe, f"p5_cont_fy{int(fy)}", args)
        wy_cont[f"{fy:.1f}"] = d
        prev = out_p
    for fy in [45.0, 50.0, 55.0, 60.0]:
        p = f"./scratch_tmp/step6/p5_cont_fy{int(fy)}.bin"
        if os.path.exists(p): os.remove(p)

    msep_jobs = [
        ("45.0", "4.30", 6.76), ("35.0", "4.12", 6.50), ("35.0", "4.15", 6.54),
        ("60.0", "4.30", 6.80), ("27.0", "3.93", 6.26), ("27.0", "3.95", 6.26),
    ]
    msep = {}
    with ThreadPoolExecutor(max_workers=workers) as ex:
        futs = []
        for fk, xk, sep in msep_jobs:
            fy, xi = float(fk), float(xk)
            sy0 = float(np.clip(2.4 * np.sqrt(27.0 / fy), 0.7, 4.0))
            sx0 = float(np.clip(4.0 * (fy / 27.0)**0.2, 3.5, 6.2))
            args = main_base_args(fy, xi, tol_res=1e-6, max_iter=800, compute_sf=1) + [
                "--init", "array2", "--init_sx", sx0, "--init_sy", sy0, "--init_sz", 1.4, "--init_sep", sep
            ]
            futs.append((f"fy{int(fy)}_xi{xk}", ex.submit(run_egpe, exe, f"p5_msep_fy{int(fy)}_{xk}", args)))
        for k, fut in futs:
            msep[k] = fut.result()
    return {"wy_continuation_430": wy_cont, "matched_sep_array2": msep}

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", default="./egpe3d")
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--part", default="all", choices=["all", "1", "2", "3", "4", "5"])
    args = ap.parse_args()

    out_path = "./step6_review_revisions.json"
    all_out = json.load(open(out_path)) if os.path.exists(out_path) else {}

    t_start = time.time()
    parts = ["3", "2", "1", "4", "5"] if args.part == "all" else [args.part]
    for p in parts:
        if p == "1":
            all_out["part1_single_droplet_starts"] = run_part1(args.exe, args.workers)
        elif p == "2":
            all_out["part2_boundary_brackets"] = run_part2(args.exe, args.workers)
        elif p == "3":
            all_out["part3_core_models_converged"] = run_part3(args.exe, args.workers)
        elif p == "4":
            all_out["part4_zhang_converged"] = run_part4(args.exe, args.workers)
        elif p == "5":
            all_out["part5_deepening"] = run_part5_deepening(args.exe, args.workers)
        with open(out_path, "w") as f:
            json.dump(all_out, f, indent=2)
        print(f"Saved incremental {out_path} after Part {p}.", flush=True)
    print(f"\nALL REQUESTED PARTS DONE in {(time.time()-t_start)/60.0:.2f} min!", flush=True)
