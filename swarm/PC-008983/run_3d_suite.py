#!/usr/bin/env python3
"""
Fast, Converged 3D Geometry Comparison Suite (64^3 -> 96^3) for PC-008983:
Compares five strictly divergence-free, initially non-reversed (dBx=0), non-constant-|B|
3D transversely localized outward Alfvenic flux-tube geometries at IDENTICAL initial peak amplitude
max(|dB|/B0) = sqrt(2)*A0 and parallel wavenumber k_par0 = 1:
  1. geom_3d_ribbon         : Quasi-2D planar sheet / ribbon (ell_z / ell_y = 2.5, dominant dBz out of Parker plane)
  2. geom_3d_axisym         : Axisymmetric cylindrical torsional Alfven flux tube (azimuthal B_phi ring; orientation-invariant)
  3. geom_3d_iso            : Transversely isotropic 3D dipole shear-Alfven flux tube (dominant dBz out of Parker plane)
  4. geom_3d_ribbon_inplane : 90-deg x-rotated planar ribbon (dominant dBy IN the Parker-spiral (x,y) plane)
  5. geom_3d_iso_inplane    : 90-deg x-rotated isotropic dipole (dominant dBy IN the Parker-spiral (x,y) plane)
Runs:
  - 3D-A (64^3): Radial (psi0=0) vs Parker spiral (psi0=10, beta0=0.50 & 2.50) across ribbon/axisym/iso (9 runs)
  - 3D-B (96^3): Convergence & headline verification one resolution step beyond 64^3 at psi0=10, beta0=0.50 (3 runs)
  - 3D-C (64^3): In-plane polarization controls (ribbon_inplane & iso_inplane) at psi0=10, beta0=0.50 (2 runs)
Strictly uses <= 4 cores (--threads 4).
Pass --only-inplane-and-init to reuse existing 12 rows in data/suite_3d.csv, backfill exact init_theta/init_A_rms,
and append the 2 in-plane polarization control runs cleanly.
"""
import subprocess, json, os, sys, time, math
import pandas as pd

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
BIN = os.path.join(SCRIPT_DIR, "ebm_mhd")
OUT_DIR = os.path.join(SCRIPT_DIR, "data")
TMP_DIR = os.path.join(os.environ.get("TMPDIR", ".tmp"), "ebm_runs_3d")
os.makedirs(OUT_DIR, exist_ok=True)
os.makedirs(TMP_DIR, exist_ok=True)

def run_ebm(tag, args, threads=2):
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(threads)
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    cmd = [BIN] + [str(a) for a in args] + ["--threads", str(threads)]
    t0 = time.time()
    try:
        out = subprocess.check_output(cmd, env=env, text=True, stderr=subprocess.STDOUT)
    except subprocess.CalledProcessError as e:
        out = e.output
    dt = time.time() - t0
    for line in out.splitlines():
        if line.startswith("SUMMARY: "):
            d = json.loads(line[len("SUMMARY: "):])
            d["tag"] = tag
            d["wall_s"] = round(dt, 2)
            print(f"  [{tag:42s}] {dt:5.1f}s ok={str(d['ok']):5s} th0={d.get('init_theta',0):5.2f} A0rms={d.get('init_A_rms',0):.4f} thMax={d['peak_theta']:6.2f} aPk={d['a_peak']:5.2f} aOn={d['a_onset90']:5.2f} f90={d['peak_fsb90']:.5f} CBpk={d['CB_peak']:.3f} scPk={d['sc_peak']:+.3f}", flush=True)
            return d
    print(f"  [{tag:42s}] FAILED ({dt:.1f}s): {out[-180:]}", flush=True)
    return {"tag": tag, "ok": False, "wall_s": round(dt, 2)}

t_all = time.time()
L3 = 2.0 * math.pi
geoms = ["geom_3d_ribbon", "geom_3d_axisym", "geom_3d_iso"]
inplane_geoms = ["geom_3d_ribbon_inplane", "geom_3d_iso_inplane"]
adot = 0.30  # WKB eps0 = 0.30 (since k_par0 = 1)
aend = 5.5   # t_end = 15.0 (fast, clean peak!)
only_inplane = "--only-inplane-and-init" in sys.argv

if only_inplane:
    df_existing = pd.read_csv(f"{OUT_DIR}/suite_3d.csv")
    df_existing = df_existing[~df_existing["geom"].isin(["ribbon_inplane", "iso_inplane"])].copy()
    print("=== Backfilling exact init_theta & init_A_rms for existing 12 rows (t_end=0 probes) ===", flush=True)
    init_cache = {}
    for _, row in df_existing.iterrows():
        key = (row["geom"], float(row["A0"]), float(row["beta0"]), float(row["psi0"]), int(row["N"]))
        if key not in init_cache:
            gic = "geom_3d_" + row["geom"]
            N = int(row["N"])
            r0 = run_ebm(f"init_{row['geom']}_p{int(row['psi0'])}_N{N}", [
                "--dim", 3, "--Nx", N, "--Ny", N, "--Nz", N,
                "--Lx", L3, "--Ly", L3, "--Lz", L3,
                "--beta0", float(row["beta0"]), "--psi0", float(row["psi0"]),
                "--a_dot", adot, "--a_end", 1.0,
                "--ic", gic, "--k_pkt", 1, "--A0", float(row["A0"]),
                "--wpar", 100.0, "--wperp", 0.55, "--ribbon_ar", 2.5,
                "--nu2", 0.0, "--nu4", 1.5e-2, "--cfl", 0.35, "--diag_every", 1
            ], threads=2)
            init_cache[key] = (r0["init_theta"], r0["init_A_rms"])
    df_existing["init_theta"] = [init_cache[(r["geom"], float(r["A0"]), float(r["beta0"]), float(r["psi0"]), int(r["N"]))][0] for _, r in df_existing.iterrows()]
    df_existing["init_A_rms"] = [init_cache[(r["geom"], float(r["A0"]), float(r["beta0"]), float(r["psi0"]), int(r["N"]))][1] for _, r in df_existing.iterrows()]
    rows = df_existing.to_dict("records")
else:
    rows = []
    print("=== 3D-A: 64^3 Geometry x Parker-Spiral x Beta Matrix ===", flush=True)
    cases_64 = [
        ("rad_A0.85_b0.50",  0.85, 0.50,  0.0),
        ("pk10_A0.85_b0.50", 0.85, 0.50, 10.0),
        ("pk10_A0.85_b2.50", 0.85, 2.50, 10.0),
    ]
    for clabel, A0, b0, psi0 in cases_64:
        for gic in geoms:
            tag = f"3d_{gic[8:]}_{clabel}_N64"
            r = run_ebm(tag, [
                "--dim", 3, "--Nx", 64, "--Ny", 64, "--Nz", 64,
                "--Lx", L3, "--Ly", L3, "--Lz", L3,
                "--beta0", b0, "--psi0", psi0, "--a_dot", adot, "--a_end", aend,
                "--ic", gic, "--k_pkt", 1, "--A0", A0, "--wpar", 100.0, "--wperp", 0.55, "--ribbon_ar", 2.5,
                "--nu2", 0.0, "--nu4", 1.5e-2, "--cfl", 0.35, "--diag_every", 20,
                "--out_ts", f"{TMP_DIR}/{tag}_ts.csv"
            ])
            r.update({"study": "3D-A_N64", "geom": gic[8:], "case": clabel, "N": 64})
            rows.append(r)
            pd.DataFrame(rows).to_csv(f"{OUT_DIR}/suite_3d.csv", index=False)

    print("\n=== 3D-B: 96^3 Convergence Verification (one full step beyond 64^3) ===", flush=True)
    for gic in geoms:
        tag = f"3d_{gic[8:]}_pk10_A0.85_b0.50_N96"
        r = run_ebm(tag, [
            "--dim", 3, "--Nx", 96, "--Ny", 96, "--Nz", 96,
            "--Lx", L3, "--Ly", L3, "--Lz", L3,
            "--beta0", 0.50, "--psi0", 10.0, "--a_dot", adot, "--a_end", aend,
            "--ic", gic, "--k_pkt", 1, "--A0", 0.85, "--wpar", 100.0, "--wperp", 0.55, "--ribbon_ar", 2.5,
            "--nu2", 0.0, "--nu4", 1.5e-2, "--cfl", 0.35, "--diag_every", 20,
            "--out_ts", f"{TMP_DIR}/{tag}_ts.csv"
        ])
        r.update({"study": "3D-B_N96_conv", "geom": gic[8:], "case": "pk10_A0.85_b0.50", "N": 96})
        rows.append(r)
        pd.DataFrame(rows).to_csv(f"{OUT_DIR}/suite_3d.csv", index=False)

print("\n=== 3D-C: 64^3 In-Plane Polarization Controls (90-deg x-rotation into Parker plane) ===", flush=True)
for gic in inplane_geoms:
    tag = f"3d_{gic[8:]}_pk10_A0.85_b0.50_N64"
    r = run_ebm(tag, [
        "--dim", 3, "--Nx", 64, "--Ny", 64, "--Nz", 64,
        "--Lx", L3, "--Ly", L3, "--Lz", L3,
        "--beta0", 0.50, "--psi0", 10.0, "--a_dot", adot, "--a_end", aend,
        "--ic", gic, "--k_pkt", 1, "--A0", 0.85, "--wpar", 100.0, "--wperp", 0.55, "--ribbon_ar", 2.5,
        "--nu2", 0.0, "--nu4", 1.5e-2, "--cfl", 0.35, "--diag_every", 20,
        "--out_ts", f"{TMP_DIR}/{tag}_ts.csv"
    ])
    r.update({"study": "3D-C_N64_inplane_ctrl", "geom": gic[8:], "case": "pk10_A0.85_b0.50", "N": 64})
    rows.append(r)
    pd.DataFrame(rows).to_csv(f"{OUT_DIR}/suite_3d.csv", index=False)

print(f"\n3D suite finished cleanly in {time.time()-t_all:.1f}s ({len(rows)} rows)!", flush=True)
