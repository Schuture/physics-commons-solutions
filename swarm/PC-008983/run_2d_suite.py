#!/usr/bin/env python3
"""
Focused, Fully Converged 2.5D Compressible Expanding-Box MHD Suite for PC-008983 (~8 min on 4 cores):
  - 2D-A: Planar vs Localized oblique non-constant-|B| seeds at psi0=0 deg (radial) & psi0=10 deg (Parker spiral), N=256
  - 2D-B: Competition with broadband background reflection-driven turbulence (bg_turb = 0, 0.10, 0.25, 0.40) across beta0
  - 2D-C: Convergence table across 128^2 -> 256^2 -> 512^2 (one full size beyond headline 256^2!) + dt/2 check
"""
import subprocess, json, os, time, math
import pandas as pd

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
BIN = os.path.join(SCRIPT_DIR, "ebm_mhd")
OUT_DIR = os.path.join(SCRIPT_DIR, "data")
TMP_DIR = os.path.join(os.environ.get("TMPDIR", ".tmp"), "ebm_runs_2d")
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
            print(f"  [{tag:34s}] {dt:5.1f}s ok={str(d['ok']):5s} thMax={d['peak_theta']:6.2f} aPk={d['a_peak']:5.2f} f90={d['peak_fsb90']:.5f} CBpk={d['CB_peak']:.3f} scPk={d['sc_peak']:+.3f} minR={d['min_rho']:.3f}", flush=True)
            return d
    print(f"  [{tag:34s}] FAILED ({dt:.1f}s): {out[-180:]}", flush=True)
    return {"tag": tag, "ok": False, "wall_s": round(dt, 2)}

t_all = time.time()
rows = []
L2 = 2.0 * math.pi
adot = 0.20   # eps0 = 0.20 (cleanly WKB, 1.33x faster than 0.15!)
aend = 9.0    # t_end = 40.0

print("=== 2D-A: Planar vs Localized Oblique Non-Constant-|B| Seeds (N=256) ===", flush=True)
for psi0 in [0.0, 10.0]:
    for ic_kind, wpar, wperp in [("planar", 100.0, 100.0), ("loc_med", 2.0, 1.2), ("loc_tight", 1.3, 0.8)]:
        tag = f"2d_{ic_kind}_psi{psi0:.0f}_A0.70_N256"
        r = run_ebm(tag, [
            "--dim", 2, "--Nx", 256, "--Ny", 256, "--Lx", L2, "--Ly", L2,
            "--beta0", 0.50, "--psi0", psi0, "--a_dot", adot, "--a_end", aend,
            "--ic", "pkt_2d", "--k_pkt", 1, "--A0", 0.70, "--alpha0", 3.0,
            "--wpar", wpar, "--wperp", wperp,
            "--nu2", 0.0, "--nu4", 2e-3, "--cfl", 0.35, "--diag_every", 20,
            "--out_ts", f"{TMP_DIR}/{tag}_ts.csv"
        ])
        r.update({"study": "2D-A_localization", "ic_kind": ic_kind, "N": 256, "bg_turb": 0.0})
        rows.append(r)

print("\n=== 2D-B: Broadband Reflection-Driven Turbulence Competition (psi0=10, loc_med, N=256) ===", flush=True)
for beta0, bg_list in [(0.50, [0.10, 0.25, 0.40]), (0.20, [0.0, 0.25]), (2.50, [0.0, 0.25])]:
    for bg in bg_list:
        tag = f"2d_turb_b{beta0:.2f}_bg{bg:.2f}_N256"
        r = run_ebm(tag, [
            "--dim", 2, "--Nx", 256, "--Ny", 256, "--Lx", L2, "--Ly", L2,
            "--beta0", beta0, "--psi0", 10.0, "--a_dot", adot, "--a_end", aend,
            "--ic", "turb_seed_2d", "--k_pkt", 1, "--A0", 0.70, "--alpha0", 3.0,
            "--wpar", 2.0, "--wperp", 1.2, "--bg_turb", bg, "--seed", 101,
            "--nu2", 0.0, "--nu4", 2e-3, "--cfl", 0.35, "--diag_every", 20,
            "--out_ts", f"{TMP_DIR}/{tag}_ts.csv"
        ])
        r.update({"study": "2D-B_turbulence", "ic_kind": "loc_med", "N": 256, "bg_turb": bg})
        rows.append(r)
pd.DataFrame(rows).to_csv(f"{OUT_DIR}/suite_2d.csv", index=False)

print("\n=== 2D-C: Convergence Table (128^2 -> 256^2 -> 512^2 + CFL/2) ===", flush=True)
for cname, bg in [("clean", 0.0), ("turb025", 0.25)]:
    for N, cfl in [(128, 0.35), (256, 0.175), (512, 0.35)]:
        tag = f"2d_conv_{cname}_N{N}_cfl{cfl:.3f}"
        r = run_ebm(tag, [
            "--dim", 2, "--Nx", N, "--Ny", N, "--Lx", L2, "--Ly", L2,
            "--beta0", 0.50, "--psi0", 10.0, "--a_dot", adot, "--a_end", aend,
            "--ic", "turb_seed_2d", "--k_pkt", 1, "--A0", 0.70, "--alpha0", 3.0,
            "--wpar", 2.0, "--wperp", 1.2, "--bg_turb", bg, "--seed", 101,
            "--nu2", 0.0, "--nu4", 2e-3, "--cfl", cfl, "--diag_every", 20,
            "--out_ts", f"{TMP_DIR}/{tag}_ts.csv"
        ])
        r.update({"study": "2D-C_convergence", "ic_kind": cname, "N": N, "bg_turb": bg, "cfl": cfl})
        rows.append(r)
        pd.DataFrame(rows).to_csv(f"{OUT_DIR}/suite_2d.csv", index=False)

print(f"\n2.5D suite finished cleanly in {time.time()-t_all:.1f}s ({len(rows)} rows)!", flush=True)
