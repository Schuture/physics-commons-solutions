#!/usr/bin/env python3
"""
Conservative Shock-Capturing Finite-Volume (MUSCL-TVD + Rusanov + SSPRK2) 1.5D EBM-MHD Suite:
Completes the (eps0, beta0) polarization-diagnostic grid, high-A0 radial shock sweep, Parker-spiral optimal window,
and cross-code (FV vs Pseudo-Spectral) + resolution convergence (Nx = 512 -> 1024 -> 2048) tables!
Runs on 1 core (sequential) or N workers if --workers specified.
"""
import subprocess, json, os, sys, time
from concurrent.futures import ProcessPoolExecutor
import pandas as pd

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
FV = os.path.join(SCRIPT_DIR, "ebm_fv1d")
OUT = os.path.join(SCRIPT_DIR, "data")
os.makedirs(OUT, exist_ok=True)
only_new = "--only-new" in sys.argv
pos_args = [a for a in sys.argv[1:] if not a.startswith("--")]
nworkers = int(pos_args[0]) if pos_args else 2

def run_one(task):
    tag, args = task
    out = subprocess.check_output([FV] + [str(a) for a in args], text=True)
    for line in out.splitlines():
        if line.startswith("FV_SUMMARY: "):
            d = json.loads(line[len("FV_SUMMARY: "):])
            d["tag"] = tag
            return d
    raise RuntimeError(out)

t0 = time.time()
tasks = []

# 1) Shock-capturing (eps0, beta0) polarization-diagnostic grid (A0=0.50, alpha0=8, k_pkt=4, noise=5e-4, Nx=512)
#    Cleanly fills in beta0=0.05, 0.10, 0.25 where pseudo-spectral hit shock cavities!
for beta0 in [0.05, 0.10, 0.25, 0.50, 1.00, 2.50, 5.00]:
    for eps0 in [0.01, 0.02, 0.05, 0.10, 0.20, 0.50, 1.00, 2.00]:
        a_dot = eps0 * 4.0
        tasks.append((f"fv_win_b{beta0:.2f}_e{eps0:.2f}", [
            "--Nx", 512, "--A0", 0.50, "--alpha0", 8.0, "--beta0", beta0,
            "--psi0", 0.0, "--a_dot", a_dot, "--a_end", 12.0,
            "--k_pkt", 4, "--noise", 5e-4, "--seed", 77
        ]))

# 2) Parker-spiral optimal angle window (psi0 = 0, 5, 10, 15, 20, 30 deg x A0 = 0.25, 0.35, 0.50, alpha0=3, beta0=0.5, eps0=0.1)
for psi0 in [0.0, 5.0, 10.0, 15.0, 20.0, 30.0]:
    for A0 in [0.25, 0.35, 0.50]:
        tasks.append((f"fv_parker_psi{psi0:.0f}_A{A0:.2f}", [
            "--Nx", 512, "--A0", A0, "--alpha0", 3.0, "--beta0", 0.50,
            "--psi0", psi0, "--a_dot", 0.10, "--a_end", 16.0,
            "--k_pkt", 1, "--noise", 0.0
        ]))

# 3) Shock-capturing radial high-Lambda sweep (psi0=0, beta0=0.5, eps0=0.1, alpha0=4,8,12 x A0=0.4..1.0)
for al in [4.0, 8.0, 12.0]:
    for A0 in [0.40, 0.60, 0.80, 1.00]:
        tasks.append((f"fv_rad_A{A0:.2f}_al{al:.0f}", [
            "--Nx", 512, "--A0", A0, "--alpha0", al, "--beta0", 0.50,
            "--psi0", 0.0, "--a_dot", 0.10, "--a_end", max(12.0, 2.0 * al),
            "--k_pkt", 1, "--noise", 0.0
        ]))

# 4) FV resolution convergence table: Nx = 512 -> 1024 -> 2048 (-> 4096) on key regimes!
for cname, extra in [
    ("fv_conv_parker10", ["--A0", 0.35, "--alpha0", 3.0, "--beta0", 0.50, "--psi0", 10.0, "--a_dot", 0.10, "--a_end", 16.0, "--k_pkt", 1]),
    ("fv_conv_pdi_b010", ["--A0", 0.50, "--alpha0", 8.0, "--beta0", 0.10, "--psi0", 0.0,  "--a_dot", 0.20, "--a_end", 12.0, "--k_pkt", 4, "--noise", 5e-4, "--seed", 77]),
    ("fv_conv_rad_opt",  ["--A0", 0.50, "--alpha0", 8.0, "--beta0", 0.50, "--psi0", 0.0,  "--a_dot", 0.60, "--a_end", 12.0, "--k_pkt", 4, "--noise", 5e-4, "--seed", 77]),
]:
    for Nx in [512, 1024, 2048]:
        tasks.append((f"{cname}_N{Nx}", ["--Nx", Nx] + extra))

# 5) Extended cross-code Parker-spiral, radial A0=0.50 alpha0=16, and non-WKB low-beta radial convergence checks
new_tasks = []
# 5a. Radial A0=0.50, alpha0=16 (Lambda=4.00) at beta0=0.5, eps0=0.1, a_end=32
for Nx in [512, 1024]:
    new_tasks.append((f"fv_rad_A0.50_al16_N{Nx}", [
        "--Nx", Nx, "--A0", 0.50, "--alpha0", 16.0, "--beta0", 0.50,
        "--psi0", 0.0, "--a_dot", 0.10, "--a_end", 32.0, "--k_pkt", 1, "--noise", 0.0
    ]))
# 5b. Non-WKB low-beta radial window reversals (A0=0.50, alpha0=8, Lambda=2.0, k_pkt=4, noise=5e-4)
for b0, eps0 in [(0.05, 2.0), (0.05, 1.0), (0.10, 2.0), (0.25, 1.5)]:
    for Nx in [512, 1024, 2048]:
        new_tasks.append((f"fv_conv_nonwkb_b{b0:.2f}_e{eps0:.2f}_N{Nx}", [
            "--Nx", Nx, "--A0", 0.50, "--alpha0", 8.0, "--beta0", b0,
            "--psi0", 0.0, "--a_dot", eps0 * 4.0, "--a_end", 12.0,
            "--k_pkt", 4, "--noise", 5e-4, "--seed", 77
        ]))
# 5c. Matched cross-code Parker-spiral convergence: psi0=10 (al=1.5, 3.0, 6.0) & psi0=5 (al=1.5) & high-res psi0 sweep at al=1.5
for Nx in [512, 1024, 2048, 4096]:
    new_tasks.append((f"fv_conv_parker10_al1.5_N{Nx}", [
        "--Nx", Nx, "--A0", 0.35, "--alpha0", 1.5, "--beta0", 0.50,
        "--psi0", 10.0, "--a_dot", 0.10, "--a_end", 16.0, "--k_pkt", 1
    ]))
new_tasks.append(("fv_conv_parker10_N4096", [
    "--Nx", 4096, "--A0", 0.35, "--alpha0", 3.0, "--beta0", 0.50,
    "--psi0", 10.0, "--a_dot", 0.10, "--a_end", 16.0, "--k_pkt", 1
]))
for Nx in [512, 1024, 2048]:
    new_tasks.append((f"fv_conv_parker10_al6.0_N{Nx}", [
        "--Nx", Nx, "--A0", 0.35, "--alpha0", 6.0, "--beta0", 0.50,
        "--psi0", 10.0, "--a_dot", 0.10, "--a_end", 16.0, "--k_pkt", 1
    ]))
    new_tasks.append((f"fv_conv_parker5_al1.5_N{Nx}", [
        "--Nx", Nx, "--A0", 0.35, "--alpha0", 1.5, "--beta0", 0.50,
        "--psi0", 5.0, "--a_dot", 0.10, "--a_end", 16.0, "--k_pkt", 1
    ]))
for psi0 in [0.0, 15.0, 20.0, 30.0]:
    new_tasks.append((f"fv_parker_psi{psi0:.0f}_al1.5_N2048", [
        "--Nx", 2048, "--A0", 0.35, "--alpha0", 1.5, "--beta0", 0.50,
        "--psi0", psi0, "--a_dot", 0.10, "--a_end", 16.0, "--k_pkt", 1
    ]))

if only_new:
    df_base = pd.read_csv(f"{OUT}/suite_fv1d.csv")
    new_tags = {t for t, _ in new_tasks}
    df_base = df_base[~df_base["tag"].isin(new_tags)].copy()
    print(f"Running {len(new_tasks)} extended FV 1.5D runs on {nworkers} worker(s)...", flush=True)
    with ProcessPoolExecutor(max_workers=nworkers) as ex:
        new_rows = list(ex.map(run_one, new_tasks))
    df = pd.concat([df_base, pd.DataFrame(new_rows)], ignore_index=True)
else:
    all_tasks = tasks + new_tasks
    print(f"Running {len(all_tasks)} shock-capturing FV 1.5D runs on {nworkers} worker(s)...", flush=True)
    with ProcessPoolExecutor(max_workers=nworkers) as ex:
        rows = list(ex.map(run_one, all_tasks))
    df = pd.DataFrame(rows)

df.to_csv(f"{OUT}/suite_fv1d.csv", index=False)
print(f"FV 1.5D suite done in {time.time()-t0:.1f}s ({len(df)} rows).", flush=True)
