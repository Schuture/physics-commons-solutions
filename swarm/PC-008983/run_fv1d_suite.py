#!/usr/bin/env python3
"""
Conservative Shock-Capturing Finite-Volume (MUSCL-TVD + Rusanov + SSPRK2) 1.5D EBM-MHD Suite:
Completes the low-beta PDI kill-wall, high-A0 radial shock wall, Parker-spiral optimal window,
and cross-code (FV vs Pseudo-Spectral) + resolution convergence (Nx = 512 -> 1024 -> 2048) tables!
Runs on 1 core (sequential) or N workers if --workers specified.
"""
import subprocess, json, os, sys, time
from concurrent.futures import ProcessPoolExecutor
import pandas as pd

FV = "submission/PC-008983/ebm_fv1d"
OUT = "submission/PC-008983/data"
os.makedirs(OUT, exist_ok=True)
nworkers = int(sys.argv[1]) if len(sys.argv) > 1 else 1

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

# 1) Full shock-capturing (eps0, beta0) PDI + non-WKB + high-beta window (A0=0.50, alpha0=8, k_pkt=4, noise=5e-4, Nx=512)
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

# 4) FV resolution convergence table: Nx = 512 -> 1024 -> 2048 on 3 key regimes!
for cname, extra in [
    ("fv_conv_parker10", ["--A0", 0.35, "--alpha0", 3.0, "--beta0", 0.50, "--psi0", 10.0, "--a_dot", 0.10, "--a_end", 16.0, "--k_pkt", 1]),
    ("fv_conv_pdi_b010", ["--A0", 0.50, "--alpha0", 8.0, "--beta0", 0.10, "--psi0", 0.0,  "--a_dot", 0.20, "--a_end", 12.0, "--k_pkt", 4, "--noise", 5e-4, "--seed", 77]),
    ("fv_conv_rad_opt",  ["--A0", 0.50, "--alpha0", 8.0, "--beta0", 0.50, "--psi0", 0.0,  "--a_dot", 0.60, "--a_end", 12.0, "--k_pkt", 4, "--noise", 5e-4, "--seed", 77]),
]:
    for Nx in [512, 1024, 2048]:
        tasks.append((f"{cname}_N{Nx}", ["--Nx", Nx] + extra))

print(f"Running {len(tasks)} shock-capturing FV 1.5D runs on {nworkers} worker(s)...", flush=True)
with ProcessPoolExecutor(max_workers=nworkers) as ex:
    rows = list(ex.map(run_one, tasks))

df = pd.DataFrame(rows)
df.to_csv(f"{OUT}/suite_fv1d.csv", index=False)
print(f"FV 1.5D suite done in {time.time()-t0:.1f}s ({len(df)} rows).", flush=True)
