#!/usr/bin/env python3
"""Run Suite 1 (triggering threshold of uniform pond vs Gaussian/lensing pond vs finite cylinder)."""
import os, subprocess, pandas as pd, numpy as np

os.makedirs(".tmp/pond/suite1", exist_ok=True)
env = os.environ.copy()
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    env[k] = "1"

BIN = ".tmp/pond/axisym_pond"

cases = [
    # Part 1a: Laterally uniform infinite pond (Rmax=600, Rp=1200) — seed_amp scan at dT=400, g660=-2.5
    ("u_g25_a005", dict(nr=64, nz=66, rmax_km=600, rp_km=1200, hp_km=300, seed_amp=0.05, seed_r_km=150, dT_pond=400, B=0, eta_um=1e20, eta_lm=3e21, t_end_myr=5.0, dt_max_myr=0.05, cfl=0.40)),
    ("u_g25_a010", dict(nr=64, nz=66, rmax_km=600, rp_km=1200, hp_km=300, seed_amp=0.10, seed_r_km=150, dT_pond=400, B=0, eta_um=1e20, eta_lm=3e21, t_end_myr=5.0, dt_max_myr=0.05, cfl=0.40)),
    ("u_g25_a015", dict(nr=64, nz=66, rmax_km=600, rp_km=1200, hp_km=300, seed_amp=0.15, seed_r_km=150, dT_pond=400, B=0, eta_um=1e20, eta_lm=3e21, t_end_myr=5.0, dt_max_myr=0.05, cfl=0.40)),
    ("u_g25_a020", dict(nr=64, nz=66, rmax_km=600, rp_km=1200, hp_km=300, seed_amp=0.20, seed_r_km=150, dT_pond=400, B=0, eta_um=1e20, eta_lm=3e21, t_end_myr=5.0, dt_max_myr=0.05, cfl=0.40)),
    ("u_g25_a030", dict(nr=64, nz=66, rmax_km=600, rp_km=1200, hp_km=300, seed_amp=0.30, seed_r_km=150, dT_pond=400, B=0, eta_um=1e20, eta_lm=3e21, t_end_myr=5.0, dt_max_myr=0.05, cfl=0.40)),
    ("u_g25_a045", dict(nr=64, nz=66, rmax_km=600, rp_km=1200, hp_km=300, seed_amp=0.45, seed_r_km=150, dT_pond=400, B=0, eta_um=1e20, eta_lm=3e21, t_end_myr=5.0, dt_max_myr=0.05, cfl=0.40)),
    ("u_g25_a060", dict(nr=64, nz=66, rmax_km=600, rp_km=1200, hp_km=300, seed_amp=0.60, seed_r_km=150, dT_pond=400, B=0, eta_um=1e20, eta_lm=3e21, t_end_myr=5.0, dt_max_myr=0.05, cfl=0.40)),
    # Part 1b: Wider cell Rmax=1000 km, seed_amp=0.05 vs 0.25 vs 0.45
    ("u1000_a010", dict(nr=72, nz=56, rmax_km=1000, rp_km=2000, hp_km=300, seed_amp=0.10, seed_r_km=250, dT_pond=400, B=0, eta_um=1e20, eta_lm=3e21, t_end_myr=5.0, dt_max_myr=0.05, cfl=0.40)),
    ("u1000_a030", dict(nr=72, nz=56, rmax_km=1000, rp_km=2000, hp_km=300, seed_amp=0.30, seed_r_km=250, dT_pond=400, B=0, eta_um=1e20, eta_lm=3e21, t_end_myr=5.0, dt_max_myr=0.05, cfl=0.40)),
    # Part 1c: Zero-phase ablation on uniform pond a=0.05 (must grow immediately!)
    ("u_nophase_a005", dict(nr=64, nz=66, rmax_km=600, rp_km=1200, hp_km=300, seed_amp=0.05, seed_r_km=150, dT_pond=400, B=0, no_phase=1, eta_um=1e20, eta_lm=3e21, t_end_myr=3.0, dt_max_myr=0.05, cfl=0.40)),
    # Part 1d: Gaussian-bottom pond V=1e9 km3 (rp=1030, hp=300) with seed_amp=0.0 vs 0.05
    ("g1e9_seed000", dict(nr=84, nz=56, rmax_km=2400, pond_shape=1, rp_km=1030, hp_km=300, edge_w_km=30, seed_amp=0.00, dT_pond=400, B=0, eta_um=1e20, eta_lm=3e21, t_end_myr=6.0, dt_max_myr=0.05, cfl=0.40, dump_snap=2)),
    ("g1e9_seed005", dict(nr=84, nz=56, rmax_km=2400, pond_shape=1, rp_km=1030, hp_km=300, edge_w_km=30, seed_amp=0.05, seed_r_km=250, dT_pond=400, B=0, eta_um=1e20, eta_lm=3e21, t_end_myr=6.0, dt_max_myr=0.05, cfl=0.40)),
    # Part 1e: Smooth-walled flat-top cylinder (edge_w=200 km) seed_amp=0.05
    ("f1e9_ew200_a005", dict(nr=84, nz=56, rmax_km=2400, pond_shape=3, rp_km=1030, hp_km=300, edge_w_km=200, seed_amp=0.05, seed_r_km=250, dT_pond=400, B=0, eta_um=1e20, eta_lm=3e21, t_end_myr=6.0, dt_max_myr=0.05, cfl=0.40)),
]

def summarize(name, kw):
    ts_path = f".tmp/pond/suite1/{name}_ts.csv"
    df = pd.read_csv(ts_path)
    ts = df["t_myr"].values
    vm = df["Vmelt_all_km3"].values
    best_1m = 0.0
    for k in range(len(ts)):
        j = np.searchsorted(ts, ts[k] + 1.0)
        if j < len(ts):
            best_1m = max(best_1m, vm[j] - vm[k])
    return dict(
        name=name, seed_amp=kw.get("seed_amp", 0.0), pond_shape=kw.get("pond_shape", 0),
        no_phase=kw.get("no_phase", 0), rmax_km=kw["rmax_km"],
        t_end=ts[-1], dtop_0=df["d_top_all_km"].iloc[0], dtop_min=df["d_top_all_km"].min(),
        dtop_end=df["d_top_all_km"].iloc[-1],
        umax_0=df["umax_myr"].iloc[0], umax_peak=df["umax_myr"].max(),
        V660_max=df["V660_all_km3"].max(), V250_max=df["V250_all_km3"].max(),
        Q660_peak=df["Q660_flux_km3yr"].max(),
        dT_u250_at_peak=df.loc[df["V250_all_km3"].idxmax(), "dT_u250_K"] if df["V250_all_km3"].max() > 0 else 0.0,
        drho_u250_at_peak=df.loc[df["V250_all_km3"].idxmax(), "drho_u250"] if df["V250_all_km3"].max() > 0 else 0.0,
        Vmelt_end=vm[-1], Vmelt_1Myr=best_1m, hdyn_max=df["hdyn_max_m"].max(),
        Vpond_0=df["Vpond_tot_km3"].iloc[0], Vpond_end=df["Vpond_tot_km3"].iloc[-1],
        max_div=df["max_div"].max(),
    )

rows = []
for name, kw in cases:
    args = [BIN, f"out=.tmp/pond/suite1/{name}", "print_every=500"] + [f"{k}={v}" for k, v in kw.items()]
    print(f"RUN {name} ...", flush=True)
    r = subprocess.run(args, env=env, capture_output=True, text=True)
    if r.returncode != 0:
        print("FAILED", name, r.stderr[-500:])
        continue
    for line in r.stderr.splitlines():
        if line.startswith("START") or line.startswith("DONE"):
            print(" ", line, flush=True)
    rows.append(summarize(name, kw))

sdf = pd.DataFrame(rows)
sdf.to_csv(".tmp/pond/suite1_summary.csv", index=False)
print("\n=== SUITE 1 SUMMARY ===")
print(sdf[["name","seed_amp","dtop_0","dtop_min","dtop_end","umax_0","umax_peak","V660_max","V250_max","Q660_peak","Vmelt_end","Vmelt_1Myr","hdyn_max"]].to_string(index=False))
