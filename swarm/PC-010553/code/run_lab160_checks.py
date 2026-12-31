#!/usr/bin/env python3
"""
Targeted 160 km cratonic lithosphere (Ghosh et al. 2024 comparison) convergence,
temperature-threshold, eclogite, and two-phase pyrolite checks for PC-010553.
Uses at most 2 parallel single-threaded workers.
"""
import os, sys, subprocess, time
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEFAULT_TMP = os.environ.get("TMPDIR", os.path.join(ROOT, ".repro_tmp"))
OUT_DIR = os.environ.get("LAB160_OUT_DIR", os.path.join(DEFAULT_TMP, "lab160"))
BIN = os.environ.get("POND_BIN", os.path.join(DEFAULT_TMP, "axisym_pond"))
os.makedirs(OUT_DIR, exist_ok=True)
if not os.path.exists(BIN):
    os.makedirs(os.path.dirname(os.path.abspath(BIN)), exist_ok=True)
    src_c = os.path.join(ROOT, "code", "axisym_pond.c")
    subprocess.run(["gcc", "-O3", "-Wall", src_c, "-o", BIN, "-llapack", "-lopenblas", "-lm"], check=True)

BASE = dict(
    nr=72, nz=48, rmax_km=2400, zmax_km=1320,
    pond_shape=1, rp_km=1030, hp_km=300, edge_w_km=30, seed_amp=0.0,
    dT_pond=400, B=0.0, ecl_mode=0, ecl_frac=0.0,
    eta_um=1e20, eta_lm=3e21, d_visc_km=660, w_visc_km=25,
    Ea=300e3, zeta_c=1.0, eta_min_fac=0.01, eta_max_fac=1000.0, no_slip_top=0,
    Tp0=1600, d_lab_km=160, alpha0=3e-5, alpha_scale_km=1800, kappa=1e-6,
    gamma660=-2.5e6, drho660=260, gamma410=3.0e6, drho410=180, dw_phase_km=15,
    d_gt_km=700, gamma_gt=1.5e6, drho_gt=0.0, dw_gt_km=35, rho_lm_660=4381.0,
    cfl=0.40, dt_max_myr=0.05, max_steps=6000, mk_per_dir=4, r_split_km=600,
)

def make(name, group, t_end=7.0, **over):
    kw = BASE.copy()
    kw.update(over)
    kw["t_end_myr"] = t_end
    return (name, group, kw)

CASES = [
    # Group A: Grid convergence at d_LAB=160 km, dT=400 K through full melting peak (t_end=7.0 Myr)
    make("lab160_dT400_72x48",       "grid_dT400", t_end=7.0, nr=72,  nz=48, dt_max_myr=0.08),
    make("lab160_dT400_84x56",       "grid_dT400", t_end=7.0, nr=84,  nz=56, dt_max_myr=0.05),
    make("lab160_dT400_96x64",       "grid_dT400", t_end=7.0, nr=96,  nz=64, dt_max_myr=0.05),
    make("lab160_dT400_120x80",      "grid_dT400", t_end=6.0, nr=120, nz=80, cfl=0.45, dt_max_myr=0.05),
    # Group B: Temperature scan at d_LAB=160 km (425, 450, 475, 500 K) + fine-grid checks
    make("lab160_dT425_72x48",       "dT_scan",    t_end=6.5, nr=72,  nz=48, dT_pond=425, dt_max_myr=0.08),
    make("lab160_dT450_72x48",       "dT_scan",    t_end=6.0, nr=72,  nz=48, dT_pond=450, dt_max_myr=0.08),
    make("lab160_dT450_96x64",       "dT_scan",    t_end=5.0, nr=96,  nz=64, dT_pond=450, cfl=0.45, dt_max_myr=0.05),
    make("lab160_dT450_120x80",      "dT_scan",    t_end=4.2, nr=120, nz=80, dT_pond=450, cfl=0.45, dt_max_myr=0.05),
    make("lab160_dT475_72x48",       "dT_scan",    t_end=5.0, nr=72,  nz=48, dT_pond=475, dt_max_myr=0.08),
    make("lab160_dT500_72x48",       "dT_scan",    t_end=4.5, nr=72,  nz=48, dT_pond=500, dt_max_myr=0.08),
    make("lab160_dT500_96x64",       "dT_scan",    t_end=3.6, nr=96,  nz=64, dT_pond=500, cfl=0.45, dt_max_myr=0.05),
    make("lab160_dT500_120x80",      "dT_scan",    t_end=3.5, nr=120, nz=80, dT_pond=500, cfl=0.45, dt_max_myr=0.05),
    # Group C: Physical sensitivity at d_LAB=160 km (two-phase pyrolite, 10% eclogite, no depth cutoff)
    make("lab160_dT400_gt129_72x48",      "phys_160",   t_end=7.0, nr=72,  nz=48, dT_pond=400, drho_gt=129, gamma_gt=1.5e6, dt_max_myr=0.08),
    make("lab160_dT400_gt129_96x64",      "phys_160",   t_end=6.0, nr=96,  nz=64, dT_pond=400, drho_gt=129, gamma_gt=1.5e6, cfl=0.45, dt_max_myr=0.05),
    make("lab160_dT400_ecl10_72x48",      "phys_160",   t_end=8.0, nr=72,  nz=48, dT_pond=400, ecl_mode=1, ecl_frac=0.10, dt_max_myr=0.08),
    make("lab160_dT400_nomeltstop_72x48", "phys_160",   t_end=7.0, nr=72,  nz=48, dT_pond=400, d_melt_stop_km=0, dt_max_myr=0.08),
    make("lab160_dT400_dr200_g20_72x48",  "phys_160",   t_end=6.0, nr=72,  nz=48, dT_pond=400, drho660=200, gamma660=-2.0e6, dt_max_myr=0.08),
    make("lab160_dT400_e3e19_72x48",      "phys_160",   t_end=3.5, nr=72,  nz=48, dT_pond=400, eta_um=3e19, eta_lm=9e20, dt_max_myr=0.05),
    make("lab160_dT400_asth3e19_72x48",   "phys_160",   t_end=5.5, nr=72,  nz=48, dT_pond=400, eta_asth=3e19, d_asth_km=300, dt_max_myr=0.08),
    make("lab160_dT400_hp450_72x48",      "phys_160",   t_end=5.5, nr=72,  nz=48, dT_pond=400, hp_km=450, rp_km=841, dt_max_myr=0.08),
    make("lab160_dT500_ecl10_96x64",      "phys_160",   t_end=6.2, nr=96,  nz=64, dT_pond=500, ecl_mode=1, ecl_frac=0.10, cfl=0.45, dt_max_myr=0.06),
]

def peak_1myr(ts, vt, t_cap=None):
    if t_cap is not None:
        m = ts <= t_cap + 1e-9
        ts, vt = ts[m], vt[m]
    best, best_t = 0.0, 0.0
    for k in range(len(ts)):
        j = np.searchsorted(ts, ts[k] + 1.0)
        if j < len(ts):
            dm = vt[j] - vt[k]
            if dm > best:
                best = dm
                best_t = ts[k]
    return float(best), float(best_t)

def run_one(case):
    name, group, kw = case
    ts_path = os.path.join(OUT_DIR, f"{name}_ts.csv")
    need_run = True
    if os.path.exists(ts_path) and os.path.getsize(ts_path) > 500:
        try:
            dchk = pd.read_csv(ts_path)
            if len(dchk) > 2 and dchk["t_myr"].iloc[-1] >= kw["t_end_myr"] - 1e-3:
                need_run = False
        except Exception:
            pass
    dt_s = 0.0
    if need_run:
        env = os.environ.copy()
        for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
            env[k] = "1"
        args = [BIN, f"out={os.path.join(OUT_DIR, name)}", "print_every=3000"] + [f"{k}={v}" for k, v in kw.items()]
        t0 = time.time()
        r = subprocess.run(args, env=env, capture_output=True, text=True)
        dt_s = time.time() - t0
        if r.returncode != 0:
            raise RuntimeError(f"FAILED {name}: {r.stderr[-400:]}")
    df = pd.read_csv(ts_path)
    ts = df["t_myr"].values
    vm = df["Vmelt_all_km3"].values
    ve = df["Vmelt_ecl_all_km3"].values
    vt = vm + ve
    best_1m, best_1m_t = peak_1myr(ts, vt)
    m46_1m, _ = peak_1myr(ts, vt, t_cap=4.6) if ts[-1] >= 4.6 - 1e-3 else (np.nan, np.nan)
    k46 = np.searchsorted(ts, 4.6)
    vm_46 = float(vt[k46]) if k46 < len(ts) else np.nan
    t410 = float(df.loc[df["d_top_all_km"] <= 410.0, "t_myr"].iloc[0]) if (df["d_top_all_km"] <= 410.0).any() else np.nan
    t250 = float(df.loc[df["d_top_all_km"] <= 250.0, "t_myr"].iloc[0]) if (df["d_top_all_km"] <= 250.0).any() else np.nan
    idx_u250 = df["V250_all_km3"].idxmax() if df["V250_all_km3"].max() > 0 else 0
    return dict(
        name=name, group=group, nr=kw["nr"], nz=kw["nz"],
        dz_km=round(kw["zmax_km"]/kw["nz"], 2),
        d_lab_km=kw["d_lab_km"], dT_pond=kw["dT_pond"],
        ecl_frac=kw["ecl_frac"], drho_gt=kw["drho_gt"],
        t_end=round(float(ts[-1]), 3),
        t_410_km=round(t410, 3) if np.isfinite(t410) else np.nan,
        t_250_km=round(t250, 3) if np.isfinite(t250) else np.nan,
        dtop_min_km=round(float(df["d_top_all_km"].min()), 2),
        umax_peak_myr=round(float(df["umax_myr"].max()), 3),
        V660_max_km3=float(df["V660_all_km3"].max()),
        V250_max_km3=float(df["V250_all_km3"].max()),
        dT_u250_K=round(float(df.loc[idx_u250, "dT_u250_K"]), 1),
        Vmelt_4p6=vm_46,
        Vmelt_1Myr_4p6=m46_1m,
        Vmelt_end=float(vt[-1]),
        Vmelt_per_end=float(vm[-1]),
        Vmelt_ecl_end=float(ve[-1]),
        Vmelt_1Myr=best_1m,
        t_1Myr_start=round(best_1m_t, 3),
        hdyn_max_m=round(float(df["hdyn_max_m"].max()), 1),
        max_div=float(df["max_div"].max()),
        Vpond_drift_pct=round(100.0*(df["Vpond_tot_km3"].max()-df["Vpond_tot_km3"].min())/df["Vpond_tot_km3"].iloc[0], 5),
        wall_s=round(dt_s, 1),
    )

if __name__ == "__main__":
    only = set(sys.argv[1:]) if len(sys.argv) > 1 else None
    run_cases = [c for c in CASES if (not only or c[0] in only)]
    t0_all = time.time()
    order = {c[0]: i for i, c in enumerate(CASES)}
    rows = []
    with ProcessPoolExecutor(max_workers=2) as ex:
        futs = {ex.submit(run_one, c): c[0] for c in run_cases}
        for f in as_completed(futs):
            res = f.result()
            rows.append(res)
            print(f"DONE {res['name']:26s} ({res['nr']}x{res['nz']}) dT={res['dT_pond']} "
                  f"t250={res['t_250_km']:.3f} Vm4.6={res['Vmelt_4p6']:.2e} "
                  f"Vm_end={res['Vmelt_end']:.2e} Vm1M={res['Vmelt_1Myr']:.2e} "
                  f"(t0={res['t_1Myr_start']:.2f}) ({res['wall_s']}s)", flush=True)
    rows.sort(key=lambda r: order[r["name"]])
    sdf = pd.DataFrame(rows)
    out_csv = os.path.join(OUT_DIR, "lab160_checks_summary.csv" if not only else "lab160_subset.csv")
    sdf.to_csv(out_csv, index=False)
    print(f"\nSaved {len(sdf)} runs to {out_csv} in {time.time()-t0_all:.1f}s")
    cols = ["name","nr","nz","dT_pond","t_end","t_250_km","dtop_min_km","dT_u250_K","Vmelt_4p6","Vmelt_1Myr_4p6","Vmelt_end","Vmelt_1Myr","t_1Myr_start","hdyn_max_m"]
    print(sdf[cols].to_string(index=False))
