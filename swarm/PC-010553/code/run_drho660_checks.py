#!/usr/bin/env python3
"""
Targeted 660 km phase-transition sensitivity and resolution verification runs
for PC-010553 (drho660 = 260 vs 389 kg/m^3, gamma660, hp, dT, dw_phase, and grid checks).
Uses at most 2 parallel single-threaded workers.
"""
import os, sys, subprocess, time
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEFAULT_TMP = os.environ.get("TMPDIR", os.path.join(ROOT, ".repro_tmp"))
OUT_DIR = os.environ.get("DRHO_OUT_DIR", os.path.join(DEFAULT_TMP, "drho660"))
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
    Tp0=1600, d_lab_km=120, alpha0=3e-5, alpha_scale_km=1800, kappa=1e-6,
    gamma660=-2.5e6, drho660=260, gamma410=3.0e6, drho410=180, dw_phase_km=15,
    cfl=0.40, dt_max_myr=0.12, max_steps=2500, mk_per_dir=4, r_split_km=600,
)

def make(name, t_end=12.0, **over):
    kw = BASE.copy()
    kw.update(over)
    kw["t_end_myr"] = t_end
    return (name, kw)

CASES = [
    # 1. Exact reproduction of Suite 2 ph_dr389_g25 + extended 25 Myr + fine grids (96x64, 120x80)
    make("ph_dr389_g25",       t_end=12.0, drho660=389, gamma660=-2.5e6, dt_max_myr=0.15),
    make("ext_dr389_g25_t25",  t_end=25.0, drho660=389, gamma660=-2.5e6, dt_max_myr=0.15),
    make("F_dr389_g25_96x64",  t_end=12.0, nr=96,  nz=64, drho660=389, gamma660=-2.5e6, cfl=0.45, dt_max_myr=0.12),
    make("F_dr389_g25_120x80", t_end=12.0, nr=120, nz=80, drho660=389, gamma660=-2.5e6, cfl=0.45, dt_max_myr=0.12),
    make("F_dr389_g25_dw25",   t_end=12.0, nr=84,  nz=56, drho660=389, gamma660=-2.5e6, dw_phase_km=25, cfl=0.40, dt_max_myr=0.12),
    make("ph_dr389_g25_dh60",  t_end=12.0, drho660=389, gamma660=-2.5e6, seed_amp=0.20, seed_r_km=250, dt_max_myr=0.12),
    # 2. Bracket critical drho660 at gamma660 = -2.5 MPa/K (72x48 and 96x64)
    make("ph_dr300_g25",       t_end=10.0, drho660=300, gamma660=-2.5e6, dt_max_myr=0.10),
    make("ph_dr320_g25",       t_end=12.0, drho660=320, gamma660=-2.5e6, dt_max_myr=0.12),
    make("ph_dr340_g25",       t_end=12.0, drho660=340, gamma660=-2.5e6, dt_max_myr=0.12),
    make("ph_dr360_g25",       t_end=12.0, drho660=360, gamma660=-2.5e6, dt_max_myr=0.12),
    make("F_dr340_g25_96x64",  t_end=12.0, nr=96,  nz=64, drho660=340, gamma660=-2.5e6, cfl=0.45, dt_max_myr=0.12),
    make("F_dr360_g25_96x64",  t_end=12.0, nr=96,  nz=64, drho660=360, gamma660=-2.5e6, cfl=0.45, dt_max_myr=0.12),
    # 3. drho660 = 389 with weaker gamma660 (72x48 and 96x64), higher dT, or thicker pond hp
    make("ph_dr389_g20",       t_end=12.0, drho660=389, gamma660=-2.0e6, dt_max_myr=0.12),
    make("F_dr389_g20_96x64",  t_end=10.0, nr=96,  nz=64, drho660=389, gamma660=-2.0e6, cfl=0.45, dt_max_myr=0.10),
    make("ph_dr389_g15",       t_end=8.0,  drho660=389, gamma660=-1.5e6, dt_max_myr=0.08),
    make("F_dr389_g15_96x64",  t_end=5.0,  nr=96,  nz=64, drho660=389, gamma660=-1.5e6, cfl=0.45, dt_max_myr=0.08),
    make("ph_dr389_g25_dT500", t_end=12.0, drho660=389, gamma660=-2.5e6, dT_pond=500, dt_max_myr=0.12),
    make("ph_dr389_g25_hp450", t_end=8.0,  drho660=389, gamma660=-2.5e6, hp_km=450, rp_km=841, dt_max_myr=0.08),
]

def run_one(case):
    name, kw = case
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
    v660 = df["V660_all_km3"].values
    best_1m = 0.0
    for k in range(len(ts)):
        j = np.searchsorted(ts, ts[k] + 1.0)
        if j < len(ts):
            best_1m = max(best_1m, vm[j] - vm[k])
    t410 = float(df.loc[df["d_top_all_km"] <= 410.0, "t_myr"].iloc[0]) if (df["d_top_all_km"] <= 410.0).any() else np.nan
    t250 = float(df.loc[df["d_top_all_km"] <= 250.0, "t_myr"].iloc[0]) if (df["d_top_all_km"] <= 250.0).any() else np.nan
    r660 = 4186.5
    a660 = kw["alpha0"] * np.exp(-660.0 / kw["alpha_scale_km"])
    P660 = (kw["drho660"] * abs(kw["gamma660"])) / (r660**2 * 9.81 * a660 * kw["hp_km"] * 1e3)
    idx_u250 = df["V250_all_km3"].idxmax() if df["V250_all_km3"].max() > 0 else 0
    return dict(
        name=name, nr=kw["nr"], nz=kw["nz"], drho660=kw["drho660"],
        gamma660_MPa=kw["gamma660"]*1e-6, dw_km=kw["dw_phase_km"],
        dT_pond=kw["dT_pond"], hp_km=kw["hp_km"], P660_eff=round(P660, 3),
        t_end=round(float(ts[-1]), 3),
        dtop_min_km=round(float(df["d_top_all_km"].min()), 2),
        dtop_end_km=round(float(df["d_top_all_km"].iloc[-1]), 2),
        umax_peak_myr=round(float(df["umax_myr"].max()), 3),
        umax_end_myr=round(float(df["umax_myr"].iloc[-1]), 4),
        V660_max_km3=float(v660.max()),
        V660_end_km3=float(v660[-1]),
        V250_max_km3=float(df["V250_all_km3"].max()),
        Q660_peak_km3yr=round(float(df["Q660_flux_km3yr"].max()), 2),
        t_410_km=round(t410, 3) if np.isfinite(t410) else np.nan,
        t_250_km=round(t250, 3) if np.isfinite(t250) else np.nan,
        dT_u250_K=round(float(df.loc[idx_u250, "dT_u250_K"]), 1),
        Vmelt_end=float(vm[-1]),
        Vmelt_1Myr=float(best_1m),
        hdyn_max_m=round(float(df["hdyn_max_m"].max()), 1),
        max_div=float(df["max_div"].max()),
        Vpond_drift_pct=round(100.0*(df["Vpond_tot_km3"].max()-df["Vpond_tot_km3"].min())/df["Vpond_tot_km3"].iloc[0], 5),
        wall_s=round(dt_s, 1),
    )

if __name__ == "__main__":
    t0_all = time.time()
    order = {c[0]: i for i, c in enumerate(CASES)}
    rows = []
    with ProcessPoolExecutor(max_workers=2) as ex:
        futs = {ex.submit(run_one, c): c[0] for c in CASES}
        for f in as_completed(futs):
            res = f.result()
            rows.append(res)
            print(f"DONE {res['name']:20s} ({res['nr']}x{res['nz']}) P660={res['P660_eff']:.3f} "
                  f"dtop_min={res['dtop_min_km']:6.2f} V250={res['V250_max_km3']:.2e} "
                  f"Vmelt={res['Vmelt_end']:.2e} Vm1M={res['Vmelt_1Myr']:.2e} ({res['wall_s']}s)", flush=True)
    rows.sort(key=lambda r: order[r["name"]])
    sdf = pd.DataFrame(rows)
    out_csv = os.path.join(OUT_DIR, "drho660_checks_summary.csv")
    sdf.to_csv(out_csv, index=False)
    print(f"\nSaved {len(sdf)} runs to {out_csv} in {time.time()-t0_all:.1f}s")
    cols = ["name","nr","nz","drho660","gamma660_MPa","P660_eff","dtop_min_km","V660_max_km3","V250_max_km3","t_250_km","Vmelt_end","Vmelt_1Myr","hdyn_max_m"]
    print(sdf[cols].to_string(index=False))
