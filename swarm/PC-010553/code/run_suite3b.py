#!/usr/bin/env python3
"""
Suite 3b (time-budgeted): Fast complete convergence suite + key fine-grid threshold checks
(reuses completed A_grid_72x48..120x80 from suite3/).
"""
import os, subprocess, time
import numpy as np
import pandas as pd

OUT_DIR = ".tmp/pond/suite3"
os.makedirs(OUT_DIR, exist_ok=True)
BIN = ".tmp/pond/axisym_pond"
env = os.environ.copy()
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    env[k] = "1"

BASE_A = dict(
    nr=72, nz=48, rmax_km=2400, zmax_km=1320,
    pond_shape=1, rp_km=1030, hp_km=300, edge_w_km=30, seed_amp=0.0,
    dT_pond=400, B=0.0, eta_um=1e20, eta_lm=3e21, d_visc_km=660, w_visc_km=25,
    Ea=300e3, zeta_c=1.0, eta_min_fac=0.01, eta_max_fac=1000.0,
    Tp0=1600, d_lab_km=120, alpha0=3e-5, alpha_scale_km=1800, kappa=1e-6,
    gamma660=-2.5e6, drho660=260, gamma410=3.0e6, drho410=180, dw_phase_km=15,
    cfl=0.35, dt_max_myr=0.05, max_steps=4500, mk_per_dir=4, r_split_km=600, t_end_myr=4.2,
)

def make(name, **over):
    kw = BASE_A.copy()
    kw.update(over)
    return (name, kw)

cases = [
    # Already done (skipped automatically):
    make("A_grid_72x48",  nr=72, nz=48),
    make("A_grid_84x56",  nr=84, nz=56),
    make("A_grid_96x64",  nr=96, nz=64),
    make("A_grid_120x80", nr=120, nz=80),
    # CFL / dt convergence at 72x48 (0.50, 0.35, 0.20 => 2.5x dt span)
    make("A_cfl_050_72",  nr=72, nz=48, cfl=0.50, dt_max_myr=0.10),
    make("A_cfl_020_72",  nr=72, nz=48, cfl=0.20, dt_max_myr=0.025),
    # Marker count convergence at 72x48 (4, 16, 36 markers/cell)
    make("A_mk_2_72",     nr=72, nz=48, mk_per_dir=2),
    make("A_mk_6_72",     nr=72, nz=48, mk_per_dir=6),
    # Domain-size check (3200x1600 km at same cell size as 72x48: 96x58)
    make("A_dom_3200x1600_96x58", rmax_km=3200, zmax_km=1600, nr=96, nz=58, cfl=0.40),
    # Phase half-width sensitivity at 84x56
    make("A_dw_08km_84",  nr=84, nz=56, dw_phase_km=8, cfl=0.40),
    make("A_dw_25km_84",  nr=84, nz=56, dw_phase_km=25, cfl=0.40),
    # Case B (slower eta_um=3e20, dT=350) grid convergence
    make("B_grid_72x48",  nr=72, nz=48, dT_pond=350, eta_um=3e20, eta_lm=9e21, dt_max_myr=0.12, t_end_myr=13.0, cfl=0.40),
    make("B_grid_96x64",  nr=96, nz=64, dT_pond=350, eta_um=3e20, eta_lm=9e21, dt_max_myr=0.12, t_end_myr=13.0, cfl=0.45),
    # Key fine-grid re-checks of near-threshold Suite 2 conclusions!
    make("F_dT350_e1e20", nr=96, nz=64, dT_pond=350, t_end_myr=5.2, cfl=0.45),
    make("F_B025_dT400",  nr=96, nz=64, B=0.25, t_end_myr=12.0, dt_max_myr=0.12, cfl=0.45),
    make("F_B030_dT400",  nr=96, nz=64, B=0.30, t_end_myr=12.0, dt_max_myr=0.12, cfl=0.45),
    make("F_lab160_dT400",nr=84, nz=56, d_lab_km=160, t_end_myr=4.6, cfl=0.40),
    make("F_dvisc1000",   nr=84, nz=56, d_visc_km=1000, t_end_myr=4.5, cfl=0.40),
    make("F_dT400_e3e20", nr=84, nz=56, eta_um=3e20, eta_lm=9e21, t_end_myr=11.0, dt_max_myr=0.12, cfl=0.45),
    # Extra-fine resolution beyond relied-on 120x80: 144x96 through t=3.5 Myr (cfl=0.45)!
    make("A_grid_144x96_f", nr=144, nz=96, cfl=0.45, dt_max_myr=0.06, t_end_myr=3.5, max_steps=2000),
]

t0_all = time.time()
rows = []
for idx, (name, kw) in enumerate(cases, 1):
    ts_path = f"{OUT_DIR}/{name}_ts.csv"
    need_run = True
    if os.path.exists(ts_path) and os.path.getsize(ts_path) > 500:
        try:
            dchk = pd.read_csv(ts_path)
            if len(dchk) > 2 and dchk["t_myr"].iloc[-1] >= kw["t_end_myr"] - 1e-3:
                need_run = False
        except Exception:
            pass
    if need_run:
        args = [BIN, f"out={OUT_DIR}/{name}", "print_every=3000"] + [f"{k}={v}" for k, v in kw.items()]
        print(f"[{idx}/{len(cases)}] RUN {name} ...", flush=True)
        ts0 = time.time()
        r = subprocess.run(args, env=env, capture_output=True, text=True)
        if r.returncode != 0:
            print(f"  FAILED {name}: {r.stderr[-300:]}", flush=True)
            continue
        print(f"  done in {time.time()-ts0:.1f}s", flush=True)
    else:
        print(f"[{idx}/{len(cases)}] SKIP {name} (complete)", flush=True)

    df = pd.read_csv(ts_path)
    ts = df["t_myr"].values
    vm = df["Vmelt_all_km3"].values
    def at_t(col, t_targ):
        k = np.searchsorted(ts, t_targ)
        return float(df[col].iloc[k]) if k < len(ts) else np.nan
    best_1m = 0.0
    for k in range(len(ts)):
        j = np.searchsorted(ts, ts[k] + 1.0)
        if j < len(ts): best_1m = max(best_1m, vm[j] - vm[k])
    t_targ = 12.0 if name.startswith("B_") else 3.45
    t410 = float(df.loc[df["d_top_all_km"] <= 410.0, "t_myr"].iloc[0]) if (df["d_top_all_km"] <= 410.0).any() else np.nan
    t250 = float(df.loc[df["d_top_all_km"] <= 250.0, "t_myr"].iloc[0]) if (df["d_top_all_km"] <= 250.0).any() else np.nan
    rows.append(dict(
        name=name, nr=kw["nr"], nz=kw["nz"],
        dr_km=round(kw["rmax_km"]/kw["nr"], 2), dz_km=round(kw["zmax_km"]/kw["nz"], 2),
        cfl=kw["cfl"], mk=kw["mk_per_dir"], dw_km=kw["dw_phase_km"],
        t_end=round(ts[-1], 3), t410=round(t410, 4) if np.isfinite(t410) else np.nan,
        t250=round(t250, 4) if np.isfinite(t250) else np.nan,
        umax_pk=round(df["umax_myr"].max(), 3),
        V660_t=at_t("V660_all_km3", t_targ), V250_t=at_t("V250_all_km3", t_targ),
        dtop_t=round(at_t("d_top_all_km", t_targ), 2),
        dT_u250_t=round(at_t("dT_u250_K", t_targ), 2),
        Vmelt_t=at_t("Vmelt_all_km3", t_targ),
        Vmelt_end=vm[-1], Vmelt_1Myr=best_1m,
        V660_max=df["V660_all_km3"].max(), V250_max=df["V250_all_km3"].max(),
        dtop_min=round(df["d_top_all_km"].min(), 2),
        hdyn_max=round(df["hdyn_max_m"].max(), 1),
        max_div=df["max_div"].max(),
        Vpond_drift_pct=round(100.0*(df["Vpond_tot_km3"].max()-df["Vpond_tot_km3"].min())/df["Vpond_tot_km3"].iloc[0], 5),
    ))
    pd.DataFrame(rows).to_csv(".tmp/pond/suite3_summary.csv", index=False)

sdf = pd.DataFrame(rows)
print(f"\n=== SUITE 3b DONE in {time.time()-t0_all:.1f}s ===")
print(sdf[["name","dr_km","dz_km","cfl","mk","dw_km","t410","t250","V660_t","V250_t","dT_u250_t","Vmelt_t","Vmelt_1Myr","dtop_min","hdyn_max"]].to_string(index=False))
