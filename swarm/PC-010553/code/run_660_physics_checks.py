#!/usr/bin/env python3
"""
Dynamic 660 km physical mechanism checks for PC-010553:
  Group A: Two-transition pyrolite (260 kg/m^3 endothermic post-spinel + 129 kg/m^3 positive-Clapeyron
           majorite-garnet at 700 km, total jump = PREM 389 kg/m^3).
  Group B: Background reference density profile step isolation (rho_lm_660 = 4252 vs PREM 4381 kg/m^3).
  Group C: Vertically resolved 660 km half-width check (dw_phase = 15 km vs 8 km on 72x48 vs 72x96).
Uses at most 2 parallel single-threaded workers.
"""
import os, subprocess, time
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEFAULT_TMP = os.environ.get("TMPDIR", os.path.join(ROOT, ".repro_tmp"))
OUT_DIR = os.environ.get("PHYS660_OUT_DIR", os.path.join(DEFAULT_TMP, "phys660"))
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
    d_gt_km=700, gamma_gt=1.5e6, drho_gt=0.0, dw_gt_km=35, rho_lm_660=4381.0,
    cfl=0.40, dt_max_myr=0.08, max_steps=3000, mk_per_dir=4, r_split_km=600,
)

def make(name, group, t_end=5.5, **over):
    kw = BASE.copy()
    kw.update(over)
    kw["t_end_myr"] = t_end
    return (name, group, kw)

CASES = [
    # Group A: Dynamic two-transition pyrolite (260 post-spinel + 129 garnet = PREM 389 kg/m^3)
    make("gt_260_129_g13_72",      "two_phase", t_end=5.5,  drho_gt=129, gamma_gt=1.3e6),
    make("gt_260_129_g15_72",      "two_phase", t_end=5.5,  drho_gt=129, gamma_gt=1.5e6),
    make("gt_260_129_g18_72",      "two_phase", t_end=5.5,  drho_gt=129, gamma_gt=1.8e6),
    make("gt_260_129_g15_96",      "two_phase", t_end=4.2,  nr=96, nz=64, drho_gt=129, gamma_gt=1.5e6, cfl=0.40, dt_max_myr=0.06),
    make("gt_260_129_d680_72",     "two_phase", t_end=5.5,  drho_gt=129, gamma_gt=1.5e6, d_gt_km=680, dw_gt_km=25),
    make("gt_260_129_d720_72",     "two_phase", t_end=5.5,  drho_gt=129, gamma_gt=1.5e6, d_gt_km=720, dw_gt_km=45),
    make("gt_260_129_B030_72",     "two_phase", t_end=12.0, B=0.30, drho_gt=129, gamma_gt=1.5e6, dt_max_myr=0.12),
    # Group B: Background rho_ref(d) step isolation (4252 vs PREM 4381 kg/m^3)
    make("ref_rhoref4381_72",      "rho_ref",   t_end=5.5,  rho_lm_660=4381.0, drho660=260),
    make("ref_rhoref4252_72",      "rho_ref",   t_end=5.5,  rho_lm_660=4252.0, drho660=260),
    make("ref_rhoref4252_dr389_72","rho_ref",   t_end=12.0, rho_lm_660=4252.0, drho660=389, dt_max_myr=0.15),
    # Group C: Vertically resolved 660 km half-width check (dw_phase = 15 vs 8 km on 72x48 vs 72x96)
    make("dw15_72x48",             "width",     t_end=4.2,  nr=72, nz=48, dw_phase_km=15, cfl=0.40, dt_max_myr=0.05),
    make("dw08_72x48",             "width",     t_end=4.2,  nr=72, nz=48, dw_phase_km=8,  cfl=0.40, dt_max_myr=0.05),
    make("dw15_72x96",             "width",     t_end=4.2,  nr=72, nz=96, dw_phase_km=15, cfl=0.45, dt_max_myr=0.05),
    make("dw08_72x96",             "width",     t_end=4.2,  nr=72, nz=96, dw_phase_km=8,  cfl=0.45, dt_max_myr=0.05),
    make("dw08_dr389_72x96",       "width",     t_end=12.0, nr=72, nz=96, dw_phase_km=8, drho660=389, cfl=0.45, dt_max_myr=0.12),
    make("F_dr389_g25_120x80_t25", "width",     t_end=25.0, nr=120, nz=80, dw_phase_km=15, drho660=389, cfl=0.45, dt_max_myr=0.12),
]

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
    v660 = df["V660_all_km3"].values
    best_1m = 0.0
    for k in range(len(ts)):
        j = np.searchsorted(ts, ts[k] + 1.0)
        if j < len(ts):
            best_1m = max(best_1m, vm[j] - vm[k])
    t410 = float(df.loc[df["d_top_all_km"] <= 410.0, "t_myr"].iloc[0]) if (df["d_top_all_km"] <= 410.0).any() else np.nan
    t250 = float(df.loc[df["d_top_all_km"] <= 250.0, "t_myr"].iloc[0]) if (df["d_top_all_km"] <= 250.0).any() else np.nan
    idx_u250 = df["V250_all_km3"].idxmax() if df["V250_all_km3"].max() > 0 else 0
    return dict(
        name=name, group=group, nr=kw["nr"], nz=kw["nz"],
        dz_km=round(kw["zmax_km"]/kw["nz"], 2),
        drho660=kw["drho660"], drho_gt=kw["drho_gt"], gamma_gt_MPa=kw["gamma_gt"]*1e-6 if kw["drho_gt"] > 0 else 0.0,
        rho_lm_660=kw["rho_lm_660"], dw_km=kw["dw_phase_km"], B=kw["B"],
        t_end=round(float(ts[-1]), 3),
        t_410_km=round(t410, 3) if np.isfinite(t410) else np.nan,
        t_250_km=round(t250, 3) if np.isfinite(t250) else np.nan,
        dtop_min_km=round(float(df["d_top_all_km"].min()), 2),
        dtop_end_km=round(float(df["d_top_all_km"].iloc[-1]), 2),
        umax_peak_myr=round(float(df["umax_myr"].max()), 3),
        V660_max_km3=float(v660.max()),
        V250_max_km3=float(df["V250_all_km3"].max()),
        Q660_peak_km3yr=round(float(df["Q660_flux_km3yr"].max()), 2),
        dT_u250_K=round(float(df.loc[idx_u250, "dT_u250_K"]), 1),
        Vmelt_end=float(vm[-1]),
        Vmelt_1Myr=float(best_1m),
        hdyn_max_m=round(float(df["hdyn_max_m"].max()), 1),
        max_div=float(df["max_div"].max()),
        Vpond_drift_pct=round(100.0*(df["Vpond_tot_km3"].max()-df["Vpond_tot_km3"].min())/df["Vpond_tot_km3"].iloc[0], 5),
        wall_s=round(dt_s, 1),
    )

if __name__ == "__main__":
    import sys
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
            print(f"DONE {res['name']:24s} ({res['nr']}x{res['nz']}) t250={str(res['t_250_km']):>6s} "
                  f"V660={res['V660_max_km3']:.2e} V250={res['V250_max_km3']:.2e} "
                  f"dT250={res['dT_u250_K']:5.1f} Vm={res['Vmelt_end']:.2e} Vm1M={res['Vmelt_1Myr']:.2e} ({res['wall_s']}s)", flush=True)
    rows.sort(key=lambda r: order[r["name"]])
    sdf = pd.DataFrame(rows)
    out_csv = os.path.join(OUT_DIR, "phys660_checks_summary.csv" if not only else "phys660_subset.csv")
    sdf.to_csv(out_csv, index=False)
    print(f"\nSaved {len(sdf)} runs to {out_csv} in {time.time()-t0_all:.1f}s")
    cols = ["name","group","nr","nz","drho660","drho_gt","gamma_gt_MPa","dw_km","t_250_km","V660_max_km3","V250_max_km3","dT_u250_K","Vmelt_end","Vmelt_1Myr","hdyn_max_m"]
    print(sdf[cols].to_string(index=False))
