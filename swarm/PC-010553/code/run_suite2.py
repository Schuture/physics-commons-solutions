#!/usr/bin/env python3
"""
Suite 2: Comprehensive 44-run axisymmetric parameter sweep for a broad Gaussian-bottom deep mantle pond
(rp_km=1030, hp_km=300 => V_pond ~ 0.90e9 km^3; hp_300_V12e8 => 1.07e9 km^3; d_pond_top_km=660).
Uniform 72x48 sweep grid (validated against 84x56..168x112 in Suite 3). Resumable.
"""
import os, sys, subprocess, time
import numpy as np
import pandas as pd

OUT_DIR = ".tmp/pond/suite2"
os.makedirs(OUT_DIR, exist_ok=True)
BIN = ".tmp/pond/axisym_pond"
env = os.environ.copy()
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    env[k] = "1"

BASE = dict(
    nr=72, nz=48, rmax_km=2400, zmax_km=1320,
    pond_shape=1, rp_km=1030, hp_km=300, edge_w_km=30, seed_amp=0.0,
    dT_pond=400, B=0.0, ecl_mode=0, ecl_frac=0.0,
    eta_um=1e20, eta_lm=3e21, d_visc_km=660, w_visc_km=25,
    Ea=300e3, zeta_c=1.0, eta_min_fac=0.01, eta_max_fac=1000.0, no_slip_top=0,
    Tp0=1600, d_lab_km=120, alpha0=3e-5, alpha_scale_km=1800, kappa=1e-6,
    gamma660=-2.5e6, drho660=260, gamma410=3.0e6, drho410=180, dw_phase_km=15,
    cfl=0.40, dt_max_myr=0.08, max_steps=1600, mk_per_dir=4, r_split_km=600,
)

def make(name, group, t_end=6.0, **over):
    kw = BASE.copy()
    kw.update(over)
    kw["t_end_myr"] = t_end
    return (name, group, kw)

cases = [
    # --- Group 1: (dT_pond, eta_um) regime grid (eta_lm = 30 * eta_um) ---
    make("g_dT200_e1e20", "dT_eta", t_end=10.0, dT_pond=200, eta_um=1e20, eta_lm=3e21, dt_max_myr=0.12),
    make("g_dT300_e1e20", "dT_eta", t_end=8.5,  dT_pond=300, eta_um=1e20, eta_lm=3e21, dt_max_myr=0.10),
    make("g_dT350_e1e20", "dT_eta", t_end=6.5,  dT_pond=350, eta_um=1e20, eta_lm=3e21),
    make("g_dT400_e1e20", "dT_eta", t_end=5.5,  dT_pond=400, eta_um=1e20, eta_lm=3e21, dump_snap=2),
    make("g_dT500_e1e20", "dT_eta", t_end=3.5,  dT_pond=500, eta_um=1e20, eta_lm=3e21),
    make("g_dT300_e3e19", "dT_eta", t_end=3.5,  dT_pond=300, eta_um=3e19, eta_lm=9e20),
    make("g_dT400_e3e19", "dT_eta", t_end=2.5,  dT_pond=400, eta_um=3e19, eta_lm=9e20),
    make("g_dT300_e3e20", "dT_eta", t_end=20.0, dT_pond=300, eta_um=3e20, eta_lm=9e21, dt_max_myr=0.20),
    make("g_dT350_e3e20", "dT_eta", t_end=18.0, dT_pond=350, eta_um=3e20, eta_lm=9e21, dt_max_myr=0.15),
    make("g_dT400_e3e20", "dT_eta", t_end=14.0, dT_pond=400, eta_um=3e20, eta_lm=9e21, dt_max_myr=0.15),
    make("g_dT500_e3e20", "dT_eta", t_end=10.0, dT_pond=500, eta_um=3e20, eta_lm=9e21, dt_max_myr=0.10),
    make("g_dT400_e1e21", "dT_eta", t_end=25.0, dT_pond=400, eta_um=1e21, eta_lm=3e22, dt_max_myr=0.25),
    make("g_dT500_e1e21", "dT_eta", t_end=20.0, dT_pond=500, eta_um=1e21, eta_lm=3e22, dt_max_myr=0.20),

    # --- Group 2: Thermochemical buoyancy number B & depth-dependent eclogite ---
    make("tc_B010_dT400", "buoyancy", t_end=8.0,  dT_pond=400, B=0.10),
    make("tc_B020_dT400", "buoyancy", t_end=10.0, dT_pond=400, B=0.20, dt_max_myr=0.10),
    make("tc_B030_dT400", "buoyancy", t_end=12.0, dT_pond=400, B=0.30, dt_max_myr=0.12),
    make("tc_B040_dT400", "buoyancy", t_end=12.0, dT_pond=400, B=0.40, dt_max_myr=0.15),
    make("tc_B060_dT400", "buoyancy", t_end=12.0, dT_pond=400, B=0.60, dt_max_myr=0.20),
    make("tc_B030_dT500", "buoyancy", t_end=6.0,  dT_pond=500, B=0.30),
    make("tc_B050_dT500", "buoyancy", t_end=10.0, dT_pond=500, B=0.50, dt_max_myr=0.12),
    make("ecl_f10_dT400", "buoyancy", t_end=7.0,  dT_pond=400, ecl_mode=1, ecl_frac=0.10),
    make("ecl_f20_dT400", "buoyancy", t_end=10.0, dT_pond=400, ecl_mode=1, ecl_frac=0.20, dt_max_myr=0.10),
    make("ecl_f10_dT500", "buoyancy", t_end=4.5,  dT_pond=500, ecl_mode=1, ecl_frac=0.10),
    make("ecl_f10_craton","buoyancy", t_end=5.0,  dT_pond=500, ecl_mode=1, ecl_frac=0.10, d_lab_km=160),

    # --- Group 3: 660/410 Phase transition parameters & ablations ---
    make("ph_g00_dT400",  "phase", t_end=4.5,  dT_pond=400, gamma660=0.0),
    make("ph_g10_dT400",  "phase", t_end=4.5,  dT_pond=400, gamma660=-1.0e6),
    make("ph_g20_dT400",  "phase", t_end=5.0,  dT_pond=400, gamma660=-2.0e6),
    make("ph_g30_dT400",  "phase", t_end=8.0,  dT_pond=400, gamma660=-3.0e6, dt_max_myr=0.10),
    make("ph_dr200_g20",  "phase", t_end=4.5,  dT_pond=400, gamma660=-2.0e6, drho660=200),
    make("ph_dr389_g25",  "phase", t_end=12.0, dT_pond=400, gamma660=-2.5e6, drho660=389, dt_max_myr=0.15),
    make("ph_alpha1e5",   "phase", t_end=12.0, dT_pond=400, alpha0=1.0e-5, alpha_scale_km=0, gamma660=-2.0e6, drho660=200, dt_max_myr=0.15),
    make("ph_no_latent",  "phase", t_end=5.5,  dT_pond=400, no_latent=1),
    make("ph_no_g410",    "phase", t_end=7.0,  dT_pond=400, gamma410=0.0),

    # --- Group 4: Viscosity jump, jump depth, rheology & boundary conditions ---
    make("vh_lm1e21",     "rheology", t_end=5.0,  dT_pond=400, eta_um=1e20, eta_lm=1e21),
    make("vh_lm1e22",     "rheology", t_end=6.5,  dT_pond=400, eta_um=1e20, eta_lm=1e22),
    make("vh_lm3e22",     "rheology", t_end=8.0,  dT_pond=400, eta_um=1e20, eta_lm=3e22, dt_max_myr=0.10),
    make("vh_dvisc1000",  "rheology", t_end=4.5,  dT_pond=400, eta_um=1e20, eta_lm=3e21, d_visc_km=1000),
    make("vh_asth3e19",   "rheology", t_end=4.5,  dT_pond=400, eta_um=1e20, eta_lm=3e21, eta_asth=3e19, d_asth_km=300),
    make("vh_Ea0",        "rheology", t_end=12.0, dT_pond=400, Ea=0.0, dt_max_myr=0.12),
    make("vh_emin005",    "rheology", t_end=5.5,  dT_pond=400, eta_min_fac=0.05),
    make("vh_emin010",    "rheology", t_end=6.0,  dT_pond=400, eta_min_fac=0.10),
    make("vh_zetac10",    "rheology", t_end=10.0, dT_pond=400, zeta_c=10.0, dt_max_myr=0.12),
    make("vh_noslip",     "rheology", t_end=5.5,  dT_pond=400, no_slip_top=1),

    # --- Group 5: Pond thickness hp at fixed V_pond ~ 0.9-1.0e9 km^3 ---
    make("hp_150",        "geometry", t_end=12.0, dT_pond=400, hp_km=150, rp_km=1457, dt_max_myr=0.15),
    make("hp_200",        "geometry", t_end=9.0,  dT_pond=400, hp_km=200, rp_km=1262, dt_max_myr=0.10),
    make("hp_450",        "geometry", t_end=4.5,  dT_pond=400, hp_km=450, rp_km=841),
    make("hp_300_V12e8",  "geometry", t_end=5.5,  dT_pond=400, hp_km=300, rp_km=1128),

    # --- Group 6: Lithosphere thickness d_lab (rifted 80 vs 120 vs cratonic 160 km) ---
    make("lab80_dT350",   "melting", t_end=6.5, dT_pond=350, d_lab_km=80),
    make("lab160_dT350",  "melting", t_end=6.5, dT_pond=350, d_lab_km=160),
    make("lab80_dT400",   "melting", t_end=5.5, dT_pond=400, d_lab_km=80),
    make("lab160_dT400",  "melting", t_end=5.5, dT_pond=400, d_lab_km=160),
    make("lab80_dT500",   "melting", t_end=3.5, dT_pond=500, d_lab_km=80),
    make("lab160_dT500",  "melting", t_end=3.5, dT_pond=500, d_lab_km=160),
]

def summarize(name, group, kw):
    df = pd.read_csv(f"{OUT_DIR}/{name}_ts.csv")
    ts = df["t_myr"].values
    vm = df["Vmelt_all_km3"].values
    ve = df["Vmelt_ecl_all_km3"].values
    vt = vm + ve
    best_1m_tot, best_1m_t, best_1m_V660 = 0.0, 0.0, 0.0
    v660 = df["V660_all_km3"].values
    for k in range(len(ts)):
        j = np.searchsorted(ts, ts[k] + 1.0)
        if j < len(ts):
            dm = vt[j] - vt[k]
            if dm > best_1m_tot:
                best_1m_tot = dm
                best_1m_t = ts[k]
            best_1m_V660 = max(best_1m_V660, v660[j] - v660[k])
    pk_qmelt = 0.0
    for k in range(len(ts)):
        j = np.searchsorted(ts, ts[k] + 0.1)
        if j < len(ts) and ts[j] > ts[k]:
            pk_qmelt = max(pk_qmelt, (vt[j] - vt[k]) / ((ts[j] - ts[k]) * 1e6))
    def t_first(arr, thresh):
        hits = np.where(arr >= thresh)[0]
        return float(ts[hits[0]]) if len(hits) else np.nan
    def t_depth(col, dmax):
        hit = df[df[col] <= dmax]
        return float(hit["t_myr"].iloc[0]) if len(hit) else np.nan
    t660 = t_first(v660, 1.5e7)
    t410 = t_depth("d_top_all_km", 410.0)
    t250 = t_depth("d_top_all_km", 250.0)
    tmelt = t_first(vt, 1.0e4)
    idx_pk_u410 = df["V410_all_km3"].idxmax() if df["V410_all_km3"].max() > 0 else 0
    idx_pk_u250 = df["V250_all_km3"].idxmax() if df["V250_all_km3"].max() > 0 else 0
    r660 = 4186.5
    al0, als = kw["alpha0"], kw["alpha_scale_km"]
    a660 = al0 * np.exp(-660.0 / als) if als > 0 else al0
    B_val = kw["B"]
    if kw.get("no_phase", 0):
        P660_eff = 0.0
    else:
        P660_th = (kw["drho660"] * abs(kw["gamma660"])) / (r660**2 * 9.81 * a660 * kw["hp_km"] * 1e3)
        P660_eff = P660_th / (1.0 - B_val) if B_val < 1 else np.inf
    return dict(
        name=name, group=group,
        dT_pond=kw["dT_pond"], B=B_val, ecl_mode=kw["ecl_mode"], ecl_frac=kw["ecl_frac"],
        eta_um=kw["eta_um"], eta_lm=kw["eta_lm"], d_visc_km=kw["d_visc_km"],
        Ea=kw["Ea"], zeta_c=kw["zeta_c"], eta_min_fac=kw["eta_min_fac"],
        gamma660_MPa=kw["gamma660"]*1e-6, drho660=kw["drho660"],
        gamma410_MPa=kw["gamma410"]*1e-6, hp_km=kw["hp_km"], rp_km=kw["rp_km"],
        d_lab_km=kw["d_lab_km"], P660_eff=round(P660_eff, 3),
        t_end=round(ts[-1], 3),
        Vpond_0=df["Vpond_tot_km3"].iloc[0],
        Vpond_drift_pct=round(100.0 * (df["Vpond_tot_km3"].max() - df["Vpond_tot_km3"].min()) / df["Vpond_tot_km3"].iloc[0], 5),
        dtop_min_km=round(df["d_top_all_km"].min(), 2),
        umax_peak_myr=round(df["umax_myr"].max(), 3),
        V660_max_km3=df["V660_all_km3"].max(),
        V410_max_km3=df["V410_all_km3"].max(),
        V250_max_km3=df["V250_all_km3"].max(),
        V660_1Myr_max=best_1m_V660,
        Q660_peak_km3yr=round(df["Q660_flux_km3yr"].max(), 2),
        Q250_peak_km3yr=round(df["Q250_flux_km3yr"].max(), 2),
        t_V660_15e6=round(t660, 3) if np.isfinite(t660) else np.nan,
        t_410_km=round(t410, 3) if np.isfinite(t410) else np.nan,
        t_250_km=round(t250, 3) if np.isfinite(t250) else np.nan,
        t_asc_410_250=round(t250 - t410, 3) if (np.isfinite(t410) and np.isfinite(t250)) else np.nan,
        t_melt_1e4=round(tmelt, 3) if np.isfinite(tmelt) else np.nan,
        dT_u410_K=round(float(df.loc[idx_pk_u410, "dT_u410_K"]), 1),
        drho_u410=round(float(df.loc[idx_pk_u410, "drho_u410"]), 2),
        C_u410=round(float(df.loc[idx_pk_u410, "C_u410_mean"]), 3),
        dT_u250_K=round(float(df.loc[idx_pk_u250, "dT_u250_K"]), 1),
        drho_u250=round(float(df.loc[idx_pk_u250, "drho_u250"]), 2),
        Vmelt_per_end=vm[-1], Vmelt_ecl_end=ve[-1], Vmelt_tot_end=vt[-1],
        Vmelt_1Myr_max=best_1m_tot, t_1Myr_start=round(best_1m_t, 3),
        peak_Qmelt_01Myr=round(pk_qmelt, 3),
        hdyn_max_m=round(df["hdyn_max_m"].max(), 1),
        max_div=df["max_div"].max(),
    )

only_groups = set(sys.argv[1:]) if len(sys.argv) > 1 else None
t0_all = time.time()
rows = []
for idx, (name, group, kw) in enumerate(cases, 1):
    if only_groups and group not in only_groups:
        continue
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
        print(f"[{idx}/{len(cases)}] RUN {name} ({group}) ...", flush=True)
        ts0 = time.time()
        r = subprocess.run(args, env=env, capture_output=True, text=True)
        if r.returncode != 0:
            print(f"  FAILED {name}: {r.stderr[-400:]}", flush=True)
            continue
        dt_s = time.time() - ts0
        last_line = [l for l in r.stderr.splitlines() if l.startswith("  step=")][-1:] or [""]
        print(f"  done in {dt_s:.1f}s | {last_line[0].strip()}", flush=True)
    else:
        print(f"[{idx}/{len(cases)}] SKIP {name} (complete)", flush=True)
    rows.append(summarize(name, group, kw))

sdf = pd.DataFrame(rows)
out_csv = ".tmp/pond/suite2_summary.csv" if not only_groups else f".tmp/pond/suite2_{'_'.join(sorted(only_groups))}.csv"
sdf.to_csv(out_csv, index=False)
print(f"\nSaved {len(sdf)} runs to {out_csv} in {time.time()-t0_all:.1f}s")
cols = ["name","group","dT_pond","B","eta_um","P660_eff","dtop_min_km","V660_max_km3","V250_max_km3","Q660_peak_km3yr","dT_u250_K","Vmelt_tot_end","Vmelt_1Myr_max","peak_Qmelt_01Myr","hdyn_max_m"]
print(sdf[cols].to_string(index=False))
