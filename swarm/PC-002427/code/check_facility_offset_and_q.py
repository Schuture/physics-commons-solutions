import os
"""Quick check: facility-separated global fits (physical D >= 0) & g_invyp(Re_tau) drift."""
import math
import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from explore_and_audit import (
    load_piro_pipe, load_piro_chan, load_hoyas_10k, load_superpipe, load_melb_tbl
)
from run_full_analysis import boxcox_power
from deep_followup import fit_ext

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results")

piro_pipe = {t: load_piro_pipe(t) for t in ["2000", "3000", "6000", "12000"]}
piro_chan = {t: load_piro_chan(t) for t in ["2000", "4000"]}
df_h = pd.read_csv(f"{OUT}/hoyas10k_moments_mc.csv")
superpipe = load_superpipe()
melb_tbl = load_melb_tbl()

print("=== 1. SEPARATE SINGLE-FACILITY POOLED FITS (y+ >= 400, Y <= 0.30, equal wt per Re_tau) ===")
facs = [
    ("PiroPipe_2k_3k_6k_12k", [piro_pipe[t] for t in ["2000", "3000", "6000", "12000"]]),
    ("Superpipe_C4_C5_C6_C8_C9", [superpipe[i] for i in [3, 4, 5, 7, 8]]),
    ("ChanDNS_2k_4k_10k", [piro_chan["2000"], piro_chan["4000"],
                           dict(name="Hoyas10k", retau=10049.3, Y=df_h["Y"].values, yp=df_h["yp"].values, uu=df_h["M1"].values)]),
    ("MelbTBL_6k_10k_14k_20k", melb_tbl),
]
rows = []
for fname, dlist in facs:
    Ys, yps, Ms, ws = [], [], [], []
    for d in dlist:
        m = (d["yp"] >= 400) & (d["Y"] <= 0.30)
        Ys.append(d["Y"][m]); yps.append(d["yp"][m]); Ms.append(d["uu"][m])
        ws.append(np.full(m.sum(), math.sqrt(float(m.sum()))))
    Yg, ypg, Mg, wg = np.concatenate(Ys), np.concatenate(yps), np.concatenate(Ms), np.concatenate(ws)
    print(f"\n  [{fname}] (Re_tau = {[round(d['retau']) for d in dlist]})")
    for mod in ["M0_log", "M2_P018", "M1_BD025", "M6_log_invyp", "M9_P018_invyp", "M7_BD_invyp",
                "M4_log_lin", "M5_BD_lin", "M8_log_lin_invyp", "M8c_P018_lin_invyp", "M8b_BD_lin_invyp",
                "M_free_invyp", "M_free_lin_invyp"]:
        f = fit_ext(Yg, ypg, Mg, mod, sigma=wg)
        wrmse = float(np.sqrt(np.sum(((Mg - f["pred"]) / wg)**2) / np.sum(1.0 / wg**2)))
        rows.append(dict(facility=fname, model=mod, k=f["k"], wrmse=wrmse,
                         params={kk: round(vv, 3) for kk, vv in f["params"].items()}))
        if mod in ["M0_log", "M2_P018", "M1_BD025", "M6_log_invyp", "M9_P018_invyp", "M7_BD_invyp",
                   "M8_log_lin_invyp", "M8b_BD_lin_invyp", "M_free_invyp", "M_free_lin_invyp"]:
            print(f"    {mod:18s} (k={f['k']}): wRMSE={wrmse:.4f}  { {kk: round(vv, 3) for kk, vv in f['params'].items()} }")

pd.DataFrame(rows).to_csv(f"{OUT}/single_facility_pooled_fits.csv", index=False)

print("\n=== 2. PIPE COMBINED WITH FACILITY INTERCEPT SHIFT Delta_SP (PiroPipe vs Superpipe C4,5,6,8,9; y+>=400, Y<=0.30) ===")
Ys, yps, Ms, ws, is_sp = [], [], [], [], []
for d in [piro_pipe[t] for t in ["2000", "3000", "6000", "12000"]]:
    m = (d["yp"] >= 400) & (d["Y"] <= 0.30)
    Ys.append(d["Y"][m]); yps.append(d["yp"][m]); Ms.append(d["uu"][m])
    ws.append(np.full(m.sum(), math.sqrt(float(m.sum())))); is_sp.append(np.zeros(m.sum()))
for d in [superpipe[i] for i in [3, 4, 5, 7, 8]]:
    m = (d["yp"] >= 400) & (d["Y"] <= 0.30)
    Ys.append(d["Y"][m]); yps.append(d["yp"][m]); Ms.append(d["uu"][m])
    ws.append(np.full(m.sum(), math.sqrt(float(m.sum())))); is_sp.append(np.ones(m.sum()))
Yg, ypg, Mg, wg, spf = map(np.concatenate, [Ys, yps, Ms, ws, is_sp])
for gname, g, use_lin, use_inv in [
    ("log+Delta", 0.0, False, False), ("P018+Delta", 0.18, False, False), ("BD025+Delta", 0.25, False, False),
    ("log+invyp+Delta", 0.0, False, True), ("P018+invyp+Delta", 0.18, False, True), ("BD025+invyp+Delta", 0.25, False, True),
    ("log+lin+invyp+Delta", 0.0, True, True), ("P018+lin+invyp+Delta", 0.18, True, True), ("BD025+lin+invyp+Delta", 0.25, True, True),
]:
    phi = np.log(Yg) if g == 0.0 else (Yg**g - 1.0) / g
    cols = [np.ones(len(Yg)), -phi, spf]
    names = ["a", "b", "Delta_SP"]
    if use_lin: cols.append(-Yg); names.append("C")
    if use_inv: cols.append(-1.0 / ypg); names.append("D")
    X = np.column_stack(cols)
    b, *_ = np.linalg.lstsq(X / wg[:, None], Mg / wg, rcond=None)
    pred = X @ b
    wrmse = float(np.sqrt(np.sum(((Mg - pred) / wg)**2) / np.sum(1.0 / wg**2)))
    print(f"  {gname:22s}: wRMSE={wrmse:.4f}  {dict(zip(names, np.round(b, 3)))}")

def fun_f(x):
    return (Mg - (boxcox_power(Yg, x[0], x[1], x[2]) + x[3]*spf - x[4]/ypg)) / wg
rf = least_squares(fun_f, [2.0, 1.5, 0.1, -0.4, 500.0])
wrmse = float(np.sqrt(np.sum((rf.fun)**2) / np.sum(1.0 / wg**2)))
print(f"  {'free+invyp+Delta':22s}: wRMSE={wrmse:.4f}  g={rf.x[2]:.3f}, b={rf.x[1]:.3f}, Delta_SP={rf.x[3]:.3f}, D={rf.x[4]:.1f}")

def fun_fl(x):
    return (Mg - (boxcox_power(Yg, x[0], x[1], x[2]) + x[3]*spf - x[4]*Yg - x[5]/ypg)) / wg
rfl = least_squares(fun_fl, [2.0, 1.5, 0.1, -0.4, 1.0, 500.0])
wrmse = float(np.sqrt(np.sum((rfl.fun)**2) / np.sum(1.0 / wg**2)))
print(f"  {'free+lin+invyp+Delta':22s}: wRMSE={wrmse:.4f}  g={rfl.x[2]:.3f}, b={rfl.x[1]:.3f}, Delta_SP={rfl.x[3]:.3f}, C={rfl.x[4]:.3f}, D={rfl.x[5]:.1f}")

print("\n=== 3. DIRECT g_invyp(Re_tau) TRAJECTORY ACROSS ALL PIPE + CHAN + TBL ===")
for label, d in [
    ("PiroPipe_2000", piro_pipe["2000"]), ("PiroPipe_3000", piro_pipe["3000"]),
    ("PiroPipe_6000", piro_pipe["6000"]), ("PiroPipe_12000", piro_pipe["12000"]),
    ("PiroChan_2000", piro_chan["2000"]), ("PiroChan_4000", piro_chan["4000"]),
    ("Hoyas10k_q1", dict(retau=10049.3, Y=df_h["Y"].values, yp=df_h["yp"].values, uu=df_h["M1"].values)),
    ("MelbTBL_6k", melb_tbl[0]), ("MelbTBL_10k", melb_tbl[1]),
    ("MelbTBL_14k", melb_tbl[2]), ("MelbTBL_20k", melb_tbl[3]),
    ("Superpipe_C4", superpipe[3]), ("Superpipe_C5", superpipe[4]),
    ("Superpipe_C6", superpipe[5]), ("Superpipe_C7", superpipe[6]),
    ("Superpipe_C8", superpipe[7]), ("Superpipe_C9", superpipe[8]),
]:
    m = (d["yp"] >= 400) & (d["Y"] <= 0.30)
    f = fit_ext(d["Y"][m], d["yp"][m], d["uu"][m], "M_free_invyp")
    print(f"  {label:15s} (Re={d['retau']:6.0f}): g_invyp={f['params']['gamma']:+.3f}  D={f['params']['D']:6.1f}  b={f['params']['b']:.3f}  rmse={f['rmse']:.4f}")
