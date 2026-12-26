#!/usr/bin/env python3
"""
Analyze all converged EPM causal-ablation data + exact dense-matrix linear stability data,
export clean summary JSON/CSVs to submission/PC-002523/data/, and print full publication tables.
"""
import glob, json, os, numpy as np, pandas as pd
from scipy.optimize import curve_fit

ROOT = ""
EPM_DIR = f"{ROOT}/.tmp/PC-002523/epm_suite"
DATA_OUT = f"{ROOT}/submission/PC-002523/data"
os.makedirs(DATA_OUT, exist_ok=True)

def load_stats(fn):
    df = pd.read_csv(fn)
    n = len(df)
    res = {"n": n}
    for col in df.columns:
        if col in ("mode", "L", "w0", "gdot", "dt", "seed"):
            continue
        v = df[col].values.astype(float)
        if col.startswith("gam_") or col == "prop_time":
            v_pos = v[v > 0]
            res[col + "_valid"] = int(len(v_pos))
            if len(v_pos) > 0:
                res[col] = float(np.mean(v_pos))
                res[col + "_se"] = float(np.std(v_pos, ddof=1) / np.sqrt(len(v_pos))) if len(v_pos) > 1 else 0.0
            else:
                res[col] = None
                res[col + "_se"] = None
        else:
            res[col] = float(np.mean(v))
            res[col + "_se"] = float(np.std(v, ddof=1) / np.sqrt(n)) if n > 1 else 0.0
    return res

# 1. Master (w0, gdot, mode) table at L=128
master_rows = []
for w0 in [0.03, 0.05, 0.10, 0.16, 0.25]:
    for gdot in [1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 1e-1]:
        for mode in ["2D", "1D", "MF", "MF0"]:
            fn = f"{EPM_DIR}/grid_{mode}_L128_w{w0:.2f}_g{gdot:.0e}.csv"
            if not os.path.exists(fn) or os.path.getsize(fn) < 200:
                continue
            st = load_stats(fn)
            st.update({"w0": w0, "gdot": gdot, "mode": mode, "L": 128})
            master_rows.append(st)

df_master = pd.DataFrame(master_rows)
df_master.to_csv(f"{DATA_OUT}/epm_master_L128.csv", index=False)

# 2. System-size scaling table (L=64..1024)
size_rows = []
for fn in sorted(glob.glob(f"{EPM_DIR}/size_*.csv")):
    base = os.path.basename(fn)
    parts = base.replace(".csv", "").split("_")
    # size_2D_L128_w0.05_g1e-03
    mode = parts[1]
    L = int(parts[2][1:])
    w0 = float(parts[3][1:])
    gdot = float(parts[4][1:])
    st = load_stats(fn)
    st.update({"mode": mode, "L": L, "w0": w0, "gdot": gdot})
    size_rows.append(st)
df_size = pd.DataFrame(size_rows).sort_values(["w0", "gdot", "mode", "L"])
df_size.to_csv(f"{DATA_OUT}/epm_size_scaling.csv", index=False)

# 3. dt convergence table
dt_rows = []
for fn in sorted(glob.glob(f"{EPM_DIR}/dtconv_*.csv")):
    base = os.path.basename(fn).replace(".csv", "")
    parts = base.split("_")
    w0 = float(parts[3][1:])
    gdot = float(parts[4][1:])
    dt = float(parts[5][2:])
    st = load_stats(fn)
    st.update({"w0": w0, "gdot": gdot, "dt": dt, "L": 128, "mode": "2D"})
    dt_rows.append(st)
df_dt = pd.DataFrame(dt_rows).sort_values(["w0", "gdot", "dt"], ascending=[True, True, False])
df_dt.to_csv(f"{DATA_OUT}/epm_dt_convergence.csv", index=False)

# 4. Robustness table (1D+noise and quenched threshold disorder)
rob_rows = []
for fn in sorted(glob.glob(f"{EPM_DIR}/rob_*.csv")):
    base = os.path.basename(fn).replace(".csv", "")
    parts = base.split("_")
    if parts[1] == "1Dnoise":
        kind, mode = "1D_noise", "1D"
        w0 = float(parts[3][1:])
        gdot = float(parts[4][1:])
    else:
        kind, mode = "thresh", parts[2]
        w0 = float(parts[4][1:])
        gdot = float(parts[5][1:])
    st = load_stats(fn)
    st.update({"kind": kind, "mode": mode, "w0": w0, "gdot": gdot, "L": 128})
    rob_rows.append(st)
df_rob = pd.DataFrame(rob_rows).sort_values(["w0", "gdot", "kind", "mode"])
df_rob.to_csv(f"{DATA_OUT}/epm_robustness.csv", index=False)

# 5. Steady-state Herschel-Bulkley curve
hb_rows = []
for fn in sorted(glob.glob(f"{EPM_DIR}/hb_*.csv")):
    gdot = float(os.path.basename(fn).replace(".csv", "").split("_")[-1][1:])
    st = load_stats(fn)
    st.update({"gdot": gdot, "L": 128})
    hb_rows.append(st)
df_hb = pd.DataFrame(hb_rows).sort_values("gdot")
df_hb.to_csv(f"{DATA_OUT}/epm_hb_flowcurve.csv", index=False)

# 6. Exact linear stability PDE summary + omega_max jump diagnostic
ls_rows = []
for w0 in [0.03, 0.05, 0.10, 0.16, 0.25]:
    for gdot in [1e-4, 1e-3, 1e-2, 1e-1]:
        for alphaD in [0.0, 0.1546]:
            fn = f"{EPM_DIR}/linstab_w{w0:.2f}_g{gdot:.0e}_a{alphaD:.2f}.csv"
            if not os.path.exists(fn):
                continue
            df = pd.read_csv(fn)
            idx_pk = int(df["sigma"].idxmax())
            g_pk = float(df["gamma"].iloc[idx_pk])
            pk_sig = float(df["sigma"].iloc[idx_pk])
            # Where omega_real first exceeds macroscopic instability threshold (0.1/tau_0 and 50*gdot)
            om = df["omega_real"].values
            gam = df["gamma"].values
            dsig = df["dsigma_dgamma"].values
            p1 = df["P_at_1"].values
            # Find first gamma > 0.05 where dsig <= 0
            m_sl = (gam > 0.05) & (dsig <= 0.0)
            g_sl = float(gam[m_sl][0]) if np.any(m_sl) else np.nan
            # Find omega_real at g_pk, and max omega_real
            om_pk = float(om[idx_pk])
            om_max = float(np.max(om))
            # Find first gamma where omega_real > 0.25 (O(1/tau_0) catastrophic growth)
            m_om = (gam > 0.05) & (om > 0.25)
            g_om25 = float(gam[m_om][0]) if np.any(m_om) else np.nan
            # Integrated amplification int_0^{g_pk} (om/gdot) dgam vs int_{g_pk}^{g_pk+0.05} (om/gdot) dgam
            ls_rows.append({
                "w0": w0, "gdot": gdot, "alphaD": alphaD,
                "pk_sig": pk_sig, "gam_peak": g_pk, "gam_slope0": g_sl,
                "omega_at_peak": om_pk, "omega_max": om_max,
                "gam_omega_025": g_om25, "P1_at_peak": float(p1[idx_pk]),
                "max_neg_slope": float(np.max(-dsig)),
            })
df_ls = pd.DataFrame(ls_rows)
df_ls.to_csv(f"{DATA_OUT}/epm_linstab_exact.csv", index=False)

# Print key quantitative fits and diagnostics
print("=== A. EXACT LINEAR STABILITY (alphaD=0 vs alphaD=0.1546) ===")
for _, r in df_ls[df_ls["gdot"].isin([1e-4, 1e-3, 1e-2, 1e-1])].iterrows():
    if r.w0 in (0.03, 0.05, 0.10, 0.16, 0.25) and r.gdot in (1e-3, 1e-2):
        print(f"w0={r.w0:.2f} gdot={r.gdot:.0e} aD={r.alphaD:.4f}: pk_sig={r.pk_sig:.4f} g_pk={r.gam_peak:.4f} "
              f"P1(pk)={r.P1_at_peak:.3f} om(pk)={r.omega_at_peak:+.3f} om_max={r.omega_max:+.3f} max_nsl={r.max_neg_slope:.2f}")

print("\n=== B. PROPAGATION TIME POWER-LAW SCALING tau_prop(L) ~ L^z_b (2D EPM) ===")
fits = {}
for (w0, gdot), grp in df_size[df_size["mode"] == "2D"].groupby(["w0", "gdot"]):
    Ls = grp["L"].values.astype(float)
    pts = grp["prop_time"].values.astype(float)
    gns = grp["gam_nuc_l10"].values.astype(float)
    c1n = grp["C1D_at_nuc10"].values.astype(float)
    if len(Ls) >= 4:
        slope, intercept = np.polyfit(np.log(Ls), np.log(pts), 1)
        # Also fit gam_nuc_l10 = a - b * sqrt(ln L) (extreme-value Gaussian scaling!)
        b_ev, a_ev = np.polyfit(np.sqrt(np.log(Ls)), gns, 1)
        c1_L = c1n * Ls
        fits[f"w{w0:.2f}_g{gdot:.0e}"] = {
            "z_b": float(slope), "prefactor": float(np.exp(intercept)),
            "ev_a": float(a_ev), "ev_b": float(-b_ev),
            "C1D_times_L_mean": float(np.mean(c1_L)), "C1D_times_L_std": float(np.std(c1_L)),
        }
        print(f"w0={w0:.2f} gdot={gdot:.0e} (L={list(Ls.astype(int))}): z_b={slope:.3f} (A={np.exp(intercept):.3f}), "
              f"g_nuc = {a_ev:.4f} - {-b_ev:.4f}*sqrt(ln L), C1D(nuc)*L = {np.mean(c1_L):.1f} ± {np.std(c1_L):.1f}")

print("\n=== C. THRESHOLD-INVARIANCE CHECK AT L=256, 512, 1024 (w0=0.05, gdot=1e-3 & 3e-3) ===")
for _, r in df_size[(df_size["mode"] == "2D") & (df_size["w0"] == 0.05) & (df_size["L"] >= 256)].iterrows():
    print(f"L={int(r.L):4d} gdot={r.gdot:.0e}: g_1st={r.gam_first:.4f} < g_l6={r.gam_nuc_l6:.4f} < g_l10={r.gam_nuc_l10:.4f} "
          f"< g_l16={r.gam_nuc_l16:.4f} | g_aniso={r.gam_nuc_aniso:.4f} | g_B01={r.gam_nuc_B01:.4f} | "
          f"g_pk={r.gam_peak:.4f} | g_l8f={r.gam_nuc_l8frac:.4f} | g_sp={r.gam_span:.4f} | sl(l10)={r.dsig_dgam_at_nuc10:+.2f}")

print("\n=== D. CAUSAL CROSSOVER RATE gdot_*(w0, L=128) ===")
for w0 in [0.03, 0.05, 0.10, 0.16, 0.25]:
    sub2d = df_master[(df_master.w0 == w0) & (df_master.mode == "2D")].sort_values("gdot")
    sub1d = df_master[(df_master.w0 == w0) & (df_master.mode == "1D")].sort_values("gdot")
    submf0 = df_master[(df_master.w0 == w0) & (df_master.mode == "MF0")].sort_values("gdot")
    print(f"\n  w0 = {w0:.2f} (L=128):")
    for _, r2 in sub2d.iterrows():
        g = r2.gdot
        r1 = sub1d[sub1d.gdot == g].iloc[0]
        r0 = submf0[submf0.gdot == g].iloc[0]
        preempt_1d = r2.gam_span < r1.gam_peak
        preempt_mf0 = r2.gam_span < r0.gam_peak
        nuc_before_pk = (r2.gam_nuc_l10 is not None) and (r2.gam_nuc_l10 < r2.gam_peak)
        print(f"    gdot={g:7.0e}: 2D(n10={r2.gam_nuc_l10:.4f}, pk={r2.gam_peak:.4f}, sp={r2.gam_span:.4f}, sl={r2.dsig_dgam_at_nuc10:+6.2f}, C1D={r2.C1D_at_nuc10:.3f}->{r2.C1D_at_span:.3f}, pt={r2.prop_time:5.1f}) "
              f"| 1D(pk={r1.gam_peak:.4f}) | MF0(pk={r0.gam_peak:.4f}) | sp<1D:{preempt_1d} sp<MF0:{preempt_mf0}")

with open(f"{DATA_OUT}/epm_fits.json", "w") as f:
    json.dump(fits, f, indent=2)
print("\nSaved clean EPM CSVs and epm_fits.json to submission/PC-002523/data/!")
