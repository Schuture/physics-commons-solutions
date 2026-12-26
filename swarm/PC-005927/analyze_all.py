"""Analyze all PC-005927 simulation datasets, export compact summary CSVs/JSON,
and generate publication-quality figures in submission/PC-005927/figures/.
"""
import json
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from theory_check import filamentation_disp, max_growth

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
TMP = os.path.join(ROOT, ".tmp", "pc005927")
OUT = os.path.dirname(__file__)
FIG = os.path.join(OUT, "figures")
DATA = os.path.join(OUT, "data")
os.makedirs(FIG, exist_ok=True)
os.makedirs(DATA, exist_ok=True)


def fit_loglog(x, y):
    lx, ly = np.log(np.asarray(x, float)), np.log(np.asarray(y, float))
    p, cov = np.polyfit(lx, ly, 1, cov=True)
    # Handle N=2 or degenerate cases
    se = float(np.sqrt(cov[0, 0])) if (len(x) > 2 and np.isfinite(cov[0, 0])) else float("nan")
    # R^2
    pred = np.polyval(p, lx)
    ss_res = float(np.sum((ly - pred) ** 2))
    ss_tot = float(np.sum((ly - np.mean(ly)) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 1.0
    return {"slope": float(p[0]), "intercept": float(p[1]), "se": se, "r2": r2}


def analyze_band_run(path, Lx, di, Pi0, kcut_di=6.0):
    d = pd.read_csv(os.path.join(path, "history.csv"))
    sp = pd.read_csv(os.path.join(path, "spectra.csv"))
    k1 = 2.0 * np.pi / Lx
    rows = []
    for tv, g in sp.groupby("t"):
        m1 = float(g.loc[g["k_de"] <= 1.1 * k1, "MB_z"].sum() / Pi0)
        g2 = g.loc[(g["k_de"] > 1.1 * k1) & (g["k_de"] * di < kcut_di)]
        g2_lo = g.loc[(g["k_de"] > 1.1 * k1) & (g["k_de"] * di < 3.0)]
        g_hi = g.loc[g["k_de"] * di >= 10.0]
        m2_z = float(g2["MB_z"].sum() / Pi0) if len(g2) else 0.0
        m2_xy = float(g2["MB_xy"].sum() / Pi0) if len(g2) else 0.0
        m2_lo = float(g2_lo["MB_z"].sum() / Pi0) if len(g2_lo) else 0.0
        kp2 = float(g2.loc[g2["MB_z"].idxmax(), "k_de"] * di) if (len(g2) and g2["MB_z"].max() > 0) else np.nan
        km2 = float((g2["k_de"] * g2["MB_z"]).sum() / max(1e-30, g2["MB_z"].sum()) * di) if len(g2) else np.nan
        hi_med = float(g_hi["MB_z"].median()) if len(g_hi) else np.nan
        rows.append((tv, m1, m2_z, m2_xy, m2_lo, kp2, km2, hi_med))
    ts = pd.DataFrame(rows, columns=["t", "m1", "m2_z", "m2_xy", "m2_lo", "kp_di", "km_di", "hi_med"])
    im = int(ts["m2_z"].idxmax())
    dE_rel = float((d["Etot"].max() - d["Etot"].min()) / d["Etot"].iloc[0])
    # Also sample at normalized times tau = t*vthi/L = 0.25, 0.50, 0.75, 1.00
    t_end = float(d["t"].iloc[-1])
    tau_end = float(d["t_vthi_L"].iloc[-1])
    at_tau = {}
    for tau in [0.25, 0.50, 0.75, 1.00]:
        if tau <= tau_end + 0.05:
            t_target = tau * (t_end / tau_end) if tau_end > 0 else 0
            idx = int((ts["t"] - t_target).abs().idxmin())
            at_tau[f"{tau:.2f}"] = {
                "t": float(ts.loc[idx, "t"]),
                "m1": float(ts.loc[idx, "m1"]),
                "m2_z": float(ts.loc[idx, "m2_z"]),
                "m2_lo": float(ts.loc[idx, "m2_lo"]),
                "kp_di": float(ts.loc[idx, "kp_di"]),
            }
    return {
        "b_tot_end": float(d["beta_inv_i"].iloc[-1]),
        "b_tot_max": float(d["beta_inv_i"].max()),
        "m1_end": float(ts["m1"].iloc[-1]),
        "m2_end": float(ts["m2_z"].iloc[-1]),
        "m2_xy_end": float(ts["m2_xy"].iloc[-1]),
        "m2_lo_end": float(ts["m2_lo"].iloc[-1]),
        "m2_pk": float(ts.loc[im, "m2_z"]),
        "m2_pk_t": float(ts.loc[im, "t"]),
        "kp_pk_di": float(ts.loc[im, "kp_di"]),
        "kp_end_di": float(ts["kp_di"].iloc[-1]),
        "km_end_di": float(ts["km_di"].iloc[-1]),
        "hi_med_end": float(ts["hi_med"].iloc[-1]),
        "Mi_max": float(d["Mi"].max()),
        "Me_max": float(d["Me"].max()),
        "Di_max": float(d["Delta_i_glob"].max()),
        "Di_end": float(d["Delta_i_glob"].iloc[-1]),
        "De_end": float(d["Delta_e_glob"].iloc[-1]),
        "dE_rel": dE_rel,
        "at_tau": at_tau,
        "hist": d,
        "ts": ts,
        "spec": sp,
    }


def strip_dfs(rec):
    return {k: v for k, v in rec.items() if k not in ("hist", "ts", "spec")}


def main():
    summary = {}

    # --- 1. EXP1-EXT: 1D3V long-time controlled pre-magnetized B_e ablation ---
    e1 = os.path.join(TMP, "exp1_ext")
    ab1_rows = []
    ab1_cases = [
        ("b0", 0.0, 0.30, "1d_m25_b0"),
        ("b1e-4", 1e-4, 0.30, "1d_m25_b1e-4"),
        ("b3e-4", 3e-4, 0.30, "1d_m25_b3e-4"),
        ("b1e-3", 1e-3, 0.30, "1d_m25_b1e-3"),
        ("b3e-3", 3e-3, 0.30, "1d_m25_b3e-3"),
        ("b1e-2", 1e-2, 0.30, "1d_m25_b1e-2"),
        ("ks0.6_b1e-2", 1e-2, 0.60, "1d_m25_ks0.6_b1e-2"),
        ("ks1.2_b3e-3", 3e-3, 1.20, "1d_m25_ks1.2_b3e-3"),
        ("ks1.2_b1e-2", 1e-2, 1.20, "1d_m25_ks1.2_b1e-2"),
        ("ks1.2_b3e-2", 3e-2, 1.20, "1d_m25_ks1.2_b3e-2"),
    ]
    ab1_data = {}
    for lbl, b0, ks, fn in ab1_cases:
        p = os.path.join(e1, fn)
        if not os.path.exists(p):
            continue
        d = pd.read_csv(os.path.join(p, "history.csv"))
        sp = pd.read_csv(os.path.join(p, "spectra.csv"))
        # Ion unstable band k*di < 2.8 (since M_i=3 => k_crit*di=3.0)
        vals = []
        for tv, g in sp.groupby("t"):
            sub = g[g["k_de"] * 5.0 < 2.8]
            vals.append((tv, sub["MB_z"].sum() / 0.0625, sub.loc[sub["MB_z"].idxmax(), "k_de"] * 5.0))
        dfv = pd.DataFrame(vals, columns=["t", "b_ion", "kp_di"])
        im = int(dfv["b_ion"].idxmax())
        rhoe0 = float(d["rho_e_eff"].iloc[0])
        ab1_rows.append({
            "case": lbl, "beta_e0": b0, "k_seed_de": ks, "k_seed_di": ks * 5.0,
            "rhoe0_kseed": rhoe0 * ks if b0 > 0 else np.inf,
            "b_tot_min": float(d["beta_inv_i"].iloc[1:].min()),
            "b_tot_max": float(d["beta_inv_i"].max()),
            "b_tot_end": float(d["beta_inv_i"].iloc[-1]),
            "b_ion_init": float(dfv["b_ion"].iloc[0]),
            "b_ion_min": float(dfv["b_ion"].iloc[1:].min()),
            "b_ion_pk": float(dfv.loc[im, "b_ion"]),
            "t_ion_pk": float(dfv.loc[im, "t"]),
            "kp_ion_pk_di": float(dfv.loc[im, "kp_di"]),
            "b_ion_end": float(dfv["b_ion"].iloc[-1]),
            "Di_init": float(d["Delta_i_glob"].iloc[0]),
            "Di_end": float(d["Delta_i_glob"].iloc[-1]),
            "dE_rel": float((d["Etot"].max() - d["Etot"].min()) / d["Etot"].iloc[0]),
        })
        ab1_data[lbl] = (d, dfv)
    df_ab1 = pd.DataFrame(ab1_rows)
    df_ab1.to_csv(os.path.join(DATA, "exp1_1d_ablation.csv"), index=False)
    summary["exp1_1d"] = ab1_rows

    # Also 2D3V clean TSC ablation (EXP3-AB)
    e3 = os.path.join(TMP, "exp3_2d")
    ab2_rows = []
    ab2_data = {}
    for b in ["0", "3e-3", "1e-2", "3e-2"]:
        p = os.path.join(e3, f"ab2d_m25_b{b}")
        if not os.path.exists(p):
            continue
        d = pd.read_csv(os.path.join(p, "history.csv"))
        sp = pd.read_csv(os.path.join(p, "spectra.csv"))
        vals = []
        for tv, g in sp.groupby("t"):
            sub = g[g["k_de"] * 5.0 < 3.0]
            vals.append((tv, sub["MB_z"].sum() / 0.0625, sub.loc[sub["MB_z"].idxmax(), "k_de"] * 5.0))
        dfv = pd.DataFrame(vals, columns=["t", "b_ion", "kp_di"])
        im = int(dfv["b_ion"].idxmax())
        ab2_rows.append({
            "beta_e0": float(b),
            "b_ion_init": float(dfv["b_ion"].iloc[0]),
            "b_ion_pk": float(dfv.loc[im, "b_ion"]),
            "t_ion_pk": float(dfv.loc[im, "t"]),
            "kp_ion_pk_di": float(dfv.loc[im, "kp_di"]),
            "b_ion_end": float(dfv["b_ion"].iloc[-1]),
            "Di_init": float(d["Delta_i_glob"].iloc[0]),
            "Di_end": float(d["Delta_i_glob"].iloc[-1]),
            "dE_rel": float((d["Etot"].max() - d["Etot"].min()) / d["Etot"].iloc[0]),
        })
        ab2_data[b] = (d, dfv)
    pd.DataFrame(ab2_rows).to_csv(os.path.join(DATA, "exp3_2d_beam_ablation.csv"), index=False)
    summary["exp3_2d_ab"] = ab2_rows

    # --- 2. EXP2-PAIR: Zhou22 pair-plasma benchmark ---
    e2 = os.path.join(TMP, "exp2_1d")
    pair_rows = []
    for L in [32, 64, 128, 256]:
        p = os.path.join(e2, f"pair_S0.2_L{L}")
        d = pd.read_csv(os.path.join(p, "history.csv"))
        sp = pd.read_csv(os.path.join(p, "spectra.csv"))
        sub = d[(d["t_vthi_L"] >= 0.2) & (d["t_vthi_L"] <= 1.2)]
        y = sub["Delta_e_glob"].values; t_n = sub["t_vthi_L"].values; t_raw = sub["t"].values; bi = sub["beta_inv_e"].values
        pk = len(y) - 1
        for i in range(2, len(y) - 3):
            if y[i] > y[i - 1] and y[i] > y[i + 1] and y[i] > y[i + 2] and y[i] > 0.08:
                pk = i; break
        tt = sp.iloc[(sp["t"] - t_raw[pk]).abs().argsort()[:1]]["t"].values[0]
        sg = sp[(sp["t"] == tt) & (sp["k_de"] < 2.5)]
        kw = float(sg.loc[sg["MB_z"].idxmax(), "k_de"])
        b_at_1 = float(d.loc[(d["t_vthi_L"] - 1.0).abs().idxmin(), "beta_inv_e"])
        pair_rows.append({"L_de": L, "tau_lin": float(t_n[pk]), "D_pk": float(y[pk]), "b_at_pk": float(bi[pk]), "b_at_tau1": b_at_1, "kw_de": kw})
    df_pair = pd.DataFrame(pair_rows)
    df_pair.to_csv(os.path.join(DATA, "exp2_pair_L_scan.csv"), index=False)
    summary["pair_fits"] = {
        "b_at_tau1_vs_L": fit_loglog(df_pair["L_de"], df_pair["b_at_tau1"]),
        "b_at_pk_vs_L": fit_loglog(df_pair["L_de"], df_pair["b_at_pk"]),
        "kw_de_vs_L": fit_loglog(df_pair["L_de"], df_pair["kw_de"]),
    }

    # --- 3. EXP2-L, EXP2-S, EXP2-MU, EXP2-MU1836, EXP2-ABL (1D3V shear) ---
    r_1d_L = []
    for L in [8, 16, 32, 64]:
        rec = analyze_band_run(os.path.join(e2, f"ei1d_m25_S0.5_Ldi{L}"), L * 5.0, 5.0, 0.0625, kcut_di=5.0)
        row = {"L_di": L, **strip_dfs(rec)}
        row.pop("at_tau")
        r_1d_L.append(row)
    df_1d_L = pd.DataFrame(r_1d_L)
    df_1d_L.to_csv(os.path.join(DATA, "exp2_1d_L_scan.csv"), index=False)
    summary["fit_1d_L"] = {
        "m1_vs_L": fit_loglog(df_1d_L["L_di"], df_1d_L["m1_end"]),
        "m2_lt5_vs_L": fit_loglog(df_1d_L["L_di"], df_1d_L["m2_end"]),
        "b_tot_vs_L": fit_loglog(df_1d_L["L_di"], df_1d_L["b_tot_end"]),
        "kw_end_vs_L": fit_loglog(df_1d_L["L_di"], df_1d_L["km_end_di"]),
    }

    r_1d_S = []
    for S in ["0.15", "0.25", "0.35", "0.5", "0.75", "1.0", "1.5"]:
        p = os.path.join(e2, f"ei1d_m25_S0.5_Ldi16" if S == "0.5" else f"ei1d_m25_S{S}_Ldi16")
        rec = analyze_band_run(p, 80.0, 5.0, 0.0625, kcut_di=6.0)
        row = {"S0": float(S), **strip_dfs(rec)}
        row.pop("at_tau")
        r_1d_S.append(row)
    df_1d_S = pd.DataFrame(r_1d_S)
    df_1d_S.to_csv(os.path.join(DATA, "exp2_1d_S0_scan.csv"), index=False)
    summary["fit_1d_S0"] = {
        "m1_vs_S0": fit_loglog(df_1d_S["S0"], df_1d_S["m1_end"]),
        "m2_vs_S0": fit_loglog(df_1d_S["S0"], df_1d_S["m2_end"]),
        "m2_vs_Mi": fit_loglog(df_1d_S["Mi_max"], df_1d_S["m2_end"]),
        "b_tot_vs_S0": fit_loglog(df_1d_S["S0"], df_1d_S["b_tot_end"]),
        "kw_vs_S0": fit_loglog(df_1d_S["S0"], df_1d_S["km_end_di"]),
    }

    r_1d_mu = []
    for mu in [16, 25, 64, 100]:
        di = np.sqrt(mu)
        rec = analyze_band_run(os.path.join(e2, f"ei1d_mu{mu}_Ldi16"), 16.0 * di, di, 0.0625, kcut_di=6.0)
        row = {"mi_me": mu, **strip_dfs(rec)}
        row.pop("at_tau")
        r_1d_mu.append(row)
    df_1d_mu = pd.DataFrame(r_1d_mu)
    df_1d_mu.to_csv(os.path.join(DATA, "exp2_1d_mu_scan.csv"), index=False)
    summary["fit_1d_mu"] = {
        "m1_vs_mu": fit_loglog(df_1d_mu["mi_me"], df_1d_mu["m1_end"]),
        "m2_vs_mu": fit_loglog(df_1d_mu["mi_me"], df_1d_mu["m2_end"]),
    }

    # mu=1836
    rec18 = analyze_band_run(os.path.join(e2, "ei1d_mu1836_Ldi12"), 12.0 * np.sqrt(1836.0), np.sqrt(1836.0), 25.0 * 0.0625, kcut_di=12.0)
    summary["ei1d_mu1836"] = strip_dfs(rec18)

    # 1D ablation
    abl1 = []
    for lbl, fn in [("self_consistent", "ei1d_m25_S0.5_Ldi16"), ("damp_B_until_260", "ei1d_abl_damp260"),
                    ("nu_e_iso_0.03", "ei1d_abl_nu0.03"), ("beta_e_seed_0.02", "ei1d_abl_seed0.02")]:
        rec = analyze_band_run(os.path.join(e2, fn), 80.0, 5.0, 0.0625, kcut_di=6.0)
        row = {"case": lbl, **strip_dfs(rec)}
        row.pop("at_tau")
        abl1.append(row)
    pd.DataFrame(abl1).to_csv(os.path.join(DATA, "exp2_1d_shear_ablation.csv"), index=False)
    summary["exp2_1d_abl"] = abl1

    # --- 4. EXP3-S, EXP3-L (+ EXP5 L/di=20!), EXP3-ABL, EXP5 polish, EXP4-CONV (2D3V!) ---
    e5 = os.path.join(TMP, "exp5_polish")
    r_2d_S = []
    for S in ["0.25", "0.5", "1.0", "2.0"]:
        rec = analyze_band_run(os.path.join(e3, f"ei2d_m25_Ldi8_S{S}"), 40.0, 5.0, 0.0625, kcut_di=6.0)
        row = {"S0": float(S), **strip_dfs(rec)}
        row.pop("at_tau")
        r_2d_S.append(row)
    df_2d_S = pd.DataFrame(r_2d_S)
    df_2d_S.to_csv(os.path.join(DATA, "exp3_2d_S0_scan.csv"), index=False)
    summary["fit_2d_S0"] = {
        "m1_vs_S0": fit_loglog(df_2d_S["S0"], df_2d_S["m1_end"]),
        "m2_vs_S0": fit_loglog(df_2d_S["S0"], df_2d_S["m2_end"]),
        "m2_pk_vs_S0": fit_loglog(df_2d_S["S0"], df_2d_S["m2_pk"]),
        "m2_vs_Mi": fit_loglog(df_2d_S["Mi_max"], df_2d_S["m2_end"]),
        "km_vs_S0": fit_loglog(df_2d_S["S0"], df_2d_S["km_end_di"]),
    }

    r_2d_L = []
    L_list = [(8, os.path.join(e3, "ei2d_m25_Ldi8_S0.5")),
              (12, os.path.join(e3, "ei2d_m25_Ldi12_S0.5")),
              (16, os.path.join(e3, "ei2d_m25_Ldi16_S0.5"))]
    if os.path.exists(os.path.join(e5, "ei2d_m25_Ldi20_S0.5", "spectra.csv")):
        L_list.append((20, os.path.join(e5, "ei2d_m25_Ldi20_S0.5")))
    L_recs = {}
    for L, path in L_list:
        rec = analyze_band_run(path, L * 5.0, 5.0, 0.0625, kcut_di=6.0)
        L_recs[L] = rec
        row = {"L_di": L, **strip_dfs(rec)}
        at = row.pop("at_tau")
        for tau_k in ["0.25", "0.50", "0.75", "1.00"]:
            if tau_k in at:
                row[f"m1_tau{tau_k}"] = at[tau_k]["m1"]
                row[f"m2_tau{tau_k}"] = at[tau_k]["m2_z"]
                row[f"m2lo_tau{tau_k}"] = at[tau_k]["m2_lo"]
        r_2d_L.append(row)
    df_2d_L = pd.DataFrame(r_2d_L)
    df_2d_L.to_csv(os.path.join(DATA, "exp3_2d_L_scan.csv"), index=False)
    summary["fit_2d_L"] = {
        "m1_end_vs_L": fit_loglog(df_2d_L["L_di"], df_2d_L["m1_end"]),
        "m1_tau0.25_vs_L": fit_loglog(df_2d_L["L_di"], df_2d_L["m1_tau0.25"]),
        "m1_tau0.50_vs_L": fit_loglog(df_2d_L["L_di"], df_2d_L["m1_tau0.50"]),
        "m2_end_vs_L": fit_loglog(df_2d_L["L_di"], df_2d_L["m2_end"]),
        "m2_tau0.50_vs_L": fit_loglog(df_2d_L["L_di"], df_2d_L["m2_tau0.50"]),
        "m2_pk_vs_L": fit_loglog(df_2d_L["L_di"], df_2d_L["m2_pk"]),
        "kp_pk_vs_L": fit_loglog(df_2d_L["L_di"], df_2d_L["kp_pk_di"]),
        "km_end_vs_L": fit_loglog(df_2d_L["L_di"], df_2d_L["km_end_di"]),
    }

    # 2D ablations (both S0=1.0 and S0=0.5 if present)
    abl2 = []
    for lbl, p in [
        ("S1.0_self", os.path.join(e3, "ei2d_m25_Ldi8_S1.0")),
        ("S1.0_damp150", os.path.join(e3, "ei2d_abl_damp150")),
        ("S1.0_seed0.02", os.path.join(e3, "ei2d_abl_seed0.02")),
        ("S1.0_nu0.05", os.path.join(e3, "ei2d_abl_nu0.05")),
        ("S0.5_self", os.path.join(e3, "ei2d_m25_Ldi8_S0.5")),
        ("S0.5_damp180", os.path.join(e5, "ei2d_S0.5_damp180")),
        ("S0.5_seed0.02", os.path.join(e5, "ei2d_S0.5_seed0.02")),
    ]:
        if os.path.exists(os.path.join(p, "spectra.csv")):
            rec = analyze_band_run(p, 40.0, 5.0, 0.0625, kcut_di=6.0)
            row = {"case": lbl, **strip_dfs(rec)}
            row.pop("at_tau")
            abl2.append(row)
    pd.DataFrame(abl2).to_csv(os.path.join(DATA, "exp3_2d_shear_ablation.csv"), index=False)
    summary["exp3_2d_abl"] = abl2

    # 2D mu=64 and pair2d if present
    if os.path.exists(os.path.join(e5, "ei2d_mu64_Ldi8_a24.7", "spectra.csv")):
        rec64 = analyze_band_run(os.path.join(e5, "ei2d_mu64_Ldi8_a24.7"), 64.0, 8.0, 0.0625, kcut_di=6.0)
        summary["ei2d_mu64_Ldi8"] = strip_dfs(rec64)
    if os.path.exists(os.path.join(e5, "pair2d_L64_S0.2", "spectra.csv")):
        dp2 = pd.read_csv(os.path.join(e5, "pair2d_L64_S0.2", "history.csv"))
        summary["pair2d_L64"] = {
            "b_tot_end": float(dp2["beta_inv_e"].iloc[-1]),
            "b_tot_max": float(dp2["beta_inv_e"].max()),
            "De_max": float(dp2["Delta_e_glob"].max()),
        }

    # Convergence table
    conv_rows = []
    for lbl, fn, Pi0 in [
        ("baseline (48x48, ppc=48, dt=0.45, TSC)", "ei2d_m25_Ldi8_S1.0", 0.0625),
        ("ppc=24", "conv_ppc24", 0.0625),
        ("ppc=96", "conv_ppc96", 0.0625),
        ("Nx=64 (dx=0.625)", "conv_Nx64", 0.0625),
        ("dt_fac=0.225 (dt/2)", "conv_dt_half", 0.0625),
        ("order=1 (CIC)", "conv_CIC", 0.0625),
        ("smooth=1", "conv_smooth1", 0.0625),
        ("seed=2 (99991)", "conv_seed2", 0.0625),
        ("seed=3 (424242)", "conv_seed3", 0.0625),
        ("vthe=0.15 (fixed S0)", "conv_vthe0.15", 0.0225),
        ("noise floor (S0=0)", "conv_noise", 0.0625),
    ]:
        rec = analyze_band_run(os.path.join(e3, fn), 40.0, 5.0, Pi0, kcut_di=6.0)
        row = {"run": lbl, **strip_dfs(rec)}
        row.pop("at_tau")
        conv_rows.append(row)
    df_conv = pd.DataFrame(conv_rows)
    df_conv.to_csv(os.path.join(DATA, "exp4_convergence.csv"), index=False)
    summary["conv_seeds"] = {
        "m1_mean": float(df_conv.loc[df_conv["run"].isin(["baseline (48x48, ppc=48, dt=0.45, TSC)", "seed=2 (99991)", "seed=3 (424242)"]), "m1_end"].mean()),
        "m1_std": float(df_conv.loc[df_conv["run"].isin(["baseline (48x48, ppc=48, dt=0.45, TSC)", "seed=2 (99991)", "seed=3 (424242)"]), "m1_end"].std(ddof=1)),
        "m2_mean": float(df_conv.loc[df_conv["run"].isin(["baseline (48x48, ppc=48, dt=0.45, TSC)", "seed=2 (99991)", "seed=3 (424242)"]), "m2_end"].mean()),
        "m2_std": float(df_conv.loc[df_conv["run"].isin(["baseline (48x48, ppc=48, dt=0.45, TSC)", "seed=2 (99991)", "seed=3 (424242)"]), "m2_end"].std(ddof=1)),
    }

    with open(os.path.join(DATA, "summary.json"), "w") as f:
        json.dump(summary, f, indent=2)

    # ================= FIGURES =================
    plt.rcParams.update({"font.size": 9.5, "axes.grid": True, "grid.alpha": 0.25})

    # Fig 1: Controlled pre-magnetized B_e ablation (1D3V long-time + 2D3V TSC + theory dispersion)
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.0))
    ax = axes[0]
    for lbl, c, ls in [("b0", "black", "-"), ("b1e-3", "#1f77b4", "-"), ("b3e-3", "#2ca02c", "-"),
                       ("b1e-2", "#d62728", "-"), ("ks1.2_b1e-2", "#9467bd", "--"), ("ks0.6_b1e-2", "#ff7f0e", ":")]:
        if lbl in ab1_data:
            _, dfv = ab1_data[lbl]
            ax.semilogy(dfv["t"] * 0.2, dfv["b_ion"], color=c, ls=ls, lw=1.6, label=lbl)
    ax.set_xlabel(r"$t\,\omega_{pi}$")
    ax.set_ylabel(r"$\beta_{i}^{-1}(k d_i < 2.8)$")
    ax.set_title("1D3V ablation ($m_i/m_e=25, M_i=3$)")
    ax.legend(fontsize=7.5, ncol=2)

    ax = axes[1]
    for b, c in [("0", "black"), ("3e-3", "#2ca02c"), ("1e-2", "#d62728"), ("3e-2", "#9467bd")]:
        if b in ab2_data:
            _, dfv = ab2_data[b]
            ax.semilogy(dfv["t"] * 0.2, dfv["b_ion"], color=c, lw=1.7, label=rf"$\beta_{{e,0}}^{{-1}}={b}$")
    ax.set_xlabel(r"$t\,\omega_{pi}$")
    ax.set_ylabel(r"$\beta_{i}^{-1}(k d_i < 3.0)$")
    ax.set_title("2D3V TSC ablation (2D tangled $B_z$)")
    ax.legend(fontsize=8)

    ax = axes[2]
    ess = np.linspace(0, 1, 25)
    for mu, col in [(25, "#1f77b4"), (100, "#d62728"), (1836, "#2ca02c")]:
        vti = 0.25 / np.sqrt(mu); wpi = 1.0 / np.sqrt(mu); ui = 3.0 * vti
        gs = [max_growth(vti, ui, wpi, 0.25, 1.0, e_screen=e)[1] for e in ess]
        ax.plot(ess, gs, color=col, lw=1.8, label=rf"$m_i/m_e={mu}$")
    ax.set_xlabel(r"Electron screening weight $f_e$ ($1$=unmag, $0$=frozen)")
    ax.set_ylabel(r"$\gamma_{\max}/\omega_{pi}$ ($M_i=3, T_i=T_e$)")
    ax.set_title("Exact kinetic dispersion vs $e^-$ screening")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig1_ablation_and_dispersion.png"), dpi=160)
    plt.close(fig)

    # Fig 2: Scaling tests (L/di and S0/Mi) separating m=1 slippage vs m>=2 ion filamentation
    fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.6))
    # (a) L/di scaling: 1D & 2D
    ax = axes[0, 0]
    ax.loglog(df_1d_L["L_di"], df_1d_L["m1_end"], "o-", color="#1f77b4", label=rf"1D $m=1$ (fit {summary['fit_1d_L']['m1_vs_L']['slope']:.2f})")
    ax.loglog(df_1d_L["L_di"], df_1d_L["m2_end"], "s--", color="#1f77b4", alpha=0.8, label=rf"1D $m\geq 2,kd_i<5$ ({summary['fit_1d_L']['m2_lt5_vs_L']['slope']:.2f})")
    ax.loglog(df_2d_L["L_di"], df_2d_L["m1_end"], "o-", color="#d62728", label=rf"2D $m=1$ ({summary['fit_2d_L']['m1_end_vs_L']['slope']:.2f})")
    ax.loglog(df_2d_L["L_di"], df_2d_L["m2_end"], "s--", color="#d62728", alpha=0.8, label=rf"2D $m\geq 2,kd_i<6$ ({summary['fit_2d_L']['m2_end_vs_L']['slope']:.2f})")
    Lr = np.array([7, 70], float)
    ax.loglog(Lr, 0.03 * (Lr / 10.0) ** (-0.5), "k:", lw=1.2, label=r"Zhou22 $(L/d_i)^{-1/2}$")
    ax.loglog(Lr, 0.1 * (Lr / 10.0) ** (-2.0), "k-.", lw=1.0, alpha=0.6, label=r"Slippage $(L/d_i)^{-2}$")
    ax.set_xlabel(r"$L/d_i$"); ax.set_ylabel(r"$\beta_{i}^{-1}$ at $t v_{{\rm th},i}/L = 1$")
    ax.set_title(r"Scale-separation scan ($m_i/m_e=25, S_0=0.5$)")
    ax.legend(fontsize=7.2, loc="best")

    # (b) S0 / Mi scaling: 1D & 2D
    ax = axes[0, 1]
    ax.loglog(df_1d_S["S0"], df_1d_S["m1_end"], "o-", color="#1f77b4", label=rf"1D $m=1$ ({summary['fit_1d_S0']['m1_vs_S0']['slope']:.2f})")
    ax.loglog(df_1d_S["S0"], df_1d_S["m2_end"], "s--", color="#1f77b4", alpha=0.8, label=rf"1D $m\geq 2$ ({summary['fit_1d_S0']['m2_vs_S0']['slope']:.2f})")
    ax.loglog(df_2d_S["S0"], df_2d_S["m1_end"], "o-", color="#d62728", label=rf"2D $m=1$ ({summary['fit_2d_S0']['m1_vs_S0']['slope']:.2f})")
    ax.loglog(df_2d_S["S0"], df_2d_S["m2_end"], "s--", color="#d62728", alpha=0.8, label=rf"2D $m\geq 2$ ({summary['fit_2d_S0']['m2_vs_S0']['slope']:.2f})")
    Sr = np.array([0.15, 2.2])
    ax.loglog(Sr, 0.02 * (Sr / 0.5) ** 0.25, "k:", lw=1.2, label=r"Zhou22 $M_i^{1/4}$")
    ax.loglog(Sr, 0.015 * (Sr / 0.5) ** 2.0, "k-.", lw=1.0, alpha=0.6, label=r"Reservoir $S_0^{2}$")
    ax.set_xlabel(r"Driving strength $S_0$"); ax.set_ylabel(r"$\beta_i^{-1}$ at $t v_{{\rm th},i}/L=1$")
    ax.set_title(r"Shear-strength scan (1D $L/d_i=16$, 2D $L/d_i=8$)")
    ax.legend(fontsize=7.2)

    # (c) k_w * d_i vs L/di and S0
    ax = axes[1, 0]
    ax.loglog(df_1d_L["L_di"], df_1d_L["km_end_di"], "s-", color="#1f77b4", label=r"1D $\langle k \rangle_{m\geq 2} d_i$")
    ax.loglog(df_2d_L["L_di"], df_2d_L["km_end_di"], "o-", color="#d62728", label=r"2D $\langle k \rangle_{m\geq 2} d_i$")
    ax.loglog(df_2d_L["L_di"], df_2d_L["kp_pk_di"], "^--", color="#2ca02c", label=r"2D $k_{\rm peak,pk} d_i$")
    ax.loglog(Lr, 2.5 * (Lr / 10.0) ** (-0.25), "k:", lw=1.2, label=r"Zhou22 $(L/d_i)^{-1/4}$")
    ax.set_xlabel(r"$L/d_i$"); ax.set_ylabel(r"$k_w d_i$ ($m\geq 2$)")
    ax.set_title(r"Peak/mean wavenumber vs $L/d_i$")
    ax.legend(fontsize=7.8)

    # (d) Mass-ratio scan (1D fixed L/di=16, fixed a0_hat_i=24.67) + 2D mu=64
    ax = axes[1, 1]
    ax.loglog(df_1d_mu["mi_me"], df_1d_mu["m1_end"], "o-", color="#1f77b4", label=rf"1D $m=1$ (fit {summary['fit_1d_mu']['m1_vs_mu']['slope']:.2f})")
    ax.loglog(df_1d_mu["mi_me"], df_1d_mu["m2_end"], "s--", color="#2ca02c", label=rf"1D $m\geq 2$ ({summary['fit_1d_mu']['m2_vs_mu']['slope']:.2f})")
    mur = np.array([12, 120], float)
    ax.loglog(mur, 0.04 * (mur / 25.0) ** (-2.0), "k-.", lw=1.0, alpha=0.7, label=r"Slippage $\mu^{-2}$")
    ax.set_xlabel(r"Mass ratio $\mu = m_i/m_e$"); ax.set_ylabel(r"$\beta_i^{-1}$ at $t v_{{\rm th},i}/L=1$")
    ax.set_title(r"Mass-ratio scan ($L/d_i=16, \hat{a}_{0,i}=24.7$)")
    ax.legend(fontsize=8)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig2_scaling_tests.png"), dpi=160)
    plt.close(fig)

    # Fig 3: 2D Bz spatial structure & 1D vs 2D time evolution + convergence
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.0))
    bz_path = os.path.join(e5, "ei2d_m25_Ldi20_S0.5", "Bz_final.csv")
    if not os.path.exists(bz_path):
        bz_path = os.path.join(e3, "ei2d_m25_Ldi8_S0.5", "Bz_final.csv")
        ttl = r"2D $B_z(x,y)$ ($L/d_i=8, S_0=0.5$)"
        Lx_p = 40.0
    else:
        ttl = r"2D $B_z(x,y)$ ($L/d_i=20, S_0=0.5$)"
        Lx_p = 100.0
    bz = np.loadtxt(bz_path, delimiter=",")
    im = axes[0].imshow(bz.T, origin="lower", extent=[0, Lx_p / 5.0, 0, Lx_p / 5.0], cmap="RdBu_r", aspect="equal")
    fig.colorbar(im, ax=axes[0], shrink=0.85, label=r"$B_z$")
    axes[0].set_xlabel(r"$x/d_i$"); axes[0].set_ylabel(r"$y/d_i$"); axes[0].set_title(ttl)

    ax = axes[1]
    for L, col in [(8, "#1f77b4"), (12, "#ff7f0e"), (16, "#2ca02c"), (20, "#d62728")]:
        if L in L_recs:
            ts = L_recs[L]["ts"]
            tau = ts["t"] / (L * 100.0)
            ax.semilogy(tau, ts["m1"], color=col, ls="-", lw=1.4, label=rf"$L/d_i={L}$ $m=1$")
            ax.semilogy(tau, ts["m2_z"], color=col, ls="--", lw=1.6, label=rf"$L/d_i={L}$ $m\geq 2$")
    ax.set_xlabel(r"$t v_{{\rm th},i}/L$"); ax.set_ylabel(r"$\beta_i^{-1}$")
    ax.set_title("2D3V slippage vs ion band evolution")
    ax.legend(fontsize=6.6, ncol=2)

    ax = axes[2]
    # Convergence bar/scatter
    subc = df_conv.iloc[:9]
    y_pos = np.arange(len(subc))
    ax.errorbar(subc["m1_end"], y_pos - 0.15, fmt="o", color="#1f77b4", label=r"$m=1$")
    ax.errorbar(subc["m2_end"], y_pos + 0.15, fmt="s", color="#d62728", label=r"$m\geq 2$")
    ax.set_xscale("log")
    ax.set_yticks(y_pos)
    ax.set_yticklabels([r.replace(" (48x48, ppc=48, dt=0.45, TSC)", "") for r in subc["run"]], fontsize=7.5)
    ax.set_xlabel(r"$\beta_i^{-1}$ at $t v_{{\rm th},i}/L=1$")
    ax.set_title(r"2D3V conv. ($m_i/m_e\!=\!25, L/d_i\!=\!8, S_0\!=\!1$)", fontsize=9.2)
    ax.legend(fontsize=8)
    fig.tight_layout(pad=1.2)
    fig.savefig(os.path.join(FIG, "fig3_2d_structure_and_convergence.png"), dpi=160)
    plt.close(fig)

    print("Saved summary.json, CSVs, and 3 figures.")
    print(json.dumps({k: summary[k] for k in ["pair_fits", "fit_1d_L", "fit_1d_S0", "fit_1d_mu", "fit_2d_L", "fit_2d_S0", "conv_seeds"]}, indent=2))


if __name__ == "__main__":
    main()
