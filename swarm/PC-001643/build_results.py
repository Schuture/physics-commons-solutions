#!/usr/bin/env python3
"""
build_results.py — Unified analysis, summary tables, JSON metrics, and figures
for PC-001643 (thin-layer 2D-to-3D onset exponent beta).
Reads raw CSV/bin outputs from data/ and spde/ and writes:
  - out/summary_metrics.json
  - out/table_fluid_fits.csv
  - out/table_loo_fits.csv
  - out/table_fs_multiseed.csv
  - out/table_threshold_free.csv
  - out/table_spde_fits.csv
  - out/table_convergence.csv
  - out/table_tier2_3d.csv
  - figs/fig1_thin_layer_scaling.png
  - figs/fig2_validation_and_spde.png
"""
import os, sys, json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import analyze as an

DATA = os.path.join(HERE, "data")
SPDE = os.path.join(HERE, "spde")
OUT = os.path.join(HERE, "out")
FIGS = os.path.join(HERE, "figs")
os.makedirs(OUT, exist_ok=True)
os.makedirs(FIGS, exist_ok=True)


def load_series(fn, tmin=15.0):
    df = pd.read_csv(fn, on_bad_lines="skip")
    for c in df.columns:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    df = df.dropna()
    return df[df.t >= tmin].copy()


def summarize_fluid_point(df, e3_col="E3D", a1_col="A1", f2_col="f_act2", seed=0):
    e3, e3s, tau, dr = an.block_stats(df[e3_col].values, n_boot=400, seed=seed)
    a1, a1s, _, _ = an.block_stats(df[a1_col].values, n_boot=400, seed=seed + 11)
    f2, f2s, _, _ = an.block_stats(df[f2_col].values, n_boot=400, seed=seed + 23)
    d = dict(E2D=float(df.E2D.mean()), E3D=e3, E3D_se=e3s, A1=a1, A1_se=a1s,
             A2=2.0 * e3, A2_se=2.0 * e3s, f2=f2, f2_se=f2s, tau=tau, drift=dr,
             n=int(len(df)), tmax=float(df.t.max()))
    if "diss3D" in df.columns and "inj" in df.columns:
        d["d3_over_inj"] = float(df.diss3D.mean() / df.inj.mean())
        d["dtot_over_inj"] = float((df.diss2D.mean() + df.diss3D.mean()) / df.inj.mean())
    else:
        d["d3_over_inj"] = 0.0
        d["dtot_over_inj"] = float(df.diss2D.mean() / df.inj.mean())
    if "Euz0" in df.columns:
        d["Euz0"] = float(df.Euz0.mean())
    if "max_v2" in df.columns and "A2" in df.columns:
        d["max_v2_over_A2"] = float((df.max_v2 / df.A2).mean())
    return d


def summarize_multiseed_point(dfs, tags, seeds, q):
    """Combine independent trajectories at a fixed q using sample-weighted ensemble means
    and conservative SE = max(SE_within, SE_between), where SE_between is the exact
    unbiased variance estimator of the length-weighted mean under Var(X_k) ~ 1/N_k."""
    seed_rows = []
    per_seed = []
    ns = np.array([len(d) for d in dfs], dtype=float)
    w = ns / np.sum(ns)
    h1s, h2s = [], []
    for k, (df, tag, sd) in enumerate(zip(dfs, tags, seeds)):
        p = summarize_fluid_point(df, seed=sd)
        e = df["E3D"].values
        h = len(e) // 2
        h1s.append(float(np.mean(e[:h])))
        h2s.append(float(np.mean(e[h:])))
        per_seed.append(p)
        seed_rows.append(dict(
            q=float(q), seed_tag=tag, n_seeds=1, n=p["n"], tmax=p["tmax"],
            E2D=p["E2D"], E3D=p["E3D"], E3D_se_within=p["E3D_se"],
            E3D_se_between=np.nan, E3D_se=p["E3D_se"],
            A1=p["A1"], A1_se=p["A1_se"], A2=p["A2"], A2_se=p["A2_se"],
            f2=p["f2"], f2_se=p["f2_se"], tau=p["tau"], drift=p["drift"],
            max_v2_over_A2=p.get("max_v2_over_A2", np.nan),
            d3_over_inj=p["d3_over_inj"], dtot_over_inj=p["dtot_over_inj"],
        ))

    K = len(dfs)
    ens = dict(
        q=float(q), seed_tag="ensemble", n_seeds=K, n=int(np.sum(ns)),
        tmax=float(np.max([p["tmax"] for p in per_seed])),
        E2D=float(np.sum(w * np.array([p["E2D"] for p in per_seed]))),
        d3_over_inj=float(np.sum(w * np.array([p["d3_over_inj"] for p in per_seed]))),
        dtot_over_inj=float(np.sum(w * np.array([p["dtot_over_inj"] for p in per_seed]))),
        max_v2_over_A2=float(np.sum(w * np.array([p.get("max_v2_over_A2", np.nan) for p in per_seed]))),
        tau=float(np.sum(w * np.array([p["tau"] for p in per_seed]))),
    )
    for key in ["E3D", "A1", "A2", "f2"]:
        vals = np.array([p[key] for p in per_seed], dtype=float)
        ses = np.array([p[key + "_se"] for p in per_seed], dtype=float)
        mean = float(np.sum(w * vals))
        se_w = float(np.sqrt(np.sum((w * ses) ** 2)))
        if K >= 2:
            se_b = float(np.sqrt(np.sum(w * (vals - mean) ** 2) / (K - 1.0)))
            se_c = max(se_w, se_b)
        else:
            se_b = np.nan
            se_c = se_w
        ens[key] = mean
        ens[key + "_se"] = se_c
        if key == "E3D":
            ens["E3D_se_within"] = se_w
            ens["E3D_se_between"] = se_b
    h1_ens = float(np.sum(w * np.array(h1s)))
    h2_ens = float(np.sum(w * np.array(h2s)))
    ens["drift"] = abs(h2_ens - h1_ens) / max(abs(ens["E3D"]), 1e-30)
    seed_rows.append(ens)
    return ens, seed_rows


def fit_all_axes(rdf, x_col, sign_x, label, H_factor=np.pi, is_Re=False):
    rows = []
    if is_Re:
        axes = [
            ("Re_k", rdf[x_col].values, +1.0),
            ("nu", rdf["nu"].values, -1.0),
        ]
    else:
        xv = rdf[x_col].values
        axes = [
            ("q2", xv ** 2, -1.0),
            ("q", xv, -1.0),
            ("H", H_factor / xv, +1.0),
        ]
    for ax_name, ax_vals, sgn in axes:
        r = an.fit_power_law_joint(ax_vals, rdf.A1.values, rdf.A1_se.values,
                                   rdf.A2.values, rdf.A2_se.values, sign=sgn, n_boot=300, seed=17)
        if r is None:
            continue
        if ax_name == "q2":
            xc_q = np.sqrt(r["xc"])
            xc_se = r["xc_se"] / (2.0 * xc_q)
        elif ax_name == "H":
            xc_q = H_factor / r["xc"]
            xc_se = r["xc_se"] * (H_factor / (r["xc"] ** 2))
        elif ax_name == "nu":
            xc_q = 1.0 / (16.0 ** (4.0 / 3.0) * r["xc"])
            xc_se = xc_q * (r["xc_se"] / r["xc"])
        else:
            xc_q, xc_se = r["xc"], r["xc_se"]
        th = an.fit_single_power_law(ax_vals, rdf.f2.values, rdf.f2_se.values, sign=sgn, xc_fixed=r["xc"])
        rows.append(dict(
            dataset=label, axis=ax_name, npts=r["npts"],
            xc=float(xc_q), xc_se=float(xc_se),
            b1=r["b1"], b1_se=r["b1_se"], b2=r["b2"], b2_se=r["b2_se"],
            b2_over_b1=r["b2"] / r["b1"],
            theta=float(th[0]) if th else np.nan,
            theta_se=float(th[1]) if th else np.nan,
            chi2_red=r["chi2_red"],
            c1=r["c1"], c2=r["c2"],
        ))
    # Threshold-free f2 power laws
    lf = np.log(rdf.f2.values)
    s2 = np.polyfit(lf, np.log(rdf.A2.values), 1)[0]
    s1 = np.polyfit(lf, np.log(rdf.A1.values), 1)[0]
    tf = dict(dataset=label, b2_over_theta=float(s2), b1_over_theta=float(s1), b2_over_b1_tf=float(s2 / s1))
    return rows, tf


def compute_loo_and_windows(rdf, x_col, label, H_factor=np.pi, is_Re=False):
    """Compute complete leave-one-out and contiguous fit-window sensitivity table."""
    out = []
    subsets = [("ALL", "full", rdf)]
    for i in range(len(rdf)):
        val = rdf.iloc[i]["nu" if is_Re else x_col]
        tag = f"drop_nu={val:.5f}" if is_Re else f"drop_q={int(round(val))}"
        subsets.append((tag, "loo", rdf.drop(rdf.index[i])))
    if not is_Re and len(rdf) >= 7:
        subsets.append(("q<=46", "window", rdf[rdf[x_col] <= 46]))
        subsets.append(("q>=42", "window", rdf[rdf[x_col] >= 42]))
        subsets.append(("38<=q<=47", "window", rdf[(rdf[x_col] >= 38) & (rdf[x_col] <= 47)]))
    for sub_name, kind, sub_df in subsets:
        if len(sub_df) < 4:
            continue
        fr, _ = fit_all_axes(sub_df, x_col, +1.0 if is_Re else -1.0, label, H_factor=H_factor, is_Re=is_Re)
        for row in fr:
            row["subset"] = sub_name
            row["kind"] = kind
            out.append(row)
    return out


def main():
    fit_rows = []
    tf_rows = []
    loo_rows = []
    raw_sets = {}

    # 1. shared_fs homogeneous (N=256, kf=16, Re_k=15, alpha=0.35)
    sh_pts = []
    for fn, qs in [("t1a_shared_A.csv", [32, 38, 42, 45, 47]), ("t1a_shared_B.csv", [44, 46, 48])]:
        df = load_series(os.path.join(DATA, fn), tmin=15.0)
        for m, q in enumerate(qs):
            if q > 48:
                continue
            p = summarize_fluid_point(df, f"E3D_{m}", f"A1_{m}", f"fact2_{m}", seed=100 + q)
            p["q"] = float(q)
            sh_pts.append(p)
    df_sh = pd.DataFrame(sh_pts).sort_values("q")
    raw_sets["shared_fs"] = df_sh
    fr, tf = fit_all_axes(df_sh, "q", -1.0, "shared_fs_L16_N256", H_factor=np.pi)
    fit_rows += fr; tf_rows.append(tf)
    loo_rows += compute_loo_and_windows(df_sh, "q", "shared_fs_L16_N256", H_factor=np.pi)
    # Also seed-A only
    df_shA = df_sh[df_sh.q.isin([32, 38, 42, 45, 47])]
    fr, _ = fit_all_axes(df_shA, "q", -1.0, "shared_fs_seedA_only", H_factor=np.pi)
    fit_rows += fr

    # 2a. Original single-seed exact nonlinear freeslip varQ (N=256, kf=16, Re_k=15, alpha=0.35)
    fs_pts = []
    for q in [32, 38, 42, 44, 45, 46, 47, 48]:
        df = load_series(os.path.join(DATA, f"t1b_fs_q{q}.csv"), tmin=15.0)
        p = summarize_fluid_point(df, seed=200 + q)
        p["q"] = float(q)
        fs_pts.append(p)
    df_fs = pd.DataFrame(fs_pts).sort_values("q")
    raw_sets["fs_varQ"] = df_fs
    fr, tf = fit_all_axes(df_fs, "q", -1.0, "fs_varQ_L16_N256", H_factor=np.pi)
    fit_rows += fr; tf_rows.append(tf)
    fr, _ = fit_all_axes(df_fs[df_fs.q <= 47], "q", -1.0, "fs_varQ_q_le_47", H_factor=np.pi)
    fit_rows += fr
    fr, _ = fit_all_axes(df_fs[df_fs.q != 47], "q", -1.0, "fs_varQ_orig_drop_q47", H_factor=np.pi)
    fit_rows += fr
    fr, _ = fit_all_axes(df_fs[df_fs.q >= 38], "q", -1.0, "fs_varQ_orig_drop_q32", H_factor=np.pi)
    fit_rows += fr
    loo_rows += compute_loo_and_windows(df_fs, "q", "fs_varQ_orig_L16_N256", H_factor=np.pi)

    # 2b. Extended multi-seed exact nonlinear freeslip varQ (3 seeds at q=45,46,47,48; T_tot=205 each)
    fs_ms_pts = []
    ms_diag_rows = []
    for q in [32, 38, 42, 44, 45, 46, 47, 48]:
        dfs = [load_series(os.path.join(DATA, f"t1b_fs_q{q}.csv"), tmin=15.0)]
        tags = ["s1_orig"]
        seeds = [200 + q]
        for s_idx in [2, 3, 4]:
            fp = os.path.join(DATA, f"t1b_fs_q{q}_s{s_idx}.csv")
            if os.path.exists(fp):
                dfs.append(load_series(fp, tmin=15.0))
                tags.append(f"s{s_idx}")
                seeds.append(200 + q + 1000 * (s_idx - 1))
        ens, srows = summarize_multiseed_point(dfs, tags, seeds, q)
        fs_ms_pts.append(ens)
        ms_diag_rows += srows
    df_fs_ms = pd.DataFrame(fs_ms_pts).sort_values("q")
    raw_sets["fs_varQ_multiseed"] = df_fs_ms
    pd.DataFrame(ms_diag_rows).to_csv(os.path.join(OUT, "table_fs_multiseed.csv"), index=False)

    fr, tf = fit_all_axes(df_fs_ms, "q", -1.0, "fs_varQ_multiseed_L16_N256", H_factor=np.pi)
    fit_rows += fr; tf_rows.append(tf)
    fr, _ = fit_all_axes(df_fs_ms[df_fs_ms.q <= 47], "q", -1.0, "fs_varQ_multiseed_q_le_47", H_factor=np.pi)
    fit_rows += fr
    fr, _ = fit_all_axes(df_fs_ms[df_fs_ms.q != 47], "q", -1.0, "fs_varQ_multiseed_drop_q47", H_factor=np.pi)
    fit_rows += fr
    fr, _ = fit_all_axes(df_fs_ms[df_fs_ms.q >= 38], "q", -1.0, "fs_varQ_multiseed_drop_q32", H_factor=np.pi)
    fit_rows += fr
    loo_rows += compute_loo_and_windows(df_fs_ms, "q", "fs_varQ_multiseed_L16_N256", H_factor=np.pi)

    # 3. Exact nonlinear periodic O(2) varQ (N=256, kf=16, Re_k=15, alpha=0.35)
    per_pts = []
    for q in [34, 40, 44, 46]:
        df = load_series(os.path.join(DATA, f"t1b_per_q{q}.csv"), tmin=15.0)
        p = summarize_fluid_point(df, seed=300 + q)
        p["q"] = float(q)
        per_pts.append(p)
    df_per = pd.DataFrame(per_pts).sort_values("q")
    raw_sets["per_varQ"] = df_per
    fr, tf = fit_all_axes(df_per, "q", -1.0, "per_O2_varQ_L16_N256", H_factor=2.0 * np.pi)
    fit_rows += fr; tf_rows.append(tf)

    # 4. Fixed-q (q=44) varying-Re freeslip (N=256, kf=16, alpha=0.35)
    vr_pts = []
    for nu in [0.00115, 0.00132, 0.00152, 0.00168, 0.00180]:
        df = load_series(os.path.join(DATA, f"t1c_varRe_nu{nu:.5f}.csv"), tmin=15.0)
        p = summarize_fluid_point(df, seed=400 + int(nu * 1e5))
        p["nu"] = nu
        p["Re_k"] = 1.0 / (16.0 ** (4.0 / 3.0) * nu)
        p["Re_APBS"] = (2.0 * np.pi) ** (4.0 / 3.0) * p["Re_k"]
        vr_pts.append(p)
    df_vr = pd.DataFrame(vr_pts).sort_values("Re_k")
    raw_sets["fs_varRe"] = df_vr
    fr, tf = fit_all_axes(df_vr, "Re_k", +1.0, "fs_varRe_q44_N256", is_Re=True)
    fit_rows += fr; tf_rows.append(tf)
    fr, _ = fit_all_axes(df_vr[df_vr.Re_k <= 19.0], "Re_k", +1.0, "fs_varRe_4nearest", is_Re=True)
    fit_rows += fr
    loo_rows += compute_loo_and_windows(df_vr, "Re_k", "fs_varRe_q44_N256", is_Re=True)

    # 5. Lambda=8 freeslip varQ (N=128, kf=8, Re_k=15, alpha=0.22049)
    l8_pts = []
    for q in [16, 18, 20, 21, 22, 23, 24]:
        df = load_series(os.path.join(DATA, f"t1e_L8_fs_q{q}.csv"), tmin=15.0)
        p = summarize_fluid_point(df, seed=500 + q)
        p["q"] = float(q)
        l8_pts.append(p)
    df_l8 = pd.DataFrame(l8_pts).sort_values("q")
    raw_sets["fs_L8"] = df_l8
    fr, tf = fit_all_axes(df_l8, "q", -1.0, "fs_varQ_L8_N128", H_factor=np.pi)
    fit_rows += fr; tf_rows.append(tf)

    # 6. Random & Condensate tight sweeps (if present)
    rand_path = os.path.join(DATA, "t1e_rand_tight.csv")
    if os.path.exists(rand_path):
        dfr = load_series(rand_path, tmin=10.0)
        qlist = [8.0, 9.0, 10.0, 11.0, 11.5, 12.0, 12.5, 13.0]
        rpts = []
        for m, q in enumerate(qlist):
            p = summarize_fluid_point(dfr, f"E3D_{m}", f"A1_{m}", f"fact2_{m}", seed=600 + m)
            p["q"] = q
            if p["E3D"] > 1e-5:
                rpts.append(p)
        if len(rpts) >= 4:
            df_rnd = pd.DataFrame(rpts)
            raw_sets["random"] = df_rnd
            fr, tf = fit_all_axes(df_rnd, "q", -1.0, "shared_fs_random_Re5", H_factor=np.pi)
            fit_rows += fr; tf_rows.append(tf)

    cond_path = os.path.join(DATA, "t1e_cond_tight.csv")
    if os.path.exists(cond_path):
        dfc = load_series(cond_path, tmin=15.0)
        qlist = [42.0, 46.0, 49.0, 52.0, 54.0, 56.0, 58.0, 60.0]
        cpts = []
        if len(dfc) >= 20:
            for m, q in enumerate(qlist):
                p = summarize_fluid_point(dfc, f"E3D_{m}", f"A1_{m}", f"fact2_{m}", seed=700 + m)
                p["q"] = q
                if p["E3D"] > 1e-5:
                    cpts.append(p)
        if len(cpts) >= 4:
            df_cnd = pd.DataFrame(cpts)
            raw_sets["condensate"] = df_cnd
            fr, tf = fit_all_axes(df_cnd, "q", -1.0, "shared_fs_condensate_a005", H_factor=np.pi)
            fit_rows += fr; tf_rows.append(tf)

    # Save fluid fits, LOO table & threshold-free table
    df_f = pd.DataFrame(fit_rows)
    df_loo = pd.DataFrame(loo_rows)
    df_f.to_csv(os.path.join(OUT, "table_fluid_fits.csv"), index=False)
    df_loo.to_csv(os.path.join(OUT, "table_loo_fits.csv"), index=False)
    pd.DataFrame(tf_rows).to_csv(os.path.join(OUT, "table_threshold_free.csv"), index=False)

    # Save convergence table at q=42
    conv_rows = []
    for tag, fn, N, dt in [
        ("N=256, dt=0.0025",  "t1b_fs_q42.csv",        256, 0.0025),
        ("N=256, dt=0.00125", "t1d_conv_dt2_q42.csv",  256, 0.00125),
        ("N=512, dt=0.001",   "t1d_conv_N512_q42.csv", 512, 0.001),
    ]:
        df = load_series(os.path.join(DATA, fn), tmin=5.0)
        p = summarize_fluid_point(df, seed=800 + N)
        p.update(tag=tag, N=N, dt=dt)
        conv_rows.append(p)
    pd.DataFrame(conv_rows).to_csv(os.path.join(OUT, "table_convergence.csv"), index=False)

    # Save Tier 2 full-3D table
    t2_rows = []
    for q in [19, 22, 23]:
        for tag, fn, t0 in [
            ("1mode_per", f"t2_1mode_q{q}.csv", 15.0),
            ("3D_Nz4",    f"t2_3d_Nz4_q{q}.csv", 20.0),
            ("3D_Nz8",    f"t2_3d_Nz8_q{q}.csv", 20.0),
            ("3D_Nz12",   f"t2_3d_Nz12_q{q}.csv", 20.0),
        ]:
            fp = os.path.join(DATA, fn)
            if not os.path.exists(fp):
                continue
            df = load_series(fp, tmin=t0)
            e3, e3s, _, _ = an.block_stats(df.E3D.values, n_boot=300, seed=900 + q)
            row = dict(
                q=q, model=tag, E2D=float(df.E2D.mean()), E3D=e3, E3D_se=e3s,
                Euz0=float(df.Euz0.mean()),
                d3_over_inj=float(df.diss3D.mean() / df.inj.mean()),
                dtot_over_inj=float((df.diss2D.mean() + df.diss3D.mean()) / df.inj.mean()),
                E_ge2_over_E1=float(df.Ege2.mean() / df.E1.mean()) if "E1" in df.columns else 0.0,
                E2_over_E1=float(df.E2.mean() / df.E1.mean()) if "E1" in df.columns else 0.0,
                n=int(len(df)), tmax=float(df.t.max()),
            )
            t2_rows.append(row)
    pd.DataFrame(t2_rows).to_csv(os.path.join(OUT, "table_tier2_3d.csv"), index=False)

    # Save Tier 3 SPDE table
    spde_specs = [
        ("w_L64.csv",        "white_sig1.5_L64",   1.5, 1.0, 0.0,    0.0, 1,  64, 0.05, [-1.25,-1.20,-1.15,-1.10,-1.05,-1.00,-0.92,-0.82,-0.68,-0.50]),
        ("w_L128.csv",       "white_sig1.5_L128",  1.5, 1.0, 0.0,    0.0, 1, 128, 0.05, [-1.25,-1.20,-1.15,-1.10,-1.05,-1.00,-0.92,-0.82,-0.68,-0.50]),
        ("w_L128_dt2.csv",   "white_sig1.5_dt025", 1.5, 1.0, 0.0,    0.0, 1, 128, 0.025,[-1.25,-1.20,-1.15,-1.10,-1.05,-1.00,-0.92,-0.82,-0.68,-0.50]),
        ("s25_w_L64.csv",    "white_sig2.5_L64",   2.5, 1.0, 0.0,    0.0, 1,  64, 0.02, [-3.25,-3.20,-3.14,-3.08,-3.00,-2.90,-2.76,-2.58,-2.35]),
        ("s25_w_L128.csv",   "white_sig2.5_L128",  2.5, 1.0, 0.0,    0.0, 1, 128, 0.02, [-3.25,-3.20,-3.14,-3.08,-3.00,-2.90,-2.76,-2.58,-2.35]),
        ("s25_O2_L64.csv",   "white_sig2.5_O2",    2.5, 1.0, 0.0,    0.0, 2,  64, 0.02, [-3.25,-3.20,-3.14,-3.08,-3.00,-2.90,-2.76,-2.58,-2.35]),
        ("s30_w_L64.csv",    "white_sig3.0_L64",   3.0, 1.0, 0.0,    0.0, 1,  64, 0.02, [-4.55,-4.48,-4.40,-4.30,-4.18,-4.02,-3.80,-3.52,-3.15]),
        ("s40_w_L64_dt01.csv","white_sig4.0_dt01", 4.0, 1.0, 0.0,    0.0, 1,  64, 0.01, [-7.95,-7.85,-7.72,-7.56,-7.35,-7.05,-6.65,-6.10,-5.40]),
        ("sc_sig3_D02.csv",  "white_sig3_D0.2",    3.0, 0.2, 0.0,    0.0, 1,  64, 0.02, [-4.6,-4.4,-4.2,-3.9,-3.5,-3.0,-2.2,-1.0]),
        ("sc_sig4_D02.csv",  "white_sig4_D0.2",    4.0, 0.2, 0.0,    0.0, 1,  64, 0.01, [-8.1,-7.8,-7.5,-7.1,-6.5,-5.5,-4.0,-2.0]),
        ("s25_r033_L64.csv", "color_rho0.33_s2.5", 2.5, 1.0, 0.3333, 0.0, 1,  64, 0.02, [-3.25,-3.18,-3.10,-3.00,-2.88,-2.72,-2.52,-2.26,-1.95]),
        ("s25_r100_L64.csv", "color_rho1.00_s2.5", 2.5, 1.0, 1.0,    0.0, 1,  64, 0.02, [-2.95,-2.85,-2.75,-2.62,-2.46,-2.26,-2.00,-1.68,-1.28]),
    ]
    sp_rows = []
    for fn, lab, sig, D, rho, tc, nc, L, dt, mus in spde_specs:
        fp = os.path.join(SPDE, fn)
        if not os.path.exists(fp):
            continue
        df = pd.read_csv(fp)
        mus = np.array(mus)
        a1s, e1s, a2s, e2s = [], [], [], []
        for i in range(len(mus)):
            a1, e1, _, _ = an.block_stats(df[f"A1_{i}"].values, n_boot=200, seed=i)
            a2, e2, _, _ = an.block_stats(df[f"A2_{i}"].values, n_boot=200, seed=i + 30)
            a1s.append(a1); e1s.append(e1); a2s.append(a2); e2s.append(e2)
        a1s, e1s, a2s, e2s = map(np.array, [a1s, e1s, a2s, e2s])
        ok = a2s > 5e-4
        r = an.fit_power_law_joint(mus[ok], a1s[ok], e1s[ok], a2s[ok], e2s[ok], sign=+1.0, n_boot=200, seed=9)
        idx_ok = np.where(ok)[0]
        r5 = an.fit_power_law_joint(mus[idx_ok[:5]], a1s[idx_ok[:5]], e1s[idx_ok[:5]], a2s[idx_ok[:5]], e2s[idx_ok[:5]], sign=+1.0, n_boot=120, seed=11) if len(idx_ok) >= 5 else None
        sp_rows.append(dict(
            label=lab, sigma=sig, D=D, g=sig**2 / D, rho=rho, tau_c=tc, ncomp=nc, L=L, dt=dt,
            npts=r["npts"], mu_c=r["xc"], mu_c_se=r["xc_se"],
            b1=r["b1"], b1_se=r["b1_se"], b2=r["b2"], b2_se=r["b2_se"],
            b2_over_b1=r["b2"] / r["b1"], chi2_red=r["chi2_red"],
            b1_n5=r5["b1"] if r5 else np.nan, b2_n5=r5["b2"] if r5 else np.nan,
        ))
    df_sp = pd.DataFrame(sp_rows)
    df_sp.to_csv(os.path.join(OUT, "table_spde_fits.csv"), index=False)

    # ---- Figure 1: Thin-layer fluid scaling ----
    fig, axes = plt.subplots(2, 2, figsize=(11.8, 9.2), dpi=150)

    # (a) A2 = 2 E3D vs normalized linear viscous-damping control parameter
    ax = axes[0, 0]
    def plot_curve_q2(dfp, xc, lab, fmt, col):
        d = (xc**2 - dfp["q"].values**2) / (xc**2)
        ok = d > 0
        ax.errorbar(d[ok], dfp.A2.values[ok], yerr=dfp.A2_se.values[ok], fmt=fmt, color=col, capsize=2, label=lab, ms=5)

    for key, ds_name, col, fmt, lab in [
        ("shared_fs",         "shared_fs_L16_N256",         "C0", "o-", "shared_fs (cubic, L=16)"),
        ("fs_varQ_multiseed", "fs_varQ_multiseed_L16_N256", "C1", "s-", "FS varQ ext (L=16)"),
        ("per_varQ",          "per_O2_varQ_L16_N256",       "C2", "^-", "PER O(2) varQ (L=16)"),
        ("fs_L8",             "fs_varQ_L8_N128",            "C4", "v:", "FS varQ (L=8)"),
    ]:
        if key not in raw_sets:
            continue
        sub = df_f[(df_f.dataset == ds_name) & (df_f.axis == "q2")].iloc[0]
        plot_curve_q2(raw_sets[key], sub.xc, f"{lab}: $\\beta_2$={sub.b2:.2f}", fmt, col)

    # Plot fs_varRe on exact linear viscous-damping axis (nu_c - nu)/nu_c
    sub_vr_nu = df_f[(df_f.dataset == "fs_varRe_q44_N256") & (df_f.axis == "nu")].iloc[0]
    nu_c = 1.0 / (16.0 ** (4.0 / 3.0) * sub_vr_nu.xc)
    d_nu = (nu_c - raw_sets["fs_varRe"]["nu"].values) / nu_c
    ax.errorbar(d_nu[d_nu > 0], raw_sets["fs_varRe"].A2.values[d_nu > 0],
                yerr=raw_sets["fs_varRe"].A2_se.values[d_nu > 0],
                fmt="D--", color="C3", capsize=2, ms=5,
                label=f"FS varRe ($\\nu_c-\\nu$, q=44): $\\beta_2$={sub_vr_nu.b2:.2f}")

    xd = np.geomspace(0.025, 0.5, 40)
    ax.plot(xd, 0.08 * (xd / 0.2)**1.0, "k:", lw=1, label="MF $\\beta_2=1.0$")
    ax.plot(xd, 0.08 * (xd / 0.2)**1.7, "k--", lw=1, label="2D white MN $\\beta_2=1.70$")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel(r"Linear damping distance $\mu = (q_c^2 - q^2)/q_c^2$ or $(\nu_c - \nu)/\nu_c$")
    ax.set_ylabel(r"$A_2 = 2 E_{3D}$")
    ax.set_title(r"(a) Order parameter $2E_{3D}$ on linear viscous-damping axes")
    ax.legend(fontsize=7, loc="lower right"); ax.grid(alpha=0.25, which="both")

    # (b) Threshold-free A2 and A1 vs f2
    ax = axes[0, 1]
    for key, col, mk, lab in [
        ("shared_fs",         "C0", "o", "shared_fs"),
        ("fs_varQ_multiseed", "C1", "s", "FS varQ (ext)"),
        ("fs_varRe",          "C3", "D", "FS varRe"),
        ("per_varQ",          "C2", "^", "PER O(2)"),
        ("fs_L8",             "C4", "v", "FS L=8"),
    ]:
        if key not in raw_sets:
            continue
        dp = raw_sets[key]
        ax.loglog(dp.f2, dp.A2, mk, color=col, ms=5.5, label=f"{lab} ($A_2$)")
        ax.loglog(dp.f2, dp.A1, mk, color=col, ms=4, mfc="none")
    fx = np.geomspace(0.011, 0.28, 30)
    ax.loglog(fx, 0.5 * (fx / 0.1)**1.75, "k--", lw=1, label=r"$A_2 \propto f_2^{1.75}$")
    ax.loglog(fx, 0.08 * (fx / 0.1)**1.15, "k:", lw=1, label=r"$A_1 \propto f_2^{1.15}$")
    tf_ms = [r["b2_over_b1_tf"] for r in tf_rows if r["dataset"] in (
        "shared_fs_L16_N256", "fs_varQ_multiseed_L16_N256", "per_O2_varQ_L16_N256", "fs_varRe_q44_N256")]
    ax.set_xlabel(r"Active-area participation ratio $f_2 = \langle v^2\rangle^2/\langle v^4\rangle$")
    ax.set_ylabel(r"$A_1$ (open), $A_2 = 2E_{3D}$ (filled)")
    ax.set_title(rf"(b) Threshold-free collapse ($\Lambda=16$: $\beta_2/\beta_1 = {min(tf_ms):.2f}$–${max(tf_ms):.2f}$)")
    ax.legend(fontsize=7, loc="lower right"); ax.grid(alpha=0.25, which="both")

    # (c) Control-axis bias & leave-one-out range across suites (including varRe)
    ax = axes[1, 0]
    ds_q = [("shared_fs_L16_N256",         "shared_fs\n(L=16)"),
            ("fs_varQ_L16_N256",           "FS orig\n(1-seed)"),
            ("fs_varQ_multiseed_L16_N256", "FS ext\n(3-4 seed)"),
            ("per_O2_varQ_L16_N256",       "PER O(2)\n(L=16)"),
            ("fs_varQ_L8_N128",            "FS varQ\n(L=8)")]
    xp = np.arange(len(ds_q) + 1)
    w = 0.25
    for k, (axn, col, lab) in enumerate([("H", "C2", r"$H - H_c$ / $Re_k - Re_c$"),
                                         ("q", "C0", r"$q_c - q$"),
                                         ("q2", "C1", r"$q_c^2 - q^2$ / $\nu_c - \nu$")]):
        vals = [df_f[(df_f.dataset == d) & (df_f.axis == axn)].b2.values[0] for d, _ in ds_q]
        errs = [df_f[(df_f.dataset == d) & (df_f.axis == axn)].b2_se.values[0] for d, _ in ds_q]
        ax.bar(xp[:-1] + (k - 1) * w, vals, width=w, yerr=errs, color=col, capsize=2, label=lab, alpha=0.88)
    # Add fs_varRe (Re_k in green/left slot, nu in orange/right slot)
    vr_re = df_f[(df_f.dataset == "fs_varRe_q44_N256") & (df_f.axis == "Re_k")].iloc[0]
    vr_nu = df_f[(df_f.dataset == "fs_varRe_q44_N256") & (df_f.axis == "nu")].iloc[0]
    ax.bar(xp[-1] - 0.5 * w, vr_re.b2, width=w, yerr=vr_re.b2_se, color="C2", capsize=2, alpha=0.88)
    ax.bar(xp[-1] + 0.5 * w, vr_nu.b2, width=w, yerr=vr_nu.b2_se, color="C1", capsize=2, alpha=0.88)
    # Overlay full LOO min-max ranges on linear viscous-damping axis
    loo_specs = [
        (0, "shared_fs_L16_N256", "q2", +w),
        (1, "fs_varQ_orig_L16_N256", "q2", +w),
        (2, "fs_varQ_multiseed_L16_N256", "q2", +w),
        (5, "fs_varRe_q44_N256", "nu", +0.5 * w),
    ]
    for idx_b, lds, lax, dx in loo_specs:
        sub_l = df_loo[(df_loo.dataset == lds) & (df_loo.axis == lax) & (df_loo.kind.isin(["full", "loo"]))]
        if len(sub_l):
            lo, hi = sub_l.b2.min(), sub_l.b2.max()
            ax.plot([idx_b + dx, idx_b + dx], [lo, hi], color="k", lw=2.0,
                    label="LOO range (linear axis)" if idx_b == 0 else None)
            ax.plot([idx_b + dx - 0.06, idx_b + dx + 0.06], [lo, lo], color="k", lw=1.6)
            ax.plot([idx_b + dx - 0.06, idx_b + dx + 0.06], [hi, hi], color="k", lw=1.6)
    ax.axhline(1.70, color="k", ls="--", lw=1, label=r"2D white MN $\beta_2=1.70$")
    ax.axhline(1.00, color="k", ls=":", lw=1, label=r"MF / 0D $\beta_2=1.0$")
    ax.set_xticks(xp)
    ax.set_xticklabels([l for _, l in ds_q] + ["FS varRe\n(q=44)"], fontsize=7.5)
    ax.set_ylabel(r"Fitted $\beta_2$")
    ax.set_title(r"(c) Apparent $\beta_2$: control-axis bias & LOO ranges")
    ax.legend(fontsize=6.5, ncol=2, loc="upper left"); ax.grid(alpha=0.25, axis="y")

    # (d) Snapshot of sparse localized 3D patch at q=48 (max/mean = 752)
    ax = axes[1, 1]
    snap_path = os.path.join(DATA, "t1b_fs_q48_snap.bin")
    if os.path.exists(snap_path):
        arr = np.fromfile(snap_path, dtype=np.float32).reshape(256, 256)
        arr_n = np.log10(np.maximum(arr / np.mean(arr), 1e-3))
        im = ax.imshow(arr_n, origin="lower", cmap="inferno", vmin=-2.0, vmax=2.8)
        plt.colorbar(im, ax=ax, label=r"$\log_{10}(|\mathbf{v}|^2 / \langle |\mathbf{v}|^2 \rangle)$")
        ax.set_title(rf"(d) Free-slip $q=48$ (seed 1): $f_2=0.012$, max/mean={arr.max()/arr.mean():.0f}")
        ax.set_xlabel("x (grid)"); ax.set_ylabel("y (grid)")

    plt.tight_layout()
    plt.savefig(os.path.join(FIGS, "fig1_thin_layer_scaling.png"), dpi=150)
    plt.close(fig)

    # ---- Figure 2: Convergence, Full-3D Validation, and SPDE ----
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 9.0), dpi=150)

    # (a) N=256 vs N=512 spectra at q=42
    ax = axes[0, 0]
    s2 = pd.read_csv(os.path.join(DATA, "t1b_fs_q42_spec.csv"))
    s5 = pd.read_csv(os.path.join(DATA, "t1d_conv_N512_q42_spec.csv"))
    ax.loglog(s2.k, s2.E2D, "C0--", lw=1.4, label=r"$E_{2D}$ ($N=256$)")
    ax.loglog(s5.k, s5.E2D, "C0-",  lw=1.4, label=r"$E_{2D}$ ($N=512$)")
    ax.loglog(s2.k, s2.E3D, "C1--", lw=1.4, label=r"$E_{3D}$ ($N=256$)")
    ax.loglog(s5.k, s5.E3D, "C1-",  lw=1.4, label=r"$E_{3D}$ ($N=512$)")
    kx = np.array([20, 60])
    ax.loglog(kx, 0.01 * (kx/20.0)**(-3.0), "k:", lw=1, label=r"$k^{-3}$")
    ax.set_xlabel("Wavenumber $k$"); ax.set_ylabel("Energy spectrum $E(k)$")
    ax.set_title(r"(a) Grid convergence at $q=42$, $Re_k=15$ ($N=256$ vs $512$)")
    ax.legend(fontsize=7); ax.grid(alpha=0.25, which="both")

    # (b) Tier 2 full-3D periodic DNS vs 1-mode
    ax = axes[0, 1]
    t2 = pd.DataFrame(t2_rows)
    models = ["1mode_per", "3D_Nz4", "3D_Nz8", "3D_Nz12"]
    cols = ["C0", "C2", "C3", "C1"]
    labs = ["1-mode (periodic)", "3D $N_z=4$ ($k_{z,\\max}=q$)", "3D $N_z=8$ ($2q$)", "3D $N_z=12$ ($3q$)"]
    xq = np.array([0, 1, 2])
    bw = 0.19
    for idx_m, (m, c, l) in enumerate(zip(models, cols, labs)):
        ys, es = [], []
        for qv in [19, 22, 23]:
            sub = t2[(t2.q == qv) & (t2.model == m)]
            ys.append(sub.E3D.values[0] if len(sub) else np.nan)
            es.append(sub.E3D_se.values[0] if len(sub) else 0.0)
        ax.bar(xq + (idx_m - 1.5) * bw, ys, width=bw, yerr=es, color=c, capsize=2, label=l, alpha=0.9)
    ax.set_yscale("log")
    qlabs = []
    for qv in [19, 22, 23]:
        s12 = t2[(t2.q == qv) & (t2.model == "3D_Nz12")]
        s8 = t2[(t2.q == qv) & (t2.model == "3D_Nz8")]
        sub = s12 if len(s12) else s8
        pct = 100.0 * sub.E_ge2_over_E1.values[0] if len(sub) else 0.0
        qlabs.append(f"q = {qv}\n($E_{{\\geq 2}}/E_1 = {pct:.1f}$%)")
    ax.set_xticks(xq); ax.set_xticklabels(qlabs, fontsize=8)
    ax.set_ylabel(r"Mean $E_{3D}$")
    ax.set_title(r"(b) Full-3D periodic vs 1-mode ($N=128, k_f=8, Re_k=15$)")
    ax.legend(fontsize=7); ax.grid(alpha=0.25, axis="y", which="both")

    # (c) Tier 3 SPDE white-noise coupling crossover g = sigma^2 / D
    ax = axes[1, 0]
    sw = df_sp[(df_sp.rho == 0.0) & (df_sp.tau_c == 0.0) & (df_sp.ncomp == 1)].sort_values("g")
    sw_plot = sw[sw.label.isin(["white_sig1.5_L128", "white_sig2.5_L128", "white_sig3.0_L64", "white_sig4.0_dt01", "white_sig3_D0.2", "white_sig4_D0.2"])]
    ax.errorbar(sw_plot.g, sw_plot.b1, yerr=sw_plot.b1_se, fmt="o-", color="C0", capsize=3, label=r"$\beta_1$ ($\mathbb{Z}_2$)")
    ax.errorbar(sw_plot.g, sw_plot.b2, yerr=sw_plot.b2_se, fmt="s-", color="C1", capsize=3, label=r"$\beta_2$ ($\mathbb{Z}_2$)")
    o2 = df_sp[df_sp.label == "white_sig2.5_O2"].iloc[0]
    ax.plot(o2.g, o2.b1, "D", color="C2", ms=7, mfc="none", mew=1.8, label=r"$O(2)$ vector ($g=6.25$)")
    ax.plot(o2.g, o2.b2, "D", color="C2", ms=7, mfc="none", mew=1.8)
    ax.axhline(1.14, color="C0", ls="--", lw=0.9, label="GMS98 $\\beta_1=1.14$")
    ax.axhline(1.70, color="C1", ls="--", lw=0.9, label="GMS98 $\\beta_2=1.70$")
    ax.set_xscale("log")
    ax.set_xticks([2, 5, 10, 20, 40, 80]); ax.set_xticklabels(["2", "5", "10", "20", "40", "80"])
    ax.set_xlabel(r"Dimensionless noise coupling $g = \sigma^2 / D$")
    ax.set_ylabel(r"Fitted exponent $\beta_1, \beta_2$")
    ax.set_title(r"(c) 2D SPDE Eq. (5) white-noise crossover ($\rho=0$)")
    ax.legend(fontsize=7, loc="upper left"); ax.grid(alpha=0.25, which="both")

    # (d) Tier 3 SPDE colored spatial noise rho at fixed g=6.25 (L=64)
    ax = axes[1, 1]
    sc = df_sp[(df_sp.sigma == 2.5) & (df_sp.D == 1.0) & (df_sp.L == 64) & (df_sp.tau_c == 0.0) & (df_sp.ncomp == 1)].sort_values("rho")
    ax.errorbar(sc.rho, sc.b1, yerr=sc.b1_se, fmt="o-", color="C0", capsize=3, label=r"$\beta_1$")
    ax.errorbar(sc.rho, sc.b2, yerr=sc.b2_se, fmt="s-", color="C1", capsize=3, label=r"$\beta_2$")
    r_se = sc.b2_over_b1 * np.hypot(sc.b1_se / sc.b1, sc.b2_se / sc.b2)
    ax.errorbar(sc.rho, sc.b2_over_b1, yerr=r_se, fmt="^:", color="C3", capsize=2, label=r"$\beta_2/\beta_1$")
    ax.axvline(1.0 / 3.0, color="k", ls="--", lw=0.9, label=r"$\rho=1/3$ (APBS21)")
    ax.set_xlabel(r"Spatial noise spectral exponent $\rho$ ($|\hat{\zeta}_k|^2 \propto (k^2+k_0^2)^{-\rho}$)")
    ax.set_ylabel(r"Exponent")
    ax.set_title(r"(d) Colored spatial noise at $g=6.25, L=64$")
    ax.legend(fontsize=7); ax.grid(alpha=0.25)

    plt.tight_layout()
    plt.savefig(os.path.join(FIGS, "fig2_validation_and_spde.png"), dpi=150)
    plt.close(fig)

    summary = dict(
        fluid_fits=fit_rows,
        loo_and_window_fits=loo_rows,
        fs_multiseed_diagnostics=ms_diag_rows,
        threshold_free=tf_rows,
        convergence=conv_rows,
        tier2_3d=t2_rows,
        spde_fits=sp_rows,
    )
    with open(os.path.join(OUT, "summary_metrics.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print("=== build_results.py COMPLETE ===")
    print(df_f.to_string(index=False))
    print("\n=== THRESHOLD-FREE ===")
    print(pd.DataFrame(tf_rows).to_string(index=False))


if __name__ == "__main__":
    main()
