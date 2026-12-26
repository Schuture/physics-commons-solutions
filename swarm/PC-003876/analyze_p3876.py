#!/usr/bin/env python3
"""
analyze_p3876.py - Aggregate all PC-003876 CSV runs into a unified regime table
and compute key transition metrics relative to the matched unpulsed control.
"""
import glob, os, re
import numpy as np
import pandas as pd


def summarize_run(csv_path, ctrl_df=None, t0=0.05):
    df = pd.read_csv(csv_path)
    name = os.path.basename(csv_path).replace(".csv", "")
    # Pre-pulse reference (t <= t0)
    pre = df[df["t"] <= t0 + 1e-9]
    if len(pre) == 0:
        pre = df.iloc[:1]
    g10_0 = abs(pre["g10_cmb"].iloc[0])
    em_0 = pre["Emag"].iloc[0]
    ek_0 = pre["Ekin"].iloc[0]

    # Interpolate control onto df.t if provided
    if ctrl_df is not None:
        g10_c = np.interp(df["t"], ctrl_df["t"], np.abs(ctrl_df["g10_cmb"]))
        em_c = np.interp(df["t"], ctrl_df["t"], ctrl_df["Emag"])
        dip_ratio = np.abs(df["g10_cmb"]) / np.maximum(g10_c, 1e-12)
        em_ratio = df["Emag"] / np.maximum(em_c, 1e-12)
    else:
        dip_ratio = np.abs(df["g10_cmb"]) / max(g10_0, 1e-12)
        em_ratio = df["Emag"] / max(em_0, 1e-12)

    post = df[df["t"] >= t0]
    if len(post) < 2: return None
    post_idx = post.index
    ip_dip_max = post_idx[np.argmax(dip_ratio.loc[post_idx].values)]
    ip_dip_min = post_idx[np.argmin(df.loc[post_idx, "fdip_l12"].values)]
    ip_em_max = post_idx[np.argmax(em_ratio.loc[post_idx].values)]
    ip_ek_max = post_idx[np.argmax(df.loc[post_idx, "Ekin"].values)]
    ip_rol_max = post_idx[np.argmax(df.loc[post_idx, "Rol"].values)]
    ip_m_min = post_idx[np.argmin(df.loc[post_idx, "M_ratio"].values)]

    # Dipole sign reversal check
    s0 = np.sign(df["g10_cmb"].iloc[0])
    reversed_flag = int(np.any(np.sign(post["g10_cmb"].values) * s0 < 0))
    fdip_min = float(post["fdip_l12"].min())
    fdip_ax_min = float(post["fdip_ax_cmb"].min())
    fdip_surf_min = float(post["fdip_surf_e"].min())
    # Duration spent multipolar (fdip_l12 < 0.5)
    dt_arr = np.diff(df["t"].values, prepend=df["t"].values[0])
    t_multi = float(np.sum(dt_arr[(df["t"] >= t0) & (df["fdip_l12"] < 0.5)]))
    # Duration with M < 1
    t_Mlt1 = float(np.sum(dt_arr[(df["t"] >= t0) & (df["M_ratio"] < 1.0)]))
    # Late-time recovery (last 20% of run)
    tail = df[df["t"] >= df["t"].max() - 0.3]

    return {
        "name": name,
        "t_end": round(float(df["t"].max()), 4),
        "g10_0": round(g10_0, 5),
        "g10_amp_max": round(float(dip_ratio.loc[post_idx].max()), 4),
        "g10_amp_min": round(float(dip_ratio.loc[post_idx].min()), 4),
        "t_g10_max": round(float(df.loc[ip_dip_max, "t"] - t0), 4),
        "Em_amp_max": round(float(em_ratio.loc[post_idx].max()), 4),
        "Ek_max": round(float(df.loc[ip_ek_max, "Ekin"]), 2),
        "Ek_amp_max": round(float(df.loc[ip_ek_max, "Ekin"] / max(ek_0, 1e-12)), 3),
        "Rm_max": round(float(post["Rm"].max()), 2),
        "Rol_max": round(float(post["Rol"].max()), 4),
        "t_Rol_max": round(float(df.loc[ip_rol_max, "t"] - t0), 4),
        "M_min": round(float(post["M_ratio"].min()), 4),
        "t_M_min": round(float(df.loc[ip_m_min, "t"] - t0), 4),
        "fdip_l12_min": round(fdip_min, 4),
        "fdip_ax_min": round(fdip_ax_min, 4),
        "fdip_surf_min": round(fdip_surf_min, 4),
        "t_fdip_min": round(float(df.loc[ip_dip_min, "t"] - t0), 4),
        "tilt_max_deg": round(float(post["tilt_deg"].max()), 2),
        "P2_P1_cmb_max": round(float(post["P2_P1_cmb"].max()), 4),
        "P3_P1_cmb_max": round(float(post["P3_P1_cmb"].max()), 4),
        "t_multi": round(t_multi, 4),
        "t_Mlt1": round(t_Mlt1, 4),
        "reversed": reversed_flag,
        "fdip_end": round(float(tail["fdip_l12"].mean()), 4),
        "g10_end_ratio": round(float(dip_ratio.loc[tail.index].mean()), 4),
        "bc_err_max": float(df["bc_err"].max()),
    }


if __name__ == "__main__":
    ctrl_p = "./.tmp/dynamo/p3876/ctrl_Ra150_A0.csv"
    ctrl_df = pd.read_csv(ctrl_p) if os.path.exists(ctrl_p) else None
    rows = []
    for p in sorted(glob.glob("./.tmp/dynamo/p3876/*.csv")):
        if "_prof" in p or "base_" in p or "summary" in p:
            continue
        use_ctrl = ctrl_df if (ctrl_df is not None and (os.path.basename(p).startswith("p_") or "conv_" in p or "comp_" in p or "bc_" in p)) else None
        r = summarize_run(p, use_ctrl)
        if r is not None: rows.append(r)
    out = pd.DataFrame(rows)
    out.to_csv("./.tmp/dynamo/p3876/summary.csv", index=False)
    print(out[["name", "g10_amp_max", "Ek_amp_max", "Rol_max", "M_min", "fdip_l12_min", "fdip_surf_min", "tilt_max_deg", "t_multi", "reversed", "fdip_end"]].to_string(index=False))
