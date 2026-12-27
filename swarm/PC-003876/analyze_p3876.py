#!/usr/bin/env python3
"""
analyze_p3876.py - Aggregate all PC-003876 CSV runs in data/ into a unified regime table
and compute key transition metrics relative to matched-grid unpulsed controls.
"""
import glob
import os
import sys
import numpy as np
import pandas as pd


def summarize_run(csv_path, ctrl_df=None, t0=0.05):
    df = pd.read_csv(csv_path)
    name = os.path.basename(csv_path).replace(".csv", "")
    pre = df[df["t"] <= t0 + 1e-9]
    if len(pre) == 0:
        pre = df.iloc[:1]
    g10_0 = abs(pre["g10_cmb"].iloc[0])
    em_0 = pre["Emag"].iloc[0]
    ek_0 = pre["Ekin"].iloc[0]

    if ctrl_df is not None:
        g10_c = np.interp(df["t"], ctrl_df["t"], np.abs(ctrl_df["g10_cmb"]))
        em_c = np.interp(df["t"], ctrl_df["t"], ctrl_df["Emag"])
        dip_ratio = np.abs(df["g10_cmb"]) / np.maximum(g10_c, 1e-12)
        em_ratio = df["Emag"] / np.maximum(em_c, 1e-12)
    else:
        dip_ratio = np.abs(df["g10_cmb"]) / max(g10_0, 1e-12)
        em_ratio = df["Emag"] / max(em_0, 1e-12)

    post = df[df["t"] >= t0]
    if len(post) < 2:
        return None
    post_idx = post.index
    ip_dip_max = post_idx[np.argmax(dip_ratio.loc[post_idx].values)]
    ip_dip_min = post_idx[np.argmin(df.loc[post_idx, "fdip_l12"].values)]
    ip_em_max = post_idx[np.argmax(em_ratio.loc[post_idx].values)]
    ip_ek_max = post_idx[np.argmax(df.loc[post_idx, "Ekin"].values)]
    ip_rol_max = post_idx[np.argmax(df.loc[post_idx, "Rol"].values)]
    ip_m_min = post_idx[np.argmin(df.loc[post_idx, "M_ratio"].values)]

    s0 = np.sign(df["g10_cmb"].iloc[0])
    reversed_flag = int(np.any(np.sign(post["g10_cmb"].values) * s0 < 0))
    fdip_min = float(post["fdip_l12"].min())
    fdip_ax_min = float(post["fdip_ax_cmb"].min())
    fdip_surf_min = float(post["fdip_surf_e"].min())
    dt_arr = np.diff(df["t"].values, prepend=df["t"].values[0])
    t_multi = float(np.sum(dt_arr[(df["t"] >= t0) & (df["fdip_l12"] < 0.5)]))
    t_Mlt1 = float(np.sum(dt_arr[(df["t"] >= t0) & (df["M_ratio"] < 1.0)]))
    tail = df[df["t"] >= df["t"].max() - min(0.2, 0.3 * df["t"].max())]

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


def main():
    script_dir = os.path.dirname(os.path.abspath(__file__))
    data_dir = sys.argv[1] if len(sys.argv) > 1 else os.path.join(script_dir, "data")

    ctrl24_p = os.path.join(data_dir, "ctrl_Ra150_A0.csv")
    ctrl31_p = os.path.join(data_dir, "conv_L31_ctrl.csv")
    ctrl42_p = os.path.join(data_dir, "conv_L42_ctrl.csv")
    ctrl220_p = os.path.join(data_dir, "r220_A0_tp1p0.csv")
    ctrl24 = pd.read_csv(ctrl24_p) if os.path.exists(ctrl24_p) else None
    ctrl31 = pd.read_csv(ctrl31_p) if os.path.exists(ctrl31_p) else None
    ctrl42 = pd.read_csv(ctrl42_p) if os.path.exists(ctrl42_p) else None
    ctrl220 = pd.read_csv(ctrl220_p) if os.path.exists(ctrl220_p) else None

    rows = []
    for p in sorted(glob.glob(os.path.join(data_dir, "*.csv"))):
        bn = os.path.basename(p)
        if any(tok in bn for tok in ("summary", "spinup", "c0_", "c1_", "_prof", "grid_conv")):
            continue
        if bn.startswith("conv_L31_") and "ctrl" not in bn:
            use_ctrl = ctrl31
        elif bn.startswith("conv_L42_") and "ctrl" not in bn:
            use_ctrl = ctrl42
        elif bn.startswith("r220_A12"):
            use_ctrl = ctrl220
        elif bn.startswith(("p_", "comp_", "bc_", "conv_L24_")):
            use_ctrl = ctrl24
        else:
            use_ctrl = None
        r = summarize_run(p, use_ctrl)
        if r is not None:
            rows.append(r)

    out = pd.DataFrame(rows)
    out_path = os.path.join(data_dir, "all_runs_summary.csv")
    out.to_csv(out_path, index=False)
    cols = ["name", "t_end", "g10_amp_max", "g10_amp_min", "Ek_amp_max", "Rol_max",
            "M_min", "fdip_l12_min", "fdip_surf_min", "t_multi", "reversed"]
    print(out[cols].to_string(index=False))
    print(f"Wrote {out_path} ({len(out)} runs)")


if __name__ == "__main__":
    main()
