#!/usr/bin/env python3
"""Fetch matched piClim-control Amon global-mean annual time series (8 models)."""
import json, os, sys, time
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fetch_cmip6_ts as F

CATALOG_PATH = sys.argv[1] if len(sys.argv) > 1 else ".tmp/co2-state/pangeo-cmip6.csv"
OUT_DIR = sys.argv[2] if len(sys.argv) > 2 else ".tmp/co2-state/cmip6_ts"

TARGETS = [
    ("CESM2", "r1i1p1f1"),
    ("CNRM-CM6-1", "r1i1p1f2"),
    ("CanESM5", "r1i1p2f1"),
    ("GISS-E2-1-G", "r1i1p1f2"),
    ("HadGEM3-GC31-LL", "r1i1p1f3"),
    ("IPSL-CM6A-LR", "r1i1p1f1"),
    ("MIROC6", "r1i1p1f1"),
    ("MRI-ESM2-0", "r1i1p1f1"),
]

def main():
    df_all = pd.read_csv(CATALOG_PATH)
    df = df_all[df_all.table_id == "Amon"].copy()
    meta_path = os.path.join(OUT_DIR, "metadata.json")
    for model, mem in TARGETS:
        out_csv = os.path.join(OUT_DIR, f"{model}__piClim-control__{mem}.csv")
        if os.path.exists(out_csv):
            print(f"[SKIP exists] {model} piClim-control {mem}")
            continue
        sub = df[(df.source_id == model) & (df.experiment_id == "piClim-control") & (df.member_id == mem) & (df.variable_id.isin(F.VARS))]
        avail = [v for v in F.VARS if v in sub.variable_id.values]
        if not all(v in avail for v in ["tas", "rlut", "rsdt", "rsut"]):
            print(f"[INCOMPLETE] {model} {mem}: {avail}")
            continue
        tas_row = sub[sub.variable_id == "tas"].iloc[0]
        weights, wsrc = F.get_area_weights(df_all, model, tas_row.zstore)
        data = {}; t_ref = None; za_ref = {}; ta_ref = {}
        t0 = time.time()
        for v in avail:
            row = sub[sub.variable_id == v].iloc[0]
            vals, tv, za, ta = F.fetch_global_mean_monthly(row.zstore, v, weights)
            if t_ref is None:
                t_ref, za_ref, ta_ref = tv, za, ta
            data[v] = F.annual_mean(vals, ta_ref.get("calendar", ""))
        ny = min(min(len(a) for a in data.values()), len(t_ref) // 12)
        t_yr = t_ref[: ny * 12].reshape(ny, 12).mean(axis=1)
        out = pd.DataFrame({"year_idx": np.arange(1, ny + 1), "time_coord": t_yr})
        for v in avail:
            out[v] = data[v][:ny]
        out["net_toa"] = out["rsdt"] - out["rsut"] - out["rlut"]
        if "rlutcs" in data and "rsutcs" in data:
            out["net_toa_cs"] = out["rsdt"] - out["rsutcs"] - out["rlutcs"]
            out["cre_lw"] = out["rlutcs"] - out["rlut"]
            out["cre_sw"] = out["rsutcs"] - out["rsut"]
            out["cre_net"] = out["cre_lw"] + out["cre_sw"]
        out.to_csv(out_csv, index=False, float_format="%.6f")
        rec = {
            "model": model, "experiment": "piClim-control", "member": mem,
            "n_years": int(ny), "vars": avail, "weight_source": wsrc,
            "parent_experiment_id": za_ref.get("parent_experiment_id"),
            "parent_variant_label": za_ref.get("parent_variant_label"),
            "branch_time_in_parent": za_ref.get("branch_time_in_parent"),
            "parent_time_units": za_ref.get("parent_time_units"),
            "time_units": ta_ref.get("units"), "calendar": ta_ref.get("calendar"),
            "tas_zstore": tas_row.zstore, "wall_s": round(time.time() - t0, 1),
        }
        F.save_metadata(meta_path, rec)
        print(f"[OK] {model:16s} piClim-control {mem:10s} ny={ny:3d} vars={len(avail)} ({rec['wall_s']}s)", flush=True)

if __name__ == "__main__":
    main()
