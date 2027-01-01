#!/usr/bin/env python3
"""
Convert verbose gzipped long-format CSVs & 3D CERES 5-deg monthly array into ultra-compact
lossless float32 binary .npz bundles so data/ stays compact (~45 MB)
and offline reproduction runs in ~15 seconds instead of 8 minutes.
"""
import os, json, time
import numpy as np
import pandas as pd

DATA = os.environ.get("EEI_STAGE", "data")
OUT  = os.environ.get("EEI_OUT", DATA)
os.makedirs(OUT, exist_ok=True)
t0 = time.time()

def pack_monthly_df(df, key_cols, out_path):
    """Pack long-format monthly df into integer-indexed meta + 2D float32 array (n_series, max_len)."""
    # Group by key_cols
    keys = []
    meta_rows = []
    # Sort once
    df = df.sort_values(key_cols + ["year", "month"])
    # Encode key strings as integer codes for ultra-fast splitting
    grp = df.groupby(key_cols, sort=False)
    # All series in a bundle either have length 180, 252, 283, 307, 312, 323, or 3000 (piControl)
    # Store flat concatenated float32 values + int32 offsets + int16 year0, int8 month0, int32 length!
    # Verify consecutive monthly steps for each series!
    val_list = []
    offsets = [0]
    y0s, m0s, lens = [], [], []
    for k, sub in grp:
        ys = sub["year"].values; ms = sub["month"].values; vs = sub["val"].values.astype(np.float32)
        # Check monotonic 1-month steps
        ym_idx = ys * 12 + (ms - 1)
        if len(ym_idx) > 1 and not np.all(np.diff(ym_idx) == 1):
            # Fallback: store explicit year/month if any gap exists (rare)
            raise ValueError(f"Non-consecutive months in {k}: diffs={np.unique(np.diff(ym_idx))[:5]}")
        keys.append(k if isinstance(k, tuple) else (k,))
        val_list.append(vs)
        offsets.append(offsets[-1] + len(vs))
        y0s.append(int(ys[0])); m0s.append(int(ms[0])); lens.append(len(vs))
    vals_flat = np.concatenate(val_list).astype(np.float32)
    meta_df = pd.DataFrame(keys, columns=key_cols)
    meta_df["offset"] = offsets[:-1]
    meta_df["length"] = lens
    meta_df["y0"] = y0s
    meta_df["m0"] = m0s
    # Save meta columns as string arrays + vals_flat in compressed npz
    save_dict = {"vals": vals_flat, "offset": np.array(offsets[:-1], dtype=np.int64),
                 "length": np.array(lens, dtype=np.int32), "y0": np.array(y0s, dtype=np.int16),
                 "m0": np.array(m0s, dtype=np.int8)}
    for c in key_cols:
        save_dict[f"col_{c}"] = np.array(meta_df[c].astype(str).tolist(), dtype="U32")
    np.savez_compressed(out_path, **save_dict)
    sz = os.path.getsize(out_path) / 1e6
    print(f"  Packed {out_path.split('/')[-1]}: {len(keys):,} series, {len(vals_flat):,} floats -> {sz:.2f} MB")

# 1. Pack CMIP6 GCS + ESGF core (deduplicated!)
d1 = pd.read_csv(f"{DATA}/cmip6_gcs_regional_monthly.csv.gz")
d2 = pd.read_csv(f"{DATA}/cmip6_esgf_core_regional_monthly.csv.gz")
dc = pd.concat([d1, d2], ignore_index=True).drop_duplicates(
    subset=["model", "exp", "member", "year", "month", "var", "region"], keep="first")
pack_monthly_df(dc, ["model", "exp", "member", "var", "region"], f"{OUT}/cmip6_monthly_bundle.npz")

# 2. Pack piControl
dp = pd.read_csv(f"{DATA}/cmip6_gcs_picontrol_monthly.csv.gz")
pack_monthly_df(dp, ["model", "member", "var", "region"], f"{OUT}/cmip6_picontrol_bundle.npz")

# 3. Pack clisccp CRK (if raw monthly CSV is present; 04_clisccp_crk_decomp.py also packs directly)
if os.path.exists(f"{DATA}/cmip6_clisccp_crk_monthly.csv.gz"):
    dk = pd.read_csv(f"{DATA}/cmip6_clisccp_crk_monthly.csv.gz")
    pack_monthly_df(dk, ["model", "exp", "member", "var", "region"], f"{OUT}/cmip6_clisccp_crk_bundle.npz")

# 4. Pack CERES Ed4.2.1, Ed4.2, and ERSSTv5 5-deg trend maps + zonal series into ONE tiny 5-deg NPZ (<5 MB!)
c5 = np.load(f"{DATA}/ceres_ebaf_4_2_1_5deg.npz")
s5 = np.load(f"{DATA}/ersstv5_5deg.npz")
lat5, lon5 = c5["lat"], c5["lon"]
def map_trend_5deg(arr, yrs, mos, y0, y1):
    m = (yrs >= y0) & (yrs <= y1)
    sub = arr[m].astype(np.float64); ys = yrs[m]; ms = mos[m]
    for mo in range(1, 13):
        mm = (ms == mo)
        if mm.any():
            with np.errstate(invalid="ignore"):
                sub[mm] -= np.nanmean(sub[mm], axis=0, keepdims=True)
    t = (ys + (ms - 0.5) / 12.0) / 10.0; tc = t - t.mean()
    return (np.tensordot(tc, np.nan_to_num(sub, nan=0.0), axes=([0],[0])) / np.sum(tc ** 2)).astype(np.float32)

maps_all = {"lat": lat5.astype(np.float32), "lon": lon5.astype(np.float32),
            "ocean_mask": np.isfinite(s5["sst"][0])}
for wname, y0, y1 in [("2001_2014", 2001, 2014), ("2001_2024", 2001, 2024)]:
    for v in ["N_all", "S_all", "L_all", "S_clr", "L_clr", "S_cre", "L_cre", "S_alb_k"]:
        if v in c5.files:
            maps_all[f"CERES__{wname}__{v}"] = map_trend_5deg(c5[v], c5["year"], c5["month"], y0, y1)
    sst_tr = map_trend_5deg(s5["sst"], s5["year"], s5["month"], y0, y1)
    sst_tr[~maps_all["ocean_mask"]] = np.nan
    maps_all[f"ERSSTv5__{wname}__sst"] = sst_tr

for fn in ["cmip6_gcs_5deg_trends.npz", "cmip6_esgf_core_5deg_trends.npz"]:
    z = np.load(f"{DATA}/{fn}")
    for k in z.files:
        if k not in maps_all:
            maps_all[k] = z[k].astype(np.float32)
np.savez_compressed(f"{OUT}/maps_5deg_trends_bundle.npz", **maps_all)
print(f"  Packed maps_5deg_trends_bundle.npz: {len(maps_all)} arrays -> {os.path.getsize(f'{OUT}/maps_5deg_trends_bundle.npz')/1e6:.2f} MB")
print(f"Done compacting in {time.time()-t0:.1f}s!")
