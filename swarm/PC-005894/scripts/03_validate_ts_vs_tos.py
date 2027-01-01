#!/usr/bin/env python3
"""
Step 3 for PC-005894: Independent validation verifying that ocean-masked Amon/ts
(land-fraction masked via fx/sftlf < 5%) matches native ocean Omon/tos across
matched CMIP6 realizations (CanESM5, MIROC6, GISS-E2-1-G) to high precision for
Nino3, Nino4, Nino3.4, zonal gradient, and CP/EP event classification.
"""
import os, json, time, warnings
import numpy as np
import pandas as pd
import requests
import h5py

warnings.filterwarnings("ignore")

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DATA_DIR = os.path.join(ROOT, "data")
TMP_BASE = os.environ.get("TMPDIR", os.path.join(ROOT, "..", ".tmp"))
RAW_DIR = os.path.abspath(os.path.join(TMP_BASE, "PC-005894", "raw"))
os.makedirs(RAW_DIR, exist_ok=True)

HEADERS = {"User-Agent": "Mozilla/5.0 (compatible; research-pc005894/1.0)"}
ESGF_API = "https://esgf-node.ornl.gov/esgf-1-5-bridge"
FAST_HOSTS = [
    "g-52ba3.fd635.8443.data.globus.org",
    "crd-esgf-drc.ec.gc.ca",
    "dpesgf03.nccs.nasa.gov",
]


def pick_url(urls):
    http = [u.split("|")[0] for u in urls if "HTTPServer" in u]
    for h in FAST_HOSTS:
        for u in http:
            if h in u:
                return u
    for u in http:
        if "esgf-node.ornl.gov/thredds/fileServer/css03_data" in u:
            return u.replace("http://esgf-node.ornl.gov/thredds/fileServer/css03_data",
                             "https://g-52ba3.fd635.8443.data.globus.org/css03_data").replace(
                             "https://esgf-node.ornl.gov/thredds/fileServer/css03_data",
                             "https://g-52ba3.fd635.8443.data.globus.org/css03_data")
    return None


def extract_tos_boxes(path):
    from scipy.io import netcdf_file
    try:
        with h5py.File(path, "r") as hf:
            keys = list(hf.keys())
            tos = np.array(hf["tos"][:], dtype=np.float64)
            fill = hf["tos"].attrs.get("_FillValue", hf["tos"].attrs.get("missing_value", 1e20))
            if isinstance(fill, np.ndarray): fill = fill.flat[0]
            lat_k = "latitude" if "latitude" in keys else "lat"
            lon_k = "longitude" if "longitude" in keys else "lon"
            lat = np.array(hf[lat_k][:], dtype=np.float64)
            lon = np.mod(np.array(hf[lon_k][:], dtype=np.float64), 360.0)
    except Exception:
        with netcdf_file(path, "r", mmap=False) as nf:
            keys = list(nf.variables.keys())
            tos = np.array(nf.variables["tos"].data, dtype=np.float64)
            fill = getattr(nf.variables["tos"], "_FillValue", getattr(nf.variables["tos"], "missing_value", 1e20))
            lat_k = "latitude" if "latitude" in keys else "lat"
            lon_k = "longitude" if "longitude" in keys else "lon"
            lat = np.array(nf.variables[lat_k].data, dtype=np.float64)
            lon = np.mod(np.array(nf.variables[lon_k].data, dtype=np.float64), 360.0)
    tos[np.isclose(tos, float(fill)) | (np.abs(tos) > 1e10)] = np.nan
    if np.nanmean(tos[0]) > 150.0:
        tos -= 273.15
    if lat.ndim == 1:
        lon2d, lat2d = np.meshgrid(lon, lat)
    else:
        lat2d, lon2d = lat, lon

    w2d = np.cos(np.deg2rad(lat2d))
    def box(lat0, lat1, lon0, lon1):
        m = (lat2d >= lat0) & (lat2d <= lat1) & (lon2d >= lon0) & (lon2d <= lon1)
        sub = tos[:, m]
        wm = w2d[m][None, :]
        ok = np.isfinite(sub)
        w = wm * ok
        return np.sum(np.where(ok, sub, 0.0) * w, axis=1) / np.maximum(np.sum(w, axis=1), 1e-12)

    return {
        "nino3": box(-5, 5, 210, 270),
        "nino4": box(-5, 5, 160, 210),
        "nino34": box(-5, 5, 190, 240),
        "trop_sst": box(-20, 20, 0, 360),
        "wp_std": box(-5, 5, 120, 170),
        "ep_std": box(-5, 5, 190, 280),
        "wp_gan": box(-5, 5, 135, 165),
        "cp_gan1": box(-5, 5, 185, 215),
    }


def main():
    cmip_df = pd.read_csv(os.path.join(DATA_DIR, "cmip6_monthly_indices.csv.gz"))
    # Validate original 3 models + all 3 newly ocean-masked DAMIP models against native Omon/tos
    targets = [
        ("CanESM5", "hist-nat"),
        ("MIROC6", "hist-nat"),
        ("GISS-E2-1-G", "hist-nat"),
        ("BCC-CSM2-MR", "hist-nat"),
        ("CNRM-CM6-1", "hist-nat"),
        ("FGOALS-g3", "hist-nat"),
    ]
    report = {}
    for model, exp in targets:
        sub_m = cmip_df[(cmip_df["model"] == model) & (cmip_df["experiment"] == exp)]
        if sub_m.empty:
            continue
        mids = sorted(sub_m["member_id"].unique())
        # Query ESGF for matching Omon/tos
        r = requests.get(ESGF_API, params={
            "type": "File", "limit": 50, "format": "application/solr+json",
            "project": "CMIP6", "source_id": model, "experiment_id": exp,
            "variable_id": "tos", "table_id": "Omon", "latest": "true"
        }, headers=HEADERS, timeout=25)
        docs = r.json()["response"]["docs"]
        # Find a member that exists in both cmip_df and docs with a single file covering 1850-2014/2020
        chosen_mid, chosen_doc, chosen_url = None, None, None
        for mid in mids:
            mdocs = [d for d in docs if (d.get("member_id", [""])[0] == mid)]
            # Prefer a single chunk or chunk starting 1950/1850
            for d in mdocs:
                u = pick_url(d.get("url", []))
                if u:
                    chosen_mid, chosen_doc, chosen_url = mid, d, u
                    break
            if chosen_url:
                break
        if not chosen_url:
            print(f"Skipping {model}: no fast Omon/tos URL found", flush=True)
            continue

        title = chosen_doc["title"]
        rng = title.replace(".nc", "").split("_")[-1]
        sy, sm = int(rng.split("-")[0][:4]), int(rng.split("-")[0][4:6])
        tmp_nc = os.path.join(RAW_DIR, f"val_tos_{model}_{chosen_mid}.nc")
        print(f"Downloading Omon/tos for {model} {exp} {chosen_mid} ({chosen_doc.get('size',0)/1e6:.1f} MB)...", flush=True)
        with requests.get(chosen_url, headers=HEADERS, stream=True, timeout=90) as resp:
            resp.raise_for_status()
            with open(tmp_nc, "wb") as f:
                for ch in resp.iter_content(chunk_size=1024 * 1024):
                    if ch:
                        f.write(ch)
        try:
            tos_boxes = extract_tos_boxes(tmp_nc)
        finally:
            if os.path.exists(tmp_nc):
                os.remove(tmp_nc)

        n = len(tos_boxes["nino3"])
        m0 = sy * 12 + (sm - 1)
        idx = m0 + np.arange(n)
        tdf = pd.DataFrame({
            "year": idx // 12, "month": (idx % 12) + 1,
            **{f"tos_{k}": v for k, v in tos_boxes.items()}
        })
        mdf = sub_m[sub_m["member_id"] == chosen_mid].merge(tdf, on=["year", "month"], how="inner")
        # Compare anomalies (remove monthly climatology over common overlap)
        metrics = {}
        for k in ["nino3", "nino4", "nino34", "trop_sst"]:
            a_ts = mdf[k].values - mdf.groupby("month")[k].transform("mean").values
            a_tos = mdf[f"tos_{k}"].values - mdf.groupby("month")[f"tos_{k}"].transform("mean").values
            r_val = float(np.corrcoef(a_ts, a_tos)[0, 1])
            rmse = float(np.sqrt(np.mean((a_ts - a_tos) ** 2)))
            mean_bias = float(np.mean(mdf[k].values - mdf[f"tos_{k}"].values))
            metrics[k] = {"corr_anom": round(r_val, 5), "rmse_anom_C": round(rmse, 4), "mean_offset_C": round(mean_bias, 4)}

        # Also check DJF CP/EP agreement (Yeh/Kug N4 > N3)
        djf = mdf[mdf["month"].isin([12, 1, 2])].copy()
        djf["ey"] = np.where(djf["month"] == 12, djf["year"], djf["year"] - 1)
        # Anomalies first
        for col in ["nino3", "nino4", "tos_nino3", "tos_nino4"]:
            mdf[col + "_a"] = mdf[col] - mdf.groupby("month")[col].transform("mean")
        djf = mdf[mdf["month"].isin([12, 1, 2])].copy()
        djf["ey"] = np.where(djf["month"] == 12, djf["year"], djf["year"] - 1)
        g = djf.groupby("ey")[["nino3_a", "nino4_a", "tos_nino3_a", "tos_nino4_a"]].mean()
        def classify(n3, n4):
            ev = np.maximum(n3, n4) >= 0.5
            return np.where(~ev, "N", np.where(n4 > n3, "CP", "EP"))
        c_ts = classify(g["nino3_a"].values, g["nino4_a"].values)
        c_tos = classify(g["tos_nino3_a"].values, g["tos_nino4_a"].values)
        agree_all = float(np.mean(c_ts == c_tos))
        ev_mask = (c_ts != "N") & (c_tos != "N")
        agree_cpep = float(np.mean(c_ts[ev_mask] == c_tos[ev_mask])) if np.any(ev_mask) else 1.0

        report[model] = {
            "experiment": exp,
            "member_id": chosen_mid,
            "tos_file": title,
            "tos_url": chosen_url,
            "n_months_overlap": int(len(mdf)),
            "index_comparison": metrics,
            "djf_all_years_agreement": round(agree_all, 4),
            "djf_elnino_cp_ep_agreement": round(agree_cpep, 4),
            "n_common_elnino_years": int(np.sum(ev_mask)),
        }
        print(f"  {model} ({chosen_mid}, N={len(mdf)} mo): r(N3)={metrics['nino3']['corr_anom']}, r(N4)={metrics['nino4']['corr_anom']}, RMSE(N3)={metrics['nino3']['rmse_anom_C']}C, RMSE(N4)={metrics['nino4']['rmse_anom_C']}C, CP/EP agree={agree_cpep*100:.1f}%", flush=True)

    out_path = os.path.join(DATA_DIR, "ts_vs_tos_validation.json")
    with open(out_path, "w") as f:
        json.dump(report, f, indent=2)
    print(f"Saved {out_path}", flush=True)


if __name__ == "__main__":
    main()
