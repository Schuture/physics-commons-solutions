#!/usr/bin/env python3
"""
Download compact 1-minute PSP FIELDS magnetic field (PSP_FLD_L2_MAG_RTN_1MIN)
and hourly merged ephemeris/plasma (PSP_HELIO1HR_POSITION + PSP_COHO1HR_MERGED_MAG_PLASMA)
for all PSP encounters E01-E28 (+-8 days around perihelion) from NASA CDAWeb HAPI.

Usage:
  python3 fetch_psp_data.py --out-dir .tmp/pc007145
"""
import argparse
import io
import os
import time
from concurrent.futures import ThreadPoolExecutor, as_completed

import numpy as np
import pandas as pd
import requests

HAPI_BASE = "https://cdaweb.gsfc.nasa.gov/hapi"
RS_PER_AU = 215.03215567
OMEGA_CARR_DEG_PER_DAY = 360.0 / 25.38  # 14.18439716 deg/day sidereal
OMEGA_CARR_DEG_PER_HR = OMEGA_CARR_DEG_PER_DAY / 24.0
R_SS_RS = 2.5


def hapi_get(url, retries=5, timeout=60):
    last_err = None
    for k in range(retries):
        try:
            r = requests.get(url, timeout=timeout)
            if r.status_code == 200:
                return r
            last_err = RuntimeError(f"HTTP {r.status_code}: {r.text[:200]}")
        except Exception as e:
            last_err = e
        time.sleep(1.5 * (k + 1))
    raise last_err


def find_unique_perihelia(helio_df):
    r = helio_df["r_rs"].values
    t = helio_df["t"].values
    cand = np.where((r < 60.0) & np.isfinite(r))[0]
    groups = []
    for i in cand:
        if not groups or (i - groups[-1][-1]) > 24 * 30:
            groups.append([i])
        else:
            groups[-1].append(i)
    peris = []
    for k, g in enumerate(groups, 1):
        idx = g[int(np.argmin(r[g]))]
        peris.append({
            "enc": k,
            "t_peri": pd.Timestamp(t[idx], tz="UTC"),
            "r_min_rs": float(r[idx]),
            "hg_lat_peri": float(helio_df["HG_LAT"].iloc[idx]),
            "hg_lon_peri": float(helio_df["HG_LON"].iloc[idx]),
        })
    return pd.DataFrame(peris)


def get_mag_1min_time_len():
    info = hapi_get(f"{HAPI_BASE}/info?id=PSP_FLD_L2_MAG_RTN_1MIN").json()
    tlen = info["parameters"][0]["length"]
    return int(tlen)


def fetch_mag_1min_enc(enc, t_peri, half_days, time_len):
    t0 = (t_peri - pd.Timedelta(days=half_days)).strftime("%Y-%m-%dT%H:%M:%SZ")
    t1 = (t_peri + pd.Timedelta(days=half_days)).strftime("%Y-%m-%dT%H:%M:%SZ")
    url = (
        f"{HAPI_BASE}/data?id=PSP_FLD_L2_MAG_RTN_1MIN"
        f"&parameters=Time,psp_fld_l2_mag_RTN_1min"
        f"&time.min={t0}&time.max={t1}&format=binary"
    )
    r = hapi_get(url, retries=5, timeout=90)
    raw = r.content
    if raw.lstrip().startswith(b"{"):
        return enc, pd.DataFrame()
    rec_sz = time_len + 24  # 3 float64
    if len(raw) % rec_sz != 0:
        raise RuntimeError(f"E{enc:02d}: unexpected binary size {len(raw)} vs rec_sz {rec_sz}")
    n = len(raw) // rec_sz
    if n == 0:
        return enc, pd.DataFrame()
    dt = np.dtype([("Time", f"S{time_len}"), ("BR", "<f8"), ("BT", "<f8"), ("BN", "<f8")])
    arr = np.frombuffer(raw, dtype=dt)
    ts = pd.to_datetime([x.decode("ascii").rstrip("\x00 ") for x in arr["Time"]], utc=True)
    df = pd.DataFrame({
        "enc": np.int16(enc),
        "t_ns": ts.asi8,
        "BR": arr["BR"].astype(np.float32),
        "BT": arr["BT"].astype(np.float32),
        "BN": arr["BN"].astype(np.float32),
    })
    bad = (df["BR"] < -1e20) | (df["BT"] < -1e20) | (df["BN"] < -1e20)
    df.loc[bad, ["BR", "BT", "BN"]] = np.nan
    df["Bmag"] = np.sqrt(df["BR"] ** 2 + df["BT"] ** 2 + df["BN"] ** 2)
    return enc, df


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", default=".tmp/pc007145")
    ap.add_argument("--half-days", type=float, default=8.0)
    ap.add_argument("--workers", type=int, default=2)
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)

    # 1. Load or fetch HELIO1HR
    helio_path = os.path.join(args.out_dir, "helio1hr_2018_2026.csv.gz")
    if os.path.exists(helio_path):
        helio = pd.read_csv(helio_path)
        helio["t"] = pd.to_datetime(helio["Time"], utc=True)
    else:
        url = (
            f"{HAPI_BASE}/data?id=PSP_HELIO1HR_POSITION"
            "&parameters=Time,RAD_AU,HG_LAT,HG_LON,HGI_LON"
            "&time.min=2018-10-01T00:00:00Z&time.max=2026-07-01T00:00:00Z&format=csv"
        )
        r = hapi_get(url, timeout=60)
        helio = pd.read_csv(io.StringIO(r.text), names=["Time", "RAD_AU", "HG_LAT", "HG_LON", "HGI_LON"])
        helio["t"] = pd.to_datetime(helio["Time"], utc=True)
        helio["r_rs"] = helio["RAD_AU"] * RS_PER_AU
        helio.to_csv(helio_path, index=False)

    # Verify Carrington rotation rate empirically
    dlon = np.degrees(np.unwrap(np.radians(helio["HGI_LON"].values - helio["HG_LON"].values)))
    dt_day = (helio["t"] - helio["t"].iloc[0]).dt.total_seconds().values / 86400.0
    omega_emp = float(np.polyfit(dt_day, dlon, 1)[0])
    print(f"[ephem] Verified Omega_Carr = {omega_emp:.6f} deg/day (exact={OMEGA_CARR_DEG_PER_DAY:.6f})")

    # 2. Load or fetch COHO1HR
    hr_path = os.path.join(args.out_dir, "psp_hourly_merged_2018_2026.csv.gz")
    if os.path.exists(hr_path):
        hr = pd.read_csv(hr_path)
        hr["t"] = pd.to_datetime(hr["t"], utc=True)
        print(f"[coho] Loaded cached merged hourly {len(hr)} rows; valid VR={(hr['VR'].notna()).sum()}")
    else:
        coho_raw = os.path.join(args.out_dir, "coho1hr_raw.csv")
        if not os.path.exists(coho_raw):
            url = (
                f"{HAPI_BASE}/data?id=PSP_COHO1HR_MERGED_MAG_PLASMA"
                "&time.min=2018-10-01T00:00:00Z&time.max=2026-07-01T00:00:00Z&format=csv"
            )
            r = hapi_get(url, timeout=90)
            with open(coho_raw, "wb") as f:
                f.write(r.content)
        coho_cols = [
            "Time", "radialDistance", "heliographicLatitude", "heliographicLongitude",
            "BR", "BT", "BN", "B", "VR", "VT", "VN", "ProtonSpeed",
            "flow_theta", "flow_lon", "protonDensity", "protonTemp"
        ]
        coho = pd.read_csv(coho_raw, names=coho_cols)
        for c in coho_cols[1:]:
            coho.loc[coho[c] < -1e20, c] = np.nan
        coho["t"] = pd.to_datetime(coho["Time"], utc=True)

        # Merge helio + coho hourly
        hr = pd.merge(
            helio[["t", "r_rs", "HG_LAT", "HG_LON", "HGI_LON"]],
            coho[["t", "VR", "VT", "VN", "ProtonSpeed", "protonDensity", "protonTemp", "B", "BR", "BT", "BN"]],
            on="t", how="left", suffixes=("", "_coho"),
        ).sort_values("t").reset_index(drop=True)
        hr["t_ns"] = hr["t"].astype("int64")
        hr.to_csv(hr_path, index=False)
        print(f"[coho] Saved merged hourly {len(hr)} rows; valid VR={(hr['VR'].notna()).sum()}, valid n_p={(hr['protonDensity'].notna()).sum()}")
        if os.path.exists(coho_raw):
            os.remove(coho_raw)

    # 3. Identify unique perihelia
    peris = find_unique_perihelia(helio)
    print(f"[ephem] Found {len(peris)} unique perihelia: E{peris['enc'].min():02d}..E{peris['enc'].max():02d}")

    # 4. Download MAG_RTN_1MIN +-half_days for every encounter
    tlen = get_mag_1min_time_len()
    print(f"[mag1m] Time string length = {tlen}; fetching +- {args.half_days} d for {len(peris)} encounters...")
    t_start = time.time()
    frames = []
    summary_rows = []
    with ThreadPoolExecutor(max_workers=args.workers) as ex:
        futs = {
            ex.submit(fetch_mag_1min_enc, int(row.enc), row.t_peri, args.half_days, tlen): row
            for row in peris.itertuples()
        }
        for fut in as_completed(futs):
            row = futs[fut]
            try:
                enc, df = fut.result()
            except Exception as e:
                print(f"  [WARN] E{int(row.enc):02d} FAILED: {e}")
                summary_rows.append({
                    "enc": int(row.enc), "t_peri": str(row.t_peri),
                    "r_min_rs": row.r_min_rs, "n_1min": 0, "n_valid_B": 0, "n_valid_VR_hr": 0,
                })
                continue
            # Check hourly plasma coverage in same window
            w0 = row.t_peri - pd.Timedelta(days=args.half_days)
            w1 = row.t_peri + pd.Timedelta(days=args.half_days)
            hs = hr[(hr["t"] >= w0) & (hr["t"] <= w1)]
            n_vr = int(hs["VR"].notna().sum())
            vr_med = float(hs["VR"].median()) if n_vr > 0 else np.nan
            n_vb = int(df["Bmag"].notna().sum()) if len(df) else 0
            print(f"  E{enc:02d} {str(row.t_peri)[:16]} r_min={row.r_min_rs:5.2f} Rs  n1m={len(df):5d}  validB={n_vb:5d}  hrVR={n_vr:3d}/{len(hs)}  medVR={vr_med:5.0f}")
            summary_rows.append({
                "enc": int(row.enc),
                "t_peri": str(row.t_peri),
                "r_min_rs": round(row.r_min_rs, 3),
                "hg_lat_peri": round(row.hg_lat_peri, 2),
                "hg_lon_peri": round(row.hg_lon_peri, 2),
                "n_1min": len(df),
                "n_valid_B": n_vb,
                "n_valid_VR_hr": n_vr,
                "n_hr_total": len(hs),
                "vr_med_kms": round(vr_med, 1) if np.isfinite(vr_med) else np.nan,
                "np_med_cm3": round(float(hs["protonDensity"].median()), 1) if hs["protonDensity"].notna().any() else np.nan,
            })
            if len(df):
                frames.append(df)

    full = pd.concat(frames, ignore_index=True).sort_values(["enc", "t_ns"]).reset_index(drop=True)
    out_mag = os.path.join(args.out_dir, "psp_mag_1min_E01_E28.parquet" if False else "psp_mag_1min_E01_E28.npz")
    np.savez_compressed(
        out_mag,
        enc=full["enc"].values.astype(np.int16),
        t_ns=full["t_ns"].values.astype(np.int64),
        BR=full["BR"].values.astype(np.float32),
        BT=full["BT"].values.astype(np.float32),
        BN=full["BN"].values.astype(np.float32),
        Bmag=full["Bmag"].values.astype(np.float32),
    )
    sum_df = pd.DataFrame(summary_rows).sort_values("enc").reset_index(drop=True)
    sum_df.to_csv(os.path.join(args.out_dir, "encounter_summary.csv"), index=False)
    print(f"[done] Saved {len(full)} 1-min rows across {(sum_df['n_valid_B']>0).sum()} encounters in {time.time()-t_start:.1f} s -> {out_mag}")

    # 5. Self-contained SPI L3 MOM VR backfill for encounters where COHO1HR has <24 valid VR hours (E10, E14)
    missing_vr = sum_df[sum_df["n_valid_VR_hr"] < 24]
    if len(missing_vr) > 0:
        spi_path = os.path.join(args.out_dir, "spi_vr_backfill.csv.gz")
        print(f"[spi] Backfilling VR from PSP_SWP_SPI_SF00_L3_MOM for encounters: {missing_vr['enc'].tolist()}")
        info = hapi_get(f"{HAPI_BASE}/info?id=PSP_SWP_SPI_SF00_L3_MOM", timeout=30).json()
        spi_tlen = int(info["parameters"][0]["length"])
        spi_frames = []
        for row in missing_vr.itertuples():
            tp = pd.Timestamp(row.t_peri, tz="UTC") if pd.Timestamp(row.t_peri).tzinfo is None else pd.Timestamp(row.t_peri)
            t0 = (tp - pd.Timedelta(days=args.half_days)).strftime("%Y-%m-%dT%H:%M:%SZ")
            t1 = (tp + pd.Timedelta(days=args.half_days)).strftime("%Y-%m-%dT%H:%M:%SZ")
            url = (
                f"{HAPI_BASE}/data?id=PSP_SWP_SPI_SF00_L3_MOM"
                f"&parameters=Time,VEL_RTN_SUN&time.min={t0}&time.max={t1}&format=binary"
            )
            r = hapi_get(url, retries=5, timeout=120)
            raw = r.content
            if not raw or raw.lstrip().startswith(b"{"):
                continue
            fdt = "<f8" if (len(raw) % (spi_tlen + 24) == 0) else "<f4"
            dt = np.dtype([("Time", f"S{spi_tlen}"), ("VR", fdt), ("VT", fdt), ("VN", fdt)])
            arr = np.frombuffer(raw, dtype=dt)
            ts = pd.to_datetime([x.decode("ascii").rstrip("\x00 ") for x in arr["Time"]], utc=True)
            vr = arr["VR"].astype(np.float64)
            vr[(vr < 100.0) | (vr > 1200.0) | (~np.isfinite(vr))] = np.nan
            sdf = pd.DataFrame({"t": ts, "VR": vr}).dropna()
            if len(sdf) == 0:
                continue
            sdf["t6"] = sdf["t"].dt.floor("6min")
            g = sdf.groupby("t6")["VR"].median().reset_index()
            spi_frames.append(pd.DataFrame({
                "enc": int(row.enc),
                "t0": (g["t6"].astype("int64") // 10**9).values,
                "VR_kms": g["VR"].values,
            }))
            print(f"  [spi] E{int(row.enc):02d}: {len(g)} 6-min median VR bins, med={g['VR'].median():.1f} km/s")
        if spi_frames:
            pd.concat(spi_frames, ignore_index=True).to_csv(spi_path, index=False)
            print(f"[spi] Saved {spi_path}")


if __name__ == "__main__":
    main()
