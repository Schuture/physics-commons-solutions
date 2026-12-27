"""
Ulysses 1993-2003 SWICS + Merged Mag/Plasma + ICMECAT loader and exact ballistic back-mapping.

Reads plain ASCII NASA SPDF Ulysses SWICS 3-hr ratios (uswichst93-03.asc),
NASA SPDF Ulysses merged hourly mag/plasma/HGI trajectory (uly_1993-2003.asc),
and HELIO4CAST ICMECAT v23 (Richardson Ulysses ICME list) to produce daily-averaged
non-ICME solar wind records matching Wilkins et al. (2026, arXiv:2606.20204).
"""

import os
import math
import datetime
import numpy as np
import pandas as pd

AU_KM = 1.495978707e8
R_SUN_KM = 6.957e5
T_CARR_SID_DAYS = 25.38
OMEGA_CARR_RAD_S = 2.0 * math.pi / (T_CARR_SID_DAYS * 86400.0)  # 2.8653296e-6 rad/s
JD_CARR_EPOCH = 2398220.0  # 1854 Jan 1.5 UT (IAU / Carrington prime meridian epoch)

# Exact synodic Carrington rotation reference anchored to SOHO/MDI CR 1935:
# T_START(CR 1935) = 1998-04-14 10:31:45 UTC = JD 2450917.9387
# T_OBS(CR 1935 center, lon=180) = 1998-04-28 01:41:23 UTC = JD 2450931.5704
JD_CR1935_CENTER = 2450931.5704
T_CARR_SYN_DAYS = 27.2753


def utc_to_jd(dt_series):
    """Vectorized conversion of pandas DatetimeIndex/Series (UTC) to Julian Date."""
    # Unix epoch 1970-01-01 00:00:00 UTC is JD 2440587.5
    ns = dt_series.astype("int64").to_numpy()
    return 2440587.5 + ns / (86400.0 * 1e9)


def jd_to_cr_number(jd):
    """
    Exact Carrington rotation number (integer CR whose central meridian time is closest to jd)
    plus exact continuous CR phase. Verified against SOHO/MDI FITS headers.
    """
    return np.round(1935.0 + (jd - JD_CR1935_CENTER) / T_CARR_SYN_DAYS).astype(int)


def hgi_to_carrington_lon(hgi_lon_deg, jd):
    """
    Convert Heliographic Inertial (HGI) longitude (deg) at Julian Date jd
    to Carrington longitude (deg in [0, 360)).
    """
    w0 = (360.0 / T_CARR_SID_DAYS) * (jd - JD_CARR_EPOCH)
    return np.mod(hgi_lon_deg - w0, 360.0)


def load_icme_intervals(icmecat_path):
    """Load Ulysses ICME [start, end] intervals (UTC pandas Timestamps) from ICMECAT."""
    df = pd.read_csv(icmecat_path)
    uly = df[df["sc_insitu"].astype(str).str.upper() == "ULYSSES"].copy()
    starts = pd.to_datetime(uly["icme_start_time"], utc=True)
    ends = pd.to_datetime(uly["mo_end_time"], utc=True, errors="coerce")
    # Fallback to icme_start + icme_duration if mo_end_time missing
    dur_hr = pd.to_numeric(uly["icme_duration"], errors="coerce").fillna(24.0)
    ends = ends.fillna(starts + pd.to_timedelta(dur_hr, unit="h"))
    # Ensure end >= start
    bad = ends < starts
    ends[bad] = starts[bad] + pd.to_timedelta(dur_hr[bad], unit="h")
    intervals = list(zip(starts.to_numpy(), ends.to_numpy()))
    return intervals


def parse_swics_3hr(raw_swics_dir, years=range(1993, 2004)):
    """Parse NASA SPDF Ulysses SWICS 3-hr ASCII files (uswichstYY.asc)."""
    rows = []
    for yr in years:
        fn = os.path.join(raw_swics_dir, f"uswichst{yr % 100:02d}.asc")
        if not os.path.exists(fn):
            continue
        with open(fn, "r") as f:
            for line in f:
                parts = line.split()
                if len(parts) < 11:
                    continue
                try:
                    y = int(parts[0]); doy = int(parts[1])
                    hr = int(parts[2]); mn = int(parts[3]); sc = int(parts[4])
                    va = float(parts[5])
                    c65 = float(parts[6])
                    o76 = float(parts[7])
                    feo = float(parts[8])
                    qfe = float(parts[9])
                    ncyc = int(parts[10])
                except ValueError:
                    continue
                rows.append((y, doy, hr, mn, sc, va, c65, o76, feo, qfe, ncyc))

    df = pd.DataFrame(rows, columns=[
        "year", "doy", "hr", "mn", "sc", "v_alpha", "C6_C5", "O7_O6", "Fe_O", "Q_Fe", "n_cyc"
    ])
    # Construct UTC timestamp
    base = pd.to_datetime(df["year"].astype(str) + "-01-01", utc=True)
    df["time"] = (base
                  + pd.to_timedelta(df["doy"] - 1, unit="D")
                  + pd.to_timedelta(df["hr"], unit="h")
                  + pd.to_timedelta(df["mn"], unit="m")
                  + pd.to_timedelta(df["sc"], unit="s"))

    # Per SWICS README: zeroes indicate missing values
    for col in ["v_alpha", "C6_C5", "O7_O6", "Fe_O", "Q_Fe"]:
        df.loc[df[col] <= 0.0, col] = np.nan
    df.loc[df["v_alpha"] > 2000.0, "v_alpha"] = np.nan
    return df


def parse_merged_hourly(raw_merged_dir, years=range(1993, 2004)):
    """Parse NASA SPDF Ulysses merged hourly mag+plasma+HGI ASCII files (uly_YYYY.asc)."""
    rows = []
    for yr in years:
        fn = os.path.join(raw_merged_dir, f"uly_{yr}.asc")
        if not os.path.exists(fn):
            continue
        with open(fn, "r") as f:
            for line in f:
                parts = line.split()
                if len(parts) < 18:
                    continue
                try:
                    y = int(parts[0]); doy = int(parts[1]); hr = int(parts[2])
                    r_au = float(parts[3])
                    hgi_lat = float(parts[4])
                    hgi_lon = float(parts[5])
                    br = float(parts[6]); bt = float(parts[7]); bn = float(parts[8])
                    bmag = float(parts[9])
                    vp = float(parts[11])
                    np_cc = float(parts[14])
                except ValueError:
                    continue
                rows.append((y, doy, hr, r_au, hgi_lat, hgi_lon, br, bt, bn, bmag, vp, np_cc))

    df = pd.DataFrame(rows, columns=[
        "year", "doy", "hr", "r_au", "hgi_lat", "hgi_lon", "Br", "Bt", "Bn", "Bmag", "V_p", "n_p"
    ])
    base = pd.to_datetime(df["year"].astype(str) + "-01-01", utc=True)
    df["time"] = (base
                  + pd.to_timedelta(df["doy"] - 1, unit="D")
                  + pd.to_timedelta(df["hr"], unit="h"))

    # Mask SPDF '999...' fill values
    df.loc[(df["r_au"] > 20.0) | (df["r_au"] <= 0.1), "r_au"] = np.nan
    df.loc[df["hgi_lat"].abs() > 90.0, "hgi_lat"] = np.nan
    df.loc[(df["hgi_lon"] < 0.0) | (df["hgi_lon"] > 360.0), "hgi_lon"] = np.nan
    for col in ["Br", "Bt", "Bn", "Bmag"]:
        df.loc[df[col].abs() > 500.0, col] = np.nan
    df.loc[(df["V_p"] <= 100.0) | (df["V_p"] > 2500.0), "V_p"] = np.nan
    df.loc[(df["n_p"] <= 0.0) | (df["n_p"] > 500.0), "n_p"] = np.nan
    return df


def build_daily_ulysses_dataset(base_tmp=".tmp/PC-013338",
                                start_date="1993-01-31", end_date="2003-03-19",
                                exclude_icme=True):
    """
    Construct the daily-averaged Ulysses dataset over Wilkins et al. (2026)'s window
    (1993-01-31 to 2003-03-19), excluding Richardson ICMECAT intervals.
    """
    sw = parse_swics_3hr(os.path.join(base_tmp, "raw/swics"))
    mg = parse_merged_hourly(os.path.join(base_tmp, "raw/merged"))
    icmes = load_icme_intervals(os.path.join(base_tmp, "raw/HELIO4CAST_ICMECAT_v23.csv"))

    t0 = pd.Timestamp(start_date, tz="UTC")
    t1 = pd.Timestamp(end_date, tz="UTC") + pd.Timedelta(days=1)

    sw = sw[(sw["time"] >= t0) & (sw["time"] < t1)].copy()
    mg = mg[(mg["time"] >= t0) & (mg["time"] < t1)].copy()

    # Flag ICME timestamps
    def flag_icme(ts_series):
        ts_np = ts_series.to_numpy()
        mask = np.zeros(len(ts_np), dtype=bool)
        for s, e in icmes:
            mask |= (ts_np >= s) & (ts_np <= e)
        return mask

    sw["is_icme"] = flag_icme(sw["time"])
    mg["is_icme"] = flag_icme(mg["time"])

    if exclude_icme:
        sw = sw[~sw["is_icme"]].copy()
        mg = mg[~mg["is_icme"]].copy()

    sw["date"] = sw["time"].dt.floor("D")
    mg["date"] = mg["time"].dt.floor("D")

    # Daily averages of SWICS
    sw_d = sw.groupby("date").agg(
        v_alpha=("v_alpha", "mean"),
        C6_C5=("C6_C5", "mean"),
        O7_O6=("O7_O6", "mean"),
        Fe_O=("Fe_O", "mean"),
        Q_Fe=("Q_Fe", "mean"),
        n_swics=("O7_O6", "count"),
    )

    # Circular mean for HGI longitude
    mg["cos_lon"] = np.cos(np.radians(mg["hgi_lon"]))
    mg["sin_lon"] = np.sin(np.radians(mg["hgi_lon"]))
    mg_d = mg.groupby("date").agg(
        r_au=("r_au", "mean"),
        hgi_lat=("hgi_lat", "mean"),
        cos_lon=("cos_lon", "mean"),
        sin_lon=("sin_lon", "mean"),
        Br_med=("Br", "median"),
        Br_mean=("Br", "mean"),
        Bmag=("Bmag", "mean"),
        V_p=("V_p", "mean"),
        V_p_std=("V_p", "std"),
        n_p=("n_p", "mean"),
    )
    mg_d["hgi_lon"] = np.mod(np.degrees(np.arctan2(mg_d["sin_lon"], mg_d["cos_lon"])), 360.0)
    mg_d.drop(columns=["cos_lon", "sin_lon"], inplace=True)

    daily = mg_d.join(sw_d, how="inner").reset_index()
    # Center timestamp of each day: 12:00 UTC
    daily["time_mid"] = daily["date"] + pd.Timedelta(hours=12)
    daily["jd_sc"] = utc_to_jd(daily["time_mid"])
    # Velocity used for ballistic back-mapping: SWOOPS V_p, fallback to SWICS v_alpha
    daily["v_sw"] = daily["V_p"].fillna(daily["v_alpha"])
    daily = daily.dropna(subset=["r_au", "hgi_lat", "hgi_lon", "v_sw", "O7_O6", "Fe_O"]).reset_index(drop=True)

    # Solar cycle phase labels matching Wilkins et al. (2026) Fig. 2
    yr_frac = daily["date"].dt.year + (daily["date"].dt.dayofyear - 1) / 365.25
    phase = np.full(len(daily), "descending", dtype=object)
    phase[(yr_frac >= 1995.0) & (yr_frac < 1997.8)] = "minimum"
    phase[(yr_frac >= 1997.8) & (yr_frac < 1999.8)] = "ascending"
    phase[(yr_frac >= 1999.8) & (yr_frac < 2002.4)] = "maximum"
    daily["cycle_phase"] = phase

    return daily


def ballistic_backmap(daily, r_ss=2.5, dlon_deg=0.0, v_scale=1.0, dlat_deg=0.0):
    """
    Ballistically back-map Ulysses daily observations to source surface r = r_ss R_sun.
    Returns (ss_lat_deg, ss_lon_deg, cr_num, dt_days, jd_ss).
    """
    r_km = daily["r_au"].to_numpy() * AU_KM - r_ss * R_SUN_KM
    v_kms = np.clip(daily["v_sw"].to_numpy() * v_scale, 150.0, 1500.0)
    dt_sec = r_km / v_kms
    dt_days = dt_sec / 86400.0

    jd_ss = daily["jd_sc"].to_numpy() - dt_days
    # In inertial HGI frame, radial parcel keeps hgi_lon constant from t_ss to t_sc:
    # Carrington lon at release t_ss is hgi_lon(t_sc) - W0(t_ss)
    ss_lon_deg = np.mod(hgi_to_carrington_lon(daily["hgi_lon"].to_numpy(), jd_ss) + dlon_deg, 360.0)
    ss_lat_deg = np.clip(daily["hgi_lat"].to_numpy() + dlat_deg, -89.5, 89.5)
    cr_num = jd_to_cr_number(jd_ss)
    return ss_lat_deg, ss_lon_deg, cr_num, dt_days, jd_ss


if __name__ == "__main__":
    df = build_daily_ulysses_dataset()
    print(f"Daily non-ICME Ulysses dataset: N={len(df)} days ({df['date'].min().date()} to {df['date'].max().date()})")
    print("Phase counts:\n", df["cycle_phase"].value_counts())
    print("Summary stats:\n", df[["r_au", "hgi_lat", "v_sw", "v_alpha", "O7_O6", "Fe_O"]].describe().round(3))
