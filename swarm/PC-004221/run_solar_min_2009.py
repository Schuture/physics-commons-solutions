#!/usr/bin/env python3
"""
Solar Minimum (2009, Solar Cycle 23/24 minimum) Cross-Epoch Test:
Pre-anomaly gold-standard ACE SWICS (swi_h2, 1-hr -> 2-hr paired) + MFI + SWEPAM
+ daily GONG 2009 mrzqs magnetograms + exact 36-member spectral PFSS ensemble.

Directly tests whether the boundaries of large polar coronal holes supply SASW
during solar minimum (when polar CHs dominate and connect to the ecliptic) and
compares their frozen-in charge states & Fe/O FIP bias against LowLat_CH SASW,
Streamer_HCS SSW, and FSW.
"""
import concurrent.futures
import datetime
import json
import os
import re
import socket
import sys
import time
import numpy as np
import pandas as pd
import urllib3.util.connection as urllib3_cn

LOCAL_SP = os.path.abspath("./.local/lib/python3.10/site-packages")
if os.path.isdir(LOCAL_SP) and LOCAL_SP not in sys.path:
    sys.path.insert(0, LOCAL_SP)
import cdflib

urllib3_cn.allowed_gai_family = lambda: socket.AF_INET

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fetch_data import make_session, list_cdfs, fetch_bytes, clean_cdf_float
from build_catalogue import load_horizons_ephem, interp_ephem, compute_window_mhd, PHOT_FE_O
from pfss_ensemble_map import (
    build_shared_polar_masks,
    run_ballistic_sign_test,
    map_catalogue_ensemble,
)
from analyze_results import analyze_dataset

TMP_DIR = os.path.abspath(".tmp/PC-004221")
DAY_DIR = os.path.join(TMP_DIR, "ace2009_days")
GONG09_DIR = os.path.join(TMP_DIR, "gong_2009")
SUB_DIR = os.path.abspath("submission/PC-004221")
for d in (DAY_DIR, GONG09_DIR):
    os.makedirs(d, exist_ok=True)


def process_ace2009_day(date_str, urls):
    out_npz = os.path.join(DAY_DIR, f"{date_str}.npz")
    if os.path.exists(out_npz):
        return (date_str, "cached")
    sess = make_session()
    tmp_swi = os.path.join(DAY_DIR, f"_swi_{date_str}.cdf")
    tmp_mfi = os.path.join(DAY_DIR, f"_mfi_{date_str}.cdf")
    tmp_swe = os.path.join(DAY_DIR, f"_swe_{date_str}.cdf")
    try:
        b_swi = fetch_bytes(sess, urls["swi"])
        b_mfi = fetch_bytes(sess, urls["mfi"])
        b_swe = fetch_bytes(sess, urls["swe"])
        if not (b_swi and b_mfi and b_swe):
            return (date_str, "missing")
        for p, b in ((tmp_swi, b_swi), (tmp_mfi, b_mfi), (tmp_swe, b_swe)):
            with open(p, "wb") as f:
                f.write(b)

        dt0 = datetime.datetime.strptime(date_str, "%Y%m%d").replace(tzinfo=datetime.timezone.utc)
        t0_unix = int(dt0.timestamp())
        m0 = t0_unix // 60

        # MFI -> 1-min BGSEc
        cm = cdflib.CDF(tmp_mfi)
        t_mfi = cdflib.cdfepoch.unixtime(cm.varget("Epoch"))
        b_gse = clean_cdf_float(cm.varget("BGSEc"), -1e5, 1e5)
        qf_m = np.asarray(cm.varget("Q_FLAG"), dtype=np.int32)
        m_idx = np.floor(t_mfi / 60.0).astype(np.int64) - m0
        good_m = (m_idx >= 0) & (m_idx < 1440) & (qf_m == 0) & np.all(np.isfinite(b_gse), axis=1)
        B_1m = np.full((1440, 3), np.nan, dtype=np.float64)
        if np.any(good_m):
            ig = m_idx[good_m]
            cnt = np.bincount(ig, minlength=1440)
            nz = cnt > 0
            for c_i in range(3):
                B_1m[nz, c_i] = np.bincount(ig, weights=b_gse[good_m, c_i], minlength=1440)[nz] / cnt[nz]

        # SWEPAM -> 1-min V_GSE, Np, Tpr, alpha_ratio
        cs = cdflib.CDF(tmp_swe)
        t_swe = cdflib.cdfepoch.unixtime(cs.varget("Epoch"))
        v_gse = clean_cdf_float(cs.varget("V_GSE"), -2000.0, 2000.0)
        np_s = clean_cdf_float(cs.varget("Np"), 0.0, 1e4)
        tp_s = clean_cdf_float(cs.varget("Tpr"), 0.0, 1e8)
        al_s = clean_cdf_float(cs.varget("alpha_ratio"), 0.0, 1.0)
        m_idx_s = np.floor(t_swe / 60.0).astype(np.int64) - m0
        in_d = (m_idx_s >= 0) & (m_idx_s < 1440)
        V_1m = np.full((1440, 3), np.nan, dtype=np.float64)
        N_1m = np.full(1440, np.nan, dtype=np.float64)
        T_1m = np.full(1440, np.nan, dtype=np.float64)
        A_1m = np.full(1440, np.nan, dtype=np.float64)
        gv = in_d & np.all(np.isfinite(v_gse), axis=1) & (v_gse[:, 0] < -100.0) & (v_gse[:, 0] > -1500.0)
        if np.any(gv):
            ig = m_idx_s[gv]
            cnt = np.bincount(ig, minlength=1440)
            nz = cnt > 0
            for c_i in range(3):
                V_1m[nz, c_i] = np.bincount(ig, weights=v_gse[gv, c_i], minlength=1440)[nz] / cnt[nz]
        for arr, out_arr in [(np_s, N_1m), (tp_s, T_1m), (al_s, A_1m)]:
            g = in_d & np.isfinite(arr)
            if np.any(g):
                ig = m_idx_s[g]
                cnt = np.bincount(ig, minlength=1440)
                nz = cnt > 0
                out_arr[nz] = np.bincount(ig, weights=arr[g], minlength=1440)[nz] / cnt[nz]

        # Pre-anomaly SWICS swi_h2 (1-hr!)
        cw = cdflib.CDF(tmp_swi)
        t_swi = np.atleast_1d(cdflib.cdfepoch.unixtime(cw.varget("Epoch")))
        sw_vars = {}
        for k in ["O7to6", "C6to5", "C6to4", "FetoO", "avqFe", "avqO", "avqC"]:
            sw_vars["sw_" + k] = np.atleast_1d(clean_cdf_float(cw.varget(k), -1e10, 1e10)).astype(np.float32)
        for k in ["O7to6_qual", "C6to5_qual", "C6to4_qual", "FetoO_qual", "avqFe_qual", "avqO_qual", "avqC_qual"]:
            sw_vars["sw_" + k] = np.atleast_1d(np.asarray(cw.varget(k), dtype=np.int16))

        t_1m = t0_unix + np.arange(1440, dtype=np.int64) * 60 + 30
        np.savez_compressed(
            out_npz,
            t_1m=t_1m, B_GSE=B_1m.astype(np.float32), V_GSE=V_1m.astype(np.float32),
            Np=N_1m.astype(np.float32), Tp_K=T_1m.astype(np.float32), A_He=A_1m.astype(np.float32),
            t_swi=t_swi, **sw_vars,
        )
        return (date_str, "ok")
    except Exception as e:
        return (date_str, f"err:{e}")
    finally:
        for f in (tmp_swi, tmp_mfi, tmp_swe):
            if os.path.exists(f):
                try:
                    os.remove(f)
                except OSError:
                    pass


def download_gong_2009():
    sess = make_session()
    months = ["200812"] + [f"2009{m:02d}" for m in range(1, 13)]
    day_dirs = []
    for ym in months:
        url = f"https://gong2.nso.edu/oQR/zqs/{ym}/"
        r = sess.get(url, timeout=20)
        if r.status_code != 200:
            continue
        for m in re.finditer(r'href="(mrzqs(\d{6})/)"', r.text):
            d8 = "20" + m.group(2)
            if "20081224" <= d8 <= "20091231":
                day_dirs.append((d8, url + m.group(1)))

    def fetch_one(item):
        d8, durl = item
        out = os.path.join(GONG09_DIR, f"mrzqs_{d8}.fits.gz")
        if os.path.exists(out) and os.path.getsize(out) > 20000:
            return (d8, "cached")
        s = make_session()
        try:
            r = s.get(durl, timeout=20)
            if r.status_code != 200:
                return (d8, "nodir")
            files = re.findall(r'href="(mrzqs\d{6}t(\d{4})c\d+_\d+\.fits\.gz)"', r.text)
            if not files:
                return (d8, "empty")
            best_f = min(files, key=lambda x: abs(int(x[1][:2]) * 60 + int(x[1][2:]) - 720))[0]
            b = fetch_bytes(s, durl + best_f, timeout=30)
            if b and len(b) > 20000:
                with open(out, "wb") as f:
                    f.write(b)
                return (d8, "ok")
            return (d8, "short")
        except Exception as e:
            return (d8, f"err:{e}")

    ok = cached = fail = 0
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
        for _, st in ex.map(fetch_one, day_dirs):
            if st == "ok":
                ok += 1
            elif st == "cached":
                cached += 1
            else:
                fail += 1
    print(f"GONG 2009 daily maps: ok={ok}, cached={cached}, fail={fail}, total={ok+cached}")


def main():
    t0 = time.time()
    sess = make_session()
    u_swi = "https://spdf.gsfc.nasa.gov/pub/data/ace/swics/level_2_cdaweb/swi_h2/2009/"
    u_mfi = "https://spdf.gsfc.nasa.gov/pub/data/ace/mag/level_2_cdaweb/mfi_h0/2009/"
    u_swe = "https://spdf.gsfc.nasa.gov/pub/data/ace/swepam/level_2_cdaweb/swe_h0/2009/"
    m_swi = list_cdfs(sess, u_swi, r"ac_h2_swi_(\d{8})_v\d+\.cdf")
    m_mfi = list_cdfs(sess, u_mfi, r"ac_h0_mfi_(\d{8})_v\d+\.cdf")
    m_swe = list_cdfs(sess, u_swe, r"ac_h0_swe_(\d{8})_v\d+\.cdf")
    both = sorted(set(m_swi) & set(m_mfi) & set(m_swe))
    print(f"ACE 2009 overlapping days: {len(both)}")
    tasks = [(d, {"swi": u_swi + m_swi[d], "mfi": u_mfi + m_mfi[d], "swe": u_swe + m_swe[d]}) for d in both]

    ok = cached = fail = 0
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
        futs = [ex.submit(process_ace2009_day, d, u) for d, u in tasks]
        for i, fut in enumerate(concurrent.futures.as_completed(futs), 1):
            d, st = fut.result()
            if st == "ok":
                ok += 1
            elif st == "cached":
                cached += 1
            else:
                fail += 1
            if i % 60 == 0 or i == len(tasks):
                print(f"ACE 2009 progress {i}/{len(tasks)} ({time.time()-t0:.1f}s): ok={ok}, cached={cached}, fail={fail}", flush=True)

    download_gong_2009()

    # Merge ACE 2009 days and build non-overlapping 2-hour catalogue (matching 2022-2023 ACE 2-hr cadence)
    files = sorted(f for f in os.listdir(DAY_DIR) if f.endswith(".npz") and not f.startswith("_"))
    keys = None
    buckets = {}
    for fn in files:
        d = np.load(os.path.join(DAY_DIR, fn))
        if keys is None:
            keys = list(d.files)
            buckets = {k: [] for k in keys}
        for k in keys:
            arr = d[k]
            buckets[k].append(arr if arr.ndim >= 2 else np.atleast_1d(arr))
    merged = {k: np.concatenate(v, axis=0) for k, v in buckets.items()}

    ephem = load_horizons_ephem(os.path.join(TMP_DIR, "ephem_ace_2009.txt"))
    t_1m = merged["t_1m"]
    B_gse = merged["B_GSE"]
    V_gse = merged["V_GSE"]
    B_rtn = np.column_stack([-B_gse[:, 0], -B_gse[:, 1], B_gse[:, 2]])
    V_rtn = np.column_stack([-V_gse[:, 0], -V_gse[:, 1], V_gse[:, 2]])
    Np = merged["Np"]
    Tp = merged["Tp_K"]
    A_He = merged["A_He"]

    t_swi = merged["t_swi"]
    ord_s = np.argsort(t_swi)
    t_swi = t_swi[ord_s]
    sw = {k: merged[k][ord_s] for k in merged if k.startswith("sw_")}

    # Group into non-overlapping 2-hr UT blocks (120 1-min samples)
    n_blocks = len(t_1m) // 120
    rows = []
    for b_i in range(n_blocks):
        i0 = b_i * 120
        i1 = i0 + 120
        if t_1m[i1 - 1] - t_1m[i0] != 119 * 60:
            continue
        t_start = float(t_1m[i0] - 30)
        t_end = t_start + 7200.0
        t_mid = t_start + 3600.0

        # Match 1-hr swi_h2 bins inside [t_start, t_end)
        j0 = int(np.searchsorted(t_swi, t_start - 300.0, side="left"))
        j1 = int(np.searchsorted(t_swi, t_end - 300.0, side="left"))
        if j1 <= j0:
            continue

        def get_sw(vname, qname):
            vs = sw["sw_" + vname][j0:j1]
            qs = sw["sw_" + qname][j0:j1]
            g = np.isfinite(vs) & (vs > 0.0) & (qs == 0)
            return float(np.median(vs[g])) if np.any(g) else np.nan

        o7 = get_sw("O7to6", "O7to6_qual")
        c65 = get_sw("C6to5", "C6to5_qual")
        c64 = get_sw("C6to4", "C6to4_qual")
        feo = get_sw("FetoO", "FetoO_qual")
        qfe = get_sw("avqFe", "avqFe_qual")
        qo = get_sw("avqO", "avqO_qual")
        qc = get_sw("avqC", "avqC_qual")
        if np.isnan(o7) and np.isnan(c65) and np.isnan(feo):
            continue

        r_au, lat_deg, lon_deg = interp_ephem(t_mid, ephem)
        mhd = compute_window_mhd(B_rtn[i0:i1], V_rtn[i0:i1], Np[i0:i1], Tp[i0:i1], r_au, lat_deg)
        if mhd is None or mhd["n_1m"] < 60:
            continue

        ahe_sub = A_He[i0:i1]
        ahe_med = float(np.nanmedian(ahe_sub)) if np.any(np.isfinite(ahe_sub)) else np.nan
        icme_qfe = np.isfinite(qfe) and (qfe > 12.0)
        icme_o7 = np.isfinite(o7) and (o7 > 6.008 * np.exp(-0.00578 * mhd["vr"]))

        rows.append({
            "t_mid": t_mid,
            "utc": datetime.datetime.utcfromtimestamp(t_mid).strftime("%Y-%m-%dT%H:%M:%S"),
            "r_au": float(r_au),
            "sc_lat_deg": float(lat_deg),
            "sc_lon_deg": float(lon_deg),
            **mhd,
            "o7_o6": o7, "c6_c5": c65, "c6_c4": c64,
            "fe_o": feo, "fip_fe_o": feo / PHOT_FE_O if np.isfinite(feo) else np.nan,
            "q_fe": qfe, "q_o": qo, "q_c": qc, "a_he": ahe_med,
            "icme_flag": bool(icme_qfe or icme_o7),
        })

    df = pd.DataFrame(rows)
    df["pol_clean"] = (df["pol_parker"] == df["pol_br"]) & (np.abs(df["cos_theta_p"]) >= 0.3) & (df["bp_steadiness"] >= 0.6)

    def cls_ace(frame, vcut=500.0, sc_hi=0.6, sc_lo=0.4):
        is_fast = frame["vr"] >= vcut
        is_alf = (frame["sigma_c"] >= sc_hi) & (frame["c_vb"] >= sc_hi)
        is_nonalf = np.abs(frame["sigma_c"]) < sc_lo
        c = np.full(len(frame), "SW_int", dtype=object)
        c[is_fast] = "FSW"
        c[(~is_fast) & is_alf] = "SASW"
        c[(~is_fast) & is_nonalf] = "SSW"
        return c

    df["wind_class"] = cls_ace(df, vcut=500.0, sc_hi=0.6, sc_lo=0.4)
    df["wind_class_sc07"] = cls_ace(df, vcut=500.0, sc_hi=0.7, sc_lo=0.4)
    df["wind_class_v450"] = cls_ace(df, vcut=450.0, sc_hi=0.6, sc_lo=0.4)
    cat_csv = os.path.join(TMP_DIR, "ace2009_2hr_catalogue.csv")
    df.to_csv(cat_csv, index=False)
    print(f"ACE 2009 valid 2-hr bins: N={len(df)}, classes={df['wind_class'].value_counts().to_dict()}")

    # List 2009 GONG maps
    gong09 = []
    for fn in sorted(os.listdir(GONG09_DIR)):
        if fn.startswith("mrzqs_") and fn.endswith(".fits.gz"):
            d8 = fn[6:14]
            dt = datetime.datetime.strptime(d8, "%Y%m%d").replace(tzinfo=datetime.timezone.utc)
            gong09.append((dt.timestamp() + 43200.0, d8, os.path.join(GONG09_DIR, fn)))
    print(f"Found {len(gong09)} daily 2009 GONG maps")

    sign09 = run_ballistic_sign_test(df, gong09)
    shared_pm = build_shared_polar_masks(gong09, step=20)
    map_catalogue_ensemble(df, gong09, tag="ace2009", polar_masks=shared_pm)

    res09 = analyze_dataset(os.path.join(TMP_DIR, "ace2009_mapped_catalogue.csv"), tag="ace2009", max_gap_s=14400.0)
    res09["ballistic_sign_check"] = sign09
    out_json = os.path.join(SUB_DIR, "analysis_summary_ace2009.json")
    with open(out_json, "w") as f:
        json.dump(res09, f, indent=2)
    print(f"Saved {out_json} in {time.time()-t0:.1f}s total!")


if __name__ == "__main__":
    main()
