#!/usr/bin/env python3
"""
Unified Revision Audit Script for PC-007907:
  1. Amplitude-matched control tests (Review Point 1):
     Tests whether switchback-boundary (BD) pairs carry any excess non-collinear
     or total cylindrical third-order flux beyond increment amplitude |db| (and
     combined amplitude A = sqrt(|dv|^2 + |db|^2), and joint (|db|, theta_vB))
     at the same lag, using both QQ and ALL pairs as the amplitude-matched
     reference across 20/40/60 quantile bins, 40 log bins, and cubic-normalized
     (|db|^3-scaled) efficiency matching, with 1,000-resample paired interval-
     bootstrap 95% CIs across z_c in {0.15, 0.25, 0.50}.
     Also evaluates matched-|db| physical anatomy (|dv|/|db| and sin(dv, db))
     and amplitude- & angle-matched pointwise LET at headline lags (PSP E1 60s,
     Solar Orbiter 240s, Wind 600s).
  2. Per-class total Politano-Pouquet CI audit (Review Point 2):
     Reports total cylindrical rate eps_cyl, pair-weighted contribution
     f_pair * eps_cyl, collinear eps_res, and non-collinear eps_noncol & share
     with 1,000-resample interval-bootstrap 95% CIs for every class (QQ, BD,
     SS, ALL) across PSP E1, Solar Orbiter (ALL, 0.57 au, 0.33 au, Fast
     Alfvenic), and Wind 1 au.
  3. PSP E1 running-window correlation audit (Review Point 3):
     Checks non-overlapping 6h and overlapping running 6h/12h/24h windows on
     PSP E1 against Hernandez et al. (2021).
"""
import json
import os
import re
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timedelta
import numpy as np
import pandas as pd
import requests
from scipy.stats import spearmanr

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)

from psp_solo_analysis import load_psp_spc_day, load_solo_day, MU0, MP
from wind_analysis import load_wind_day, classify_interval

PSP_CACHE = ".tmp/PC-007907/psp_solo"
WIND_CACHE = ".tmp/PC-007907/wind"


def download_from_official_archives():
    """Download PSP E1, Solar Orbiter, and Wind (61-interval dates) from official mission archives."""
    os.makedirs(PSP_CACHE, exist_ok=True)
    os.makedirs(WIND_CACHE, exist_ok=True)
    sess = requests.Session()
    sess.headers.update({"User-Agent": "Mozilla/5.0 (Heliophysics Research)"})

    def fetch(url, dest, min_bytes=5000):
        if os.path.exists(dest) and os.path.getsize(dest) > min_bytes:
            return True
        for attempt in range(4):
            try:
                r = sess.get(url, timeout=90, stream=True)
                if r.status_code == 200:
                    tmp = dest + ".part"
                    sz = 0
                    with open(tmp, "wb") as f:
                        for chunk in r.iter_content(chunk_size=131072):
                            if chunk:
                                f.write(chunk)
                                sz += len(chunk)
                    if sz > min_bytes:
                        os.replace(tmp, dest)
                        return True
                    if os.path.exists(tmp):
                        os.remove(tmp)
            except Exception:
                time.sleep(1.5 * (attempt + 1))
        return False

    def list_cdfs(base_url):
        r = sess.get(base_url, timeout=30)
        r.raise_for_status()
        out = {}
        for fn, dt in sorted(re.findall(r'href="([^"]+_(\d{8})_v\d+\.cdf)"', r.text, flags=re.IGNORECASE)):
            out[dt] = base_url + fn
        return out

    tasks = []
    mag_map = list_cdfs("https://research.ssl.berkeley.edu/data/psp/data/sci/fields/l2/mag_RTN_4_Sa_per_Cyc/2018/11/")
    spc_map = list_cdfs("https://sweap.cfa.harvard.edu/pub/data/sci/sweap/spc/L3/2018/11/")
    for d in [f"201811{i:02d}" for i in range(1, 11)]:
        if d in mag_map:
            tasks.append((mag_map[d], os.path.join(PSP_CACHE, f"psp_mag_{d}.cdf")))
        if d in spc_map:
            tasks.append((spc_map[d], os.path.join(PSP_CACHE, f"psp_spc_{d}.cdf")))

    solo_dates = [f"202202{i:02d}" for i in [27, 28]] + [f"202203{i:02d}" for i in [1, 2, 3, 4]] + [f"202203{i:02d}" for i in range(23, 30)]
    for d in solo_dates:
        tasks.append((f"https://soar.esac.esa.int/soar-sl-tap/data?retrieval_type=LAST_PRODUCT&data_item_id=solo_L2_mag-rtn-normal_{d}&product_type=SCIENCE", os.path.join(PSP_CACHE, f"solo_mag_{d}.cdf")))
        tasks.append((f"https://soar.esac.esa.int/soar-sl-tap/data?retrieval_type=LAST_PRODUCT&data_item_id=solo_L2_swa-pas-grnd-mom_{d}&product_type=SCIENCE", os.path.join(PSP_CACHE, f"solo_pas_{d}.cdf")))

    df_w = pd.read_csv(os.path.join(SCRIPT_DIR, "wind_intervals_summary.csv"))
    wind_dates = sorted(df_w["date"].astype(str).unique())
    pm_maps = {}
    for yr in sorted({d[:4] for d in wind_dates}):
        pm_maps.update(list_cdfs(f"https://sprg.ssl.berkeley.edu/wind3dp/data/wi/3dp/pm/{yr}/"))
    for d in wind_dates:
        if d in pm_maps:
            tasks.append((pm_maps[d], os.path.join(WIND_CACHE, f"pm_{d}.cdf")))
        dt0 = datetime.strptime(d, "%Y%m%d")
        dt1 = dt0 + timedelta(days=1)
        tasks.append((
            f"https://amda.irap.omp.eu/service/hapi/data?id=wnd-mfi-high&parameters=wnd_bh&time.min={dt0.strftime('%Y-%m-%d')}T00:00:00Z&time.max={dt1.strftime('%Y-%m-%d')}T00:00:00Z",
            os.path.join(WIND_CACHE, f"mfi_{d}.csv"),
        ))

    with ThreadPoolExecutor(max_workers=2) as ex:
        results = list(ex.map(lambda a: fetch(a[0], a[1]), tasks))
    print(f"Downloaded/verified {sum(results)}/{len(tasks)} mission archive files.", flush=True)


def load_wind_day_flexible(date_str, dt_sec=10, shift_3dp_sec=0.0):
    """Load Wind MFI (CDF if cached, else AMDA HAPI 3s CSV) + 3DP PM CDF."""
    mfi_cdf = os.path.join(WIND_CACHE, f"mfi_{date_str}.cdf")
    if os.path.exists(mfi_cdf) and os.path.getsize(mfi_cdf) > 5000:
        return load_wind_day(date_str, dt_sec=dt_sec, shift_3dp_sec=shift_3dp_sec)

    mfi_csv = os.path.join(WIND_CACHE, f"mfi_{date_str}.csv")
    pm_cdf = os.path.join(WIND_CACHE, f"pm_{date_str}.cdf")
    if not (os.path.exists(mfi_csv) and os.path.exists(pm_cdf)):
        return None
    try:
        import cdflib
        dfb_raw = pd.read_csv(mfi_csv, header=None, names=["Time", "Bx", "By", "Bz"])
        t_b = pd.to_datetime(dfb_raw["Time"], utc=True).dt.tz_localize(None)
        B = dfb_raw[["Bx", "By", "Bz"]].astype(np.float64).values
        bad_b = (np.abs(B) > 500.0).any(axis=1) | ~np.isfinite(B).all(axis=1)
        B[bad_b] = np.nan

        cp = cdflib.CDF(pm_cdf)
        t_p = pd.to_datetime(cp.varget("TIME") + shift_3dp_sec, unit="s", utc=False)
        V = cp.varget("P_VELS").astype(np.float64)
        n = cp.varget("P_DENS").astype(np.float64)
        T = cp.varget("P_TEMP").astype(np.float64)
        valid = cp.varget("VALID")
        bad_p = (
            (valid != 1)
            | (np.abs(V) > 2500.0).any(axis=1)
            | (n <= 0.05)
            | (n > 200.0)
            | ~np.isfinite(V).all(axis=1)
            | ~np.isfinite(n)
        )
        V[bad_p] = np.nan
        n[bad_p] = np.nan
        T[bad_p | (T <= 0) | (T > 1e4)] = np.nan

        rule = f"{dt_sec}s"
        df_b = pd.DataFrame(B, index=pd.DatetimeIndex(t_b), columns=["Bx", "By", "Bz"]).resample(rule).mean()
        df_p = pd.DataFrame(
            {"Vx": V[:, 0], "Vy": V[:, 1], "Vz": V[:, 2], "n": n, "T_eV": T},
            index=pd.DatetimeIndex(t_p),
        ).resample(rule).mean()
        return df_b.join(df_p, how="inner")
    except Exception as e:
        print(f"Error loading Wind {date_str}: {e}", flush=True)
        return None


def extract_interval_pairs(B, V, n, Vrel_vec, z_arr, dt_sec, lags_sec):
    """Per-lag pair arrays matching psp_solo_analysis.py & wind_extra_diagnostics.py."""
    n0 = float(np.mean(n))
    conv = 1e-9 / np.sqrt(MU0 * MP * n0 * 1e6) / 1e3
    b = B * conv
    Vrel_mag = float(np.linalg.norm(Vrel_vec))

    per_lag = {}
    for tau in lags_sec:
        step = int(round(tau / dt_sec))
        if step <= 0 or step >= len(B) // 2:
            continue
        ell_vec = -Vrel_vec * tau
        ell_mag = Vrel_mag * tau

        dV = V[step:] - V[:-step]
        db = b[step:] - b[:-step]
        B_mid = 0.5 * (B[step:] + B[:-step])
        B_mid_mag = np.linalg.norm(B_mid, axis=1)
        vb = B_mid_mag > 1e-6
        if vb.mean() < 0.5:
            continue
        e_B = np.zeros_like(B_mid)
        e_B[vb] = B_mid[vb] / B_mid_mag[vb, None]

        l_par = e_B @ ell_vec
        lp_vec = ell_vec[None, :] - l_par[:, None] * e_B
        lp_mag = np.linalg.norm(lp_vec, axis=1)
        vlp = vb & (lp_mag > 1e-3 * ell_mag)
        if not np.any(vlp):
            continue

        e_lp = lp_vec[vlp] / lp_mag[vlp, None]
        e_Bv = e_B[vlp]
        dVv = dV[vlp]
        dbv = db[vlp]
        lpv = lp_mag[vlp]
        sin_th = np.clip(lpv / (ell_mag + 1e-30), 0.0, 1.0)
        th_vB = np.degrees(np.arcsin(sin_th))

        db2 = np.sum(dbv**2, axis=1)
        dv2 = np.sum(dVv**2, axis=1)
        dvdb = np.sum(dVv * dbv, axis=1)
        c_col = dvdb / (db2 + 1e-30)
        Y_res = (c_col * (dv2 - db2))[:, None] * dbv
        dv_orth = dVv - c_col[:, None] * dbv
        Y_noncol = (dv2 + db2)[:, None] * dv_orth
        Y_tot = Y_res + Y_noncol

        def proj_ce(vec):
            vp = vec - np.sum(vec * e_Bv, axis=1)[:, None] * e_Bv
            return np.sum(vp * e_lp, axis=1)

        Yt = proj_ce(Y_tot)
        Yr = proj_ce(Y_res)
        Yn = proj_ce(Y_noncol)

        db_mag = np.sqrt(db2)
        dv_mag = np.sqrt(dv2)
        A_mag = np.sqrt(dv2 + db2)
        dv_orth_mag = np.sqrt(np.sum(dv_orth**2, axis=1))
        sin_vb = dv_orth_mag / (dv_mag + 1e-30)

        per_lag[int(tau)] = dict(
            Yt=Yt.astype(np.float64),
            Yr=Yr.astype(np.float64),
            Yn=Yn.astype(np.float64),
            lp=lpv.astype(np.float64),
            sin_th=sin_th.astype(np.float64),
            th_vB=th_vB.astype(np.float64),
            db=db_mag.astype(np.float64),
            dv=dv_mag.astype(np.float64),
            A=A_mag.astype(np.float64),
            sin_vb=sin_vb.astype(np.float64),
            z1=z_arr[:-step][vlp].astype(np.float64),
            z2=z_arr[step:][vlp].astype(np.float64),
        )
    return per_lag


def collect_psp_e1():
    lags = [18, 30, 51, 90, 150, 270, 450, 600]
    intervals = []
    let_raw = []
    for d_str in [f"201811{d:02d}" for d in range(1, 11)]:
        df = load_psp_spc_day(d_str, dt_sec=3)
        if df is None:
            continue
        td = df.index[0].floor("D")
        for h0 in [0, 6, 12, 18]:
            sub = df.loc[(df.index >= td + pd.Timedelta(hours=h0)) & (df.index < td + pd.Timedelta(hours=h0 + 6))]
            cols = ["BR", "BT", "BN", "VR", "VT", "VN", "n"]
            if float(sub[cols].notna().all(axis=1).mean()) < 0.75:
                continue
            d = sub.interpolate(method="linear", limit=4).dropna(subset=cols)
            if len(d) < 0.75 * len(sub) or len(d) < 300:
                continue
            B = d[["BR", "BT", "BN"]].values
            V = d[["VR", "VT", "VN"]].values
            Vsc = d[["Vsc_R", "Vsc_T", "Vsc_N"]].fillna(0.0).values
            n = d["n"].values
            B_med = np.median(B, axis=0)
            B_bg = B_med / (np.linalg.norm(B_med) + 1e-12)
            Bmag = np.linalg.norm(B, axis=1)
            z_arr = 0.5 * (1.0 - np.clip((B @ B_bg) / (Bmag + 1e-12), -1.0, 1.0))
            Vrel_vec = np.mean(V, axis=0) - np.mean(Vsc, axis=0)
            per_lag = extract_interval_pairs(B, V, n, Vrel_vec, z_arr, 3, lags)
            if per_lag:
                intervals.append((f"E1_{d_str}_{h0:02d}h", per_lag))
                let_raw.append((f"E1_{d_str}_{h0:02d}h", B, V, n, Vrel_vec, z_arr))
    return lags, intervals, let_raw


def collect_solo():
    lags = [40, 80, 140, 240, 420, 720, 1200]
    dates = (
        [f"202202{d:02d}" for d in [27, 28]]
        + [f"202203{d:02d}" for d in [1, 2, 3, 4]]
        + [f"202203{d:02d}" for d in range(23, 30)]
    )
    df_meta = pd.read_csv(os.path.join(SCRIPT_DIR, "psp_solo_intervals_summary.csv"))
    meta_map = {row["id"]: row for _, row in df_meta[df_meta["mission"] == "SOLO_2022"].iterrows()}
    intervals = []
    subgroups = {"SOLO_0p33au": [], "SOLO_0p57au": [], "SOLO_FAST_ALF": []}
    let_raw = []
    for d_str in dates:
        df = load_solo_day(d_str, dt_sec=4)
        if df is None:
            continue
        td = df.index[0].floor("D")
        for h0 in [0, 6, 12, 18]:
            sub = df.loc[(df.index >= td + pd.Timedelta(hours=h0)) & (df.index < td + pd.Timedelta(hours=h0 + 6))]
            cols = ["BR", "BT", "BN", "VR", "VT", "VN", "n"]
            if float(sub[cols].notna().all(axis=1).mean()) < 0.75:
                continue
            d = sub.interpolate(method="linear", limit=4).dropna(subset=cols)
            if len(d) < 0.75 * len(sub) or len(d) < 300:
                continue
            B = d[["BR", "BT", "BN"]].values
            V = d[["VR", "VT", "VN"]].values
            Vsc = d[["Vsc_R", "Vsc_T", "Vsc_N"]].fillna(0.0).values
            n = d["n"].values
            B_med = np.median(B, axis=0)
            B_bg = B_med / (np.linalg.norm(B_med) + 1e-12)
            Bmag = np.linalg.norm(B, axis=1)
            z_arr = 0.5 * (1.0 - np.clip((B @ B_bg) / (Bmag + 1e-12), -1.0, 1.0))
            Vrel_vec = np.mean(V, axis=0) - np.mean(Vsc, axis=0)
            per_lag = extract_interval_pairs(B, V, n, Vrel_vec, z_arr, 4, lags)
            iid = f"SOLO_{d_str}_{h0:02d}h"
            if per_lag:
                intervals.append((iid, per_lag))
                if iid in meta_map:
                    row = meta_map[iid]
                    subgroups["SOLO_0p33au" if row["r_au"] < 0.45 else "SOLO_0p57au"].append((iid, per_lag))
                    if row["regime"] == "fast_Alfvenic":
                        subgroups["SOLO_FAST_ALF"].append((iid, per_lag))
                let_raw.append((iid, B, V, n, Vrel_vec, z_arr))
    return lags, intervals, subgroups, let_raw


def collect_wind():
    lags = [300, 480, 600, 900, 1200, 1800]
    df_w = pd.read_csv(os.path.join(SCRIPT_DIR, "wind_intervals_summary.csv"))
    day_cache = {}
    intervals = []
    let_raw = []
    for _, row in df_w.iterrows():
        d_str = str(int(row["date"]))
        h0 = int(row["h0"])
        if d_str not in day_cache:
            day_cache[d_str] = load_wind_day_flexible(d_str, dt_sec=10)
        dfd = day_cache[d_str]
        if dfd is None:
            continue
        t0 = dfd.index[0].floor("D") + pd.Timedelta(hours=h0)
        sub = dfd.loc[(dfd.index >= t0) & (dfd.index < t0 + pd.Timedelta(hours=8))]
        meta = classify_interval(sub, strict=False, skip_cuts=True)
        if meta is None:
            continue
        d = meta["df"]
        B = d[["Bx", "By", "Bz"]].values
        V = d[["Vx", "Vy", "Vz"]].values
        n = d["n"].values
        V0 = np.mean(V, axis=0)
        per_lag = extract_interval_pairs(B, V, n, V0, meta["z_arr"], 10, lags)
        if per_lag:
            intervals.append((row["id"], per_lag))
            let_raw.append((row["id"], B, V, n, V0, meta["z_arr"]))
    return lags, intervals, let_raw


def run_mission_audit(name, lags, intervals, zc=0.25, n_boot=1000, seed=42, full_sensitivity=True):
    """Per-class total + non-collinear CIs and comprehensive amplitude-matched controls."""
    N = len(intervals)
    L = len(lags)
    classes = ["QQ", "BD", "SS", "ALL"]

    # 1. Amplitude statistics
    amp_stats = {}
    per_lag_med_ratios = []
    for tau in lags:
        vals_db = {c: [] for c in ["QQ", "BD"]}
        for _, pl in intervals:
            if tau not in pl: continue
            d = pl[tau]
            s1, s2 = d["z1"] > zc, d["z2"] > zc
            vals_db["QQ"].append(d["db"][(~s1) & (~s2)])
            vals_db["BD"].append(d["db"][s1 ^ s2])
        mq = float(np.median(np.concatenate(vals_db["QQ"])))
        mb = float(np.median(np.concatenate(vals_db["BD"])))
        per_lag_med_ratios.append(mb / max(mq, 1e-30))

    pooled = {c: {"db": [], "dv": [], "A": [], "sin_vb": []} for c in classes}
    for _, pl in intervals:
        for tau in lags:
            if tau not in pl: continue
            d = pl[tau]
            s1, s2 = d["z1"] > zc, d["z2"] > zc
            for c, m in [("QQ", (~s1) & (~s2)), ("BD", s1 ^ s2), ("SS", s1 & s2), ("ALL", np.ones_like(s1, dtype=bool))]:
                if np.any(m):
                    for k in pooled[c]:
                        pooled[c][k].append(d[k][m])
    for c in classes:
        a_db = np.concatenate(pooled[c]["db"])
        a_dv = np.concatenate(pooled[c]["dv"])
        a_A = np.concatenate(pooled[c]["A"])
        a_sv = np.concatenate(pooled[c]["sin_vb"])
        amp_stats[c] = dict(
            n_pairs=int(len(a_db)),
            db_median=float(np.median(a_db)),
            db_mean=float(np.mean(a_db)),
            db_q25=float(np.percentile(a_db, 25)),
            db_q75=float(np.percentile(a_db, 75)),
            dv_median=float(np.median(a_dv)),
            A_median=float(np.median(a_A)),
            sin_vb_median=float(np.median(a_sv)),
            sin_vb_mean=float(np.mean(a_sv)),
        )
    amp_stats["BD_over_QQ_median_db_pooled"] = float(amp_stats["BD"]["db_median"] / amp_stats["QQ"]["db_median"])
    amp_stats["BD_over_QQ_median_db_mean_over_lags"] = float(np.mean(per_lag_med_ratios))
    amp_stats["SS_over_QQ_median_db_pooled"] = float(amp_stats["SS"]["db_median"] / amp_stats["QQ"]["db_median"])

    # 2. Binned amplitude-matching engine (supports lp-rate AND |db|^3-scaled cubic matching!)
    th_edges = np.array([0.0, 25.0, 45.0, 65.0, 90.1])
    n_th = len(th_edges) - 1

    def eval_scheme(var_key="db", n_ab=40, spacing="quantile_all", joint_th=False, min_ref=5, keep_base=False):
        total_bins = n_ab * n_th if joint_th else n_ab
        edges_per_lag = []
        for tau in lags:
            arr = np.concatenate([pl[tau][var_key] for _, pl in intervals if tau in pl])
            if spacing == "quantile_all":
                ed = np.percentile(arr, np.linspace(0.0, 100.0, n_ab + 1))
            elif spacing == "log":
                lo = max(float(np.percentile(arr, 0.5)), 1e-6)
                hi = float(np.percentile(arr, 99.9))
                ed = np.geomspace(lo, hi, n_ab + 1)
            ed[0], ed[-1] = -1.0, np.inf
            edges_per_lag.append(ed)

        S_Yt = np.zeros((N, L, 4, total_bins))
        S_Yr = np.zeros((N, L, 4, total_bins))
        S_Yn = np.zeros((N, L, 4, total_bins))
        S_lp = np.zeros((N, L, 4, total_bins))
        S_cnt = np.zeros((N, L, 4, total_bins))
        S_v3 = np.zeros((N, L, 4, total_bins))  # |db|^3 or A^3 for cubic-scaled matching
        S_dv = np.zeros((N, L, 4, total_bins))
        S_db = np.zeros((N, L, 4, total_bins))
        S_sv = np.zeros((N, L, 4, total_bins))

        for i, (_, pl) in enumerate(intervals):
            for li, tau in enumerate(lags):
                if tau not in pl: continue
                d = pl[tau]
                ab_idx = np.clip(np.searchsorted(edges_per_lag[li], d[var_key], side="right") - 1, 0, n_ab - 1)
                bidx = ab_idx * n_th + np.clip(np.digitize(d["th_vB"], th_edges) - 1, 0, n_th - 1) if joint_th else ab_idx
                s1, s2 = d["z1"] > zc, d["z2"] > zc
                v3 = d[var_key] ** 3
                for ci, m in enumerate([(~s1) & (~s2), s1 ^ s2, s1 & s2, np.ones_like(s1, dtype=bool)]):
                    if not np.any(m): continue
                    bm = bidx[m]
                    S_Yt[i, li, ci] = np.bincount(bm, weights=d["Yt"][m], minlength=total_bins)
                    S_Yr[i, li, ci] = np.bincount(bm, weights=d["Yr"][m], minlength=total_bins)
                    S_Yn[i, li, ci] = np.bincount(bm, weights=d["Yn"][m], minlength=total_bins)
                    S_lp[i, li, ci] = np.bincount(bm, weights=d["lp"][m], minlength=total_bins)
                    S_cnt[i, li, ci] = np.bincount(bm, minlength=total_bins)
                    S_v3[i, li, ci] = np.bincount(bm, weights=v3[m], minlength=total_bins)
                    if keep_base:
                        S_dv[i, li, ci] = np.bincount(bm, weights=d["dv"][m], minlength=total_bins)
                        S_db[i, li, ci] = np.bincount(bm, weights=d["db"][m], minlength=total_bins)
                        S_sv[i, li, ci] = np.bincount(bm, weights=d["sin_vb"][m], minlength=total_bins)

        def eval_w(w_int):
            w = w_int[:, None, None, None]
            Yt = np.sum(w * S_Yt, axis=0)
            Yr = np.sum(w * S_Yr, axis=0)
            Yn = np.sum(w * S_Yn, axis=0)
            lp = np.sum(w * S_lp, axis=0)
            cnt = np.sum(w * S_cnt, axis=0)
            v3 = np.sum(w * S_v3, axis=0)

            Yt_t = np.sum(Yt, axis=2)
            Yr_t = np.sum(Yr, axis=2)
            Yn_t = np.sum(Yn, axis=2)
            lp_t = np.sum(lp, axis=2)
            cnt_t = np.sum(cnt, axis=2)

            f_pair = np.mean(cnt_t / np.maximum(cnt_t[:, 3:4], 1.0), axis=0)
            f_lp = np.mean(lp_t / np.maximum(lp_t[:, 3:4], 1e-30), axis=0)
            eps_cyl = np.nanmean(np.where((lp_t > 0) & (cnt_t >= 10), -0.5 * Yt_t / np.maximum(lp_t, 1e-30) * 1e6, np.nan), axis=0)
            eps_res = np.nanmean(np.where((lp_t > 0) & (cnt_t >= 10), -0.5 * Yr_t / np.maximum(lp_t, 1e-30) * 1e6, np.nan), axis=0)
            eps_nc = np.nanmean(np.where((lp_t > 0) & (cnt_t >= 10), -0.5 * Yn_t / np.maximum(lp_t, 1e-30) * 1e6, np.nan), axis=0)

            pw_c_cyl = f_pair[:3] * eps_cyl[:3]
            pw_c_res = f_pair[:3] * eps_res[:3]
            pw_c_nc = f_pair[:3] * eps_nc[:3]
            pw_tot_cyl = float(np.sum(pw_c_cyl))
            pw_tot_nc = float(np.sum(pw_c_nc))
            pw_sh_cyl = pw_c_cyl / pw_tot_cyl if abs(pw_tot_cyl) > 1e-12 else np.full(3, np.nan)
            pw_sh_nc = pw_c_nc / pw_tot_nc if abs(pw_tot_nc) > 1e-12 else np.full(3, np.nan)

            preds = {}
            for rname, rci in [("QQ", 0), ("ALL", 3)]:
                ok = (cnt[:, rci, :] >= min_ref) & (lp[:, rci, :] > 0) & (v3[:, rci, :] > 0)
                r_lp = np.where(ok, Yn[:, rci, :] / np.maximum(lp[:, rci, :], 1e-30), 0.0)
                r_v3 = np.where(ok, Yn[:, rci, :] / np.maximum(v3[:, rci, :], 1e-30), 0.0)
                r_tot_lp = np.where(ok, Yt[:, rci, :] / np.maximum(lp[:, rci, :], 1e-30), 0.0)

                ok_bd = ok & (cnt[:, 1, :] > 0)
                wb = np.where(ok_bd, cnt[:, 1, :], 0.0)
                v3_bd_m = np.where(ok_bd, v3[:, 1, :] / np.maximum(cnt[:, 1, :], 1.0), 0.0)
                v3_r_m = np.where(ok_bd, v3[:, rci, :] / np.maximum(cnt[:, rci, :], 1.0), 0.0)
                wb_v3_ratio = float(np.sum(wb * v3_bd_m) / np.maximum(np.sum(wb * v3_r_m), 1e-30))

                pred_lp = np.zeros(3)
                pred_v3 = np.zeros(3)
                pred_tot = np.zeros(3)
                obs_sup = np.zeros(3)
                obs_tot_sup = np.zeros(3)
                cov_pair = np.zeros(3)

                for ci in range(3):
                    lp_s = np.sum(np.where(ok, lp[:, ci, :], 0.0), axis=1)
                    cnt_s = np.sum(np.where(ok, cnt[:, ci, :], 0.0), axis=1)
                    cov_pair[ci] = float(np.mean(cnt_s / np.maximum(cnt_t[:, ci], 1.0)))
                    ok_l = lp_s > 0
                    pred_lp[ci] = float(np.nanmean(np.where(ok_l, -0.5 * np.sum(np.where(ok, r_lp * lp[:, ci, :], 0.0), axis=1) / np.maximum(lp_s, 1e-30) * 1e6, np.nan)))
                    pred_v3[ci] = float(np.nanmean(np.where(ok_l, -0.5 * np.sum(np.where(ok, r_v3 * v3[:, ci, :], 0.0), axis=1) / np.maximum(lp_s, 1e-30) * 1e6, np.nan)))
                    pred_tot[ci] = float(np.nanmean(np.where(ok_l, -0.5 * np.sum(np.where(ok, r_tot_lp * lp[:, ci, :], 0.0), axis=1) / np.maximum(lp_s, 1e-30) * 1e6, np.nan)))
                    obs_sup[ci] = float(np.nanmean(np.where(ok_l, -0.5 * np.sum(np.where(ok, Yn[:, ci, :], 0.0), axis=1) / np.maximum(lp_s, 1e-30) * 1e6, np.nan)))
                    obs_tot_sup[ci] = float(np.nanmean(np.where(ok_l, -0.5 * np.sum(np.where(ok, Yt[:, ci, :], 0.0), axis=1) / np.maximum(lp_s, 1e-30) * 1e6, np.nan)))

                sh_obsden_lp = float(f_pair[1] * pred_lp[1] / pw_tot_nc) if abs(pw_tot_nc) > 1e-12 else np.nan
                sh_obsden_v3 = float(f_pair[1] * pred_v3[1] / pw_tot_nc) if abs(pw_tot_nc) > 1e-12 else np.nan
                den_allp_lp = float(np.sum(f_pair[:3] * pred_lp))
                den_allp_v3 = float(np.sum(f_pair[:3] * pred_v3))
                sh_allp_lp = float(f_pair[1] * pred_lp[1] / den_allp_lp) if abs(den_allp_lp) > 1e-12 else np.nan
                sh_allp_v3 = float(f_pair[1] * pred_v3[1] / den_allp_v3) if abs(den_allp_v3) > 1e-12 else np.nan
                den_repl_lp = float(f_pair[0] * eps_nc[0] + f_pair[1] * pred_lp[1] + f_pair[2] * eps_nc[2])
                sh_repl_lp = float(f_pair[1] * pred_lp[1] / den_repl_lp) if abs(den_repl_lp) > 1e-12 else np.nan

                preds[rname] = dict(
                    bd_coverage_pair=cov_pair[1],
                    within_bin_v3_ratio=wb_v3_ratio,
                    bd_eps_nc_obs_supp=float(obs_sup[1]),
                    bd_eps_nc_pred_lp=float(pred_lp[1]),
                    bd_eps_nc_pred_v3=float(pred_v3[1]),
                    bd_eps_nc_excess_lp=float(obs_sup[1] - pred_lp[1]),
                    bd_eps_nc_excess_v3=float(obs_sup[1] - pred_v3[1]),
                    bd_share_obs=float(pw_sh_nc[1]),
                    bd_share_pred_obsden_lp=sh_obsden_lp,
                    bd_share_pred_obsden_v3=sh_obsden_v3,
                    bd_share_pred_allp_lp=sh_allp_lp,
                    bd_share_pred_allp_v3=sh_allp_v3,
                    bd_share_pred_repl_lp=sh_repl_lp,
                    bd_share_excess_obsden_lp=float(pw_sh_nc[1] - sh_obsden_lp),
                    bd_share_excess_obsden_v3=float(pw_sh_nc[1] - sh_obsden_v3),
                    bd_share_excess_allp_lp=float(pw_sh_nc[1] - sh_allp_lp),
                    bd_share_excess_allp_v3=float(pw_sh_nc[1] - sh_allp_v3),
                    bd_eps_tot_obs_supp=float(obs_tot_sup[1]),
                    bd_eps_tot_pred_lp=float(pred_tot[1]),
                    bd_eps_tot_excess_lp=float(obs_tot_sup[1] - pred_tot[1]),
                )

            anatomy = {}
            if keep_base:
                valid_q = (cnt[:, 0, :] >= min_ref) & (cnt[:, 1, :] > 0)
                w_bd = np.where(valid_q, cnt[:, 1, :], 0.0)
                w_norm = w_bd / np.maximum(np.sum(w_bd, axis=1, keepdims=True), 1.0)
                dv_s = np.sum(w * S_dv, axis=0)
                db_s = np.sum(w * S_db, axis=0)
                sv_s = np.sum(w * S_sv, axis=0)
                dv_db_qq = np.where(valid_q, dv_s[:, 0, :] / np.maximum(db_s[:, 0, :], 1e-30), 0.0)
                dv_db_bd = np.where(valid_q, dv_s[:, 1, :] / np.maximum(db_s[:, 1, :], 1e-30), 0.0)
                sv_qq = np.where(valid_q, sv_s[:, 0, :] / np.maximum(cnt[:, 0, :], 1.0), 0.0)
                sv_bd = np.where(valid_q, sv_s[:, 1, :] / np.maximum(cnt[:, 1, :], 1.0), 0.0)
                anatomy = dict(
                    matched_dv_over_db_QQ=float(np.mean(np.sum(w_norm * dv_db_qq, axis=1))),
                    matched_dv_over_db_BD=float(np.mean(np.sum(w_norm * dv_db_bd, axis=1))),
                    diff_dv_over_db=float(np.mean(np.sum(w_norm * (dv_db_bd - dv_db_qq), axis=1))),
                    matched_sin_vb_QQ=float(np.mean(np.sum(w_norm * sv_qq, axis=1))),
                    matched_sin_vb_BD=float(np.mean(np.sum(w_norm * sv_bd, axis=1))),
                    diff_sin_vb=float(np.mean(np.sum(w_norm * (sv_bd - sv_qq), axis=1))),
                )

            return dict(
                f_pair={c: float(f_pair[ci]) for ci, c in enumerate(classes)},
                f_lp={c: float(f_lp[ci]) for ci, c in enumerate(classes)},
                eps_cyl={c: float(eps_cyl[ci]) for ci, c in enumerate(classes)},
                eps_res={c: float(eps_res[ci]) for ci, c in enumerate(classes)},
                eps_nc={c: float(eps_nc[ci]) for ci, c in enumerate(classes)},
                pw_contrib_cyl={c: float(pw_c_cyl[ci]) for ci, c in enumerate(["QQ", "BD", "SS"])},
                pw_contrib_res={c: float(pw_c_res[ci]) for ci, c in enumerate(["QQ", "BD", "SS"])},
                pw_contrib_nc={c: float(pw_c_nc[ci]) for ci, c in enumerate(["QQ", "BD", "SS"])},
                pw_tot_cyl=pw_tot_cyl,
                pw_tot_nc=pw_tot_nc,
                pw_share_cyl={c: float(pw_sh_cyl[ci]) for ci, c in enumerate(["QQ", "BD", "SS"])},
                pw_share_nc={c: float(pw_sh_nc[ci]) for ci, c in enumerate(["QQ", "BD", "SS"])},
                preds=preds,
                anatomy=anatomy,
            )

        pt = evaluate_pt = eval_w(np.ones(N, dtype=np.float64))
        rng = np.random.default_rng(seed)
        boot_base = {c: {k: [] for k in ["eps_cyl", "eps_res", "eps_nc"]} for c in classes} if keep_base else None
        boot_pw = {c: {k: [] for k in ["pw_contrib_cyl", "pw_contrib_res", "pw_contrib_nc", "pw_share_cyl", "pw_share_nc"]} for c in ["QQ", "BD", "SS"]} if keep_base else None
        boot_pred = {r: {k: [] for k in pt["preds"][r]} for r in ["QQ", "ALL"]}
        boot_anat = {k: [] for k in pt["anatomy"]} if keep_base else None

        for _ in range(n_boot):
            idx = rng.integers(0, N, size=N)
            br = eval_w(np.bincount(idx, minlength=N).astype(np.float64))
            if keep_base:
                for c in classes:
                    for k in boot_base[c]:
                        boot_base[c][k].append(br[k][c])
                for c in ["QQ", "BD", "SS"]:
                    for k in boot_pw[c]:
                        boot_pw[c][k].append(br[k][c])
                for k in boot_anat:
                    boot_anat[k].append(br["anatomy"][k])
            for r in ["QQ", "ALL"]:
                for k, v in br["preds"][r].items():
                    boot_pred[r][k].append(v)

        def ci(arr):
            a = np.asarray(arr, dtype=float)
            a = a[np.isfinite(a)]
            return [float(np.percentile(a, 2.5)), float(np.percentile(a, 97.5))] if len(a) >= 20 else [None, None]

        pred_out = {
            r: {
                k: {
                    "point": pt["preds"][r][k],
                    "ci95": ci(v),
                    "p_gt_0": float(np.mean(np.asarray(v)[np.isfinite(v)] > 0)) if np.isfinite(v).any() else None,
                }
                for k, v in boot_pred[r].items()
            }
            for r in ["QQ", "ALL"]
        }
        if not keep_base:
            return pred_out
        return dict(
            point=pt,
            ci95_base={c: {k: ci(v) for k, v in boot_base[c].items()} for c in classes},
            ci95_pw={c: {k: ci(v) for k, v in boot_pw[c].items()} for c in ["QQ", "BD", "SS"]},
            pred_with_ci=pred_out,
            anatomy_with_ci={k: {"point": pt["anatomy"][k], "ci95": ci(v)} for k, v in boot_anat.items()},
        )

    out = dict(
        mission=name,
        n_intervals=N,
        lags_sec=lags,
        zc=zc,
        amplitude_stats=amp_stats,
        db_40q=eval_scheme("db", 40, "quantile_all", False, keep_base=True),
    )
    if full_sensitivity:
        out["db_20q"] = eval_scheme("db", 20, "quantile_all", False)
        out["db_60q"] = eval_scheme("db", 60, "quantile_all", False)
        out["db_40log"] = eval_scheme("db", 40, "log", False)
        out["A_40q"] = eval_scheme("A", 40, "quantile_all", False)
        out["db_40q_x_4th"] = eval_scheme("db", 40, "quantile_all", True)
        out["db_40log_x_4th"] = eval_scheme("db", 40, "log", True)
    return out


def audit_let_amplitude_matched(name, dt_sec, tau_sec, raw_list, zc=0.25, n_boot=1000, seed=42):
    """Amplitude- and joint (|db|, theta_vB)-matched pointwise LET audit at headline tau_sec."""
    all_let, all_db, per_int = [], [], []
    for _, B, V, n, Vrel, z_arr in raw_list:
        pl = extract_interval_pairs(B, V, n, Vrel, z_arr, dt_sec, [tau_sec])
        if tau_sec not in pl: continue
        d = pl[tau_sec]
        m0 = d["sin_th"] > 0.05
        if not np.any(m0): continue
        let_nc = -0.5 * d["Yn"][m0] / (d["lp"][m0] + 1e-30) * 1e6
        all_let.append(let_nc)
        all_db.append(d["db"][m0])
        per_int.append((let_nc, d["db"][m0], d["th_vB"][m0], d["z1"][m0] > zc, d["z2"][m0] > zc))
    sig_nc = float(np.std(np.concatenate(all_let)))
    db_all = np.concatenate(all_db)
    th_edges = np.array([0.0, 25.0, 45.0, 65.0, 90.1])
    Ni = len(per_int)

    out = {"tau_sec": tau_sec, "n_intervals": Ni, "sigma_global_noncol": sig_nc, "modes": {}}
    for mode, n_ab, spc, jth in [
        ("40q_db", 40, "q", False),
        ("40log_db", 40, "log", False),
        ("20log_db_x_4th", 20, "log", True),
    ]:
        if spc == "q":
            ed = np.percentile(db_all, np.linspace(0, 100, n_ab + 1))
        else:
            ed = np.geomspace(max(np.percentile(db_all, 0.5), 1e-6), np.percentile(db_all, 99.9), n_ab + 1)
        ed[0], ed[-1] = -1.0, np.inf
        tb = n_ab * 4 if jth else n_ab
        Lc, La, Le, Ls = np.zeros((Ni, 2, tb)), np.zeros((Ni, 2, tb)), np.zeros((Ni, 2, tb)), np.zeros((Ni, 2, tb))
        for i, (let_nc, dbm, thm, s1, s2) in enumerate(per_int):
            ab = np.clip(np.searchsorted(ed, dbm, side="right") - 1, 0, n_ab - 1)
            bidx = ab * 4 + np.clip(np.digitize(thm, th_edges) - 1, 0, 3) if jth else ab
            for ci, m in enumerate([(~s1) & (~s2), s1 ^ s2]):
                if not np.any(m): continue
                bm = bidx[m]
                Lc[i, ci] = np.bincount(bm, minlength=tb)
                La[i, ci] = np.bincount(bm, weights=np.abs(let_nc[m]), minlength=tb)
                Le[i, ci] = np.bincount(bm, weights=(np.abs(let_nc[m]) > 3.0 * sig_nc).astype(float), minlength=tb)
                Ls[i, ci] = np.bincount(bm, weights=let_nc[m], minlength=tb)

        def ev(w_int):
            w = w_int[:, None, None]
            c, a, e, s = np.sum(w * Lc, 0), np.sum(w * La, 0), np.sum(w * Le, 0), np.sum(w * Ls, 0)
            raw_abs = (np.sum(a[1]) / max(np.sum(c[1]), 1.0)) / max(np.sum(a[0]) / max(np.sum(c[0]), 1.0), 1e-30)
            raw_ext = (np.sum(e[1]) / max(np.sum(c[1]), 1.0)) / max(np.sum(e[0]) / max(np.sum(c[0]), 1.0), 1e-30)
            ok = (c[0] >= 5) & (c[1] > 0)
            wb = np.where(ok, c[1], 0.0)
            ws = max(float(np.sum(wb)), 1.0)
            pa = float(np.sum(wb * np.where(ok, a[0] / np.maximum(c[0], 1.0), 0.0)) / ws)
            oa = float(np.sum(np.where(ok, a[1], 0.0)) / ws)
            pe = float(np.sum(wb * np.where(ok, e[0] / np.maximum(c[0], 1.0), 0.0)) / ws)
            oe = float(np.sum(np.where(ok, e[1], 0.0)) / ws)
            ps = float(np.sum(wb * np.where(ok, s[0] / np.maximum(c[0], 1.0), 0.0)) / ws)
            os_ = float(np.sum(np.where(ok, s[1], 0.0)) / ws)
            return dict(
                cov=float(np.sum(wb) / max(np.sum(c[1]), 1.0)),
                raw_abs_ratio=float(raw_abs),
                raw_ext_ratio=float(raw_ext),
                matched_abs_ratio=float(oa / max(pa, 1e-30)),
                matched_ext_ratio=float(oe / max(pe, 1e-30)),
                matched_sgn_obs=float(os_),
                matched_sgn_pred_QQ=float(ps),
                matched_sgn_diff=float(os_ - ps),
            )

        pt = ev(np.ones(Ni))
        rng = np.random.default_rng(seed)
        bs = {k: [] for k in pt}
        for _ in range(n_boot):
            idx = rng.integers(0, Ni, size=Ni)
            r = ev(np.bincount(idx, minlength=Ni).astype(float))
            for k, v in r.items():
                bs[k].append(v)
        out["modes"][mode] = {
            k: {"point": pt[k], "ci95": [float(np.percentile(bs[k], 2.5)), float(np.percentile(bs[k], 97.5))]}
            for k in pt
        }
    return out


def audit_hernandez_running_e1():
    """Audit PSP E1 running windows against Hernandez et al. (2021)."""
    dfs = [load_psp_spc_day(f"201811{d:02d}", dt_sec=3) for d in range(1, 11)]
    full = pd.concat([x for x in dfs if x is not None]).sort_index()
    lags = [18, 30, 51, 90, 150, 270, 450, 600]
    t_start, t_end = full.index[0].floor("h"), full.index[-1]
    res = {}
    for dur_h, step_h in [(6, 6), (6, 1), (12, 2), (24, 3)]:
        rows = []
        t0 = t_start
        while t0 + pd.Timedelta(hours=dur_h) <= t_end:
            sub = full.loc[(full.index >= t0) & (full.index < t0 + pd.Timedelta(hours=dur_h))]
            t0 += pd.Timedelta(hours=step_h)
            cols = ["BR", "BT", "BN", "VR", "VT", "VN", "n"]
            if len(sub) < 0.75 * dur_h * 1200 or float(sub[cols].notna().all(axis=1).mean()) < 0.75:
                continue
            d = sub.interpolate(limit=4).dropna(subset=cols)
            if len(d) < 300: continue
            B = d[["BR", "BT", "BN"]].values
            V = d[["VR", "VT", "VN"]].values
            Vsc = d[["Vsc_R", "Vsc_T", "Vsc_N"]].fillna(0.0).values
            n = d["n"].values
            n0 = float(np.mean(n))
            conv = 1e-9 / np.sqrt(MU0 * MP * n0 * 1e6) / 1e3
            b = B * conv
            Vrel = np.mean(V - Vsc, axis=0)
            Vrel_mag = float(np.linalg.norm(Vrel))
            l_hat = -Vrel / Vrel_mag
            Bmag = np.linalg.norm(B, axis=1)
            sgn_r = 1.0 if np.median(B[:, 0]) > 0 else -1.0
            z_rad = float(np.mean(0.5 * (1.0 - np.clip(sgn_r * B[:, 0] / (Bmag + 1e-12), -1, 1))))
            B_med = np.median(B, axis=0); B_med /= np.linalg.norm(B_med) + 1e-12
            z_med = float(np.mean(0.5 * (1.0 - np.clip((B @ B_med) / (Bmag + 1e-12), -1, 1))))
            sin2 = float(np.mean(1.0 - np.clip((B @ (-l_hat)) / (Bmag + 1e-12), -1, 1)**2))
            ells, YLs, eps_is = [], [], []
            for tau in lags:
                st = int(round(tau / 3))
                dV, db = V[st:] - V[:-st], b[st:] - b[:-st]
                Yt = (np.sum(dV**2, axis=1) + np.sum(db**2, axis=1))[:, None] * dV - 2.0 * np.sum(dV * db, axis=1)[:, None] * db
                YL = float(np.mean(Yt @ l_hat))
                ell = Vrel_mag * tau
                ells.append(ell); YLs.append(YL); eps_is.append(-0.75 * YL / ell * 1e6)
            ells, YLs = np.array(ells), np.array(YLs)
            eps_fit = float(-0.75 * np.sum(ells * YLs) / np.sum(ells**2) * 1e6)
            eps_mean = float(np.mean(eps_is))
            rows.append(dict(z_med=z_med, z_rad=z_rad, sin2=sin2, eps_mean=eps_mean, eps_fit=eps_fit,
                             eps_fit_corr=eps_fit / (1.5 * sin2)))
        dfr = pd.DataFrame(rows)
        pm, pf = dfr["eps_mean"] > 0, dfr["eps_fit"] > 0
        res[f"dur{dur_h}h_step{step_h}h"] = dict(
            n=int(len(dfr)), n_pos_mean=int(pm.sum()), n_pos_fit=int(pf.sum()),
            spearman_zrad_sin2=[float(x) for x in spearmanr(dfr["z_rad"], dfr["sin2"])],
            spearman_pos_mean_vs_zmed=[float(x) for x in spearmanr(dfr.loc[pm, "z_med"], dfr.loc[pm, "eps_mean"])],
            spearman_abs_mean_vs_zmed=[float(x) for x in spearmanr(dfr["z_med"], np.abs(dfr["eps_mean"]))],
            spearman_pos_fit_vs_zrad=[float(x) for x in spearmanr(dfr.loc[pf, "z_rad"], dfr.loc[pf, "eps_fit"])],
            spearman_abs_fit_vs_zrad=[float(x) for x in spearmanr(dfr["z_rad"], np.abs(dfr["eps_fit"]))],
            spearman_pos_fit_corr_vs_zrad=[float(x) for x in spearmanr(dfr.loc[pf, "z_rad"], dfr.loc[pf, "eps_fit_corr"])],
        )
    return res


def main():
    t0 = time.time()
    if "--download" in sys.argv:
        download_from_official_archives()
    out = {"missions": {}, "solo_subgroups": {}, "let_amplitude_matched": {}, "hernandez_e1_running_windows": {}}

    lags_e1, ints_e1, let_e1 = collect_psp_e1()
    lags_so, ints_so, sub_so, let_so = collect_solo()
    lags_wi, ints_wi, let_wi = collect_wind()
    print(f"Loaded PSP E1 ({len(ints_e1)}), SolO ({len(ints_so)}), Wind ({len(ints_wi)}) in {time.time()-t0:.1f}s", flush=True)

    for mname, lags, ints in [("PSP_E1", lags_e1, ints_e1), ("SOLO", lags_so, ints_so), ("WIND", lags_wi, ints_wi)]:
        out["missions"][mname] = {
            f"zc_{zc:.2f}": run_mission_audit(mname, lags, ints, zc=zc, n_boot=1000, seed=42, full_sensitivity=(zc == 0.25))
            for zc in [0.15, 0.25, 0.50]
        }

    for sg_name, sg_ints in sub_so.items():
        out["solo_subgroups"][sg_name] = run_mission_audit(sg_name, lags_so, sg_ints, zc=0.25, n_boot=1000, seed=42, full_sensitivity=False)

    out["let_amplitude_matched"]["PSP_E1_tau60s"] = audit_let_amplitude_matched("PSP_E1", 3, 60, let_e1)
    out["let_amplitude_matched"]["SOLO_tau240s"] = audit_let_amplitude_matched("SOLO", 4, 240, let_so)
    out["let_amplitude_matched"]["WIND_tau600s"] = audit_let_amplitude_matched("WIND", 10, 600, let_wi)

    out["hernandez_e1_running_windows"] = audit_hernandez_running_e1()

    out_path = os.path.join(SCRIPT_DIR, "amplitude_control_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {out_path} in {time.time()-t0:.1f}s", flush=True)

    print("\n=== LET AMPLITUDE + ANGLE MATCHED SUMMARY ===")
    for k, v in out["let_amplitude_matched"].items():
        print(f"  {k} (N={v['n_intervals']}):")
        for mode, mv in v["modes"].items():
            print(f"    {mode:14s} cov={mv['cov']['point']*100:5.1f}% | "
                  f"raw |LET|={mv['raw_abs_ratio']['point']:.2f}x -> matched={mv['matched_abs_ratio']['point']:.2f}x {np.round(mv['matched_abs_ratio']['ci95'],2).tolist()} | "
                  f"raw >3s={mv['raw_ext_ratio']['point']:.2f}x -> matched={mv['matched_ext_ratio']['point']:.2f}x {np.round(mv['matched_ext_ratio']['ci95'],2).tolist()} | "
                  f"sgn_diff={mv['matched_sgn_diff']['point']:+.0f} {np.round(mv['matched_sgn_diff']['ci95'],0).tolist()}")

    print("\n=== SOLO SUBGROUPS (zc=0.25, per-class total & non-collinear CIs) ===")
    for sg_name, sg in out["solo_subgroups"].items():
        pt = sg["db_40q"]["point"]
        cib = sg["db_40q"]["ci95_base"]
        cip = sg["db_40q"]["ci95_pw"]
        print(f"  {sg_name} (N={sg['n_intervals']}):")
        for c in ["QQ", "BD", "SS", "ALL"]:
            print(f"    {c:3s} f={pt['f_pair'][c]:.3f} | cyl={pt['eps_cyl'][c]:+8.0f} {np.round(cib[c]['eps_cyl'],0).tolist()} | "
                  f"res={pt['eps_res'][c]:+8.0f} {np.round(cib[c]['eps_res'],0).tolist()} | "
                  f"nc={pt['eps_nc'][c]:+8.0f} {np.round(cib[c]['eps_nc'],0).tolist()}"
                  + (f" | nc_sh={pt['pw_share_nc'][c]*100:+5.1f}% {np.round(np.array(cip[c]['pw_share_nc'])*100,1).tolist()}" if c != "ALL" else ""))


if __name__ == "__main__":
    main()
