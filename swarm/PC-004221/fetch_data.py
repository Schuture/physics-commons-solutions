#!/usr/bin/env python3
"""
Download and preprocess Solar Orbiter (SWA-HIS 10-min, SWA-PAS -> 1-min, MAG 1-min),
ACE 1 AU (SWICS sw2_h3 2-hr, MFI -> 1-min, SWEPAM -> 1-min), and daily NISP GONG
mrzqs synoptic magnetograms across 2022-01-01 to 2023-04-27.

All raw/intermediate caches are kept in .tmp/PC-004221/.
Runs single-core (OMP_NUM_THREADS=1) with lightweight I/O retry logic and IPv4 forcing.
"""
import concurrent.futures
import datetime
import os
import re
import socket
import sys
import time
import numpy as np
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
import urllib3.util.connection as urllib3_cn

# Add local cdflib path if present
LOCAL_SP = os.path.abspath("./.local/lib/python3.10/site-packages")
if os.path.isdir(LOCAL_SP) and LOCAL_SP not in sys.path:
    sys.path.insert(0, LOCAL_SP)
import cdflib

# Force IPv4 to avoid intermittent IPv6 ENETUNREACH on SPDF
urllib3_cn.allowed_gai_family = lambda: socket.AF_INET

TMP_DIR = os.path.abspath(".tmp/PC-004221")
SOLO_DAY_DIR = os.path.join(TMP_DIR, "solo_days")
ACE_DAY_DIR = os.path.join(TMP_DIR, "ace_days")
GONG_DIR = os.path.join(TMP_DIR, "gong_mrzqs")
for d in (TMP_DIR, SOLO_DAY_DIR, ACE_DAY_DIR, GONG_DIR):
    os.makedirs(d, exist_ok=True)


def make_session():
    s = requests.Session()
    retry = Retry(total=5, backoff_factor=0.8, status_forcelist=[429, 500, 502, 503, 504])
    adapter = HTTPAdapter(max_retries=retry, pool_connections=8, pool_maxsize=8)
    s.mount("https://", adapter)
    s.mount("http://", adapter)
    return s


def list_cdfs(session, url, pattern):
    r = session.get(url, timeout=30)
    r.raise_for_status()
    # Map YYYYMMDD -> highest version filename
    out = {}
    for m in re.finditer(pattern, r.text):
        fname = m.group(0)
        dstr = m.group(1)
        if dstr not in out or fname > out[dstr]:
            out[dstr] = fname
    return out


def fetch_bytes(session, url, timeout=45):
    for attempt in range(4):
        try:
            r = session.get(url, timeout=timeout)
            if r.status_code == 200:
                return r.content
            if r.status_code == 404:
                return None
        except Exception:
            if attempt == 3:
                return None
            time.sleep(1.0 * (attempt + 1))
    return None


def clean_cdf_float(arr, valid_min=-1e20, valid_max=1e20):
    a = np.asarray(arr, dtype=np.float64)
    return np.where(np.isfinite(a) & (a > valid_min) & (a < valid_max), a, np.nan)


def process_solo_day(date_str, urls):
    """Download and extract one day of SolO HIS + MAG + PAS into a compact .npz."""
    out_npz = os.path.join(SOLO_DAY_DIR, f"{date_str}.npz")
    if os.path.exists(out_npz):
        return (date_str, "cached")

    sess = make_session()
    tmp_his = os.path.join(SOLO_DAY_DIR, f"_tmp_his_{date_str}.cdf")
    tmp_mag = os.path.join(SOLO_DAY_DIR, f"_tmp_mag_{date_str}.cdf")
    tmp_pas = os.path.join(SOLO_DAY_DIR, f"_tmp_pas_{date_str}.cdf")
    try:
        b_his = fetch_bytes(sess, urls["his"])
        b_mag = fetch_bytes(sess, urls["mag"])
        b_pas = fetch_bytes(sess, urls["pas"], timeout=90)
        if not (b_his and b_mag and b_pas):
            return (date_str, "missing")
        with open(tmp_his, "wb") as f:
            f.write(b_his)
        with open(tmp_mag, "wb") as f:
            f.write(b_mag)
        with open(tmp_pas, "wb") as f:
            f.write(b_pas)

        # Day minute grid: 1440 minutes [t0, t0 + 86400)
        dt0 = datetime.datetime.strptime(date_str, "%Y%m%d").replace(tzinfo=datetime.timezone.utc)
        t0_unix = int(dt0.timestamp())
        m0 = t0_unix // 60  # integer minute index of 00:00 UTC

        # 1. Parse MAG 1-min
        cm = cdflib.CDF(tmp_mag)
        t_mag = cdflib.cdfepoch.unixtime(cm.varget("EPOCH"))
        b_rtn = clean_cdf_float(cm.varget("B_RTN"), -1e6, 1e6)
        qf_mag = np.asarray(cm.varget("QUALITY_FLAG"), dtype=np.int16)
        m_idx_mag = np.floor(t_mag / 60.0).astype(np.int64) - m0
        B_1m = np.full((1440, 3), np.nan, dtype=np.float64)
        B_qf_1m = np.full(1440, 254, dtype=np.int16)
        ok_m = (m_idx_mag >= 0) & (m_idx_mag < 1440) & (qf_mag >= 2)
        # Note: in SolO MAG, QUALITY_FLAG: 0=bad, 1=survey/known issue, 2=survey/good, 3=science/good
        # Keep raw QF too so we can filter >=2 or ==3
        ok_any = (m_idx_mag >= 0) & (m_idx_mag < 1440)
        for i in np.where(ok_any)[0]:
            k = m_idx_mag[i]
            B_1m[k] = b_rtn[i]
            B_qf_1m[k] = qf_mag[i]

        # 2. Parse PAS -> bin to 1-min
        cp = cdflib.CDF(tmp_pas)
        t_pas = cdflib.cdfepoch.unixtime(cp.varget("Epoch"))
        v_rtn = clean_cdf_float(cp.varget("V_RTN"), -1e4, 1e4)
        n_p = clean_cdf_float(cp.varget("N"), 0.0, 1e6)
        t_p = clean_cdf_float(cp.varget("T"), 0.0, 1e6)
        qf_p = clean_cdf_float(cp.varget("quality_factor"), -1.0, 1e6)
        good_p = (
            np.isfinite(n_p) & (n_p > 0.0)
            & np.isfinite(v_rtn[:, 0]) & (v_rtn[:, 0] > 80.0) & (v_rtn[:, 0] < 1500.0)
            & np.isfinite(qf_p) & (qf_p < 0.2)
        )
        m_idx_p = np.floor(t_pas / 60.0).astype(np.int64) - m0
        good_p &= (m_idx_p >= 0) & (m_idx_p < 1440)

        V_1m = np.full((1440, 3), np.nan, dtype=np.float64)
        N_1m = np.full(1440, np.nan, dtype=np.float64)
        T_1m = np.full(1440, np.nan, dtype=np.float64)
        cnt_1m = np.zeros(1440, dtype=np.int16)

        if np.any(good_p):
            idx_g = m_idx_p[good_p]
            cnt = np.bincount(idx_g, minlength=1440)
            cnt_1m = cnt.astype(np.int16)
            nz = cnt > 0
            for c_i in range(3):
                s = np.bincount(idx_g, weights=v_rtn[good_p, c_i], minlength=1440)
                V_1m[nz, c_i] = s[nz] / cnt[nz]
            N_1m[nz] = np.bincount(idx_g, weights=n_p[good_p], minlength=1440)[nz] / cnt[nz]
            t_ok = good_p & np.isfinite(t_p)
            if np.any(t_ok):
                cnt_t = np.bincount(m_idx_p[t_ok], minlength=1440)
                nzt = cnt_t > 0
                T_1m[nzt] = np.bincount(m_idx_p[t_ok], weights=t_p[t_ok], minlength=1440)[nzt] / cnt_t[nzt]

        # 3. Parse HIS 10-min
        ch = cdflib.CDF(tmp_his)
        t_his_start = cdflib.cdfepoch.unixtime(ch.varget("EPOCH"))
        t_his_stop = cdflib.cdfepoch.unixtime(ch.varget("EPOCH_STOP"))
        t_his = 0.5 * (t_his_start + t_his_stop)
        his_vars = {}
        float_keys = [
            "O7_O6_RATIO", "O7_O6_RATIO_ERR",
            "C6_C5_RATIO", "C6_C5_RATIO_ERR",
            "C6_C4_RATIO", "C6_C4_RATIO_ERR",
            "FE_O_ABUN", "FE_O_ABUN_ERR",
            "MG_O_ABUN", "SI_O_ABUN", "C_O_ABUN",
            "O_AVE_CHARGE", "C_AVE_CHARGE", "FE_AVE_CHARGE",
            "HE2_SPEED", "O6_SPEED", "HE2_TH_SPEED", "O6_TH_SPEED",
        ]
        int_keys = [
            "QUALITY_FLAG", "O7_O6_RATIO_QF", "C6_C5_RATIO_QF", "C6_C4_RATIO_QF",
            "FE_O_ABUN_QF", "MG_O_ABUN_QF", "SI_O_ABUN_QF", "C_O_ABUN_QF",
            "O_AVE_CHARGE_QF", "C_AVE_CHARGE_QF", "FE_AVE_CHARGE_QF",
            "HE2_SPEED_QF", "O6_SPEED_QF",
        ]
        avail = set(ch.cdf_info().zVariables)
        for k in float_keys:
            if k in avail:
                his_vars["his_" + k] = clean_cdf_float(ch.varget(k), -1e10, 1e10).astype(np.float32)
        for k in int_keys:
            if k in avail:
                his_vars["his_" + k] = np.asarray(ch.varget(k), dtype=np.int16)

        t_1m = t0_unix + np.arange(1440, dtype=np.int64) * 60 + 30
        np.savez_compressed(
            out_npz,
            t_1m=t_1m,
            B_RTN=B_1m.astype(np.float32),
            B_qf=B_qf_1m,
            V_RTN=V_1m.astype(np.float32),
            N=N_1m.astype(np.float32),
            T_eV=T_1m.astype(np.float32),
            pas_cnt=cnt_1m,
            t_his=t_his,
            t_his_start=t_his_start,
            t_his_stop=t_his_stop,
            **his_vars,
        )
        return (date_str, "ok")
    except Exception as e:
        return (date_str, f"err:{e}")
    finally:
        for f in (tmp_his, tmp_mag, tmp_pas):
            if os.path.exists(f):
                try:
                    os.remove(f)
                except OSError:
                    pass


def process_ace_day(date_str, urls):
    """Download and extract one day of ACE SW2 (2-hr) + MFI (->1-min) + SWEPAM (->1-min)."""
    out_npz = os.path.join(ACE_DAY_DIR, f"{date_str}.npz")
    if os.path.exists(out_npz):
        return (date_str, "cached")

    sess = make_session()
    tmp_sw2 = os.path.join(ACE_DAY_DIR, f"_tmp_sw2_{date_str}.cdf")
    tmp_mfi = os.path.join(ACE_DAY_DIR, f"_tmp_mfi_{date_str}.cdf")
    tmp_swe = os.path.join(ACE_DAY_DIR, f"_tmp_swe_{date_str}.cdf")
    try:
        b_sw2 = fetch_bytes(sess, urls["sw2"])
        b_mfi = fetch_bytes(sess, urls["mfi"])
        b_swe = fetch_bytes(sess, urls["swe"])
        if not (b_sw2 and b_mfi and b_swe):
            return (date_str, "missing")
        with open(tmp_sw2, "wb") as f:
            f.write(b_sw2)
        with open(tmp_mfi, "wb") as f:
            f.write(b_mfi)
        with open(tmp_swe, "wb") as f:
            f.write(b_swe)

        dt0 = datetime.datetime.strptime(date_str, "%Y%m%d").replace(tzinfo=datetime.timezone.utc)
        t0_unix = int(dt0.timestamp())
        m0 = t0_unix // 60

        # 1. ACE MFI 16-sec -> 1-min BGSEc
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

        # 2. ACE SWEPAM 64-sec -> 1-min V_GSE, Np, Tpr, alpha_ratio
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

        # 3. ACE SWICS sw2_h3 2-hr
        cw = cdflib.CDF(tmp_sw2)
        t_sw2 = cdflib.cdfepoch.unixtime(cw.varget("Epoch"))
        sw_vars = {}
        for k in ["O7to6", "O7to6_err", "C6to5", "C6to5_err", "O8to6", "FetoO", "FetoO_err", "avqFe", "avqFe_err", "vHe2"]:
            sw_vars["sw_" + k] = clean_cdf_float(cw.varget(k), -1e10, 1e10).astype(np.float32)
        for k in ["O7to6_qual", "C6to5_qual", "O8to6_qual", "FetoO_qual", "avqFe_qual", "He_qual"]:
            sw_vars["sw_" + k] = np.asarray(cw.varget(k), dtype=np.int16)

        t_1m = t0_unix + np.arange(1440, dtype=np.int64) * 60 + 30
        np.savez_compressed(
            out_npz,
            t_1m=t_1m,
            B_GSE=B_1m.astype(np.float32),
            V_GSE=V_1m.astype(np.float32),
            Np=N_1m.astype(np.float32),
            Tp_K=T_1m.astype(np.float32),
            A_He=A_1m.astype(np.float32),
            t_sw2=t_sw2,
            **sw_vars,
        )
        return (date_str, "ok")
    except Exception as e:
        return (date_str, f"err:{e}")
    finally:
        for f in (tmp_sw2, tmp_mfi, tmp_swe):
            if os.path.exists(f):
                try:
                    os.remove(f)
                except OSError:
                    pass


def download_gong_daily(start_date="20211225", end_date="20230430"):
    """Download one GONG mrzqs synoptic magnetogram per day (~12 UT preferred)."""
    sess = make_session()
    dt0 = datetime.datetime.strptime(start_date, "%Y%m%d")
    dt1 = datetime.datetime.strptime(end_date, "%Y%m%d")
    months = sorted({(dt0 + datetime.timedelta(days=k)).strftime("%Y%m") for k in range((dt1 - dt0).days + 1)})

    day_dirs = []
    for ym in months:
        url = f"https://gong2.nso.edu/oQR/zqs/{ym}/"
        try:
            r = sess.get(url, timeout=20)
            if r.status_code != 200:
                continue
            for m in re.finditer(r'href="(mrzqs(\d{6})/)"', r.text):
                d6 = m.group(2)
                d8 = "20" + d6
                if start_date <= d8 <= end_date:
                    day_dirs.append((d8, url + m.group(1)))
        except Exception as e:
            print(f"GONG month {ym} err: {e}")

    def fetch_one_gong(item):
        d8, durl = item
        out = os.path.join(GONG_DIR, f"mrzqs_{d8}.fits.gz")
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
            # Choose closest to 1200 UT
            best_f = min(files, key=lambda x: abs(int(x[1][:2]) * 60 + int(x[1][2:]) - 720))[0]
            content = fetch_bytes(s, durl + best_f, timeout=30)
            if content and len(content) > 20000:
                with open(out, "wb") as f:
                    f.write(content)
                return (d8, "ok")
            return (d8, "short")
        except Exception as e:
            return (d8, f"err:{e}")

    ok = cached = fail = 0
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
        for d8, st in ex.map(fetch_one_gong, day_dirs):
            if st == "ok":
                ok += 1
            elif st == "cached":
                cached += 1
            else:
                fail += 1
    print(f"GONG daily maps ({start_date}..{end_date}): ok={ok}, cached={cached}, fail={fail}, total={ok+cached}")


def merge_solo_days():
    files = sorted(f for f in os.listdir(SOLO_DAY_DIR) if f.endswith(".npz") and not f.startswith("_"))
    print(f"Merging {len(files)} SolO days...")
    arrays_1m = {k: [] for k in ["t_1m", "B_RTN", "B_qf", "V_RTN", "N", "T_eV", "pas_cnt"]}
    his_keys = None
    arrays_his = {}
    for fn in files:
        d = np.load(os.path.join(SOLO_DAY_DIR, fn))
        for k in arrays_1m:
            arrays_1m[k].append(d[k])
        if his_keys is None:
            his_keys = [k for k in d.files if k.startswith("his_") or k.startswith("t_his")]
            for k in his_keys:
                arrays_his[k] = []
        for k in his_keys:
            arrays_his[k].append(np.atleast_1d(d[k]))

    merged = {k: np.concatenate(v, axis=0) for k, v in arrays_1m.items()}
    for k, v in arrays_his.items():
        merged[k] = np.concatenate(v, axis=0)
    out = os.path.join(TMP_DIR, "solo_2022_2023_merged.npz")
    np.savez_compressed(out, **merged)
    print(f"Saved {out}: 1m rows={len(merged['t_1m'])}, HIS 10m rows={len(merged['t_his'])}")


def merge_ace_days():
    files = sorted(f for f in os.listdir(ACE_DAY_DIR) if f.endswith(".npz") and not f.startswith("_"))
    print(f"Merging {len(files)} ACE days...")
    keys = None
    buckets = {}
    for fn in files:
        d = np.load(os.path.join(ACE_DAY_DIR, fn))
        if keys is None:
            keys = list(d.files)
            buckets = {k: [] for k in keys}
        for k in keys:
            arr = d[k]
            buckets[k].append(arr if arr.ndim >= 2 else np.atleast_1d(arr))
    merged = {k: np.concatenate(v, axis=0) for k, v in buckets.items()}
    out = os.path.join(TMP_DIR, "ace_2022_2023_merged.npz")
    np.savez_compressed(out, **merged)
    print(f"Saved {out}: 1m rows={len(merged['t_1m'])}, SW2 2h rows={len(merged['t_sw2'])}")


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "all"
    sess = make_session()

    if mode in ("all", "solo"):
        t0 = time.time()
        tasks = []
        for yr in ("2022", "2023"):
            u_his = f"https://spdf.gsfc.nasa.gov/pub/data/solar-orbiter/swa/science/l3/his-comp-10min/{yr}/"
            u_pas = f"https://spdf.gsfc.nasa.gov/pub/data/solar-orbiter/swa/science/l2/pas-grnd-mom/{yr}/"
            u_mag = f"https://spdf.gsfc.nasa.gov/pub/data/solar-orbiter/mag/science/l2/rtn-normal-1-minute/{yr}/"
            m_his = list_cdfs(sess, u_his, r"solo_l3_swa-his-comp-10min_(\d{8})_v\d+\.cdf")
            m_pas = list_cdfs(sess, u_pas, r"solo_l2_swa-pas-grnd-mom_(\d{8})_v\d+\.cdf")
            m_mag = list_cdfs(sess, u_mag, r"solo_l2_mag-rtn-normal-1-minute_(\d{8})_v\d+\.cdf")
            both = sorted(set(m_his) & set(m_pas) & set(m_mag))
            print(f"SolO {yr}: {len(both)} overlapping days")
            for d in both:
                tasks.append((d, {"his": u_his + m_his[d], "pas": u_pas + m_pas[d], "mag": u_mag + m_mag[d]}))

        ok = cached = fail = 0
        # Use 4 I/O workers strictly for HTTP download/parse wait while keeping BLAS/OMP single-threaded
        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
            futs = [ex.submit(process_solo_day, d, u) for d, u in tasks]
            for i, fut in enumerate(concurrent.futures.as_completed(futs), 1):
                d, st = fut.result()
                if st == "ok":
                    ok += 1
                elif st == "cached":
                    cached += 1
                else:
                    fail += 1
                    print(f"  SolO {d}: {st}")
                if i % 40 == 0 or i == len(tasks):
                    print(f"SolO progress {i}/{len(tasks)} ({time.time()-t0:.1f}s): ok={ok}, cached={cached}, fail={fail}", flush=True)
        merge_solo_days()

    if mode in ("all", "ace"):
        t0 = time.time()
        tasks = []
        for yr in ("2022", "2023"):
            u_sw2 = f"https://spdf.gsfc.nasa.gov/pub/data/ace/swics/level_2_cdaweb/sw2_h3/{yr}/"
            u_mfi = f"https://spdf.gsfc.nasa.gov/pub/data/ace/mag/level_2_cdaweb/mfi_h0/{yr}/"
            u_swe = f"https://spdf.gsfc.nasa.gov/pub/data/ace/swepam/level_2_cdaweb/swe_h0/{yr}/"
            m_sw2 = list_cdfs(sess, u_sw2, r"ac_h3_sw2_(\d{8})_v\d+\.cdf")
            m_mfi = list_cdfs(sess, u_mfi, r"ac_h0_mfi_(\d{8})_v\d+\.cdf")
            m_swe = list_cdfs(sess, u_swe, r"ac_h0_swe_(\d{8})_v\d+\.cdf")
            both = sorted(set(m_sw2) & set(m_mfi) & set(m_swe))
            if yr == "2023":
                both = [d for d in both if d <= "20230430"]
            print(f"ACE {yr}: {len(both)} overlapping days")
            for d in both:
                tasks.append((d, {"sw2": u_sw2 + m_sw2[d], "mfi": u_mfi + m_mfi[d], "swe": u_swe + m_swe[d]}))

        ok = cached = fail = 0
        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
            futs = [ex.submit(process_ace_day, d, u) for d, u in tasks]
            for i, fut in enumerate(concurrent.futures.as_completed(futs), 1):
                d, st = fut.result()
                if st == "ok":
                    ok += 1
                elif st == "cached":
                    cached += 1
                else:
                    fail += 1
                    print(f"  ACE {d}: {st}")
                if i % 60 == 0 or i == len(tasks):
                    print(f"ACE progress {i}/{len(tasks)} ({time.time()-t0:.1f}s): ok={ok}, cached={cached}, fail={fail}", flush=True)
        merge_ace_days()

    if mode in ("all", "gong"):
        download_gong_daily("20211225", "20230430")


if __name__ == "__main__":
    main()
