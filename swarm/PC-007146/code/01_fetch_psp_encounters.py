#!/usr/bin/env python3
"""
Download NASA SPDF Parker Solar Probe L2/L3 CDFs for Encounters 01-24
(exact windows from Li, Shi & Ding 2026, arXiv:2607.10516 Table 1, +/- 6 hr padding
for running-median background field B0), stream-reduce to a uniform 1-second UTC grid,
and immediately delete raw CDFs.

Usage:
    PYTHONPATH=./.tmp/pylib python3 submission/PC-007146/code/01_fetch_psp_encounters.py [--encs 1,7,21] [--workers 4]
"""
import argparse
import concurrent.futures
import datetime as dt
import os
import re
import sys
import tempfile
import time
import urllib.request
import numpy as np

# Ensure local cdflib is importable if installed into .tmp/pylib
CODE_DIR = os.path.dirname(os.path.abspath(__file__))
SUB_DIR = os.path.abspath(os.path.join(CODE_DIR, ".."))
ROOT = os.path.abspath(os.path.join(SUB_DIR, ".."))
for cand in (os.path.join(ROOT, ".tmp/pylib"), os.path.join(SUB_DIR, ".tmp/pylib"), os.path.abspath(".tmp/pylib")):
    if os.path.isdir(cand) and cand not in sys.path:
        sys.path.insert(0, cand)
import cdflib

# Exact UTC windows from Table 1 of Li, Shi & Ding (2026), arXiv:2607.10516
# Tuple: (enc, start_utc, end_utc, paper_sb_count)
ENCOUNTERS = [
    (1,  "2018-10-31 11:56", "2018-11-11 18:58", 483),
    (2,  "2019-03-30 07:08", "2019-04-10 14:10", 250),
    (3,  "2019-08-27 02:19", "2019-09-07 09:21", 262),
    (4,  "2020-01-23 14:00", "2020-02-04 05:14", 252),
    (5,  "2020-06-01 12:46", "2020-06-13 03:59", 202),
    (6,  "2020-09-21 18:43", "2020-10-02 23:48", 267),
    (7,  "2021-01-12 03:06", "2021-01-23 08:12", 263),
    (8,  "2021-04-24 00:09", "2021-05-04 17:24", 238),
    (9,  "2021-08-04 10:33", "2021-08-15 03:47", 210),
    (10, "2021-11-16 04:19", "2021-11-26 12:31", 370),
    (11, "2022-02-20 11:29", "2022-03-02 19:41", 245),
    (12, "2022-05-27 18:43", "2022-06-07 02:56", 117),
    (13, "2022-09-01 01:57", "2022-09-11 10:09", 324),
    (14, "2022-12-06 09:09", "2022-12-16 17:22", 247),
    (15, "2023-03-12 16:24", "2023-03-23 00:37", 129),
    (16, "2023-06-16 23:39", "2023-06-27 07:52", 140),
    (17, "2023-09-22 22:47", "2023-10-03 00:09", 126),
    (18, "2023-12-24 00:14", "2024-01-03 01:36", 137),
    (19, "2024-03-25 01:40", "2024-04-03 18:48", 193),
    (20, "2024-06-25 03:06", "2024-07-05 04:28", 59),
    (21, "2024-09-25 04:33", "2024-10-05 05:55", 81),
    (22, "2024-12-19 14:19", "2024-12-29 09:28", 70),
    (23, "2025-03-18 01:08", "2025-03-27 20:17", 104),
    (24, "2025-06-14 11:57", "2025-06-24 07:06", 213),
]

BASE_URLS_SPDF = {
    "mag4": "https://spdf.gsfc.nasa.gov/pub/data/psp/fields/l2/mag_rtn_4_per_cycle/{year}/",
    "sqtn": "https://spdf.gsfc.nasa.gov/pub/data/psp/fields/l3/sqtn_rfs_v1v2/{year}/",
    "spi":  "https://spdf.gsfc.nasa.gov/pub/data/psp/sweap/spi/l3/spi_sf00_l3_mom/{year}/",
    "spe":  "https://spdf.gsfc.nasa.gov/pub/data/psp/sweap/spe/l3/spe_sf0_pad/{year}/",
    "spc":  "https://spdf.gsfc.nasa.gov/pub/data/psp/sweap/spc/l3/l3i/{year}/",
}

# Official instrument-team archives (SSL Berkeley for FIELDS, CfA Harvard for SWEAP), organized by YYYY/MM/
BASE_URLS_TEAM = {
    "mag4": "https://research.ssl.berkeley.edu/data/psp/data/sci/fields/l2/mag_RTN_4_Sa_per_Cyc/{year}/{month:02d}/",
    "sqtn": "https://research.ssl.berkeley.edu/data/psp/data/sci/fields/l3/sqtn_rfs_V1V2/{year}/{month:02d}/",
    "spi":  "https://sweap.cfa.harvard.edu/pub/data/sci/sweap/spi/L3/spi_sf00/{year}/{month:02d}/",
    "spe":  "https://sweap.cfa.harvard.edu/pub/data/sci/sweap/spe/L3/spe_sf0_pad/{year}/{month:02d}/",
    "spc":  "https://sweap.cfa.harvard.edu/pub/data/sci/sweap/spc/L3/{year}/{month:02d}/",
}

FILENAME_PREFIX = {
    "mag4": "psp_fld_l2_mag_RTN_4_Sa_per_Cyc_",
    "sqtn": "psp_fld_l3_sqtn_rfs_V1V2_",
    "spi":  "psp_swp_spi_sf00_L3_mom_",
    "spe":  "psp_swp_spe_sf0_L3_pad_",
    "spc":  "psp_swp_spc_l3i_",
}

def parse_utc(s):
    return dt.datetime.strptime(s, "%Y-%m-%d %H:%M").replace(tzinfo=dt.timezone.utc)

def _parse_cdf_index(url, inst, html):
    cdfs = re.findall(r'href="([^"]+\.cdf)"', html)
    pref = FILENAME_PREFIX[inst].lower()
    by_day = {}
    for fn in cdfs:
        base = os.path.basename(fn)
        if not base.lower().startswith(pref):
            continue
        m = re.search(r'_(\d{8})_v([0-9.]+)\.cdf$', base)
        if not m:
            continue
        day, ver = m.group(1), m.group(2)
        ver_t = tuple(int(x) for x in ver.split(".") if x.isdigit())
        full_u = fn if fn.startswith("http") else (url + fn)
        if day not in by_day or ver_t > by_day[day][0]:
            by_day[day] = (ver_t, full_u)
    return {k: v[1] for k, v in by_day.items()}

def fetch_index_spdf(inst, year, tries=2):
    url = BASE_URLS_SPDF[inst].format(year=year)
    html = None
    for a in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "PSP-Analysis/1.0"})
            with urllib.request.urlopen(req, timeout=12) as r:
                html = r.read().decode("utf-8", errors="replace")
            break
        except Exception as e:
            print(f"  WARN spdf index retry {a+1}/{tries} for {inst} {year}: {e}", flush=True)
            time.sleep(1.0 * (a + 1))
    if html is None:
        return {}
    return _parse_cdf_index(url, inst, html)

def fetch_index_team(inst, year, month, tries=3):
    url = BASE_URLS_TEAM[inst].format(year=year, month=month)
    html = None
    for a in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "PSP-Analysis/1.0"})
            with urllib.request.urlopen(req, timeout=20) as r:
                html = r.read().decode("utf-8", errors="replace")
            break
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return {}
            print(f"  WARN team index retry {a+1}/{tries} for {inst} {year}-{month:02d}: {e}", flush=True)
            time.sleep(1.5 * (a + 1))
        except Exception as e:
            print(f"  WARN team index retry {a+1}/{tries} for {inst} {year}-{month:02d}: {e}", flush=True)
            time.sleep(1.5 * (a + 1))
    if html is None:
        return {}
    return _parse_cdf_index(url, inst, html)

def dl_with_retry(url, dst, tries=3):
    for a in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "PSP-Analysis/1.0"})
            with urllib.request.urlopen(req, timeout=45) as r, open(dst, "wb") as f:
                f.write(r.read())
            return True
        except Exception as e:
            if a == tries - 1:
                print(f"  WARN download failed {url}: {e}", flush=True)
                return False
            time.sleep(1.5 * (a + 1))
    return False

def bin_mean_1s(t_sec, vals, t0, nsec):
    """Fast vectorized 1-second mean ignoring NaNs."""
    idx = np.floor(t_sec - t0).astype(np.int64)
    good = (idx >= 0) & (idx < nsec)
    if vals.ndim == 1:
        ok = good & np.isfinite(vals)
        if not np.any(ok):
            return np.full(nsec, np.nan, dtype=np.float64), np.zeros(nsec, dtype=np.int32)
        cnt = np.bincount(idx[ok], minlength=nsec).astype(np.int32)
        sm = np.bincount(idx[ok], weights=vals[ok], minlength=nsec)
        out = np.where(cnt > 0, sm / np.maximum(cnt, 1), np.nan)
        return out, cnt
    else:
        m = vals.shape[1]
        out = np.full((nsec, m), np.nan, dtype=np.float64)
        cnt_all = np.zeros(nsec, dtype=np.int32)
        for j in range(m):
            ok = good & np.isfinite(vals[:, j])
            if np.any(ok):
                cnt = np.bincount(idx[ok], minlength=nsec).astype(np.int32)
                sm = np.bincount(idx[ok], weights=vals[ok, j], minlength=nsec)
                out[:, j] = np.where(cnt > 0, sm / np.maximum(cnt, 1), np.nan)
                if j == 0:
                    cnt_all = cnt
        return out, cnt_all

def process_day(args):
    inst, day, url, t0, nsec, tmpdir = args
    fd, path = tempfile.mkstemp(prefix=f"{inst}_{day}_", suffix=".cdf", dir=tmpdir)
    os.close(fd)
    res = {}
    try:
        if not dl_with_retry(url, path):
            return inst, day, None
        c = cdflib.CDF(path)
        vs = set(c.cdf_info().zVariables)
        if inst == "mag4":
            ep = c.varget("epoch_mag_RTN_4_Sa_per_Cyc")
            b = np.asarray(c.varget("psp_fld_l2_mag_RTN_4_Sa_per_Cyc"), dtype=np.float64)
            t = cdflib.cdfepoch.unixtime(ep)
            b[np.abs(b) > 1e10] = np.nan
            s, cnt = bin_mean_1s(t, b, t0, nsec)
            res = {"b": s, "b_cnt": cnt}
            if "epoch_quality_flags" in vs and "psp_fld_l2_quality_flags" in vs:
                eq = c.varget("epoch_quality_flags")
                qf = np.asarray(c.varget("psp_fld_l2_quality_flags"), dtype=np.float64)
                tq = cdflib.cdfepoch.unixtime(eq)
                res["mag_qf"] = (tq, qf)
        elif inst == "sqtn":
            ep = c.varget("Epoch")
            ne = np.asarray(c.varget("electron_density"), dtype=np.float64)
            t = cdflib.cdfepoch.unixtime(ep)
            bad = (~np.isfinite(ne)) | (ne <= 0) | (ne > 1e7)
            if "density_quality_flag" in vs:
                qf = np.asarray(c.varget("density_quality_flag"))
                bad |= (qf == 0)
            ne[bad] = np.nan
            ok = np.isfinite(ne) & (t >= t0 - 60) & (t <= t0 + nsec + 60)
            res = {"t": t[ok], "ne": ne[ok]}
        elif inst == "spi":
            ep = c.varget("Epoch")
            t = cdflib.cdfepoch.unixtime(ep)
            dens = np.asarray(c.varget("DENS"), dtype=np.float64)
            vel = np.asarray(c.varget("VEL_RTN_SUN"), dtype=np.float64)
            temp = np.asarray(c.varget("TEMP"), dtype=np.float64)
            dist = np.asarray(c.varget("SUN_DIST"), dtype=np.float64)
            scv = np.asarray(c.varget("SC_VEL_RTN_SUN"), dtype=np.float64)
            qf = np.asarray(c.varget("QUALITY_FLAG"), dtype=np.float64)
            dens[(dens <= 0) | (dens > 1e7) | (~np.isfinite(dens))] = np.nan
            vel[np.abs(vel) > 5e3] = np.nan
            temp[(temp <= 0) | (temp > 1e5)] = np.nan
            dist[(dist <= 0) | (dist > 1e10)] = np.nan
            scv[np.abs(scv) > 5e3] = np.nan
            ok = (t >= t0 - 60) & (t <= t0 + nsec + 60)
            res = {"t": t[ok], "dens": dens[ok], "vel": vel[ok], "temp": temp[ok],
                   "dist": dist[ok], "scv": scv[ok], "qf": qf[ok]}
        elif inst == "spe":
            ep = c.varget("Epoch")
            t = cdflib.cdfepoch.unixtime(ep)
            ef = np.asarray(c.varget("EFLUX_VS_PA_E"), dtype=np.float64)  # (N, 12, 32)
            en = np.asarray(c.varget("ENERGY_VALS"), dtype=np.float64)    # (N, 32)
            pa = np.asarray(c.varget("PITCHANGLE"), dtype=np.float64)     # (N, 12)
            # Pick energy channel closest to 314.5 eV per row (typically index 8)
            jidx = np.argmin(np.abs(en - 314.5), axis=1)
            rows = np.arange(ef.shape[0])
            ef314 = ef[rows, :, jidx]  # (N, 12)
            ef314[(~np.isfinite(ef314)) | (ef314 < 0) | (ef314 > 1e25)] = np.nan
            lt_mask = pa < 90.0
            gt_mask = pa > 90.0
            # Require valid counts in both hemispheres
            n_lt_cnt = np.sum(np.isfinite(ef314) & lt_mask, axis=1)
            n_gt_cnt = np.sum(np.isfinite(ef314) & gt_mask, axis=1)
            ne_lt = np.nansum(np.where(lt_mask, ef314, 0.0), axis=1)
            ne_gt = np.nansum(np.where(gt_mask, ef314, 0.0), axis=1)
            tot = ne_lt + ne_gt
            sig = np.where((n_lt_cnt > 0) & (n_gt_cnt > 0) & (tot > 0), (ne_gt - ne_lt) / np.maximum(tot, 1e-30), np.nan)
            e_used = np.nanmedian(en[rows, jidx])
            ok = (t >= t0 - 60) & (t <= t0 + nsec + 60)
            res = {"t": t[ok], "sig_pad": sig[ok], "e_used": float(e_used)}
        elif inst == "spc":
            ep = c.varget("Epoch")
            t = cdflib.cdfepoch.unixtime(ep)
            # Use vp_moment_RTN and np_moment (good flag == 0)
            np_m = np.asarray(c.varget("np_moment"), dtype=np.float64)
            vp_m = np.asarray(c.varget("vp_moment_RTN"), dtype=np.float64)
            gflag = np.asarray(c.varget("general_flag"), dtype=np.float64)
            pos = np.asarray(c.varget("sc_pos_HCI"), dtype=np.float64)
            vel_h = np.asarray(c.varget("sc_vel_HCI"), dtype=np.float64)
            bad = (gflag != 0) | (~np.isfinite(np_m)) | (np_m <= 0) | (np_m > 1e7)
            np_m[bad] = np.nan
            vp_m[np.abs(vp_m) > 5e3] = np.nan
            vp_m[gflag != 0] = np.nan
            # Convert sc_vel_HCI to RTN using HCI z-axis as solar north
            r_norm = np.linalg.norm(pos, axis=1, keepdims=True)
            pos_ok = (r_norm[:, 0] > 1e5) & (r_norm[:, 0] < 1e10)
            rhat = np.where(pos_ok[:, None], pos / np.maximum(r_norm, 1.0), np.nan)
            zhat = np.array([0.0, 0.0, 1.0])[None, :]
            tvec = np.cross(zhat, rhat)
            tnorm = np.linalg.norm(tvec, axis=1, keepdims=True)
            that = tvec / np.maximum(tnorm, 1e-12)
            nhat = np.cross(rhat, that)
            scv_rtn = np.stack([
                np.sum(vel_h * rhat, axis=1),
                np.sum(vel_h * that, axis=1),
                np.sum(vel_h * nhat, axis=1),
            ], axis=1)
            scv_rtn[(~pos_ok) | (np.max(np.abs(scv_rtn), axis=1) > 5e3)] = np.nan
            dist = np.where(pos_ok, r_norm[:, 0], np.nan)
            ok = (t >= t0 - 60) & (t <= t0 + nsec + 60)
            res = {"t": t[ok], "dens": np_m[ok], "vel": vp_m[ok], "dist": dist[ok], "scv": scv_rtn[ok]}
    except Exception as e:
        print(f"  WARN parse failed {inst} {day}: {e}", flush=True)
        res = None
    finally:
        if os.path.exists(path):
            os.remove(path)
    return inst, day, res

def interp_to_grid(t_src, y_src, t_grid, max_gap_s=120.0):
    """Linearly interpolate irregular samples to 1s grid, leaving NaN across gaps > max_gap_s."""
    ok = np.isfinite(t_src) & np.isfinite(y_src)
    if np.sum(ok) < 2:
        return np.full(len(t_grid), np.nan, dtype=np.float32)
    ts = t_src[ok]
    ys = y_src[ok]
    order = np.argsort(ts)
    ts = ts[order]
    ys = ys[order]
    # Remove duplicate timestamps
    uniq = np.concatenate([[True], np.diff(ts) > 0])
    ts = ts[uniq]
    ys = ys[uniq]
    if len(ts) < 2:
        return np.full(len(t_grid), np.nan, dtype=np.float32)
    out = np.interp(t_grid, ts, ys, left=np.nan, right=np.nan)
    # Mask large gaps
    idx = np.searchsorted(ts, t_grid)
    inside = (idx > 0) & (idx < len(ts))
    gap = np.full(len(t_grid), np.inf)
    gap[inside] = ts[idx[inside]] - ts[idx[inside] - 1]
    out[gap > max_gap_s] = np.nan
    return out.astype(np.float32)

def nearest_to_grid(t_src, y_src, t_grid, max_dist_s=120.0):
    ok = np.isfinite(t_src) & np.isfinite(y_src)
    if np.sum(ok) == 0:
        return np.full(len(t_grid), np.nan, dtype=np.float32)
    ts = t_src[ok]
    ys = y_src[ok]
    order = np.argsort(ts)
    ts, ys = ts[order], ys[order]
    idx = np.searchsorted(ts, t_grid)
    idx_l = np.clip(idx - 1, 0, len(ts) - 1)
    idx_r = np.clip(idx, 0, len(ts) - 1)
    dl = np.abs(t_grid - ts[idx_l])
    dr = np.abs(t_grid - ts[idx_r])
    use_r = dr < dl
    best_i = np.where(use_r, idx_r, idx_l)
    best_d = np.where(use_r, dr, dl)
    out = ys[best_i].astype(np.float32)
    out[best_d > max_dist_s] = np.nan
    return out

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--encs", type=str, default="all", help="Comma-separated encounter numbers or 'all'")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--source", type=str, default="auto", choices=["auto", "spdf", "team"],
                    help="Data archive: 'spdf' (NASA SPDF), 'team' (SSL Berkeley FIELDS + CfA SWEAP), or 'auto'")
    ap.add_argument("--outdir", type=str, default=os.path.join(ROOT, ".tmp/pc007146/enc_1s"))
    ap.add_argument("--overwrite", action="store_true")
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    tmpdir = os.path.join(os.path.dirname(args.outdir), "cdf_tmp")
    os.makedirs(tmpdir, exist_ok=True)

    wanted = [e[0] for e in ENCOUNTERS] if args.encs == "all" else [int(x) for x in args.encs.split(",")]
    enc_list = [e for e in ENCOUNTERS if e[0] in wanted]

    # Collect required (year, month) pairs across all requested encounters
    ym_needed = set()
    years_needed = set()
    for enc, s_str, e_str, _ in enc_list:
        t0 = parse_utc(s_str) - dt.timedelta(hours=6)
        t1 = parse_utc(e_str) + dt.timedelta(hours=6)
        d = t0.date()
        while d <= t1.date():
            ym_needed.add((d.year, d.month))
            years_needed.add(d.year)
            d += dt.timedelta(days=1)

    source = args.source
    if source == "auto":
        # Quick probe of SPDF; fall back to official team archives (Berkeley SSL + CfA) if unreachable
        probe = fetch_index_spdf("mag4", sorted(years_needed)[0], tries=1)
        source = "spdf" if len(probe) > 0 else "team"
        print(f"Auto-selected archive source: {source}", flush=True)

    idx_cache = {}  # inst -> {day_str: url}
    for inst in BASE_URLS_SPDF:
        idx_cache[inst] = {}
    if source == "spdf":
        print(f"Indexing SPDF directories for years {sorted(years_needed)}...", flush=True)
        for inst in BASE_URLS_SPDF:
            for yr in sorted(years_needed):
                dmap = fetch_index_spdf(inst, yr)
                idx_cache[inst].update(dmap)
                print(f"  indexed {inst:4s} {yr}: {len(dmap)} days", flush=True)
                if inst in ("mag4", "spi", "spe") and len(dmap) == 0:
                    raise RuntimeError(f"Empty SPDF index for {inst} {yr}!")
    else:
        print(f"Indexing official team archives (SSL Berkeley FIELDS + CfA SWEAP) for {len(ym_needed)} months...", flush=True)
        for inst in BASE_URLS_TEAM:
            for yr, mo in sorted(ym_needed):
                if inst == "spc" and yr > 2020:
                    continue
                dmap = fetch_index_team(inst, yr, mo)
                idx_cache[inst].update(dmap)
            print(f"  indexed {inst:4s}: {len(idx_cache[inst])} total days", flush=True)
            if inst in ("mag4", "spi", "spe") and len(idx_cache[inst]) == 0:
                raise RuntimeError(f"Empty team archive index for {inst}!")

    t_all = time.time()
    for enc, s_str, e_str, sb_cnt in enc_list:
        out_path = os.path.join(args.outdir, f"E{enc:02d}.npz")
        if os.path.exists(out_path) and not args.overwrite:
            print(f"E{enc:02d}: already exists, skipping.", flush=True)
            continue
        t_start_core = parse_utc(s_str).timestamp()
        t_end_core = parse_utc(e_str).timestamp()
        t0 = int(np.floor(t_start_core - 6 * 3600))
        t1 = int(np.ceil(t_end_core + 6 * 3600))
        nsec = t1 - t0
        t_grid = np.arange(t0, t1, dtype=np.float64) + 0.5

        d0 = dt.datetime.fromtimestamp(t0, tz=dt.timezone.utc).date()
        d1 = dt.datetime.fromtimestamp(t1 - 1, tz=dt.timezone.utc).date()
        days = []
        d = d0
        while d <= d1:
            days.append(d)
            d += dt.timedelta(days=1)

        insts = ["mag4", "sqtn", "spi", "spe"]
        if enc <= 5:
            insts.append("spc")

        tasks = []
        for d in days:
            ds = d.strftime("%Y%m%d")
            for inst in insts:
                u = idx_cache.get(inst, {}).get(ds)
                if u:
                    tasks.append((inst, ds, u, t0, nsec, tmpdir))

        te0 = time.time()
        print(f"E{enc:02d} ({s_str} .. {e_str}, {len(days)} days, {len(tasks)} CDFs)...", flush=True)

        b_sum = np.zeros((nsec, 3), dtype=np.float64)
        b_cnt = np.zeros((nsec, 3), dtype=np.int32)
        mag_qf_t, mag_qf_v = [], []
        sqtn_t, sqtn_ne = [], []
        spi_t, spi_d, spi_v, spi_T, spi_r, spi_scv, spi_qf = [], [], [], [], [], [], []
        spe_t, spe_sig, spe_e = [], [], []
        spc_t, spc_d, spc_v, spc_r, spc_scv = [], [], [], [], []

        with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as ex:
            for inst, ds, res in ex.map(process_day, tasks):
                if res is None:
                    continue
                if inst == "mag4":
                    s = res["b"]
                    c = res["b_cnt"]
                    for j in range(3):
                        ok = np.isfinite(s[:, j]) & (c > 0)
                        b_sum[ok, j] += s[ok, j] * c[ok]
                        b_cnt[ok, j] += c[ok]
                    if "mag_qf" in res:
                        mag_qf_t.append(res["mag_qf"][0])
                        mag_qf_v.append(res["mag_qf"][1])
                elif inst == "sqtn":
                    sqtn_t.append(res["t"]); sqtn_ne.append(res["ne"])
                elif inst == "spi":
                    spi_t.append(res["t"]); spi_d.append(res["dens"]); spi_v.append(res["vel"])
                    spi_T.append(res["temp"]); spi_r.append(res["dist"]); spi_scv.append(res["scv"])
                    spi_qf.append(res["qf"])
                elif inst == "spe":
                    spe_t.append(res["t"]); spe_sig.append(res["sig_pad"]); spe_e.append(res["e_used"])
                elif inst == "spc":
                    spc_t.append(res["t"]); spc_d.append(res["dens"]); spc_v.append(res["vel"])
                    spc_r.append(res["dist"]); spc_scv.append(res["scv"])

        B = np.where(b_cnt > 0, b_sum / np.maximum(b_cnt, 1), np.nan).astype(np.float32)
        if mag_qf_t:
            mag_qf = nearest_to_grid(np.concatenate(mag_qf_t), np.concatenate(mag_qf_v), t_grid, max_dist_s=90.0)
        else:
            mag_qf = np.full(nsec, np.nan, dtype=np.float32)

        ne_qtn = interp_to_grid(np.concatenate(sqtn_t), np.concatenate(sqtn_ne), t_grid, max_gap_s=180.0) if sqtn_t else np.full(nsec, np.nan, dtype=np.float32)
        if spi_t:
            st = np.concatenate(spi_t)
            sd = np.concatenate(spi_d)
            sv = np.concatenate(spi_v, axis=0)
            sT = np.concatenate(spi_T)
            sr = np.concatenate(spi_r)
            sscv = np.concatenate(spi_scv, axis=0)
            sqf = np.concatenate(spi_qf)
            n_spi = interp_to_grid(st, sd, t_grid, max_gap_s=120.0)
            V_spi = np.stack([interp_to_grid(st, sv[:, j], t_grid, max_gap_s=120.0) for j in range(3)], axis=1)
            T_spi = interp_to_grid(st, sT, t_grid, max_gap_s=120.0)
            R_km = interp_to_grid(st, sr, t_grid, max_gap_s=600.0)
            V_sc = np.stack([interp_to_grid(st, sscv[:, j], t_grid, max_gap_s=600.0) for j in range(3)], axis=1)
            spi_qf_g = nearest_to_grid(st, sqf, t_grid, max_dist_s=120.0)
        else:
            n_spi = np.full(nsec, np.nan, dtype=np.float32)
            V_spi = np.full((nsec, 3), np.nan, dtype=np.float32)
            T_spi = np.full(nsec, np.nan, dtype=np.float32)
            R_km = np.full(nsec, np.nan, dtype=np.float32)
            V_sc = np.full((nsec, 3), np.nan, dtype=np.float32)
            spi_qf_g = np.full(nsec, np.nan, dtype=np.float32)

        if spc_t:
            ct = np.concatenate(spc_t)
            cd = np.concatenate(spc_d)
            cv = np.concatenate(spc_v, axis=0)
            cr = np.concatenate(spc_r)
            cscv = np.concatenate(spc_scv, axis=0)
            n_spc = interp_to_grid(ct, cd, t_grid, max_gap_s=120.0)
            V_spc = np.stack([interp_to_grid(ct, cv[:, j], t_grid, max_gap_s=120.0) for j in range(3)], axis=1)
            R_spc = interp_to_grid(ct, cr, t_grid, max_gap_s=600.0)
            Vsc_spc = np.stack([interp_to_grid(ct, cscv[:, j], t_grid, max_gap_s=600.0) for j in range(3)], axis=1)
            # Fill missing R_km / V_sc (especially in E01 where SPI is sparse!)
            miss_r = ~np.isfinite(R_km) & np.isfinite(R_spc)
            R_km[miss_r] = R_spc[miss_r]
            for j in range(3):
                miss_v = ~np.isfinite(V_sc[:, j]) & np.isfinite(Vsc_spc[:, j])
                V_sc[miss_v, j] = Vsc_spc[miss_v, j]
        else:
            n_spc = np.full(nsec, np.nan, dtype=np.float32)
            V_spc = np.full((nsec, 3), np.nan, dtype=np.float32)

        if spe_t:
            pad_sig = interp_to_grid(np.concatenate(spe_t), np.concatenate(spe_sig), t_grid, max_gap_s=120.0)
            pad_e = float(np.nanmedian(spe_e))
        else:
            pad_sig = np.full(nsec, np.nan, dtype=np.float32)
            pad_e = np.nan

        np.savez_compressed(
            out_path,
            enc=np.int32(enc),
            t0=np.float64(t0),
            t_start_core=np.float64(t_start_core),
            t_end_core=np.float64(t_end_core),
            paper_sb_count=np.int32(sb_cnt),
            B=B,
            mag_qf=mag_qf,
            ne_qtn=ne_qtn,
            n_spi=n_spi,
            V_spi=V_spi,
            T_spi=T_spi,
            spi_qf=spi_qf_g,
            n_spc=n_spc,
            V_spc=V_spc,
            R_km=R_km,
            V_sc=V_sc,
            pad_sig=pad_sig,
            pad_e=np.float32(pad_e),
        )
        core = (t_grid >= t_start_core) & (t_grid <= t_end_core)
        sz = os.path.getsize(out_path) / 1e6
        print(f"  saved {out_path} ({sz:.1f} MB) in {time.time()-te0:.1f}s | "
              f"B={np.mean(np.isfinite(B[core,0])):.2f} QTN={np.mean(np.isfinite(ne_qtn[core])):.2f} "
              f"SPI={np.mean(np.isfinite(V_spi[core,0])):.2f} SPC={np.mean(np.isfinite(V_spc[core,0])):.2f} "
              f"PAD={np.mean(np.isfinite(pad_sig[core])):.2f} (E={pad_e:.1f}eV) "
              f"R={np.nanmin(R_km[core])/6.957e5:.1f}-{np.nanmax(R_km[core])/6.957e5:.1f} Rs", flush=True)

    print(f"All requested encounters done in {time.time()-t_all:.1f}s.", flush=True)

if __name__ == "__main__":
    main()
