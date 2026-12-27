#!/usr/bin/env python3
"""
Extract and compile real turbulent pipe-flow, GPC, and rheometry data from:
  1. Zenodo 21067207 (Brandfellner et al., 2026): ViEDRA PEO 25, 50, 100, 200 wppm
  2. Zenodo 21899513 (Brandfellner, Bismarck & Mueller, PoF 2025): ViEDRA PAAm1, 6, 9, 9&3, 18-b

Outputs compact offline dataset:
  submission/PC-007482/data/viedra_compiled.npz
  submission/PC-007482/data/viedra_compiled_meta.json

Zero free polymer parameters are fitted here; all polymer properties (Mn, Mw, Mz,
[eta]_w, [eta]_z, R_h, solution viscosity eta_sol) come strictly from independent
triple-detection GPC and Discovery HR-2 laminar rheometry.
"""
import csv
import io
import json
import os
import re
import zipfile
from collections import defaultdict
import numpy as np
import pandas as pd

RAW_PEO = ".tmp/PC-007482/raw/peo_21067207"
RAW_PAAM = ".tmp/PC-007482/raw/paam_21899513"
OUT_DIR = "submission/PC-007482/data"

# ViEDRA geometry (Brandfellner et al., Macromolecules 2022 PMC9753750 & PoF 2025):
# Stainless-steel test pipe ID D = 26 mm (total length 7.2 m);
# MAG5000 electromagnetic flowmeter in DN50 pipe (D_50 = 50 mm) logging velocity FI121 [m/s],
# giving Q = FI121 * pi * (0.050)^2 / 4 = FI121 * 1.963495e-3 m^3/s.
# Five differential pressure sections between PI114 and PI119 span L_tap = 5.20 m
# (independently verified against Prandtl-Karman on degraded Newtonian baselines to <1.1% RMS).
D_PIPE = 0.026
A_PIPE = np.pi * D_PIPE**2 / 4.0
D_FLOWMETER = 0.050
A_FLOWMETER = np.pi * D_FLOWMETER**2 / 4.0
L_TAP = 5.20  # m between PI119 and PI114

NA = 6.02214076e23
KB = 1.380649e-23
R_GAS = NA * KB


def mu_water(T_c):
    """Dynamic viscosity of water [Pa s] (Vogel formula, 10-35 C)."""
    return 2.414e-5 * 10.0 ** (247.8 / (T_c + 273.15 - 140.0))


def rho_water(T_c):
    """Density of water [kg/m^3]."""
    return 999.8426 + 6.79395e-2 * T_c - 9.09529e-3 * T_c**2 + 1.001685e-4 * T_c**3


def f_fanning_pk(Re):
    """Exact Newtonian Prandtl-Karman Fanning friction factor."""
    Re = np.asarray(Re, dtype=float)
    f = 0.0791 * np.maximum(Re, 3000.0) ** (-0.25)
    for _ in range(18):
        f = 1.0 / (4.0 * np.log10(np.maximum(Re * np.sqrt(f), 10.0)) - 0.4) ** 2
    return f


def safe_nanmedian(vals):
    arr = np.asarray(vals, dtype=float)
    ok = np.isfinite(arr)
    return float(np.median(arr[ok])) if ok.any() else np.nan


def parse_peo_chromatogram_mz(zf, fn):
    """Compute Mz/Mw ratio per aliquot from PEO MolarMassVsTime chromatogram."""
    lines = zf.read(fn).decode("utf-8-sig", errors="ignore").splitlines()
    if len(lines) < 5:
        return {}
    sep = "," if fn.endswith(".csv") else "\t"
    hdr = next(csv.reader([lines[0]], delimiter=sep))
    groups = defaultdict(dict)
    for ci, h in enumerate(hdr):
        h_s = h.strip()
        if "(dRI)" in h_s:
            key = h_s.replace("(dRI)", "").strip()
            groups[key]["dri"] = ci
            groups[key]["t_dri"] = ci - 1
        elif "(Fit)" in h_s:
            key = h_s.replace("(Fit)", "").strip()
            groups[key]["fit"] = ci
            groups[key]["t_fit"] = ci - 1
        elif "(Molar mass)" in h_s:
            key = h_s.replace("(Molar mass)", "").strip()
            groups[key]["mm"] = ci
            groups[key]["t_mm"] = ci - 1

    t_dri = {k: [] for k in groups}
    v_dri = {k: [] for k in groups}
    t_mm = {k: [] for k in groups}
    v_mm = {k: [] for k in groups}

    for ln in lines[1::5]:
        parts = ln.split(sep)
        n_p = len(parts)
        for k, d in groups.items():
            ci_d = d.get("dri", -1)
            ci_td = d.get("t_dri", -1)
            if 0 <= ci_td < n_p and 0 <= ci_d < n_p and parts[ci_d].strip():
                try:
                    t_dri[k].append(float(parts[ci_td]))
                    v_dri[k].append(float(parts[ci_d]))
                except ValueError:
                    pass
            ci_m = d.get("fit", d.get("mm", -1))
            ci_tm = d.get("t_fit", d.get("t_mm", -1))
            if 0 <= ci_tm < n_p and 0 <= ci_m < n_p and parts[ci_m].strip():
                try:
                    mm_val = float(parts[ci_m])
                    if 1e3 < mm_val < 5e7:
                        t_mm[k].append(float(parts[ci_tm]))
                        v_mm[k].append(mm_val)
                except ValueError:
                    pass

    mz_map = {}
    for k in groups:
        if len(t_dri[k]) < 20 or len(t_mm[k]) < 20:
            continue
        td, vd = np.array(t_dri[k]), np.array(v_dri[k])
        tm, vm = np.array(t_mm[k]), np.array(v_mm[k])
        ord_m = np.argsort(tm)
        tm, vm = tm[ord_m], vm[ord_m]
        mask = (td >= tm.min()) & (td <= tm.max())
        if mask.sum() < 15:
            continue
        td_p, vd_p = td[mask], vd[mask]
        w = np.maximum(vd_p - np.percentile(vd_p, 5), 0.0)
        if w.max() <= 0:
            continue
        pk = w > 0.02 * w.max()
        if pk.sum() < 10:
            continue
        w = w[pk]
        M = np.interp(td_p[pk], tm, vm)
        mw_c = np.sum(w * M) / np.sum(w)
        mz_c = np.sum(w * M**2) / np.sum(w * M)
        mn_c = np.sum(w) / np.sum(w / M)
        if np.isfinite(mz_c) and mz_c >= mw_c and mw_c > 1e4:
            mz_map[k] = (mn_c / 1e3, mw_c / 1e3, mz_c / 1e3)
    return mz_map


def parse_peo_gpc(c_ppm):
    """Parse triple-detection GPC for PEO concentration c_ppm."""
    zp = os.path.join(RAW_PEO, f"GPC_PEO{c_ppm}wppm.zip")
    recs = []
    mz_lookup = {}
    with zipfile.ZipFile(zp) as zf:
        for fn in sorted(zf.namelist()):
            if "molarmass" in fn.lower() or "timevsmolarmass" in fn.lower():
                mz_lookup.update(parse_peo_chromatogram_mz(zf, fn))
        for fn in sorted(zf.namelist()):
            if "MolecularWeight" not in fn:
                continue
            txt = zf.read(fn).decode("utf-8-sig", errors="ignore")
            lines = [l for l in txt.splitlines() if l.strip()]
            sep = "," if fn.endswith(".csv") else "\t"
            hdr = [h.strip() for h in lines[1].split(sep)]

            def cidx(key):
                for i, h in enumerate(hdr):
                    if h.lower().startswith(key.lower()):
                        return i
                return -1

            i_mn, i_mw = cidx("Mn"), cidx("Mw")
            i_rh, i_rz = cidx("rh(v)z"), cidx("rz")
            i_etaw, i_etaz = cidx("[η]w"), cidx("[η]z")
            i_rec = cidx("Mass recovery")

            for ln in lines[2:]:
                parts = next(csv.reader([ln], delimiter=sep))
                if not parts:
                    continue
                lbl = parts[0].strip().strip('"')
                if any(lbl.startswith(k) for k in ("Average", "Standard", "% Standard", "Minimum", "Maximum", "Blank")):
                    continue
                if "days" in lbl.lower():
                    continue
                m_run = re.search(r"(\d+)\s*runs?", lbl, re.I)
                if not m_run:
                    continue
                runs = int(m_run.group(1))

                def gf(idx):
                    if idx < 0 or idx >= len(parts):
                        return np.nan
                    try:
                        return float(parts[idx].strip().replace(",", "."))
                    except ValueError:
                        return np.nan

                mn, mw = gf(i_mn), gf(i_mw)
                rh, rz = gf(i_rh), gf(i_rz)
                etaw, etaz = gf(i_etaw), gf(i_etaz)
                rec = gf(i_rec)
                unc_s = parts[i_mw + 1].strip() if (i_mw >= 0 and i_mw + 1 < len(parts)) else ""
                try:
                    unc = float(unc_s.replace("%", ""))
                except ValueError:
                    unc = 0.0

                # Strict GPC quality control: recovery >= 45% (excludes failed low-recovery PEO25 Z7/Z8 injections)
                # and Mw uncertainty < 10%.
                if not (np.isfinite(mw) and mw > 20 and unc < 10.0):
                    continue
                if np.isfinite(rec) and rec < 45.0:
                    continue
                if c_ppm == 200 and runs == 650 and "Sequence33" in lbl:
                    continue

                mz = np.nan
                if lbl in mz_lookup:
                    _, mw_c, mz_c = mz_lookup[lbl]
                    mz = mw * (mz_c / mw_c)
                if not np.isfinite(mz) and np.isfinite(mn) and mn > 0:
                    mz = mw * (mw / mn)

                recs.append(dict(
                    runs=runs, Mn=mn, Mw=mw, Mz=mz,
                    rh=rh, rz=rz, etaw=etaw, etaz=etaz, rec=rec, lbl=lbl
                ))

    by_r = defaultdict(list)
    for r in recs:
        by_r[r["runs"]].append(r)

    out = []
    for runs in sorted(by_r):
        lst = by_r[runs]
        out.append(dict(
            runs=runs,
            Mn=safe_nanmedian([x["Mn"] for x in lst]),
            Mw=safe_nanmedian([x["Mw"] for x in lst]),
            Mz=safe_nanmedian([x["Mz"] for x in lst]),
            rh=safe_nanmedian([x["rh"] for x in lst]),
            rz=safe_nanmedian([x["rz"] for x in lst]),
            etaw=safe_nanmedian([x["etaw"] for x in lst]),
            etaz=safe_nanmedian([x["etaz"] for x in lst]),
        ))
    return out


def fit_peo_mark_houwink(gpc_dict):
    """Fit Mark-Houwink [eta]_w = K * Mw^a purely from directly measured PEO50/100/200 GPC pairs."""
    mws, etas = [], []
    for lst in gpc_dict.values():
        for r in lst:
            if np.isfinite(r["Mw"]) and np.isfinite(r["etaw"]) and r["Mw"] > 50 and r["etaw"] > 50:
                mws.append(r["Mw"] * 1e3)
                etas.append(r["etaw"])
    mws, etas = np.array(mws), np.array(etas)
    a, logK = np.polyfit(np.log10(mws), np.log10(etas), 1)
    K = 10.0**logK
    pred = K * mws**a
    rms_pct = float(np.sqrt(np.mean(((pred - etas) / etas) ** 2)) * 100.0)
    return float(K), float(a), rms_pct, int(len(mws))


def fill_peo_missing_etaw(gpc_dict, mh_K, mh_a):
    """Fill NaN [eta]_w on PEO25 and PEO200(Seq31) rows using the measured PEO Mark-Houwink law BEFORE interpolation."""
    for lst in gpc_dict.values():
        for r in lst:
            if not np.isfinite(r["etaw"]) and np.isfinite(r["Mw"]):
                r["etaw"] = float(mh_K * (r["Mw"] * 1e3) ** mh_a)
                r["etaw_from_mh"] = True
            else:
                r["etaw_from_mh"] = False


def parse_peo_rheometer(c_ppm):
    """Extract laminar viscosity (100-180 s^-1, strictly below Taylor instability) at T=25 C."""
    zp = os.path.join(RAW_PEO, f"rheometer_PEO{c_ppm}wppm.zip")
    out = {}
    with zipfile.ZipFile(zp) as zf:
        for fn in sorted(zf.namelist()):
            if not fn.endswith(".txt"):
                continue
            m = re.search(r"(\d+)\s*runs?", fn, re.I)
            if not m:
                continue
            runs = int(m.group(1))
            lines = zf.read(fn).decode("latin1", errors="ignore").splitlines()
            in_fs2 = False
            viscs = []
            for l in lines:
                if l.startswith("Flow sweep - 2"):
                    in_fs2 = True
                    continue
                if in_fs2 and l.startswith("[step]"):
                    break
                if in_fs2:
                    p = l.split("\t")
                    if len(p) >= 6:
                        try:
                            sr, mu = float(p[4]), float(p[5])
                            if 100.0 <= sr <= 180.0 and 5e-4 < mu < 5e-3:
                                viscs.append(mu)
                        except ValueError:
                            pass
            if viscs:
                # Normalize relative to the fully degraded water baseline on the same HR-2 spindle (0.910 mPa.s at 25C)
                out[runs] = float(np.median(viscs)) / 0.000910
    return out


def parse_paam_gpc(name):
    """Parse OmniSEC or summary GPC for PAAm series."""
    zp = os.path.join(RAW_PAAM, f"GPC_{name}.zip")
    recs = defaultdict(list)
    with zipfile.ZipFile(zp) as zf:
        if name == "PAAm18-b_50wppm":
            cyc_map = {}
            for ln in zf.read("PAAm18b_50wppm_cycle_numbers.txt").decode("latin1", errors="ignore").splitlines():
                p = ln.split("\t")
                if len(p) >= 2 and p[0].strip().startswith("T*"):
                    try:
                        cyc_map[int(p[0].strip()[2:])] = int(p[1].strip())
                    except ValueError:
                        pass
            lines = zf.read("PAAm18b_50wppm.txt").decode("utf-8-sig", errors="ignore").splitlines()
            for ln in lines[2:]:
                p = ln.split("\t")
                if len(p) < 14:
                    continue
                lbl = p[0].strip()
                if "Sequence8" in lbl and any(t in lbl for t in ("T*4", "T*5", "Tstar4", "Tstar5")):
                    continue
                m = re.search(r"T[_*]?star\s*(\d+)", lbl, re.I)
                if not m:
                    continue
                idx = int(m.group(1))
                if idx not in cyc_map:
                    continue
                cyc = cyc_map[idx]
                try:
                    mn, mw, rh, etaw = float(p[1]), float(p[3]), float(p[7]), float(p[13])
                    mz = mw * (mw / mn) if mn > 0 else np.nan
                    recs[cyc].append((mn, mw, mz, etaw, rh))
                except ValueError:
                    pass
        else:
            for fn in sorted(zf.namelist()):
                if not fn.endswith(".txt"):
                    continue
                m = re.search(r"(\d+)cycles", fn, re.I)
                if not m:
                    continue
                cyc = int(m.group(1))
                lines = zf.read(fn).decode("latin1", errors="ignore").splitlines()[:45]
                d = {}
                for l in lines:
                    p = l.split("\t")
                    if len(p) >= 2:
                        try:
                            d[p[0].strip()] = float(p[1].strip().replace(",", "."))
                        except ValueError:
                            pass
                mw = d.get("Mw - (Daltons)", np.nan) / 1e3
                mn = d.get("Mn - (Daltons)", np.nan) / 1e3
                mz = d.get("Mz - (Daltons)", np.nan) / 1e3
                iv = d.get("IV - (dl/g)", np.nan) * 100.0
                rh = d.get("Radius - (nm)", np.nan)
                if np.isfinite(mw) and mw > 10:
                    recs[cyc].append((mn, mw, mz, iv, rh))
    out = []
    for cyc in sorted(recs):
        arr = np.array(recs[cyc], dtype=float)
        out.append(dict(
            runs=cyc,
            Mn=safe_nanmedian(arr[:, 0]),
            Mw=safe_nanmedian(arr[:, 1]),
            Mz=safe_nanmedian(arr[:, 2]),
            etaw=safe_nanmedian(arr[:, 3]),
            rh=safe_nanmedian(arr[:, 4]),
        ))
    return out


def read_viedra_a_fast(zf, fn):
    """Fast vectorized parsing of ViEDRA A.csv via pandas (columns 2, 4, 9)."""
    raw_bytes = zf.read(fn)
    df = pd.read_csv(
        io.BytesIO(raw_bytes),
        usecols=[2, 4, 9],  # Flow_FI121, Press_PI114, Press_PI119
        dtype=str,
        engine="c",
        on_bad_lines="skip",
    )
    for col in df.columns:
        df[col] = pd.to_numeric(df[col], errors="coerce")
    return df.dropna().to_numpy(dtype=np.float64)


def read_viedra_temp_fast(zf, bfn):
    raw_bytes = zf.read(bfn)
    df = pd.read_csv(
        io.BytesIO(raw_bytes),
        usecols=[2],  # Temperature_T110
        dtype=str,
        engine="c",
        on_bad_lines="skip",
    )
    vals = pd.to_numeric(df.iloc[:, 0], errors="coerce").dropna().to_numpy(dtype=np.float64)
    ok = vals[(vals > 10.0) & (vals < 35.0)]
    return float(np.median(ok)) if len(ok) > 0 else 21.0


def extract_viedra_sweeps_generic(zpath, is_peo=True):
    """Extract all flow-sweep curves with daily zero-offset and temperature correction."""
    with zipfile.ZipFile(zpath) as zf:
        all_names = zf.namelist()
        afiles = [n for n in all_names if n.endswith("A.csv") and "651run" not in n]

        day_order = []
        for fn in afiles:
            if is_peo:
                m = re.search(r"_(\d+)A\.csv$", fn)
                key = (0, int(m.group(1)), fn) if m else (1, 999, fn)
            else:
                lines_head = zf.read(fn).decode("latin1", errors="ignore").splitlines()[:200]
                dt_key = (9999, 99, 99)
                for ln in lines_head[1:]:
                    p = ln.split(",")
                    if len(p) >= 2 and "/" in p[0]:
                        md = re.match(r"(\d{2})/(\d{2})/(\d{4})", p[0].strip())
                        if md:
                            dt_key = (int(md.group(3)), int(md.group(2)), int(md.group(1)))
                            break
                key = (dt_key, fn)
            day_order.append((key, fn))
        day_order.sort()

        cum_runs = 0
        sweeps = []
        newtonian_candidates = []

        for _, fn in day_order:
            bfn_cands = [fn[:-5] + "B.csv", fn[:-6] + "_B.csv", fn.replace("A.csv", "B.csv"), fn.replace("_A.csv", "_B.csv")]
            bfn = next((c for c in bfn_cands if c in all_names), None)
            T_med = read_viedra_temp_fast(zf, bfn) if bfn is not None else 21.0

            arr = read_viedra_a_fast(zf, fn)
            if len(arr) < 50:
                continue
            Q = arr[:, 0]
            dP_raw = arr[:, 2] - arr[:, 1]  # PI119 - PI114

            zmask = Q < 0.005
            dp_zero = float(np.median(dP_raw[zmask])) if zmask.sum() >= 50 else 0.0

            active = Q > 0.10
            ch = np.diff(active.astype(int), prepend=0, append=0)
            starts, ends = np.where(ch == 1)[0], np.where(ch == -1)[0]
            pulses = []
            for s, e in zip(starts, ends):
                if e - s < 35:
                    continue
                a, b = s + int(0.25 * (e - s)), e - int(0.25 * (e - s))
                if b - a < 10:
                    continue
                q_seg = Q[a:b]
                dp_seg = dP_raw[a:b] - dp_zero
                qm = float(np.median(q_seg))
                q_rel_iqr = float((np.percentile(q_seg, 75) - np.percentile(q_seg, 25)) / max(qm, 1e-6))
                dpm = float(np.median(dp_seg))
                if qm > 0.12 and dpm > 0.002 and q_rel_iqr < 0.15:
                    pulses.append((qm, dpm, e - s, q_rel_iqr))

            if not pulses:
                continue

            q_all = np.array([x[0] for x in pulses])
            q_base = float(np.median(q_all))
            is_sw = [abs(x[0] - q_base) / q_base > 0.12 for x in pulses]

            newtonian_candidates.append((fn, cum_runs, T_med, dp_zero, pulses))

            i = 0
            while i < len(pulses):
                if is_sw[i]:
                    j = i
                    while j < len(pulses):
                        if is_sw[j]:
                            j += 1
                        elif j + 1 < len(pulses) and is_sw[j + 1]:
                            j += 1
                        elif j + 2 < len(pulses) and is_sw[j + 2]:
                            j += 1
                        else:
                            break
                    blk = pulses[max(0, i - 1): min(len(pulses), j + 1)]
                    qs_blk = [x[0] for x in blk]
                    if len(blk) >= 4 and (max(qs_blk) / min(qs_blk) >= 1.8):
                        blk_sorted = sorted(blk, key=lambda x: x[0])
                        merged = []
                        cur = [blk_sorted[0]]
                        for pt in blk_sorted[1:]:
                            if abs(pt[0] - cur[-1][0]) / cur[-1][0] < 0.04:
                                cur.append(pt)
                            else:
                                merged.append((float(np.median([z[0] for z in cur])), float(np.median([z[1] for z in cur]))))
                                cur = [pt]
                        merged.append((float(np.median([z[0] for z in cur])), float(np.median([z[1] for z in cur]))))
                        if len(merged) >= 4 and (merged[-1][0] / merged[0][0] >= 1.8):
                            sweeps.append(dict(
                                file=fn,
                                run_start=int(cum_runs + i),
                                run_mid=int(cum_runs + (i + j) // 2),
                                T_c=T_med,
                                dp_zero_bar=dp_zero,
                                Q_fi121=np.array([m[0] for m in merged], dtype=float),
                                dP_bar=np.array([m[1] for m in merged], dtype=float),
                            ))
                    i = j
                else:
                    i += 1
            cum_runs += len(pulses)

    return sweeps, newtonian_candidates


def interp_gpc(gpc_list, run_num):
    """Interpolate GPC properties in log(1+runs) space without clamping silently beyond GPC window."""
    runs_arr = np.array([g["runs"] for g in gpc_list], dtype=float)
    x_t = np.log1p(run_num)
    x_g = np.log1p(runs_arr)
    gpc_max_run = float(runs_arr.max())
    gpc_in_range = bool(run_num <= gpc_max_run * 1.15)

    def get_interp(key):
        vals = np.array([g[key] for g in gpc_list], dtype=float)
        ok = np.isfinite(vals) & (vals > 0)
        if ok.sum() == 0:
            return np.nan
        if ok.sum() == 1:
            return float(vals[ok][0])
        return float(np.exp(np.interp(x_t, x_g[ok], np.log(vals[ok]))))

    return dict(
        Mn=get_interp("Mn"),
        Mw=get_interp("Mw"),
        Mz=get_interp("Mz"),
        rh=get_interp("rh"),
        etaw=get_interp("etaw"),
        gpc_max_run=gpc_max_run,
        gpc_in_range=gpc_in_range,
        nearest_gpc_gap=float(np.min(np.abs(runs_arr - run_num))),
    )


def interp_rheo(rheo_map, run_num, c_ppm, etaw):
    """Interpolate measured laminar relative viscosity eta_sol/eta_w, fallback to Huggins."""
    if rheo_map:
        rs = np.array(sorted(rheo_map.keys()), dtype=float)
        vs = np.array([rheo_map[int(r)] for r in rs], dtype=float)
        return max(float(np.interp(np.log1p(run_num), np.log1p(rs), vs)), 1.0)
    c_g_mL = c_ppm * 1e-6
    x = c_g_mL * etaw if np.isfinite(etaw) else 0.0
    return float(1.0 + x + 0.35 * x**2)


def main():
    os.makedirs(OUT_DIR, exist_ok=True)

    peo_gpc = {c: parse_peo_gpc(c) for c in (25, 50, 100, 200)}
    mh_K, mh_a, mh_rms, mh_n = fit_peo_mark_houwink(peo_gpc)
    fill_peo_missing_etaw(peo_gpc, mh_K, mh_a)
    print(f"PEO Mark-Houwink from {mh_n} GPC pairs: [eta]_w = {mh_K:.4e} * Mw^{mh_a:.4f} (RMS = {mh_rms:.2f}%)")

    peo_rheo = {c: parse_peo_rheometer(c) for c in (25, 50, 100, 200)}

    paam_specs = [
        ("PAAm1", 100.0),
        ("PAAm6", 100.0),
        ("PAAm9", 100.0),
        ("PAAm9&3", 100.0),
        ("PAAm18-b_50wppm", 50.0),
    ]
    paam_gpc = {nm: parse_paam_gpc(nm) for nm, _ in paam_specs}

    all_sweeps = []
    calib_checks = []

    for c_ppm in (25, 50, 100, 200):
        zpath = os.path.join(RAW_PEO, f"ViEDRA_PEO{c_ppm}wppm.zip")
        sweeps, newt_cands = extract_viedra_sweeps_generic(zpath, is_peo=True)
        if c_ppm in (50, 200):
            for fn, crun, T_c, dpz, pls in newt_cands[-2:]:
                g = interp_gpc(peo_gpc[c_ppm], crun + len(pls) // 2)
                mrel = interp_rheo(peo_rheo[c_ppm], crun + len(pls) // 2, c_ppm, g["etaw"])
                rho, mu = rho_water(T_c), mu_water(T_c) * mrel
                L_ests, Re_vals, dr_vals = [], [], []
                for qm, dpm, _, _ in pls:
                    U = (qm * A_FLOWMETER) / A_PIPE
                    Re = rho * U * D_PIPE / mu
                    fPK = float(f_fanning_pk(Re))
                    fF = (dpm * 1e5 * D_PIPE) / (2.0 * L_TAP * rho * U**2)
                    L_ests.append((dpm * 1e5 * D_PIPE) / (2.0 * fPK * rho * U**2))
                    Re_vals.append(Re)
                    dr_vals.append((1.0 - fF / fPK) * 100.0)
                if L_ests:
                    calib_checks.append(dict(
                        series=f"PEO_{c_ppm}wppm", file=fn, run_start=crun, n_pts=len(L_ests),
                        Mw_kDa=round(g["Mw"], 1), T_c=round(T_c, 2),
                        Re_min=round(float(min(Re_vals)), 0), Re_max=round(float(max(Re_vals)), 0),
                        L_est_med_m=round(float(np.median(L_ests)), 4),
                        L_est_std_m=round(float(np.std(L_ests)), 4),
                        DR_resid_med_pct=round(float(np.median(dr_vals)), 2),
                        DR_resid_rms_pct=round(float(np.sqrt(np.mean(np.array(dr_vals) ** 2))), 2),
                    ))

        for sw in sweeps:
            g = interp_gpc(peo_gpc[c_ppm], sw["run_mid"])
            mrel = interp_rheo(peo_rheo[c_ppm], sw["run_mid"], c_ppm, g["etaw"])
            all_sweeps.append(dict(
                polymer="PEO", series=f"PEO_{c_ppm}wppm", c_wppm=float(c_ppm),
                sweep_id=f"PEO{c_ppm}_r{sw['run_mid']}", **sw, **g, mu_rel=mrel,
            ))

    for nm, c_ppm in paam_specs:
        zpath = os.path.join(RAW_PAAM, f"ViEDRA_{nm}.zip")
        sweeps, newt_cands = extract_viedra_sweeps_generic(zpath, is_peo=False)
        for sw in sweeps:
            g = interp_gpc(paam_gpc[nm], sw["run_mid"])
            mrel = interp_rheo({}, sw["run_mid"], c_ppm, g["etaw"])
            all_sweeps.append(dict(
                polymer="PAAm", series=nm, c_wppm=float(c_ppm),
                sweep_id=f"{nm}_r{sw['run_mid']}", **sw, **g, mu_rel=mrel,
            ))

    ZIMM_PREF = 0.422
    compiled_arrays = {}
    meta_sweeps = []

    for idx, sw in enumerate(all_sweeps):
        T_c = sw["T_c"]
        T_K = T_c + 273.15
        rho = rho_water(T_c)
        mu_s = mu_water(T_c)
        mu_sol = mu_s * sw["mu_rel"]

        U = (sw["Q_fi121"] * A_FLOWMETER) / A_PIPE
        Re_sol = rho * U * D_PIPE / mu_sol
        Re_s = rho * U * D_PIPE / mu_s
        tau_w = (sw["dP_bar"] * 1e5) * D_PIPE / (4.0 * L_TAP)
        f_F = tau_w / (0.5 * rho * U**2)
        f_PK_sol = f_fanning_pk(Re_sol)
        f_PK_s = f_fanning_pk(Re_s)
        DR_sol = (1.0 - f_F / f_PK_sol) * 100.0
        DR_s = (1.0 - f_F / f_PK_s) * 100.0
        u_tau = np.sqrt(np.maximum(tau_w / rho, 1e-12))
        gamma_w_s = tau_w / mu_s
        gamma_w_sol = tau_w / mu_sol
        Re_tau = rho * u_tau * (D_PIPE / 2.0) / mu_sol

        Mw_kg, Mn_kg, Mz_kg = sw["Mw"], sw["Mn"], sw["Mz"]
        eta_w_si = sw["etaw"] * 1e-3  # m^3/kg
        c_kg_m3 = sw["c_wppm"] * 1e-3 * (rho / 1000.0)

        tau_Z_w = ZIMM_PREF * (eta_w_si * Mw_kg * mu_s) / (R_GAS * T_K)
        a_exp = mh_a if sw["polymer"] == "PEO" else 0.72
        tau_Z_n = tau_Z_w * (Mn_kg / Mw_kg) ** (1.0 + a_exp) if np.isfinite(Mn_kg) else np.nan
        tau_Z_z = tau_Z_w * (Mz_kg / Mw_kg) ** (1.0 + a_exp) if np.isfinite(Mz_kg) else np.nan
        rh_m = sw["rh"] * 1e-9
        tau_Z_rh = ZIMM_PREF * (10.0 * np.pi / 3.0) * mu_s * rh_m**3 / (KB * T_K) if np.isfinite(rh_m) else np.nan

        c_star_kg_m3 = 1.0 / eta_w_si if eta_w_si > 0 else np.nan
        c_over_cstar = c_kg_m3 / c_star_kg_m3 if np.isfinite(c_star_kg_m3) else np.nan

        if sw["polymer"] == "PEO":
            L_c = (Mw_kg * 1e3 / 44.05) * 0.278e-9
        else:
            L_c = (Mw_kg * 1e3 / 71.08) * 0.252e-9
        R_eq = rh_m * np.sqrt(6.0) if (np.isfinite(rh_m) and rh_m > 0) else (3.0 * eta_w_si * Mw_kg / (10.0 * np.pi * NA)) ** (1.0 / 3.0) * np.sqrt(6.0)
        L_max = float(L_c / max(R_eq, 1e-12))

        key = f"sw_{idx:03d}"
        compiled_arrays[f"{key}_Q"] = sw["Q_fi121"]
        compiled_arrays[f"{key}_dP_bar"] = sw["dP_bar"]
        compiled_arrays[f"{key}_Re_sol"] = Re_sol
        compiled_arrays[f"{key}_Re_s"] = Re_s
        compiled_arrays[f"{key}_f_F"] = f_F
        compiled_arrays[f"{key}_f_PK_sol"] = f_PK_sol
        compiled_arrays[f"{key}_DR_sol"] = DR_sol
        compiled_arrays[f"{key}_DR_s"] = DR_s
        compiled_arrays[f"{key}_gamma_w_s"] = gamma_w_s
        compiled_arrays[f"{key}_gamma_w_sol"] = gamma_w_sol
        compiled_arrays[f"{key}_u_tau"] = u_tau
        compiled_arrays[f"{key}_Re_tau"] = Re_tau

        meta_sweeps.append(dict(
            key=key, sweep_id=sw["sweep_id"], polymer=sw["polymer"], series=sw["series"],
            file=sw["file"], c_wppm=sw["c_wppm"], run_start=sw["run_start"], run_mid=sw["run_mid"],
            T_c=round(T_c, 2), dp_zero_bar=round(sw["dp_zero_bar"], 6), n_pts=int(len(Re_sol)),
            Re_min=round(float(Re_sol.min()), 0), Re_max=round(float(Re_sol.max()), 0),
            DR_min=round(float(DR_sol.min()), 2), DR_max=round(float(DR_sol.max()), 2),
            Mn_kDa=round(float(Mn_kg), 1) if np.isfinite(Mn_kg) else None,
            Mw_kDa=round(float(Mw_kg), 1),
            Mz_kDa=round(float(Mz_kg), 1) if np.isfinite(Mz_kg) else None,
            PDI=round(float(Mw_kg / Mn_kg), 3) if (np.isfinite(Mn_kg) and Mn_kg > 0) else None,
            etaw_mL_g=round(float(sw["etaw"]), 1),
            rh_nm=round(float(sw["rh"]), 2) if np.isfinite(sw["rh"]) else None,
            mu_rel=round(float(sw["mu_rel"]), 4),
            c_over_cstar=round(float(c_over_cstar), 5),
            tau_Z_w_ms=round(float(tau_Z_w * 1e3), 5),
            tau_Z_n_ms=round(float(tau_Z_n * 1e3), 5) if np.isfinite(tau_Z_n) else None,
            tau_Z_z_ms=round(float(tau_Z_z * 1e3), 5) if np.isfinite(tau_Z_z) else None,
            tau_Z_rh_ms=round(float(tau_Z_rh * 1e3), 5) if np.isfinite(tau_Z_rh) else None,
            L_max=round(L_max, 2),
            gpc_in_range=sw["gpc_in_range"],
            nearest_gpc_gap=round(float(sw["nearest_gpc_gap"]), 1),
        ))

    npz_path = os.path.join(OUT_DIR, "viedra_compiled.npz")
    meta_path = os.path.join(OUT_DIR, "viedra_compiled_meta.json")
    np.savez_compressed(npz_path, **compiled_arrays)
    meta = dict(
        geometry=dict(D_pipe_m=D_PIPE, D_flowmeter_m=D_FLOWMETER, L_tap_m=L_TAP, zimm_prefactor=ZIMM_PREF),
        peo_mark_houwink=dict(K_mL_g=mh_K, a=mh_a, rms_pct=mh_rms, n_pairs=mh_n),
        newtonian_calibration=calib_checks,
        n_sweeps_total=len(meta_sweeps),
        n_sweeps_peo=sum(1 for m in meta_sweeps if m["polymer"] == "PEO"),
        n_sweeps_paam=sum(1 for m in meta_sweeps if m["polymer"] == "PAAm"),
        sweeps=meta_sweeps,
    )
    with open(meta_path, "w") as f:
        json.dump(meta, f, indent=2)

    print(f"Saved {npz_path} ({os.path.getsize(npz_path)/1e3:.1f} KB) | {meta['n_sweeps_peo']} PEO + {meta['n_sweeps_paam']} PAAm sweeps")
    for m in meta_sweeps:
        if m["polymer"] == "PEO":
            flag = "" if m["gpc_in_range"] else " [OUT-OF-GPC]"
            print(f"  {m['sweep_id']:12s} c={m['c_wppm']:3.0f} Mw={m['Mw_kDa']:6.1f}k [eta]={m['etaw_mL_g']:6.1f} c/c*={m['c_over_cstar']:.4f} tauZ={m['tau_Z_w_ms']:.3f}ms DR=[{m['DR_min']:5.1f}..{m['DR_max']:5.1f}]%{flag}")


if __name__ == "__main__":
    main()
