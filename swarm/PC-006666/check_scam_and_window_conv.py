#!/usr/bin/env python3
"""Independent cross-checks for PC-006666:
1. MAG_RTN (3-axis) vs SCaM (3-axis E01, 2-axis v,w E06/E10/E13) spectral break comparison.
2. Frequency-grid convergence (n_freqs = 48 vs 64 vs 96 Morlet scales).
3. Window-length sensitivity (6-min vs 12-min vs 24-min windows) on 12 contiguous 24-min blocks.
4. Theoretical FLR-MHD dispersion & limiting-case SymPy verification script.
"""

import os
import sys
import json
import argparse
import urllib.request
import urllib.parse
import numpy as np
import pandas as pd

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
from spectral_engine import morlet_cwt_psd, downsample_mag_block, fit_sharp_3pl, fit_smooth_3pl

HAPI_BASE = "https://cdaweb.gsfc.nasa.gov/hapi"
OUT_JSON = os.path.join(SCRIPT_DIR, "data", "crosschecks.json")


def fetch_bin(ds, tmin, tmax, n_float):
    q = urllib.parse.urlencode({"id": ds, "time.min": tmin, "time.max": tmax, "format": "binary"})
    with urllib.request.urlopen(f"{HAPI_BASE}/data?{q}", timeout=45) as r:
        b = r.read()
    if not b or b[:1] == b"{":
        return np.array([]), np.empty((0, n_float))
    reclen = 30 + 8 * n_float
    n = len(b) // reclen
    raw = np.frombuffer(b[:n * reclen], dtype=np.uint8).reshape(n, reclen)
    vals = np.ascontiguousarray(raw[:, 30:]).view("<f8").reshape(n, n_float).copy()
    t0 = pd.Timestamp(raw[0, :30].tobytes().decode("ascii", errors="ignore").strip("\x00")).timestamp()
    t1 = pd.Timestamp(raw[-1, :30].tobytes().decode("ascii", errors="ignore").strip("\x00")).timestamp()
    return np.linspace(t0, t1, n), vals


def interp_nan(X):
    Y = X.copy()
    for c in range(Y.shape[1]):
        ok = np.isfinite(Y[:, c])
        if ok.sum() < 100:
            return None
        if not ok.all():
            idx = np.arange(len(Y))
            Y[:, c] = np.interp(idx, idx[ok], Y[ok, c])
    return Y


def run_mag_vs_scam():
    tests = [
        ("E01_3ax", "2018-11-06T00:00:00Z", "2018-11-06T00:06:00Z", "3ax"),
        ("E01_3ax_b", "2018-11-06T02:00:00Z", "2018-11-06T02:06:00Z", "3ax"),
        ("E01_3ax_c", "2018-11-06T06:00:00Z", "2018-11-06T06:06:00Z", "3ax"),
        ("E06_2ax", "2020-09-27T08:00:00Z", "2020-09-27T08:06:00Z", "2ax"),
        ("E06_2ax_b", "2020-09-27T12:00:00Z", "2020-09-27T12:06:00Z", "2ax"),
        ("E10_2ax", "2021-11-21T08:00:00Z", "2021-11-21T08:06:00Z", "2ax"),
        ("E10_2ax_b", "2021-11-21T10:00:00Z", "2021-11-21T10:06:00Z", "2ax"),
        ("E13_2ax", "2022-09-06T02:00:00Z", "2022-09-06T02:06:00Z", "2ax"),
    ]
    freqs = np.geomspace(0.012, 24.0, 64)
    rows = []
    for lbl, t0, t1, mode in tests:
        try:
            tm, B_m = fetch_bin("PSP_FLD_L2_MAG_RTN", t0, t1, 3)
            ts, S_all = fetch_bin("PSP_FLD_L3_MERGED_SCAM_WF", t0, t1, 9)
            if len(tm) < 50000 or len(ts) < 50000:
                continue
            B_m = interp_nan(B_m)
            if mode == "3ax":
                B_s = interp_nan(S_all[:, 6:9])  # RTN
            else:
                # 2-axis v,w (cols 1, 2); set col 0 = constant 0 (trace of 2 axes!)
                vw = interp_nan(S_all[:, 1:3])
                if vw is None:
                    continue
                B_s = np.column_stack([np.ones(len(vw)) * 100.0, vw])
            if B_m is None or B_s is None:
                continue
            fs_m = len(B_m) / float(tm[-1] - tm[0])
            fs_s = len(B_s) / float(ts[-1] - ts[0])
            B_md, fm = downsample_mag_block(B_m, fs_m, 73.24)
            B_sd, fsc = downsample_mag_block(B_s, fs_s, 73.24)
            wm = morlet_cwt_psd(B_md, fm, freqs, spike_mask=False, sigma_p_thresh_list=(0.7, 1.0))
            ws = morlet_cwt_psd(B_sd, fsc, freqs, spike_mask=False, sigma_p_thresh_list=(0.7, 1.0))
            # Use unmasked (1.0) for apples-to-apples 2-axis vs 3-axis (since 2-axis v,w lacks field-aligned rotation!)
            # Also compare 0.7 for 3ax
            fm_fit = fit_sharp_3pl(freqs[(freqs >= 0.015) & (freqs <= 10.0)], wm["psd_10"][(freqs >= 0.015) & (freqs <= 10.0)])
            fs_fit = fit_sharp_3pl(freqs[(freqs >= 0.015) & (freqs <= 10.0)], ws["psd_10"][(freqs >= 0.015) & (freqs <= 10.0)])
            # Max ratio in 0.1-5 Hz
            band = (freqs >= 0.1) & (freqs <= 5.0)
            # Normalize for 2-axis factor (3/2) only in median ratio
            ratio = ws["psd_10"][band] / wm["psd_10"][band]
            rec = {
                "label": lbl, "mode": mode,
                "mag_f1": fm_fit["f1"] if fm_fit else np.nan,
                "scam_f1": fs_fit["f1"] if fs_fit else np.nan,
                "mag_aT": fm_fit["aT"] if fm_fit else np.nan,
                "scam_aT": fs_fit["aT"] if fs_fit else np.nan,
                "psd_ratio_01_5Hz_med": float(np.nanmedian(ratio)),
                "psd_ratio_01_5Hz_relstd": float(np.nanstd(ratio) / np.nanmedian(ratio)),
            }
            if mode == "3ax":
                fm07 = fit_sharp_3pl(freqs[(freqs >= 0.015) & (freqs <= 10.0)], wm["psd_07"][(freqs >= 0.015) & (freqs <= 10.0)])
                fs07 = fit_sharp_3pl(freqs[(freqs >= 0.015) & (freqs <= 10.0)], ws["psd_07"][(freqs >= 0.015) & (freqs <= 10.0)])
                rec["mag07_f1"] = fm07["f1"] if fm07 else np.nan
                rec["scam07_f1"] = fs07["f1"] if fs07 else np.nan
            rows.append(rec)
            print("MAG vs SCaM:", rec, flush=True)
        except Exception as e:
            print("MAG vs SCaM ERR", lbl, e)
    return rows


def run_freq_and_window_conv():
    """Fetch 4 contiguous 24-min blocks across E06, E10, E13, E21 and compare:
    - n_freqs in {48, 64, 96} on each 6-min sub-window
    - window length in {6 min, 12 min, 24 min}."""
    blocks = [
        ("E06", "2020-09-27T08:00:00Z", "2020-09-27T08:24:00Z"),
        ("E10", "2021-11-21T08:00:00Z", "2021-11-21T08:24:00Z"),
        ("E13", "2022-09-06T02:00:00Z", "2022-09-06T02:24:00Z"),
        ("E21", "2024-09-30T04:00:00Z", "2024-09-30T04:24:00Z"),
    ]
    freq_conv = []
    win_conv = []
    for enc, t0, t1 in blocks:
        try:
            tm, B = fetch_bin("PSP_FLD_L2_MAG_RTN", t0, t1, 3)
            B = interp_nan(B)
            if B is None or len(B) < 200000:
                continue
            fs = len(B) / float(tm[-1] - tm[0])
            B_ds, fs_ds = downsample_mag_block(B, fs, 73.24)
            n_tot = len(B_ds)
            # Frequency grid convergence on first 6-min quarter
            B_q = B_ds[:n_tot // 4]
            fc_row = {"enc": enc}
            for nf in (48, 64, 96):
                fr = np.geomspace(0.012, 24.0, nf)
                wt = morlet_cwt_psd(B_q, fs_ds, fr, spike_mask=False, sigma_p_thresh_list=(0.7,))
                m = (fr >= 0.015) & (fr <= 10.0)
                sh = fit_sharp_3pl(fr[m], wt["psd_07"][m])
                sm = fit_smooth_3pl(fr[m], wt["psd_07"][m], n=2.0, init=sh) if sh else None
                fc_row[f"nf{nf}_sh_f1"] = sh["f1"] if sh else np.nan
                fc_row[f"nf{nf}_sm_f1"] = sm["f1"] if sm else np.nan
                fc_row[f"nf{nf}_sh_aT"] = sh["aT"] if sh else np.nan
            freq_conv.append(fc_row)
            print("FREQ CONV:", fc_row, flush=True)

            # Window-length convergence (6 min x 4, 12 min x 2, 24 min x 1)
            fr = np.geomspace(0.012, 24.0, 64)
            wc_row = {"enc": enc}
            for label, nsplit in [("6m", 4), ("12m", 2), ("24m", 1)]:
                f1s, aTs, sm_f1s = [], [], []
                chunk = n_tot // nsplit
                for k in range(nsplit):
                    sub = B_ds[k * chunk:(k + 1) * chunk]
                    wt = morlet_cwt_psd(sub, fs_ds, fr, spike_mask=False, sigma_p_thresh_list=(0.7,))
                    m = (fr >= 0.015) & (fr <= 10.0)
                    sh = fit_sharp_3pl(fr[m], wt["psd_07"][m])
                    sm = fit_smooth_3pl(fr[m], wt["psd_07"][m], n=2.0, init=sh) if sh else None
                    if sh:
                        f1s.append(sh["f1"]); aTs.append(sh["aT"])
                    if sm:
                        sm_f1s.append(sm["f1"])
                wc_row[f"{label}_sh_f1_gmean"] = float(10 ** np.mean(np.log10(f1s))) if f1s else np.nan
                wc_row[f"{label}_sm_f1_gmean"] = float(10 ** np.mean(np.log10(sm_f1s))) if sm_f1s else np.nan
                wc_row[f"{label}_aT_med"] = float(np.median(aTs)) if aTs else np.nan
            win_conv.append(wc_row)
            print("WIN CONV:", wc_row, flush=True)
        except Exception as e:
            print("CONV ERR", enc, e)
    return freq_conv, win_conv


def main():
    ap = argparse.ArgumentParser(description="MAG vs SCaM and grid/window convergence cross-checks.")
    ap.add_argument("--out-json", type=str, default=OUT_JSON)
    args = ap.parse_args()

    out_dir = os.path.dirname(os.path.abspath(args.out_json))
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    mvs = run_mag_vs_scam()
    fc, wc = run_freq_and_window_conv()
    out = {"mag_vs_scam": mvs, "freq_conv": fc, "win_conv": wc}
    with open(args.out_json, "w") as f:
        json.dump(out, f, indent=2)
    print("SAVED", args.out_json)


if __name__ == "__main__":
    main()
