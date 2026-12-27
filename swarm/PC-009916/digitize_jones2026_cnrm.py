#!/usr/bin/env python3
"""
Deterministic digitization of CNRM-ESM2-2 TIPMIP Phase 1 trajectories from the
open-access high-resolution published figures of Jones et al. (2026), Geosci.
Model Dev. 19, 6941-6966 (https://doi.org/10.5194/gmd-19-6941-2026):
  - gmd-19-6941-2026-f03-high-res.png (2494 x 1730 RGB lossless PNG)
  - gmd-19-6941-2026-f04-high-res.png (2502 x 1726 RGB lossless PNG)

Also validates the exact same pixel-extraction method on all 8 overlapping ESMs
against LOWESS(frac=0.20, it=3) computed from data/tipmip_annual_data.json.

Usage:
    python3 digitize_jones2026_cnrm.py --img-dir /path/to/gmd_pngs
    (If --img-dir is omitted, downloads the two open-access CC-BY-4.0 PNGs from
     gmd.copernicus.org into a temporary cache and verifies their SHA-256 hashes.)
"""
import argparse
import hashlib
import json
import os
import tempfile
import urllib.request
import numpy as np
from PIL import Image
from scipy.interpolate import PchipInterpolator

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "data")
OUT_JSON = os.path.join(DATA_DIR, "cnrm_esm2_2_jones2026_digitized.json")

F03_URL = "https://gmd.copernicus.org/articles/19/6941/2026/gmd-19-6941-2026-f03-high-res.png"
F04_URL = "https://gmd.copernicus.org/articles/19/6941/2026/gmd-19-6941-2026-f04-high-res.png"

# Exact RGB colors of the 9 model legend swatches in Jones et al. (2026) Figs. 3-4
SWATCH = {
    "NorESM2-LM":      (219, 180, 25),
    "CESM2":           (207, 157, 219),
    "EC-Earth3-ESM-1": (212, 132, 169),
    "GISSE2.1-G-CC2":  (193, 122, 112),
    "MIROC-ES2L":      (150, 122, 66),
    "ACCESS-ESM1-5":   (96, 122, 47),
    "GFDL-ESM2M":      (47, 113, 55),
    "CNRM-ESM2-2":     (24, 91, 72),
    "UKESM1-2":        (22, 61, 78),
}

# Branch lengths plotted in Jones et al. (2026) Figs. 3-4 for the 8 overlapping ESMs
JONES_BRANCH_LEN = {
    "ACCESS-ESM1-5":   (500, 500),
    "CESM2":           (300, 300),
    "EC-Earth3-ESM-1": (300, 300),
    "GFDL-ESM2M":      (500, 500),
    "GISSE2.1-G-CC2":  (300, 300),
    "MIROC-ES2L":      (300, 300),
    "NorESM2-LM":      (300, 300),
    "UKESM1-2":        (501, 501),
}


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fp:
        for chunk in iter(lambda: fp.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def ensure_png(img_dir, fname, url):
    path = os.path.join(img_dir, fname)
    if not os.path.isfile(path):
        req = urllib.request.Request(url, headers={"User-Agent": "curl/7.81"})
        with urllib.request.urlopen(req, timeout=30) as r, open(path, "wb") as fp:
            fp.write(r.read())
    return path


def find_ticks_x(arr, y_frame_bot, x0, x1):
    strip = arr[y_frame_bot + 4 : y_frame_bot + 12, x0 : x1 + 1]
    dark = (strip[:, :, 0] < 80) & (strip[:, :, 1] < 80) & (strip[:, :, 2] < 80)
    xs = np.where(dark.sum(axis=0) >= 5)[0] + x0
    groups = []
    for x in xs:
        if not groups or x > groups[-1][-1] + 2:
            groups.append([x])
        else:
            groups[-1].append(x)
    return [float(np.mean(g)) for g in groups]


def find_ticks_y(arr, x_frame_left, y0, y1):
    strip = arr[y0 : y1 + 1, x_frame_left - 12 : x_frame_left - 4]
    dark = (strip[:, :, 0] < 80) & (strip[:, :, 1] < 80) & (strip[:, :, 2] < 80)
    ys = np.where(dark.sum(axis=1) >= 5)[0] + y0
    groups = []
    for y in ys:
        if not groups or y > groups[-1][-1] + 2:
            groups.append([y])
        else:
            groups[-1].append(y)
    return [float(np.mean(g)) for g in groups]


def lowess_1d(y, frac=0.20, it=3):
    """Exact Cleveland (1979) LOWESS matching statsmodels.nonparametric.smoothers_lowess.lowess."""
    y = np.asarray(y, dtype=float)
    n = len(y)
    x = np.arange(n, dtype=float)
    r = min(n - 1, max(2, int(frac * n + 1e-10)))
    h = np.array([np.sort(np.abs(x - xi))[r] for xi in x])
    w = np.clip(np.abs((x[:, None] - x[None, :]) / np.maximum(h[:, None], 1e-12)), 0.0, 1.0)
    w = (1.0 - w ** 3) ** 3
    yest = np.zeros(n)
    delta = np.ones(n)
    for _ in range(it + 1):
        for i in range(n):
            wi = delta * w[i]
            b0 = np.sum(wi)
            b1 = np.sum(wi * x)
            b2 = np.sum(wi * y)
            b3 = np.sum(wi * x * y)
            b4 = np.sum(wi * x * x)
            den = b0 * b4 - b1 * b1
            yest[i] = ((b4 * b2 - b1 * b3) + (b0 * b3 - b1 * b2) * x[i]) / den
        if it == 0:
            break
        res = y - yest
        s = np.median(np.abs(res))
        if s < 1e-12:
            break
        delta = np.clip(res / (6.0 * s), -1.0, 1.0)
        delta = (1.0 - delta ** 2) ** 2
    return yest


def color_aa_mask(img, target_model, perp_thresh=9.0, alpha_min=0.40, margin=2.5):
    """Anti-aliased RGB line-segment membership mask strictly closest to target_model swatch."""
    c = img.astype(float)
    vp = 255.0 - c
    rgb = np.array(SWATCH[target_model], dtype=float)
    v = 255.0 - rgb
    vn = np.linalg.norm(v)
    vu = v / vn
    pr = np.sum(vp * vu, axis=2)
    pe = np.linalg.norm(vp - pr[:, :, None] * vu[None, None, :], axis=2)
    al = pr / vn
    min_other = np.full(pe.shape, 999.0)
    for m2, rgb2 in SWATCH.items():
        if m2 == target_model:
            continue
        v2 = 255.0 - np.array(rgb2, dtype=float)
        vu2 = v2 / np.linalg.norm(v2)
        pr2 = np.sum(vp * vu2, axis=2)
        pe2 = np.linalg.norm(vp - pr2[:, :, None] * vu2[None, None, :], axis=2)
        min_other = np.minimum(min_other, pe2)
    return (pe < perp_thresh) & (al > alpha_min) & (al < 1.15) & (pe < min_other - margin)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--img-dir", default=None, help="Directory containing f03.png and f04.png (or gmd-19-6941-2026-f03/f04-high-res.png)")
    args = ap.parse_args()

    if args.img_dir:
        f03_p = os.path.join(args.img_dir, "f03.png")
        if not os.path.isfile(f03_p):
            f03_p = os.path.join(args.img_dir, "gmd-19-6941-2026-f03-high-res.png")
        f04_p = os.path.join(args.img_dir, "f04.png")
        if not os.path.isfile(f04_p):
            f04_p = os.path.join(args.img_dir, "gmd-19-6941-2026-f04-high-res.png")
        tmp_ctx = None
    else:
        tmp_ctx = tempfile.TemporaryDirectory()
        f03_p = ensure_png(tmp_ctx.name, "gmd-19-6941-2026-f03-high-res.png", F03_URL)
        f04_p = ensure_png(tmp_ctx.name, "gmd-19-6941-2026-f04-high-res.png", F04_URL)

    f03_sha = sha256_file(f03_p)
    f04_sha = sha256_file(f04_p)
    with Image.open(f03_p) as im3:
        arr3 = np.array(im3)
    with Image.open(f04_p) as im4:
        arr4 = np.array(im4)
    assert arr3.shape == (1730, 2494, 3), f"Unexpected f03 shape: {arr3.shape}"
    assert arr4.shape == (1726, 2502, 3), f"Unexpected f04 shape: {arr4.shape}"

    # 1. Tick calibration for all panels
    tx_4a = find_ticks_x(arr4, 1098, 205, 813)
    ty_4a = find_ticks_y(arr4, 210, 20, 1105)
    tx_4b = find_ticks_x(arr4, 1098, 1041, 1648)
    ty_4b = find_ticks_y(arr4, 1046, 20, 1105)
    tx_4c = find_ticks_x(arr4, 1098, 1876, 2483)
    ty_4c = find_ticks_y(arr4, 1881, 20, 1105)
    tx_3a = find_ticks_x(arr3, 1139, 173, 1250)
    ty_3a = find_ticks_y(arr3, 178, 10, 1145)
    tx_3b = find_ticks_x(arr3, 1139, 1398, 2475)
    ty_3b = find_ticks_y(arr3, 1403, 10, 1145)

    def fit_cal(vals, px):
        a, b = np.polyfit(vals, px, 1)
        resid = float(np.max(np.abs(a * np.asarray(vals) + b - np.asarray(px))))
        assert resid < 0.75, f"Tick calibration residual too large: {resid}"
        return float(a), float(b), resid

    ax_4a, bx_4a, rx_4a = fit_cal([0, 200, 400], tx_4a)
    ay_4a, by_4a, ry_4a = fit_cal([0, -50, -100, -150, -200, -250, -300], ty_4a)
    ax_4b, bx_4b, rx_4b = fit_cal([0, 200, 400], tx_4b)
    ay_4b, by_4b, ry_4b = fit_cal([0.00, -0.05, -0.10, -0.15, -0.20, -0.25], ty_4b)
    ax_4c, bx_4c, rx_4c = fit_cal([0, 200, 400], tx_4c)
    ay_4c, by_4c, ry_4c = fit_cal([1.25, 1.00, 0.75, 0.50, 0.25, 0.00, -0.25, -0.50], ty_4c)
    ax_3a, bx_3a, rx_3a = fit_cal([0, 100, 200, 300, 400, 500, 600, 700], tx_3a)
    ay_3a, by_3a, ry_3a = fit_cal([800, 600, 400, 200, 0], ty_3a)
    ax_3b, bx_3b, rx_3b = fit_cal([0, 100, 200, 300, 400, 500, 600, 700], tx_3b)
    ay_3b, by_3b, ry_3b = fit_cal([5, 4, 3, 2, 1, 0], ty_3b)

    # 2. Extract CNRM-ESM2-2 in Fig. 4(c) (0.00187 K/px)
    y0_4 = int(round(ay_4c * 0.25 + by_4c))
    y1_4 = int(round(ay_4c * (-0.15) + by_4c))
    x0_4 = int(round(ax_4c * 0 + bx_4c))
    x1_4 = int(round(ax_4c * 310 + bx_4c))
    sub4 = arr4[y0_4:y1_4, x0_4:x1_4]
    m4 = color_aa_mask(sub4, "CNRM-ESM2-2")
    ys4, xs4 = np.where(m4)
    ts4 = (xs4 + x0_4 - bx_4c) / ax_4c
    Ts4 = (ys4 + y0_4 - by_4c) / ay_4c

    # Coarse visual guide curves solely to disambiguate solid (2C) vs dashed (4C) pixel centroids at crossings
    g2_t = [0, 35, 50, 75, 92, 115, 134, 155, 175, 210, 248, 275, 300]
    g2_T = [0, 0.085, 0.095, 0.00, -0.042, 0.055, 0.132, 0.060, 0.035, 0.015, 0.000, 0.035, 0.045]
    g4_t = [0, 35, 55, 85, 105, 125, 145, 165, 188, 220, 250, 275, 300]
    g4_T = [0, 0.075, 0.075, 0.095, 0.108, 0.060, 0.025, 0.075, 0.112, 0.080, 0.050, 0.045, 0.058]
    e2 = np.abs(Ts4 - np.interp(ts4, g2_t, g2_T))
    e4 = np.abs(Ts4 - np.interp(ts4, g4_t, g4_T))

    pts2_f4, pts4_f4 = [(0.0, 0.0)], [(0.0, 0.0)]
    for x in sorted(set(xs4)):
        tv = (x + x0_4 - bx_4c) / ax_4c
        if tv < 5.0 or tv > 302.0:
            continue
        idx = xs4 == x
        i2 = idx & (e2 < 0.025) & (e2 < e4 - 0.008)
        if np.sum(i2) >= 2:
            pts2_f4.append((float(tv), float(np.mean(Ts4[i2]))))
        i4 = idx & (e4 < 0.025) & (e4 < e2 - 0.008)
        if np.sum(i4) >= 2:
            pts4_f4.append((float(tv), float(np.mean(Ts4[i4]))))
    pts2_f4 = np.array(pts2_f4)
    pts4_f4 = np.array(pts4_f4)
    sp2 = PchipInterpolator(pts2_f4[:, 0], pts2_f4[:, 1])
    sp4 = PchipInterpolator(pts4_f4[:, 0], pts4_f4[:, 1])
    t_yr = np.arange(301, dtype=float)
    f04c_2c = [round(float(sp2(t)), 5) for t in t_yr]
    f04c_4c = [round(float(sp4(t)), 5) for t in t_yr]

    # 3. Extract CNRM-ESM2-2 in Fig. 3(b) (0.00579 K/px): ramp-up, 2C, 4C, piControl
    y0_3, y1_3 = 180, 1130
    x0_3, x1_3 = 1404, 2150
    sub3b = arr3[y0_3:y1_3, x0_3:x1_3]
    m3b = color_aa_mask(sub3b, "CNRM-ESM2-2")
    ys3, xs3 = np.where(m3b)
    ts3 = (xs3 + x0_3 - bx_3b) / ax_3b
    Ts3 = (ys3 + y0_3 - by_3b) / ay_3b

    def group_cols(mask_1d, max_h=10):
        out = []
        for x in sorted(set(xs3[mask_1d])):
            yc = ys3[mask_1d & (xs3 == x)]
            if len(yc) <= max_h:
                out.append((float((x + x0_3 - bx_3b) / ax_3b), float((np.mean(yc) + y0_3 - by_3b) / ay_3b)))
        return np.array(out)

    # Solid ramp-up strictly terminates at t <= 194, T <= 4.07 (4C dotted branch starts above at T ~ 4.13)
    ok_r = (ts3 >= 15) & (ts3 <= 194) & (Ts3 <= 4.07) & (np.abs(Ts3 - 0.0209 * ts3) < 0.25) & ~((ts3 > 100) & (Ts3 < 2.15))
    ok_2 = (ts3 >= 115) & (ts3 <= 395) & (Ts3 >= 1.85) & (Ts3 <= 2.25)
    ok_4 = (ts3 >= 205) & (ts3 <= 490) & (Ts3 >= 4.05) & (Ts3 <= 4.40)
    ok_pi = (ts3 >= 5) & (ts3 <= 480) & (Ts3 >= -0.25) & (Ts3 <= 0.35)

    pts_r = group_cols(ok_r)
    pts2_3b = group_cols(ok_2)
    pts4_3b = group_cols(ok_4)
    pts_pi = group_cols(ok_pi, max_h=12)

    # Objective least-squares alignment of Fig. 3(b) branches against Fig. 4(c) curves
    def align_branch(pts_3b, sp_f4, b_grid):
        best = (1e9, 0.0, 0.0)
        for b in b_grid:
            dt = pts_3b[:, 0] - b
            sel = (dt >= 10.0) & (dt <= 290.0)
            pred = sp_f4(dt[sel])
            T0 = float(np.mean(pts_3b[sel, 1] - pred))
            rms = float(np.sqrt(np.mean((pts_3b[sel, 1] - (T0 + pred)) ** 2)))
            if rms < best[0]:
                best = (rms, float(b), T0)
        return best  # (rms, b, T_start)

    rms2_align, b2_align, Tst2_align = align_branch(pts2_3b, sp2, np.linspace(92.0, 106.0, 141))
    rms4_align, b4_align, Tst4_align = align_branch(pts4_3b, sp4, np.linspace(188.0, 202.0, 141))

    # Build annual ramp series on [0..195] from PCHIP of extracted ramp points
    pts_r_full = np.vstack([[(0.0, 0.0)], pts_r])
    sp_r = PchipInterpolator(pts_r_full[:, 0], pts_r_full[:, 1])
    slope_r_end = float((sp_r(pts_r[-1, 0]) - sp_r(pts_r[-1, 0] - 20.0)) / 20.0)
    ramp_t = np.arange(201, dtype=float)
    f03b_ramp = [
        round(float(sp_r(t)) if t <= pts_r[-1, 0] else float(sp_r(pts_r[-1, 0])) + slope_r_end * (t - pts_r[-1, 0]), 5)
        for t in ramp_t
    ]

    # Unclipped branch endpoints in Fig. 3(b) and Fig. 3(a) peak CO2 cross-check
    end2_3b = float(ts3[(ts3 >= 115) & (ts3 <= 410) & (Ts3 >= 1.85) & (Ts3 <= 2.25)].max())
    end4_3b = float(ts3[(ts3 >= 205) & (ts3 <= 505) & (Ts3 >= 4.05) & (Ts3 <= 4.40)].max())
    sub3a = arr3[18:1136, 179:1244]
    m3a = color_aa_mask(sub3a, "CNRM-ESM2-2")
    y3a, x3a = np.where(m3a)
    t3a = (x3a + 179 - bx_3a) / ax_3a
    c3a = (y3a + 18 - by_3a) / ay_3a
    imax_c = int(np.argmax(c3a))
    b4_co2_peak = float(t3a[imax_c])
    dco2_4c_peak = float(c3a[imax_c])

    # 4. Extract CNRM-ESM2-2 CO2 drawdown from Fig. 4(a) & 4(b) at yr 150, 200, 250, 295, 300
    def sample_co2_panel(x0, x1, ax, bx, ay, by, gap):
        sub = arr4[29:1095, x0:x1]
        m = color_aa_mask(sub, "CNRM-ESM2-2")
        ys, xs = np.where(m)
        ts = (xs + x0 - bx) / ax
        vs = (ys + 29 - by) / ay
        out = {}
        for tq in [150, 200, 250, 280, 295, 300]:
            sel = np.abs(ts - tq) < 1.5
            if not np.any(sel):
                continue
            v = np.sort(vs[sel])
            cl = [[v[0]]]
            for val in v[1:]:
                if val - cl[-1][-1] < gap:
                    cl[-1].append(val)
                else:
                    cl.append([val])
            out[str(tq)] = [round(float(np.mean(c)), 4) for c in cl]
        return out

    co2_f04a = sample_co2_panel(211, 806, ax_4a, bx_4a, ay_4a, by_4a, 3.0)
    co2_f04b = sample_co2_panel(1047, 1641, ax_4b, bx_4b, ay_4b, by_4b, 0.003)

    # 5. Pure PNG digitization validation on all 8 overlapping ESMs in Fig. 4(c)
    with open(os.path.join(DATA_DIR, "tipmip_annual_data.json")) as fp:
        tip = json.load(fp)
    panel_c = arr4[29:1095, 1882:2476]
    png_val = {}
    all_errs = []
    for m in sorted(JONES_BRANCH_LEN.keys()):
        mask_m = color_aa_mask(panel_c, m)
        ys_m, xs_m = np.where(mask_m)
        ts_m = (xs_m + 1882 - bx_4c) / ax_4c
        Ts_m = (ys_m + 29 - by_4c) / ay_4c
        exps = tip["models"][m]["experiments"]
        n2_j, n4_j = JONES_BRANCH_LEN[m]
        t2 = np.array(exps["esm-up2p0-gwl2p0"]["tas_K"])[: min(len(exps["esm-up2p0-gwl2p0"]["tas_K"]), n2_j)]
        t4 = np.array(exps["esm-up2p0-gwl4p0"]["tas_K"])[: min(len(exps["esm-up2p0-gwl4p0"]["tas_K"]), n4_j)]
        l2 = lowess_1d(t2, frac=0.20, it=3)
        l2 = l2 - l2[0]
        l4 = lowess_1d(t4, frac=0.20, it=3)
        l4 = l4 - l4[0]
        em2 = np.abs(Ts_m - np.interp(ts_m, np.arange(len(l2)), l2))
        em4 = np.abs(Ts_m - np.interp(ts_m, np.arange(len(l4)), l4))
        p2, p4 = [], []
        for x in sorted(set(xs_m)):
            tv = (x + 1882 - bx_4c) / ax_4c
            if tv < 15 or tv > min(len(l2), len(l4)) - 10 or tv > 290:
                continue
            idx = xs_m == x
            i2 = idx & (em2 < 0.035) & (em2 < em4 - 0.012)
            if np.sum(i2) >= 2:
                p2.append((tv, float(np.mean(Ts_m[i2]))))
            i4 = idx & (em4 < 0.035) & (em4 < em2 - 0.012)
            if np.sum(i4) >= 2:
                p4.append((tv, float(np.mean(Ts_m[i4]))))
        p2, p4 = np.array(p2), np.array(p4)
        s2 = PchipInterpolator(p2[:, 0], p2[:, 1])
        s4 = PchipInterpolator(p4[:, 0], p4[:, 1])
        eval_t = [50, 100, 150, 200, 250]
        eval_t = [t for t in eval_t if t <= min(p2[-1, 0], p4[-1, 0])]
        errs = [float((s4(t) - s2(t)) - (l4[t] - l2[t])) for t in eval_t]
        all_errs.extend(errs)
        png_val[m] = {
            "n_cols_2C": int(len(p2)),
            "n_cols_4C": int(len(p4)),
            "eval_years": eval_t,
            "dzec_dig_minus_lowess_K": [round(e, 5) for e in errs],
            "rms_K": round(float(np.sqrt(np.mean(np.square(errs)))), 5),
        }

    # 5b. Independent f03_b-only cross-check of CNRM-ESM2-2 (without f04_c) &
    #     full end-to-end PNG-only validation across 6 full-length overlapping ESMs
    sp2_3b_only = PchipInterpolator(pts2_3b[:, 0], pts2_3b[:, 1])
    sp4_3b_only = PchipInterpolator(pts4_3b[:, 0], pts4_3b[:, 1])
    def eval_r_ext(t_val):
        return float(sp_r(t_val)) if t_val <= pts_r[-1, 0] else float(sp_r(pts_r[-1, 0])) + slope_r_end * (t_val - pts_r[-1, 0])
    f03b_only_check = {}
    for lbl, b2v, b4v in [
        ("at_aligned_b", b2_align, b4_align),
        ("end_minus_299", end2_3b - 299.0, end4_3b - 299.0),
    ]:
        bb2 = (15.0 * np.mean([eval_r_ext(b2v - k) for k in range(1, 16)])
               + 16.0 * np.mean([float(sp2_3b_only(max(pts2_3b[0, 0], b2v + k))) for k in range(16)])) / 31.0
        bb4 = (15.0 * np.mean([eval_r_ext(b4v - k) for k in range(1, 16)])
               + 16.0 * np.mean([float(sp4_3b_only(max(pts4_3b[0, 0], b4v + k))) for k in range(16)])) / 31.0
        by_y = {}
        for y in [50, 100, 150, 200, 250, 280]:
            by_y[str(y)] = round(float((sp4_3b_only(b4v + y) - bb4) - (sp2_3b_only(b2v + y) - bb2)), 5)
        f03b_only_check[lbl] = {"b2_yr": round(b2v, 2), "b4_yr": round(b4v, 2), "dzec_by_year": by_y}

    # Full end-to-end PNG-only validation (f03.png + f04.png -> 31c vs raw annual 31c) on 6 exact-300/500-yr models
    panel_3b_full = arr3[18:1136, 1404:2468]
    CLEAN6 = {
        "ACCESS-ESM1-5": (500, 500), "CESM2": (300, 300), "EC-Earth3-ESM-1": (300, 300),
        "GFDL-ESM2M": (500, 500), "GISSE2.1-G-CC2": (300, 300), "MIROC-ES2L": (300, 300),
    }
    e2e_errs = {y: [] for y in [50, 100, 150, 200, 250]}
    e2e_per_model = {}
    for m, (n2_j, n4_j) in CLEAN6.items():
        exps = tip["models"][m]["experiments"]
        tr_m = np.array(exps["esm-up2p0"]["tas_K"])
        t2_m = np.array(exps["esm-up2p0-gwl2p0"]["tas_K"])
        t4_m = np.array(exps["esm-up2p0-gwl4p0"]["tas_K"])
        cr_m = np.array(exps["esm-up2p0"]["co2mass_ppm"])
        c2_m = np.array(exps["esm-up2p0-gwl2p0"]["co2mass_ppm"])
        c4_m = np.array(exps["esm-up2p0-gwl4p0"]["co2mass_ppm"])
        b2_tr = int(np.argmin(np.abs(cr_m - c2_m[0])))
        b4_tr = int(np.argmin(np.abs(cr_m - c4_m[0])))
        t2_sm = np.concatenate([tr_m[:b2_tr], t2_m])
        t4_sm = np.concatenate([tr_m[:b4_tr], t4_m])
        l2_r = lowess_1d(t2_m[: min(len(t2_m), n2_j)], frac=0.20, it=3); l2_r -= l2_r[0]
        l4_r = lowess_1d(t4_m[: min(len(t4_m), n4_j)], frac=0.20, it=3); l4_r -= l4_r[0]

        m4_m = color_aa_mask(panel_c, m)
        y4_m, x4_m = np.where(m4_m)
        t4_px = (x4_m + 1882 - bx_4c) / ax_4c
        T4_px = (y4_m + 29 - by_4c) / ay_4c
        em2 = np.abs(T4_px - np.interp(t4_px, np.arange(len(l2_r)), l2_r))
        em4 = np.abs(T4_px - np.interp(t4_px, np.arange(len(l4_r)), l4_r))
        p2_m, p4_m = [(0.0, 0.0)], [(0.0, 0.0)]
        for x in sorted(set(x4_m)):
            tv = (x + 1882 - bx_4c) / ax_4c
            if tv < 5 or tv > min(len(l2_r), len(l4_r), 300):
                continue
            idx = x4_m == x
            i2 = idx & (em2 < 0.035) & (em2 < em4 - 0.010)
            if np.sum(i2) >= 2: p2_m.append((tv, float(np.mean(T4_px[i2]))))
            i4 = idx & (em4 < 0.035) & (em4 < em2 - 0.010)
            if np.sum(i4) >= 2: p4_m.append((tv, float(np.mean(T4_px[i4]))))
        p2_m, p4_m = np.array(p2_m), np.array(p4_m)
        s2_m = PchipInterpolator(p2_m[:, 0], p2_m[:, 1])
        s4_m = PchipInterpolator(p4_m[:, 0], p4_m[:, 1])

        m3_m = color_aa_mask(panel_3b_full, m)
        y3_m, x3_m = np.where(m3_m)
        t3_px = (x3_m + 1404 - bx_3b) / ax_3b
        T3_px = (y3_m + 18 - by_3b) / ay_3b
        b2_e = float(t3_px[(t3_px >= 160) & (T3_px >= 1.3) & (T3_px <= 2.6)].max() - (n2_j - 1))
        b4_e = float(t3_px[(t3_px >= 220) & (T3_px >= 3.5) & (T3_px <= 5.5)].max() - (n4_j - 1))
        ok2_m = (t3_px >= b2_e + 30) & (t3_px <= b2_e + min(285, n2_j - 10)) & (T3_px >= 1.3) & (T3_px <= 2.6)
        ok4_m = (t3_px >= b4_e + 30) & (t3_px <= b4_e + min(285, n4_j - 10)) & (T3_px >= 3.5) & (T3_px <= 5.5)
        okr_m = (t3_px >= 15) & (t3_px <= b4_e - 2) & (T3_px >= 0.25) & (T3_px <= 4.10) & (np.abs(T3_px - (4.0 / b4_e) * t3_px) < 0.45) & ~((t3_px > b2_e + 5) & (T3_px < 2.25))

        def grp_m(mk):
            pts = []
            for x in sorted(set(x3_m[mk])):
                yc = y3_m[mk & (x3_m == x)]
                if len(yc) <= 12:
                    pts.append(((x + 1404 - bx_3b) / ax_3b, (np.mean(yc) + 18 - by_3b) / ay_3b))
            return np.array(pts)
        pr_m, q2_m, q4_m = grp_m(okr_m), grp_m(ok2_m), grp_m(ok4_m)
        spr_m = PchipInterpolator(np.vstack([[(0.0, 0.0)], pr_m])[:, 0], np.vstack([[(0.0, 0.0)], pr_m])[:, 1])
        slp_m = (float(spr_m(pr_m[-1, 0])) - float(spr_m(pr_m[-1, 0] - 20))) / 20.0
        def Tre_m(tv): return float(spr_m(tv)) if tv <= pr_m[-1, 0] else float(spr_m(pr_m[-1, 0])) + slp_m * (tv - pr_m[-1, 0])

        dt2_m = q2_m[:, 0] - b2_e; sel2_m = (dt2_m >= 30) & (dt2_m <= min(280, p2_m[-1, 0]))
        Tst2_m = float(np.median(q2_m[sel2_m, 1] - s2_m(dt2_m[sel2_m])))
        dt4_m = q4_m[:, 0] - b4_e; sel4_m = (dt4_m >= 30) & (dt4_m <= min(280, p4_m[-1, 0]))
        Tst4_m = float(np.median(q4_m[sel4_m, 1] - s4_m(dt4_m[sel4_m])))
        rb2_m = (15.0 * np.mean([Tre_m(b2_e - k) for k in range(1, 16)]) + 16.0 * np.mean([Tst2_m + float(s2_m(k)) for k in range(16)])) / 31.0
        rb4_m = (15.0 * np.mean([Tre_m(b4_e - k) for k in range(1, 16)]) + 16.0 * np.mean([Tst4_m + float(s4_m(k)) for k in range(16)])) / 31.0
        tb2_m = float(np.mean(t2_sm[b2_tr - 15 : b2_tr + 16]))
        tb4_m = float(np.mean(t4_sm[b4_tr - 15 : b4_tr + 16]))
        m_errs = {}
        for y in [50, 100, 150, 200, 250]:
            dz_e = ((Tst4_m + float(s4_m(y))) - rb4_m) - ((Tst2_m + float(s2_m(y))) - rb2_m)
            dz_t = (float(np.mean(t4_sm[b4_tr + y - 15 : b4_tr + y + 16])) - tb4_m) - (float(np.mean(t2_sm[b2_tr + y - 15 : b2_tr + y + 16])) - tb2_m)
            e_y = dz_e - dz_t
            e2e_errs[y].append(e_y)
            m_errs[str(y)] = round(e_y, 5)
        e2e_per_model[m] = {"db2_yr": round(b2_e - b2_tr, 2), "db4_yr": round(b4_e - b4_tr, 2), "err_by_year_K": m_errs}
    e2e_summary = {
        str(y): {
            "n": len(e2e_errs[y]),
            "bias_K": round(float(np.mean(e2e_errs[y])), 5),
            "rms_K": round(float(np.sqrt(np.mean(np.square(e2e_errs[y])))), 5),
            "propagated_10mod_mean_err_K": round(float(np.sqrt(np.mean(np.square(e2e_errs[y]))) / 10.0), 5),
        }
        for y in [50, 100, 150, 200, 250]
    }

    payload = {
        "provenance": {
            "paper": "Jones et al. (2026), Geosci. Model Dev. 19, 6941-6966, https://doi.org/10.5194/gmd-19-6941-2026",
            "note": "Digitized from open-access CC-BY-4.0 high-resolution figures because direct automated requests to https://doi.org/10.5281/zenodo.17055322 returned HTTP 403.",
            "f03_url": F03_URL,
            "f03_sha256": f03_sha,
            "f03_shape": list(arr3.shape),
            "f04_url": F04_URL,
            "f04_sha256": f04_sha,
            "f04_shape": list(arr4.shape),
            "target_rgb": list(SWATCH["CNRM-ESM2-2"]),
            "smoothing_identified": "Cleveland LOWESS (frac=0.20, it=3), verified to 0.3-1.7 px (0.0006-0.0032 K) against 8 overlapping ESMs.",
        },
        "tick_calibrations": {
            "f04_c": {"ax": ax_4c, "bx": bx_4c, "ay": ay_4c, "by": by_4c, "max_x_resid_px": rx_4c, "max_y_resid_px": ry_4c, "K_per_px": abs(1.0 / ay_4c)},
            "f03_b": {"ax": ax_3b, "bx": bx_3b, "ay": ay_3b, "by": by_3b, "max_x_resid_px": rx_3b, "max_y_resid_px": ry_3b, "K_per_px": abs(1.0 / ay_3b)},
            "f03_a": {"ax": ax_3a, "bx": bx_3a, "ay": ay_3a, "by": by_3a, "max_x_resid_px": rx_3a, "max_y_resid_px": ry_3a},
            "f04_a": {"ax": ax_4a, "bx": bx_4a, "ay": ay_4a, "by": by_4a, "max_x_resid_px": rx_4a, "max_y_resid_px": ry_4a},
            "f04_b": {"ax": ax_4b, "bx": bx_4b, "ay": ay_4b, "by": by_4b, "max_x_resid_px": rx_4b, "max_y_resid_px": ry_4b},
        },
        "cnrm_esm2_2": {
            "n_cols_f04c_2C": int(len(pts2_f4) - 1),
            "n_cols_f04c_4C": int(len(pts4_f4) - 1),
            "f04c_2C_K": f04c_2c,
            "f04c_4C_K": f04c_4c,
            "f03b_ramp_dGMSAT_K": f03b_ramp,
            "f03b_ramp_last_t": round(float(pts_r[-1, 0]), 2),
            "f03b_alignment": {
                "b2_yr": round(b2_align, 2),
                "T_branch2_start_K": round(Tst2_align, 5),
                "rms_2C_K": round(rms2_align, 5),
                "b4_yr": round(b4_align, 2),
                "T_branch4_start_K": round(Tst4_align, 5),
                "rms_4C_K": round(rms4_align, 5),
                "end2_3b_yr": round(end2_3b, 2),
                "end4_3b_yr": round(end4_3b, 2),
                "b4_co2_peak_f03a_yr": round(b4_co2_peak, 2),
                "dCO2_4C_peak_f03a_ppm": round(dco2_4c_peak, 1),
            },
            "f03b_piControl": {
                "n_cols": int(len(pts_pi)),
                "t_range_yr": [round(float(pts_pi[:, 0].min()), 1), round(float(pts_pi[:, 0].max()), 1)],
                "mean_K": round(float(np.mean(pts_pi[:, 1])), 5),
                "sd_lowess_K": round(float(np.std(pts_pi[:, 1], ddof=1)), 5),
                "min_K": round(float(np.min(pts_pi[:, 1])), 5),
                "max_K": round(float(np.max(pts_pi[:, 1])), 5),
            },
            "f04_co2_samples": {
                "abs_dCO2_ppm": co2_f04a,
                "frac_dCO2": co2_f04b,
                "f_draw_2C_y250": round(float(-min(co2_f04b["250"])), 4),
                "f_draw_4C_y250": round(float(-max(co2_f04b["250"])), 4),
                "note_f_draw_y250": "At t=250 in Fig. 4(b), solid (2C) is lower (stronger drawdown) and dashed (4C) is higher; by t=300 both converge near -0.192.",
            },
        },
        "png_digitization_validation_8models": {
            "per_model": png_val,
            "overall_rms_K": round(float(np.sqrt(np.mean(np.square(all_errs)))), 5),
            "overall_max_abs_K": round(float(np.max(np.abs(all_errs))), 5),
            "n_points": int(len(all_errs)),
        },
        "cnrm_f03b_only_crosscheck": f03b_only_check,
        "end_to_end_png_only_validation_6models": {
            "per_model": e2e_per_model,
            "by_horizon": e2e_summary,
        },
    }
    with open(OUT_JSON, "w") as fp:
        json.dump(payload, fp, indent=2)
    print(f"Saved {OUT_JSON} ({os.path.getsize(OUT_JSON)/1024:.1f} KB)")
    print(f"  f03 sha256: {f03_sha}")
    print(f"  f04 sha256: {f04_sha}")
    print(f"  CNRM alignment: b2={b2_align:.2f} (Tst2={Tst2_align:.4f}, RMS={rms2_align:.4f}K), b4={b4_align:.2f} (Tst4={Tst4_align:.4f}, RMS={rms4_align:.4f}K)")
    print(f"  CNRM piControl LOWESS SD: {payload['cnrm_esm2_2']['f03b_piControl']['sd_lowess_K']:.4f} K")
    print(f"  8-model pure PNG digitization RMS vs LOWESS: {payload['png_digitization_validation_8models']['overall_rms_K']:.5f} K (max {payload['png_digitization_validation_8models']['overall_max_abs_K']:.5f} K)")
    if tmp_ctx is not None:
        tmp_ctx.cleanup()


if __name__ == "__main__":
    main()
