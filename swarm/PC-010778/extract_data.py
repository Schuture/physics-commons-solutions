#!/usr/bin/env python3
"""Exact vector-graphics extraction from cached arXiv PDFs for PC-010778.

Sources extracted (all vector paths via PyMuPDF):
  1. Wu & Song (2026), arXiv:2611.16263v1:
       - Fig. 1(a): L(t) at Re=640
       - Fig. 3(a): Survival curves S(t) for Re=655 (L=85,110,140), Re=660 (L=110,140)
       - Fig. 3(b): Saturated/length-dependent tau(L, Re) for Re=640,655,660
       - Fig. 4(a): Survival curves S(t) for Re=655 (L=140), Re=660 (L=140), Re=670 (L=110)
       - Fig. 4(b): tau(Re) for Re=630,640,655,660,670 + dashed exponential fit
  2. Xu & Song (2022), arXiv:2209.15184v1:
       - Fig. 4: tau(Re, L) for L=38, 54, 69
  3. Gomé, Tuckerman & Barkley (2020), arXiv:2002.07435v3:
       - Fig. 16: decay & splitting tau(Re) in narrow 24-deg tilted domain
  4. Mukund et al. (2025), Nat. Commun. 16:8447 (cached as arXiv:2112.06537 PDF):
       - Fig. 2(b): Channel experiment survival points (Re=600,620,630) + Weibull curve check
       - Fig. 2(c): Channel DNS localized (Re=620) & periodic (Re=730) survival points
       - Table 1: Weibull (k, tau) values transcribed directly from PDF text

Outputs:
  data/extracted_data.json
  verify_extraction.png  (visual overlay check in VERIFY_DIR or data/)
"""
import json
import math
import os
from pathlib import Path
import numpy as np
import pymupdf
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
PDF_DIR = Path(os.environ.get("PDF_DIR", str(HERE / "pdfs")))
OUT_DIR = HERE / "data"
TMP_DIR = Path(os.environ.get("VERIFY_DIR", str(OUT_DIR)))
OUT_DIR.mkdir(parents=True, exist_ok=True)
TMP_DIR.mkdir(parents=True, exist_ok=True)


def ct(c):
    return tuple(round(float(x), 3) for x in c) if c else ()


def dedup_1d(vals, tol=1.0):
    out = []
    for v in sorted(vals):
        if not out or v - out[-1] > tol:
            out.append(float(v))
    return out


def dedup_pts(pts, tol=0.25):
    """Deduplicate list of dicts with 'x','y' or tuples (tag, cx, cy, ...)."""
    out = []
    for p in pts:
        if not any(q[0] == p[0] and abs(q[1] - p[1]) < tol and abs(q[2] - p[2]) < tol for q in out):
            out.append(p)
    return out


def map_lin(val, p0, p1, v0, v1):
    return v0 + (val - p0) / (p1 - p0) * (v1 - v0)


def map_log(val, p0, p1, log10_v0, log10_v1):
    return 10.0 ** (log10_v0 + (val - p0) / (p1 - p0) * (log10_v1 - log10_v0))


def extract_wu_song_2026_fig4b():
    doc = pymupdf.open(PDF_DIR / "2611.16263.pdf")
    page = doc[6]
    ds = page.get_drawings()
    # Exact plot box
    x0, x1, y_top, y_bot = 292.25, 433.44, 61.55, 164.31
    for d in ds:
        r = d["rect"]
        if ct(d["color"]) == (0.149, 0.149, 0.149) and 290 < r.x0 < 295 and 130 < r.width < 150 and abs(r.y1 - r.y0) < 0.02:
            if r.y0 > 150:
                x0, x1, y_bot = r.x0, r.x1, r.y0
            elif r.y0 < 70:
                y_top = r.y0
    grid_y = sorted({round(d["rect"].y0, 3) for d in ds
                     if ct(d["color"]) == (0.873, 0.873, 0.873)
                     and d["rect"].x0 > 290 and abs(d["rect"].y1 - d["rect"].y0) < 0.01})
    # Calibrate Re: 620..680, log10(tau): 2..5
    markers = []
    err_segs = []
    dashed_pts = []
    for d in ds:
        r = d["rect"]
        if not (x0 - 2 <= r.x0 and r.x1 <= x1 + 2 and y_top - 2 <= r.y0 and r.y1 <= y_bot + 2):
            continue
        c, f = ct(d["color"]), ct(d["fill"])
        if f == (1.0, 0.0, 0.0) and r.width < 5 and r.height < 5 and len(d["items"]) == 4:
            cx, cy = 0.5 * (r.x0 + r.x1), 0.5 * (r.y0 + r.y1)
            markers.append((c, cx, cy))
        elif c == (0.0, 0.0, 0.0) and len(d["items"]) == 1 and abs(r.x1 - r.x0) < 0.05 and 0.5 < r.height < 50:
            err_segs.append((r.x0, r.y0, r.y1))
        elif c == (0.0, 0.0, 0.0) and len(d["items"]) > 5:
            for it in d["items"]:
                if it[0] == "l":
                    dashed_pts.append((it[1].x, it[1].y))
                    dashed_pts.append((it[2].x, it[2].y))

    markers = dedup_pts(markers, tol=0.3)
    markers.sort(key=lambda m: m[1])
    rows = []
    for c, cx, cy in markers:
        Re = map_lin(cx, x0, x1, 620.0, 680.0)
        tau = map_log(cy, y_bot, y_top, 2.0, 5.0)
        segs = [s for s in err_segs if abs(s[0] - cx) < 0.3]
        y_lo_pt = max(s[2] for s in segs) if segs else cy
        y_hi_pt = min(s[1] for s in segs) if segs else cy
        tau_lo = map_log(y_lo_pt, y_bot, y_top, 2.0, 5.0)
        tau_hi = map_log(y_hi_pt, y_bot, y_top, 2.0, 5.0)
        source = "Wu&Song2025" if c == (0.852, 0.325, 0.098) else "Wu&Song2026"
        rows.append({
            "Re": round(Re, 3),
            "Re_nom": int(round(Re)),
            "tau": tau,
            "ci95_lo": tau_lo,
            "ci95_hi": tau_hi,
            "hi_over_lo": tau_hi / tau_lo,
            "hi_over_tau": tau_hi / tau,
            "tau_over_lo": tau / tau_lo,
            "source_marker": source,
            "pdf_xy": [round(cx, 3), round(cy, 3)],
        })

    resids = [abs(math.log(map_log(py, y_bot, y_top, 2.0, 5.0) /
                           math.exp(0.13671 * map_lin(px, x0, x1, 620.0, 680.0) - 80.1794)))
              for px, py in dashed_pts]
    return {
        "box_pdf": [x0, y_top, x1, y_bot],
        "grid_y": grid_y,
        "printed_exp_fit": {"a": 0.13671, "b": -80.1794},
        "dashed_max_abs_log_resid": max(resids) if resids else None,
        "points": rows,
    }


def extract_wu_song_2026_fig3b():
    doc = pymupdf.open(PDF_DIR / "2611.16263.pdf")
    page = doc[5]
    ds = page.get_drawings()
    box = [d["rect"] for d in ds if ct(d["fill"]) == (1.0, 1.0, 1.0)
           and 270 < d["rect"].x0 < 290 and 120 < d["rect"].width < 200 and 100 < d["rect"].height < 140][0]
    grid_x = dedup_1d([d["rect"].x0 for d in ds if ct(d["color"]) == (0.873, 0.873, 0.873)
                       and d["rect"].x0 > 270 and abs(d["rect"].x1 - d["rect"].x0) < 0.01])
    grid_y = dedup_1d([d["rect"].y0 for d in ds if ct(d["color"]) == (0.873, 0.873, 0.873)
                       and d["rect"].x0 > 270 and abs(d["rect"].y1 - d["rect"].y0) < 0.01])
    x_60, x_160 = grid_x[0], grid_x[-1]
    dec_pts = grid_y[1] - grid_y[0]  # 10^4 -> 10^3 -> 10^2
    cmap = {(0.0, 0.0, 0.0): 640, (0.0, 0.0, 1.0): 655, (1.0, 0.0, 0.0): 660}
    markers, err_segs = [], []
    for d in ds:
        r = d["rect"]
        if not (box.x0 - 2 <= r.x0 and r.x1 <= box.x1 + 2 and box.y0 - 2 <= r.y0 and r.y1 <= box.y1 + 2):
            continue
        c, f = ct(d["color"]), ct(d["fill"])
        if c in cmap and len(d["items"]) == 1 and abs(r.x1 - r.x0) < 0.05 and 0.5 < r.height < 60:
            err_segs.append((cmap[c], r.x0, r.y0, r.y1))
        elif f in cmap and r.width < 5 and r.height < 5 and len(d["items"]) in (2, 4):
            markers.append((cmap[f], 0.5 * (r.x0 + r.x1), 0.5 * (r.y0 + r.y1)))
    markers = dedup_pts(markers, tol=0.3)
    rows = []
    for Re, cx, cy in sorted(markers):
        L = map_lin(cx, x_60, x_160, 60.0, 160.0)
        tau = 10.0 ** (4.0 - (cy - grid_y[0]) / dec_pts)
        segs = [s for s in err_segs if s[0] == Re and abs(s[1] - cx) < 0.3]
        y_lo_pt = max(s[3] for s in segs) if segs else cy
        y_hi_pt = min(s[2] for s in segs) if segs else cy
        tau_lo = 10.0 ** (4.0 - (y_lo_pt - grid_y[0]) / dec_pts)
        tau_hi = 10.0 ** (4.0 - (y_hi_pt - grid_y[0]) / dec_pts)
        rows.append({
            "Re": Re,
            "L": round(L, 2),
            "tau": tau,
            "ci95_lo": tau_lo,
            "ci95_hi": tau_hi,
            "hi_over_lo": tau_hi / tau_lo,
            "pdf_xy": [round(cx, 3), round(cy, 3)],
        })
    return {
        "box_pdf": [box.x0, box.y0, box.x1, box.y1],
        "decade_spacing_diff_pt": abs((grid_y[2] - grid_y[1]) - (grid_y[1] - grid_y[0])),
        "points": rows,
    }


def extract_wu_song_2026_fig4a():
    doc = pymupdf.open(PDF_DIR / "2611.16263.pdf")
    page = doc[6]
    ds = page.get_drawings()
    box = [d["rect"] for d in ds if ct(d["fill"]) == (1.0, 1.0, 1.0)
           and 80 < d["rect"].x0 < 95 and 120 < d["rect"].width < 200 and 80 < d["rect"].height < 130][0]
    x0, y_top, x1, y_bot = box.x0, box.y0, box.x1, box.y1
    major_y = dedup_1d([d["rect"].y0 for d in ds if ct(d["color"]) == (0.873, 0.873, 0.873)
                        and d["rect"].x0 < 100 and abs(d["rect"].y1 - d["rect"].y0) < 0.01])
    log_s_map = np.polyfit(major_y, np.log10([1.0, 0.8, 0.6, 0.4, 0.2]), 1)
    max_s_resid = float(np.max(np.abs(np.polyval(log_s_map, major_y) - np.log10([1.0, 0.8, 0.6, 0.4, 0.2]))))
    sdefs = {(0.0, 0.0, 1.0): "Re655_L140", (0.0, 0.498, 0.0): "Re660_L140", (0.0, 0.0, 0.0): "Re670_L110"}
    curves = {v: [] for v in sdefs.values()}
    fit_lines = {}
    for d in ds:
        r = d["rect"]
        if r.x0 < 185 and r.y0 > 132 and r.y1 < 160:
            continue  # legend box
        if not (x0 - 2 <= r.x0 and r.x1 <= x1 + 2 and y_top - 2 <= r.y0 and r.y1 <= y_bot + 2):
            continue
        c, f = ct(d["color"]), ct(d["fill"])
        if f in sdefs and r.width < 5 and r.height < 5 and len(d["items"]) in (2, 4):
            cx, cy = 0.5 * (r.x0 + r.x1), 0.5 * (r.y0 + r.y1)
            t = map_lin(cx, x0, x1, 0.0, 20000.0)
            S = 10.0 ** float(np.polyval(log_s_map, cy))
            curves[sdefs[f]].append([round(t, 1), round(S, 6)])
        elif c in sdefs and len(d["items"]) == 1 and r.width > 50 and r.height > 2:
            it = d["items"][0]
            if it[0] == "l":
                t_a = map_lin(it[1].x, x0, x1, 0.0, 20000.0)
                t_b = map_lin(it[2].x, x0, x1, 0.0, 20000.0)
                S_a = 10.0 ** float(np.polyval(log_s_map, it[1].y))
                S_b = 10.0 ** float(np.polyval(log_s_map, it[2].y))
                tau_line = -(t_b - t_a) / math.log(S_b / S_a)
                fit_lines[sdefs[c]] = {"t_range": [round(t_a, 1), round(t_b, 1)],
                                       "S_range": [round(S_a, 5), round(S_b, 5)],
                                       "tau_from_line": round(tau_line, 1)}
    for k in curves:
        curves[k].sort()
    return {
        "box_pdf": [x0, y_top, x1, y_bot],
        "max_log10_S_grid_resid": max_s_resid,
        "fit_lines": fit_lines,
        "counts": {k: len(v) for k, v in curves.items()},
        "curves": curves,
    }


def extract_wu_song_2026_fig3a():
    doc = pymupdf.open(PDF_DIR / "2611.16263.pdf")
    page = doc[5]
    ds = page.get_drawings()
    box = [d["rect"] for d in ds if ct(d["fill"]) == (1.0, 1.0, 1.0)
           and 80 < d["rect"].x0 < 95 and 120 < d["rect"].width < 200 and 100 < d["rect"].height < 140][0]
    x0, y_top, x1, y_bot = box.x0, box.y0, box.x1, box.y1
    curves = {"Re655_L85": [], "Re655_L110": [], "Re655_L140": [], "Re660_L110": [], "Re660_L140": []}
    fit_lines = []
    t0_lines = []
    for d in ds:
        r = d["rect"]
        if r.x0 < 152 and r.y0 > 118 and r.y1 < 175:
            continue  # legend box
        if not (x0 - 2 <= r.x0 and r.x1 <= x1 + 2 and y_top - 2 <= r.y0 and r.y1 <= y_bot + 2):
            continue
        c, f = ct(d["color"]), ct(d["fill"])
        if r.width < 5 and r.height < 5:
            cx, cy = 0.5 * (r.x0 + r.x1), 0.5 * (r.y0 + r.y1)
            t = map_lin(cx, x0, x1, 0.0, 20000.0)
            S = map_log(cy, y_bot, y_top, -1.0, 0.0)
            if f == (1.0, 0.0, 0.0) and len(d["items"]) == 2:
                curves["Re655_L85"].append([round(t, 1), round(S, 6)])
            elif f == (0.0, 0.498, 0.0) and len(d["items"]) == 4:
                curves["Re655_L110"].append([round(t, 1), round(S, 6)])
            elif f == (0.0, 0.0, 1.0) and len(d["items"]) == 2:
                curves["Re655_L140"].append([round(t, 1), round(S, 6)])
            elif c == (0.0, 0.498, 0.0) and f == () and len(d["items"]) == 4:
                curves["Re660_L110"].append([round(t, 1), round(S, 6)])
            elif c == (0.0, 0.0, 1.0) and f == () and len(d["items"]) == 3:
                curves["Re660_L140"].append([round(t, 1), round(S, 6)])
        elif c == (0.0, 0.0, 0.0) and len(d["items"]) == 1 and r.height > 100 and r.width < 0.5:
            t0_lines.append(round(map_lin(0.5 * (r.x0 + r.x1), x0, x1, 0.0, 20000.0), 1))
        elif len(d["items"]) == 1 and r.width > 50 and r.height > 2 and c in ((1.0, 0.0, 0.0), (0.0, 0.498, 0.0), (0.0, 0.0, 1.0)):
            it = d["items"][0]
            if it[0] == "l":
                t_a = map_lin(it[1].x, x0, x1, 0.0, 20000.0)
                t_b = map_lin(it[2].x, x0, x1, 0.0, 20000.0)
                S_a = map_log(it[1].y, y_bot, y_top, -1.0, 0.0)
                S_b = map_log(it[2].y, y_bot, y_top, -1.0, 0.0)
                tau_line = -(t_b - t_a) / math.log(S_b / S_a)
                fit_lines.append({
                    "color": c,
                    "t_range": [round(t_a, 1), round(t_b, 1)],
                    "S_range": [round(S_a, 5), round(S_b, 5)],
                    "tau_from_line": round(tau_line, 1),
                })
    for k in curves:
        curves[k].sort()
    return {
        "box_pdf": [x0, y_top, x1, y_bot],
        "t0_line": t0_lines,
        "fit_lines": fit_lines,
        "counts": {k: len(v) for k, v in curves.items()},
        "curves": curves,
    }


def extract_wu_song_2026_fig1a():
    doc = pymupdf.open(PDF_DIR / "2611.16263.pdf")
    page = doc[2]
    ds = page.get_drawings()
    x0, x1, y_top, y_bot = 132.04, 392.75, 60.95, 122.79
    xticks = dedup_1d([d["rect"].x0 for d in ds if ct(d["color"]) == (0.149, 0.149, 0.149)
                       and abs(d["rect"].y1 - y_bot) < 0.1 and 1.0 < d["rect"].height < 5.0])
    yticks = dedup_1d([d["rect"].y0 for d in ds if ct(d["color"]) == (0.149, 0.149, 0.149)
                       and abs(d["rect"].x0 - x0) < 0.1 and 1.0 < d["rect"].width < 5.0])
    x_s, x_i = np.polyfit(xticks, [0, 1000, 2000, 3000, 4000, 5000, 6000, 7000], 1)
    y_s, y_i = np.polyfit(yticks, [300, 200, 100, 0], 1)
    pts = []
    for d in ds:
        r = d["rect"]
        if ct(d["color"]) == (0.0, 0.0, 0.0) and r.width > 100 and y_top - 2 <= r.y0 and r.y1 <= y_bot + 2:
            for it in d["items"]:
                if it[0] == "l":
                    if not pts:
                        pts.append((it[1].x, it[1].y))
                    pts.append((it[2].x, it[2].y))
    series = [[round(float(x_s * px + x_i), 2), round(float(y_s * py + y_i), 2)] for px, py in pts]
    return {"n_pts": len(series), "series": series}


def extract_xu_song_2022_fig4():
    doc = pymupdf.open(PDF_DIR / "2209.15184.pdf")
    page = doc[6]
    ds = page.get_drawings()
    x0, y_top, x1, y_bot = 180.79, 64.67, 323.77, 195.14
    xticks = dedup_1d([d["rect"].x0 for d in ds if ct(d["color"]) == (0.0, 0.0, 0.0)
                       and abs(d["rect"].y1 - y_bot) < 0.2 and abs(d["rect"].x1 - d["rect"].x0) < 0.05 and d["rect"].height > 2.5])
    # Major yticks: 10^4 (95.79) and 10^3 (161.029) — exclude bottom border y=195.145
    major_y = [95.79, 161.029]
    dec_pts = major_y[1] - major_y[0]
    y_1e4 = major_y[0]
    x_map = np.polyfit(xticks, [640, 650, 660, 670, 680], 1)

    markers, err_segs = [], []
    for d in ds:
        r = d["rect"]
        if not (x0 - 2 <= r.x0 and r.x1 <= x1 + 2 and y_top - 2 <= r.y0 and r.y1 <= y_bot + 2):
            continue
        if r.x0 < 245 and r.y0 > 158:
            continue
        c, f = ct(d["color"]), ct(d["fill"])
        if f != () and r.width < 6 and r.height < 6 and f != (1.0, 1.0, 1.0):
            if f[0] > 0.5 and f[2] < 0.2:
                L = 69
            elif f[2] > 0.5 and f[0] < 0.2:
                L = 54
            elif max(f) < 0.2:
                L = 38
            else:
                continue
            markers.append((L, 0.5 * (r.x0 + r.x1), 0.5 * (r.y0 + r.y1)))
        elif c != () and len(d["items"]) == 1 and abs(r.x1 - r.x0) < 0.1 and 1.0 < r.height < 50:
            # Exclude axis border lines (height == 130) and tick marks (height < 4)
            if r.height < 4.0 and abs(r.y1 - y_bot) < 0.3:
                continue
            if c[0] > 0.5 and c[2] < 0.2:
                L = 69
            elif c[2] > 0.5 and c[0] < 0.2:
                L = 54
            elif max(c) < 0.2:
                L = 38
            else:
                continue
            err_segs.append((L, r.x0, r.y0, r.y1))

    markers = dedup_pts(markers, tol=0.4)
    rows = []
    for L, cx, cy in sorted(markers):
        Re = float(np.polyval(x_map, cx))
        tau = 10.0 ** (4.0 - (cy - y_1e4) / dec_pts)
        # Keep only segments that actually touch/straddle cy (within 25 pt)
        segs = [s for s in err_segs if s[0] == L and abs(s[1] - cx) < 0.5 and s[2] - 1 <= cy <= s[3] + 1]
        y_lo_pt = max(s[3] for s in segs) if segs else cy
        y_hi_pt = min(s[2] for s in segs) if segs else cy
        tau_lo = 10.0 ** (4.0 - (y_lo_pt - y_1e4) / dec_pts)
        tau_hi = 10.0 ** (4.0 - (y_hi_pt - y_1e4) / dec_pts)
        rows.append({
            "L": L,
            "Re": round(Re, 2),
            "Re_nom": int(round(Re)),
            "tau": tau,
            "ci95_lo": tau_lo,
            "ci95_hi": tau_hi,
            "hi_over_lo": tau_hi / tau_lo,
            "pdf_xy": [round(cx, 3), round(cy, 3)],
        })
    return {"box_pdf": [x0, y_top, x1, y_bot], "dec_pts": dec_pts, "points": rows}


def extract_gome_2020_fig16():
    doc = pymupdf.open(PDF_DIR / "2002.07435.pdf")
    page = doc[14]
    ds = page.get_drawings()
    x0, x1, y_top, y_bot = 200.26, 431.63, 68.95, 243.71
    # Major yticks: 10^6 (99.431), 10^5 (135.500), 10^4 (171.568), 10^3 (207.636), 10^2 (243.705)
    major_y = [99.431, 135.500, 171.568, 207.636, 243.705]
    y_s, y_i = np.polyfit(major_y, [6, 5, 4, 3, 2], 1)
    y_resid = float(np.max(np.abs(np.polyval([y_s, y_i], major_y) - [6, 5, 4, 3, 2])))
    # Main plot markers have width > 3.6 pt; inset markers are smaller and inside x in [255,345], y in [165,235]
    markers, err_segs = [], []
    # Find inset box rect to exclude precisely
    inset_rects = [d["rect"] for d in ds if ct(d["fill"]) == (1.0, 1.0, 1.0)
                   and 240 < d["rect"].x0 < 270 and 50 < d["rect"].width < 110 and 40 < d["rect"].height < 80]
    ib = inset_rects[0] if inset_rects else pymupdf.Rect(256, 174, 333, 232)
    for d in ds:
        r = d["rect"]
        if not (x0 - 2 <= r.x0 and r.x1 <= x1 + 2 and y_top - 2 <= r.y0 and r.y1 <= y_bot + 2):
            continue
        cx, cy = 0.5 * (r.x0 + r.x1), 0.5 * (r.y0 + r.y1)
        if ib.x0 - 15 <= cx <= ib.x1 + 5 and ib.y0 - 10 <= cy <= ib.y1 + 15:
            # Exclude inset markers/axes
            continue
        c = ct(d["color"])
        if c not in ((1.0, 0.0, 0.0), (0.0, 0.0, 0.0)):
            continue
        if 3.0 < r.width < 8.0 and 3.0 < r.height < 8.0 and abs(r.width - r.height) < 1.0 and len(d["items"]) >= 4:
            markers.append(("decay" if c == (1.0, 0.0, 0.0) else "splitting", cx, cy))
        elif len(d["items"]) == 1 and abs(r.x1 - r.x0) < 0.1 and 1.0 < r.height < 60:
            err_segs.append(("decay" if c == (1.0, 0.0, 0.0) else "splitting", r.x0, r.y0, r.y1))

    markers = dedup_pts(markers, tol=0.5)
    rows = []
    for kind, cx, cy in sorted(markers):
        Re = map_lin(cx, x0, x1, 700.0, 1400.0)
        tau = 10.0 ** float(y_s * cy + y_i)
        segs = [s for s in err_segs if s[0] == kind and abs(s[1] - cx) < 0.5 and s[2] - 1 <= cy <= s[3] + 1]
        y_lo_pt = max(s[3] for s in segs) if segs else cy
        y_hi_pt = min(s[2] for s in segs) if segs else cy
        tau_lo = 10.0 ** float(y_s * y_lo_pt + y_i)
        tau_hi = 10.0 ** float(y_s * y_hi_pt + y_i)
        rows.append({
            "kind": kind,
            "Re": round(Re, 2),
            "Re_nom": int(round(Re / 5.0) * 5),
            "tau": tau,
            "ci95_lo": tau_lo,
            "ci95_hi": tau_hi,
            "pdf_xy": [round(cx, 3), round(cy, 3)],
        })
    return {"box_pdf": [x0, y_top, x1, y_bot], "y_resid_log10": y_resid, "inset_box": [ib.x0, ib.y0, ib.x1, ib.y1], "points": rows}


def extract_mukund_2025_fig2():
    """Extract Mukund et al. (2025) Table 1 + Fig. 2(b) and 2(c) Weibull & empirical points."""
    doc = pymupdf.open(PDF_DIR / "2112.06537.pdf")
    page = doc[3]
    ds = page.get_drawings()

    # Panel b axes: grid x=[0,1000,2000,3000], y=[1,0.1,0.01]
    bx = [338.4375, 403.0340, 467.4980, 531.8315]
    by = [51.9675, 110.8852, 169.6705]
    bx_s, bx_i = np.polyfit(bx, [0.0, 1000.0, 2000.0, 3000.0], 1)
    by_s, by_i = np.polyfit(by, [0.0, -1.0, -2.0], 1)

    # Panel c axes: grid x=[0,500,1000,1500,2000], y=[1,0.1,0.01]
    cx_g = [89.7875, 138.2680, 186.6170, 234.9645, 283.1815]
    cy_g = [261.1476, 340.6105, 419.8105]
    cx_s, cx_i = np.polyfit(cx_g, [0.0, 500.0, 1000.0, 1500.0, 2000.0], 1)
    cy_s, cy_i = np.polyfit(cy_g, [0.0, -1.0, -2.0], 1)

    def path_vertices(d):
        pts = []
        for it in d["items"]:
            if it[0] == "l":
                pts.append((it[1].x, it[1].y))
                pts.append((it[2].x, it[2].y))
            elif it[0] == "c":
                pts.append((it[1].x, it[1].y))
                pts.append((it[4].x, it[4].y))
        return pts

    # Panel b Weibull stroked-outlined polygons: 490 (Re=600), 673 (Re=620), 751 (Re=630)
    # Match each polygon to Table 1 Weibull curve to verify axis calibration!
    weibull_check = {}
    for idx, label, k, tau in [(490, "Exp_Re600", 5.9, 1085.0),
                               (673, "Exp_Re620", 9.5, 1490.0),
                               (751, "Exp_Re630", 8.1, 2300.0)]:
        pts = path_vertices(ds[idx])
        ts = np.array([bx_s * x + bx_i for x, y in pts])
        Ss = 10.0 ** np.array([by_s * y + by_i for x, y in pts])
        mask = (ts > 50) & (ts < 2950) & (Ss > 0.012) & (Ss < 0.995)
        S_pred = np.exp(-(ts[mask] / tau) ** k)
        resid = np.abs(np.log10(Ss[mask]) - np.log10(S_pred))
        weibull_check[label] = {
            "k": k, "tau": tau,
            "n_verts": int(np.sum(mask)),
            "median_abs_log10_S_resid": float(np.median(resid)),
            "max_abs_log10_S_resid": float(np.max(resid)),
        }

    # Panel b black data markers (circles: len=13/17? triangles: len=4, asterisks: len=8/10?)
    # Extract all small black polygons inside panel b and classify by shape/item count & bbox
    b_markers = []
    for i, d in enumerate(ds):
        r = d["rect"]
        if not (337 <= r.x0 and r.x1 <= 534 and 50 <= r.y0 and r.y1 <= 212):
            continue
        if ct(d["fill"]) == (0.0, 0.0, 0.0) and ct(d["color"]) == ():
            n = len(d["items"])
            # Exclude curves (n>=25) and errorbar thin lines (n==1)
            if 2 <= n <= 20 and r.width < 10 and r.height < 10:
                t = float(bx_s * (0.5 * (r.x0 + r.x1)) + bx_i)
                S = float(10.0 ** (by_s * (0.5 * (r.y0 + r.y1)) + by_i))
                b_markers.append({"idx": i, "n": n, "t": round(t, 1), "S": round(S, 5),
                                  "w": round(r.width, 2), "h": round(r.height, 2),
                                  "pdf_xy": [round(0.5*(r.x0+r.x1), 2), round(0.5*(r.y0+r.y1), 2)]})

    # Panel c blue DNS localized Re=620 markers (len=4/8) + errorbars
    c_blue_markers = []
    for i, d in enumerate(ds):
        r = d["rect"]
        if not (88 <= r.x0 and r.x1 <= 285 and 258 <= r.y0 and r.y1 <= 423):
            continue
        if ct(d["fill"]) == (0.0, 0.0, 1.0) and ct(d["color"]) == () and len(d["items"]) in (4, 8):
            t = float(cx_s * (0.5 * (r.x0 + r.x1)) + cx_i)
            S = float(10.0 ** (cy_s * (0.5 * (r.y0 + r.y1)) + cy_i))
            c_blue_markers.append({"n": len(d["items"]), "t": round(t, 1), "S": round(S, 5),
                                   "pdf_xy": [round(0.5*(r.x0+r.x1), 2), round(0.5*(r.y0+r.y1), 2)]})
    # Panel c blue errorbar vertical bars (len=1, h > 1, w < 1)
    c_blue_errs = []
    for d in ds:
        r = d["rect"]
        if not (88 <= r.x0 and r.x1 <= 285 and 258 <= r.y0 and r.y1 <= 423):
            continue
        if ct(d["fill"]) == (0.0, 0.0, 1.0) and len(d["items"]) == 1 and r.width < 1.5 and r.height > 2.0:
            t = float(cx_s * (0.5 * (r.x0 + r.x1)) + cx_i)
            S_hi = float(10.0 ** (cy_s * r.y0 + cy_i))
            S_lo = float(10.0 ** (cy_s * r.y1 + cy_i))
            c_blue_errs.append((t, S_lo, S_hi))

    # Deduplicate c_blue_markers (circle fill + stroke = 2 polygons at same center)
    dedup_cb = []
    for m in sorted(c_blue_markers, key=lambda x: x["t"]):
        if not any(abs(q["t"] - m["t"]) < 10.0 for q in dedup_cb):
            # Attach errorbar
            errs = [e for e in c_blue_errs if abs(e[0] - m["t"]) < 15.0]
            if errs:
                m["S_lo"] = round(min(e[1] for e in errs), 5)
                m["S_hi"] = round(max(e[2] for e in errs), 5)
            dedup_cb.append(m)

    # Panel c red DNS periodic Re=730 markers
    c_red_markers = []
    for d in ds:
        r = d["rect"]
        if not (88 <= r.x0 and r.x1 <= 285 and 258 <= r.y0 and r.y1 <= 423):
            continue
        if ct(d["fill"]) == (1.0, 0.0, 0.0) and len(d["items"]) in (4, 8) and r.width < 10:
            t = float(cx_s * (0.5 * (r.x0 + r.x1)) + cx_i)
            S = float(10.0 ** (cy_s * (0.5 * (r.y0 + r.y1)) + cy_i))
            c_red_markers.append((t, S))
    dedup_cr = []
    for t, S in sorted(c_red_markers):
        if not any(abs(q[0] - t) < 3.0 and abs(q[1] - S) / max(S, 1e-4) < 0.02 for q in dedup_cr):
            dedup_cr.append([round(t, 1), round(S, 5)])

    # Check Weibull curve 1316 (blue) in panel c against k=8.7, tau=1055
    pts_c = path_vertices(ds[1316])
    ts_c = np.array([cx_s * x + cx_i for x, y in pts_c])
    Ss_c = 10.0 ** np.array([cy_s * y + cy_i for x, y in pts_c])
    mask_c = (ts_c > 50) & (ts_c < 1950) & (Ss_c > 0.012) & (Ss_c < 0.995)
    resid_c = np.abs(np.log10(Ss_c[mask_c]) - np.log10(np.exp(-(ts_c[mask_c] / 1055.0) ** 8.7)))
    weibull_check["DNS_loc_Re620"] = {
        "k": 8.7, "tau": 1055.0,
        "n_verts": int(np.sum(mask_c)),
        "median_abs_log10_S_resid": float(np.median(resid_c)),
        "max_abs_log10_S_resid": float(np.max(resid_c)),
    }

    # Check b_markers grouping by shape (n)
    # Match each marker to closest Weibull curve among Re=600, 620, 630 to label accurately!
    exp_curves = {"Re600": [], "Re620": [], "Re630": []}
    exp_err_segs = []
    for d in ds:
        r = d["rect"]
        if not (337 <= r.x0 and r.x1 <= 534 and 50 <= r.y0 and r.y1 <= 212):
            continue
        if ct(d["fill"]) == (0.0, 0.0, 0.0) and len(d["items"]) == 1 and r.width < 1.5 and r.height > 2.0:
            t = float(bx_s * (0.5 * (r.x0 + r.x1)) + bx_i)
            S_hi = float(10.0 ** (by_s * r.y0 + by_i))
            S_lo = float(10.0 ** (by_s * r.y1 + by_i))
            exp_err_segs.append((t, S_lo, S_hi))

    for m in b_markers:
        t, S = m["t"], m["S"]
        if t < 0 or t > 3050 or S > 1.05 or S < 0.009:
            continue
        # Classify by item count first: triangles (Re=620) vs circles (Re=600) vs asterisks (Re=630)
        # Verify against Weibull curve distance!
        dists = {
            "Re600": abs(math.log10(max(S, 1e-6)) - math.log10(max(math.exp(-(t / 1085.0) ** 5.9), 1e-30))),
            "Re620": abs(math.log10(max(S, 1e-6)) - math.log10(max(math.exp(-(t / 1490.0) ** 9.5), 1e-30))),
            "Re630": abs(math.log10(max(S, 1e-6)) - math.log10(max(math.exp(-(t / 2300.0) ** 8.1), 1e-30))),
        }
        best = min(dists, key=dists.get)
        if dists[best] < 0.18:
            # Attach errorbar
            errs = [e for e in exp_err_segs if abs(e[0] - t) < 12.0 and e[1] * 0.9 <= S <= e[2] * 1.1]
            entry = {"t": t, "S": S, "n_items": m["n"], "pdf_xy": m["pdf_xy"]}
            if errs:
                entry["S_lo"] = round(min(e[1] for e in errs), 5)
                entry["S_hi"] = round(max(e[2] for e in errs), 5)
            exp_curves[best].append(entry)

    # Deduplicate each exp curve
    for key in exp_curves:
        ded = []
        for e in sorted(exp_curves[key], key=lambda x: (x["t"], -x["n_items"])):
            if not any(abs(q["t"] - e["t"]) < 15.0 and abs(q["S"] - e["S"]) / max(e["S"], 1e-4) < 0.05 for q in ded):
                ded.append(e)
        exp_curves[key] = ded

    # Table 1 directly from PDF text
    table1 = [
        {"system": "Channel (experiment)", "Re": 600, "k": 5.9, "tau": 1085, "figure": "2(b)"},
        {"system": "Channel (experiment)", "Re": 620, "k": 9.5, "tau": 1490, "figure": "2(b)"},
        {"system": "Channel (experiment)", "Re": 630, "k": 8.1, "tau": 2300, "figure": "2(b)"},
        {"system": "Channel (DNS, fully localized)", "Re": 620, "k": 8.7, "tau": 1055, "figure": "2(c)"},
        {"system": "Pipe", "Re": 1740, "k": 1.3, "tau": 55, "figure": "2(b)"},
        {"system": "Pipe", "Re": 1860, "k": 1.1, "tau": 445, "figure": "2(b)"},
        {"system": "Pipe", "Re": 1880, "k": 1.2, "tau": 900, "figure": "2(b)"},
        {"system": "Channel (DNS, non-localized)", "Re": 730, "k": 1.1, "tau": 385, "figure": "2(c)"},
    ]
    return {
        "table1": table1,
        "weibull_curve_calibration_check": weibull_check,
        "fig2b_exp_curves": exp_curves,
        "fig2c_dns_loc_Re620": dedup_cb,
        "fig2c_dns_per_Re730": dedup_cr,
    }


def make_overlay_verification(data):
    """Overlay extracted points directly onto rasterized PDF crops to visually verify."""
    fig, axes = plt.subplots(2, 3, figsize=(16, 10))

    # 1. Wu & Song 2026 Fig 4b
    doc_ws = pymupdf.open(PDF_DIR / "2611.16263.pdf")
    p7 = doc_ws[6]
    pix = p7.get_pixmap(dpi=250, clip=pymupdf.Rect(275, 52, 445, 178))
    img = np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width, pix.n)
    ax = axes[0, 0]
    ax.imshow(img, extent=[275, 445, 178, 52])
    for p in data["wu_song_2026_fig4b"]["points"]:
        ax.plot(p["pdf_xy"][0], p["pdf_xy"][1], "c+", ms=10, mew=1.5)
    ax.set_title("Wu&Song 2026 Fig 4(b) overlay")

    # 2. Wu & Song 2026 Fig 3b
    p6 = doc_ws[5]
    pix = p6.get_pixmap(dpi=250, clip=pymupdf.Rect(262, 55, 445, 192))
    img = np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width, pix.n)
    ax = axes[0, 1]
    ax.imshow(img, extent=[262, 445, 192, 55])
    for p in data["wu_song_2026_fig3b"]["points"]:
        ax.plot(p["pdf_xy"][0], p["pdf_xy"][1], "c+", ms=9, mew=1.5)
    ax.set_title("Wu&Song 2026 Fig 3(b) overlay")

    # 3. Xu & Song 2022 Fig 4
    doc_xs = pymupdf.open(PDF_DIR / "2209.15184.pdf")
    pix = doc_xs[6].get_pixmap(dpi=250, clip=pymupdf.Rect(160, 58, 338, 205))
    img = np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width, pix.n)
    ax = axes[0, 2]
    ax.imshow(img, extent=[160, 338, 205, 58])
    for p in data["xu_song_2022_fig4"]["points"]:
        ax.plot(p["pdf_xy"][0], p["pdf_xy"][1], "c+", ms=10, mew=1.5)
    ax.set_title("Xu&Song 2022 Fig 4 overlay")

    # 4. Gomé 2020 Fig 16
    doc_g = pymupdf.open(PDF_DIR / "2002.07435.pdf")
    pix = doc_g[14].get_pixmap(dpi=250, clip=pymupdf.Rect(180, 62, 445, 258))
    img = np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width, pix.n)
    ax = axes[1, 0]
    ax.imshow(img, extent=[180, 445, 258, 62])
    for p in data["gome_2020_fig16"]["points"]:
        ax.plot(p["pdf_xy"][0], p["pdf_xy"][1], "c+", ms=8, mew=1.2)
    ax.set_title("Gomé 2020 Fig 16 overlay")

    # 5. Mukund 2025 Fig 2b
    doc_m = pymupdf.open(PDF_DIR / "2112.06537.pdf")
    pix = doc_m[3].get_pixmap(dpi=250, clip=pymupdf.Rect(320, 45, 540, 222))
    img = np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width, pix.n)
    ax = axes[1, 1]
    ax.imshow(img, extent=[320, 540, 222, 45])
    colors = {"Re600": "lime", "Re620": "cyan", "Re630": "magenta"}
    for k, pts in data["mukund_2025_fig2"]["fig2b_exp_curves"].items():
        for p in pts:
            ax.plot(p["pdf_xy"][0], p["pdf_xy"][1], "+", color=colors[k], ms=8, mew=1.2)
    ax.set_title("Mukund 2025 Fig 2(b) overlay")

    # 6. Mukund 2025 Fig 2c
    pix = doc_m[3].get_pixmap(dpi=250, clip=pymupdf.Rect(75, 255, 295, 435))
    img = np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width, pix.n)
    ax = axes[1, 2]
    ax.imshow(img, extent=[75, 295, 435, 255])
    for p in data["mukund_2025_fig2"]["fig2c_dns_loc_Re620"]:
        ax.plot(p["pdf_xy"][0], p["pdf_xy"][1], "y+", ms=9, mew=1.5)
    ax.set_title("Mukund 2025 Fig 2(c) DNS Re=620 overlay")

    plt.tight_layout()
    plt.savefig(TMP_DIR / "verify_extraction.png", dpi=150)
    plt.close()


def main():
    data = {
        "wu_song_2026_fig4b": extract_wu_song_2026_fig4b(),
        "wu_song_2026_fig3b": extract_wu_song_2026_fig3b(),
        "wu_song_2026_fig4a": extract_wu_song_2026_fig4a(),
        "wu_song_2026_fig3a": extract_wu_song_2026_fig3a(),
        "wu_song_2026_fig1a": extract_wu_song_2026_fig1a(),
        "xu_song_2022_fig4": extract_xu_song_2022_fig4(),
        "gome_2020_fig16": extract_gome_2020_fig16(),
        "mukund_2025_fig2": extract_mukund_2025_fig2(),
    }
    (OUT_DIR / "extracted_data.json").write_text(json.dumps(data, indent=2))

    print("=== Wu & Song (2026) Fig. 4(b) ===")
    print(f"  dashed fit max |log resid| = {data['wu_song_2026_fig4b']['dashed_max_abs_log_resid']:.2e}")
    for p in data["wu_song_2026_fig4b"]["points"]:
        print(f"  Re={p['Re_nom']} ({p['Re']:6.2f})  tau={p['tau']:9.2f}  CI=[{p['ci95_lo']:9.2f}, {p['ci95_hi']:9.2f}]  hi/lo={p['hi_over_lo']:.4f}  {p['source_marker']}")

    print("\n=== Wu & Song (2026) Fig. 3(b) ===")
    print(f"  decade spacing diff = {data['wu_song_2026_fig3b']['decade_spacing_diff_pt']:.4f} pt")
    for p in data["wu_song_2026_fig3b"]["points"]:
        print(f"  Re={p['Re']}  L={p['L']:6.2f}  tau={p['tau']:9.2f}  CI=[{p['ci95_lo']:9.2f}, {p['ci95_hi']:9.2f}]  hi/lo={p['hi_over_lo']:.4f}")

    print("\n=== Wu & Song (2026) Fig. 4(a) fit lines ===")
    print("  max_log10_S_grid_resid =", f"{data['wu_song_2026_fig4a']['max_log10_S_grid_resid']:.2e}")
    print(" ", data["wu_song_2026_fig4a"]["fit_lines"])

    print("\n=== Wu & Song (2026) Fig. 3(a) fit lines ===")
    print("  t0_line =", data["wu_song_2026_fig3a"]["t0_line"])
    for fl in data["wu_song_2026_fig3a"]["fit_lines"]:
        print(" ", fl)

    print("\n=== Xu & Song (2022) Fig. 4 ===")
    for p in data["xu_song_2022_fig4"]["points"]:
        print(f"  L={p['L']}  Re={p['Re_nom']} ({p['Re']:6.2f})  tau={p['tau']:9.2f}  CI=[{p['ci95_lo']:9.2f}, {p['ci95_hi']:9.2f}]  hi/lo={p['hi_over_lo']:.4f}")

    print("\n=== Gomé et al. (2020) Fig. 16 (y_resid =", f"{data['gome_2020_fig16']['y_resid_log10']:.2e}) ===")
    for p in data["gome_2020_fig16"]["points"]:
        print(f"  {p['kind']:9s}  Re={p['Re_nom']:4d} ({p['Re']:7.2f})  tau={p['tau']:10.1f}  CI=[{p['ci95_lo']:10.1f}, {p['ci95_hi']:10.1f}]")

    print("\n=== Mukund et al. (2025) Fig. 2 Weibull calibration check ===")
    for k, v in data["mukund_2025_fig2"]["weibull_curve_calibration_check"].items():
        print(f"  {k:15s}: n={v['n_verts']:4d}, med|dlog10S|={v['median_abs_log10_S_resid']:.4f}, max={v['max_abs_log10_S_resid']:.4f}")
    print("  Fig 2(b) counts:", {k: len(v) for k, v in data["mukund_2025_fig2"]["fig2b_exp_curves"].items()})
    print("  Fig 2(c) DNS loc Re=620 count:", len(data["mukund_2025_fig2"]["fig2c_dns_loc_Re620"]))
    print("  Fig 2(c) DNS per Re=730 count:", len(data["mukund_2025_fig2"]["fig2c_dns_per_Re730"]))

    make_overlay_verification(data)
    print("\nSaved verify_extraction.png")


if __name__ == "__main__":
    main()
