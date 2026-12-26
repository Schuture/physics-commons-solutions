#!/usr/bin/env python3
"""Extract vector data points, tick marks, and reference curves from
Bos et al. (2025), arXiv:2508.15349v1 (PipePoole.pdf and VirkPrandtlLog.pdf),
and audit axis calibration against tick marks and exact analytical curves.

All extracted data are SECONDARY vector-digitized data from published figures,
NOT primary raw experimental tables.
"""
import csv
import json
import os
import sys
import numpy as np
import pymupdf

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
SRC_DIR = os.path.join(ROOT, ".tmp", "pc014272", "src_2508.15349")
OUT_DIR = os.path.dirname(os.path.abspath(__file__))
os.makedirs(OUT_DIR, exist_ok=True)

MAGENTA = (0.5800780057907104, 0.0, 0.8300780057907104)
GREEN = (0.0, 0.6191409826278687, 0.4499509930610657)
BLACK = (0.0, 0.0, 0.0)


def is_color(c, target, tol=1e-3):
    if c is None or len(c) != 3:
        return False
    return all(abs(a - b) < tol for a, b in zip(c, target))


def parse_gnuplot_pdf(pdf_path):
    doc = pymupdf.open(pdf_path)
    pg = doc[0]
    ds = pg.get_drawings()

    # Axis box: largest single-item rectangle/quad path
    boxes = [d["rect"] for d in ds if len(d["items"]) == 1 and d["items"][0][0] in ("re", "qu")]
    box = max(boxes, key=lambda r: r.width * r.height)

    # Ticks: short horizontal/vertical segments touching the box edges
    xticks_bottom, xticks_top = [], []
    yticks_left, yticks_right = [], []
    for d in ds:
        if not is_color(d["color"], BLACK):
            continue
        for it in d["items"]:
            if it[0] == "l":
                p1, p2 = it[1], it[2]
                # Horizontal tick
                if abs(p1.y - p2.y) < 1e-3 and 0.5 <= abs(p1.x - p2.x) <= 6.0:
                    xmin, xmax = min(p1.x, p2.x), max(p1.x, p2.x)
                    if abs(xmin - box.x0) < 0.2:
                        yticks_left.append((p1.y, xmax - xmin))
                    if abs(xmax - box.x1) < 0.2:
                        yticks_right.append((p1.y, xmax - xmin))
                # Vertical tick
                if abs(p1.x - p2.x) < 1e-3 and 0.5 <= abs(p1.y - p2.y) <= 6.0:
                    ymin, ymax = min(p1.y, p2.y), max(p1.y, p2.y)
                    if abs(ymax - box.y1) < 0.2:
                        xticks_bottom.append((p1.x, ymax - ymin))
                    if abs(ymin - box.y0) < 0.2:
                        xticks_top.append((p1.x, ymax - ymin))

    # Major ticks (longer ticks, e.g. >= 3.5 pt)
    def unique_sorted(lst, tol=0.05):
        lst = sorted(lst, key=lambda t: t[0])
        out = []
        for pos, ln in lst:
            if not out or abs(pos - out[-1][0]) > tol:
                out.append((pos, ln))
        return out

    xticks_bottom = unique_sorted(xticks_bottom)
    xticks_top = unique_sorted(xticks_top)
    yticks_left = unique_sorted(yticks_left)
    yticks_right = unique_sorted(yticks_right)

    # Data circles: magenta 4-bezier circles inside plot box (exclude legend!)
    circles = []
    center_dots = []
    for i, d in enumerate(ds):
        if is_color(d["color"], MAGENTA):
            ops = tuple(it[0] for it in d["items"])
            if ops == ("c", "c", "c", "c"):
                r = d["rect"]
                cx = 0.5 * (r.x0 + r.x1)
                cy = 0.5 * (r.y0 + r.y1)
                circles.append((cx, cy, r.width, r.height, i))
            elif ops == ("l",):
                p1, p2 = d["items"][0][1], d["items"][0][2]
                center_dots.append((0.5 * (p1.x + p2.x), 0.5 * (p1.y + p2.y), i))

    # Reference curves: long polylines (> 40 segments)
    curves = {}
    for i, d in enumerate(ds):
        if len(d["items"]) >= 50 and all(it[0] == "l" for it in d["items"]):
            pts = [(d["items"][0][1].x, d["items"][0][1].y)]
            for it in d["items"]:
                pts.append((it[2].x, it[2].y))
            pts = np.array(pts, dtype=float)
            if is_color(d["color"], GREEN):
                curves["theory"] = pts
            elif is_color(d["color"], BLACK):
                dash = (d.get("dashes") or "").strip()
                if dash.startswith("[") and not dash.startswith("[]"):
                    curves["newtonian"] = pts
                else:
                    # Wait: check if Virk is dotted/solid black in PDF
                    curves["virk_or_solid"] = pts
                    curves["virk_dash"] = dash
    return {
        "box": (box.x0, box.y0, box.x1, box.y1),
        "xticks_bottom": xticks_bottom,
        "xticks_top": xticks_top,
        "yticks_left": yticks_left,
        "yticks_right": yticks_right,
        "circles": circles,
        "center_dots": center_dots,
        "curves": curves,
        "words": [(w[0], w[1], w[2], w[3], w[4]) for w in pg.get_text("words")],
    }


def identify_legend_point(circles):
    """Legend sample circle sits inside the legend box (upper-left region,
    typically identical x to other legend entries and well above data)."""
    # Print all circles with low y (near top) to identify legend explicitly
    sorted_by_y = sorted(circles, key=lambda c: c[1])
    return sorted_by_y[:6]


def inspect_all():
    for name, fn in [("PipePoole", "PipePoole.pdf"), ("VirkPrandtlLog", "VirkPrandtlLog.pdf")]:
        info = parse_gnuplot_pdf(os.path.join(SRC_DIR, fn))
        print(f"\n================ {name} ================")
        print("Box:", info["box"])
        print("X ticks bottom:", info["xticks_bottom"])
        print("Y ticks left:", info["yticks_left"])
        print("Total magenta circles:", len(info["circles"]), "center_dots:", len(info["center_dots"]))
        print("Top 6 circles (by y, smaller=higher):", [(round(c[0], 2), round(c[1], 2), round(c[2], 2), c[4]) for c in identify_legend_point(info["circles"])])
        print("Rightmost 3 circles (by x):", [(round(c[0], 2), round(c[1], 2), c[4]) for c in sorted(info["circles"], key=lambda c: -c[0])[:3]])
        print("Leftmost 3 circles (by x):", [(round(c[0], 2), round(c[1], 2), c[4]) for c in sorted(info["circles"], key=lambda c: c[0])[:3]])
        print("Curves:", {k: (v.shape if isinstance(v, np.ndarray) else v) for k, v in info["curves"].items()})
        # Check circle vs center_dot agreement
        if len(info["circles"]) == len(info["center_dots"]):
            diffs = [np.hypot(c[0] - d[0], c[1] - d[1]) for c, d in zip(info["circles"], info["center_dots"])]
            print(f"Circle center vs dot max diff: {max(diffs):.4f} pt, mean: {np.mean(diffs):.4f} pt")
        # Print legend word positions
        print("Legend words:", [w for w in info["words"] if w[4] in ("Liverpool", "Experiments", "Theory", "Virk", "Newtonian")])


if __name__ == "__main__":
    inspect_all()
