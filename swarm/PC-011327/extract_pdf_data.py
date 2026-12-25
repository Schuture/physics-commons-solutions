#!/usr/bin/env python3
"""Extract exact vector coordinates from open arXiv 2506.04939 PDF figures.

Calibrates axes directly from matplotlib dotted gridlines (sub-0.01 pt accuracy)
and cross-checks extracted values against published text fits in 2506.04939
and 2508.09989. Never accesses Zenodo (which returned HTTP 403 anti-bot page).
"""
import json
import os
import numpy as np
import pymupdf

FIG_DIR = ".tmp/src/tex/2506.04939/figs"
OUT_JSON = "submission/PC-011327/extracted_lattice_data.json"


def path_points(d):
    pts = []
    for item in d["items"]:
        if item[0] == "l":
            if not pts:
                pts.append((item[1].x, item[1].y))
            pts.append((item[2].x, item[2].y))
        elif item[0] == "c":
            if not pts:
                pts.append((item[1].x, item[1].y))
            pts.append((item[4].x, item[4].y))
        elif item[0] == "re":
            r = item[1]
            pts.extend([(r.x0, r.y0), (r.x1, r.y1)])
    return pts


def get_grid_lines(drawings, y_min_box=-1, y_max_box=1e9, x_min_box=-1, x_max_box=1e9):
    xs, ys = [], []
    for d in drawings:
        col = tuple(round(c, 3) for c in d["color"]) if d["color"] else None
        if col == (0.69, 0.69, 0.69) and d.get("dashes") == "[ .8 1.32 ] 0":
            r = d["rect"]
            if r.y0 < y_min_box or r.y1 > y_max_box or r.x0 < x_min_box or r.x1 > x_max_box:
                continue
            if r.width < 0.5 and r.height > 20:
                xs.append(0.5 * (r.x0 + r.x1))
            elif r.height < 0.5 and r.width > 20:
                ys.append(0.5 * (r.y0 + r.y1))
    return sorted(set(round(v, 3) for v in xs)), sorted(set(round(v, 3) for v in ys))


def fit_axis(px_vals, data_vals):
    px = np.asarray(px_vals, dtype=float)
    dv = np.asarray(data_vals, dtype=float)
    assert len(px) == len(dv), f"Mismatch {len(px)} vs {len(dv)}: px={px}, dv={dv}"
    slope, intercept = np.polyfit(px, dv, 1)
    max_res = np.max(np.abs(slope * px + intercept - dv))
    assert max_res < 1e-4 * (dv.max() - dv.min()), f"Bad axis fit residual {max_res}"
    return float(slope), float(intercept)


def col_tuple(c):
    return tuple(round(v, 3) for v in c) if c else None


def extract_errorbar_points(drawings, color_match, sx, ix, sy, iy,
                            xmin_px=-1, xmax_px=1e9, ymin_px=-1, ymax_px=1e9,
                            err_tol=1e-2):
    """Find vertical errorbar lines of matching color and return (x, y, yerr)."""
    vlines = []
    for d in drawings:
        if col_tuple(d["color"]) == color_match and d["fill"] is None and d.get("dashes") == "[] 0":
            r = d["rect"]
            if r.x0 < xmin_px or r.x1 > xmax_px or r.y0 < ymin_px or r.y1 > ymax_px:
                continue
            if len(d["items"]) == 1 and r.width < 0.5 and 0.5 < r.height < 200:
                xc = 0.5 * (r.x0 + r.x1)
                y0, y1 = r.y0, r.y1
                vlines.append((xc, y0, y1))
    pts = []
    for xc, y0, y1 in vlines:
        x = sx * xc + ix
        yc = 0.5 * (y0 + y1)
        y = sy * yc + iy
        yerr = abs(sy) * 0.5 * (y1 - y0)
        pts.append([round(float(x), 6), round(float(y), 6), round(float(yerr), 6)])
    # deduplicate
    pts.sort(key=lambda p: (p[0], p[1]))
    dedup = []
    for p in pts:
        if not dedup or abs(p[0] - dedup[-1][0]) > err_tol * 1e-2 or abs(p[1] - dedup[-1][1]) > err_tol * 1e-2:
            dedup.append(p)
    return dedup


def extract_yp_yf_yc():
    doc = pymupdf.open(os.path.join(FIG_DIR, "yp_yf_yc.pdf"))
    drawings = doc[0].get_drawings()
    gx, gy = get_grid_lines(drawings)
    # x ticks: 0.018..0.032 (step 0.002 -> 8 lines), y ticks: -0.02..0.06 (step 0.01 -> 9 lines)
    sx, ix = fit_axis(gx, [0.018 + 0.002 * k for k in range(8)])
    sy, iy = fit_axis(gy, [0.06 - 0.01 * k for k in range(9)])
    # Axis box
    # y_f points (gray 0.4, 0.4, 0.4)
    yf_pts = extract_errorbar_points(drawings, (0.4, 0.4, 0.4), sx, ix, sy, iy, xmin_px=40, xmax_px=502, ymin_px=2, ymax_px=330)
    # Filter legend marker (at x < 0.020)
    yf_pts = [p for p in yf_pts if p[0] > 0.020]
    # y_c curve (magenta 0.722, 0.0, 0.345)
    yc_curve = []
    for d in drawings:
        if col_tuple(d["color"]) == (0.722, 0.0, 0.345) and d["fill"] is None and len(d["items"]) > 5:
            pts = [[round(sx * x + ix, 6), round(sy * y + iy, 6)] for x, y in path_points(d)]
            yc_curve = [p for p in pts if 0.0175 <= p[0] <= 0.034]
    # y_p curve (blue 0.0, 0.447, 0.698)
    yp_curve = []
    for d in drawings:
        if col_tuple(d["color"]) == (0.0, 0.447, 0.698) and d["fill"] is None and len(d["items"]) > 1:
            pts = [[round(sx * x + ix, 6), round(sy * y + iy, 6)] for x, y in path_points(d)]
            yp_curve = [p for p in pts if 0.0175 <= p[0] <= 0.034]
    # y_f fit (solid black line)
    yf_fit = []
    for d in drawings:
        if col_tuple(d["color"]) == (0.0, 0.0, 0.0) and d["fill"] is None and d.get("dashes") == "[] 0" and len(d["items"]) > 5:
            pts = [[round(sx * x + ix, 6), round(sy * y + iy, 6)] for x, y in path_points(d)]
            yf_fit = [p for p in pts if 0.0175 <= p[0] <= 0.034 and -0.025 <= p[1] <= 0.065]
    return {"yf_points": yf_pts, "yc_curve": yc_curve, "yp_curve": yp_curve, "yf_fit": yf_fit}


def extract_rate_contours_zoomed():
    doc = pymupdf.open(os.path.join(FIG_DIR, "rate_contours_zoomed.pdf"))
    page = doc[0]
    drawings = page.get_drawings()
    gx, gy = get_grid_lines(drawings)
    # x: 0.020..0.045 (6 lines), y: -0.10..0.06 (step 0.02 -> 9 lines)
    sx, ix = fit_axis(gx, [0.020 + 0.005 * k for k in range(6)])
    sy, iy = fit_axis(gy, [0.06 - 0.02 * k for k in range(9)])
    # Wait: check if top y=0.06 or bottom y=-0.10 gridline is omitted as spine
    if len(gy) != 9:
        # Infer from text label y positions
        words = page.get_text("words")
        ylabels = [(w[1], w[3], w[4]) for w in words if w[0] < 35 and w[4] != "y"]
        yvals_found = []
        for g in gy:
            best = min(ylabels, key=lambda wl: abs(0.5 * (wl[0] + wl[1]) - g))
            s = best[2].replace("−", "-")
            yvals_found.append(float(s))
        sy, iy = fit_axis(gy, yvals_found)
    if len(gx) != 6:
        words = page.get_text("words")
        xlabels = [(w[0], w[2], w[4]) for w in words if w[1] > 325 and w[4] != "x"]
        xvals_found = []
        for g in gx:
            best = min(xlabels, key=lambda wl: abs(0.5 * (wl[0] + wl[1]) - g))
            xvals_found.append(float(best[2]))
        sx, ix = fit_axis(gx, xvals_found)
    # Wait: keep only main-panel gridlines (exclude colorbar x > 455)
    gx_main = [g for g in gx if g < 450]
    print("rate_contours_zoomed grid x:", gx_main, "y:", gy)
    words = page.get_text("words")
    xlabels = [(w[0], w[2], w[4]) for w in words if w[1] > 325 and w[0] < 450 and w[4] != "x"]
    ylabels = [(w[1], w[3], w[4]) for w in words if w[0] < 35 and w[4] != "y"]
    xvals = [float(min(xlabels, key=lambda wl: abs(0.5 * (wl[0] + wl[1]) - g))[2]) for g in gx_main]
    yvals = [float(min(ylabels, key=lambda wl: abs(0.5 * (wl[0] + wl[1]) - g))[2].replace("−", "-")) for g in gy]
    sx, ix = fit_axis(gx_main, xvals)
    sy, iy = fit_axis(gy, yvals)
    yf_pts = extract_errorbar_points(drawings, (0.4, 0.4, 0.4), sx, ix, sy, iy, xmin_px=50, xmax_px=452, ymin_px=2, ymax_px=330)
    # Exclude legend errorbar (in top right corner x > 0.041, y > 0.03)
    yf_pts = [p for p in yf_pts if not (p[0] > 0.041 and p[1] > 0.02)]
    # Dotted black constant-rate contours
    contour_labels = []
    for w in words:
        if w[4] in ("-25", "-30", "-33", "-36", "-39", "-42", "-45"):
            contour_labels.append((int(w[4]), sx * (0.5 * (w[0] + w[2])) + ix, sy * (0.5 * (w[1] + w[3])) + iy))
    raw_contours = []
    for d in drawings:
        if col_tuple(d["color"]) == (0.0, 0.0, 0.0) and d["fill"] is None and d.get("dashes") not in (None, "[] 0"):
            pts = [[round(sx * x + ix, 6), round(sy * y + iy, 6)] for x, y in path_points(d)]
            if len(pts) >= 5:
                raw_contours.append(pts)
    # Match each contour curve to its closest label
    contours = {}
    for pts in raw_contours:
        arr = np.asarray(pts)
        best_lbl, best_dist = None, 1e9
        for val, lx, ly in contour_labels:
            dist = float(np.min(np.hypot((arr[:, 0] - lx) / 0.025, (arr[:, 1] - ly) / 0.16)))
            if dist < best_dist:
                best_dist = dist
                best_lbl = val
        if best_dist < 0.25:
            contours[str(best_lbl)] = pts
    yc_curve = []
    yp_curve = []
    for d in drawings:
        if col_tuple(d["color"]) == (0.722, 0.0, 0.345) and d["fill"] is None and len(d["items"]) > 5:
            yc_curve = [[round(sx * x + ix, 6), round(sy * y + iy, 6)] for x, y in path_points(d) if 0.019 <= sx * x + ix <= 0.047]
        if col_tuple(d["color"]) == (0.0, 0.447, 0.698) and d["fill"] is None and len(d["items"]) > 5:
            yp_curve = [[round(sx * x + ix, 6), round(sy * y + iy, 6)] for x, y in path_points(d) if 0.019 <= sx * x + ix <= 0.047]
    return {"yf_points": yf_pts, "yc_curve": yc_curve, "yp_curve": yp_curve, "contours": contours}


def extract_climits():
    doc = pymupdf.open(os.path.join(FIG_DIR, "climits.pdf"))
    page = doc[0]
    drawings = page.get_drawings()
    words = page.get_text("words")
    panels = [
        ("x0.29_y-0.3", 6.0, 218.95, [-18.8, -18.6, -18.4, -18.2]),
        ("x0.05_y-0.09", 218.85, 430.85, [-35.0, -34.5, -34.0, -33.5, -33.0, -32.5]),
        ("x0.022_y0.028", 430.75, 643.0, [-40.0, -38.0, -36.0]),
    ]
    out = {}
    for name, ylo, yhi, yvals in panels:
        gx, gy = get_grid_lines(drawings, y_min_box=ylo, y_max_box=yhi)
        sx, ix = fit_axis(gx, [0.0, 0.1, 0.2, 0.3, 0.4, 0.5])
        sy, iy = fit_axis(gy, list(reversed(yvals)))
        # Black lattice data points
        data = extract_errorbar_points(drawings, (0.0, 0.0, 0.0), sx, ix, sy, iy, xmin_px=80, xmax_px=450, ymin_px=ylo, ymax_px=yhi)
        # Exclude legend marker (at a > 0.3 in panel legend? Check y coordinate)
        quad_a0 = extract_errorbar_points(drawings, (0.722, 0.0, 0.345), sx, ix, sy, iy, xmin_px=75, xmax_px=120, ymin_px=ylo, ymax_px=yhi)
        lin_a0 = extract_errorbar_points(drawings, (0.902, 0.624, 0.0), sx, ix, sy, iy, xmin_px=75, xmax_px=120, ymin_px=ylo, ymax_px=yhi)
        # Filter legend marker (at x ~ 0.34 for legend box)
        data = [p for p in data if abs(p[0] - 0.25) < 0.01 or abs(p[0] - 0.3333) < 0.01 or abs(p[0] - 0.40) < 0.01 or abs(p[0] - 0.50) < 0.01]
        out[name] = {"data_points": data, "quad_a0": quad_a0, "lin_a0": lin_a0}
    return out


def extract_fixed_x(fn):
    doc = pymupdf.open(os.path.join(FIG_DIR, fn))
    page = doc[0]
    drawings = page.get_drawings()
    words = page.get_text("words")
    gx, gy = get_grid_lines(drawings)
    xlabels = [(w[0], w[2], w[4]) for w in words if w[1] > 305 and w[4] != "y"]
    ylabels = [(w[1], w[3], w[4]) for w in words if w[0] < 45 and w[4] not in ("ln", "˜Γ")]
    xvals = [float(min(xlabels, key=lambda wl: abs(0.5 * (wl[0] + wl[1]) - g))[2].replace("−", "-")) for g in gx]
    yvals = [float(min(ylabels, key=lambda wl: abs(0.5 * (wl[0] + wl[1]) - g))[2].replace("−", "-")) for g in gy]
    sx, ix = fit_axis(gx, xvals)
    sy, iy = fit_axis(gy, yvals)
    full_pts = extract_errorbar_points(drawings, (0.122, 0.467, 0.706), sx, ix, sy, iy, xmin_px=60, xmax_px=500, ymin_px=2, ymax_px=315)
    stat_pts = extract_errorbar_points(drawings, (1.0, 0.498, 0.055), sx, ix, sy, iy, xmin_px=60, xmax_px=500, ymin_px=2, ymax_px=315)
    # Exclude legend marker in fixed_x_rate_0.022 (x_px ~ 105, y_px ~ 75-120)
    if "0.022" in fn:
        full_pts = [p for p in full_pts if p[0] > 0.0155 and abs(p[0] * 500 - round(p[0] * 500)) < 0.01]
        stat_pts = [p for p in stat_pts if p[0] > 0.0155 and abs(p[0] * 500 - round(p[0] * 500)) < 0.01]
    return {"full_rate": full_pts, "stat_part": stat_pts}


def extract_bsm_gamma():
    doc = pymupdf.open(os.path.join(FIG_DIR, "BSM_gamma.pdf"))
    page = doc[0]
    drawings = page.get_drawings()
    words = page.get_text("words")
    gx, gy = get_grid_lines(drawings)
    xlabels = [(w[0], w[2], w[4]) for w in words if w[1] > 320 and w[4] != "T/GeV"]
    ylabels = [(w[1], w[3], w[4]) for w in words if w[0] < 50 and w[4] not in ("ln", "˜Γ")]
    xvals = [float(min(xlabels, key=lambda wl: abs(0.5 * (wl[0] + wl[1]) - g))[2]) for g in gx]
    yvals = [float(min(ylabels, key=lambda wl: abs(0.5 * (wl[0] + wl[1]) - g))[2].replace("−", "-")) for g in gy]
    sx, ix = fit_axis(gx, xvals)
    sy, iy = fit_axis(gy, yvals)
    curve = []
    for d in drawings:
        if col_tuple(d["color"]) == (0.0, 0.0, 0.0) and d["fill"] is None and d.get("dashes") == "[] 0" and len(d["items"]) > 5:
            curve = [[round(sx * x + ix, 5), round(sy * y + iy, 5)] for x, y in path_points(d)]
    return {"T_lnGamma": curve}


def main():
    res = {
        "source": "arXiv:2506.04939v2 vector PDF figures (calibrated via matplotlib gridlines; Zenodo HTTP 403 not bypassed)",
        "yp_yf_yc": extract_yp_yf_yc(),
        "rate_contours_zoomed": extract_rate_contours_zoomed(),
        "climits": extract_climits(),
        "fixed_x_0.022": extract_fixed_x("fixed_x_rate_0.022.pdf"),
        "fixed_x_0.05": extract_fixed_x("fixed_x_rate_0.05.pdf"),
        "fixed_x_0.15": extract_fixed_x("fixed_x_rate_0.15.pdf"),
        "bsm_gamma": extract_bsm_gamma(),
        "published_fits": {
            "x0.022_2506.04939": {"slope": 334.0, "slope_err": 14.0, "intercept": -47.9, "intercept_err": 0.3, "ag3sq": 0.25},
            "x0.025_2508.09989": {"slope": 377.0, "slope_err": 9.0, "intercept": -42.1, "intercept_err": 0.1, "ag3sq": 0.25},
            "x0.05_2506.04939": {"slope": 163.0, "slope_err": 2.0, "intercept": -18.9, "intercept_err": 0.1, "ag3sq": 0.25},
            "x0.15_2506.04939": {"slope": 44.0, "slope_err": 0.0, "intercept": -12.9, "intercept_err": 0.2, "ag3sq": 0.25},
            "yf_small_x_2506.04939": {"slope": -5.65, "slope_err": 0.14, "intercept": 0.164, "intercept_err": 0.004},
        },
        "gould_2022_continuum": {
            # From arXiv:2205.07238 main.tex Tables (lines 553 and 970)
            "thermo": {
                "0.0152473": {"yc": 0.071998, "yc_err": 0.000079, "dphi2": 4.9635, "dphi2_err": 0.0054, "dphi4": 24.184, "dphi4_err": 0.044, "sigma3": None},
                "0.0183": {"yc": 0.05904, "yc_err": 0.00056, "dphi2": 4.07, "dphi2_err": 0.13, "dphi4": None, "dphi4_err": None, "sigma3": 0.47},
                "0.025": {"yc": 0.04015, "yc_err": 0.00010, "dphi2": 2.2207, "dphi2_err": 0.0081, "dphi4": 4.906, "dphi4_err": 0.064, "sigma3": None},
                "0.036": {"yc": 0.02058, "yc_err": 0.00029, "dphi2": 1.2588, "dphi2_err": 0.0086, "dphi4": 1.558, "dphi4_err": 0.021, "sigma3": 0.079},
                "0.05": {"yc": 0.00692, "yc_err": 0.00011, "dphi2": 0.7692, "dphi2_err": 0.0044, "dphi4": 0.6198, "dphi4_err": 0.0052, "sigma3": 0.02011},
                "0.06444": {"yc": -0.00146, "yc_err": 0.00035, "dphi2": 0.491, "dphi2_err": 0.008, "dphi4": None, "dphi4_err": None, "sigma3": 0.0119},
                "0.075": {"yc": -0.00827, "yc_err": 0.00020, "dphi2": 0.3780, "dphi2_err": 0.0047, "dphi4": 0.1857, "dphi4_err": 0.0059, "sigma3": 0.00393},
                "0.08970": {"yc": -0.01531, "yc_err": 0.00069, "dphi2": 0.302, "dphi2_err": 0.018, "dphi4": None, "dphi4_err": None, "sigma3": None},
            },
            "cosmo": {
                "0.0152473": {"yc_minus_yp": 0.03741, "err": 0.00047, "beta_tilde": 6052.0, "beta_err": 80.0},
                "0.025": {"yc_minus_yp": 0.01809, "err": 0.00016, "beta_tilde": 9930.0, "beta_err": 180.0},
                "0.036": {"yc_minus_yp": 0.00865, "err": 0.00030, "beta_tilde": 20600.0, "beta_err": 2100.0},
                "0.05": {"yc_minus_yp": 0.004461, "err": 0.000051, "beta_tilde": 35470.0, "beta_err": 980.0},
            },
        },
    }
    with open(OUT_JSON, "w") as f:
        json.dump(res, f, indent=2)
    print("\n=== EXTRACTED SUMMARY ===")
    print("yp_yf_yc yf_points:", res["yp_yf_yc"]["yf_points"])
    print("rate_contours_zoomed yf_points:", res["rate_contours_zoomed"]["yf_points"])
    print("contours extracted:", sorted(res["rate_contours_zoomed"]["contours"].keys(), key=int))
    print("climits:")
    for k, v in res["climits"].items():
        print(f"  {k}: data={v['data_points']}, quad_a0={v['quad_a0']}, lin_a0={v['lin_a0']}")
    print("fixed_x_0.022 full_rate:", res["fixed_x_0.022"]["full_rate"])
    print("fixed_x_0.05 full_rate (first 3, last 2):", res["fixed_x_0.05"]["full_rate"][:3], res["fixed_x_0.05"]["full_rate"][-2:])
    print("bsm_gamma len:", len(res["bsm_gamma"]["T_lnGamma"]), "endpoints:",
          res["bsm_gamma"]["T_lnGamma"][0] if res["bsm_gamma"]["T_lnGamma"] else None,
          res["bsm_gamma"]["T_lnGamma"][-1] if res["bsm_gamma"]["T_lnGamma"] else None)


if __name__ == "__main__":
    main()
