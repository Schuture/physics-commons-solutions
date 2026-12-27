"""Extract exact machine-precision vector data from arXiv:2601.07917v2 PDF figures.

Saves bifrost_data.json in the script directory (Figs. 3, 4, 5, 9, 10, 11, B1, C1)
and prints cross-checks against the paper text and Eqs. (B1)-(B2).
"""
import json
import os
import sys
import numpy as np
import pymupdf

HERE = os.path.dirname(os.path.abspath(__file__))
PDF_PATH = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "2601.07917v2.pdf")
OUT_JSON = os.path.join(HERE, "bifrost_data.json")


def get_box_drawings(page, box, pad=0.6):
    x0, y0, x1, y1 = box
    return [
        d for d in page.get_drawings()
        if d["rect"].x0 >= x0 - pad and d["rect"].x1 <= x1 + pad
        and d["rect"].y0 >= y0 - pad and d["rect"].y1 <= y1 + pad
    ]


def is_tick(d, box, max_len=6.5):
    r = d["rect"]
    x0, y0, x1, y1 = box
    if r.width < 0.15 and r.height <= max_len:
        if abs(r.y0 - y0) < 1.0 or abs(r.y1 - y1) < 1.0:
            return True
    if r.height < 0.15 and r.width <= max_len:
        if abs(r.x0 - x0) < 1.0 or abs(r.x1 - x1) < 1.0:
            return True
    return False


def xy_to_data(x, y, box, xlim, ylim, logx=False, logy=False):
    x0, y0, x1, y1 = box
    fx = (x - x0) / (x1 - x0)
    fy = (y1 - y) / (y1 - y0)
    if logx:
        vx = 10.0 ** (np.log10(xlim[0]) + fx * (np.log10(xlim[1]) - np.log10(xlim[0])))
    else:
        vx = xlim[0] + fx * (xlim[1] - xlim[0])
    if logy:
        vy = 10.0 ** (np.log10(ylim[0]) + fy * (np.log10(ylim[1]) - np.log10(ylim[0])))
    else:
        vy = ylim[0] + fy * (ylim[1] - ylim[0])
    return float(vx), float(vy)


def path_to_xy(d, box, xlim, ylim, logx=False, logy=False):
    pts = []
    for it in d["items"]:
        if it[0] == "l":
            if not pts:
                pts.append((it[1].x, it[1].y))
            pts.append((it[2].x, it[2].y))
    return [xy_to_data(px, py, box, xlim, ylim, logx, logy) for px, py in pts]


def infer_log_ylim_from_ticks(box, yticks_decades):
    """Given {pdf_y: log10_value} for two major ticks, solve exact box ylim."""
    ys = list(yticks_decades.keys())
    vs = list(yticks_decades.values())
    slope = (vs[1] - vs[0]) / (ys[1] - ys[0])  # log10 per pt (negative)
    lo = 10.0 ** (vs[0] + slope * (box[3] - ys[0]))
    hi = 10.0 ** (vs[0] + slope * (box[1] - ys[0]))
    return (float(lo), float(hi))


def extract_fig_b1(doc):
    p = doc[25]
    box = (338.08, 101.94, 538.50, 189.82)
    drws = get_box_drawings(p, box)
    yticks = sorted(set(round(d["rect"].y0, 3) for d in drws if d["rect"].height < 0.15 and 2.0 < d["rect"].width < 6.0 and abs(d["rect"].x0 - box[0]) < 1.0))
    # yticks: [130.32 (10^3), 189.82 (10^2)]
    ylim = infer_log_ylim_from_ticks(box, {yticks[0]: 3.0, yticks[1]: 2.0})
    xlim = (0.1, 10.0)
    pts = []
    red_line = None
    for d in drws:
        r = d["rect"]
        col = d["color"]
        if r.width > 50 and col is not None and col[0] > 0.7 and col[1] < 0.2:
            red_line = path_to_xy(d, box, xlim, ylim, True, True)
        if 1.0 < r.width < 6.5 and 1.0 < r.height < 6.5 and not is_tick(d, box):
            if col is not None and max(col) < 0.2 and d["fill"] is None:
                cx, cy = 0.5 * (r.x0 + r.x1), 0.5 * (r.y0 + r.y1)
                pts.append(xy_to_data(cx, cy, box, xlim, ylim, True, True))
    pts.sort(key=lambda z: (z[0], z[1]))
    # Group by f_wind
    groups = {}
    for fx, my in pts:
        key = round(float(np.log2(fx)), 1)
        f_exact = float(2.0 ** round(key))
        groups.setdefault(f_exact, []).append(my)
    # Fit OLS on log10(M) vs log10(f)
    xs_all = np.array([np.log10(f) for f, ms in groups.items() for _ in ms])
    ys_all = np.array([np.log10(m) for f, ms in groups.items() for m in ms])
    slope_all, inter_all = np.polyfit(xs_all, ys_all, 1)
    # Means & maxes per f_wind
    f_vals = sorted(groups.keys())
    means = [float(np.mean(groups[f])) for f in f_vals]
    geomeans = [float(10 ** np.mean(np.log10(groups[f]))) for f in f_vals]
    maxs = [float(np.max(groups[f])) for f in f_vals]
    s_mean, i_mean = np.polyfit(np.log10(f_vals), np.log10(means), 1)
    s_geo, i_geo = np.polyfit(np.log10(f_vals), np.log10(geomeans), 1)
    s_max, i_max = np.polyfit(np.log10(f_vals), np.log10(maxs), 1)
    # Red line slope
    s_red, i_red = np.polyfit(np.log10([z[0] for z in red_line]), np.log10([z[1] for z in red_line]), 1)
    return {
        "box": list(box), "xlim": list(xlim), "ylim": list(ylim),
        "n_points": len(pts),
        "f_wind_groups": {str(k): v for k, v in sorted(groups.items())},
        "ols_all_log10": [float(slope_all), float(inter_all)],
        "ols_mean_log10": [float(s_mean), float(i_mean)],
        "ols_geomean_log10": [float(s_geo), float(i_geo)],
        "ols_max_log10": [float(s_max), float(i_max)],
        "red_line_ols_log10": [float(s_red), float(i_red)],
        "summary_table": [
            {"f_wind": f, "n": len(groups[f]), "mean": float(np.mean(groups[f])),
             "median": float(np.median(groups[f])), "std": float(np.std(groups[f], ddof=1)),
             "min": float(np.min(groups[f])), "max": float(np.max(groups[f]))}
            for f in f_vals
        ],
    }


def extract_fig_c1(doc):
    p = doc[26]
    box = (75.50, 102.16, 278.56, 258.03)
    drws = get_box_drawings(p, box)
    yticks = sorted(set(round(d["rect"].y0, 3) for d in drws if d["rect"].height < 0.15 and 1.5 < d["rect"].width < 6.0 and abs(d["rect"].x0 - box[0]) < 1.0))
    # 3 major ticks: 10^4 (top), 10^3 (mid), 10^2 (bottom)
    ylim = infer_log_ylim_from_ticks(box, {yticks[0]: 4.0, yticks[-1]: 2.0})
    xlim = (0.0, 4.0)
    uncapped, capped = [], []
    for d in drws:
        if len(d["items"]) >= 50 and d["fill"] is None and d["color"] is not None:
            pts = path_to_xy(d, box, xlim, ylim, False, True)
            if d["color"][0] < 0.2:
                uncapped.append(pts)
            else:
                capped.append(pts)
    return {"box": list(box), "xlim": list(xlim), "ylim": list(ylim), "uncapped": uncapped, "capped": capped}


def extract_fig_9(doc):
    p = doc[14]
    boxes = [
        ("m_star", (80.93, 102.74, 194.35, 275.83)),
        ("m_gain", (197.16, 102.74, 310.26, 275.83)),
        ("m_coll", (313.38, 102.74, 426.49, 275.83)),
        ("m_wind", (429.29, 102.74, 542.71, 275.83)),
    ]
    # Use panel 1's major yticks (10^4, 10^3, 10^2)
    drws0 = get_box_drawings(p, boxes[0][1])
    yt = sorted(set(round(d["rect"].y0, 3) for d in drws0 if d["rect"].height < 0.15 and 1.5 < d["rect"].width < 6.0 and abs(d["rect"].x0 - boxes[0][1][0]) < 1.0))
    ylim = infer_log_ylim_from_ticks(boxes[0][1], {yt[0]: 4.0, yt[-1]: 2.0})
    # Check xticks (0, 1, 2, 3, 4 Myr -> note box goes slightly past 4 Myr!)
    xt = sorted(set(round(d["rect"].x0, 3) for d in drws0 if d["rect"].width < 0.15 and 1.5 < d["rect"].height < 6.0 and abs(d["rect"].y1 - boxes[0][1][3]) < 1.0))
    xlim_end = 4.0 * (boxes[0][1][2] - boxes[0][1][0]) / (xt[-1] - xt[0])
    xlim = (0.0, float(xlim_end))
    out = {"ylim": list(ylim), "xlim_panel0": list(xlim)}
    for name, box in boxes:
        drws = get_box_drawings(p, box)
        xt_i = sorted(set(round(d["rect"].x0, 3) for d in drws if d["rect"].width < 0.15 and 1.5 < d["rect"].height < 6.0 and abs(d["rect"].y1 - box[3]) < 1.0))
        x_end_i = 4.0 * (box[2] - box[0]) / (xt_i[-1] - xt_i[0]) if len(xt_i) >= 2 else xlim_end
        z001, z010 = [], []
        for d in drws:
            if len(d["items"]) >= 50 and d["fill"] is None and d["color"] is not None:
                pts = path_to_xy(d, box, (0.0, float(x_end_i)), ylim, False, True)
                if d["color"][0] < 0.2:
                    z001.append(pts)
                elif d["color"][0] > 0.6:
                    z010.append(pts)
        out[name] = {"HD9Z1_0p01Zsun": z001, "HD9Z2_0p10Zsun": z010}
    return out


def extract_fig_10(doc):
    p = doc[14]
    box = (341.39, 412.09, 541.86, 573.01)
    # yticks: 10^-1, 10^-2, 10^-3, 10^-4, 10^-5, 10^-6
    xlim = (0.0, 4.0)
    ylim = (1e-6, 1e-1)
    drws = get_box_drawings(p, box)
    loss_z001, loss_z010 = [], []
    gain_z001, gain_z010 = [], []
    for d in drws:
        col = d["color"]
        fill = d["fill"]
        if len(d["items"]) >= 50 and fill is None and col is not None:
            pts = path_to_xy(d, box, xlim, ylim, False, True)
            if col[0] < 0.2:
                loss_z001.append(pts)
            elif col[0] > 0.6:
                loss_z010.append(pts)
        # Small filled circle dots for gain rate
        r = d["rect"]
        if 0.5 < r.width < 3.5 and 0.5 < r.height < 3.5 and fill is not None and not is_tick(d, box):
            cx, cy = 0.5 * (r.x0 + r.x1), 0.5 * (r.y0 + r.y1)
            pt = xy_to_data(cx, cy, box, xlim, ylim, False, True)
            if fill[0] < 0.2 and fill[2] > 0.5:
                gain_z001.append(pt)
            elif fill[0] > 0.6 and fill[1] < 0.5:
                gain_z010.append(pt)
    gain_z001.sort()
    gain_z010.sort()
    return {
        "box": list(box), "xlim": list(xlim), "ylim": list(ylim),
        "loss_z001": loss_z001, "loss_z010": loss_z010,
        "n_gain_dots_z001": len(gain_z001), "n_gain_dots_z010": len(gain_z010),
        "gain_dots_z001": gain_z001, "gain_dots_z010": gain_z010,
    }


def extract_fig_3(doc):
    """Extract IMBH formation fraction f_IMBH(M_bullet > 300 M_sun) for all 45 IM3 cells (Fig. 3)."""
    p = doc[9]  # page 10
    box = (70.86, 102.04, 256.04, 236.72)
    drws = get_box_drawings(p, box, pad=1.0)
    xt = sorted(set(round(d["rect"].x0, 3) for d in drws if d["rect"].width < 0.2 and 1.5 < d["rect"].height < 6.0 and abs(d["rect"].y1 - box[3]) < 1.0))
    yt = sorted(set(round(d["rect"].y0, 3) for d in drws if d["rect"].height < 0.2 and 1.5 < d["rect"].width < 6.0 and abs(d["rect"].x0 - box[0]) < 1.0))
    slope_x = (0.0 - (-2.0)) / (xt[-1] - xt[0])
    xlim = (float(10 ** (-2.0 + slope_x * (box[0] - xt[0]))), float(10 ** (-2.0 + slope_x * (box[2] - xt[0]))))
    slope_y = (0.0 - 1.0) / (yt[-1] - yt[0])
    ylim = (float(1.0 + slope_y * (box[3] - yt[0])), float(1.0 + slope_y * (box[1] - yt[0])))
    z_grid = [0.010, 0.018, 0.032, 0.056, 0.100, 0.178, 0.316, 0.562, 1.000]
    curves = {}
    for d in drws:
        if len(d["items"]) == 8 and d["fill"] is None and d["color"] is not None:
            c = tuple(round(v, 2) for v in d["color"])
            pts = path_to_xy(d, box, xlim, ylim, True, False)
            # Match color from Fig. 3 legend: blue=1.4e4, red=2.9e4, yellow=6.3e4, purple=1.4e5, green=2.9e5
            if c[2] > 0.7 and c[0] < 0.1:
                label = "Sigma_1.37e4"
            elif c[0] > 0.8 and c[1] < 0.4:
                label = "Sigma_2.94e4"
            elif c[0] > 0.8 and c[1] > 0.6:
                label = "Sigma_6.34e4"
            elif c[2] > 0.4:
                label = "Sigma_1.37e5"
            elif c[1] > 0.5:
                label = "Sigma_2.94e5"
            else:
                label = f"other_{c}"
            # Snap x to Table 1 Z grid and clamp f_IMBH to [0, 1] rounded to 0.1 (10 realizations)
            curves[label] = [[z_grid[i], round(max(0.0, min(1.0, pts[i][1])), 2)] for i in range(min(len(pts), len(z_grid)))]
    return {"box": list(box), "xlim": list(xlim), "ylim": list(ylim), "curves": curves}


def extract_fig_4(doc):
    """Extract all 5 IM3 panels (45 cells): stellar BH floor and runaway IMBH curves (plus 22 non-detections)."""
    p = doc[10]  # page 11
    panels = [
        ("Sigma_1.37e4", 1.37e4, (76.7, 101.91, 278.03, 181.46)),
        ("Sigma_2.94e4", 2.94e4, (76.7, 186.77, 278.03, 266.32)),
        ("Sigma_6.34e4", 6.34e4, (76.7, 271.62, 278.03, 350.88)),
        ("Sigma_1.37e5", 1.366e5, (76.7, 356.18, 278.03, 435.73)),
        ("Sigma_2.94e5", 2.943e5, (76.7, 441.03, 278.03, 520.59)),
    ]
    z_grid = [0.010, 0.018, 0.032, 0.056, 0.100, 0.178, 0.316, 0.562, 1.000]
    out_panels = {}
    all_cells = []
    for label, sh_val, box in panels:
        drws = get_box_drawings(p, box, pad=1.0)
        xt = sorted(set(round(d["rect"].x0, 3) for d in drws if d["rect"].width < 0.2 and 1.5 < d["rect"].height < 6.0 and abs(d["rect"].y1 - box[3]) < 1.0))
        yt = sorted(set(round(d["rect"].y0, 3) for d in drws if d["rect"].height < 0.2 and 1.5 < d["rect"].width < 6.0 and abs(d["rect"].x0 - box[0]) < 1.0))
        ylim = infer_log_ylim_from_ticks(box, {yt[0]: 3.0, yt[1]: 2.0})
        slope_x = (0.0 - (-2.0)) / (xt[-1] - xt[0])
        xlim = (float(10 ** (-2.0 + slope_x * (box[0] - xt[0]))), float(10 ** (-2.0 + slope_x * (box[2] - xt[0]))))
        sbh_pts, imbh_pts = [], []
        for d in drws:
            if 5 <= len(d["items"]) <= 12 and d["fill"] is None and d["color"] is not None:
                c = tuple(round(v, 2) for v in d["color"])
                pts = path_to_xy(d, box, xlim, ylim, True, True)
                if c[0] > 0.5:
                    sbh_pts = pts
                elif c[2] > 0.5:
                    imbh_pts = pts
        # Snap to exact Z grid
        imbh_map = {}
        for zv, mv in imbh_pts:
            zs = min(z_grid, key=lambda z0: abs(np.log10(z0 / zv)))
            imbh_map[zs] = round(mv, 2)
        sbh_map = {}
        for zv, mv in sbh_pts:
            zs = min(z_grid, key=lambda z0: abs(np.log10(z0 / zv)))
            sbh_map[zs] = round(mv, 2)
        out_panels[label] = {
            "Sigma_h": sh_val,
            "stellar_bh": [[z, sbh_map.get(z, None)] for z in z_grid],
            "runaway_imbh": [[z, imbh_map[z]] for z in z_grid if z in imbh_map],
            "nondetection_Z": [z for z in z_grid if z not in imbh_map],
        }
        for z in z_grid:
            all_cells.append({
                "Sigma_h": sh_val,
                "Z_rel": z,
                "has_runaway_imbh": (z in imbh_map),
                "M_imbh_obs": imbh_map.get(z, 0.0),
                "M_stellar_bh_obs": sbh_map.get(z, 0.0),
            })
    return {"panels": out_panels, "im3_45_cells": all_cells}


def extract_fig_5(doc):
    p = doc[10]
    box = (339.51, 102.18, 540.90, 248.22)
    drws = get_box_drawings(p, box)
    xt = sorted(set(round(d["rect"].x0, 3) for d in drws if d["rect"].width < 0.15 and 1.5 < d["rect"].height < 6.0 and abs(d["rect"].y1 - box[3]) < 1.0))
    yt = sorted(set(round(d["rect"].y0, 3) for d in drws if d["rect"].height < 0.15 and 1.5 < d["rect"].width < 6.0 and abs(d["rect"].x0 - box[0]) < 1.0))
    # xticks: 10^-2, 10^-1, 10^0
    slope_x = (0.0 - (-2.0)) / (xt[-1] - xt[0])
    xlim = (float(10 ** (-2.0 + slope_x * (box[0] - xt[0]))), float(10 ** (-2.0 + slope_x * (box[2] - xt[0]))))
    # yticks: 10^3, 10^2
    ylim = infer_log_ylim_from_ticks(box, {yt[0]: 3.0, yt[1]: 2.0})
    curves = {}
    for d in drws:
        if 4 <= len(d["items"]) <= 12 and d["fill"] is None and d["color"] is not None:
            c = tuple(round(v, 2) for v in d["color"])
            pts = path_to_xy(d, box, xlim, ylim, True, True)
            # Match color from Fig 5 legend: yellow=6.3e4, purple=1.4e5, green=2.9e5
            if c[0] > 0.8:
                label = "Sigma_6.34e4"
            elif c[2] > 0.4:
                label = "Sigma_1.37e5"
            elif c[1] > 0.5:
                label = "Sigma_2.94e5"
            else:
                label = f"other_{c}"
            curves[label] = pts
    return {"box": list(box), "xlim": list(xlim), "ylim": list(ylim), "curves": curves}


def extract_fig_11(doc):
    p = doc[15]
    box = (336.90, 113.49, 541.57, 269.35)
    drws = get_box_drawings(p, box)
    yt = sorted(set(round(d["rect"].y0, 3) for d in drws if d["rect"].height < 0.15 and 1.5 < d["rect"].width < 6.0 and abs(d["rect"].x0 - box[0]) < 1.0))
    # yt = [2.0e4, 1.5e4, 1.0e4, 0.5e4] linear y
    slope_y = (5000.0 - 20000.0) / (yt[-1] - yt[0])
    ylim = (float(20000.0 + slope_y * (box[3] - yt[0])), float(20000.0 + slope_y * (box[1] - yt[0])))
    xlim = (0.0, 4.0)
    curves = {"vink18": [], "vink18_coll": [], "capped_1p5e-4": []}
    for d in drws:
        if len(d["items"]) >= 50 and d["fill"] is None and d["color"] is not None:
            pts = path_to_xy(d, box, xlim, ylim, False, False)
            c = d["color"]
            if max(c) < 0.1:
                curves["capped_1p5e-4"].append(pts)
            elif c[0] < 0.2:
                curves["vink18"].append(pts)
            else:
                curves["vink18_coll"].append(pts)
    return {"box": list(box), "xlim": list(xlim), "ylim": list(ylim), "curves": curves}


def main():
    doc = pymupdf.open(PDF_PATH)
    data = {
        "source": "Rantala et al. (2026), MNRAS 549, 4, arXiv:2601.07917v2 (vector PDF extraction)",
        "fig_3": extract_fig_3(doc),
        "fig_4": extract_fig_4(doc),
        "fig_b1": extract_fig_b1(doc),
        "fig_c1": extract_fig_c1(doc),
        "fig_9": extract_fig_9(doc),
        "fig_10": extract_fig_10(doc),
        "fig_11": extract_fig_11(doc),
        "fig_5": extract_fig_5(doc),
    }
    with open(OUT_JSON, "w") as f:
        json.dump(data, f, indent=2)

    # ---- Cross-checks against paper text & equations ----
    b1 = data["fig_b1"]
    print("=== Fig B1 verification (vs Eqs B1-B2: mean -0.12±0.01, +3.07±0.01; max -0.08±0.02, +3.18±0.01) ===")
    print(f"  n_points={b1['n_points']}, ylim={b1['ylim']}")
    print(f"  OLS all:     slope={b1['ols_all_log10'][0]:.4f}, inter={b1['ols_all_log10'][1]:.4f}")
    print(f"  OLS mean:    slope={b1['ols_mean_log10'][0]:.4f}, inter={b1['ols_mean_log10'][1]:.4f}")
    print(f"  OLS geomean: slope={b1['ols_geomean_log10'][0]:.4f}, inter={b1['ols_geomean_log10'][1]:.4f}")
    print(f"  OLS max:     slope={b1['ols_max_log10'][0]:.4f}, inter={b1['ols_max_log10'][1]:.4f}")
    print(f"  Red line:    slope={b1['red_line_ols_log10'][0]:.4f}, inter={b1['red_line_ols_log10'][1]:.4f}")
    for row in b1["summary_table"]:
        print(f"    f={row['f_wind']:5.3f}: n={row['n']}, mean={row['mean']:6.1f}, med={row['median']:6.1f}, min={row['min']:6.1f}, max={row['max']:6.1f}")

    print("\n=== Fig 9 verification (text: HD9Z1 m_max 6131-7263, M_bh 4747-5988, gain 17367, coll 4883, wind 6590; HD9Z2 m_max 4496-5413, M_bh 2118-2302, gain 21621, coll 6144, wind 13500) ===")
    f9 = data["fig_9"]
    for zkey in ["HD9Z1_0p01Zsun", "HD9Z2_0p10Zsun"]:
        m_maxs = [max(p[1] for p in c) for c in f9["m_star"][zkey]]
        m_ends = [c[-1][1] for c in f9["m_star"][zkey]]
        g_ends = [c[-1][1] for c in f9["m_gain"][zkey]]
        c_ends = [c[-1][1] for c in f9["m_coll"][zkey]]
        w_ends = [c[-1][1] for c in f9["m_wind"][zkey]]
        t_ends = [c[-1][0] for c in f9["m_star"][zkey]]
        print(f"  {zkey}: t_end={[round(x,2) for x in t_ends]}")
        print(f"    m_max={[round(x,0) for x in m_maxs]}, m_end={[round(x,0) for x in m_ends]}")
        print(f"    gain={[round(x,0) for x in g_ends]}, coll={[round(x,0) for x in c_ends]}, wind={[round(x,0) for x in w_ends]}")

    print("\n=== Fig C1 verification (text: uncapped ~7000, capped >25000) ===")
    c1 = data["fig_c1"]
    print("  uncapped max/end:", [(round(max(p[1] for p in c),0), round(c[-1][1],0), round(c[-1][0],2)) for c in c1["uncapped"]])
    print("  capped   max/end:", [(round(max(p[1] for p in c),0), round(c[-1][1],0), round(c[-1][0],2)) for c in c1["capped"]])

    print("\n=== Fig 10 summary ===")
    f10 = data["fig_10"]
    print(f"  gain dots: z001={f10['n_gain_dots_z001']}, z010={f10['n_gain_dots_z010']}")
    for k in ["loss_z001", "loss_z010"]:
        print(f"  {k}: {len(f10[k])} curves, peak={ [round(max(p[1] for p in c),4) for c in f10[k]] }")

    print("\n=== Fig 3 & Fig 4 (45 IM3 cells: 23 detections + 22 non-detections) ===")
    f4 = data["fig_4"]
    n_det = sum(1 for c in f4["im3_45_cells"] if c["has_runaway_imbh"])
    n_non = sum(1 for c in f4["im3_45_cells"] if not c["has_runaway_imbh"])
    print(f"  IM3 total={len(f4['im3_45_cells'])}, detections={n_det}, non-detections={n_non}")
    for k, v in f4["panels"].items():
        print(f"  {k}: det={len(v['runaway_imbh'])}, nondet_Z={v['nondetection_Z']}")

    print("\n=== Fig 5 verification ===")
    for k, pts in data["fig_5"]["curves"].items():
        print(f"  {k}: {[(round(x,3), round(y,0)) for x,y in pts]}")

    print("\n=== Fig 11 verification (text: capped ~20000) ===")
    for k, cs in data["fig_11"]["curves"].items():
        print(f"  {k}: ends={[round(c[-1][1],0) for c in cs]}")


if __name__ == "__main__":
    main()
