"""Extract exact machine-precision vector data from arXiv:2601.07917v2 PDF figures.

Saves work/PC-004039/bifrost_data.json and prints cross-checks against the paper text
and Eqs. (B1)-(B2).
"""
import json
import os
import numpy as np
import pymupdf

PDF_PATH = ".tmp/2601.07917.pdf"
OUT_JSON = "work/PC-004039/bifrost_data.json"
os.makedirs(os.path.dirname(OUT_JSON), exist_ok=True)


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

    print("\n=== Fig 5 verification ===")
    for k, pts in data["fig_5"]["curves"].items():
        print(f"  {k}: {[(round(x,3), round(y,0)) for x,y in pts]}")

    print("\n=== Fig 11 verification (text: capped ~20000) ===")
    for k, cs in data["fig_11"]["curves"].items():
        print(f"  {k}: ends={[round(c[-1][1],0) for c in cs]}")


if __name__ == "__main__":
    main()
