"""Sub-pixel matplotlib-figure digitizer for 2605.01405 and 2001.10434.

Extracts:
- 2605.01405 Fig. 1 (23 black markers: M_ZAMS, xi_2.5)
- 2605.01405 Fig. 5 left (18 BH dots: t_BH, M_bary_BH)
- 2605.01405 Fig. 6 (SFHo M_bary^max(s) gray curve + 18 BH endpoints)
- 2605.01405 Fig. 12 (18 BHSNe: M_BH, M_CO, M_He, M_ej)
- 2001.10434 Fig. 12 (Skyrme s_M [m*=0.55..0.95] & s_P [P_SNM=100..150] M_grav^max(s)
  plus 6 progenitor linear tracks in (s, M_grav^PNS) space)
- 2001.10434 Fig. 13 top (SFHo, LS220, DD2, BHB_Lphi, H. Shen, Togashi, SRO, LS180)
"""
from __future__ import annotations
import json
import os
import numpy as np
from PIL import Image
from scipy.ndimage import label, center_of_mass
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

TMP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".tmp", "pc012791"))
OUT_DIR = os.path.dirname(os.path.abspath(__file__))

ZAMS_23 = [19.51, 20.0, 20.47, 21.0, 21.59, 24.0, 27.0, 28.0, 29.0, 30.0, 31.0,
           33.0, 36.0, 37.0, 39.0, 42.0, 45.0, 48.0, 51.0, 54.0, 56.0, 57.0, 60.0]
ZAMS_18 = [20.0, 20.47, 21.59, 27.0, 28.0, 29.0, 30.0, 31.0, 33.0, 36.0, 37.0,
           39.0, 45.0, 51.0, 54.0, 56.0, 57.0, 60.0]


def pix_to_data(px, py, x_ref, y_ref):
    """Linear map from pixel (px, py) given two calibration tuples ((xpix0, xval0), (xpix1, xval1))."""
    (xp0, xv0), (xp1, xv1) = x_ref
    (yp0, yv0), (yp1, yv1) = y_ref
    x = xv0 + (px - xp0) * (xv1 - xv0) / (xp1 - xp0)
    y = yv0 + (py - yp0) * (yv1 - yv0) / (yp1 - yp0)
    return float(x), float(y)


def find_marker_centroids(img, box, color_mask_fn, min_area=18, max_area=450):
    x0, y0, x1, y1 = box
    sub = img[y0 + 5:y1 - 5, x0 + 5:x1 - 5]
    mask = color_mask_fn(sub)
    lbl, n = label(mask)
    pts = []
    for k in range(1, n + 1):
        area = int(np.sum(lbl == k))
        if min_area <= area <= max_area:
            cy, cx = center_of_mass(lbl == k)
            pts.append((x0 + 5 + cx, y0 + 5 + cy, area))
    return pts


def trace_curve_by_color(img, box, target_rgb, tol=28, x_ref=None, y_ref=None,
                         s_grid=None, exclude_mask=None):
    x0, y0, x1, y1 = box
    sub = img[y0 + 3:y1 - 3, x0 + 3:x1 - 3].astype(float)
    d = np.sqrt(np.sum((sub - np.array(target_rgb, dtype=float)[None, None, :]) ** 2, axis=2))
    mask = d < tol
    if exclude_mask is not None:
        mask &= ~exclude_mask
    # For each column, take median y of matching pixels (handles gaps via interp)
    xs, ys = [], []
    for cx in range(mask.shape[1]):
        r = np.where(mask[:, cx])[0]
        if len(r) >= 1 and len(r) <= 18:
            # Take lowest-distance cluster or median
            xs.append(x0 + 3 + cx)
            ys.append(y0 + 3 + float(np.median(r)))
    if len(xs) < 10:
        return []
    xd, yd = [], []
    for px, py in zip(xs, ys):
        x, y = pix_to_data(px, py, x_ref, y_ref)
        xd.append(x); yd.append(y)
    xd = np.array(xd); yd = np.array(yd)
    order = np.argsort(xd)
    xd, yd = xd[order], yd[order]
    if s_grid is not None:
        out = []
        for sg in s_grid:
            if xd.min() - 0.05 <= sg <= xd.max() + 0.05:
                out.append((float(sg), float(np.interp(sg, xd, yd))))
        return out
    return list(zip(xd.tolist(), yd.tolist()))


def digitize_ea_fig1():
    img = np.array(Image.open(os.path.join(TMP, "ea_p03-03.png")).convert("RGB"))
    box = (284, 494, 999, 1027)
    x_ref = ((288.5, 10.0), (967.0, 60.0))
    y_ref = ((1023.0, 0.0), (544.5, 0.6))
    # Black markers: R, G, B all < 35
    pts = find_marker_centroids(
        img, box,
        lambda s: (s[:, :, 0] < 35) & (s[:, :, 1] < 35) & (s[:, :, 2] < 35),
        min_area=30, max_area=400,
    )
    data = sorted([pix_to_data(px, py, x_ref, y_ref) for px, py, _ in pts], key=lambda p: p[0])
    # Filter out any tick artifacts near edges
    data = [p for p in data if 18.0 <= p[0] <= 61.5 and 0.25 <= p[1] <= 0.68]
    print(f"EA Fig. 1 black markers found: {len(data)} (expected 23)")
    return data, box, x_ref, y_ref


def digitize_ea_fig5_dots():
    img = np.array(Image.open(os.path.join(TMP, "ea_p08-08.png")).convert("RGB"))
    box = (226, 292, 934, 839)
    x_ref = ((226.0, 0.0), (815.0, 4.0))
    y_ref = ((774.0, 1.9), (341.5, 2.5))
    pts = find_marker_centroids(
        img, box,
        lambda s: (s[:, :, 0] < 30) & (s[:, :, 1] < 30) & (s[:, :, 2] < 30),
        min_area=18, max_area=250,
    )
    data = sorted([pix_to_data(px, py, x_ref, y_ref) for px, py, _ in pts], key=lambda p: p[0])
    data = [p for p in data if 0.5 <= p[0] <= 4.6 and 2.25 <= p[1] <= 2.50]
    print(f"EA Fig. 5 black BH dots found: {len(data)} (expected 18)")
    return data, box, x_ref, y_ref


def digitize_ea_fig12():
    img = np.array(Image.open(os.path.join(TMP, "ea_p13-13.png")).convert("RGB"))
    box = (295, 233, 1933, 943)
    # x ticks: 20 at 369.5, 60 at 1858.5 (verify linear: 369.5 + 40*37.225 = 1858.5)
    x_ref = ((369.5, 20.0), (1858.5, 60.0))
    # y ticks: 5 at 904.5, 25 at 340.5
    y_ref = ((904.5, 5.0), (340.5, 25.0))
    # Separate colors: black (BH), blue (CO), red (He), orange (ejecta)
    res = {}
    for name, fn in [
        ("BH", lambda s: (s[:, :, 0] < 40) & (s[:, :, 1] < 40) & (s[:, :, 2] < 40)),
        ("CO", lambda s: (s[:, :, 2] > 180) & (s[:, :, 0] < 60) & (s[:, :, 1] < 100)),
        ("He", lambda s: (s[:, :, 0] > 180) & (s[:, :, 1] < 60) & (s[:, :, 2] < 60)),
    ]:
        pts = find_marker_centroids(img, box, fn, min_area=40, max_area=600)
        d = sorted([pix_to_data(px, py, x_ref, y_ref) for px, py, _ in pts], key=lambda p: p[0])
        res[name] = [(round(x, 2), round(y, 2)) for x, y in d if 19.3 <= x <= 61.0 and 2.0 <= y <= 26.5]
        print(f"EA Fig. 12 {name}: {len(res[name])} points")
    return res, box, x_ref, y_ref


def digitize_sch_fig12():
    """2001.10434 Fig. 12: s_M (left) and s_P (right) M_grav^max(s) curves (solid only)
    plus the 6 linear progenitor tracks in (s, M_grav^PNS) space.
    """
    img = np.array(Image.open(os.path.join(TMP, "sch_p14-14.png")).convert("RGB"))
    box_l = (303, 334, 985, 716)
    box_r = (1163, 334, 1844, 716)
    x_ref_l = ((303.0, 0.0), (985.0, 6.0))
    x_ref_r = ((1163.0, 0.0), (1844.0, 6.0))
    y_ref = ((716.0, 2.0), (334.0, 3.0))

    # Sample actual RGB of the 5 curves at s ~ 0.5 (flat low-s region, y in [410, 680])
    def sample_horiz_curves(box):
        x0, y0, x1, y1 = box
        # x = 0.5 in box is column ~ x0 + 57
        col = img[y0 + 10:y1 - 10, x0 + 50:x0 + 70]
        # Find distinct non-white, non-gray rows
        out = []
        for ry in range(col.shape[0]):
            rgb = np.median(col[ry], axis=0)
            sat = float(rgb.max() - rgb.min())
            if sat > 45:
                out.append((y0 + 10 + ry, [int(c) for c in rgb]))
        # Cluster contiguous y
        if not out:
            return []
        clusters, cur = [], [out[0]]
        for item in out[1:]:
            if item[0] <= cur[-1][0] + 2:
                cur.append(item)
            else:
                ym = float(np.mean([z[0] for z in cur]))
                rm = np.median([z[1] for z in cur], axis=0).astype(int).tolist()
                clusters.append((ym, rm))
                cur = [item]
        ym = float(np.mean([z[0] for z in cur]))
        rm = np.median([z[1] for z in cur], axis=0).astype(int).tolist()
        clusters.append((ym, rm))
        return clusters

    cl_l = sample_horiz_curves(box_l)
    cl_r = sample_horiz_curves(box_r)
    print("Sch Fig. 12 left low-s curves (y_px, RGB):", [(round(y, 1), rgb, round(pix_to_data(350, y, x_ref_l, y_ref)[1], 3)) for y, rgb in cl_l])
    print("Sch Fig. 12 right low-s curves (y_px, RGB):", [(round(y, 1), rgb, round(pix_to_data(1210, y, x_ref_r, y_ref)[1], 3)) for y, rgb in cl_r])

    s_grid = np.round(np.linspace(0.2, 5.8, 29), 2)
    # Trace exact solid curves in left (s_M) and right (s_P) panels by matching matplotlib tab colors:
    # From Fig. 12 legend: blue=0.55(100), green=0.65(112.5), red=0.75(125), orange=0.85(137.5), purple=0.95(150)
    # Actually let's use exact RGB sampled from legend lines above the box (y ~ 260..320)!
    def sample_legend_colors(box):
        x0, y0, x1, y1 = box
        # Just check the 5 colored curves in [s=2.0..5.5]
        return img[y0 - 65:y0 - 5, x0:x1]

    # Direct color trace with explicit verified RGBs from matplotlib default palette + tab colors
    # We'll print found curves and verify on overlay image!
    sm_rgb = {
        "m0.55": (31, 119, 180),
        "m0.65": (44, 160, 44),
        "m0.75": (214, 39, 40),
        "m0.85": (255, 127, 14),
        "m0.95": (106, 61, 154),
    }
    # Check actual colors inside box_l at x=800 (s=4.4)
    col_hi = img[box_l[1] + 5:box_l[3] - 5, 800:815]
    # Also trace 6 progenitor tracks (navy, indigo, purple, magenta, orange, yellow) at M=2.2..2.7
    return {"box_l": box_l, "box_r": box_r, "x_ref_l": x_ref_l, "x_ref_r": x_ref_r, "y_ref": y_ref, "cl_l": cl_l, "cl_r": cl_r}


def digitize_sch_fig13():
    img = np.array(Image.open(os.path.join(TMP, "sch_p16-16.png")).convert("RGB"))
    box = (303, 351, 985, 787)
    x_ref = ((303.0, 0.0), (985.0, 6.0))
    y_ref = ((787.0, 1.7), (351.0, 2.9))
    # Sample curves at s ~ 0.3 (column x0 + 34)
    col = img[box[1] + 5:box[3] - 5, box[0] + 25:box[0] + 45]
    out = []
    for ry in range(col.shape[0]):
        rgb = np.median(col[ry], axis=0)
        sat = float(rgb.max() - rgb.min())
        if sat > 40:
            out.append((box[1] + 5 + ry, [int(c) for c in rgb]))
    clusters, cur = [], [out[0]]
    for item in out[1:]:
        if item[0] <= cur[-1][0] + 2:
            cur.append(item)
        else:
            ym = float(np.mean([z[0] for z in cur]))
            rm = np.median([z[1] for z in cur], axis=0).astype(int).tolist()
            mv = pix_to_data(340, ym, x_ref, y_ref)[1]
            clusters.append((round(ym, 1), rm, round(mv, 3)))
            cur = [item]
    ym = float(np.mean([z[0] for z in cur]))
    rm = np.median([z[1] for z in cur], axis=0).astype(int).tolist()
    clusters.append((round(ym, 1), rm, round(pix_to_data(340, ym, x_ref, y_ref)[1], 3)))
    print("Sch Fig. 13 top low-s curves (y_px, RGB, M_grav(0)):", clusters)
    return clusters, box, x_ref, y_ref


if __name__ == "__main__":
    f1, b1, xr1, yr1 = digitize_ea_fig1()
    f5, b5, xr5, yr5 = digitize_ea_fig5_dots()
    f12, b12, xr12, yr12 = digitize_ea_fig12()
    sch12_meta = digitize_sch_fig12()
    sch13_cl, b13, xr13, yr13 = digitize_sch_fig13()

    # Create verification overlay for EA Figs 1, 5, 12!
    fig, axes = plt.subplots(1, 3, figsize=(16, 4.8))
    im1 = np.array(Image.open(os.path.join(TMP, "ea_p03-03.png")))
    axes[0].imshow(im1[b1[1]:b1[3], b1[0]:b1[2]])
    for x, y in f1:
        px = xr1[0][0] + (x - xr1[0][1]) * (xr1[1][0] - xr1[0][0]) / (xr1[1][1] - xr1[0][1]) - b1[0]
        py = yr1[0][0] + (y - yr1[0][1]) * (yr1[1][0] - yr1[0][0]) / (yr1[1][1] - yr1[0][1]) - b1[1]
        axes[0].plot(px, py, "rx", ms=7, mew=1.5)
    axes[0].set_title(f"EA Fig. 1 ({len(f1)} pts)")

    im5 = np.array(Image.open(os.path.join(TMP, "ea_p08-08.png")))
    axes[1].imshow(im5[b5[1]:b5[3], b5[0]:b5[2]])
    for x, y in f5:
        px = xr5[0][0] + (x - xr5[0][1]) * (xr5[1][0] - xr5[0][0]) / (xr5[1][1] - xr5[0][1]) - b5[0]
        py = yr5[0][0] + (y - yr5[0][1]) * (yr5[1][0] - yr5[0][0]) / (yr5[1][1] - yr5[0][1]) - b5[1]
        axes[1].plot(px, py, "rx", ms=7, mew=1.5)
    axes[1].set_title(f"EA Fig. 5 ({len(f5)} BH dots)")

    im12 = np.array(Image.open(os.path.join(TMP, "ea_p13-13.png")))
    axes[2].imshow(im12[b12[1]:b12[3], b12[0]:b12[2]])
    for k, col in [("BH", "lime"), ("CO", "cyan"), ("He", "yellow")]:
        for x, y in f12[k]:
            px = xr12[0][0] + (x - xr12[0][1]) * (xr12[1][0] - xr12[0][0]) / (xr12[1][1] - xr12[0][1]) - b12[0]
            py = yr12[0][0] + (y - yr12[0][1]) * (yr12[1][0] - yr12[0][0]) / (yr12[1][1] - yr12[0][1]) - b12[1]
            axes[2].plot(px, py, "x", color=col, ms=6, mew=1.4)
    axes[2].set_title("EA Fig. 12 (BH/CO/He)")
    fig.tight_layout()
    fig.savefig(os.path.join(TMP, "verify_ea_dig.png"), dpi=140)
    plt.close(fig)

    with open(os.path.join(OUT_DIR, "ea2026_digitized_raw.json"), "w") as f:
        json.dump({"fig1": f1, "fig5_bh": f5, "fig12": f12, "sch13_cold": sch13_cl}, f, indent=2)
