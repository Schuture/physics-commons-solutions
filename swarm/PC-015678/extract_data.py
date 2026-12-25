#!/usr/bin/env python3
"""Extract digitized experimental data and published theory curves from vector PDFs
of Landaeta et al. (arXiv:2312.05129) and Roising et al. (arXiv:2404.19365).
"""
import json
import os
import numpy as np
import pymupdf

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
TMP = os.path.join(ROOT, ".tmp", "PC-015678")
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data_extracted.json")


def fit_lin(pix, val):
    return np.polyfit(np.asarray(pix, dtype=float), np.asarray(val, dtype=float), 1)


def extract_fig4():
    doc = pymupdf.open(os.path.join(TMP, "2312.05129", "FIG4.pdf"))
    ds = doc[0].get_drawings()

    # Exact tick positions measured from the PDF vector lines
    mx_a, bx_a = fit_lin([89.522, 220.548, 351.826, 482.871, 613.916], [0.0, 0.2, 0.4, 0.6, 0.8])
    my_a, by_a = fit_lin([475.397, 369.081, 262.747, 156.433, 50.117], [0.0, 0.5, 1.0, 1.5, 2.0])

    mx_b, bx_b = fit_lin([755.512, 860.394, 965.277, 1070.16, 1175.043, 1279.925],
                         [0.0, 0.1, 0.2, 0.3, 0.4, 0.5])
    my_b, by_b = fit_lin([457.402, 366.916, 276.43, 185.96, 95.474],
                         [0.0, 0.05, 0.1, 0.15, 0.2])

    mx_c, bx_c = fit_lin([1421.756, 1631.522, 1841.287], [0.0, 0.1, 0.2])
    my_c, by_c = fit_lin([475.397, 390.433, 305.229, 220.285, 135.081, 50.117],
                         [0.0, 0.05, 0.1, 0.15, 0.2, 0.25])

    a_pts, b_pts, c_pts, bon_pts = [], [], [], []
    vert_b, horiz_b, vert_c, horiz_c = [], [], [], []

    for d in ds:
        fill = tuple(round(x, 2) for x in (d["fill"] or ()))
        col = tuple(round(x, 2) for x in (d["color"] or ()))
        r = d["rect"]
        cx, cy = 0.5 * (r.x0 + r.x1), 0.5 * (r.y0 + r.y1)

        if fill == (0.0, 0.63, 1.0) and col == (0.0, 0.0, 0.0):
            if 89.0 <= cx <= 614.5 and 49.0 <= cy <= 476.0:
                a_pts.append((float(mx_a * cx + bx_a), float(my_a * cy + by_a)))
            elif 755.0 <= cx <= 1280.5 and 49.5 <= cy <= 476.0:
                b_pts.append((float(mx_b * cx + bx_b), float(my_b * cy + by_b)))
            elif 1421.0 <= cx <= 1946.5 and 49.5 <= cy <= 476.0:
                c_pts.append((float(mx_c * cx + bx_c), float(my_c * cy + by_c)))
        elif fill == (1.0, 1.0, 1.0) and col == (0.0, 0.0, 0.0) and len(d["items"]) == 3:
            if 89.0 <= cx <= 614.5 and 49.0 <= cy <= 476.0:
                vs = [it[1] for it in d["items"]]
                tx = sum(v.x for v in vs) / 3.0
                ty = sum(v.y for v in vs) / 3.0
                bon_pts.append((float(mx_a * tx + bx_a), float(my_a * ty + by_a) - 0.5))
        elif col == (0.0, 0.0, 0.0) and d["fill"] is None and len(d["items"]) >= 40:
            pts = [(it[1].x, it[1].y) for it in d["items"]] + [(d["items"][-1][2].x, d["items"][-1][2].y)]
            if 750 < r.x0 < 1285:
                vert_b = [(float(mx_b * x + bx_b), float(my_b * y + by_b)) for x, y in pts if 755 <= x <= 1281 and 49 <= y <= 476]
            elif 1415 < r.x0 < 1950:
                vert_c = [(float(mx_c * x + bx_c), float(my_c * y + by_c)) for x, y in pts if 1421 <= x <= 1947 and 49 <= y <= 476]
        elif col == (0.63, 0.0, 0.78) and d["fill"] is None and len(d["items"]) == 1 and d["items"][0][0] == "l":
            p1, p2 = d["items"][0][1], d["items"][0][2]
            xm, ym = 0.5 * (p1.x + p2.x), 0.5 * (p1.y + p2.y)
            if 755 <= xm <= 1281 and 49 <= ym <= 476:
                horiz_b.append((float(mx_b * xm + bx_b), float(my_b * ym + by_b)))
            elif 1421 <= xm <= 1947 and 49 <= ym <= 476:
                horiz_c.append((float(mx_c * xm + bx_c), float(my_c * ym + by_c)))

    a_pts.sort()
    b_pts.sort()
    c_pts.sort()
    bon_pts.sort()
    horiz_b.sort()
    horiz_c.sort()

    # Check systematic vertical shift between panel a and panel b (origin bbox vs circle stroke)
    diffs_ab = []
    for t_b, y_b in b_pts:
        t2_b = t_b ** 2
        best = min(a_pts, key=lambda p: abs(p[0] - t2_b))
        if abs(best[0] - t2_b) < 0.002:
            diffs_ab.append(y_b - best[1])
    shift_ab = float(np.median(diffs_ab))

    # Build combined high-precision Landaeta dataset:
    # use panel c (0 <= T/Tc <= 0.5) where available — Wait: check duplicates near 0.036!
    # Actually compare b_pts (18 pts) vs c_pts (20 pts):
    landaeta = []
    for t2_c, y_c in c_pts:
        t_c = float(np.sqrt(max(t2_c, 0.0)))
        landaeta.append({"T_over_Tc": t_c, "T2": t2_c, "dlambda_over_lam0": y_c, "source": "FIG4c"})
    for t2_a, y_a in a_pts:
        if t2_a > 0.26:
            t_a = float(np.sqrt(t2_a))
            # apply measured shift correction (panel a circle bbox vs panel b/c)
            landaeta.append({"T_over_Tc": t_a, "T2": t2_a, "dlambda_over_lam0": y_a + shift_ab, "source": "FIG4a"})

    bonalde = [{"T_over_Tc": float(np.sqrt(max(t2, 0.0))), "T2": t2, "dlambda_over_lam0": y + shift_ab}
               for t2, y in bon_pts if t2 >= 0.0]

    return {
        "panel_ab_shift_dy": shift_ab,
        "panel_ab_diff_std": float(np.std(diffs_ab)),
        "landaeta_c_raw": [{"T2": p[0], "T_over_Tc": float(np.sqrt(max(p[0], 0))), "y": p[1]} for p in c_pts],
        "landaeta_b_raw": [{"T_over_Tc": p[0], "y": p[1]} for p in b_pts],
        "landaeta_a_raw": [{"T2": p[0], "y": p[1]} for p in a_pts],
        "landaeta_combined": landaeta,
        "bonalde_2000": bonalde,
        "landaeta_theory_vertical_b": vert_b,
        "landaeta_theory_horizontal_b": horiz_b,
        "landaeta_theory_vertical_c": vert_c,
        "landaeta_theory_horizontal_c": horiz_c,
    }


def extract_fig_s7():
    doc = pymupdf.open(os.path.join(TMP, "2312.05129", "FIG_S7_fits.pdf"))
    ds = doc[0].get_drawings()
    # Find panel boxes
    hlines, vlines = [], []
    for d in ds:
        if d["color"] == (0.0, 0.0, 0.0) and d["fill"] is None and len(d["items"]) == 1 and d["items"][0][0] == "l":
            p1, p2 = d["items"][0][1], d["items"][0][2]
            if abs(p1.y - p2.y) < 0.1 and abs(p2.x - p1.x) > 100:
                hlines.append((round(min(p1.x, p2.x), 3), round(max(p1.x, p2.x), 3), round(p1.y, 3)))
            if abs(p1.x - p2.x) < 0.1 and abs(p2.y - p1.y) > 100:
                vlines.append((round(p1.x, 3), round(min(p1.y, p2.y), 3), round(max(p1.y, p2.y), 3)))
    hlines = sorted(set(hlines))
    vlines = sorted(set(vlines))
    # Top panel (a): 2Delta0/kBTc = 3.16; bottom panel (b): best horizontal fit 2Delta0/kBTc = 4.5
    top_y = sorted(set(h[2] for h in hlines if h[2] < 500))
    bot_y = sorted(set(h[2] for h in hlines if h[2] > 500))
    x0, x1 = vlines[0][0], vlines[-1][0]
    # Read tick marks on top panel (a)
    mx_a, bx_a = fit_lin([x0, x1], [0.0, 0.25])  # verify below
    my_a, by_a = fit_lin([top_y[1], top_y[0]], [0.0, 0.25])
    # Better: find ticks explicitly
    lticks_a = sorted(set(round(d["items"][0][1].y, 3) for d in ds
                          if d["color"] == (0.0, 0.0, 0.0) and d["fill"] is None and len(d["items"]) == 1 and d["items"][0][0] == "l"
                          and abs(d["items"][0][1].y - d["items"][0][2].y) < 0.1
                          and abs(min(d["items"][0][1].x, d["items"][0][2].x) - x0) < 0.5
                          and 3 < abs(d["items"][0][2].x - d["items"][0][1].x) < 20
                          and top_y[0] - 1 <= d["items"][0][1].y <= top_y[1] + 1), reverse=True)
    bticks_a = sorted(set(round(d["items"][0][1].x, 3) for d in ds
                          if d["color"] == (0.0, 0.0, 0.0) and d["fill"] is None and len(d["items"]) == 1 and d["items"][0][0] == "l"
                          and abs(d["items"][0][1].x - d["items"][0][2].x) < 0.1
                          and abs(max(d["items"][0][1].y, d["items"][0][2].y) - top_y[1]) < 0.5
                          and 3 < abs(d["items"][0][2].y - d["items"][0][1].y) < 20
                          and x0 - 1 <= d["items"][0][1].x <= x1 + 1))
    return {"hlines": hlines, "vlines": vlines, "bticks_a": bticks_a, "lticks_a": lticks_a}


def extract_roising():
    doc = pymupdf.open(os.path.join(TMP, "2404.19365", "PenetrationDepths.pdf"))
    ds = doc[0].get_drawings()
    # Panel c grid lines (exclude inset grid lines by requiring full span)
    vgrid_c, hgrid_c = [], []
    for d in ds:
        col = tuple(round(x, 2) for x in (d["color"] or ()))
        if col == (0.69, 0.69, 0.69) and len(d["items"]) == 1 and d["items"][0][0] == "l":
            p1, p2 = d["items"][0][1], d["items"][0][2]
            if abs(p1.x - p2.x) < 0.2 and p1.x < 450 and p1.y > 280 and abs(p2.y - p1.y) > 150:
                vgrid_c.append(round(p1.x, 3))
            if abs(p1.y - p2.y) < 0.2 and p1.x < 450 and p1.y > 280 and abs(p2.x - p1.x) > 250:
                hgrid_c.append(round(p1.y, 3))
    vgrid_c = sorted(set(vgrid_c))
    hgrid_c = sorted(set(hgrid_c), reverse=True)
    if len(vgrid_c) >= 5 and len(hgrid_c) >= 4:
        dx = float(np.median(np.diff(vgrid_c)))
        dy = float(np.median(np.abs(np.diff(hgrid_c))))
        vx = [0.1 * round((x - (vgrid_c[0] - dx)) / dx) for x in vgrid_c]
        hy = [0.2 * round((hgrid_c[0] - y) / dy) for y in hgrid_c]
        mx, bx = fit_lin(vgrid_c, vx)
        my, by = fit_lin(hgrid_c, hy)
    else:
        vgrid_known = [112.18, 166.11, 220.04, 273.97, 327.91, 381.84]
        hgrid_known = [497.29, 456.54, 415.80, 375.05, 334.30]
        mx, bx = fit_lin(vgrid_known, [0.1, 0.2, 0.3, 0.4, 0.5, 0.6])
        my, by = fit_lin(hgrid_known, [0.0, 0.2, 0.4, 0.6, 0.8])
        vgrid_c, hgrid_c = vgrid_known, hgrid_known

    model_c, land_c = [], []
    x_lo = (0.0 - bx) / mx
    x_hi = (0.65 - bx) / mx
    y_hi = (0.0 - by) / my  # pdf y increases downward
    y_lo = (1.05 - by) / my
    for d in ds:
        col = tuple(round(x, 2) for x in (d["color"] or ()))
        fill = tuple(round(x, 2) for x in (d["fill"] or ()))
        r = d["rect"]
        cx, cy = 0.5 * (r.x0 + r.x1), 0.5 * (r.y0 + r.y1)
        if not (x_lo - 5 <= cx <= x_hi + 5 and y_lo - 5 <= cy <= y_hi + 5):
            continue
        if fill == (0.0, 0.5, 0.5) and col == (0.0, 0.5, 0.5) and len(d["items"]) == 4:
            if r.width > 4.0:
                model_c.append((float(mx * cx + bx), float(my * cy + by)))
        elif fill == (1.0, 0.27, 0.0) and col == (1.0, 0.27, 0.0) and len(d["items"]) == 8:
            if r.width > 4.0:
                land_c.append((float(mx * cx + bx), float(my * cy + by)))
    model_c.sort()
    land_c.sort()
    return {
        "vgrid_c": vgrid_c,
        "hgrid_c": hgrid_c,
        "roising_fig4c_model_dwave": model_c,
        "roising_fig4c_landaeta": land_c,
    }


def main():
    f4 = extract_fig4()
    s7 = extract_fig_s7()
    ro = extract_roising()

    data = {
        "fig4_landaeta": f4,
        "fig_s7_meta": s7,
        "roising_fig4c": ro,
    }
    with open(OUT, "w") as f:
        json.dump(data, f, indent=2)

    print(f"Saved {OUT}")
    print(f"panel a->b shift dy = {f4['panel_ab_shift_dy']:+.6f} (std = {f4['panel_ab_diff_std']:.6f})")
    print(f"Counts: Landaeta c={len(f4['landaeta_c_raw'])}, b={len(f4['landaeta_b_raw'])}, combined={len(f4['landaeta_combined'])}, Bonalde={len(f4['bonalde_2000'])}")
    print(f"Curves: vert_b={len(f4['landaeta_theory_vertical_b'])}, horiz_b={len(f4['landaeta_theory_horizontal_b'])}, vert_c={len(f4['landaeta_theory_vertical_c'])}, horiz_c={len(f4['landaeta_theory_horizontal_c'])}")
    print(f"Roising Fig4c: model_dwave={len(ro.get('roising_fig4c_model_dwave', []))}, landaeta={len(ro.get('roising_fig4c_landaeta', []))}")
    if "roising_fig4c_model_dwave" in ro:
        print("First 6 Roising model pts:", [(round(x, 4), round(y, 5)) for x, y in ro["roising_fig4c_model_dwave"][:6]])
        print("Last 6 Roising model pts:", [(round(x, 4), round(y, 5)) for x, y in ro["roising_fig4c_model_dwave"][-6:]])
    # Check low-T Landaeta noise via linear fit in (T/Tc)^2 for T/Tc <= 0.45
    lc = np.array([(p["T2"], p["y"]) for p in f4["landaeta_c_raw"] if p["T2"] <= 0.25])
    # Fit y = a*T2 + b
    coef = np.polyfit(lc[:, 0], lc[:, 1], 1)
    resid = lc[:, 1] - np.polyval(coef, lc[:, 0])
    # Also quadratic fit y = a*T2 + c*T2^2 + b
    coef2 = np.polyfit(lc[:, 0], lc[:, 1], 2)
    resid2 = lc[:, 1] - np.polyval(coef2, lc[:, 0])
    print(f"Landaeta (T/Tc<=0.5, N={len(lc)}): linear-in-T2 slope={coef[0]:.4f}, intercept={coef[1]:+.5f}, rms={np.std(resid):.5f}")
    print(f"  quadratic-in-T2 rms={np.std(resid2):.5f}")
    # Also print Røising points vs Landaeta extracted points for overlap cross-check
    if ro.get("roising_fig4c_landaeta"):
        errs = []
        for x, y in ro["roising_fig4c_landaeta"]:
            best = min(f4["landaeta_combined"], key=lambda p: abs(p["T2"] - x))
            if abs(best["T2"] - x) < 0.01:
                errs.append(y - best["dlambda_over_lam0"])
        if errs:
            print(f"Cross-check Roising vs Landaeta extraction: n={len(errs)}, mean diff={np.mean(errs):+.5f}, max|diff|={np.max(np.abs(errs)):.5f}")


if __name__ == "__main__":
    main()
