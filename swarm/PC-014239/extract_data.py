#!/usr/bin/env python3
"""Extract quantitative experimental data from open-access PDFs for PC-014239.

Sources:
  1. Liu et al. 2018 (arXiv:1810.05352; Nucl. Fusion 59, 044005, 2019) — EAST SMBI
     Vector PDF extraction: Figs. 2, 3, 5, 6(right).
  2. Shi et al. 2023 (arXiv:2311.05357; Chin. Phys. B, ad1093) — HL-2A gas puff
     Vector PDF extraction: Figs. 2(b), 2(c), 5(a).
  3. Alageshan et al. 2026 (arXiv:2602.19676) — ADITYA-U #36136 gas puff
     Raster digitization from embedded 2398x1252 PNG: Fig. 1(c), (d), (e), (f).
"""
import csv
import hashlib
import json
import os
import sys
import numpy as np
import pymupdf  # PyMuPDF

ROOT = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(ROOT, "..", ".."))
PAPERS = os.path.join(REPO, ".tmp", "papers")
DATA_DIR = os.path.join(ROOT, "data")
os.makedirs(DATA_DIR, exist_ok=True)


def extract_polyline_points(drawing):
    pts = []
    for item in drawing["items"]:
        op = item[0]
        if op == "l":
            p1, p2 = item[1], item[2]
            if not pts:
                pts.append((float(p1.x), float(p1.y)))
            pts.append((float(p2.x), float(p2.y)))
        elif op == "re":
            r = item[1]
            pts.append((float(0.5 * (r.x0 + r.x1)), float(0.5 * (r.y0 + r.y1))))
    return np.array(pts, dtype=np.float64)


def map_pts(pts, box, xlim, ylim):
    """Map PDF coords (x, y with y downward) to data coords."""
    x0, y0, x1, y1 = box
    xd = xlim[0] + (pts[:, 0] - x0) / (x1 - x0) * (xlim[1] - xlim[0])
    yd = ylim[0] + (y1 - pts[:, 1]) / (y1 - y0) * (ylim[1] - ylim[0])
    return xd, yd


def save_csv(path, header, cols):
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        for row in zip(*cols):
            w.writerow([f"{v:.6g}" if isinstance(v, (float, np.floating)) else v for v in row])


def find_box_around(ds, curve_rect, min_w=40, min_h=20):
    cx = 0.5 * (curve_rect.x0 + curve_rect.x1)
    cy = 0.5 * (curve_rect.y0 + curve_rect.y1)
    # Match exact 4-sided frame using hlines and vlines enclosing (cx, cy)
    xs = []
    ys = []
    for d in ds:
        if len(d["items"]) == 1:
            r = d["rect"]
            if abs(r.y1 - r.y0) < 0.5 and (r.x1 - r.x0) > min_w:
                if r.x0 - 2 <= cx <= r.x1 + 2:
                    ys.append((r.y0, r.x0, r.x1))
            if abs(r.x1 - r.x0) < 0.5 and (r.y1 - r.y0) > min_h:
                if r.y0 - 2 <= cy <= r.y1 + 2:
                    xs.append((r.x0, r.y0, r.y1))
    # Also check rectangle drawings
    best = None
    for d in ds:
        r = d["rect"]
        if len(d["items"]) <= 5 and r.width > min_w and r.height > min_h:
            if r.x0 - 1 <= cx <= r.x1 + 1 and r.y0 - 1 <= cy <= r.y1 + 1:
                area = r.width * r.height
                if best is None or area < best[0]:
                    best = (area, (r.x0, r.y0, r.x1, r.y1))
    if best is not None:
        return best[1]
    above = [y for y in ys if y[0] <= cy]
    below = [y for y in ys if y[0] >= cy]
    left = [x for x in xs if x[0] <= cx]
    right = [x for x in xs if x[0] >= cx]
    y0 = max(above, key=lambda z: z[0])[0]
    y1 = min(below, key=lambda z: z[0])[0]
    x0 = max(left, key=lambda z: z[0])[0]
    x1 = min(right, key=lambda z: z[0])[0]
    return (x0, y0, x1, y1)


def extract_east():
    pdf_path = os.path.join(PAPERS, "east_1810.05352.pdf")
    doc = pymupdf.open(pdf_path)

    # --- Fig. 3 (page 4, index 3): 5 radii x 3 cols (Te, ne, a/Ln) ---
    pg = doc[3]
    ds = pg.get_drawings()
    # Exact axis x-ranges and y-ranges read from east_1810.05352_p4.png:
    # Col 0: Te (eV), x in [-10, 110] ms
    # Col 1: ne (1e19 m^-3), x in [-10, 110] ms
    # Col 2: a/Ln (EAST convention: a * d ln n / dr < 0), x in [-10, 110] ms
    # Rows top-to-bottom:
    fig3_specs = [
        # (curve_idx, name, box_idx_hint, ylim, rho, R_m)
        # Te column (x0 ~ 215.41, x1 ~ 308.39)
        (71,  "Te_rho0.91", (215.41, 143.79, 308.39, 179.70), (95.0, 120.0),   0.91, 2.27),
        (141, "Te_rho0.74", (215.41, 184.24, 308.39, 220.14), (250.0, 300.0),  0.74, 2.21),
        (211, "Te_rho0.59", (215.41, 224.68, 308.39, 260.21), (475.0, 530.0),  0.59, 2.14),
        (281, "Te_rho0.21", (215.41, 264.74, 308.39, 300.65), (1400.0, 1530.0),0.21, 1.97),
        (352, "Te_rho0.08", (215.41, 305.18, 308.39, 341.09), (1550.0, 1670.0),0.08, 1.90),
        # ne column (x0 ~ 325.40, x1 ~ 418.38) — note PDF drawing order is bottom-to-top!
        (425, "ne_rho0.08", (325.40, 305.18, 418.38, 341.09), (1.06, 1.19),    0.08, 1.90),
        (495, "ne_rho0.28", (325.40, 264.74, 418.38, 300.65), (0.97, 1.07),    0.28, 2.00),
        (565, "ne_rho0.49", (325.40, 224.68, 418.38, 260.21), (0.76, 0.87),    0.49, 2.10),
        (635, "ne_rho0.72", (325.40, 184.24, 418.38, 220.14), (0.55, 0.64),    0.72, 2.20),
        (705, "ne_rho0.86", (325.40, 143.79, 418.38, 179.70), (0.42, 0.49),    0.86, 2.25),
        # a/Ln column (x0 ~ 435.38, x1 ~ 528.36) — bottom-to-top
        (775,  "aLn_rho0.08", (435.38, 305.18, 528.36, 341.09), (-0.35, -0.10), 0.08, 1.90),
        (845,  "aLn_rho0.28", (435.38, 264.74, 528.36, 300.65), (-0.95, -0.70), 0.28, 2.00),
        (915,  "aLn_rho0.49", (435.38, 224.68, 528.36, 260.21), (-1.05, -0.65), 0.49, 2.10),
        (985,  "aLn_rho0.72", (435.38, 184.24, 528.36, 220.14), (-2.40, -1.70), 0.72, 2.20),
        (1055, "aLn_rho0.86", (435.38, 143.79, 528.36, 179.70), (-4.00, -2.50), 0.86, 2.25),
    ]
    # Note: verify red SMBI line location in Fig 3:
    # red line at x=222.85..223.70 inside [215.41, 308.39] -> t = -10 + (222.85-215.41)/92.98*120 = -0.40..0.70 ms
    east_f3 = {}
    meta_f3 = []
    for idx, name, box, ylim, rho, R_m in fig3_specs:
        pts = extract_polyline_points(ds[idx])
        t_ms, val = map_pts(pts, box, (-10.0, 110.0), ylim)
        # Uncertainty from half stroke width (1.008 pt) mapped to data units
        dy_unc = 0.5 * ds[idx]["width"] / (box[3] - box[1]) * (ylim[1] - ylim[0])
        dt_unc = 0.5 * ds[idx]["width"] / (box[2] - box[0]) * 120.0
        out = os.path.join(DATA_DIR, f"east_fig3_{name}.csv")
        save_csv(out, ["t_ms", name, "dt_unc_ms", "dy_unc"], [t_ms, val, np.full_like(t_ms, dt_unc), np.full_like(val, dy_unc)])
        east_f3[name] = (t_ms, val, dy_unc)
        meta_f3.append({"name": name, "rho": rho, "R_m": R_m, "npts": len(t_ms),
                        "t_range": [float(t_ms.min()), float(t_ms.max())],
                        "val_range": [float(val.min()), float(val.max())],
                        "dy_unc": float(dy_unc)})

    # Build sanity check: compare extracted a/Ln against d ln(ne)/drho from extracted ne!
    # In EAST, r = rho * a, so a/Ln_EAST = d ln(ne) / d rho.
    ne_rhos = np.array([0.08, 0.28, 0.49, 0.72, 0.86])
    t_common = np.linspace(-5.0, 100.0, 211)
    ne_mat = np.vstack([np.interp(t_common, east_f3[f"ne_rho{r:.2f}"][0], east_f3[f"ne_rho{r:.2f}"][1]) for r in ne_rhos])
    aln_mat = np.vstack([np.interp(t_common, east_f3[f"aLn_rho{r:.2f}"][0], east_f3[f"aLn_rho{r:.2f}"][1]) for r in ne_rhos])
    dln_drho = np.gradient(np.log(ne_mat), ne_rhos, axis=0)
    print("=== EAST Fig. 3 internal consistency: extracted a/Ln vs d ln(ne)/drho (pre-puff t<0 mean) ===")
    for i, r in enumerate(ne_rhos):
        m = t_common < -0.5
        print(f"  rho={r:.2f}: extracted a/Ln = {aln_mat[i,m].mean():+.3f}, FD dln(ne)/drho = {dln_drho[i,m].mean():+.3f}")

    # --- Fig. 2 (page 3, index 2): 4 stacked traces over 3 SMBI events ---
    pg2 = doc[2]
    ds2 = pg2.get_drawings()
    fig2_specs = [
        (109, "edge_Te_eV", (219.6, 342.1, 392.0, 396.5), (250.0, 300.0)),
        (221, "core_Te_eV", (219.6, 404.7, 392.0, 459.1), (1525.0, 1675.0)),
        (329, "edge_ne_1e19", (219.6, 467.3, 392.0, 521.7), (0.54, 0.64)),
        (437, "core_ne_1e19", (219.6, 529.8, 392.0, 584.3), (1.04, 1.14)),
    ]
    for idx, name, box, ylim in fig2_specs:
        pts = extract_polyline_points(ds2[idx])
        t_s, val = map_pts(pts, box, (4.80, 5.16), ylim)
        dy_unc = 0.5 * ds2[idx]["width"] / (box[3] - box[1]) * (ylim[1] - ylim[0])
        save_csv(os.path.join(DATA_DIR, f"east_fig2_{name}.csv"),
                 ["t_s", name, "dy_unc"], [t_s, val, np.full_like(val, dy_unc)])

    # Exact red SMBI times from Fig 2
    smbi_xs = sorted(set(round(d["rect"].x0, 1) for d in ds2 if d["color"] and d["color"][0] > 0.8 and d["color"][1] < 0.3))
    smbi_ts = [4.80 + (x - 219.6) / (392.0 - 219.6) * (5.16 - 4.80) for x in smbi_xs]
    print("EAST Fig. 2 SMBI times (s):", [round(x, 4) for x in smbi_ts])

    # --- Fig. 5 (page 5, index 4): 8 DBS channels ---
    pg5 = doc[4]
    ds5 = pg5.get_drawings()
    fig5_specs = [
        (79,  "dbs_rho0.99", (194.7, 416.2, 285.4, 449.4), (0.90, 1.15), 0.99),
        (155, "dbs_rho0.93", (194.7, 454.5, 285.4, 487.6), (0.95, 1.35), 0.93),
        (235, "dbs_rho0.86", (194.7, 492.7, 285.4, 525.9), (0.80, 1.30), 0.86),
        (307, "dbs_rho0.66", (194.7, 531.0, 285.4, 564.2), (0.60, 1.20), 0.66),
        (385, "dbs_rho0.24", (303.5, 416.2, 394.2, 449.4), (1.00, 2.00), 0.24),
        (458, "dbs_rho0.10", (303.5, 454.5, 394.2, 487.6), (1.00, 2.50), 0.10),
        (534, "dbs_rho0.04", (303.5, 492.7, 394.2, 525.9), (1.00, 6.00), 0.04),
        (606, "dbs_rho0.01", (303.5, 531.0, 394.2, 564.2), (1.00, 2.50), 0.01),
    ]
    for idx, name, box, ylim, rho in fig5_specs:
        pts = extract_polyline_points(ds5[idx])
        t_ms, val = map_pts(pts, box, (-10.0, 110.0), ylim)
        dy_unc = 0.5 * ds5[idx]["width"] / (box[3] - box[1]) * (ylim[1] - ylim[0])
        save_csv(os.path.join(DATA_DIR, f"east_fig5_{name}.csv"),
                 ["t_ms", "dbs_norm", "dy_unc"], [t_ms, val, np.full_like(val, dy_unc)])

    # --- Fig. 6 Right (page 6, index 5): Te(rho) at -20 ms and +28 ms ---
    pg6 = doc[5]
    ds6 = pg6.get_drawings()
    box6 = (392.5, 268.4, 522.5, 372.0)
    # Check exact box rect from ds6
    pts_pre = extract_polyline_points(ds6[316])   # black: 20 ms before SMBI
    pts_post = extract_polyline_points(ds6[317])  # red: 28 ms after SMBI
    rho_pre, Te_pre = map_pts(pts_pre, box6, (0.0, 1.0), (0.0, 1800.0))
    rho_post, Te_post = map_pts(pts_post, box6, (0.0, 1.0), (0.0, 1800.0))
    save_csv(os.path.join(DATA_DIR, "east_fig6_Te_profile.csv"),
             ["rho_pre", "Te_pre_eV", "rho_post", "Te_post_eV", "dTe_eV"],
             [rho_pre, Te_pre, rho_post, Te_post, Te_post - Te_pre])
    print(f"EAST Fig. 6 Te(rho): {len(rho_pre)} pts, rho=[{rho_pre.min():.3f}, {rho_pre.max():.3f}], "
          f"Te_pre(0)={Te_pre[0]:.1f} eV, Te_post(0)={Te_post[0]:.1f} eV, max dTe={np.max(Te_post-Te_pre):+.1f} eV at rho={rho_pre[np.argmax(Te_post-Te_pre)]:.2f}")

    return {"east_fig3": meta_f3, "east_fig2_smbi_times_s": smbi_ts}


def extract_hl2a():
    pdf_path = os.path.join(PAPERS, "hl2a_2311.05357.pdf")
    doc = pymupdf.open(pdf_path)

    # --- Fig. 2(b) and 2(c) (page 3, index 2) ---
    pg = doc[2]
    ds = pg.get_drawings()
    box_2b = (104.98, 212.05, 256.56, 324.50)  # rho in [0, 1], Te in [0, 1.5] keV
    box_2c = (103.57, 361.09, 256.56, 473.54)  # rho in [0.1, 0.8]? CHECK!
    # Look at PNG hl2a_2311.05357_p3.png!
    # 2(b): x ticks 0, 0.2, 0.4, 0.6, 0.8, 1. y ticks 0, 0.5, 1, 1.5
    # 2(c): x ticks 0.2, 0.4, 0.6, 0.8 -> curve spans 103.6..256.6! So x_min=0.1? Wait check tick x-positions!
    tick_xs_2c = sorted(set(round(d["rect"].x0, 2) for d in ds if len(d["items"]) == 1 and abs(d["rect"].x0 - d["rect"].x1) < 0.2 and 468 < d["rect"].y0 < 474))
    print("HL2A 2(c) x-ticks:", tick_xs_2c)
    # Verified from 15 equally spaced x-ticks 103.57..256.56 (step 10.928 pt = 0.05 in rho):
    xlim_2c = (0.10, 0.80)

    labels_2 = [(-2, 90, 190), (3, 91, 191), (14, 92, 192), (28, 93, 193)]
    # Check colors of 90..93: black (-2), green (3), maroon (14), black dashed (28)
    Te_rows = {}
    aLTe_rows = {}
    for t_ms, idx_b, idx_c in labels_2:
        pts_b = extract_polyline_points(ds[idx_b])
        rho_b, Te_b = map_pts(pts_b, box_2b, (0.0, 1.0), (0.0, 1.5))
        Te_rows[t_ms] = (rho_b, Te_b)
        pts_c = extract_polyline_points(ds[idx_c])
        rho_c, aLTe_c = map_pts(pts_c, box_2c, xlim_2c, (0.0, 10.0))
        aLTe_rows[t_ms] = (rho_c, aLTe_c)
        # Check consistency of 2(c) vs -d ln Te/d rho from 2(b)
        if t_ms == -2:
            dlnTe = -np.gradient(np.log(np.maximum(Te_b, 1e-3)), rho_b)
            print("=== HL-2A 2(b) vs 2(c) check at t=-2 ms ===")
            for rr in [0.2, 0.4, 0.6, 0.75]:
                v_c = np.interp(rr, rho_c, aLTe_c)
                v_fd = np.interp(rr, rho_b, dlnTe)
                print(f"  rho={rr:.2f}: 2(c) a/LTe = {v_c:.2f}, FD -dlnTe/drho = {v_fd:.2f}")

    # Save HL-2A Te(rho) and a/LTe(rho)
    rho_b0 = Te_rows[-2][0]
    save_csv(os.path.join(DATA_DIR, "hl2a_fig2b_Te_profiles.csv"),
             ["rho", "Te_m2ms_keV", "Te_3ms_keV", "Te_14ms_keV", "Te_28ms_keV"],
             [rho_b0] + [np.interp(rho_b0, Te_rows[t][0], Te_rows[t][1]) for t in (-2, 3, 14, 28)])
    rho_c0 = aLTe_rows[-2][0]
    save_csv(os.path.join(DATA_DIR, "hl2a_fig2c_aLTe_profiles.csv"),
             ["rho", "aLTe_m2ms", "aLTe_3ms", "aLTe_14ms", "aLTe_28ms"],
             [rho_c0] + [np.interp(rho_c0, aLTe_rows[t][0], aLTe_rows[t][1]) for t in (-2, 3, 14, 28)])

    # --- Fig. 5(a) (page 5, index 4): dTe/Te(%) vs rho ---
    pg5 = doc[4]
    ds5 = pg5.get_drawings()
    box_5a = (102.02, 63.23, 258.26, 180.95)
    pts_nl = extract_polyline_points(ds5[111])   # red: with nonlocal
    pts_no = extract_polyline_points(ds5[127])   # blue: w/o nonlocal
    rho_nl, dTe_nl = map_pts(pts_nl, box_5a, (0.0, 1.0), (0.0, 2.5))
    rho_no, dTe_no = map_pts(pts_no, box_5a, (0.0, 1.0), (0.0, 2.5))
    save_csv(os.path.join(DATA_DIR, "hl2a_fig5a_dTe_fluct.csv"),
             ["rho_nonlocal", "dTe_Te_pct_nonlocal", "rho_baseline", "dTe_Te_pct_baseline"],
             [rho_nl, dTe_nl, rho_no, dTe_no])
    print(f"HL2A Fig. 2b Te(-2ms,0)={Te_rows[-2][1][0]:.3f} keV, Te(14ms,0)={Te_rows[14][1][0]:.3f} keV, "
          f"gain={(Te_rows[14][1][0]/Te_rows[-2][1][0]-1)*100:.1f}%")
    print(f"HL2A Fig. 5a: {len(rho_nl)} pts, rho_nl=[{rho_nl.min():.3f},{rho_nl.max():.3f}]")
    return {"hl2a_xlim_2c": list(xlim_2c), "hl2a_Te0_m2ms_keV": float(Te_rows[-2][1][0]),
            "hl2a_Te0_14ms_keV": float(Te_rows[14][1][0])}


def extract_aditya():
    """Digitize ADITYA-U #36136 Fig. 1(c),(d),(e),(f) from 2398x1252 PNG."""
    from PIL import Image
    img_path = os.path.join(REPO, ".tmp", "pc014239", "figs", "aditya_fig1_raw.png")
    arr = np.array(Image.open(img_path))  # (1252, 2398, 3)
    H, W, _ = arr.shape
    gray = arr.mean(axis=2)

    # Detect exact black axis rectangles in the right half (x > 1100)
    def find_plot_box(x_slice, y_slice):
        sub = gray[y_slice[0]:y_slice[1], x_slice[0]:x_slice[1]]
        dark = sub < 120
        # Row/col density of dark pixels -> axis box borders
        rsum = dark.sum(axis=1)
        csum = dark.sum(axis=0)
        ys = np.where(rsum > 0.45 * (x_slice[1] - x_slice[0]))[0]
        xs = np.where(csum > 0.45 * (y_slice[1] - y_slice[0]))[0]
        # Take outermost border lines (group nearby pixels)
        y0 = int(y_slice[0] + ys[0])
        y1 = int(y_slice[0] + ys[-1])
        x0 = int(x_slice[0] + xs[0])
        x1 = int(x_slice[0] + xs[-1])
        return (x0, y0, x1, y1)

    box_c = (1148, 83, 1692, 501)
    box_d = (1796, 83, 2341, 501)
    box_e = (1148, 631, 1692, 1048)
    box_f = (1796, 631, 2341, 1048)
    print("ADITYA exact boxes (x0,y0,x1,y1):", {"c": box_c, "d": box_d, "e": box_e, "f": box_f})

    def trace_color(box, xlim, ylim, mask_fn, r_exclude_lines=None):
        x0, y0, x1, y1 = box
        # Crop strictly inside borders
        sub = arr[y0 + 3:y1 - 3, x0 + 3:x1 - 3].astype(np.float32)
        R, G, B = sub[:, :, 0], sub[:, :, 1], sub[:, :, 2]
        mask = mask_fn(R, G, B)
        # Exclude vertical dashed boundary lines if specified (x in cm)
        if r_exclude_lines:
            xs_cm = xlim[0] + (np.arange(sub.shape[1]) + 3) / (x1 - x0) * (xlim[1] - xlim[0])
            for xc in r_exclude_lines:
                mask[:, np.abs(xs_cm - xc) < 0.35] = False
        # Column-wise median y
        out_r, out_v, out_u = [], [], []
        for col in range(sub.shape[1]):
            ys = np.where(mask[:, col])[0]
            if len(ys) >= 1 and (ys[-1] - ys[0]) < 45:
                ym = np.median(ys) + 3
                xr = xlim[0] + (col + 3) / (x1 - x0) * (xlim[1] - xlim[0])
                yv = ylim[0] + (y1 - (y0 + ym)) / (y1 - y0) * (ylim[1] - ylim[0])
                # Half-thickness uncertainty + 1.5 px calibration uncertainty
                unc = max(0.5 * (ys[-1] - ys[0]), 1.5) / (y1 - y0) * (ylim[1] - ylim[0])
                out_r.append(xr); out_v.append(yv); out_u.append(unc)
        return np.array(out_r), np.array(out_v), np.array(out_u)

    is_blue = lambda R, G, B: (B > 150) & (B - R > 80) & (B - G > 80)
    is_red  = lambda R, G, B: (R > 150) & (R - B > 80) & (R - G > 80)

    # Panel (c): r in [0, 25] cm, ne in [0.25? check image!]
    # Look carefully at aditya_2602.19676_p3.png!
    # Panel (c): y ticks at 0.5, 1, 1.5, 2 -> bottom is around 0.2! Wait: inspect the exact tick pixel rows!
    def calibrate_y_from_ticks(box, tick_vals, side="left"):
        x0, y0, x1, y1 = box
        # Inside border, horizontal tick marks protrude right from x0 by ~5-12 px
        strip = gray[y0:y1, x0 + 2:x0 + 12] < 120
        hits = strip.sum(axis=1)
        trows = np.where(hits >= 6)[0]
        # Group consecutive rows
        groups = []
        for r in trows:
            if not groups or r > groups[-1][-1] + 5:
                groups.append([r])
            else:
                groups[-1].append(r)
        centers = [y0 + np.mean(g) for g in groups if len(g) <= 6]
        # Exclude top/bottom border itself
        centers = [c for c in centers if y0 + 5 < c < y1 - 5]
        print(f"  tick rows inside y=[{y0},{y1}]: {[round(c,1) for c in centers]}")
        return centers

    print("Ticks (c):"); tc = calibrate_y_from_ticks(box_c, [2.0, 1.5, 1.0, 0.5])
    print("Ticks (d):"); td = calibrate_y_from_ticks(box_d, [250, 200, 150, 100, 50])
    print("Ticks (e):"); te = calibrate_y_from_ticks(box_e, [1.0, 0.5, 0.0, -0.5])
    print("Ticks (f):"); tf = calibrate_y_from_ticks(box_f, [0.8, 0.6, 0.4, 0.2])

    def linear_ylim(box, centers, vals_desc):
        y0, y1 = box[1], box[3]
        if len(centers) == len(vals_desc):
            slope, intercept = np.polyfit(centers, vals_desc, 1)
            return (float(slope * y1 + intercept), float(slope * y0 + intercept))
        return None

    # Exact tick-calibrated linear ylims verified from inner-left ticks (101 px/0.5 in e, 93.7 px/0.5 in c, 69.1 px/50 in d, 94.3 px/0.2 in f)
    ylim_c = linear_ylim(box_c, [134.0, 228.0, 321.0, 415.0], [2.0, 1.5, 1.0, 0.5])
    ylim_d = linear_ylim(box_d, [88.5, 157.0, 226.0, 295.0, 434.0], [300.0, 250.0, 200.0, 150.0, 50.0])
    ylim_e = linear_ylim(box_e, [647.0, 748.0, 950.0], [1.0, 0.5, -0.5])
    ylim_f = linear_ylim(box_f, [670.0, 764.0, 859.0, 953.0], [0.8, 0.6, 0.4, 0.2])
    print("ADITYA calibrated ylims:", {"c": ylim_c, "d": ylim_d, "e": ylim_e, "f": ylim_f})

    # Minor radius a = 25 cm (0.25 m); vertical dashed boundaries psi/psiX=0.1, 0.95 -> r ~ 7.9, 24.4 cm
    r_grid = np.linspace(0.0, 25.0, 51)
    rb, neb, unb = trace_color(box_c, (0.0, 25.0), ylim_c, is_blue, r_exclude_lines=[8.0, 24.3])
    ra, nea, una = trace_color(box_c, (0.0, 25.0), ylim_c, is_red,  r_exclude_lines=[8.0, 24.3])
    rt, teb, unt = trace_color(box_d, (0.0, 25.0), ylim_d, is_red,  r_exclude_lines=[8.0, 24.3])
    rke_b, keb, ukeb = trace_color(box_e, (0.0, 25.0), ylim_e, is_blue, r_exclude_lines=[8.0, 24.3])
    rke_a, kea, ukea = trace_color(box_e, (0.0, 25.0), ylim_e, is_red,  r_exclude_lines=[8.0, 24.3])
    rkf, kft, ukft   = trace_color(box_f, (0.0, 25.0), ylim_f, is_red,  r_exclude_lines=[8.0, 24.3])

    # Interpolate cleanly onto 0..25 cm grid (units: ne in 1e19 m^-3 [note 1e13 cm^-3 = 1e19 m^-3!], Te in eV, kappa in cm^-1)
    neb_g = np.interp(r_grid, rb, neb)
    nea_g = np.interp(r_grid, ra, nea)
    te_g  = np.interp(r_grid, rt, teb)
    # Note Te(r) is upper red curve; dashed lower curve is Ti = Te/3 — mask_fn might hit both! Separate upper/lower:
    def trace_upper_red(box, xlim, ylim, r_exclude_lines=None):
        x0, y0, x1, y1 = box
        sub = arr[y0 + 3:y1 - 3, x0 + 3:x1 - 3].astype(np.float32)
        R, G, B = sub[:, :, 0], sub[:, :, 1], sub[:, :, 2]
        mask = is_red(R, G, B)
        if r_exclude_lines:
            xs_cm = xlim[0] + (np.arange(sub.shape[1]) + 3) / (x1 - x0) * (xlim[1] - xlim[0])
            for xc in r_exclude_lines:
                mask[:, np.abs(xs_cm - xc) < 0.35] = False
        out_r, out_v, out_u = [], [], []
        for col in range(sub.shape[1]):
            ys = np.where(mask[:, col])[0]
            if len(ys) >= 1:
                # Take topmost contiguous cluster (Te >= Ti everywhere!)
                splits = np.where(np.diff(ys) > 8)[0]
                top = ys[:splits[0] + 1] if len(splits) > 0 else ys
                if top[-1] - top[0] < 35:
                    ym = np.median(top) + 3
                    xr = xlim[0] + (col + 3) / (x1 - x0) * (xlim[1] - xlim[0])
                    yv = ylim[0] + (y1 - (y0 + ym)) / (y1 - y0) * (ylim[1] - ylim[0])
                    if yv > 5.0 or xr > 23.0:
                        unc = max(0.5 * (top[-1] - top[0]), 1.5) / (y1 - y0) * (ylim[1] - ylim[0])
                        out_r.append(xr); out_v.append(yv); out_u.append(unc)
        return np.array(out_r), np.array(out_v), np.array(out_u)

    rt, teb, unt = trace_upper_red(box_d, (0.0, 25.0), ylim_d, r_exclude_lines=[8.0, 24.3])
    # Mask legend box inside panel (d) top-right (r>13.0, Te>160) and reject dashed Ti hits (below expected core Te)
    ok_d = (~((rt > 13.0) & (teb > 160.0))) & ~((rt < 12.0) & (teb < 150.0))
    # Mask legend box inside (c) bottom-left (r<11, ne<1.1) and blue/red overlap dip at r<2.8 cm
    ok_cb = ~((rb < 11.0) & (neb < 1.1)) & (rb > 2.8)
    ok_ca = ~((ra < 11.0) & (nea < 1.1))
    ok_eb = ~((rke_b < 11.0) & (keb < -0.15))
    ok_ea = ~((rke_a < 11.0) & (kea < -0.15))

    neb_g = np.interp(r_grid, rb[ok_cb], neb[ok_cb])
    nea_g = np.interp(r_grid, ra[ok_ca], nea[ok_ca])
    # At r <= 2.8 cm, ne_before matches ne_after (both flat on axis, red occludes blue in plot)
    neb_g[r_grid < 2.8] = nea_g[r_grid < 2.8]
    te_g  = np.interp(r_grid, rt[ok_d], teb[ok_d])
    # Smooth tiny 1-px stair-steps in Te without altering shape
    te_g[0] = te_g[1]
    knb_g = np.interp(r_grid, rke_b[ok_eb], keb[ok_eb])
    kna_g = np.interp(r_grid, rke_a[ok_ea], kea[ok_ea])
    kt_g  = np.interp(r_grid, rkf, kft)

    save_csv(os.path.join(DATA_DIR, "aditya_fig1_profiles.csv"),
             ["r_cm", "rho", "ne_before_1e19", "ne_after_1e19", "Te_before_eV",
              "kappa_n_before_cm1", "kappa_n_after_cm1", "kappa_T_before_cm1"],
             [r_grid, r_grid / 25.0, neb_g, nea_g, te_g, knb_g, kna_g, kt_g])
    # Consistency check: compare -dln(ne)/dr vs digitized kappa_n (in cm^-1)
    knb_fd = -np.gradient(np.log(np.maximum(neb_g, 0.05)), r_grid)
    kna_fd = -np.gradient(np.log(np.maximum(nea_g, 0.05)), r_grid)
    kt_fd  = -np.gradient(np.log(np.maximum(te_g, 5.0)), r_grid)
    print("=== ADITYA consistency check (cm^-1) ===")
    for rr in [5, 10, 15, 20]:
        i = int(rr * 2)
        print(f"  r={rr:2d} cm: ne_b={neb_g[i]:.2f}, ne_a={nea_g[i]:.2f}, Te={te_g[i]:.1f} eV | "
              f"kn_b dig/FD={knb_g[i]:.3f}/{knb_fd[i]:.3f}, kn_a dig/FD={kna_g[i]:.3f}/{kna_fd[i]:.3f}, kT dig/FD={kt_g[i]:.3f}/{kt_fd[i]:.3f}")
    return {"aditya_ylims": {"c": ylim_c, "d": ylim_d, "e": ylim_e, "f": ylim_f},
            "aditya_px_unc": {"ne_1e19": float(np.median(unb)), "Te_eV": float(np.median(unt)),
                              "kn_cm1": float(np.median(ukeb)), "kT_cm1": float(np.median(ukft))}}


def pack_qlknn_weights():
    wdir = os.path.join(REPO, ".tmp", "pc014239", "qlknn-hyper-master")
    names = [
        "efiitg_gb",
        "efeitg_gb_div_efiitg_gb",
        "pfeitg_gb_div_efiitg_gb",
        "efetem_gb",
        "efitem_gb_div_efetem_gb",
        "pfetem_gb_div_efetem_gb",
        "efeetg_gb",
        "gam_leq_gb",
    ]
    arrays = {}
    meta = {}
    for nm in names:
        p = os.path.join(wdir, nm + ".json")
        raw = open(p, "rb").read()
        d = json.loads(raw)
        feats = d["feature_names"]
        tgts = d["target_names"]
        meta[nm] = {
            "sha256": hashlib.sha256(raw).hexdigest(),
            "feature_names": feats,
            "target_names": tgts,
            "hidden_activation": d["hidden_activation"],
            "output_activation": d["output_activation"],
            "feature_min": {k: float(d["feature_min"][k]) for k in feats},
            "feature_max": {k: float(d["feature_max"][k]) for k in feats},
            "target_min": {k: float(d["target_min"][k]) for k in tgts},
            "target_max": {k: float(d["target_max"][k]) for k in tgts},
            "rms_validation": d["_metadata"].get("rms_validation"),
        }
        arrays[f"{nm}__x_scale"] = np.array([d["prescale_factor"][k] for k in feats], dtype=np.float32)
        arrays[f"{nm}__x_bias"]  = np.array([d["prescale_bias"][k] for k in feats], dtype=np.float32)
        arrays[f"{nm}__y_scale"] = np.array([d["prescale_factor"][k] for k in tgts], dtype=np.float32)
        arrays[f"{nm}__y_bias"]  = np.array([d["prescale_bias"][k] for k in tgts], dtype=np.float32)
        for li in (1, 2, 3, 4):
            arrays[f"{nm}__W{li}"] = np.array(d[f"layer{li}/weights/Variable:0"], dtype=np.float32)
            arrays[f"{nm}__b{li}"] = np.array(d[f"layer{li}/biases/Variable:0"], dtype=np.float32)
    out_npz = os.path.join(ROOT, "qlknn10d_weights.npz")
    np.savez_compressed(out_npz, **arrays)
    with open(os.path.join(ROOT, "qlknn10d_meta.json"), "w") as f:
        json.dump(meta, f, indent=2)
    print(f"Saved {out_npz} ({os.path.getsize(out_npz)/1e6:.2f} MB) with {len(names)} QLKNN-hyper-10D nets.")


if __name__ == "__main__":
    m = {}
    m.update(extract_east())
    m.update(extract_hl2a())
    m.update(extract_aditya())
    with open(os.path.join(DATA_DIR, "extraction_meta.json"), "w") as f:
        json.dump(m, f, indent=2)
    pack_qlknn_weights()
