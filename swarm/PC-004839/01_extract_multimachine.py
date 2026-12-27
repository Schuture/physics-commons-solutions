#!/usr/bin/env python3
"""
01_extract_multimachine.py
Extract and verify:
  1. Clean DIII-D NT dataset from Paz-Soldan (2024) nfad69a4supp1.xlsx
  2. Exact vector curves & separatrix contours from Balestri et al. (2026) arXiv:2610.17974
  3. Calibrated scatter digitization from Vanovac et al. (2026) NF 66, 106040 (Figs. 3, 9, 10, 11)
     with verification overlays and cross-figure matching uncertainty report.

All outputs are compact CSVs in ./data/ (relative to this script).
Verification overlays are saved in $PC004839_TMP_DIR (default ./tmp_verify).
"""
import os
import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
import pymupdf
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import cm
from scipy import ndimage
from scipy.optimize import linear_sum_assignment

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
OUT_DATA = os.path.join(BASE_DIR, "data")
TMP_DIR = os.environ.get("PC004839_TMP_DIR", os.path.join(BASE_DIR, "tmp_verify"))
RAW_DIR = os.environ.get("PC004839_RAW_DIR", os.path.join(BASE_DIR, "raw"))

XLSX_PATH = os.path.join(RAW_DIR, "nfad69a4supp1.xlsx")
BALESTRI_PDF = os.path.join(RAW_DIR, "balestri2026.pdf")
VANOVAC_PDF = os.path.join(RAW_DIR, "iop_ae9b21.pdf")


# ----------------------------------------------------------------------
# 1. DIII-D NT Excel Table
# ----------------------------------------------------------------------
def extract_diiid():
    df_raw = pd.read_excel(XLSX_PATH, sheet_name="output", header=0)
    units = df_raw.iloc[0].to_dict()
    d = df_raw.iloc[1:].copy().reset_index(drop=True)
    for c in d.columns:
        d[c] = pd.to_numeric(d[c], errors="coerce")
    d["shotnum"] = d["shotnum"].astype(int)
    d["dt_ms"] = d["tend"] - d["tstart"]
    d["pin_loss_calc"] = d["pinj"] + d["pohm"] + d["pech"] - d["wdot"]
    d["p_gap_mw"] = d["pin_loss_calc"] - d["ptot"]
    d["wth_calc"] = d["wmhd"] - d["wfast"]
    d["f_fast"] = d["wfast"] / d["wmhd"]
    d["f_ech"] = np.clip(d["pech"], 0.0, None) / d["ptot"]
    d["f_ohm"] = d["pohm"] / d["ptot"]
    d["f_nbi"] = d["pinj"] / d["ptot"]
    d["te_over_ti"] = d["te_core"] / d["ti_core"]
    d["n_peak"] = d["ne_core"] / d["density"]
    d["valid_tauth"] = d["tauth"].notna() & (d["tauth"] > 0)
    d["fgw_le_1"] = d["f_gw"] <= 1.0
    d["has_rot"] = d["v_rot,core"].notna() & (d["v_rot,core"] > 0)
    d["has_zeff"] = d["zefft6"].notna() & (d["zefft6"] > 0)
    # Audit exact identities
    v = d[d["valid_tauth"]]
    rel_taue = np.abs(v["taue"] * v["pin_loss_calc"] / v["wmhd"] - 1.0).max()
    rel_tauth = np.abs(v["tauth"] * v["pin_loss_calc"] / v["wth_calc"] - 1.0).max()
    print(f"[DIII-D] rows={len(d)}, shots={d['shotnum'].nunique()}, valid_tauth={len(v)}, "
          f"fgw<=1(valid)={(v['fgw_le_1']).sum()}, fgw>1(valid)={(~v['fgw_le_1']).sum()}")
    print(f"[DIII-D] identity max rel err: taue={rel_taue:.2e}, tauth={rel_tauth:.2e}")
    print(f"[DIII-D] p_gap=(pinj+pohm+pech-wdot)-ptot: med={v['p_gap_mw'].median():.3f} MW, "
          f"range=[{v['p_gap_mw'].min():.3f}, {v['p_gap_mw'].max():.3f}]")
    out = os.path.join(OUT_DATA, "diiid_nt_clean.csv")
    d.to_csv(out, index=False)
    return d


# ----------------------------------------------------------------------
# 2. Vector extraction helpers for Balestri (2026)
# ----------------------------------------------------------------------
def path_to_xy(drawing):
    pts = []
    for it in drawing["items"]:
        if it[0] == "l":
            if not pts:
                pts.append((it[1].x, it[1].y))
            pts.append((it[2].x, it[2].y))
        elif it[0] == "re":
            r = it[1]
            pts.extend([(r.x0, r.y0), (r.x1, r.y1)])
        elif it[0] == "c":
            if not pts:
                pts.append((it[1].x, it[1].y))
            pts.append((it[4].x, it[4].y))
    return np.array(pts) if pts else np.zeros((0, 2))


def map_pts(pts, box, xlim, ylim):
    # box = (x0, y0, x1, y1) in PDF points; y grows downward!
    x0, y0, x1, y1 = box
    x = xlim[0] + (pts[:, 0] - x0) / (x1 - x0) * (xlim[1] - xlim[0])
    y = ylim[1] - (pts[:, 1] - y0) / (y1 - y0) * (ylim[1] - ylim[0])
    return x, y


def contour_shape_params(R, Z):
    """Exact plasma shape parameters from a closed LCFS or flux surface contour (R, Z)."""
    Rmax, Rmin = R.max(), R.min()
    Zmax, Zmin = Z.max(), Z.min()
    idx_top = np.argmax(Z)
    idx_bot = np.argmin(Z)
    R0 = 0.5 * (Rmax + Rmin)
    a = 0.5 * (Rmax - Rmin)
    Z0 = 0.5 * (Zmax + Zmin)
    eps = a / R0
    A = R0 / a
    kappa = 0.5 * (Zmax - Zmin) / a
    kappa_u = (Zmax - Z0) / a
    kappa_l = (Z0 - Zmin) / a
    delta_u = (R0 - R[idx_top]) / a
    delta_l = (R0 - R[idx_bot]) / a
    delta_avg = 0.5 * (delta_u + delta_l)
    # Cross-sectional area (shoelace formula) and kappa_a = Area / (pi a^2)
    area = 0.5 * np.abs(np.dot(R, np.roll(Z, -1)) - np.dot(Z, np.roll(R, -1)))
    kappa_a = area / (np.pi * a**2)
    return dict(R0=R0, a=a, Z0=Z0, eps=eps, A=A, kappa=kappa, kappa_u=kappa_u,
                kappa_l=kappa_l, delta_u=delta_u, delta_l=delta_l,
                delta_avg=delta_avg, area=area, kappa_a=kappa_a)


def find_plot_box(drawings, target_rect_approx):
    """Find exact white-filled box closest to (x0, y0, x1, y1)."""
    best, best_d = None, 1e9
    for d in drawings:
        f = d.get("fill")
        if f and tuple(round(v, 2) for v in f) == (1.0, 1.0, 1.0):
            r = d["rect"]
            dist = abs(r.x0 - target_rect_approx[0]) + abs(r.y0 - target_rect_approx[1]) + \
                   abs(r.x1 - target_rect_approx[2]) + abs(r.y1 - target_rect_approx[3])
            if dist < best_d:
                best_d = dist
                best = (r.x0, r.y0, r.x1, r.y1)
    assert best_d < 5.0, f"Box match failed: dist={best_d}, target={target_rect_approx}"
    return best


def verify_axis_ticks(pg, box, xlim, ylim, tol=8.0):
    """Sanity-check xlim/ylim against PDF numeric tick words."""
    words = pg.get_text("words")
    x0, y0, x1, y1 = box
    x_ticks, y_ticks = [], []
    for w in words:
        s = w[4].replace("−", "-")
        try:
            val = float(s)
        except ValueError:
            continue
        cx, cy = 0.5 * (w[0] + w[2]), 0.5 * (w[1] + w[3])
        if y1 - 2 <= w[1] <= y1 + 14 and x0 - 15 <= cx <= x1 + 15:
            x_ticks.append((cx, val))
        if x0 - 28 <= w[2] <= x0 + 2 and y0 - 8 <= cy <= y1 + 8:
            y_ticks.append((cy, val))
    # Verify linear map agrees with at least endpoints/ticks
    errs = []
    for cx, val in x_ticks:
        if xlim[0] - 1e-6 <= val <= xlim[1] + 1e-6:
            pred = x0 + (val - xlim[0]) / (xlim[1] - xlim[0]) * (x1 - x0)
            errs.append(abs(cx - pred))
    for cy, val in y_ticks:
        if ylim[0] - 1e-6 <= val <= ylim[1] + 1e-6:
            pred = y1 - (val - ylim[0]) / (ylim[1] - ylim[0]) * (y1 - y0)
            errs.append(abs(cy - pred))
    if errs and max(errs) > tol:
        print(f"  [WARN] tick check max_err={max(errs):.2f} pt (x={x_ticks}, y={y_ticks})")
    return errs


def extract_balestri():
    doc = pymupdf.open(BALESTRI_PDF)

    # --- Fig. 1 (p6, idx=5): 1 - a_NT/a_PT vs kappa in [0.5, 2.0], y in [-1.5, 1.0] ---
    pg = doc[5]
    ds = pg.get_drawings()
    box = find_plot_box(ds, (169.3, 184.4, 545.9, 374.7))
    verify_axis_ticks(pg, box, (0.5, 2.0), (-1.5, 1.0))
    f1_rows = {}
    cmap_f1 = {(0.0, 0.45, 0.74): "vDy", (0.85, 0.32, 0.1): "dvDy_dz", (0.93, 0.69, 0.12): "gyy"}
    for d in ds:
        c = d.get("color")
        if c and len(d["items"]) == 30:
            ck = tuple(round(v, 2) for v in c)
            if ck in cmap_f1:
                pts = path_to_xy(d)
                x, y = map_pts(pts, box, (0.5, 2.0), (-1.5, 1.0))
                f1_rows["kappa"] = x
                f1_rows[f"rel_{cmap_f1[ck]}"] = y
    df_f1 = pd.DataFrame(f1_rows)
    df_f1.to_csv(os.path.join(OUT_DATA, "balestri_fig1_kappa_proxies.csv"), index=False)
    print(f"[Balestri Fig.1] extracted {len(df_f1)} kappa points: [{df_f1['kappa'].min():.3f}, {df_f1['kappa'].max():.3f}]")
    # Print zero-crossing estimates
    for col in ["rel_vDy", "rel_dvDy_dz", "rel_gyy"]:
        sgn = np.sign(df_f1[col].values)
        idx = np.where(np.diff(sgn) != 0)[0]
        if len(idx):
            i = idx[0]
            k0 = np.interp(0.0, [df_f1[col].iloc[i+1], df_f1[col].iloc[i]],
                           [df_f1["kappa"].iloc[i+1], df_f1["kappa"].iloc[i]])
            print(f"  {col}: zero crossing at kappa={k0:.3f}, min={df_f1[col].min():.3f} at kappa={df_f1.loc[df_f1[col].idxmin(),'kappa']:.3f}")

    # --- Fig. 9 (p12, idx=11): TCV LCFS contours ---
    pg = doc[11]
    ds = pg.get_drawings()
    shapes = []
    # Left panel: kappa=1.5 (#85531 NT blue, #85520 PT red)
    b_tcv_hi = find_plot_box(ds, (208.5, 108.4, 299.0, 341.7))
    b_tcv_lo = find_plot_box(ds, (399.7, 108.4, 490.1, 341.7))
    verify_axis_ticks(pg, b_tcv_hi, (0.6, 1.2), (-0.8, 0.8))
    verify_axis_ticks(pg, b_tcv_lo, (0.6, 1.2), (-0.8, 0.8))
    contours_store = {}
    for idx_d, name, box_u, xlim, ylim in [
        (48, "TCV_85531_NT_LCFS", b_tcv_hi, (0.6, 1.2), (-0.8, 0.8)),
        (49, "TCV_85520_PT_LCFS", b_tcv_hi, (0.6, 1.2), (-0.8, 0.8)),
        (100, "TCV_86414_NT_LCFS", b_tcv_lo, (0.6, 1.2), (-0.8, 0.8)),
        (101, "TCV_86284_PT_LCFS", b_tcv_lo, (0.6, 1.2), (-0.8, 0.8)),
    ]:
        pts = path_to_xy(ds[idx_d])
        R, Z = map_pts(pts, box_u, xlim, ylim)
        sp = contour_shape_params(R, Z)
        sp["label"] = name
        sp["source"] = "Balestri2026_Fig9_vector"
        shapes.append(sp)
        contours_store[name] = (R, Z)

    # --- Fig. 10 (p12, idx=11): TCV kappa(rho_pol), delta(rho_pol) ---
    # Check exact boxes
    b_k_hi = find_plot_box(ds, (176.1, 465.4, 338.8, 559.1))
    b_d_hi = find_plot_box(ds, (175.6, 590.1, 337.1, 689.4))
    b_k_lo = find_plot_box(ds, (371.0, 465.7, 525.1, 559.4))
    b_d_lo = find_plot_box(ds, (371.0, 590.7, 525.1, 689.4))
    # Verify y-limits from Fig 10: kappa [0.8, 1.6], delta [-0.4, 0.4]
    verify_axis_ticks(pg, b_k_hi, (0.0, 1.0), (0.8, 1.6))
    verify_axis_ticks(pg, b_d_hi, (0.0, 1.0), (-0.4, 0.4))
    verify_axis_ticks(pg, b_k_lo, (0.0, 1.0), (0.8, 1.6))
    verify_axis_ticks(pg, b_d_lo, (0.0, 1.0), (-0.4, 0.4))
    tcv_prof_rows = []
    specs_10 = [
        (149, b_k_hi, (0.0, 1.0), (0.8, 1.6), "TCV_85531_NT", "kappa"),
        (150, b_k_hi, (0.0, 1.0), (0.8, 1.6), "TCV_85520_PT", "kappa"),
        (189, b_d_hi, (0.0, 1.0), (-0.4, 0.4), "TCV_85531_NT", "delta_top"),
        (190, b_d_hi, (0.0, 1.0), (-0.4, 0.4), "TCV_85531_NT", "delta_bot"),
        (191, b_d_hi, (0.0, 1.0), (-0.4, 0.4), "TCV_85531_NT", "delta_avg"),
        (192, b_d_hi, (0.0, 1.0), (-0.4, 0.4), "TCV_85520_PT", "delta_top"),
        (193, b_d_hi, (0.0, 1.0), (-0.4, 0.4), "TCV_85520_PT", "delta_bot"),
        (194, b_d_hi, (0.0, 1.0), (-0.4, 0.4), "TCV_85520_PT", "delta_avg"),
        (239, b_k_lo, (0.0, 1.0), (0.8, 1.6), "TCV_86414_NT", "kappa"),
        (240, b_k_lo, (0.0, 1.0), (0.8, 1.6), "TCV_86284_PT", "kappa"),
        (279, b_d_lo, (0.0, 1.0), (-0.4, 0.4), "TCV_86414_NT", "delta_top"),
        (280, b_d_lo, (0.0, 1.0), (-0.4, 0.4), "TCV_86414_NT", "delta_bot"),
        (281, b_d_lo, (0.0, 1.0), (-0.4, 0.4), "TCV_86414_NT", "delta_avg"),
        (282, b_d_lo, (0.0, 1.0), (-0.4, 0.4), "TCV_86284_PT", "delta_top"),
        (283, b_d_lo, (0.0, 1.0), (-0.4, 0.4), "TCV_86284_PT", "delta_bot"),
        (284, b_d_lo, (0.0, 1.0), (-0.4, 0.4), "TCV_86284_PT", "delta_avg"),
    ]
    for idx_d, bx, xl, yl, case, qty in specs_10:
        pts = path_to_xy(ds[idx_d])
        rho, val = map_pts(pts, bx, xl, yl)
        for rr, vv in zip(rho, val):
            tcv_prof_rows.append(dict(case=case, qty=qty, rho_pol=rr, value=vv))
    pd.DataFrame(tcv_prof_rows).to_csv(os.path.join(OUT_DATA, "balestri_fig10_tcv_shape_profiles.csv"), index=False)

    # --- Fig. 15 (p16, idx=15): DIII-D #171421 LCFS & rho=0.8 ---
    pg = doc[15]
    ds = pg.get_drawings()
    b_d3d = find_plot_box(ds, (272.6, 128.0, 398.0, 360.0)) if False else None
    # Locate exact box on p16 dynamically (largest white box < 250 pt wide)
    b_d3d = find_plot_box(ds, (278.1, 129.9, 420.8, 320.4))
    verify_axis_ticks(pg, b_d3d, (0.9, 2.4), (-0.8, 0.8))  # will warn if different
    # Better: fit axis map from tick words directly!
    def auto_axis_map(pg, box):
        words = pg.get_text("words")
        x0, y0, x1, y1 = box
        xt, yt = [], []
        for w in words:
            s = w[4].replace("−", "-")
            try:
                val = float(s)
            except ValueError:
                continue
            cx, cy = 0.5 * (w[0] + w[2]), 0.5 * (w[1] + w[3])
            if y1 - 2 <= w[1] <= y1 + 16 and x0 - 15 <= cx <= x1 + 15:
                xt.append((cx, val))
            if x0 - 30 <= w[2] <= x0 + 2 and y0 - 10 <= cy <= y1 + 10:
                yt.append((cy, val))
        # Fit linear regression cx -> val and cy -> val
        xt = np.array(xt); yt = np.array(yt)
        px = np.polyfit(xt[:, 0], xt[:, 1], 1)
        py = np.polyfit(yt[:, 0], yt[:, 1], 1)
        xlim = (px[0]*x0 + px[1], px[0]*x1 + px[1])
        ylim = (py[0]*y1 + py[1], py[0]*y0 + py[1])
        # Round nicely if close to 0.05 step
        rx = (round(xlim[0]*20)/20, round(xlim[1]*20)/20)
        ry = (round(ylim[0]*20)/20, round(ylim[1]*20)/20)
        return xlim, ylim, rx, ry, xt, yt

    xl_d, yl_d, rxd, ryd, _, _ = auto_axis_map(pg, b_d3d)
    print(f"[DIII-D Fig.15] box={tuple(round(v,1) for v in b_d3d)} xlim={tuple(round(v,3) for v in xl_d)} ylim={tuple(round(v,3) for v in yl_d)}")
    # Identify blue/red solid (LCFS) and dashed (rho=0.8)
    for i, d in enumerate(ds):
        c = d.get("color")
        if c and tuple(round(v, 2) for v in c) in [(0.0, 0.0, 1.0), (1.0, 0.0, 0.0)] and len(d["items"]) > 20:
            side = "NT" if round(c[2], 2) == 1.0 else "PT"
            surf = "rho08" if d.get("dashes") and "0" != str(d.get("dashes")).strip("[] ") else "LCFS"
            pts = path_to_xy(d)
            R, Z = map_pts(pts, b_d3d, rxd, ryd)
            sp = contour_shape_params(R, Z)
            sp["label"] = f"DIIID_171421_{side}_{surf}"
            sp["source"] = "Balestri2026_Fig15_vector"
            shapes.append(sp)
            contours_store[sp["label"]] = (R, Z)

    # --- Fig. 17 (p17, idx=16): AUG #43493 NT & #36157 PT LCFS & rho=0.85 ---
    pg = doc[16]
    ds = pg.get_drawings()
    b_aug = find_plot_box(ds, (283.2, 448.4, 418.7, 685.7))
    xl_a, yl_a, rxa, rya, _, _ = auto_axis_map(pg, b_aug)
    print(f"[AUG Fig.17] box={tuple(round(v,1) for v in b_aug)} xlim={tuple(round(v,3) for v in xl_a)} ylim={tuple(round(v,3) for v in yl_a)}")
    for i, d in enumerate(ds):
        c = d.get("color")
        if c and tuple(round(v, 2) for v in c) in [(0.0, 0.0, 1.0), (1.0, 0.0, 0.0)] and len(d["items"]) > 20:
            if d["rect"].y0 < 430: continue
            side = "NT_43493" if round(c[2], 2) == 1.0 else "PT_36157"
            surf = "rho085" if d.get("dashes") and "0" != str(d.get("dashes")).strip("[] ") else "LCFS"
            pts = path_to_xy(d)
            R, Z = map_pts(pts, b_aug, rxa, rya)
            sp = contour_shape_params(R, Z)
            sp["label"] = f"AUG_{side}_{surf}"
            sp["source"] = "Balestri2026_Fig17_vector"
            shapes.append(sp)
            contours_store[sp["label"]] = (R, Z)

    # --- Fig. 19 (p19, idx=18): JET #105835 LCFS (curve#4, longest) & inner (~rho=0.85?) ---
    pg = doc[18]
    ds = pg.get_drawings()
    b_jet = find_plot_box(ds, (282.1, 156.6, 409.6, 443.8))
    xl_j, yl_j, rxj, ryj, _, _ = auto_axis_map(pg, b_jet)
    print(f"[JET Fig.19] box={tuple(round(v,1) for v in b_jet)} xlim={tuple(round(v,3) for v in xl_j)} ylim={tuple(round(v,3) for v in yl_j)}")
    for idx_d, lbl in [(4, "JET_105835_NT_LCFS"), (6, "JET_105835_NT_rho_approx085")]:
        pts = path_to_xy(ds[idx_d])
        R, Z = map_pts(pts, b_jet, rxj, ryj)
        sp = contour_shape_params(R, Z)
        sp["label"] = lbl
        sp["source"] = "Balestri2026_Fig19_vector"
        shapes.append(sp)
        contours_store[lbl] = (R, Z)

    df_shapes = pd.DataFrame(shapes)
    df_shapes.to_csv(os.path.join(OUT_DATA, "balestri_shapes_summary.csv"), index=False)
    print("[Balestri shapes]")
    print(df_shapes[["label", "R0", "a", "eps", "A", "kappa", "kappa_a", "delta_u", "delta_l", "delta_avg"]].to_string(index=False))
    # Save LCFS contours compactly in npz
    np.savez_compressed(os.path.join(OUT_DATA, "balestri_contours.npz"),
                        **{f"{k}_R": v[0] for k, v in contours_store.items()},
                        **{f"{k}_Z": v[1] for k, v in contours_store.items()})

    # --- Fig. 14 (p15, idx=14): TCV proxies vs rho_tor ---
    pg = doc[14]
    ds = pg.get_drawings()
    prox_rows = []
    # 3 panels: <vDy>, <|dvDy/dz|>, <gyy>
    panels_14 = [
        ((154.9, 98.5, 270.3, 296.5), (0.6, 1.0), (-2.0, -0.6), "vDy", [48, 49, 50, 51]),
        ((303.6, 99.0, 416.2, 296.5), (0.6, 1.0), (0.0, 3.5), "dvDy_dz", [97, 98, 99, 100]),
        ((441.5, 99.0, 550.6, 296.5), (0.6, 1.0), (0.0, 8.0), "gyy", [149, 150, 151, 152]),
    ]
    for b_approx, xl, yl, qty, idxs in panels_14:
        bx = find_plot_box(ds, b_approx)
        verify_axis_ticks(pg, bx, xl, yl)
        for j, d_i in enumerate(idxs):
            d = ds[d_i]
            c = tuple(round(v, 2) for v in d["color"])
            dash = bool(d.get("dashes") and "0" != str(d.get("dashes")).strip("[] "))
            case = ("TCV_86414_NT_k095" if dash else "TCV_85531_NT_k150") if c == (0.0, 0.0, 1.0) \
                   else ("TCV_86284_PT_k095" if dash else "TCV_85520_PT_k150")
            pts = path_to_xy(d)
            rho, val = map_pts(pts, bx, xl, yl)
            for rr, vv in zip(rho, val):
                prox_rows.append(dict(machine="TCV", case=case, qty=qty, rho_tor=rr, value=vv))

    # --- Fig. 16 (p17, idx=16): DIII-D #171421 proxies ---
    pg = doc[16]
    ds = pg.get_drawings()
    # Find the 3 upper panels (y < 300)
    up_boxes = sorted([(d["rect"].x0, d["rect"].y0, d["rect"].x1, d["rect"].y1) for d in ds
                       if d.get("fill") and tuple(round(v, 2) for v in d["fill"]) == (1.0, 1.0, 1.0)
                       and 80 < d["rect"].width < 150 and 120 < d["rect"].height < 220 and d["rect"].y1 < 320])
    print(f"[DIII-D Fig.16] found {len(up_boxes)} boxes")
    yl_16 = [(-1.4, -0.5), (0.0, 3.0), (0.5, 4.5)]
    qty_16 = ["vDy", "dvDy_dz", "gyy"]
    for bx, yl, qty in zip(up_boxes, yl_16, qty_16):
        verify_axis_ticks(pg, bx, (0.4, 1.0), yl)
        for d in ds:
            c = d.get("color")
            if not c: continue
            ck = tuple(round(v, 2) for v in c)
            if ck not in [(0.0, 0.0, 1.0), (1.0, 0.0, 0.0)]: continue
            if len(d["items"]) < 5: continue  # skip 1-segment legend swatches
            r = d["rect"]
            if r.x0 >= bx[0] - 2 and r.x1 <= bx[2] + 2 and r.y0 >= bx[1] - 2 and r.y1 <= bx[3] + 2:
                case = "DIIID_171421_NT" if ck == (0.0, 0.0, 1.0) else "DIIID_171421_PT"
                pts = path_to_xy(d)
                rho, val = map_pts(pts, bx, (0.4, 1.0), yl)
                for rr, vv in zip(rho, val):
                    prox_rows.append(dict(machine="DIII-D", case=case, qty=qty, rho_tor=rr, value=vv))

    # --- Fig. 18 (p18, idx=17): AUG #43493 NT & #36157 PT proxies ---
    pg = doc[17]
    ds = pg.get_drawings()
    panels_18 = [
        ((153.3, 114.1, 260.4, 302.9), (0.4, 1.0), (-1.3, -0.15), "vDy", [39, 40]),
        ((297.2, 114.1, 411.1, 302.9), (0.4, 1.0), (0.0, 5.2), "dvDy_dz", [96, 97]),
        ((436.6, 114.1, 550.0, 302.9), (0.4, 1.0), (0.8, 6.8), "gyy", [138, 139]),
    ]
    for b_approx, xl_nom, yl_nom, qty, idxs in panels_18:
        bx = find_plot_box(ds, b_approx)
        xl_a, yl_a, _, _, xt, yt = auto_axis_map(pg, bx)
        print(f"  [AUG Fig.18 {qty}] xlim=({xl_a[0]:.3f},{xl_a[1]:.3f}) ylim=({yl_a[0]:.3f},{yl_a[1]:.3f})")
        for d_i in idxs:
            d = ds[d_i]
            ck = tuple(round(v, 2) for v in d["color"])
            case = "AUG_43493_NT" if ck == (0.0, 0.0, 1.0) else "AUG_36157_PT"
            pts = path_to_xy(d)
            rho, val = map_pts(pts, bx, xl_a, yl_a)
            for rr, vv in zip(rho, val):
                prox_rows.append(dict(machine="AUG", case=case, qty=qty, rho_tor=rr, value=vv))

    df_prox = pd.DataFrame(prox_rows)
    df_prox.to_csv(os.path.join(OUT_DATA, "balestri_profiles_proxies.csv"), index=False)
    print(f"[Balestri proxies] saved {len(df_prox)} points across {df_prox['case'].nunique()} cases")

    # --- Fig. 23 (p23, idx=22): nonlinear GENE heat fluxes Q_e, Q_i ---
    pg = doc[22]
    ds = pg.get_drawings()
    fig23_rows = []
    bars_spec = [
        ("DIII-D", find_plot_box(ds, (146.9, 138.8, 554.0, 281.1)), (0.0, 12.0)),
        ("AUG",    find_plot_box(ds, (149.0, 324.1, 552.4, 466.1)), (0.0, 12.0)),
        ("JET",    find_plot_box(ds, (151.0, 509.1, 546.9, 649.0)), (0.0, 200.0)),
    ]
    bar_labels = ["NT", "NT_PT_vD_FLR", "NT_PT_par", "NT_PT_all", "PT"]
    for mach, bx, yl in bars_spec:
        verify_axis_ticks(pg, bx, (0, 1), yl)
        rects = []
        for d in ds:
            f = d.get("fill")
            if not f: continue
            fk = tuple(round(v, 2) for v in f)
            if fk not in [(0.0, 0.45, 0.74), (0.85, 0.32, 0.1)]: continue
            for it in d["items"]:
                if it[0] == "re":
                    r = it[1]
                    if r.x0 >= bx[0] and r.x1 <= bx[2] and r.y0 >= bx[1] - 2 and r.y1 <= bx[3] + 2 and r.width > 15:
                        chan = "Qe" if fk == (0.0, 0.45, 0.74) else "Qi"
                        val_top = yl[1] - (r.y0 - bx[1]) / (bx[3] - bx[1]) * (yl[1] - yl[0])
                        val_bot = yl[1] - (r.y1 - bx[1]) / (bx[3] - bx[1]) * (yl[1] - yl[0])
                        rects.append((round(0.5*(r.x0+r.x1), 1), chan, val_top - val_bot, val_top))
                elif it[0] == "l":
                    pass
            # Fallback if bars are drawn as closed polygon subpaths rather than 're'
            if not any(it[0] == "re" for it in d["items"]):
                # Split on move/close via points jumps
                sub_pts = []
                cur = []
                for it in d["items"]:
                    if it[0] == "l":
                        if cur and (abs(it[1].x - cur[-1][0]) > 1e-2 or abs(it[1].y - cur[-1][1]) > 1e-2):
                            sub_pts.append(np.array(cur)); cur = []
                        if not cur: cur.append((it[1].x, it[1].y))
                        cur.append((it[2].x, it[2].y))
                if cur: sub_pts.append(np.array(cur))
                for sp_arr in sub_pts:
                    rx0, rx1 = sp_arr[:,0].min(), sp_arr[:,0].max()
                    ry0, ry1 = sp_arr[:,1].min(), sp_arr[:,1].max()
                    if rx0 >= bx[0] and rx1 <= bx[2] and ry0 >= bx[1]-2 and ry1 <= bx[3]+2 and (rx1-rx0) > 15:
                        chan = "Qe" if fk == (0.0, 0.45, 0.74) else "Qi"
                        val_top = yl[1] - (ry0 - bx[1]) / (bx[3] - bx[1]) * (yl[1] - yl[0])
                        val_bot = yl[1] - (ry1 - bx[1]) / (bx[3] - bx[1]) * (yl[1] - yl[0])
                        rects.append((round(0.5*(rx0+rx1), 1), chan, val_top - val_bot, val_top))
        # Group by x center
        xs = sorted(set(x for x, *_ in rects))
        assert len(xs) == 5, f"{mach} expected 5 bars, got {len(xs)}: {xs}"
        for x_c, bl in zip(xs, bar_labels):
            qe = [h for x, ch, h, _ in rects if x == x_c and ch == "Qe"][0]
            qi = [h for x, ch, h, _ in rects if x == x_c and ch == "Qi"][0]
            fig23_rows.append(dict(machine=mach, case=bl, Qe_MW=qe, Qi_MW=qi, Qtot_MW=qe+qi))
    df_q = pd.DataFrame(fig23_rows)
    df_q.to_csv(os.path.join(OUT_DATA, "balestri_fig23_heat_fluxes.csv"), index=False)
    print("[Balestri Fig.23 heat fluxes]")
    for mach, g in df_q.groupby("machine", sort=False):
        qnt = g.loc[g["case"]=="NT", "Qtot_MW"].values[0]
        qpt = g.loc[g["case"]=="PT", "Qtot_MW"].values[0]
        qvd = g.loc[g["case"]=="NT_PT_vD_FLR", "Qtot_MW"].values[0]
        qpa = g.loc[g["case"]=="NT_PT_par", "Qtot_MW"].values[0]
        print(f"  {mach:6s}: Q_NT={qnt:.2f}, Q_PT={qpt:.2f}, Q_PT/Q_NT={qpt/qnt:.2f}, "
              f"Q_vDFLR/Q_NT={qvd/qnt:.2f}, Q_par/Q_NT={qpa/qnt:.2f}")


# ----------------------------------------------------------------------
# 3. High-Precision Raster Digitization of Vanovac et al. (2026) AUG
# ----------------------------------------------------------------------
def find_plot_frame_rgb(img_rgb):
    """Detect main rectangular black axis frame (ignoring header rules and narrow colorbar box)."""
    gray = img_rgb.mean(axis=2)
    dark = gray < 105
    h, w = dark.shape
    # Find all horizontal rows with dark fraction > 0.35 and pick candidate y-pairs via vertical line runs
    col_sums = dark.sum(axis=0)
    vcols = np.where(col_sums > 0.45 * h)[0]
    # Group adjacent dark columns into line centers
    splits = np.where(np.diff(vcols) > 4)[0] + 1
    vlines = [float(g.mean()) for g in np.split(vcols, splits) if len(g) >= 1]
    # Main plot box is the leftmost pair separated by > 0.35 * w!
    x0 = vlines[0]
    x1 = [v for v in vlines[1:] if (v - x0) > 0.35 * w][0]
    # Now find horizontal lines spanning [x0+10 .. x1-10]
    row_frac = dark[:, int(x0)+10:int(x1)-10].mean(axis=1)
    hrows = np.where(row_frac > 0.85)[0]
    splits_h = np.where(np.diff(hrows) > 4)[0] + 1
    hlines = [float(g.mean()) for g in np.split(hrows, splits_h)]
    # Pick pair enclosing largest span (exclude thin page header rule separated by white gap where vlines don't exist)
    best_pair = None
    for i in range(len(hlines)):
        for j in range(i + 1, len(hlines)):
            yt, yb = hlines[i], hlines[j]
            if (yb - yt) < 0.35 * h: continue
            lf = dark[int(yt)+8:int(yb)-8, max(0,int(x0)-3):int(x0)+4].max(axis=1).mean()
            rf = dark[int(yt)+8:int(yb)-8, int(x1)-3:min(w,int(x1)+4)].max(axis=1).mean()
            if lf > 0.90 and rf > 0.90:
                if best_pair is None or (yb - yt) > (best_pair[1] - best_pair[0]):
                    best_pair = (yt, yb)
    assert best_pair is not None, f"Frame not found: vlines={vlines}, hlines={hlines}"
    return (x0, best_pair[0], x1, best_pair[1])


def calibrate_axis_ticks_from_frame(img_rgb, frame, is_x, tick_values, min_tick_len=10):
    """Detect inward/outward major tick marks along axis frame to map pixels -> data accurately."""
    x0, y0, x1, y1 = frame
    gray = img_rgb.mean(axis=2)
    dark = gray < 100
    # Inward ticks protrude ~8-15 px into plot interior
    for d_lo, d_hi in [(12, 20), (16, 23), (20, 26), (22, 28), (24, 31), (26, 33), (30, 38)]:
        if is_x:
            s1 = dark[int(y0)+d_lo:int(y0)+d_hi, int(x0)+3:int(x1)-3].mean(axis=0)
            s2 = dark[int(y1)-d_hi:int(y1)-d_lo, int(x0)+3:int(x1)-3].mean(axis=0)
            sig_maj = np.minimum(s1, s2) > 0.45
            lbl, n = ndimage.label(sig_maj)
            pos = sorted([float(np.mean(np.where(lbl == k)[0]) + int(x0) + 3) for k in range(1, n + 1)])
            pos = [p for p in pos if (x0 + 6 < p < x1 - 6)]
        else:
            s1 = dark[int(y0)+3:int(y1)-3, int(x0)+d_lo:int(x0)+d_hi].mean(axis=1)
            s2 = dark[int(y0)+3:int(y1)-3, int(x1)-d_hi:int(x1)-d_lo].mean(axis=1)
            sig_maj = np.minimum(s1, s2) > 0.45
            lbl, n = ndimage.label(sig_maj)
            pos = sorted([float(np.mean(np.where(lbl == k)[0]) + int(y0) + 3) for k in range(1, n + 1)], reverse=True)
            pos = [p for p in pos if (y0 + 6 < p < y1 - 6)]
        if len(pos) == len(tick_values):
            break
    if len(pos) != len(tick_values):
        # Retry with original 12..20
        print(f"  [WARN] tick count mismatch (is_x={is_x}): found {len(pos)} vs expected {len(tick_values)}; pos={np.round(pos,1)}")
        return None, pos
    coef = np.polyfit(pos, tick_values, 1)
    resid = np.max(np.abs(np.polyval(coef, pos) - np.array(tick_values)))
    print(f"  [Tick cal is_x={is_x}] {len(pos)} ticks, max_resid={resid:.2e}")
    return coef, pos


def build_colorbar_lut(img_rgb, frame, vmin, vmax):
    """Extract actual rendered colormap RGB ramp from the colorbar to the right of the frame."""
    x0, y0, x1, y1 = frame
    h, w, _ = img_rgb.shape
    gray = img_rgb.mean(axis=2)
    dark = gray < 90
    # Scan right of x1 for colorbar vertical dark border lines
    rx_start = int(x1) + 25
    col_sums = dark[int(y0)-5:int(y1)+5, rx_start:].mean(axis=0)
    cb_cols = np.where(col_sums > 0.85)[0] + rx_start
    cb_x0, cb_x1 = int(cb_cols[0]), int(cb_cols[-1])
    # Sample center column of colorbar inside [y0+3 .. y1-3]
    mid_col = (cb_x0 + cb_x1) // 2
    cb_top = int(np.where(dark[:, mid_col])[0][0]) + 3
    cb_bot = int(np.where(dark[:, mid_col])[0][-1]) - 3
    # Actually detect top/bottom of colorbar box
    row_sums = dark[:, cb_x0:cb_x1+1].mean(axis=1)
    cb_rows = np.where(row_sums > 0.85)[0]
    cb_y0, cb_y1 = int(cb_rows[0]) + 3, int(cb_rows[-1]) - 3
    # Calibrate colorbar limits using viridis lookup against matplotlib viridis
    lut_rgb = img_rgb[cb_y0:cb_y1+1, mid_col-2:mid_col+3, :].mean(axis=1) / 255.0
    # Reverse so index 0 -> vmin (bottom), index -1 -> vmax (top)
    lut_rgb = lut_rgb[::-1]
    lut_vals = np.linspace(vmin, vmax, len(lut_rgb))
    # Also verify against colorbar ticks using the actual colorbar frame
    cb_frame = (cb_x0, cb_y0 - 3, cb_x1, cb_y1 + 3)
    return lut_rgb, lut_vals, cb_frame


def calibrate_colorbar_range(img_rgb, cb_frame, tick_vals):
    """Detect inward OR outward ticks on colorbar (using luminance jump vs colorbar interior to work on dark purple too)."""
    x0, y0, x1, y1 = cb_frame
    gray = img_rgb.mean(axis=2)
    # Compare narrow strip near right edge (x1-12..x1-3) against interior center column (mid)!
    # A tick mark is much darker than mid (on yellow/green) or check exact black R,G,B < 30!
    is_black = (img_rgb.max(axis=2) < 40)
    # Check both outward (x1+2..x1+10) and inward (x1-10..x1-2)
    # Exclude top/bottom border rows (within 8 px of y0/y1)!
    y_lo, y_hi = int(y0) + 8, int(y1) - 8
    s_out = is_black[y_lo:y_hi, int(x1)+2:int(x1)+10].mean(axis=1)
    s_in  = is_black[y_lo:y_hi, int(x1)-10:int(x1)-2].mean(axis=1)
    s_use = s_out if (ndimage.label(s_out > 0.4)[1] == len(tick_vals)) else s_in
    lbl, n = ndimage.label(s_use > 0.4)
    pos = sorted([np.mean(np.where(lbl == k)[0]) + y_lo for k in range(1, n + 1)], reverse=True)
    if len(pos) != len(tick_vals):
        # Try matching against exact matplotlib viridis RGB lut to locate vmin, vmax!
        mid_col = (int(x0) + int(x1)) // 2
        lut = img_rgb[int(y0)+4:int(y1)-3, mid_col-1:mid_col+2, :].mean(axis=1) / 255.0
        # Use detected outward ticks if subset is clean (e.g., excluding bottom dark ticks)
        print(f"  [WARN] cb tick count {len(pos)} vs {len(tick_vals)}: s_out_n={ndimage.label(s_out>0.4)[1]}, s_in_n={ndimage.label(s_in>0.4)[1]}, pos={np.round(pos,1)}")
        # Fallback: linear fit on visible top ticks (last len(pos) values of tick_vals)
        if len(pos) >= 2:
            # Determine outward tick spacing via median diff
            dy = np.median(np.abs(np.diff(pos)))
            dt = float(np.median(np.diff(tick_vals)))
            # Match pos to closest subset of tick_vals (usually top ticks are unambiguous!)
            tv_sub = tick_vals[-len(pos):]
            coef = np.polyfit(pos, tv_sub, 1)
            vmin = float(np.polyval(coef, y1))
            vmax = float(np.polyval(coef, y0))
            print(f"  [CB cal fallback top-{len(pos)}] vmin={vmin:.3f}, vmax={vmax:.3f}, max_resid={np.max(np.abs(np.polyval(coef,pos)-tv_sub)):.2e}")
            return vmin, vmax
        return None
    coef = np.polyfit(pos, tick_vals, 1)
    vmin = float(np.polyval(coef, y1))
    vmax = float(np.polyval(coef, y0))
    print(f"  [CB cal] vmin={vmin:.3f}, vmax={vmax:.3f}, max_resid={np.max(np.abs(np.polyval(coef,pos)-tick_vals)):.2e}")
    return vmin, vmax


def detect_colored_markers(img_rgb, frame, lut_rgb, lut_vals, px_coef, py_coef,
                           min_area=120, dist_tol=0.14):
    """Detect circular filled markers (scale-invariant: learns single-marker area & radius automatically)."""
    x0, y0, x1, y1 = frame
    sub = img_rgb[int(y0)+4:int(y1)-3, int(x0)+4:int(x1)-3, :].astype(float) / 255.0
    sat = sub.max(axis=2) - sub.min(axis=2)
    lum = sub.mean(axis=2)
    is_fg = (sat > 0.14) & (lum > 0.08) & (lum < 0.96)
    lbl, n = ndimage.label(is_fg)
    # First pass: estimate single-marker area from isolated compact blobs (aspect ~ 1, fill > 0.65)
    single_areas = []
    for k in range(1, n + 1):
        ys, xs = np.where(lbl == k)
        area = len(xs)
        if area < min_area: continue
        bw = xs.max() - xs.min() + 1
        bh = ys.max() - ys.min() + 1
        aspect = max(bw, bh) / max(1, min(bw, bh))
        fill = area / float(bw * bh)
        if aspect < 1.25 and 0.68 < fill < 0.90:
            single_areas.append(area)
    a_single = float(np.median(single_areas)) if single_areas else 650.0
    r_single = np.sqrt(a_single / np.pi)
    print(f"    [marker scale] n_iso={len(single_areas)}, a_single={a_single:.0f} px, r={r_single:.1f} px")

    # Second pass: detect singles and split merged clusters using distance-transform peaks
    pts = []
    for k in range(1, n + 1):
        ys, xs = np.where(lbl == k)
        area = len(xs)
        if area < min_area:
            continue
        if area <= 1.38 * a_single:
            cy = ys.mean() + int(y0) + 4
            cx = xs.mean() + int(x0) + 4
            dist_from_c = np.hypot(xs - xs.mean(), ys - ys.mean())
            inner = dist_from_c <= np.percentile(dist_from_c, 60)
            rgb = np.median(sub[ys[inner], xs[inner]], axis=0)
            cdist = np.linalg.norm(lut_rgb - rgb[None, :], axis=1)
            bi = int(np.argmin(cdist))
            if cdist[bi] < dist_tol:
                pts.append((cx, cy, float(np.polyval(px_coef, cx)), float(np.polyval(py_coef, cy)),
                            float(lut_vals[bi]), float(cdist[bi]), area, "single"))
        else:
            mask_k = (lbl == k)
            ys_min, ys_max = ys.min(), ys.max()
            xs_min, xs_max = xs.min(), xs.max()
            patch = mask_k[max(0, ys_min-2):ys_max+3, max(0, xs_min-2):xs_max+3]
            dt = ndimage.distance_transform_edt(patch)
            fsize = max(5, int(round(1.1 * r_single)))
            loc_max = (dt == ndimage.maximum_filter(dt, size=fsize)) & (dt >= 0.48 * r_single)
            py_l, px_l = np.where(loc_max)
            # Merge peaks closer than 0.65 * r_single
            centers = []
            order = np.argsort(-dt[py_l, px_l])
            for oi in order:
                gy, gx = py_l[oi] + max(0, ys_min-2), px_l[oi] + max(0, xs_min-2)
                if all(np.hypot(gx - c0[0], gy - c0[1]) > 0.70 * r_single for c0 in centers):
                    centers.append((gx, gy))
            if len(centers) <= 1 and area > 1.55 * a_single:
                n_est = max(2, int(round(area / a_single)))
                from sklearn.cluster import KMeans
                km = KMeans(n_clusters=n_est, random_state=0, n_init=10).fit(np.column_stack([xs, ys]))
                centers = [(float(c0[0]), float(c0[1])) for c0 in km.cluster_centers_]
                tag = f"km{n_est}"
            else:
                tag = f"dt{len(centers)}"
            for gx, gy in centers:
                d2 = np.hypot(xs - gx, ys - gy)
                sel = d2 <= max(3.0, 0.45 * r_single)
                if sel.sum() < 5: continue
                rgb = np.median(sub[ys[sel], xs[sel]], axis=0)
                cdist = np.linalg.norm(lut_rgb - rgb[None, :], axis=1)
                bi = int(np.argmin(cdist))
                cx = gx + int(x0) + 4
                cy = gy + int(y0) + 4
                pts.append((cx, cy, float(np.polyval(px_coef, cx)), float(np.polyval(py_coef, cy)),
                            float(lut_vals[bi]), float(cdist[bi]), area, tag))
    return pts


def detect_fig10_markers(img_rgb, frame, px_coef, py_coef):
    """Detect tab:blue, tab:orange, tab:green black-outlined circular markers in Vanovac Fig. 10."""
    # Exact matplotlib tab10 RGBs (0..1)
    colors = {
        "ne_3_4": np.array([0x1f, 0x77, 0xb4]) / 255.0,
        "ne_4_5": np.array([0xff, 0x7f, 0x0e]) / 255.0,
        "ne_5_6": np.array([0x2c, 0xa0, 0x2c]) / 255.0,
    }
    x0, y0, x1, y1 = frame
    sub = img_rgb[int(y0)+3:int(y1)-2, int(x0)+3:int(x1)-2, :].astype(float) / 255.0
    # Exclude legend box in upper-right corner (fraction x>0.60, y<0.23)
    H, W, _ = sub.shape
    leg_mask = np.zeros((H, W), dtype=bool)
    leg_mask[:int(0.24*H), int(0.60*W):] = True

    pts = []
    # Learn single marker area from isolated circles across all colors first
    raw_areas = []
    for cname, cref in colors.items():
        dist = np.linalg.norm(sub - cref[None, None, :], axis=2)
        dark = sub.mean(axis=2) < 0.25
        near_black = ndimage.binary_dilation(dark, iterations=10)
        yy, xx = np.ogrid[-4:5, -4:5]
        disk = (xx*xx + yy*yy) <= 16
        mask_sep = ndimage.binary_opening((dist < 0.14) & (~leg_mask) & near_black, structure=disk)
        lbl, n = ndimage.label(mask_sep)
        for k in range(1, n + 1):
            ys, xs = np.where(lbl == k)
            if len(xs) < 120: continue
            bw, bh = xs.max()-xs.min()+1, ys.max()-ys.min()+1
            if max(bw, bh)/max(1, min(bw, bh)) < 1.25 and 0.65 < len(xs)/(bw*bh) < 0.90:
                raw_areas.append(len(xs))
    a_single = float(np.median(raw_areas)) if raw_areas else 600.0
    r_single = np.sqrt(a_single / np.pi)
    print(f"    [fig10 marker scale] n_iso={len(raw_areas)}, a_single={a_single:.0f} px, r={r_single:.1f} px")
    for cname, cref in colors.items():
        dist = np.linalg.norm(sub - cref[None, None, :], axis=2)
        dark = sub.mean(axis=2) < 0.25
        near_black = ndimage.binary_dilation(dark, iterations=10)
        yy, xx = np.ogrid[-4:5, -4:5]
        disk = (xx*xx + yy*yy) <= 16
        mask_sep = ndimage.binary_opening((dist < 0.14) & (~leg_mask) & near_black, structure=disk)
        lbl, n = ndimage.label(mask_sep)
        for k in range(1, n + 1):
            ys, xs = np.where(lbl == k)
            area = len(xs)
            if area < 120: continue
            if area <= 1.38 * a_single:
                cy = ys.mean() + int(y0) + 3
                cx = xs.mean() + int(x0) + 3
                pts.append((cx, cy, float(np.polyval(px_coef, cx)), float(np.polyval(py_coef, cy)), cname, area, "single"))
            else:
                mask_k = (lbl == k)
                ys0, ys1 = ys.min(), ys.max()
                xs0, xs1 = xs.min(), xs.max()
                patch = mask_k[max(0,ys0-2):ys1+3, max(0,xs0-2):xs1+3]
                dt = ndimage.distance_transform_edt(patch)
                fsize = max(5, int(round(1.1 * r_single)))
                loc_max = (dt == ndimage.maximum_filter(dt, size=fsize)) & (dt >= 0.45 * r_single)
                py_l, px_l = np.where(loc_max)
                centers = []
                order = np.argsort(-dt[py_l, px_l])
                for oi in order:
                    gy, gx = py_l[oi] + max(0,ys0-2), px_l[oi] + max(0,xs0-2)
                    if all(np.hypot(gx - c0[0], gy - c0[1]) > 0.70 * r_single for c0 in centers):
                        centers.append((gx, gy))
                if len(centers) <= 1 and area > 1.55 * a_single:
                    n_est = max(2, int(round(area / a_single)))
                    from sklearn.cluster import KMeans
                    km = KMeans(n_clusters=n_est, random_state=0, n_init=10).fit(np.column_stack([xs, ys]))
                    centers = [(float(c0[0]), float(c0[1])) for c0 in km.cluster_centers_]
                    tag = f"km{n_est}"
                else:
                    tag = f"dt{len(centers)}"
                for gx, gy in centers:
                    cx = gx + int(x0) + 3
                    cy = gy + int(y0) + 3
                    pts.append((cx, cy, float(np.polyval(px_coef, cx)), float(np.polyval(py_coef, cy)), cname, area, tag))
    return pts


def extract_vanovac():
    dv = pymupdf.open(VANOVAC_PDF)

    def render_rgb(pg_idx, rect, dpi=400):
        pix = dv[pg_idx].get_pixmap(clip=pymupdf.Rect(*rect), dpi=dpi)
        arr = np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width, pix.n)
        return arr[:, :, :3].copy()

    # Check exact crops at 400 DPI
    specs = [
        ("fig3",  4, (165, 480, 425, 710), [0.0, 0.1, 0.2], [-0.56, -0.48, -0.40, -0.32], [3,4,5,6,7,8,9], "delta_bot", "delta_top", "P_MW"),
        ("fig9",  8, (50, 64, 285, 225),   [-0.5, -0.4, -0.3], [0.45, 0.60, 0.75, 0.90], [3,4,5,6,7,8,9], "delta_top", "H98", "P_MW"),
        ("fig11", 8, (305, 64, 540, 225),  [-0.5, -0.4, -0.3], [0, 20, 40, 60], [2,4,6,8], "delta_top", "Wfi_Wmhd_pct", "P_MW"),
    ]
    dfs = {}
    fig_ov, axes_ov = plt.subplots(2, 2, figsize=(12, 10))
    for (name, pg_idx, rect, xticks, yticks, cbticks, xname, yname, cname), ax in zip(specs, axes_ov.flat[:3]):
        img = render_rgb(pg_idx, rect, dpi=400)
        frame = find_plot_frame_rgb(img)
        px_coef, xpos = calibrate_axis_ticks_from_frame(img, frame, True, xticks)
        py_coef, ypos = calibrate_axis_ticks_from_frame(img, frame, False, yticks)
        # Fallback to exact frame endpoints if tick mismatch
        if px_coef is None or py_coef is None:
            print(f"  [FALLBACK CHECK {name}] xpos={xpos}, ypos={ypos}, frame={frame}")
            # Recompute using known linear spacing from first/last detected major ticks
            raise RuntimeError(f"Tick calibration failed for {name}")
        # Get colorbar box & range
        lut_rgb0, _, cb_frame = build_colorbar_lut(img, frame, 0.0, 1.0)
        vmin, vmax = calibrate_colorbar_range(img, cb_frame, cbticks)
        lut_rgb, lut_vals, _ = build_colorbar_lut(img, frame, vmin, vmax)
        pts = detect_colored_markers(img, frame, lut_rgb, lut_vals, px_coef, py_coef,
                                     min_area=120, dist_tol=0.16)
        df = pd.DataFrame(pts, columns=["px", "py", xname, yname, cname, "rgb_dist", "area", "kind"])
        df = df.sort_values([xname, yname]).reset_index(drop=True)
        # Estimate digitization uncertainty (±1.5 px in data units, plus ±0.25 MW from viridis quantization)
        df[f"{xname}_err"] = abs(px_coef[0]) * 1.5
        df[f"{yname}_err"] = abs(py_coef[0]) * 1.5
        df[f"{cname}_err"] = 0.25
        dfs[name] = df
        df.to_csv(os.path.join(OUT_DATA, f"vanovac_aug_{name}.csv"), index=False)
        print(f"[Vanovac {name}] detected {len(df)} markers (splits={(df['kind']!='single').sum()}, max rgb_dist={df['rgb_dist'].max():.3f})")
        # Overlay
        ax.imshow(img)
        ax.plot([frame[0], frame[2], frame[2], frame[0], frame[0]],
                [frame[1], frame[1], frame[3], frame[3], frame[1]], "c-", lw=0.8)
        ax.scatter(df["px"], df["py"], s=28, facecolors="none", edgecolors="red", linewidths=0.9)
        for _, r in df.iterrows():
            if r["kind"] != "single":
                ax.scatter(r["px"], r["py"], s=40, facecolors="none", edgecolors="lime", linewidths=1.0)
        ax.set_title(f"{name}: {len(df)} pts (red=single, green=split)")
        ax.axis("off")

    # Fig 10: tau_E vs P_net in 3 density bins (calibrate from bottom & left ticks to avoid legend overlap)
    img10 = render_rgb(8, (50, 268, 285, 438), dpi=400)
    frame10 = find_plot_frame_rgb(img10)
    def cal_single_side(img_rgb, frame, is_x, tick_values):
        x0, y0, x1, y1 = frame
        dark = img_rgb.mean(axis=2) < 105
        for d_lo, d_hi in [(15, 22), (18, 26), (22, 29), (26, 34), (30, 38)]:
            if is_x:
                s = dark[int(y1)-d_hi:int(y1)-d_lo, int(x0)+6:int(x1)-6].mean(axis=0)
                lbl, n = ndimage.label(s > 0.55)
                pos = sorted([float(np.mean(np.where(lbl == k)[0]) + int(x0) + 6) for k in range(1, n + 1)])
            else:
                s = dark[int(y0)+6:int(y1)-6, int(x0)+d_lo:int(x0)+d_hi].mean(axis=1)
                lbl, n = ndimage.label(s > 0.55)
                pos = sorted([float(np.mean(np.where(lbl == k)[0]) + int(y0) + 6) for k in range(1, n + 1)], reverse=True)
            if len(pos) == len(tick_values):
                coef = np.polyfit(pos, tick_values, 1)
                print(f"  [Fig10 cal is_x={is_x} d={d_lo}:{d_hi}] {len(pos)} ticks, max_resid={np.max(np.abs(np.polyval(coef,pos)-tick_values)):.2e}")
                return coef
        # Print fallback with all ticks found at d=18:24
        if is_x:
            s = dark[int(y1)-24:int(y1)-18, int(x0)+6:int(x1)-6].mean(axis=0)
            lbl, n = ndimage.label(s > 0.55)
            pos = sorted([float(np.mean(np.where(lbl == k)[0]) + int(x0) + 6) for k in range(1, n + 1)])
        else:
            s = dark[int(y0)+6:int(y1)-6, int(x0)+18:int(x0)+24].mean(axis=1)
            lbl, n = ndimage.label(s > 0.55)
            pos = sorted([float(np.mean(np.where(lbl == k)[0]) + int(y0) + 6) for k in range(1, n + 1)], reverse=True)
        raise RuntimeError(f"Fig10 single-side cal failed is_x={is_x}: found {len(pos)} pos={np.round(pos,1)}")
    px10 = cal_single_side(img10, frame10, True, [2, 4, 6, 8])
    py10 = cal_single_side(img10, frame10, False, [0.025, 0.050, 0.075, 0.100, 0.125, 0.150, 0.175])
    pts10 = detect_fig10_markers(img10, frame10, px10, py10)
    df10 = pd.DataFrame(pts10, columns=["px", "py", "P_net_MW", "tau_E_s", "ne_bin", "area", "kind"])
    ne_map = {"ne_3_4": 3.5, "ne_4_5": 4.5, "ne_5_6": 5.5}
    df10["ne_mid_1e19"] = df10["ne_bin"].map(ne_map)
    df10["P_net_err"] = abs(px10[0]) * 1.5
    df10["tau_E_err"] = abs(py10[0]) * 1.5
    df10 = df10.sort_values(["ne_bin", "P_net_MW"]).reset_index(drop=True)
    df10.to_csv(os.path.join(OUT_DATA, "vanovac_aug_fig10.csv"), index=False)
    print(f"[Vanovac fig10] detected {len(df10)} markers: {df10['ne_bin'].value_counts().to_dict()}")
    # Validate digitized power-law exponents against Vanovac's printed values (0.77, 0.95, 0.88)!
    for nb, ref_a in [("ne_3_4", 0.77), ("ne_4_5", 0.95), ("ne_5_6", 0.88)]:
        g = df10[df10["ne_bin"] == nb]
        if len(g) >= 3:
            slope, intercept = np.polyfit(np.log(g["P_net_MW"]), np.log(g["tau_E_s"]), 1)
            print(f"  {nb} (n={len(g):2d}): fitted alpha={-slope:.3f} vs paper={ref_a:.2f} (diff={-slope-ref_a:+.3f})")
    ax = axes_ov.flat[3]
    ax.imshow(img10)
    ax.plot([frame10[0], frame10[2], frame10[2], frame10[0], frame10[0]],
            [frame10[1], frame10[1], frame10[3], frame10[3], frame10[1]], "c-", lw=0.8)
    cmap_b = {"ne_3_4": "cyan", "ne_4_5": "yellow", "ne_5_6": "magenta"}
    for nb, g in df10.groupby("ne_bin"):
        ax.scatter(g["px"], g["py"], s=32, facecolors="none", edgecolors=cmap_b[nb], linewidths=1.1, label=nb)
    ax.legend(fontsize=7, loc="lower left")
    ax.set_title(f"fig10: {len(df10)} pts")
    ax.axis("off")

    plt.tight_layout()
    plt.savefig(os.path.join(TMP_DIR, "vanovac_digitization_verify.png"), dpi=160)
    plt.close()

    # Cross-match Fig. 9 (delta_top, H98, P_MW) with Fig. 3 (delta_bot, delta_top, P_MW) & Fig. 11 (delta_top, Wfi, P_MW)
    f3, f9, f11 = dfs["fig3"], dfs["fig9"], dfs["fig11"]
    # Hungarian matching on normalized (delta_top / 0.008, P_MW / 0.50)
    def match_pair(ref, other, col_add, max_cost=2.5):
        C = np.hypot((ref["delta_top"].values[:, None] - other["delta_top"].values[None, :]) / 0.008,
                     (ref["P_MW"].values[:, None] - other["P_MW"].values[None, :]) / 0.50)
        ri, ci = linear_sum_assignment(C)
        out = ref.copy()
        out[col_add] = np.nan
        out[f"{col_add}_match_cost"] = np.nan
        out[f"{col_add}_ddelta"] = np.nan
        out[f"{col_add}_dP"] = np.nan
        for r, c in zip(ri, ci):
            if C[r, c] <= max_cost:
                out.loc[r, col_add] = other.loc[c, col_add]
                out.loc[r, f"{col_add}_match_cost"] = C[r, c]
                out.loc[r, f"{col_add}_ddelta"] = other.loc[c, "delta_top"] - ref.loc[r, "delta_top"]
                out.loc[r, f"{col_add}_dP"] = other.loc[c, "P_MW"] - ref.loc[r, "P_MW"]
        return out

    matched = match_pair(f9[["delta_top", "H98", "P_MW", "delta_top_err", "H98_err", "P_MW_err"]], f3, "delta_bot", max_cost=2.5)
    matched = match_pair(matched, f11, "Wfi_Wmhd_pct", max_cost=2.5)
    matched.to_csv(os.path.join(OUT_DATA, "vanovac_aug_matched.csv"), index=False)
    n_db = matched["delta_bot"].notna().sum()
    n_wf = matched["Wfi_Wmhd_pct"].notna().sum()
    print(f"[Vanovac cross-match] fig9={len(f9)}, matched delta_bot={n_db} (med|dd|={matched['delta_bot_ddelta'].abs().median():.4f}, "
          f"med|dP|={matched['delta_bot_dP'].abs().median():.2f} MW), matched Wfi={n_wf}")


if __name__ == "__main__":
    os.makedirs(OUT_DATA, exist_ok=True)
    os.makedirs(TMP_DIR, exist_ok=True)
    extract_diiid()
    extract_balestri()
    extract_vanovac()
