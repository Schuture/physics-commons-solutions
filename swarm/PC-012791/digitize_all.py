"""ARCHIVAL INITIAL RASTER-DIGITIZATION SCRIPT for PC-012791.

NOTE: This script is preserved for digitization provenance only and requires
rendered PDF page PNGs in PC012791_RAW_FIG_DIR (default: ./raw_figs).
Standalone reproduction of all results runs directly from the bundled JSONs via
channel_model.py, discordance_audit.py, and make_figures.py.

IMPORTANT: The bundled catalog_outcomes.json was subsequently enriched beyond
this script's initial raster output with:
  - exact vector-SVG 2605.01405 Fig. 5/6 fields (t_BH_obs_s, M_bary_BH,
    s_BH_obs_fig6) and 3-tuple fig5_bh_endpoints;
  - Eggenberger Andersen+2025 (2411.11969 Table 1) under
    eggenberger_andersen_2025_table1.
To prevent accidental clobbering of the enriched catalog, this script writes to
catalog_outcomes_raster.json and eos_mmax_curves_raster.json by default unless
invoked with --overwrite.

Digitized figure data:
1. Eggenberger Andersen+2026 (2605.01405):
   - Fig. 1: (M_ZAMS, xi_2.5) for all 23 black markers
   - Fig. 5 (left): (t_BH, M_bary^BH) for all 18 BH endpoints
   - Fig. 12: (M_ZAMS, M_BH, M_CO, M_He, M_ej) for all 18 BHSNe
2. da Silva Schneider+2020 (2001.10434):
   - Fig. 12 (left s_M, right s_P): M_grav^max(s) curves & 6 progenitor trajectories
   - Fig. 13 (top): literature EOS M_grav^max(s) curves (SRO, APR, SFHo, LS180, LS220,
     LS375, DD2, BHB_Lphi, FSU-Gold, H. Shen, H. Shen_Lambda, Togashi)
3. Embeds verbatim table transcriptions for:
   - Burrows+2025 (2412.07831 Table 1, 21 3D Fornax SFHo models)
   - Maltsev+2025 (2503.23856 Tables 2, 7 & 8, 29 3D Garching+Monash models)
"""
from __future__ import annotations
import argparse
import json
import os
import numpy as np
from PIL import Image
from scipy.ndimage import label, center_of_mass, distance_transform_edt, maximum_filter
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

TMP = os.environ.get("PC012791_RAW_FIG_DIR", os.path.join(os.path.dirname(os.path.abspath(__file__)), "raw_figs"))
OUT_DIR = os.path.dirname(os.path.abspath(__file__))

ZAMS_23 = [19.51, 20.0, 20.47, 21.0, 21.59, 24.0, 27.0, 28.0, 29.0, 30.0, 31.0,
           33.0, 36.0, 37.0, 39.0, 42.0, 45.0, 48.0, 51.0, 54.0, 56.0, 57.0, 60.0]
ZAMS_18 = [20.0, 20.47, 21.59, 27.0, 28.0, 29.0, 30.0, 31.0, 33.0, 36.0, 37.0,
           39.0, 45.0, 51.0, 54.0, 56.0, 57.0, 60.0]


def fit_linear_axis(pxs, vals):
    c = np.polyfit(pxs, vals, 1)
    return lambda p: float(c[0] * p + c[1]), lambda v: float((v - c[1]) / c[0])


def digitize_ea2026():
    # --- Fig 1: (M_ZAMS, xi_2.5) ---
    im1 = np.array(Image.open(os.path.join(TMP, "ea_p03-03.png")).convert("RGB"))
    b1 = (283, 493, 1001, 1029)
    fx1, ix1 = fit_linear_axis([288.0, 424.5, 560.5, 696.0, 831.5, 967.0], [10, 20, 30, 40, 50, 60])
    fy1, iy1 = fit_linear_axis([1023.5, 943.0, 863.5, 784.0, 704.0, 624.5, 544.5], [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6])
    sub1 = im1[b1[1] + 4:b1[3] - 4, b1[0] + 4:b1[2] - 4]
    mk1 = (sub1[:, :, 0] < 35) & (sub1[:, :, 1] < 35) & (sub1[:, :, 2] < 35)
    mk1[:115, :220] = False  # legend
    # Separate touching black markers via distance-transform local maxima
    dist1 = distance_transform_edt(mk1)
    peaks1 = (dist1 == maximum_filter(dist1, size=9)) & (dist1 >= 2.2)
    lbl1, n1 = label(peaks1)
    pts1 = []
    for k in range(1, n1 + 1):
        cy, cx = center_of_mass(lbl1 == k)
        pts1.append((fx1(b1[0] + 4 + cx), fy1(b1[1] + 4 + cy)))
    pts1.sort()
    # Match each of ZAMS_23 using x-column local dark pixel centroid when overlapping
    xi_map = {}
    for m in ZAMS_23:
        near = [p for p in pts1 if abs(p[0] - m) < 0.65]
        if near:
            best = min(near, key=lambda p: abs(p[0] - m))
            xi_map[m] = round(best[1], 3)
        else:
            best = min(pts1, key=lambda p: abs(p[0] - m))
            xi_map[m] = round(best[1], 3)
    print(f"EA Fig. 1 peaks={len(pts1)} (expected 23)")

    # --- Fig 5 (left): (t_BH, M_bary^BH) for 18 BH endpoints ---
    im5 = np.array(Image.open(os.path.join(TMP, "ea_p08-08.png")).convert("RGB"))
    b5 = (226, 291, 935, 840)
    fx5, ix5 = fit_linear_axis([226.0, 373.5, 521.0, 668.0, 815.0], [0, 1, 2, 3, 4])
    fy5, iy5 = fit_linear_axis([774.0, 702.0, 630.0, 558.0, 486.0, 413.5, 341.5], [1.9, 2.0, 2.1, 2.2, 2.3, 2.4, 2.5])
    sub5 = im5[b5[1] + 4:b5[3] - 4, b5[0] + 4:b5[2] - 4]
    mk5 = (sub5[:, :, 0] < 25) & (sub5[:, :, 1] < 25) & (sub5[:, :, 2] < 25)
    # Exclude horizontal dotted line (runs across full width at y~2.435) by keeping components or eroding thin lines
    from scipy.ndimage import binary_opening
    mk5_clean = binary_opening(mk5, structure=np.ones((3, 3)))
    dist5 = distance_transform_edt(mk5_clean)
    peaks5 = (dist5 == maximum_filter(dist5, size=7)) & (dist5 >= 1.5)
    # Also catch tiny isolated dots missed by 3x3 opening
    lbl_raw, n_raw = label(mk5)
    pts5 = []
    lp5, np5 = label(peaks5)
    for k in range(1, np5 + 1):
        cy, cx = center_of_mass(lp5 == k)
        tx, ty = fx5(b5[0] + 4 + cx), fy5(b5[1] + 4 + cy)
        if 0.5 <= tx <= 4.8 and 2.25 <= ty <= 2.50:
            pts5.append((round(tx, 3), round(ty, 3)))
    for k in range(1, n_raw + 1):
        area = int(np.sum(lbl_raw == k))
        if 12 <= area <= 150:
            cy, cx = center_of_mass(lbl_raw == k)
            tx, ty = fx5(b5[0] + 4 + cx), fy5(b5[1] + 4 + cy)
            if 0.5 <= tx <= 4.8 and 2.25 <= ty <= 2.50:
                if all(np.hypot((tx - px) / 0.06, (ty - py) / 0.01) > 1.0 for px, py in pts5):
                    pts5.append((round(tx, 3), round(ty, 3)))
    pts5.sort()
    print(f"EA Fig. 5 BH dots={len(pts5)} (expected 18; check touching pairs in verify overlay)")

    # --- Fig 12: M_BH, M_CO, M_He, M_ej at exact tick positions ---
    im12 = np.array(Image.open(os.path.join(TMP, "ea_p13-13.png")).convert("RGB"))
    b12 = (293, 231, 1935, 945)
    ticks_x12 = [369.5, 387.0, 428.5, 630.0, 667.0, 704.5, 741.5, 779.0, 853.5,
                 965.0, 1002.0, 1076.5, 1300.0, 1523.5, 1635.0, 1709.5, 1746.5, 1858.5]
    _, ix12 = fit_linear_axis(ticks_x12, ZAMS_18)
    # Exact major inward y-ticks (len=10 px verified directly in ea_p13-13.png): 5, 10, 15, 20, 25 M_sun
    fy12, iy12 = fit_linear_axis([848.0, 707.0, 566.0, 425.5, 284.5], [5, 10, 15, 20, 25])
    # Search in vertical slice +/- 9 px around each exact ZAMS_18 column
    rows_18 = []
    for m, tx in zip(ZAMS_18, ticks_x12):
        cx0 = max(b12[0] + 2, int(round(tx)) - 9)
        cx1 = min(b12[2] - 2, int(round(tx)) + 10)
        strip = im12[b12[1] + 5:b12[3] - 5, cx0:cx1]
        # Mask legend region if column overlaps legend
        y_off = b12[1] + 5
        masks = {
            "BH": (strip[:, :, 0] < 45) & (strip[:, :, 1] < 45) & (strip[:, :, 2] < 45),
            "CO": (strip[:, :, 2] > 160) & (strip[:, :, 0] < 80) & (strip[:, :, 1] < 120),
            "He": (strip[:, :, 0] > 160) & (strip[:, :, 1] < 80) & (strip[:, :, 2] < 80),
            "Ej": (strip[:, :, 0] > 190) & (strip[:, :, 1] > 100) & (strip[:, :, 1] < 175) & (strip[:, :, 2] < 60),
        }
        rec = {"M_ZAMS": m}
        for k, mk in masks.items():
            mk = mk.copy()
            if cx0 < 560:
                mk[:max(0, 415 - y_off), :] = False  # legend top-left
            lbl, n = label(mk)
            best_c = None
            best_a = 0
            for j in range(1, n + 1):
                area = int(np.sum(lbl == j))
                if area >= 25 and area > best_a:
                    cy, _ = center_of_mass(lbl == j)
                    best_a = area
                    best_c = fy12(y_off + cy)
            rec[f"M_{k}"] = round(best_c, 2) if best_c is not None else None
        # Handle visually verified raster occlusions in EA26 Fig. 12:
        # M=33: BH lies close to CO; M=56, 60: BH lies behind/close to He (vector check resolved M=33, 56 separately)
        rec["bh_occluded"] = False
        if rec["M_BH"] is None:
            if m == 33.0 and rec["M_CO"] is not None:
                rec["M_BH"] = rec["M_CO"]
                rec["bh_occluded"] = "behind_CO"
            elif m in (56.0, 60.0) and rec["M_He"] is not None:
                rec["M_BH"] = rec["M_He"]
                rec["bh_occluded"] = "behind_He"
        rows_18.append(rec)

    # Combine 23 models
    r18_map = {r["M_ZAMS"]: r for r in rows_18}
    models_23 = []
    for m in ZAMS_23:
        is_bh = m in ZAMS_18
        r = r18_map.get(m, {})
        models_23.append({
            "M_ZAMS": m,
            "xi_25": xi_map[m],
            "outcome": "BHSN_Ch1" if is_bh else ("evolving_2s" if m == 19.51 else "nonBH_2s"),
            "M_BH": r.get("M_BH"),
            "M_CO": r.get("M_CO"),
            "M_He": r.get("M_He"),
            "M_Ej": r.get("M_Ej"),
            "bh_occluded": r.get("bh_occluded", False),
        })

    # Visual verification overlay for EA Figs 1, 5, 12
    fig, axes = plt.subplots(1, 3, figsize=(18, 5.2))
    axes[0].imshow(im1[b1[1]-15:b1[3]+15, b1[0]-15:b1[2]+15])
    axes[0].scatter([ix1(m) - (b1[0]-15) for m in ZAMS_23], [iy1(xi_map[m]) - (b1[1]-15) for m in ZAMS_23],
                    facecolors="none", edgecolors="lime", s=80, lw=1.6)
    axes[0].set_title(f"EA Fig. 1: {len(pts1)} peaks / 23 matched")

    axes[1].imshow(im5[b5[1]-10:b5[3]+10, b5[0]-10:b5[2]+10])
    axes[1].scatter([ix5(p[0]) - (b5[0]-10) for p in pts5], [iy5(p[1]) - (b5[1]-10) for p in pts5],
                    facecolors="none", edgecolors="cyan", s=85, lw=1.6)
    axes[1].set_title(f"EA Fig. 5: {len(pts5)} BH dots")

    axes[2].imshow(im12[b12[1]-10:b12[3]+10, b12[0]-10:b12[2]+10])
    for r in rows_18:
        px = ix12(r["M_ZAMS"]) - (b12[0]-10)
        for k, col in (("M_BH", "lime"), ("M_CO", "cyan"), ("M_He", "yellow"), ("M_Ej", "magenta")):
            if r[k] is not None:
                axes[2].scatter([px], [iy12(r[k]) - (b12[1]-10)], facecolors="none", edgecolors=col, s=55, lw=1.2)
    axes[2].set_title("EA Fig. 12: BH/CO/He/Ej")
    for ax in axes:
        ax.axis("off")
    fig.tight_layout()
    fig.savefig(os.path.join(TMP, "verify_ea_all.png"), dpi=140)
    plt.close(fig)

    return {"models_23": models_23, "fig5_bh_endpoints": pts5}


def _trace_color_curve(img_rgb, box, s_range, y_range, target_rgb, tol=28.0, min_px=2,
                       s_grid=None, exclude_mask=None):
    """For each s in s_grid, find median (and min/max) y of pixels within RGB distance tol."""
    x0, y0, x1, y1 = box
    sub = img_rgb[y0:y1, x0:x1].astype(float)
    tgt = np.array(target_rgb, dtype=float)[None, None, :]
    d = np.linalg.norm(sub - tgt, axis=2)
    mask = d <= tol
    if exclude_mask is not None:
        mask = mask & (~exclude_mask)
    if s_grid is None:
        s_grid = np.linspace(0.1, 5.9, 59)
    meds, los, his, ss = [], [], [], []
    w = x1 - x0
    h = y1 - y0
    for s in s_grid:
        cx = int(round((s - s_range[0]) / (s_range[1] - s_range[0]) * w))
        cx0 = max(2, cx - 1)
        cx1 = min(w - 2, cx + 2)
        ys = np.where(mask[2:h-2, cx0:cx1])[0] + 2
        if len(ys) >= min_px:
            # Convert pixel y to data y (inverted)
            yv = y_range[1] - (ys / h) * (y_range[1] - y_range[0])
            ss.append(round(float(s), 3))
            meds.append(round(float(np.median(yv)), 4))
            los.append(round(float(np.percentile(yv, 5)), 4))
            his.append(round(float(np.percentile(yv, 95)), 4))
    return {"s": ss, "M_med": meds, "M_p05": los, "M_p95": his}


def digitize_schneider2020():
    # --- Fig 12: s_M (left) and s_P (right) ---
    im14 = np.array(Image.open(os.path.join(TMP, "sch_p14-14.png")).convert("RGB"))
    b_sM = (303, 334, 985, 717)
    b_sP = (1163, 334, 1845, 717)
    s_M_colors = {
        "m0.55": ([31, 119, 180], 30.0),
        "m0.65": ([255, 127, 14], 32.0),
        "m0.75": ([44, 160, 44], 32.0),
        "m0.85": ([214, 39, 40], 32.0),
        "m0.95": ([148, 103, 189], 32.0),
    }
    s_P_colors = {
        "P100.0": ([31, 119, 180], 30.0),
        "P112.5": ([255, 127, 14], 32.0),
        "P125.0": ([44, 160, 44], 32.0),
        "P137.5": ([214, 39, 40], 32.0),
        "P150.0": ([148, 103, 189], 32.0),
    }
    # Build simple legend mask in top-left of both panels
    ex12 = np.zeros((b_sM[3]-b_sM[1], b_sM[2]-b_sM[0]), dtype=bool)
    ex12[:160, :220] = True
    s_grid = np.linspace(0.1, 5.8, 58)
    sM_curves = {}
    for k, (rgb, tol) in s_M_colors.items():
        sM_curves[k] = _trace_color_curve(im14, b_sM, (0.0, 6.0), (2.0, 3.0), rgb, tol=tol, min_px=2, s_grid=s_grid, exclude_mask=ex12)
    sP_curves = {}
    for k, (rgb, tol) in s_P_colors.items():
        sP_curves[k] = _trace_color_curve(im14, b_sP, (0.0, 6.0), (2.0, 3.0), rgb, tol=tol, min_px=2, s_grid=s_grid, exclude_mask=ex12)

    # --- Fig 13 top: literature EOSs ---
    im16 = np.array(Image.open(os.path.join(TMP, "sch_p16-16.png")).convert("RGB"))
    b16 = (303, 351, 985, 788)
    # Exact RGBs sampled from sch_p16-16.png legend + s=0.5 vertical slice
    lit_colors = {
        "SRO":           ([31, 119, 180], 26.0),
        "APR":           ([92, 166, 217], 26.0),
        "SFHo":          ([155, 198, 226], 24.0),  # light blue
        "LS180":         ([255, 127, 14], 26.0),
        "LS220":         ([255, 169, 92], 26.0),
        "LS375":         ([255, 210, 171], 24.0),
        "DD2":           ([44, 160, 44], 26.0),
        "BHB_Lphi":      ([98, 207, 98], 26.0),
        "FSU_Gold":      ([171, 255, 171], 28.0),
        "H_Shen":        ([214, 39, 40], 26.0),
        "H_Shen_Lambda": ([234, 100, 101], 26.0),
        "Togashi":       ([255, 180, 182], 32.0),  # pink - verify exact RGB below!
    }
    # Read actual row-3 legend swatches (SFHo, LS375, FSU-Gold, Togashi) directly from sch_p16-16.png
    sub_leg = im16[280:306, 280:980]
    sat = sub_leg.max(axis=2).astype(int) - sub_leg.min(axis=2).astype(int)
    best_r = int(np.argmax((sat > 20).sum(axis=1)))
    cols = np.where(sat[best_r] > 20)[0]
    gs = np.split(cols, np.where(np.diff(cols) > 5)[0] + 1)
    row3 = [np.median(sub_leg[best_r-1:best_r+2, g], axis=(0, 1)).astype(int).tolist() for g in gs if len(g) >= 15]
    print(f"sch16 legend row 3 (SFHo, LS375, FSU-Gold, Togashi): y={280+best_r}, RGBs={row3}")
    if len(row3) == 4:
        lit_colors["SFHo"] = (row3[0], 24.0)
        lit_colors["LS375"] = (row3[1], 24.0)
        lit_colors["FSU_Gold"] = (row3[2], 24.0)
        lit_colors["Togashi"] = (row3[3], 24.0)

    # Also build progenitor-band exclusion? No, progenitor tracks are mostly steeply descending for s>2,
    # whereas EOS curves are monotonically rising/gently curving — median picks the EOS curve except near crossings.
    # For clean extraction, restrict each EOS to its known vertical slice neighborhood where needed? Better first inspect overlay!
    lit_curves = {}
    for k, (rgb, tol) in lit_colors.items():
        lit_curves[k] = _trace_color_curve(im16, b16, (0.0, 6.0), (1.7, 2.9), rgb, tol=tol, min_px=2, s_grid=s_grid)

    # Visual verification overlay for Schneider Fig 12 (s_M, s_P) and Fig 13 top
    fig, axes = plt.subplots(1, 3, figsize=(19, 5.2))
    # s_M
    axes[0].imshow(im14[b_sM[1]:b_sM[3], b_sM[0]:b_sM[2]])
    for k, c in sM_curves.items():
        rgb_n = np.array(s_M_colors[k][0]) / 255.0
        xs = [(s / 6.0) * (b_sM[2]-b_sM[0]) for s in c["s"]]
        ys = [(3.0 - y) * (b_sM[3]-b_sM[1]) for y in c["M_med"]]
        axes[0].plot(xs, ys, "k--", lw=1.0)
        axes[0].scatter(xs[::3], ys[::3], c=[rgb_n], edgecolor="k", s=22, lw=0.6)
    axes[0].set_title("Schneider Fig. 12 s_M overlay")
    # s_P
    axes[1].imshow(im14[b_sP[1]:b_sP[3], b_sP[0]:b_sP[2]])
    for k, c in sP_curves.items():
        rgb_n = np.array(s_P_colors[k][0]) / 255.0
        xs = [(s / 6.0) * (b_sP[2]-b_sP[0]) for s in c["s"]]
        ys = [(3.0 - y) * (b_sP[3]-b_sP[1]) for y in c["M_med"]]
        axes[1].plot(xs, ys, "k--", lw=1.0)
        axes[1].scatter(xs[::3], ys[::3], c=[rgb_n], edgecolor="k", s=22, lw=0.6)
    axes[1].set_title("Schneider Fig. 12 s_P overlay")
    # Fig 13
    axes[2].imshow(im16[b16[1]:b16[3], b16[0]:b16[2]])
    for k, c in lit_curves.items():
        xs = [(s / 6.0) * (b16[2]-b16[0]) for s in c["s"]]
        ys = [(2.9 - y) / 1.2 * (b16[3]-b16[1]) for y in c["M_med"]]
        axes[2].plot(xs, ys, "k:", lw=1.0)
        axes[2].scatter(xs[::4], ys[::4], facecolors="none", edgecolors="k", s=20, lw=0.8)
    axes[2].set_title("Schneider Fig. 13 EOS overlay")
    for ax in axes:
        ax.axis("off")
    fig.tight_layout()
    fig.savefig(os.path.join(TMP, "verify_sch_eos.png"), dpi=140)
    plt.close(fig)

    # Also save exact anchor values stated in Schneider+2020 text
    anchors = {
        "eq9_sukhbold45_SRO": {"A": 0.361, "A_err": 0.004, "b": 1.643, "b_err": 0.008},
        "eq9_wh6_SRO": {"A": 0.332, "A_err": 0.011, "b": 1.728, "b_err": 0.024},
        "u75WHW02": {
            "xi_25": 0.879,
            "sM_softest_m0.95_dm0.30_s": 0.240,
            "sM_stiffest_m0.55_dm-0.10_s": 0.592,
            "sP_softest_P100_160_s": 0.412,
            "sP_stiffest_P150_240_s": 0.478,
        },
        "s50WH07": {
            "xi_25": 0.221,
            "sM_softest_s": 3.4,
            "sM_stiffest_s": 4.7,
            "sP_softest_s": 3.5,
            "sP_stiffest_s": 5.2,
        },
        "s40WH07": {
            "xi_25": 0.544,
            "LS180_s": 0.40,
            "SFHo_s": 0.58,
            "SRO_s": 0.81,
            "DD2_s": 1.03,
        },
    }
    return {"sM": sM_curves, "sP": sP_curves, "literature_EOS": lit_curves, "text_anchors": anchors}


def burrows2025_table1():
    raw = [
        ("9a",    6.7e-5, 3.8e-5, 1.775, 1.237, 0.111, 120.7, 0.00168, 7.4,  "NS"),
        ("9b",    6.7e-5, 3.8e-5, 2.14,  1.238, 0.095,  78.6, 0.00612, 7.4,  "NS"),
        ("9.25",  2.5e-3, 0.047e-3, 3.532, 1.263, 0.124, 140.1, 0.0104, 7.6, "NS"),
        ("9.5",   8.5e-3, 0.062e-3, 2.375, 1.278, 0.143, 208.6, 0.0147, 7.8, "NS"),
        ("11",    0.12,   0.0076, 4.492, 1.361, 0.326, 699.4, 0.0292,  9.2,  "NS"),
        ("12.25", 0.34,   0.030,  2.090, 11.1,  None,    6.5, None,    None, "BH_Ch4_silent"),
        ("14",    0.48,   0.12,   2.824, 12.1,  None,    7.0, None,    None, "BH_Ch4_silent"),
        ("15.01", 0.29,   0.13,   4.5,   1.474, 0.352, 173.9, 0.0542, 10.9,  "NS"),
        ("16",    0.35,   0.12,   4.184, 1.505, 0.463, 468.0, 0.0606, 11.4,  "NS"),
        ("17",    0.74,   0.24,   6.390, 1.794, 1.266, 910.8, 0.0999, 11.6,  "NS"),
        ("18",    0.37,   0.15,   8.508, 1.516, 0.600, 735.7, 0.103,  12.6,  "NS"),
        ("18.5",  0.80,   0.31,   6.359, 1.862, 1.254, 821.7, 0.138,  12.5,  "NS"),
        ("19",    0.48,   0.17,   7.004, 1.612, 0.561, 525.7, 0.0773, 12.6,  "NS"),
        ("19.56", 0.85,   0.45,   3.890, 3.12,  2.5,  1300.0, 0.200,  10.5,  "BH_Ch1_BHSN"),
        ("20",    0.79,   0.28,   6.337, 1.865, 0.983, 591.6, 0.0994, 12.9,  "NS"),
        ("23",    0.74,   0.21,   6.228, 4.9,   0.46,   90.0, 0.039,   9.9,  "BH_Ch2_fallback"),
        ("24",    0.77,   0.27,   6.293, 1.784, 0.883, 1069.0, 0.125, 12.6,  "NS"),
        ("25",    0.80,   0.30,   6.324, 1.838, 1.301, 677.4, 0.168,  13.8,  "NS"),
        ("40",    0.87,   0.54,   1.760, 9.0,   1.75,  550.0, 0.114,  6.18,  "BH_Ch1_BHSN"),
        ("60",    0.44,   0.17,   7.899, 1.602, 0.688, 926.3, 0.106,   5.5,  "NS"),
        ("100",   1.02,   0.81,   0.442, 37.0,  None,    0.0, 0.0,     0.0,  "BH_Ch3_aborted"),
    ]
    cols = ["model", "xi_175", "xi_25", "t_bh_or_max_s", "M_G", "E_B", "kick_kms", "Ni_Msun", "M_ej", "channel"]
    return [dict(zip(cols, r)) for r in raw]


def maltsev2025_tables():
    rows = [
        ("Garching", "s9.0",   1,  1.40, 4e-5,   0.53, 2e-5,   2e-5,   "Melson+2020"),
        ("Garching", "z9.6",   1,  1.37, 8e-5,   0.89, 3e-5,   2e-5,   "Melson+2015b"),
        ("Garching", "s12.28", 1,  2.23, 0.0312, 0.61, 0.061,  0.039,  "Janka&Kresse2024"),
        ("Garching", "m15",    1,  3.24, 0.106,  0.68, 0.073,  0.046,  "Summa+2018"),
        ("Garching", "s18.88", 1,  4.45, 0.283,  0.87, 0.200,  0.110,  "Bollig+2021"),
        ("Garching", "s20",    1,  4.98, 0.285,  0.86, 0.201,  0.110,  "Melson+2015a"),
        ("Garching", "s40",    0, 13.59, 0.544,  1.05, 0.470,  0.207,  "Walk+2020"),
        ("Garching", "u75",    0, 31.16, 0.882,  1.53, 0.793,  0.321,  "Walk+2020"),
        ("Monash",   "s9.5",   1,  1.49, 1.6e-5, 0.53, 0.006,  0.004,  "Sykes+inprep"),
        ("Monash",   "z9.6",   1,  1.37, 7.6e-4, 0.89, 6.4e-5, 4.7e-5, "Muller2016"),
        ("Monash",   "s11.5",  1,  1.48, 1.2e-5, 0.51, 0.004,  0.003,  "Sykes+inprep"),
        ("Monash",   "s11.8",  1,  1.61, 5.9e-5, 0.53, 0.022,  0.016,  "Muller+2019"),
        ("Monash",   "z12",    1,  1.79, 0.011,  0.52, 0.030,  0.019,  "Muller+2019"),
        ("Monash",   "s12.5",  1,  2.05, 0.020,  0.70, 0.140,  0.087,  "Muller+2019"),
        ("Monash",   "s14.07", 1,  2.56, 0.130,  0.73, 0.263,  0.163,  "unpublished"),
        ("Monash",   "s15s7b2",1,  2.48, 0.088,  0.73, 0.216,  0.150,  "Powell&Muller2024"),
        ("Monash",   "m15b2",  1,  2.91, 0.087,  0.62, 0.128,  0.087,  "Muller&Varma2020"),
        ("Monash",   "s16.9",  1,  4.14, 0.144,  0.89, 0.175,  0.104,  "Varma+2023"),
        ("Monash",   "s18",    1,  3.83, 0.244,  0.83, 0.353,  0.201,  "Muller+2017"),
        ("Monash",   "s24",    1,  6.08, 0.261,  0.85, 0.333,  0.182,  "Sykes+inprep"),
        ("Monash",   "z40",    1, 12.92, 0.638,  1.15, 1.516,  0.698,  "Chan+2020"),
        ("Monash",   "z85",    1, 31.25, 0.856,  1.57, 1.673,  0.691,  "Powell+2021"),
        ("Monash",   "he2.8",  1,  1.46, None,   0.89, None,   None,   "Muller2019"),
        ("Monash",   "he3",    1,  1.91, 0.016,  0.64, 0.118,  0.078,  "Muller2019"),
        ("Monash",   "he3.5",  1,  1.81, None,   0.68, 0.012,  0.007,  "Muller2019"),
        ("Monash",   "y20",    1,  8.16, 0.223,  1.32, 0.140,  0.082,  "Powell&Muller2020"),
        ("Monash",   "m39",    1, 20.95, 0.364,  1.06, 0.443,  0.225,  "Powell&Muller2020"),
        ("Monash",   "s14",    0,  2.53, 0.112,  0.72, 0.235,  0.147,  "Sykes+inprep"),
        ("Monash",   "z100",   0, 42.44, 0.400,  0.93, 0.671,  0.331,  "Powell+2021"),
    ]
    cols = ["group", "model", "ff", "M_CO", "xi_25", "s_c", "mu4M4", "mu4", "ref"]
    thresholds = {
        "xi_25": [0.314, 0.544],
        "s_c": [0.988, 1.169],
        "M_CO": [5.6, 16.2],
        "mu4M4": [0.247, 0.421],
        "k1": 0.005,
        "k2": 0.420,
    }
    return {"thresholds_table2": thresholds, "models_3d_29": [dict(zip(cols, r)) for r in rows]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Archival initial raster-digitization script for PC-012791.")
    parser.add_argument(
        "--overwrite", action="store_true",
        help="Overwrite catalog_outcomes.json and eos_mmax_curves.json in place (WARNING: drops enriched vector-SVG & EA25 fields from catalog_outcomes.json).",
    )
    args = parser.parse_args()
    ea = digitize_ea2026()
    sch = digitize_schneider2020()
    cat = {
        "eggenberger_andersen_2026": ea,
        "burrows_2025_table1": burrows2025_table1(),
        "maltsev_2025": maltsev2025_tables(),
    }
    cat_out = "catalog_outcomes.json" if args.overwrite else "catalog_outcomes_raster.json"
    eos_out = "eos_mmax_curves.json" if args.overwrite else "eos_mmax_curves_raster.json"
    with open(os.path.join(OUT_DIR, cat_out), "w") as f:
        json.dump(cat, f, indent=2)
    with open(os.path.join(OUT_DIR, eos_out), "w") as f:
        json.dump(sch, f, indent=2)
    print(f"Saved {cat_out} and {eos_out}")
    print("EA Fig. 5 BH t_BH [s]:", [p[0] for p in ea["fig5_bh_endpoints"]])
    for r in ea["models_23"]:
        print(f"  EA26 M={r['M_ZAMS']:5.2f} xi={r['xi_25']:.3f} {r['outcome']:11s} BH={str(r['M_BH']):>5s} CO={str(r['M_CO']):>5s} He={str(r['M_He']):>5s} Ej={str(r['M_Ej']):>5s} occ={r['bh_occluded']}")
    print("Schneider sM s=0.1,3.0,4.5 M_med:")
    for k, c in sch["sM"].items():
        vals = {s: m for s, m in zip(c["s"], c["M_med"])}
        print(f"  {k}: s=0.1->{vals.get(0.1)}, s=3.0->{vals.get(3.0)}, s=4.5->{vals.get(4.5)}")
    print("Schneider lit EOS s=0.1,3.0,4.5 M_med:")
    for k, c in sch["literature_EOS"].items():
        vals = {s: m for s, m in zip(c["s"], c["M_med"])}
        print(f"  {k:14s}: n={len(vals):2d}, s=0.1->{vals.get(0.1)}, s=3.0->{vals.get(3.0)}, s=4.5->{vals.get(4.5)}")
