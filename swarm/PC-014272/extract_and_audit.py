#!/usr/bin/env python3
"""Clean vector extraction and cross-calibration audit of Bos et al. (2025)
arXiv:2508.15349v1 standalone vector figures (PipePoole.pdf, VirkPrandtlLog.pdf),
with cross-check against page 7 of 2508.15349.pdf.

All extracted datasets are SECONDARY vector-digitized data from published figures,
NOT primary raw experimental tables.
"""
import csv
import json
import os
from collections import Counter
import numpy as np
import pymupdf

from pdf_utils import parse_gnuplot_pdf, SRC_DIR, ROOT, OUT_DIR


def calibrate_log_axis(ticks_pt, tick_vals):
    x = np.log10(np.asarray(tick_vals, dtype=float))
    y = np.asarray(ticks_pt, dtype=float)
    a, b = np.polyfit(x, y, 1)
    resid_pt = y - (a * x + b)
    inv_vals = 10.0 ** ((y - b) / a)
    rel_err = (inv_vals - tick_vals) / tick_vals
    return a, b, resid_pt, rel_err


def calibrate_lin_axis(ticks_pt, tick_vals):
    x = np.asarray(tick_vals, dtype=float)
    y = np.asarray(ticks_pt, dtype=float)
    a, b = np.polyfit(x, y, 1)
    resid_pt = y - (a * x + b)
    inv_vals = (y - b) / a
    abs_err = inv_vals - tick_vals
    return a, b, resid_pt, abs_err


def run_extraction(out_dir=OUT_DIR, src_dir=SRC_DIR, main_pdf=None):
    os.makedirs(out_dir, exist_ok=True)
    if main_pdf is None:
        main_pdf = os.path.join(ROOT, ".tmp", "2508.15349.pdf")

    # ---- PipePoole.pdf (Owolabi et al. 2017 pipe MDR profile) ----
    info = parse_gnuplot_pdf(os.path.join(src_dir, "PipePoole.pdf"))
    xvals = [5, 6, 7, 8, 9, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100,
             200, 300, 400, 500, 600, 700, 800, 900, 1000]
    ax, bx, xres_pt, xrel = calibrate_log_axis([t[0] for t in info["xticks_bottom"]], xvals)
    yvals = [70, 60, 50, 40, 30, 20, 10, 0]
    ay, by, yres_pt, yabs = calibrate_lin_axis([t[0] for t in info["yticks_left"]], yvals)

    pp_raw = []
    for cx, cy, w, h, idx in info["circles"]:
        if abs(cy - 17.8) < 0.5 and abs(cx - 152.55) < 0.5:
            continue
        pp_raw.append((10.0 ** ((cx - bx) / ax), (cy - by) / ay, cx, cy, idx))
    pp_raw_draw = sorted(pp_raw, key=lambda r: r[4])
    pp_consec = sum(
        1 for i in range(1, len(pp_raw_draw))
        if abs(pp_raw_draw[i][2] - pp_raw_draw[i - 1][2]) < 1e-6
        and abs(pp_raw_draw[i][3] - pp_raw_draw[i - 1][3]) < 1e-6
    )
    pp_raw.sort(key=lambda r: (r[0], r[1]))

    def map_pp(arr):
        sub = arr[2:]  # skip 2-vertex legend line segment
        return 10.0 ** ((sub[:, 0] - bx) / ax), (sub[:, 1] - by) / ay

    yv, uv = map_pp(info["curves"]["virk_or_solid"])
    yn, un = map_pp(info["curves"]["newtonian"])
    yt, ut = map_pp(info["curves"]["theory"])
    pp_curves = {
        "Virk_11.7_ln_m17.0": {
            "n_vertices": int(len(yv)), "y_range": [float(yv.min()), float(yv.max())],
            "max_abs_U": float(np.max(np.abs(uv - (11.7 * np.log(yv) - 17.0)))),
            "rms_U": float(np.sqrt(np.mean((uv - (11.7 * np.log(yv) - 17.0)) ** 2))),
            "max_abs_pt": float(np.max(np.abs((uv - (11.7 * np.log(yv) - 17.0)) * ay))),
        },
        "Newt_2.5_ln_p5.0": {
            "n_vertices": int(len(yn)), "y_range": [float(yn.min()), float(yn.max())],
            "max_abs_U": float(np.max(np.abs(un - (2.5 * np.log(yn) + 5.0)))),
            "rms_U": float(np.sqrt(np.mean((un - (2.5 * np.log(yn) + 5.0)) ** 2))),
            "max_abs_pt": float(np.max(np.abs((un - (2.5 * np.log(yn) + 5.0)) * ay))),
        },
        "Theory_Bos_eq26_U0_3.5": {
            "n_vertices": int(len(yt)), "y_range": [float(yt.min()), float(yt.max())],
            "mean_bias_U": float(np.mean(ut - ((yt ** 0.349 - 1.0) / (0.4 * 0.349) + 3.5))),
            "max_abs_U": float(np.max(np.abs(ut - ((yt ** 0.349 - 1.0) / (0.4 * 0.349) + 3.5)))),
            "rms_U": float(np.sqrt(np.mean((ut - ((yt ** 0.349 - 1.0) / (0.4 * 0.349) + 3.5)) ** 2))),
        },
        "Theory_Bos_no_minus1_U0_3.5": {
            "n_vertices": int(len(yt)), "y_range": [float(yt.min()), float(yt.max())],
            "mean_bias_U": float(np.mean(ut - (yt ** 0.349 / (0.4 * 0.349) + 3.5))),
            "max_abs_U": float(np.max(np.abs(ut - (yt ** 0.349 / (0.4 * 0.349) + 3.5)))),
            "rms_U": float(np.sqrt(np.mean((ut - (yt ** 0.349 / (0.4 * 0.349) + 3.5)) ** 2))),
            "max_abs_pt": float(np.max(np.abs((ut - (yt ** 0.349 / (0.4 * 0.349) + 3.5)) * ay))),
        },
    }

    # ---- VirkPrandtlLog.pdf (Virk et al. 1970 friction-factor compilation) ----
    info2 = parse_gnuplot_pdf(os.path.join(src_dir, "VirkPrandtlLog.pdf"))
    xvals2 = [100, 200, 300, 400, 500, 600, 700, 800, 900, 1000,
              2000, 3000, 4000, 5000, 6000, 7000, 8000, 9000, 10000]
    ax2, bx2, xres2, xrel2 = calibrate_log_axis([t[0] for t in info2["xticks_bottom"]], xvals2)
    yvals2 = [40, 30, 20, 10]
    ay2, by2, yres2, yrel2 = calibrate_log_axis([t[0] for t in info2["yticks_left"]], yvals2)

    vp_raw = []
    for cx, cy, w, h, idx in info2["circles"]:
        if abs(cy - 17.8) < 0.5 and abs(cx - 134.55) < 0.5:
            continue
        vp_raw.append((10.0 ** ((cx - bx2) / ax2), 10.0 ** ((cy - by2) / ay2), cx, cy, idx))
    vp_raw_draw = sorted(vp_raw, key=lambda r: r[4])
    vp_consec = sum(
        1 for i in range(1, len(vp_raw_draw))
        if abs(vp_raw_draw[i][2] - vp_raw_draw[i - 1][2]) < 1e-6
        and abs(vp_raw_draw[i][3] - vp_raw_draw[i - 1][3]) < 1e-6
    )
    vp_raw.sort(key=lambda r: (r[0], r[1]))

    def map_vp(arr):
        sub = arr[2:]
        return 10.0 ** ((sub[:, 0] - bx2) / ax2), 10.0 ** ((sub[:, 1] - by2) / ay2)

    xv, fv = map_vp(info2["curves"]["virk_or_solid"])
    xn, fn_ = map_vp(info2["curves"]["newtonian"])
    xt, ft = map_vp(info2["curves"]["theory"])
    bos_ref = (
        (2.0 * ((xt / np.sqrt(8.0)) ** 0.348 - 1.0) / 0.348 - 3.348)
        / (np.sqrt(2.0) * 0.4 * 1.348 * 2.348)
        + 5.6 / np.sqrt(2.0)
    )
    vp_curves = {
        "Virk_19_log10_m32.4": {
            "n_vertices": int(len(xv)), "x_range": [float(xv.min()), float(xv.max())],
            "max_abs_finv": float(np.max(np.abs(fv - (19.0 * np.log10(xv) - 32.4)))),
            "rms_finv": float(np.sqrt(np.mean((fv - (19.0 * np.log10(xv) - 32.4)) ** 2))),
            "max_abs_pt": float(np.max(np.abs((np.log10(fv) - np.log10(19.0 * np.log10(xv) - 32.4)) * ay2))),
        },
        "Newt_4_log10_m0.4": {
            "n_vertices": int(len(xn)), "x_range": [float(xn.min()), float(xn.max())],
            "max_abs_finv": float(np.max(np.abs(fn_ - (4.0 * np.log10(xn) - 0.4)))),
            "rms_finv": float(np.sqrt(np.mean((fn_ - (4.0 * np.log10(xn) - 0.4)) ** 2))),
            "max_abs_pt": float(np.max(np.abs((np.log10(fn_) - np.log10(4.0 * np.log10(xn) - 0.4)) * ay2))),
        },
        "Theory_Bos_eq33_G0.348_U0_5.6": {
            "n_vertices": int(len(xt)), "x_range": [float(xt.min()), float(xt.max())],
            "max_abs_finv": float(np.max(np.abs(ft - bos_ref))),
            "rms_finv": float(np.sqrt(np.mean((ft - bos_ref) ** 2))),
            "max_abs_pt": float(np.max(np.abs((np.log10(ft) - np.log10(bos_ref)) * ay2))),
        },
    }

    # Save CSVs
    def write_pair(pts, prefix, h1, h2):
        counts = Counter((round(r[2], 3), round(r[3], 3)) for r in pts)
        with open(os.path.join(out_dir, f"{prefix}_raw.csv"), "w", newline="") as f:
            w = csv.writer(f)
            w.writerow([h1, h2, "pdf_x_pt", "pdf_y_pt", "coord_multiplicity"])
            for r in pts:
                w.writerow([f"{r[0]:.6f}", f"{r[1]:.6f}", f"{r[2]:.2f}", f"{r[3]:.2f}", counts[(round(r[2], 3), round(r[3], 3))]])
        seen = set()
        with open(os.path.join(out_dir, f"{prefix}_dedup.csv"), "w", newline="") as f:
            w = csv.writer(f)
            w.writerow([h1, h2, "pdf_x_pt", "pdf_y_pt", "coord_multiplicity"])
            for r in pts:
                k = (round(r[2], 3), round(r[3], 3))
                if k in seen:
                    continue
                seen.add(k)
                w.writerow([f"{r[0]:.6f}", f"{r[1]:.6f}", f"{r[2]:.2f}", f"{r[3]:.2f}", counts[k]])
        return len(seen), sum(v - 1 for v in counts.values() if v > 1)

    pp_nuniq, pp_nextra = write_pair(pp_raw, "owolabi2017_pipe_mdr", "y_plus", "U_plus")
    vp_nuniq, vp_nextra = write_pair(vp_raw, "virk1970_friction_mdr", "Rb_f_half", "f_inv_half")

    main_count = None
    if os.path.exists(main_pdf):
        doc_main = pymupdf.open(main_pdf)
        pg7 = doc_main[6]
        main_circles = [
            d for d in pg7.get_drawings()
            if d["color"] and abs(d["color"][0] - 0.580078) < 1e-3
            and tuple(it[0] for it in d["items"]) == ("c", "c", "c", "c")
        ]
        main_count = len(main_circles)

    audit = {
        "provenance": "Secondary vector-digitized data from Bos et al. (2025) arXiv:2508.15349v1 (PipePoole.pdf and VirkPrandtlLog.pdf), NOT primary raw experimental tables.",
        "main_pdf_p7_magenta_circles": main_count,
        "PipePoole": {
            "calib": {
                "x_a": float(ax), "x_b": float(bx),
                "x_max_resid_pt": float(np.max(np.abs(xres_pt))),
                "x_rms_resid_pt": float(np.sqrt(np.mean(xres_pt ** 2))),
                "x_max_rel_err": float(np.max(np.abs(xrel))),
                "y_a": float(ay), "y_b": float(by),
                "y_max_resid_pt": float(np.max(np.abs(yres_pt))),
                "y_rms_resid_pt": float(np.sqrt(np.mean(yres_pt ** 2))),
                "y_max_abs_err": float(np.max(np.abs(yabs))),
                "quant_pt": 0.05,
                "dx_rel_per_0.05pt": float(10 ** (0.05 / ax) - 1),
                "dy_abs_per_0.05pt": float(abs(0.05 / ay)),
            },
            "curve_audit": pp_curves,
            "n_raw": len(pp_raw), "n_unique": pp_nuniq,
            "n_extra_duplicate_circles": pp_nextra,
            "n_consecutive_identical_in_draw_order": pp_consec,
        },
        "VirkPrandtlLog": {
            "calib": {
                "x_a": float(ax2), "x_b": float(bx2),
                "x_max_resid_pt": float(np.max(np.abs(xres2))),
                "x_rms_resid_pt": float(np.sqrt(np.mean(xres2 ** 2))),
                "x_max_rel_err": float(np.max(np.abs(xrel2))),
                "y_a": float(ay2), "y_b": float(by2),
                "y_max_resid_pt": float(np.max(np.abs(yres2))),
                "y_rms_resid_pt": float(np.sqrt(np.mean(yres2 ** 2))),
                "y_max_rel_err": float(np.max(np.abs(yrel2))),
                "quant_pt": 0.05,
                "dx_rel_per_0.05pt": float(10 ** (0.05 / ax2) - 1),
                "dy_rel_per_0.05pt": float(10 ** (abs(0.05 / ay2)) - 1),
            },
            "curve_audit": vp_curves,
            "n_raw": len(vp_raw), "n_unique": vp_nuniq,
            "n_extra_duplicate_circles": vp_nextra,
            "n_consecutive_identical_in_draw_order": vp_consec,
        },
    }
    with open(os.path.join(out_dir, "calibration_audit.json"), "w") as f:
        json.dump(audit, f, indent=2)
    print(json.dumps(audit, indent=2))
    return audit


if __name__ == "__main__":
    run_extraction()
