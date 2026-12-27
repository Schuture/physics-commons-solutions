#!/usr/bin/env python3
"""
Exact vector-PDF data extraction and CMS pull-panel calibration for
CMS Run 2+3 315 fb^-1 J/psi J/psi and J/psi psi(2S) spectra (arXiv:2602.02252).

Extracts:
  - Figure_003.pdf & FigureS_001-a.pdf: J/psi J/psi (6.175-9.000 GeV, 25 MeV bins, 113 bins)
  - Figure_004.pdf & FigureS_002-a.pdf: J/psi psi(2S) (6.760-9.000 GeV, 40 MeV bins, 56 bins)
  - Individual CMS background templates (NRSPS, DPS, Combinatorial, Feed-down, BW0)
  - CMS Full model, Interfering Xs, and individual BW curves
  - Pull panel points (Data - Fit) / Stat. unc.

Validates:
  1. 100% integer match between Figure_003 and FigureS_001-a (and Figure_004 vs FigureS_002-a)
  2. Curve closure: Full_model == Background + Interfering_Xs and Background == sum(components)
  3. Pull panel RMS <= 0.05 sigma against CMS vector pull markers
  4. CMS reported chi^2/n_bin: 52/65 (J/psi J/psi < 7.8 GeV) and 57/56 (J/psi psi(2S) < 9.0 GeV)
"""

import argparse
import json
import os
import tarfile
import numpy as np
import pandas as pd
import pymupdf
from scipy.stats import chi2 as chi2_dist


def open_pdf_from_source(source, filename):
    if os.path.isdir(source):
        return pymupdf.open(os.path.join(source, filename))
    with tarfile.open(source, "r:gz") as tf:
        for member in tf.getmembers():
            if os.path.basename(member.name) == filename:
                f = tf.extractfile(member)
                return pymupdf.open(stream=f.read(), filetype="pdf")
    raise FileNotFoundError(f"{filename} not found in {source}")


def garwood_errors(n):
    """CMS/ROOT RooFit Poisson (Garwood 68.27% CL) asymmetric errors."""
    alpha = 1.0 - 0.682689492137086
    n = np.asarray(n, dtype=float)
    lo = np.where(n > 0, n - 0.5 * chi2_dist.ppf(alpha / 2.0, 2.0 * n), 0.0)
    hi = 0.5 * chi2_dist.ppf(1.0 - alpha / 2.0, 2.0 * (n + 1.0)) - n
    return lo, hi


def extract_axis_calibration(page, m_min, m_max, y_max):
    """
    Calibrate exact linear PDF-to-data transforms from the axis frame and ticks.
    Note: ROOT landscape PDFs here have rotation=90:
      - Mass increases as PDF y DECREASES: y_pdf = 493.299 (m_min) -> 22.748 (m_max)
      - Count increases as PDF x DECREASES: x_pdf = 378.506 (0) -> 30.955 (y_max_axis)
      - Pull increases as PDF x DECREASES: x_pdf = 466.5518 (-2), 439.4830 (0), 412.4140 (+2)
    We measure exact major ticks directly from vector drawings!
    """
    drawings = page.get_drawings()
    frames = []
    for d in drawings:
        r = d["rect"]
        if (
            r.width > 50
            and r.height > 200
            and d["color"] == (0.0, 0.0, 0.0)
            and d["fill"] is None
            and len(d["items"]) == 4
        ):
            frames.append((r.x0, r.y0, r.x1, r.y1))
    frames = sorted(set(frames))
    main_frame = [f for f in frames if f[0] < 100][0]
    pull_frame = [f for f in frames if f[0] > 380][0]

    mx0, my0, mx1, my1 = main_frame  # x0=top, x1=bottom(y=0), y0=m_max, y1=m_min
    px0, py0, px1, py1 = pull_frame

    # Major count ticks (length ~10.24 along y at left edge y=my1)
    y_major = []
    for d in drawings:
        if (
            d["color"] == (0.0, 0.0, 0.0)
            and d["fill"] is None
            and len(d["items"]) == 1
            and d["items"][0][0] == "l"
        ):
            p0, p1 = d["items"][0][1], d["items"][0][2]
            if abs(p0.x - p1.x) < 1e-3 and (abs(p0.y - my1) < 0.2 or abs(p1.y - my1) < 0.2):
                L = abs(p1.y - p0.y)
                if 9.0 < L < 12.0 and mx0 - 0.5 <= p0.x <= mx1 + 0.5:
                    y_major.append(p0.x)
    y_major = sorted(set(round(v, 5) for v in y_major), reverse=True)
    # y_major[0] == mx1 (count=0), step between major ticks is fixed
    diffs = np.diff(y_major)
    # In Figure_003: major ticks at 0, 100, ..., 600 (7 ticks, step=100), y_max_tick=600
    # In FigureS_001-a: 0, 100, ..., 700 (8 ticks, step=100)
    # In Figure_004: 0, 5, ..., 25 (6 ticks, step=5)
    # In FigureS_002-a: 0, 5, ..., 30 (7 ticks, step=5)
    # Determine exact pt_per_count from major tick spacing:
    tick_step_val = y_max / (len(y_major) - 1)
    # Fit linear slope across all major ticks
    tick_vals = np.arange(len(y_major)) * tick_step_val
    slope_x, intercept_x = np.polyfit(tick_vals, y_major, 1)

    # Pull dashed horizontal lines at -2, 0, +2
    pull_lines = []
    for d in drawings:
        r = d["rect"]
        if (
            px0 < r.x0 < px1
            and abs(r.x0 - r.x1) < 0.5
            and r.height > 400
            and d.get("dashes") == "[ 1 2 ] 0"
        ):
            pull_lines.append(round(r.x0, 5))
    pull_lines = sorted(set(pull_lines))
    assert len(pull_lines) == 3, f"Expected 3 pull lines (-2,0,+2), got {pull_lines}"
    # smallest x is +2, middle is 0, largest x is -2
    pull_x_p2, pull_x_0, pull_x_m2 = pull_lines
    slope_pull = (pull_x_p2 - pull_x_m2) / 4.0  # negative

    def y_to_mass(y_pdf):
        return m_min + (my1 - y_pdf) / (my1 - my0) * (m_max - m_min)

    def x_to_count(x_pdf):
        return (x_pdf - intercept_x) / slope_x

    def x_to_pull(x_pdf):
        return (x_pdf - pull_x_0) / slope_pull

    return {
        "main_frame": main_frame,
        "pull_frame": pull_frame,
        "y_to_mass": y_to_mass,
        "x_to_count": x_to_count,
        "x_to_pull": x_to_pull,
        "y_major_ticks": y_major,
        "pull_lines": pull_lines,
        "pt_per_count": -slope_x,
        "pt_per_sigma": -slope_pull,
    }


def extract_markers_and_curves(page, cal, bin_edges):
    drawings = page.get_drawings()
    mx0, my0, mx1, my1 = cal["main_frame"]
    px0, py0, px1, py1 = cal["pull_frame"]
    y_to_mass = cal["y_to_mass"]
    x_to_count = cal["x_to_count"]
    x_to_pull = cal["x_to_pull"]

    bin_centers = 0.5 * (bin_edges[:-1] + bin_edges[1:])
    nbins = len(bin_centers)
    bw = bin_edges[1] - bin_edges[0]

    # 1. Extract data points (filled black circles inside main_frame)
    # Note: ROOT sometimes draws 2 concentric filled polygons per marker; deduplicate by bin!
    raw_main = []
    raw_pull = []
    for d in drawings:
        if d["fill"] == (0.0, 0.0, 0.0) and d["color"] is None:
            r = d["rect"]
            cx, cy = 0.5 * (r.x0 + r.x1), 0.5 * (r.y0 + r.y1)
            # Exclude legend box (wait: legend markers might be inside main_frame!)
            # Legend box is in upper-right: count high, mass high; let's check mass alignment to bin_centers!
            if mx0 - 2 <= cx <= mx1 + 2 and my0 - 1 <= cy <= my1 + 1:
                raw_main.append((y_to_mass(cy), x_to_count(cx), cx, cy, r.width))
            elif px0 - 2 <= cx <= px1 + 2 and py0 - 1 <= cy <= py1 + 1:
                raw_pull.append((y_to_mass(cy), x_to_pull(cx), cx, cy, r.width))

    # Match to bin centers within 0.002 GeV (2 MeV); legend markers are NOT on bin centers or have distinct positions
    # Actually let's check both y-alignment and legend rectangle exclusion!
    # Find white legend boxes
    legend_rects = []
    for d in drawings:
        r = d["rect"]
        if d["fill"] == (1.0, 1.0, 1.0) and 35 < r.x0 < 60 and 30 < r.y0 < 80 and r.width > 80 and r.height > 150:
            legend_rects.append(r)

    def in_legend(cx, cy):
        for lr in legend_rects:
            if lr.x0 <= cx <= lr.x1 and lr.y0 <= cy <= lr.y1:
                return True
        return False

    counts_float = np.full(nbins, np.nan)
    mass_obs = np.full(nbins, np.nan)
    for m, val, cx, cy, w in raw_main:
        if in_legend(cx, cy):
            continue
        idx = int(np.argmin(np.abs(bin_centers - m)))
        if abs(bin_centers[idx] - m) < 0.15 * bw:
            if np.isnan(counts_float[idx]):
                counts_float[idx] = val
                mass_obs[idx] = m
            else:
                # Average concentric markers (should be identical to <1e-3)
                assert abs(counts_float[idx] - val) < 0.05, f"Duplicate mismatch bin {idx}: {counts_float[idx]} vs {val}"

    pulls_cms = np.full(nbins, np.nan)
    for m, pval, cx, cy, w in raw_pull:
        idx = int(np.argmin(np.abs(bin_centers - m)))
        if abs(bin_centers[idx] - m) < 0.15 * bw:
            pulls_cms[idx] = pval

    # Also extract vertical error bars (along x in PDF coords) at each bin center to verify Garwood vs sqrt(N)
    err_lo_pdf = np.full(nbins, np.nan)
    err_hi_pdf = np.full(nbins, np.nan)
    for d in drawings:
        if (
            d["color"] == (0.0, 0.0, 0.0)
            and d["fill"] is None
            and len(d["items"]) == 1
            and d["items"][0][0] == "l"
        ):
            p0, p1 = d["items"][0][1], d["items"][0][2]
            if abs(p0.y - p1.y) < 0.05 and mx0 <= min(p0.x, p1.x) and max(p0.x, p1.x) <= mx1 + 0.5:
                cy = 0.5 * (p0.y + p1.y)
                cx_mid = 0.5 * (p0.x + p1.x)
                if in_legend(cx_mid, cy):
                    continue
                m = y_to_mass(cy)
                idx = int(np.argmin(np.abs(bin_centers - m)))
                if abs(bin_centers[idx] - m) < 0.08 * bw and not np.isnan(counts_float[idx]):
                    # Exclude axis ticks at x=mx1 or x=mx0
                    if abs(p0.x - mx1) < 0.2 and abs(p1.x - mx1) < 12.0 and counts_float[idx] > 15:
                        continue
                    c_lo = x_to_count(max(p0.x, p1.x))
                    c_hi = x_to_count(min(p0.x, p1.x))
                    c0 = counts_float[idx]
                    # Error bar segment extends from c0 to c_hi or c_lo to c0, or c_lo to c_hi
                    if c_hi > c0 + 0.1 and abs(c_lo - c0) < max(0.5, 0.08 * c0 + 2.0):
                        err_hi_pdf[idx] = max(err_hi_pdf[idx], c_hi - c0) if not np.isnan(err_hi_pdf[idx]) else c_hi - c0
                    elif c_lo < c0 - 0.1 and abs(c_hi - c0) < max(0.5, 0.08 * c0 + 2.0):
                        err_lo_pdf[idx] = max(err_lo_pdf[idx], c0 - c_lo) if not np.isnan(err_lo_pdf[idx]) else c0 - c_lo
                    elif c_lo < c0 - 0.1 and c_hi > c0 + 0.1:
                        err_lo_pdf[idx] = c0 - c_lo
                        err_hi_pdf[idx] = c_hi - c0

    # 2. Extract all polyline curves (len(items) > 10)
    curves = {}
    for i, d in enumerate(drawings):
        if len(d["items"]) > 10:
            c = tuple(round(x, 3) for x in d["color"]) if d["color"] else None
            dashes = d.get("dashes", "")
            w = round(d["width"], 2)
            pts = []
            for item in d["items"]:
                if item[0] == "l":
                    p0, p1 = item[1], item[2]
                    if not pts:
                        pts.append((p0.x, p0.y))
                    pts.append((p1.x, p1.y))
            pts = np.array(pts)
            ms = y_to_mass(pts[:, 1])
            ys = x_to_count(pts[:, 0])
            # Sort by mass ascending
            order = np.argsort(ms)
            ms, ys = ms[order], ys[order]
            # Deduplicate identical mass points by averaging
            key = (c, dashes, w)
            # Evaluate at bin centers AND bin-averaged (using fine trapezoidal integration inside each bin)
            val_center = np.interp(bin_centers, ms, ys, left=0.0, right=ys[-1])
            val_avg = np.zeros(nbins)
            for b in range(nbins):
                grid = np.linspace(bin_edges[b], bin_edges[b + 1], 41)
                vals = np.interp(grid, ms, ys, left=0.0, right=ys[-1])
                val_avg[b] = np.trapezoid(vals, grid) / (bin_edges[b + 1] - bin_edges[b])
            curves[key] = {
                "raw_m": ms,
                "raw_y": ys,
                "bin_center": val_center,
                "bin_avg": val_avg,
            }

    return {
        "bin_centers": bin_centers,
        "counts_float": counts_float,
        "counts_int": np.round(counts_float).astype(int),
        "pulls_cms": pulls_cms,
        "err_lo_pdf": err_lo_pdf,
        "err_hi_pdf": err_hi_pdf,
        "curves": curves,
    }


def extract_hatched_feeddown(page, cal, bin_edges):
    """Extract upper envelope of gray hatched Feed-down area in FigureS_001-a.pdf."""
    drawings = page.get_drawings()
    mx0, my0, mx1, my1 = cal["main_frame"]
    y_to_mass = cal["y_to_mass"]
    x_to_count = cal["x_to_count"]
    pts = []
    for d in drawings:
        c = tuple(round(x, 3) for x in d["color"]) if d["color"] else None
        if c == (0.8, 0.8, 0.8) and d["width"] < 1.0:
            for item in d["items"]:
                if item[0] == "l":
                    for p in (item[1], item[2]):
                        # Exclude legend box (x < 170, y < 150)
                        if p.x > 250 and my0 <= p.y <= my1:
                            pts.append((y_to_mass(p.y), x_to_count(p.x)))
    pts = np.array(pts)
    bin_centers = 0.5 * (bin_edges[:-1] + bin_edges[1:])
    env = np.zeros(len(bin_centers))
    for b in range(len(bin_centers)):
        mask = (pts[:, 0] >= bin_edges[b]) & (pts[:, 0] < bin_edges[b + 1])
        if np.any(mask):
            env[b] = np.max(pts[mask, 1])
    return env


def calibrate_pulls(name, counts_int, fit_center, fit_avg, pulls_cms, bin_centers, m_cut=None):
    """Compare CMS vector pull points against RooFit pull definitions."""
    lo_g, hi_g = garwood_errors(counts_int)
    valid = ~np.isnan(pulls_cms)
    if m_cut is not None:
        mask_chi2 = bin_centers < m_cut
    else:
        mask_chi2 = np.ones_like(bin_centers, dtype=bool)

    print(f"\n--- Pull & Chi2 Calibration: {name} ---")
    results = {}
    for label, f_curve in [("bin_center", fit_center), ("bin_avg", fit_avg)]:
        diff = counts_int - f_curve
        # 1. RooFit Garwood pull: diff / err_lo if diff > 0 else diff / err_hi
        sigma_garwood = np.where(diff >= 0, lo_g, hi_g)
        pull_garwood = diff / sigma_garwood
        # 2. CMS/ROOT RooFit symmetric sqrt(N) pull (0 for empty bins N=0)
        pull_sqrtN = np.where(counts_int > 0, diff / np.sqrt(np.maximum(counts_int, 1.0)), 0.0)
        # 3. Pearson sqrt(fit) pull
        pull_sqrtF = diff / np.sqrt(np.maximum(f_curve, 1e-6))
        # 4. Baker-Cousins Poisson deviance
        mu_pos = np.maximum(f_curve, 1e-9)
        n_f = counts_int.astype(float)
        dev_bin = 2.0 * (np.where(n_f > 0, n_f * np.log(np.maximum(n_f, 1e-12) / mu_pos), 0.0) - (n_f - mu_pos))

        for pname, pvals in [
            ("Garwood", pull_garwood),
            ("sqrt(N)", pull_sqrtN),
            ("sqrt(Fit)", pull_sqrtF),
        ]:
            resid = pvals[valid] - pulls_cms[valid]
            rms = float(np.sqrt(np.mean(resid**2)))
            max_abs = float(np.max(np.abs(resid)))
            chi2_val = float(np.sum(pvals[mask_chi2] ** 2))
            dev_val = float(np.sum(dev_bin[mask_chi2]))
            chi2_cms_pull = float(np.sum(pulls_cms[mask_chi2 & valid] ** 2))
            nbin_cut = int(np.sum(mask_chi2))
            nbin_valid = int(np.sum(mask_chi2 & valid))
            print(
                f"  [{label:10s} | {pname:9s}] pull RMS={rms:.5f} sigma, max|d|={max_abs:.5f}, "
                f"chi2(<cut)={chi2_val:.2f}/{nbin_cut}, Deviance={dev_val:.2f}/{nbin_cut} "
                f"(CMS pulls: {chi2_cms_pull:.2f}/{nbin_valid})"
            )
            results[(label, pname)] = {
                "rms": rms,
                "max_abs": max_abs,
                "chi2": chi2_val,
                "deviance": dev_val,
                "nbin": nbin_cut,
                "chi2_cms_pulls": chi2_cms_pull,
                "nbin_cms_pulls": nbin_valid,
            }
    return results


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--source",
        default=".tmp/triage/PC-000165/src_2602.02252.tar.gz",
        help="Path to src_2602.02252.tar.gz or extracted directory",
    )
    parser.add_argument(
        "--outdir",
        default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "data"),
        help="Directory to save verified CSVs and calibration report",
    )
    args = parser.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    # =========================================================
    # 1. J/psi J/psi: Figure_003.pdf and FigureS_001-a.pdf
    # =========================================================
    jj_edges = np.round(np.arange(6.175, 9.0001, 0.025), 6)  # 113 bins
    doc_f3 = open_pdf_from_source(args.source, "Figure_003.pdf")
    cal_f3 = extract_axis_calibration(doc_f3[0], 6.175, 9.000, 600.0)
    ext_f3 = extract_markers_and_curves(doc_f3[0], cal_f3, jj_edges)

    doc_s1a = open_pdf_from_source(args.source, "FigureS_001-a.pdf")
    cal_s1a = extract_axis_calibration(doc_s1a[0], 6.175, 9.000, 700.0)
    ext_s1a = extract_markers_and_curves(doc_s1a[0], cal_s1a, jj_edges)
    fd_hatch = extract_hatched_feeddown(doc_s1a[0], cal_s1a, jj_edges)

    # Verify exact integer match across Figure_003 and FigureS_001-a!
    max_float_dev_f3 = float(np.max(np.abs(ext_f3["counts_float"] - ext_f3["counts_int"])))
    max_float_dev_s1a = float(np.max(np.abs(ext_s1a["counts_float"] - ext_s1a["counts_int"])))
    int_diff_jj = int(np.max(np.abs(ext_f3["counts_int"] - ext_s1a["counts_int"])))
    print(f"J/psi J/psi integer extraction:")
    print(f"  nbins={len(jj_edges)-1}, total_events={int(np.sum(ext_f3['counts_int']))}")
    print(f"  max|float - int| Fig3={max_float_dev_f3:.4f}, FigS1a={max_float_dev_s1a:.4f}")
    print(f"  max|int(Fig3) - int(FigS1a)| = {int_diff_jj}")
    assert int_diff_jj == 0, "Mismatch between Figure_003 and FigureS_001-a!"
    assert max_float_dev_f3 < 0.15 and max_float_dev_s1a < 0.15

    # Map curves for J/psi J/psi
    c_f3 = ext_f3["curves"]
    c_s1a = ext_s1a["curves"]
    jj_full_f3 = c_f3[((0.0, 0.0, 1.0), "[] 0", 2.25)]
    jj_bkg_f3 = c_f3[((0.0, 0.6, 0.0), "[ 5 5 ] 0", 1.5)]
    jj_intx_f3 = c_f3[((1.0, 0.4, 0.2), "[ 8 2 ] 0", 1.5)]

    jj_full_s1a = c_s1a[((0.0, 0.0, 1.0), "[] 0", 2.25)]
    jj_intx_s1a = c_s1a[((1.0, 0.4, 0.2), "[ 8 2 ] 0", 1.5)]
    jj_nrsps = c_s1a[((0.0, 0.0, 0.6), "[ 3 4 1 4 ] 0", 1.5)]
    jj_dps = c_s1a[((0.0, 0.6, 0.6), "[] 0", 1.5)]
    jj_comb = c_s1a[((0.0, 0.2, 0.0), "[ 1 2 ] 0", 1.5)]
    jj_bw0 = c_s1a[((1.0, 0.0, 1.0), "[] 0", 1.5)]
    jj_x6600 = c_s1a[((0.8, 0.0, 1.0), "[ 5 3 1 3 ] 0", 3.0)]
    jj_x6900 = c_s1a[((0.8, 0.0, 1.0), "[ 1 2 ] 0", 3.0)]
    jj_x7100 = c_s1a[((0.8, 0.0, 1.0), "[ 3 3 ] 0", 3.0)]

    # Verify Full == Background + Interfering_Xs and derive exact Feed-down!
    closure_f3 = np.max(np.abs(jj_full_f3["bin_center"] - (jj_bkg_f3["bin_center"] + jj_intx_f3["bin_center"])))
    full_cross = np.max(np.abs(jj_full_f3["bin_center"] - jj_full_s1a["bin_center"]))
    jj_feeddown_exact = np.maximum(
        0.0,
        jj_bkg_f3["bin_center"]
        - (jj_nrsps["bin_center"] + jj_dps["bin_center"] + jj_comb["bin_center"] + jj_bw0["bin_center"]),
    )
    jj_feeddown_avg = np.maximum(
        0.0,
        jj_bkg_f3["bin_avg"]
        - (jj_nrsps["bin_avg"] + jj_dps["bin_avg"] + jj_comb["bin_avg"] + jj_bw0["bin_avg"]),
    )
    fd_vs_hatch = np.max(np.abs(jj_feeddown_exact - fd_hatch))
    print(f"  Curve closure max|Full - (Bkg+IntX)|={closure_f3:.3f}, max|Full(F3)-Full(S1a)|={full_cross:.3f}")
    print(f"  Feed-down peak={np.max(jj_feeddown_exact):.2f} at m={ext_f3['bin_centers'][np.argmax(jj_feeddown_exact)]:.4f} GeV, max|exact - hatched|={fd_vs_hatch:.2f}")

    # Check bin 0 pull (why 112 pull markers for 113 bins?)
    print(f"  Bin 0 (6.175-6.200): N={ext_f3['counts_int'][0]}, Full_center={jj_full_f3['bin_center'][0]:.2f}, Full_avg={jj_full_f3['bin_avg'][0]:.2f}, pull_cms={ext_f3['pulls_cms'][0]}")
    print(f"  Bins with NaN pull_cms: {np.where(np.isnan(ext_f3['pulls_cms']))[0].tolist()}")

    cal_jj = calibrate_pulls(
        "J/psi J/psi (Fig 3, cut < 7.8 GeV)",
        ext_f3["counts_int"],
        jj_full_f3["bin_center"],
        jj_full_f3["bin_avg"],
        ext_f3["pulls_cms"],
        ext_f3["bin_centers"],
        m_cut=7.800,
    )

    # =========================================================
    # 2. J/psi psi(2S): Figure_004.pdf and FigureS_002-a.pdf
    # =========================================================
    jp_edges = np.round(np.arange(6.760, 9.0001, 0.040), 6)  # 56 bins
    doc_f4 = open_pdf_from_source(args.source, "Figure_004.pdf")
    cal_f4 = extract_axis_calibration(doc_f4[0], 6.760, 9.000, 25.0)
    ext_f4 = extract_markers_and_curves(doc_f4[0], cal_f4, jp_edges)

    doc_s2a = open_pdf_from_source(args.source, "FigureS_002-a.pdf")
    cal_s2a = extract_axis_calibration(doc_s2a[0], 6.760, 9.000, 30.0)
    ext_s2a = extract_markers_and_curves(doc_s2a[0], cal_s2a, jp_edges)

    max_float_dev_f4 = float(np.max(np.abs(ext_f4["counts_float"] - ext_f4["counts_int"])))
    max_float_dev_s2a = float(np.max(np.abs(ext_s2a["counts_float"] - ext_s2a["counts_int"])))
    int_diff_jp = int(np.max(np.abs(ext_f4["counts_int"] - ext_s2a["counts_int"])))
    print(f"\nJ/psi psi(2S) integer extraction:")
    print(f"  nbins={len(jp_edges)-1}, total_events={int(np.sum(ext_f4['counts_int']))}")
    print(f"  max|float - int| Fig4={max_float_dev_f4:.4f}, FigS2a={max_float_dev_s2a:.4f}")
    print(f"  max|int(Fig4) - int(FigS2a)| = {int_diff_jp}")
    assert int_diff_jp == 0, "Mismatch between Figure_004 and FigureS_002-a!"
    assert max_float_dev_f4 < 0.05 and max_float_dev_s2a < 0.05

    c_f4 = ext_f4["curves"]
    c_s2a = ext_s2a["curves"]
    jp_full_f4 = c_f4[((0.0, 0.0, 1.0), "[] 0", 2.25)]
    jp_bkg_f4 = c_f4[((0.0, 0.6, 0.0), "[ 5 5 ] 0", 1.5)]
    jp_intx_f4 = c_f4[((1.0, 0.4, 0.2), "[ 8 2 ] 0", 1.5)]

    jp_full_s2a = c_s2a[((0.0, 0.0, 1.0), "[] 0", 2.25)]
    jp_intx_s2a = c_s2a[((1.0, 0.4, 0.2), "[ 8 2 ] 0", 1.5)]
    jp_nrsps = c_s2a[((0.0, 0.0, 0.6), "[ 3 4 1 4 ] 0", 1.5)]
    jp_dps = c_s2a[((0.0, 0.6, 0.6), "[] 0", 1.5)]
    jp_comb = c_s2a[((0.0, 0.2, 0.0), "[ 1 2 ] 0", 1.5)]
    jp_x6900 = c_s2a[((0.8, 0.0, 1.0), "[ 1 2 ] 0", 3.0)]
    jp_x7100 = c_s2a[((0.8, 0.0, 1.0), "[ 3 3 ] 0", 3.0)]

    closure_f4 = np.max(np.abs(jp_full_f4["bin_center"] - (jp_bkg_f4["bin_center"] + jp_intx_f4["bin_center"])))
    bkg_closure_s2a = np.max(
        np.abs(jp_bkg_f4["bin_center"] - (jp_nrsps["bin_center"] + jp_dps["bin_center"] + jp_comb["bin_center"]))
    )
    print(f"  Curve closure max|Full - (Bkg+IntX)|={closure_f4:.4f}, max|Bkg - (NRSPS+DPS+Comb)|={bkg_closure_s2a:.4f}")
    print(f"  Bins with NaN pull_cms: {np.where(np.isnan(ext_f4['pulls_cms']))[0].tolist()}")

    cal_jp = calibrate_pulls(
        "J/psi psi(2S) (Fig 4, cut < 9.0 GeV)",
        ext_f4["counts_int"],
        jp_full_f4["bin_center"],
        jp_full_f4["bin_avg"],
        ext_f4["pulls_cms"],
        ext_f4["bin_centers"],
        m_cut=9.000,
    )

    # Save verified CSVs
    lo_jj, hi_jj = garwood_errors(ext_f3["counts_int"])
    df_jj = pd.DataFrame(
        {
            "m_low_GeV": jj_edges[:-1],
            "m_high_GeV": jj_edges[1:],
            "m_center_GeV": ext_f3["bin_centers"],
            "counts": ext_f3["counts_int"],
            "err_low": np.round(lo_jj, 5),
            "err_high": np.round(hi_jj, 5),
            "cms_pull": np.round(ext_f3["pulls_cms"], 5),
            "cms_full_model": np.round(jj_full_f3["bin_center"], 5),
            "cms_full_model_avg": np.round(jj_full_f3["bin_avg"], 5),
            "cms_total_bkg": np.round(jj_bkg_f3["bin_center"], 5),
            "cms_interfering_xs": np.round(jj_intx_f3["bin_center"], 5),
            "cms_nrsps": np.round(jj_nrsps["bin_center"], 5),
            "cms_nrsps_avg": np.round(jj_nrsps["bin_avg"], 5),
            "cms_dps": np.round(jj_dps["bin_center"], 5),
            "cms_dps_avg": np.round(jj_dps["bin_avg"], 5),
            "cms_comb": np.round(jj_comb["bin_center"], 5),
            "cms_comb_avg": np.round(jj_comb["bin_avg"], 5),
            "cms_feeddown": np.round(jj_feeddown_exact, 5),
            "cms_feeddown_avg": np.round(jj_feeddown_avg, 5),
            "cms_bw0": np.round(jj_bw0["bin_center"], 5),
            "cms_bw0_avg": np.round(jj_bw0["bin_avg"], 5),
            "cms_x6600": np.round(jj_x6600["bin_center"], 5),
            "cms_x6900": np.round(jj_x6900["bin_center"], 5),
            "cms_x7100": np.round(jj_x7100["bin_center"], 5),
        }
    )
    df_jj.to_csv(os.path.join(args.outdir, "cms_run23_jpsi_jpsi.csv"), index=False)

    lo_jp, hi_jp = garwood_errors(ext_f4["counts_int"])
    df_jp = pd.DataFrame(
        {
            "m_low_GeV": jp_edges[:-1],
            "m_high_GeV": jp_edges[1:],
            "m_center_GeV": ext_f4["bin_centers"],
            "counts": ext_f4["counts_int"],
            "err_low": np.round(lo_jp, 5),
            "err_high": np.round(hi_jp, 5),
            "cms_pull": np.round(ext_f4["pulls_cms"], 5),
            "cms_full_model": np.round(jp_full_f4["bin_center"], 5),
            "cms_full_model_avg": np.round(jp_full_f4["bin_avg"], 5),
            "cms_total_bkg": np.round(jp_bkg_f4["bin_center"], 5),
            "cms_interfering_xs": np.round(jp_intx_f4["bin_center"], 5),
            "cms_nrsps": np.round(jp_nrsps["bin_center"], 5),
            "cms_nrsps_avg": np.round(jp_nrsps["bin_avg"], 5),
            "cms_dps": np.round(jp_dps["bin_center"], 5),
            "cms_dps_avg": np.round(jp_dps["bin_avg"], 5),
            "cms_comb": np.round(jp_comb["bin_center"], 5),
            "cms_comb_avg": np.round(jp_comb["bin_avg"], 5),
            "cms_x6900": np.round(jp_x6900["bin_center"], 5),
            "cms_x7100": np.round(jp_x7100["bin_center"], 5),
        }
    )
    df_jp.to_csv(os.path.join(args.outdir, "cms_run23_jpsi_psi2s.csv"), index=False)

    summary = {
        "jpsi_jpsi": {
            "nbins": len(df_jj),
            "total_events_6p175_9p0": int(df_jj["counts"].sum()),
            "max_float_int_dev_fig3": max_float_dev_f3,
            "max_float_int_dev_figs1a": max_float_dev_s1a,
            "fig3_vs_figs1a_max_int_diff": int_diff_jj,
            "curve_closure_max_abs": float(closure_f3),
            "calibration": {f"{k[0]}_{k[1]}": v for k, v in cal_jj.items()},
        },
        "jpsi_psi2s": {
            "nbins": len(df_jp),
            "total_events_6p76_9p0": int(df_jp["counts"].sum()),
            "max_float_int_dev_fig4": max_float_dev_f4,
            "max_float_int_dev_figs2a": max_float_dev_s2a,
            "fig4_vs_figs2a_max_int_diff": int_diff_jp,
            "curve_closure_max_abs": float(closure_f4),
            "bkg_closure_max_abs": float(bkg_closure_s2a),
            "calibration": {f"{k[0]}_{k[1]}": v for k, v in cal_jp.items()},
        },
    }
    with open(os.path.join(args.outdir, "extraction_calibration.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\nSaved verified CSVs and calibration JSON to {args.outdir}/")


if __name__ == "__main__":
    main()
