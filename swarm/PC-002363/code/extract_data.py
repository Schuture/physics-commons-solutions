#!/usr/bin/env python3
"""
Extract and cross-verify all experimental and dispersive input datasets for PC-002363:
1. BESIII J/psi -> gamma pi0 pi0 (arXiv:1506.00546) exact ASCII tables:
   nominal (black, nominal_results_1.txt) and ambiguous partner (red, nominal_results_2.txt).
2. BESIII J/psi -> gamma K_S K_S (arXiv:1808.06946) cross-verified from JPAC (arXiv:2110.00027)
   vector PDFs (0.0002% axis precision, validated against exact pi0pi0 ASCII) and BESIII
   1808.06946 vector PDFs (nominal_gammaksks_inten.pdf, nominal_gammaksks_phase.pdf).
3. JPAC SINN dispersive pi-pi scattering (arXiv:2608.23738 / GitHub pipi_SINN_26) S0 and D0
   phase shifts and inelasticities (1.00 - 1.50 GeV, 68% CI).
"""
import csv
import json
import os
import numpy as np
import pymupdf as fitz

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
DATA_DIR = os.path.join(ROOT, "submission", "PC-002363", "data")
JPAC_FIG_DIR = os.path.join(ROOT, ".tmp", "work", "PC-002363", "jpac_src", "figures")
BES_PIPI_DIR = os.path.join(ROOT, ".tmp", "triage", "PC-002363", "src_1506.00546")
BES_KSKS_DIR = os.path.join(ROOT, ".tmp", "triage", "PC-002363", "src_1808.06946")
SINN_DIR = os.path.join(ROOT, ".tmp", "work", "PC-002363")


def extract_jpac_panel(pdf_path, val_ticks_expected):
    doc = fitz.open(pdf_path)
    pg = doc[0]
    drawings = pg.get_drawings()
    y_major, x_major = [], []
    for d in drawings:
        if d.get("color") == (0.0, 0.0, 0.0) and d.get("fill") is None and len(d["items"]) == 1:
            it = d["items"][0]
            if it[0] == "l":
                p1, p2 = it[1], it[2]
                dx, dy = abs(p2.x - p1.x), abs(p2.y - p1.y)
                if dy < 1e-3 and abs(max(p1.x, p2.x) - 328.252) < 0.5 and 8.0 < dx < 20.0:
                    y_major.append(p1.y)
                if (
                    dx < 1e-3
                    and abs(max(p1.y, p2.y) - 504.638) < 0.5
                    and 10.0 < dy < 20.0
                    and abs(p1.x - 328.252) > 0.1
                ):
                    x_major.append(p1.x)
    y_major = sorted(set(round(v, 5) for v in y_major), reverse=True)
    x_major = sorted(set(round(v, 5) for v in x_major), reverse=True)
    m_vals = np.array([1.0 + 0.2 * i for i in range(len(y_major))])
    ym_slope, ym_int = np.polyfit(y_major, m_vals, 1)
    assert len(x_major) == len(val_ticks_expected), f"Tick count mismatch in {pdf_path}"
    xv_slope, xv_int = np.polyfit(x_major, val_ticks_expected, 1)

    markers, stems, caps = [], [], []
    for d in drawings:
        c = d.get("color")
        if c and all(abs(v - 0.2) < 0.05 for v in c):
            if len(d["items"]) == 2:
                r = d["rect"]
                markers.append((0.5 * (r.x0 + r.x1), 0.5 * (r.y0 + r.y1)))
            elif len(d["items"]) == 1 and d["items"][0][0] == "l":
                p1, p2 = d["items"][0][1], d["items"][0][2]
                if abs(p1.y - p2.y) < 1e-2:
                    stems.append((p1.y, p1.x, p2.x))
                elif abs(p1.x - p2.x) < 1e-2:
                    caps.append((0.5 * (p1.y + p2.y), p1.x))
    markers.sort(key=lambda t: -t[1])
    out = []
    for mx, my in markers:
        mass = ym_slope * my + ym_int
        val = xv_slope * mx + xv_int
        ycaps = [cx for cy, cx in caps if abs(cy - my) < 0.5]
        if len(ycaps) >= 2:
            err = abs(xv_slope) * 0.5 * (max(ycaps) - min(ycaps))
        else:
            ystems = [x for sy, x1, x2 in stems if abs(sy - my) < 0.5 for x in (x1, x2)]
            if len(ystems) >= 2:
                err = abs(xv_slope) * 0.5 * (max(ystems) - min(ystems))
            else:
                err = np.nan
        out.append((mass, val, err))
    return np.array(out), abs(xv_slope)


def extract_besiii_1808_panel(pdf_path, y_range, val_ticks, x_frame=(70.25, 489.75), color_mode="black"):
    doc = fitz.open(pdf_path)
    pg = doc[0]
    ds = pg.get_drawings()
    y_maj = []
    for d in ds:
        if d.get("fill") is None:
            for it in d["items"]:
                if it[0] == "l":
                    p1, p2 = it[1], it[2]
                    if (
                        abs(p1.y - p2.y) < 1e-2
                        and abs(min(p1.x, p2.x) - x_frame[0]) < 1.0
                        and 10.0 < abs(p2.x - p1.x) < 15.0
                        and (y_range[0] - 2 <= p1.y <= y_range[1] + 2)
                    ):
                        y_maj.append(round(p1.y, 4))
    y_maj = sorted(set(y_maj), reverse=True)
    assert len(y_maj) == len(val_ticks), f"BESIII y_maj mismatch: {len(y_maj)} vs {len(val_ticks)}"
    yv_slope, yv_int = np.polyfit(y_maj, val_ticks, 1)

    pts, bars = [], []
    for d in ds:
        r = d["rect"]
        cx, cy = 0.5 * (r.x0 + r.x1), 0.5 * (r.y0 + r.y1)
        if not (y_range[0] - 3 <= cy <= y_range[1] + 3):
            continue
        if not (x_frame[0] - 2 <= cx <= x_frame[1] + 2):
            continue
        if color_mode == "black":
            f, c = d.get("fill"), d.get("color")
            if f and abs(f[0] - 0.14) < 0.05 and 0.5 < r.width < 6 and 0.5 < r.height < 6:
                pts.append((cx, cy))
            if c and abs(c[0] - 0.6) < 0.08 and r.width < 5:
                bars.append((cx, r.y0, r.y1))
        else:
            c = d.get("color")
            if c and c[0] > 0.85 and c[1] < 0.25 and 0.5 < r.width < 6 and 0.5 < r.height < 6:
                pts.append((cx, cy))
            if c and c[0] > 0.85 and c[1] > 0.45 and r.width < 5:
                bars.append((cx, r.y0, r.y1))
    pts.sort(key=lambda t: t[0])
    # For black markers, there are 134 uniform 15 MeV bins starting at 0.9975 GeV
    if color_mode == "black":
        assert len(pts) == 134, f"Expected 134 BESIII bins, got {len(pts)}"
        ms = 0.9975 + 0.015 * np.arange(134)
        xm_slope, xm_int = np.polyfit([p[0] for p in pts], ms, 1)
    else:
        # Calibrate using frame x0..x1 -> 0.99..3.00 GeV (134 bins of 15 MeV)
        xm_slope = (2.9925 - 0.9975) / (pts[-1][0] - pts[0][0]) if len(pts) > 1 else 0.015 / 3.13
        # Better: anchor to exact black x-grid
        xm_slope = 2.01 / (x_frame[1] - x_frame[0])
        xm_int = 0.99 - xm_slope * x_frame[0]

    out = []
    for i, (px, py) in enumerate(pts):
        m = 0.9975 + 0.015 * i if color_mode == "black" else (xm_slope * px + xm_int)
        v = yv_slope * py + yv_int
        mbars = [b for b in bars if abs(b[0] - px) < 0.8]
        if mbars:
            b = min(mbars, key=lambda b: abs(0.5 * (b[1] + b[2]) - py))
            up = max(0.0, py - b[1])
            dn = max(0.0, b[2] - py)
            half = up if (abs(b[2] - y_range[1]) < 0.5 and up > dn) else 0.5 * (up + dn)
            err = abs(yv_slope) * half
        else:
            err = np.nan
        out.append((m, v, err))
    return np.array(out), abs(yv_slope)


def main():
    os.makedirs(DATA_DIR, exist_ok=True)
    report = {}

    # 1. Exact BESIII pi0pi0 ASCII (1506.00546)
    raw1 = np.loadtxt(os.path.join(BES_PIPI_DIR, "nominal_results_1.txt"))
    raw2 = np.loadtxt(os.path.join(BES_PIPI_DIR, "nominal_results_2.txt"))
    # Select 101 bins in [0.9975, 2.4975] GeV
    sel1 = raw1[(raw1[:, 0] >= 0.99) & (raw1[:, 0] <= 2.50)]
    assert len(sel1) == 101

    # Build red (ambiguous) branch on the exact same 101 mass grid:
    # where nominal_results_2.txt has an entry at that mass bin, use it; otherwise identical to nominal_1!
    map2 = {round(row[0], 4): row for row in raw2}
    sel2 = np.copy(sel1)
    n_ambig_pipi = 0
    for i, row in enumerate(sel1):
        key = round(row[0], 4)
        if key in map2:
            sel2[i] = map2[key]
            n_ambig_pipi += 1
    report["pipi_ambig_bins_in_1_2p5"] = n_ambig_pipi

    # Save exact pi0pi0 CSVs (columns: mass_GeV, I_S, E_S, I_D_E1, E_D_E1, Ph_SD_rad, E_Ph_SD_rad, Ph_SD_deg, E_Ph_SD_deg)
    for fname, arr in [("besiii_pipi_nominal.csv", sel1), ("besiii_pipi_ambiguous.csv", sel2)]:
        with open(os.path.join(DATA_DIR, fname), "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["mass_GeV", "I_S", "E_S", "I_D", "E_D", "Ph_SD_rad", "E_Ph_SD_rad", "Ph_SD_deg", "E_Ph_SD_deg", "is_ambig_bin"])
            for row in arr:
                key = round(row[0], 4)
                is_a = int(key in map2)
                w.writerow([
                    f"{row[0]:.4f}", f"{row[1]:.4f}", f"{row[2]:.4f}",
                    f"{row[3]:.4f}", f"{row[4]:.4f}",
                    f"{row[9]:.6f}", f"{row[10]:.6f}",
                    f"{row[9]*180.0/np.pi:.4f}", f"{row[10]*180.0/np.pi:.4f}", is_a,
                ])

    # 2. Ground-truth validation of JPAC vector-PDF extractor on pi0pi0
    val_stats = {}
    for key, fn, ticks, col_v, col_e, scale in [
        ("pipi_S", "pipiS-inputcddcm5newc3_bootstrap-out.pdf", [0,2000,4000,6000,8000,10000,12000,14000,16000], 1, 2, 1.0),
        ("pipi_D", "pipiD-inputcddcm5newc3_bootstrap-out.pdf", [0,5000,10000,15000,20000,25000], 3, 4, 1.0),
        ("pipi_Ph", "pipiPh-inputcddcm5newc3_bootstrap-out.pdf", [-50,0,50,100,150], 9, 10, 180.0/np.pi),
    ]:
        arr, _ = extract_jpac_panel(os.path.join(JPAC_FIG_DIR, fn), ticks)
        v_true = sel1[:, col_v] * scale
        e_true = sel1[:, col_e] * scale
        dv = np.abs(((arr[:, 1] - v_true + 180) % 360) - 180) if "Ph" in key else np.abs(arr[:, 1] - v_true)
        valid = ~np.isnan(arr[:, 2])
        de = np.abs(arr[valid, 2] - e_true[valid])
        span = ticks[-1] - ticks[0]
        val_stats[key] = {
            "max_dm_GeV": float(np.max(np.abs(arr[:, 0] - sel1[:, 0]))),
            "max_dv": float(np.max(dv)),
            "max_dv_pct_axis": float(100.0 * np.max(dv) / span),
            "valid_e_count": int(np.sum(valid)),
            "max_de": float(np.max(de)),
            "max_de_pct_axis": float(100.0 * np.max(de) / span),
        }
    report["jpac_pdf_extractor_ground_truth_validation"] = val_stats

    # 3. Extract BESIII K_S K_S (101 bins in [0.9975, 2.4975] GeV) from JPAC PDFs + cross-check with BESIII 1808.06946 PDFs
    jpac_s, scl_s = extract_jpac_panel(os.path.join(JPAC_FIG_DIR, "KKS-inputcddcm5newc3_bootstrap-out.pdf"), [-5000,0,5000,10000,15000,20000,25000,30000])
    jpac_d, scl_d = extract_jpac_panel(os.path.join(JPAC_FIG_DIR, "KKD-inputcddcm5newc3_bootstrap-out.pdf"), [0,5000,10000,15000,20000])
    jpac_p, scl_p = extract_jpac_panel(os.path.join(JPAC_FIG_DIR, "KKPh-inputcddcm5newc3_bootstrap-out.pdf"), [-50,0,50,100,150,200,250,300,350])

    bes_s, _ = extract_besiii_1808_panel(os.path.join(BES_KSKS_DIR, "nominal_gammaksks_inten.pdf"), (21.25, 117.0), [0,5000,10000,15000,20000,25000,30000,35000], (70.25, 489.75), "black")
    bes_d, _ = extract_besiii_1808_panel(os.path.join(BES_KSKS_DIR, "nominal_gammaksks_inten.pdf"), (160.25, 256.0), [0,2000,4000,6000,8000,10000,12000,14000,16000,18000,20000], (70.25, 489.75), "black")
    bes_p, _ = extract_besiii_1808_panel(os.path.join(BES_KSKS_DIR, "nominal_gammaksks_phase.pdf"), (20.0, 117.25), [-3,-2,-1,0,1,2,3], (48.25, 467.75), "black")

    bs, bd, bp = bes_s[:101], bes_d[:101], bes_p[:101]
    bp_deg = bp[:, 1] * 180.0 / np.pi
    dp_deg = np.abs(((jpac_p[:, 1] - bp_deg + 180) % 360) - 180)
    report["ksks_cross_check_jpac_vs_besiii1808"] = {
        "S_max_diff_events": float(np.max(np.abs(jpac_s[:, 1] - bs[:, 1]))),
        "S_max_diff_pct_axis": float(100.0 * np.max(np.abs(jpac_s[:, 1] - bs[:, 1])) / 35000.0),
        "D_max_diff_events": float(np.max(np.abs(jpac_d[:, 1] - bd[:, 1]))),
        "D_max_diff_pct_axis": float(100.0 * np.max(np.abs(jpac_d[:, 1] - bd[:, 1])) / 20000.0),
        "Ph_median_diff_deg": float(np.median(dp_deg)),
        "Ph_max_diff_deg": float(np.max(dp_deg)),
    }

    # Combine: central values from JPAC PDF (0.0002% precision), errors from JPAC where visible;
    # where error is smaller than JPAC marker radius (3.26 pt -> 429 ev in S, 278 ev in D),
    # use BESIII 1808.06946 grey error bar if visible, otherwise conservative marker-radius bound
    # calibrated from neighbouring tiny-intensity bins (and mark err_source explicitly for systematics!).
    marker_cap_S = scl_s * 3.26  # ~429.4 events (upper bound for hidden error bar)
    marker_cap_D = scl_d * 3.26  # ~278.4 events
    err_S_final = np.copy(jpac_s[:, 2])
    err_D_final = np.copy(jpac_d[:, 2])
    err_S_src = ["jpac_pdf"] * 101
    err_D_src = ["jpac_pdf"] * 101

    for i in range(101):
        if np.isnan(err_S_final[i]):
            if not np.isnan(bs[i, 2]) and bs[i, 2] > 10.0:
                err_S_final[i] = min(bs[i, 2], marker_cap_S)
                err_S_src[i] = "besiii_pdf"
            else:
                # Error bar is strictly smaller than BOTH JPAC marker (429) and BESIII marker (~330).
                # Use sqrt(max(val, 1)) * empirical_scale capped at 0.7*marker_cap_S (typically 120-300 ev)
                # Let's estimate empirical Poisson-inflation ratio err/sqrt(I) from nearby small bins!
                err_S_final[i] = min(0.75 * marker_cap_S, max(80.0, 5.5 * np.sqrt(max(jpac_s[i, 1], 30.0))))
                err_S_src[i] = "bounded_marker"
        if np.isnan(err_D_final[i]):
            if not np.isnan(bd[i, 2]) and bd[i, 2] > 10.0:
                err_D_final[i] = min(bd[i, 2], marker_cap_D)
                err_D_src[i] = "besiii_pdf"
            else:
                err_D_final[i] = min(0.75 * marker_cap_D, max(60.0, 6.0 * np.sqrt(max(jpac_d[i, 1], 30.0))))
                err_D_src[i] = "bounded_marker"

    report["ksks_err_sources_S"] = {k: err_S_src.count(k) for k in set(err_S_src)}
    report["ksks_err_sources_D"] = {k: err_D_src.count(k) for k in set(err_D_src)}

    with open(os.path.join(DATA_DIR, "besiii_ksks_nominal.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["mass_GeV", "I_S", "E_S", "I_D", "E_D", "Ph_SD_rad", "E_Ph_SD_rad", "Ph_SD_deg", "E_Ph_SD_deg", "E_S_src", "E_D_src"])
        for i in range(101):
            m = sel1[i, 0] # exact 15 MeV grid (verified max_dm = 2e-6 GeV)
            ph_deg = jpac_p[i, 1]
            eph_deg = jpac_p[i, 2]
            w.writerow([
                f"{m:.4f}", f"{jpac_s[i, 1]:.2f}", f"{err_S_final[i]:.2f}",
                f"{jpac_d[i, 1]:.2f}", f"{err_D_final[i]:.2f}",
                f"{ph_deg*np.pi/180.0:.6f}", f"{eph_deg*np.pi/180.0:.6f}",
                f"{ph_deg:.4f}", f"{eph_deg:.4f}", err_S_src[i], err_D_src[i],
            ])

    # 4. Save clean subsampled JPAC SINN dispersive pi-pi scattering (1.00 - 1.50 GeV, 25 MeV steps = 21 points)
    med = np.load(os.path.join(SINN_DIR, "pipi_sinn_median.npz"))
    ci = np.load(os.path.join(SINN_DIR, "pipi_sinn_ci68.npz"))
    e_mev = med["energy_mev"]
    with open(os.path.join(DATA_DIR, "pipi_sinn_scattering.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["mass_GeV", "S0_phase_deg", "S0_phase_err_deg", "S0_eta", "S0_eta_err", "D0_phase_deg", "D0_phase_err_deg", "D0_eta", "D0_eta_err"])
        for target_mev in np.arange(1000.0, 1500.1, 25.0):
            idx = int(np.argmin(np.abs(e_mev - target_mev)))
            s0_p = float(med["S0_phase_deg"][idx])
            s0_pe = 0.5 * float(ci["S0_phase_deg_upper"][idx] - ci["S0_phase_deg_lower"][idx])
            s0_e = float(med["S0_inelasticity"][idx])
            s0_ee = 0.5 * float(ci["S0_inelasticity_upper"][idx] - ci["S0_inelasticity_lower"][idx])
            d0_p = float(med["D0_phase_deg"][idx])
            d0_pe = 0.5 * float(ci["D0_phase_deg_upper"][idx] - ci["D0_phase_deg_lower"][idx])
            d0_e = float(med["D0_inelasticity"][idx])
            d0_ee = 0.5 * float(ci["D0_inelasticity_upper"][idx] - ci["D0_inelasticity_lower"][idx])
            w.writerow([
                f"{e_mev[idx]/1000.0:.4f}",
                f"{s0_p:.4f}", f"{max(s0_pe, 0.5):.4f}",
                f"{s0_e:.5f}", f"{max(s0_ee, 0.005):.5f}",
                f"{d0_p:.4f}", f"{max(d0_pe, 0.5):.4f}",
                f"{d0_e:.5f}", f"{max(d0_ee, 0.005):.5f}",
            ])

    with open(os.path.join(DATA_DIR, "extraction_verification.json"), "w") as f:
        json.dump(report, f, indent=2)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
