#!/usr/bin/env python3
"""Refined vector extraction for Mukund et al. (2025) Fig. 1 & Fig. 2(b,c)
and Wu & Song (2026) Fig. 3(b) triangle-barycenter fix.

Saves clean dataset to submission/PC-010778/data/extracted_data_clean.json.
"""
import json
import math
from pathlib import Path
import numpy as np
import pymupdf

ROOT = Path(__file__).resolve().parents[2]
PDF_DIR = ROOT / ".tmp" / "triage_6"
DATA_DIR = Path(__file__).resolve().parent / "data"


def ct(c):
    return tuple(round(float(x), 3) for x in c) if c else ()


def wilson_ci(p, N, z=1.95996398454):
    denom = 1.0 + z * z / N
    mid = (p + z * z / (2.0 * N)) / denom
    hw = z * math.sqrt(max(p * (1.0 - p) / N + z * z / (4.0 * N * N), 0.0)) / denom
    return mid - hw, mid + hw


def extract_mukund_fig1_growth():
    doc = pymupdf.open(PDF_DIR / "2112.06537.pdf")
    p3 = doc[2]
    ds = p3.get_drawings()
    # Find axis calibration directly from text tick-label centers (600..900, -0.2..0.2)
    x_centers, x_vals = [], []
    y_centers, y_vals = [], []
    for w in p3.get_text("words"):
        if w[0] < 290 and w[1] < 200:
            if w[4] in ("600", "650", "700", "750", "800", "850", "900"):
                x_centers.append(0.5 * (w[0] + w[2]))
                x_vals.append(float(w[4]))
            elif w[4] in ("-0.2", "-0.1", "0", "0.1", "0.2") and w[0] < 82:
                y_centers.append(0.5 * (w[1] + w[3]))
                y_vals.append(float(w[4]))
    # Note: zero line in plot is at y = 113.87 (exact horizontal line) -> verify word center offset
    x_s, x_i = np.polyfit(x_centers, x_vals, 1)
    y_s, y_i = np.polyfit(y_centers, y_vals, 1)
    # Cross-check zero line & axis box lines
    zero_y = [0.5 * (d["rect"].y0 + d["rect"].y1) for d in ds
              if d["rect"].y1 < 185 and d["rect"].x1 < 280 and d["rect"].width > 120
              and d["rect"].height < 1.0 and abs(0.5 * (d["rect"].y0 + d["rect"].y1) - 113.87) < 2.0]
    if zero_y:
        # Refine y intercept to exact y=113.87 zero gridline while keeping slope from ticks
        y_i = -y_s * zero_y[0]
    pts = []
    for d in ds:
        r = d["rect"]
        if 85 <= r.x0 and r.x1 <= 273 and 48 <= r.y0 and r.y1 <= 180:
            if ct(d["fill"]) == (0.137, 0.122, 0.125) and len(d["items"]) == 4 and r.width < 10:
                cx, cy = 0.5 * (r.x0 + r.x1), 0.5 * (r.y0 + r.y1)
                pts.append({"Re": round(float(x_s * cx + x_i), 1), "growth_rate": round(float(y_s * cy + y_i), 4)})
    # Also note errorbars (1 SD)
    errs = []
    for d in ds:
        r = d["rect"]
        if 85 <= r.x0 and r.x1 <= 273 and 48 <= r.y0 and r.y1 <= 180:
            if ct(d["fill"]) == (0.137, 0.122, 0.125) and len(d["items"]) == 1 and r.width < 1.0 and r.height > 3.0:
                Re = float(x_s * 0.5 * (r.x0 + r.x1) + x_i)
                g_hi = float(y_s * r.y0 + y_i)
                g_lo = float(y_s * r.y1 + y_i)
                errs.append((Re, g_lo, g_hi))
    for p in pts:
        es = [e for e in errs if abs(e[0] - p["Re"]) < 3.0]
        if es:
            p["sd_lo"] = round(min(e[1] for e in es), 4)
            p["sd_hi"] = round(max(e[2] for e in es), 4)
    pts.sort(key=lambda z: z["Re"])
    return {
        "x_tick_max_resid_Re": float(np.max(np.abs(np.polyval([x_s, x_i], x_centers) - x_vals))),
        "y_tick_max_resid": float(np.max(np.abs(np.polyval([y_s, y_i], y_centers) - y_vals))),
        "zero_line_y": zero_y[0] if zero_y else None,
        "points": pts,
    }


def extract_mukund_fig2_complete():
    doc = pymupdf.open(PDF_DIR / "2112.06537.pdf")
    p4 = doc[3]
    ds = p4.get_drawings()
    # Panel b axes
    bx = [338.4375, 403.0340, 467.4980, 531.8315]
    by = [51.9675, 110.8852, 169.6705]
    bxs, bxi = np.polyfit(bx, [0.0, 1000.0, 2000.0, 3000.0], 1)
    bys, byi = np.polyfit(by, [0.0, -1.0, -2.0], 1)
    # Panel c axes
    cx_g = [89.7875, 138.2680, 186.6170, 234.9645, 283.1815]
    cy_g = [261.1476, 340.6105, 419.8105]
    cxs, cxi = np.polyfit(cx_g, [0.0, 500.0, 1000.0, 1500.0, 2000.0], 1)
    cys, cyi = np.polyfit(cy_g, [0.0, -1.0, -2.0], 1)

    err_v = []
    for d in ds:
        r = d["rect"]
        if 337 <= r.x0 and r.x1 <= 534 and 50 <= r.y0 and r.y1 <= 212:
            if ct(d["fill"]) == (0.0, 0.0, 0.0) and len(d["items"]) == 1 and r.width < 1.0 and r.height > 1.5:
                t = float(bxs * 0.5 * (r.x0 + r.x1) + bxi)
                err_v.append((t, float(10 ** (bys * r.y1 + byi)), float(10 ** (bys * r.y0 + byi))))

    def build_curve(n_target, tmin, tmax, use_vert_mean=False):
        raw = []
        for d in ds:
            r = d["rect"]
            if 337 <= r.x0 and r.x1 <= 534 and 50 <= r.y0 and r.y1 <= 212:
                if ct(d["fill"]) == (0.0, 0.0, 0.0) and ct(d["color"]) == () and len(d["items"]) == n_target and r.width < 7 and r.height < 7:
                    if use_vert_mean:
                        vs = [(it[1].x, it[1].y) for it in d["items"]]
                        cx = float(np.mean([v[0] for v in vs]))
                        cy = float(np.mean([v[1] for v in vs]))
                    else:
                        cx = 0.5 * (r.x0 + r.x1)
                        cy = 0.5 * (r.y0 + r.y1)
                    t = float(bxs * cx + bxi)
                    S = float(10 ** (bys * cy + byi))
                    if tmin <= t <= tmax:
                        raw.append((round(t, 1), round(S, 5)))
        out = []
        for t, S in sorted(raw):
            if not any(abs(t - q["t"]) < 25.0 for q in out):
                es = [e for e in err_v if abs(e[0] - t) < 12.0 and e[1] * 0.85 <= S <= e[2] * 1.15]
                rec = {"t": t, "S": S}
                if es:
                    rec["S_lo"] = round(min(e[1] for e in es), 5)
                    rec["S_hi"] = round(max(e[2] for e in es), 5)
                out.append(rec)
        return out

    # Note: Re=600 circles start at t=451 (n=4 filled circles up to t=601? Wait: t=451,526,601 are n=4, t=676..1426 are n=8 rings)
    c600 = build_curve(8, 650, 1450)
    c600_early = build_curve(4, 400, 650)
    # Merge early circles (exclude diamonds/triangles)
    c600_all = sorted(c600_early + c600, key=lambda z: z["t"])
    c620 = build_curve(3, 1180, 1850, use_vert_mean=True)
    # Include Re=620 plateau? t=0..1126 has S=1 or ~0.992
    c630 = build_curve(10, 1450, 3050)

    # Infer exact N via Wilson CI minimizing sum |ci - target| over points with full unclipped CIs
    def infer_N(curve):
        best_N, best_err = None, 1e9
        pts_ci = [p for p in curve if "S_lo" in p and p["S_hi"] - p["S_lo"] > 0.02 and p["S_hi"] < 0.99 and p["S"] < 0.78 and p["S"] > 0.015]
        # Exclude any point whose CI top is clipped at marker (S_hi ≈ S)
        pts_ci = [p for p in pts_ci if p["S_hi"] > p["S"] * 1.03 and p["S_lo"] < p["S"] * 0.97]
        if not pts_ci:
            return None, None
        for N in range(20, 1000):
            err = sum(abs(wilson_ci(p["S"], N)[0] - p["S_lo"]) + abs(wilson_ci(p["S"], N)[1] - p["S_hi"]) for p in pts_ci)
            if err < best_err:
                best_err, best_N = err, N
        return best_N, round(best_err / len(pts_ci), 6)

    # Also check DNS localized Re=620 in panel c
    raw_data = json.loads((DATA_DIR / "extracted_data.json").read_text())
    c620_dns = raw_data["mukund_2025_fig2"]["fig2c_dns_loc_Re620"]
    # Infer N for DNS Re=620 from Wilson CI
    pts_dns = [p for p in c620_dns if "S_lo" in p and p["S_hi"] > p["S"] * 1.05 and p["S_lo"] < p["S"] * 0.95 and p["S"] < 0.95]
    best_N_dns, best_err_dns = None, 1e9
    for N in range(10, 500):
        err = sum(abs(wilson_ci(p["S"], N)[0] - p["S_lo"]) + abs(wilson_ci(p["S"], N)[1] - p["S_hi"]) for p in pts_dns)
        if err < best_err_dns:
            best_err_dns, best_N_dns = err, N

    N600, e600 = infer_N(c600)
    N620, e620 = infer_N(c620)
    N630, e630 = infer_N(c630)

    # Also fix triangle barycenters in Wu & Song 2026 Fig 3(b)
    dw = pymupdf.open(PDF_DIR / "2611.16263.pdf")
    pw6 = dw[5]
    dsw6 = pw6.get_drawings()
    box3b = [d["rect"] for d in dsw6 if ct(d["fill"]) == (1.0, 1.0, 1.0)
             and 270 < d["rect"].x0 < 290 and 120 < d["rect"].width < 200 and 100 < d["rect"].height < 140][0]
    grid_x = sorted({round(d["rect"].x0, 3) for d in dsw6 if ct(d["color"]) == (0.873, 0.873, 0.873)
                     and d["rect"].x0 > 270 and abs(d["rect"].x1 - d["rect"].x0) < 0.01})
    grid_y = sorted({round(d["rect"].y0, 3) for d in dsw6 if ct(d["color"]) == (0.873, 0.873, 0.873)
                     and d["rect"].x0 > 270 and abs(d["rect"].y1 - d["rect"].y0) < 0.01})
    dec_pts = grid_y[1] - grid_y[0]
    for pt in raw_data["wu_song_2026_fig3b"]["points"]:
        if pt["Re"] == 655:
            # Find matching blue triangle and use vertex mean y
            px, py = pt["pdf_xy"]
            for d in dsw6:
                r = d["rect"]
                if ct(d["fill"]) == (0.0, 0.0, 1.0) and len(d["items"]) == 2 and r.width < 5:
                    cx = 0.5 * (r.x0 + r.x1)
                    cy = 0.5 * (r.y0 + r.y1)
                    if abs(cx - px) < 0.5 and abs(cy - py) < 0.5:
                        verts = [(it[1].x, it[1].y) for it in d["items"]] + [(d["items"][-1][2].x, d["items"][-1][2].y)]
                        vy = float(np.mean([v[1] for v in verts]))
                        pt["tau"] = 10.0 ** (4.0 - (vy - grid_y[0]) / dec_pts)
                        pt["hi_over_lo"] = pt["ci95_hi"] / pt["ci95_lo"]
                        pt["barycenter_fixed"] = True
                        break

    raw_data["mukund_2025_fig1_growth"] = extract_mukund_fig1_growth()
    raw_data["mukund_2025_fig2"]["fig2b_exp_curves_complete"] = {
        "Re600": {"N_inferred_wilson": N600, "wilson_mae": e600, "points": c600_all},
        "Re620": {"N_inferred_wilson": N620, "wilson_mae": e620, "points": c620},
        "Re630": {"N_inferred_wilson": N630, "wilson_mae": e630, "points": c630},
    }
    raw_data["mukund_2025_fig2"]["fig2c_dns_loc_Re620_N_wilson"] = best_N_dns
    raw_data["mukund_2025_fig2"]["fig2c_dns_loc_Re620_wilson_mae"] = round(best_err_dns, 6)

    out_path = DATA_DIR / "extracted_data_clean.json"
    out_path.write_text(json.dumps(raw_data, indent=2))

    print("=== Mukund Fig. 1 growth rate ===")
    g = raw_data["mukund_2025_fig1_growth"]
    print(f"  x_resid={g['x_tick_max_resid_Re']:.2f} Re, y_resid={g['y_tick_max_resid']:.4f}, zero_y={g['zero_line_y']}")
    for p in g["points"]:
        print(f"  Re={p['Re']:5.1f}  g={p['growth_rate']:+.4f}  [{p.get('sd_lo',0):+.4f}, {p.get('sd_hi',0):+.4f}]")

    print("\n=== Mukund Fig. 2(b) complete curves ===")
    for k, d in raw_data["mukund_2025_fig2"]["fig2b_exp_curves_complete"].items():
        print(f"  {k}: N_wilson={d['N_inferred_wilson']} (MAE={d['wilson_mae']}), n_pts={len(d['points'])}")
        for p in d["points"]:
            print(f"    t={p['t']:6.1f}  S={p['S']:.5f}  CI=[{p.get('S_lo',-1):.5f}, {p.get('S_hi',-1):.5f}]")
    print(f"  DNS_loc_Re620: N_wilson={best_N_dns} (MAE={best_err_dns:.6f}), n_pts={len(c620_dns)}")

    print("\n=== Wu & Song 2026 Fig. 3(b) Re=655 (barycenter-fixed) ===")
    for p in raw_data["wu_song_2026_fig3b"]["points"]:
        if p["Re"] == 655:
            print(f"  L={p['L']:6.2f}  tau={p['tau']:9.2f}  CI=[{p['ci95_lo']:9.2f}, {p['ci95_hi']:9.2f}]")


if __name__ == "__main__":
    extract_mukund_fig2_complete()
