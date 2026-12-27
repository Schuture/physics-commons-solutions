"""Extract spherical-harmonic ADF anisotropy coefficients C_2^0/C_0^0 and C_4^0/C_0^0
from Ireland, Bragg & Collins (2016, J. Fluid Mech. 796, 659-711; arXiv:1507.07022),
Figure 25 (coeff_ratio_c2.pdf and coeff_ratio_c4.pdf, MATLAB vector PDFs, Fr = 0.052).

Verifies axis-tick calibration to < 1e-4, writes data/ibc2016_fig25_c2c4.csv and
data/ibc2016_fig25_summary.json for reproducible offline post-processing.
"""
import argparse
import csv
import json
import math
import re
import zlib
from pathlib import Path
import numpy as np


def parse_fig25_pdf(pdf_path: Path):
    raw = pdf_path.read_bytes()
    streams = []
    for m in re.finditer(rb"stream\r?\n(.*?)\r?\nendstream", raw, re.S):
        try:
            s = zlib.decompress(m.group(1)).decode("latin1")
        except Exception:
            continue
        if " re\nf" in s or " m\n" in s:
            streams.append(s)
    s = max(streams, key=len)

    color = "0 G"
    dash = "solid"
    cur = []
    paths = []
    for ln in s.splitlines():
        ln = ln.strip()
        if ln.endswith(" RG") or ln.endswith(" G"):
            color = ln
        elif ln.endswith(" d"):
            dash = ln
        elif re.match(r"^[0-9.\-]+\s+[0-9.\-]+\s+m$", ln):
            if cur:
                paths.append((color, dash, np.array(cur, dtype=float)))
            p = ln.split()
            cur = [(float(p[0]), float(p[1]))]
        elif re.match(r"^[0-9.\-]+\s+[0-9.\-]+\s+l$", ln):
            p = ln.split()
            cur.append((float(p[0]), float(p[1])))
        elif ln == "S":
            if cur:
                paths.append((color, dash, np.array(cur, dtype=float)))
                cur = []

    # Verify major axis ticks from the frame border (box [680.5, 5144.5] x [554.5, 4010.5])
    xticks = sorted(set(
        round(pts[0, 0], 2)
        for _, _, pts in paths
        if len(pts) == 2 and abs(pts[0, 0] - pts[1, 0]) < 1e-3
        and abs(pts[0, 1] - 554.5) < 2.0 and abs(pts[1, 1] - 554.5) > 30.0
    ))
    yticks = sorted(set(
        round(pts[0, 1], 2)
        for _, _, pts in paths
        if len(pts) == 2 and abs(pts[0, 1] - pts[1, 1]) < 1e-3
        and abs(pts[0, 0] - 680.5) < 2.0 and abs(pts[1, 0] - 680.5) > 30.0
    ))
    # Expected x ticks: left box edge (r/eta=0.5), 10^0, 10^1, 10^2, 10^3
    assert len(xticks) == 5, f"Unexpected xticks: {xticks}"
    ax_x, bx_x = np.polyfit(xticks[1:], np.array([0.0, 1.0, 2.0, 3.0]), 1)
    x_resid = float(np.max(np.abs(ax_x * np.array(xticks[1:]) + bx_x - np.array([0.0, 1.0, 2.0, 3.0]))))
    x_left_val = 10.0 ** (ax_x * xticks[0] + bx_x)
    assert x_resid < 1e-4, f"x tick calibration residual too large: {x_resid}"
    assert abs(x_left_val - 0.5) < 5e-4, f"Unexpected left x limit: {x_left_val}"

    # Expected y ticks: -0.05, 0.0, 0.1, 0.2, 0.3
    assert len(yticks) == 5, f"Unexpected yticks: {yticks}"
    y_ref = np.array([-0.05, 0.0, 0.1, 0.2, 0.3])
    ay_y, by_y = np.polyfit(yticks, y_ref, 1)
    y_resid = float(np.max(np.abs(ay_y * np.array(yticks) + by_y - y_ref)))
    assert y_resid < 1e-4, f"y tick calibration residual too large: {y_resid}"

    long_curves = [(c, d, pts) for c, d, pts in paths if len(pts) >= 10]
    assert len(long_curves) == 16, f"Expected 16 curves (4 St x 4 R_lambda), got {len(long_curves)}"

    R_map = {
        "solid": 90,
        "[ 60 60 ] 0 d": 147,
        "[ 30 50 10 50 ] 0 d": 230,
        "[ 10 30 ] 0 d": 398,
    }
    St_map = {
        "0 G": 0.3,
        "1 0 0 RG": 0.5,
        "0 0 1 RG": 1.0,
        "0 0.5 0 RG": 3.0,
    }
    curves = {}
    for c, d, pts in long_curves:
        R = R_map[d]
        St = St_map[c]
        r_eta = 10.0 ** (ax_x * pts[:, 0] + bx_x)
        val = ay_y * pts[:, 1] + by_y
        order = np.argsort(r_eta)
        curves[(St, R)] = (r_eta[order], val[order])

    return curves, {"x_tick_resid_dec": x_resid, "y_tick_resid": y_resid, "x_left_r_eta": float(x_left_val)}


def parse_fig19a_pdf(pdf_path: Path):
    raw = pdf_path.read_bytes()
    streams = []
    for m in re.finditer(rb"stream\r?\n(.*?)\r?\nendstream", raw, re.S):
        try:
            s = zlib.decompress(m.group(1)).decode("latin1")
        except Exception:
            continue
        if " re\nf" in s or " m\n" in s:
            streams.append(s)
    s = max(streams, key=len)

    color = "0 G"
    dash = "solid"
    cur = []
    paths = []
    for ln in s.splitlines():
        ln = ln.strip()
        if ln.endswith(" RG") or ln.endswith(" G"):
            color = ln
        elif ln.endswith(" d"):
            dash = ln
        elif re.match(r"^[0-9.\-]+\s+[0-9.\-]+\s+m$", ln):
            if cur:
                paths.append((color, dash, np.array(cur, dtype=float)))
            p = ln.split()
            cur = [(float(p[0]), float(p[1]))]
        elif re.match(r"^[0-9.\-]+\s+[0-9.\-]+\s+l$", ln):
            p = ln.split()
            cur.append((float(p[0]), float(p[1])))
        elif ln == "S":
            if cur:
                paths.append((color, dash, np.array(cur, dtype=float)))
                cur = []

    xticks = sorted(set(
        round(pts[0, 0], 2)
        for _, _, pts in paths
        if len(pts) == 2 and abs(pts[0, 0] - pts[1, 0]) < 1e-3
        and abs(pts[0, 1] - 552.0) < 2.0 and abs(pts[1, 1] - 552.0) > 30.0
    ))
    yticks = sorted(set(
        round(pts[0, 1], 2)
        for _, _, pts in paths
        if len(pts) == 2 and abs(pts[0, 1] - pts[1, 1]) < 1e-3
        and abs(pts[0, 0] - 940.5) < 2.0 and abs(pts[1, 0] - 940.5) > 30.0
    ))
    assert len(xticks) == 5 and len(yticks) == 7, (xticks, yticks)
    ax_x, bx_x = np.polyfit(xticks[1:], np.array([0.0, 1.0, 2.0, 3.0]), 1)
    x_resid = float(np.max(np.abs(ax_x * np.array(xticks[1:]) + bx_x - np.array([0.0, 1.0, 2.0, 3.0]))))
    y_ref = np.array([-0.12, -0.10, -0.05, 0.0, 0.05, 0.10, 0.12])
    ay_y, by_y = np.polyfit(yticks, y_ref, 1)
    y_resid = float(np.max(np.abs(ay_y * np.array(yticks) + by_y - y_ref)))
    assert x_resid < 1e-4 and y_resid < 1e-4, (x_resid, y_resid)

    long_curves = [(c, d, pts) for c, d, pts in paths if len(pts) >= 10]
    assert len(long_curves) == 16
    R_map = {"solid": 90, "[ 60 60 ] 0 d": 147, "[ 30 50 10 50 ] 0 d": 230, "[ 10 30 ] 0 d": 398}
    St_map = {"0 G": 0.3, "1 0 0 RG": 0.5, "0 0 1 RG": 1.0, "0 0.5 0 RG": 3.0}
    curves = {}
    for c, d, pts in long_curves:
        r_eta = 10.0 ** (ax_x * pts[:, 0] + bx_x)
        val = ay_y * pts[:, 1] + by_y
        order = np.argsort(r_eta)
        curves[(St_map[c], R_map[d])] = (r_eta[order], val[order])
    return curves, {"x_tick_resid_dec": x_resid, "y_tick_resid": y_resid}


def main():
    base_dir = Path(__file__).resolve().parent.parent
    ap = argparse.ArgumentParser()
    ap.add_argument("--fig-dir", type=Path, required=True, help="Directory containing arXiv:1507.07022 coeff_ratio_c2.pdf and coeff_ratio_c4.pdf")
    ap.add_argument("--out-csv", type=Path, default=base_dir / "data/ibc2016_fig25_c2c4.csv")
    ap.add_argument("--out-wrel-csv", type=Path, default=base_dir / "data/ibc2016_fig19_wrel_c2.csv")
    ap.add_argument("--out-json", type=Path, default=base_dir / "data/ibc2016_fig25_summary.json")
    args = ap.parse_args()

    c2_curves, cal_c2 = parse_fig25_pdf(args.fig_dir / "coeff_ratio_c2.pdf")
    c4_curves, cal_c4 = parse_fig25_pdf(args.fig_dir / "coeff_ratio_c4.pdf")

    with open(args.out_csv, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["harmonic", "St", "R_lambda", "r_over_eta", "coeff_ratio"])
        for harm, cdict in [("C2_over_C0", c2_curves), ("C4_over_C0", c4_curves)]:
            for St in [0.3, 0.5, 1.0, 3.0]:
                for R in [90, 147, 230, 398]:
                    r_arr, v_arr = cdict[(St, R)]
                    for rv, vv in zip(r_arr, v_arr):
                        w.writerow([harm, St, R, f"{rv:.6f}", f"{vv:.6f}"])

    cal_wrel = None
    wrel_pdf = args.fig_dir / "wrel_coeff_ratio_c2.pdf"
    if wrel_pdf.is_file():
        wrel_curves, cal_wrel = parse_fig19a_pdf(wrel_pdf)
        with open(args.out_wrel_csv, "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["St", "R_lambda", "r_over_eta", "C2_over_C0_wrel"])
            for St in [0.3, 0.5, 1.0, 3.0]:
                for R in [90, 147, 230, 398]:
                    r_arr, v_arr = wrel_curves[(St, R)]
                    for rv, vv in zip(r_arr, v_arr):
                        w.writerow([St, R, f"{rv:.6f}", f"{vv:.6f}"])

    summary = {
        "source": "Ireland, Bragg & Collins, J. Fluid Mech. 796, 659-711 (2016); arXiv:1507.07022, Fig. 25 & Fig. 19a (Fr = 0.052)",
        "calibration_c2": cal_c2,
        "calibration_c4": cal_c4,
        "calibration_fig19a_wrel_c2": cal_wrel,
        "n_curves_per_panel": 16,
    }
    with open(args.out_json, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"Extracted IBC16 Fig. 25 & 19a -> {args.out_csv}, {args.out_wrel_csv}")


if __name__ == "__main__":
    main()
