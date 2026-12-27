#!/usr/bin/env python3
"""
Audit script extracting the 1D marginalized posterior curve of log10(phi_i / M_P)
from the vector PDF of Fig. 7 (corner_Higgs.pdf) of Gialamas et al. (2025, arXiv:2506.21542).
Requires pymupdf and the arXiv source PDF path as argv[1].
"""
import json
import math
import os
import sys
import numpy as np
import pymupdf


def main():
    pdf_path = sys.argv[1] if len(sys.argv) > 1 else "corner_Higgs.pdf"
    doc = pymupdf.open(pdf_path)
    p = doc[0]
    drawings = p.get_drawings()

    # Axis ticks along row 7 bottom for col 7 (log10 phi_i / M_p): [-20, -15, -10, -5]
    ticks = sorted(
        set(
            round(d["rect"].x0, 2)
            for d in drawings
            if d["rect"].width < 1.5
            and 3 < d["rect"].height < 12
            and 881 < d["rect"].x0 < 1021
            and 980 < d["rect"].y0 < 995
        )
    )
    assert len(ticks) >= 4, f"Expected >=4 ticks, got {ticks}"
    t_arr = np.array(ticks[:4])
    v_arr = np.array([-20.0, -15.0, -10.0, -5.0])
    slope, intercept = np.polyfit(t_arr, v_arr, 1)
    resid = float(np.max(np.abs(slope * t_arr + intercept - v_arr)))

    # Extract the gold 1D posterior line inside box [881, 1021] x [846, 987]
    candidates = []
    for d in drawings:
        r = d["rect"]
        col = d.get("color")
        if (
            881 <= r.x0
            and r.x1 <= 1021
            and 846 <= r.y0
            and r.y1 <= 987
            and (r.x1 - r.x0) > 60
            and col
            and col[0] > 0.8
            and col[1] > 0.6
        ):
            pts = [(it[1].x, it[1].y) for it in d["items"] if it[0] == "l"]
            pts.append((d["items"][-1][2].x, d["items"][-1][2].y))
            candidates.append(np.array(pts))
    assert len(candidates) == 1, f"Expected 1 curve, got {len(candidates)}"
    pts = candidates[0]
    xs = slope * pts[:, 0] + intercept
    ys = 986.1 - pts[:, 1]
    ux, ui = np.unique(xs, return_index=True)
    uy = np.maximum(ys[ui], 0.0)
    nz = uy > 0.01
    i0 = int(np.argmax(nz))
    i1 = len(uy) - int(np.argmax(nz[::-1]))
    ux2, uy2 = ux[i0:i1], uy[i0:i1]

    # Equal-tail 95% CI
    cdf = np.cumsum(0.5 * (uy2[:-1] + uy2[1:]) * np.diff(ux2))
    cdf = np.concatenate([[0.0], cdf / cdf[-1]])
    q025, q50, q975 = [float(v) for v in np.interp([0.025, 0.5, 0.975], cdf, ux2)]

    # HPD 95% CI
    xg = np.linspace(ux2[0], ux2[-1], 8000)
    yg = np.interp(xg, ux2, uy2)
    yg /= np.trapezoid(yg, xg)
    ysort = np.sort(yg)[::-1]
    cs = np.cumsum(ysort) * (xg[1] - xg[0])
    thr = ysort[np.searchsorted(cs, 0.95)]
    in_hpd = xg[yg >= thr]
    hpd_lo, hpd_hi = float(in_hpd.min()), float(in_hpd.max())

    # 2D panel (row 7, col 5: -m^2/H0^2 vs log10 phi_i/M_p) bounds
    out = {
        "source_pdf": os.path.basename(pdf_path),
        "tick_x_pts": ticks[:4],
        "tick_values": v_arr.tolist(),
        "linear_fit_max_resid_dex": resid,
        "n_curve_pts": int(len(ux2)),
        "log10_phi_i_support": [float(ux2[0]), float(ux2[-1])],
        "log10_phi_i_peak": float(ux2[int(np.argmax(uy2))]),
        "log10_phi_i_median": q50,
        "log10_phi_i_95_eqtail": [q025, q975],
        "log10_phi_i_95_HPD": [hpd_lo, hpd_hi],
        "times_ln10_95_eqtail": [q025 * math.log(10), q975 * math.log(10)],
        "times_ln10_95_HPD": [hpd_lo * math.log(10), hpd_hi * math.log(10)],
        "paper_text_claimed_log10_bf": -46.1,
        "paper_text_claimed_log10_95CI": [-51.5, -13.3],
        "paper_text_divided_by_ln10_bf": -46.1 / math.log(10),
        "paper_text_divided_by_ln10_95CI": [-51.5 / math.log(10), -13.3 / math.log(10)],
    }
    print(json.dumps(out, indent=2))
    out_file = os.path.join(os.path.dirname(os.path.abspath(__file__)), "fig7_audit.json")
    with open(out_file, "w") as f:
        json.dump(out, f, indent=2)


if __name__ == "__main__":
    main()
