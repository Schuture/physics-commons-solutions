#!/usr/bin/env python3
"""Extract exact vector-graphics data points from arXiv:2607.01116 PDF figures.

Parses the decompressed PDF content streams of:
  - compareanalysisorders.pdf  (6 masses x 3 analysis orders: CSI, SCI, SIC)
  - final_comparison.pdf       (6 final interpolation points + combined band)
  - SICcontm{1,4,6}*.pdf       (3 lattice spacings B64, C80, D96 for SIC at M_I=1.97,3.12,4.33 GeV)

Also validates the extracted linear-a^2 WLS continuum fits of SICcont against
compareanalysisorders.pdf, and verifies Eq. (22) (pi/4 * X_0) and barGamma(1).

Usage:
  OMP_NUM_THREADS=1 python3 extract_etmc_2607.py <path_to_2607_01116_dir> [output_json]
"""
import json
import math
import os
import re
import sys
import zlib
import numpy as np


M_I_TAB = [1.9674, 2.2790, 2.6570, 3.1170, 3.6713, 4.3330]
M_I_ERR = [0.0012, 0.0022, 0.0034, 0.0049, 0.0074, 0.0120]
M_F_TAB = [0.72216, 0.83545, 0.97457, 1.14308, 1.34744, 1.59540]
M_F_ERR = [0.00058, 0.00063, 0.00065, 0.00068, 0.00074, 0.00120]

# ETMC ensembles from Table I of arXiv:2607.01116
ENSEMBLES = {
    "B64": {"L_a": 64, "a_fm": 0.07948, "a_err": 0.00011, "L_fm": 5.09, "status": "completed"},
    "C80": {"L_a": 80, "a_fm": 0.06819, "a_err": 0.00014, "L_fm": 5.46, "status": "completed"},
    "D96": {"L_a": 96, "a_fm": 0.056850, "a_err": 0.000090, "L_fm": 5.46, "status": "completed"},
    "E112": {"L_a": 112, "a_fm": 0.04892, "a_err": 0.00011, "L_fm": 5.48, "status": "ongoing"},
    "B48": {"L_a": 48, "a_fm": 0.07948, "a_err": 0.00011, "L_fm": 3.82, "status": "planned"},
    "B96": {"L_a": 96, "a_fm": 0.07948, "a_err": 0.00011, "L_fm": 7.63, "status": "planned"},
}

M_BS_PHYS = 5.36692
M_DS_PHYS = 1.96835
R_IF_PHYS = 0.36676  # Eq. (11) of 2607.01116: 0.36676(1)
HBAR_C = 0.1973269804  # GeV * fm
GF = 1.1663788e-5  # GeV^-2
S_EW_ETMC = 1.023


def extract_streams(pdf_path: str) -> str:
    data = open(pdf_path, "rb").read()
    parts = []
    for s in re.findall(rb"stream\r?\n(.*?)\r?\nendstream", data, re.S):
        if s[:2] in (b"\x78\x9c", b"\x78\x01", b"\x78\xda"):
            try:
                parts.append(zlib.decompress(s).decode("latin1", errors="ignore"))
            except Exception:
                pass
    return "\n".join(parts)


def parse_compare_analysis_orders(pdf_path: str) -> dict:
    txt = extract_streams(pdf_path)
    # Axis tick marks identified along bottom (y=32.39893) and left (x=32.39893) frame edges
    xt = sorted(set(
        round(float(m.group(1)), 5)
        for m in re.finditer(r"([\d\.]+)\s+([\d\.]+)\s+m\s+([\d\.]+)\s+([\d\.]+)\s+l", txt)
        if abs(float(m.group(1)) - float(m.group(3))) < 0.01
        and abs(float(m.group(2)) - 32.39893) < 0.02
        and 1.0 < abs(float(m.group(4)) - float(m.group(2))) < 10.0
    ))
    yt = sorted(set(
        round(float(m.group(2)), 5)
        for m in re.finditer(r"([\d\.]+)\s+([\d\.]+)\s+m\s+([\d\.]+)\s+([\d\.]+)\s+l", txt)
        if abs(float(m.group(2)) - float(m.group(4))) < 0.01
        and abs(float(m.group(1)) - 32.39893) < 0.02
        and 1.0 < abs(float(m.group(3)) - float(m.group(1))) < 10.0
    ))
    xv = np.array([2.0, 2.5, 3.0, 3.5, 4.0, 4.5])
    yv = np.array([0.10, 0.15, 0.20])
    mx, bx = np.polyfit(xt, xv, 1)
    my, by = np.polyfit(yt, yv, 1)
    x_res = float(np.max(np.abs(mx * np.array(xt) + bx - xv)))
    y_res = float(np.max(np.abs(my * np.array(yt) + by - yv)))
    assert x_res < 1e-4 and y_res < 1e-5, (x_res, y_res)

    cmap = {
        "0.23529 0.70589 0.29413": "CSI",
        "0.26276 0.38824 0.84706": "SCI",
        "0.90196 0.09804 0.29413": "SIC",
    }
    # Match every colored vertical error-bar segment (including the first clipped block of CSI n=0)
    ebars = {"CSI": {}, "SCI": {}, "SIC": {}}
    # Also scan specifically for clipped block combining CSI n=0 marker + upper bar
    for col_str, col in cmap.items():
        for m in re.finditer(
            re.escape(col_str) + r" RG\s+[\d\.]+ w\s+1 j\s+1 J\s+([\d\.]+)\s+([\d\.]+)\s+m\s+([\d\.]+)\s+([\d\.]+)\s+l\s+S",
            txt,
        ):
            x1, y1, x2, y2 = map(float, m.groups())
            if abs(x1 - x2) < 0.01 and abs(y2 - y1) > 0.5 and x1 > 50:
                ebars[col].setdefault(round(x1, 3), []).append((y1, y2))

    # For CSI n=0 check if the upper error bar sits in the block right before lower bar
    if len(ebars["CSI"][sorted(ebars["CSI"])[0]]) < 2:
        # Directly parse exact center/upper/lower via regex ignoring RG spacing
        for m in re.finditer(r"56\.80771\s+([\d\.]+)\s+m\s+56\.80771\s+([\d\.]+)\s+l", txt):
            y1, y2 = map(float, m.groups())
            if abs(y2 - y1) > 0.5:
                ebars["CSI"].setdefault(56.808, [])
                if (y1, y2) not in ebars["CSI"][56.808]:
                    ebars["CSI"][56.808].append((y1, y2))

    orders = {}
    for col in ["CSI", "SCI", "SIC"]:
        keys = sorted(ebars[col].keys())
        assert len(keys) == 6, (col, keys)
        rows = []
        for idx, k in enumerate(keys):
            segs = ebars[col][k]
            assert len(segs) == 2, (col, idx, segs)
            yc = segs[0][0]
            assert abs(segs[1][0] - yc) < 0.02, (col, idx, segs)
            y_hi = max(s[1] for s in segs)
            y_lo = min(s[1] for s in segs)
            val = yc * my + by
            err_hi = (y_hi - yc) * my
            err_lo = (yc - y_lo) * my
            rows.append({
                "idx": idx,
                "M_I": M_I_TAB[idx],
                "M_I_err": M_I_ERR[idx],
                "M_F": M_F_TAB[idx],
                "M_F_err": M_F_ERR[idx],
                "x": M_BS_PHYS / M_I_TAB[idx],
                "M_I_plot": round(k * mx + bx, 4),
                "Gamma_hat": round(val, 6),
                "err_hi": round(err_hi, 6),
                "err_lo": round(err_lo, 6),
                "err": round(0.5 * (err_hi + err_lo), 6),
            })
        orders[col] = rows
    return {"x_tick_residual_GeV": x_res, "y_tick_residual": y_res, "orders": orders}


def parse_final_comparison(pdf_path: str) -> dict:
    txt = extract_streams(pdf_path)
    # y ticks: 0.15 -> 39.6, 0.16 -> 82.246154
    fmy = 0.01 / (82.246154 - 39.6)
    fby = 0.15 - fmy * 39.6
    # Green band
    m_band = re.search(r"72\s+([\d\.]+)\s+m\s+72\s+([\d\.]+)\s+l\s+220\.8", txt)
    band_lo = float(m_band.group(1)) * fmy + fby
    band_hi = float(m_band.group(2)) * fmy + fby
    fit_pts, gp_pts = [], []
    for m in re.finditer(r"0 0 1 RG.*?([\d\.]+)\s+([\d\.]+)\s+m\s+([\d\.]+)\s+([\d\.]+)\s+l", txt, re.S):
        x1, y1, x2, y2 = map(float, m.groups())
        if abs(x1 - x2) < 0.01 and abs(y2 - y1) > 10 and max(y1, y2) < 316.8:
            fit_pts.append((x1, 0.5 * (y1 + y2) * fmy + fby, 0.5 * abs(y2 - y1) * fmy))
    for m in re.finditer(r"1 0 0 RG.*?([\d\.]+)\s+([\d\.]+)\s+m\s+([\d\.]+)\s+([\d\.]+)\s+l", txt, re.S):
        x1, y1, x2, y2 = map(float, m.groups())
        if abs(x1 - x2) < 0.01 and abs(y2 - y1) > 10 and max(y1, y2) < 316.8:
            gp_pts.append((x1, 0.5 * (y1 + y2) * fmy + fby, 0.5 * abs(y2 - y1) * fmy))
    fit_pts = sorted(fit_pts, key=lambda t: t[0])[:3]
    gp_pts = sorted(gp_pts, key=lambda t: t[0])[:3]
    labels = ["CSI", "SCI", "SIC"]
    return {
        "combined_band": {"val": round(0.5 * (band_lo + band_hi), 6), "err": round(0.5 * (band_hi - band_lo), 6)},
        "fitting_function_n3_mu_half": {lbl: {"val": round(p[1], 6), "err": round(p[2], 6)} for lbl, p in zip(labels, fit_pts)},
        "gp_n3_nll_opt": {lbl: {"val": round(p[1], 6), "err": round(p[2], 6)} for lbl, p in zip(labels, gp_pts)},
    }


def parse_sic_continuum(dir_path: str) -> dict:
    specs = [
        ("n0", 1.9674, "SICcontm1iz3noxaxhist.pdf", [0.080, 0.085, 0.090, 0.095, 0.100], 0.717),
        ("n3", 3.1170, "SICcontm4iz3noxaxhist.pdf", [0.12, 0.13, 0.14, 0.15, 0.16, 0.17], 0.717),
        ("n5", 4.3330, "SICcontm6iz3hist.pdf", [0.12, 0.14, 0.16, 0.18, 0.20, 0.22, 0.24], 32.39893),
    ]
    out = {}
    for key, mi, fn, yv_ticks, xbase in specs:
        txt = extract_streams(os.path.join(dir_path, fn))
        xt = sorted(set(
            round(float(m.group(1)), 4)
            for m in re.finditer(r"([\d\.]+)\s+([\d\.]+)\s+m\s+([\d\.]+)\s+([\d\.]+)\s+l", txt)
            if abs(float(m.group(1)) - float(m.group(3))) < 0.01
            and abs(float(m.group(2)) - xbase) < 0.1
            and 1.5 < abs(float(m.group(4)) - float(m.group(2))) < 5.0
            and float(m.group(1)) > 70
        ))
        yt = sorted(set(
            round(float(m.group(2)), 4)
            for m in re.finditer(r"([\d\.]+)\s+([\d\.]+)\s+m\s+([\d\.]+)\s+([\d\.]+)\s+l", txt)
            if abs(float(m.group(2)) - float(m.group(4))) < 0.01
            and abs(float(m.group(1)) - 71.0) < 5.0
            and 1.5 < abs(float(m.group(3)) - float(m.group(1))) < 5.0
            and float(m.group(2)) > 5
        ))
        xv = np.array([0.000, 0.001, 0.002, 0.003, 0.004, 0.005, 0.006])
        mx, bx = np.polyfit(xt, xv, 1)
        my, by = np.polyfit(yt, np.array(yv_ticks), 1)
        pts = {}
        for blk in txt.split("\nQ \n"):
            ps = [(float(a), float(b)) for a, b in re.findall(r"([\d\.]+)\s+([\d\.]+)\s+[ml]", blk)]
            if len(ps) == 2 and abs(ps[0][0] - ps[1][0]) < 0.01 and 1.0 < abs(ps[0][1] - ps[1][1]) < 90:
                x = ps[0][0] * mx + bx
                if 0.002 <= x <= 0.0068:
                    pts.setdefault(round(x, 5), []).append((ps[0][1] * my + by, ps[1][1] * my + by))
        ens_map = [("D96", 0.056850), ("C80", 0.06819), ("B64", 0.07948)]
        valid_keys = [pk for pk in sorted(pts) if len(pts[pk]) >= 2]
        assert len(valid_keys) == 3, (key, valid_keys, pts)
        rows = []
        for (ename, afm), pk in zip(ens_map, valid_keys):
            segs = pts[pk]
            yc = segs[0][0]
            ys = [s[1] for s in segs]
            err = 0.5 * (max(ys) - min(ys))
            rows.append({
                "ensemble": ename,
                "a_fm": afm,
                "a2_fm2": round(afm**2, 7),
                "a2_plot": pk,
                "aM_I": round(afm * mi / HBAR_C, 4),
                "aM_I_sq": round((afm * mi / HBAR_C) ** 2, 4),
                "Gamma_hat": round(float(yc), 6),
                "err": round(float(err), 6),
            })
        out[key] = {"M_I": mi, "points": rows}
    return out


def main():
    src_dir = sys.argv[1]
    out_path = sys.argv[2] if len(sys.argv) > 2 else "data/etmc_2607_extracted.json"
    os.makedirs(os.path.dirname(out_path) or ".", exist_ok=True)

    comp = parse_compare_analysis_orders(os.path.join(src_dir, "compareanalysisorders.pdf"))
    fin = parse_final_comparison(os.path.join(src_dir, "final_comparison.pdf"))
    sic_c = parse_sic_continuum(src_dir)

    # Cross-check WLS linear-a^2 fit of SICcont against compareanalysisorders.pdf SIC
    checks = {}
    for key, idx in [("n0", 0), ("n3", 3), ("n5", 5)]:
        rows = sic_c[key]["points"]
        a2 = np.array([r["a2_fm2"] for r in rows])
        y = np.array([r["Gamma_hat"] for r in rows])
        e = np.array([r["err"] for r in rows])
        w = 1.0 / e**2
        S, Sx, Sxx = np.sum(w), np.sum(w * a2), np.sum(w * a2**2)
        Sy, Sxy = np.sum(w * y), np.sum(w * a2 * y)
        det = S * Sxx - Sx**2
        y0 = float((Sxx * Sy - Sx * Sxy) / det)
        s0 = float(math.sqrt(Sxx / det))
        ref = comp["orders"]["SIC"][idx]["Gamma_hat"]
        ref_e = comp["orders"]["SIC"][idx]["err"]
        checks[key] = {
            "wls_y0": round(y0, 6),
            "wls_err": round(s0, 6),
            "compare_plot_y0": ref,
            "compare_plot_err": ref_e,
            "diff_y0": round(y0 - ref, 6),
        }

    # Check static-limit anchor Eq. (22) and barGamma(1)
    r = R_IF_PHYS
    X0 = 1 - 8 * r**2 + 8 * r**6 - r**8 - 24 * r**4 * math.log(r)
    gbar1 = M_BS_PHYS**5 * GF**2 * S_EW_ETMC / (48 * math.pi**4)

    payload = {
        "source": "arXiv:2607.01116 (ETMC, July 2026) vector PDF content streams",
        "constants": {
            "M_Bs_GeV": M_BS_PHYS,
            "M_Ds_GeV": M_DS_PHYS,
            "r_IF_phys": R_IF_PHYS,
            "X0_tree": round(X0, 8),
            "Gamma_hat_static": round(math.pi / 4 * X0, 8),
            "Gamma_hat_static_paper_Eq22": 0.29737,
            "barGamma_1_GeV": gbar1,
            "S_EW": S_EW_ETMC,
            "GF_GeV2": GF,
        },
        "ensembles": ENSEMBLES,
        "compareanalysisorders": comp,
        "final_comparison": fin,
        "sic_continuum_3pts": sic_c,
        "sic_wls_cross_check": checks,
    }
    with open(out_path, "w") as f:
        json.dump(payload, f, indent=2)

    print(f"Wrote {out_path}")
    print("Static limit: pi/4 * X0 =", round(math.pi / 4 * X0, 7), "(paper Eq.22: 0.29737(2))")
    print("barGamma(1) =", f"{gbar1:.6e} GeV", "(paper: 1.325e-10 GeV)")
    print("Cross-check SICcont WLS vs compareanalysisorders.pdf:")
    for k, v in checks.items():
        print(f"  {k}: wls={v['wls_y0']:.5f}({int(round(v['wls_err']*1e5))}) vs plot={v['compare_plot_y0']:.5f}({int(round(v['compare_plot_err']*1e5))})  diff={v['diff_y0']:+.5f}")
    print("Final comparison combined band:", fin["combined_band"])
    print("  fit n=3 mu=M_I/2:", fin["fitting_function_n3_mu_half"])
    print("  GP  n=3 NLL-opt :", fin["gp_n3_nll_opt"])


if __name__ == "__main__":
    main()
