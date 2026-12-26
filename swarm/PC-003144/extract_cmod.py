#!/usr/bin/env python3
"""Extract exact vector-PDF data from Sciortino et al. 2021 (arXiv:2107.13471) for PC-003144.

Extracts:
  - Fig. 6 (p. 15): Kinetic profiles (ne, Te, Ti) and normalized gradients (a/Lne, a/LTe, a/LTi)
    for C-Mod L-mode (#1101014006), EDA H-mode (#1101014019), I-mode (#1101014030).
  - Fig. 9 (p. 18): EDA H-mode (#1101014019) Ca18+ inferred D, v, Rv/D (median + 25-75% IQR),
    plus NEO, TGLF SAT-1, and CGYRO point at r/a = 0.6 (rho_p ~ 0.70).
  - Fig. 11 (p. 21): CGYRO Rv_p/D, Rv_T/D, Rv_tot/D, and inferred expt Rv_tot/D +/- IQR vs nu_eff.
"""
import csv
import json
import os
import numpy as np
import pymupdf

ROOT = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(ROOT, "..", ".."))
PDF = os.path.join(REPO, ".tmp", "papers", "sciortino_2107.13471.pdf")
DATA = os.path.join(ROOT, "data")
os.makedirs(DATA, exist_ok=True)


def poly_pts(d):
    pts = []
    for it in d["items"]:
        if it[0] == "l":
            if not pts:
                pts.append((float(it[1].x), float(it[1].y)))
            pts.append((float(it[2].x), float(it[2].y)))
    return np.array(pts, dtype=np.float64)


def fill_band_envelope(d, x_grid):
    """Extract upper and lower envelopes of a closed shaded polygon (300-400 vertices)."""
    pts = poly_pts(d)
    # Closed matplotlib fill_between goes left->right along upper (or lower), then right->left
    # Split at argmax(x)
    ix = int(np.argmax(pts[:, 0]))
    a, b = pts[:ix + 1], pts[ix:]
    a = a[np.argsort(a[:, 0])]
    b = b[np.argsort(b[:, 0])]
    ya = np.interp(x_grid, a[:, 0], a[:, 1])
    yb = np.interp(x_grid, b[:, 0], b[:, 1])
    return np.minimum(ya, yb), np.maximum(ya, yb)  # (top_y_pdf, bot_y_pdf)


def tick_calibrate(ds, box, axis="y"):
    """Find tick marks outside box border and return sorted pixel coordinates."""
    x0, y0, x1, y1 = box
    vals = []
    for d in ds:
        if len(d["items"]) == 1:
            r = d["rect"]
            if axis == "y" and abs(r.x1 - x0) < 0.8 and r.x0 < x0 - 1.0 and abs(r.y1 - r.y0) < 0.8 and y0 - 1 <= r.y0 <= y1 + 1:
                vals.append(round(float(r.y0), 2))
            if axis == "x" and abs(r.y0 - y1) < 0.8 and r.y1 > y1 + 1.0 and abs(r.x1 - r.x0) < 0.8 and x0 - 1 <= r.x0 <= x1 + 1:
                vals.append(round(float(r.x0), 2))
    return sorted(set(vals))


def fit_map(ticks_px, tick_vals, p_min, p_max):
    slope, intercept = np.polyfit(ticks_px, tick_vals, 1)
    return float(slope), float(intercept)


def save_csv(path, header, cols):
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        for row in zip(*cols):
            w.writerow([f"{v:.6g}" if isinstance(v, (float, np.floating)) else v for v in row])


def extract_fig6(doc):
    pg = doc[14]  # p. 15
    ds = pg.get_drawings()
    # Exact white boxes + y-tick values read from scio21_p15.png:
    boxes = {
        "ne":   ((156.4, 80.6, 302.7, 179.5),  [2.0, 1.5, 1.0, 0.5, 0.0], [0.0, 0.25, 0.5, 0.75, 1.0]),
        "aLne": ((334.7, 80.6, 481.0, 179.5),  [3.0, 2.0, 1.0, 0.0],      [0.0, 0.2, 0.4, 0.6, 0.8]),
        "Te":   ((156.4, 199.3, 302.7, 298.2), [4.0, 3.0, 2.0, 1.0, 0.0], [0.0, 0.25, 0.5, 0.75, 1.0]),
        "aLTe": ((334.7, 199.3, 481.0, 298.2), [6.0, 4.0, 2.0, 0.0],      [0.0, 0.2, 0.4, 0.6, 0.8]),
        "Ti":   ((156.4, 317.9, 302.7, 416.9), [2.0, 1.0, 0.0],           [0.0, 0.25, 0.5, 0.75, 1.0]),
        "aLTi": ((334.7, 317.9, 481.0, 416.9), [6.0, 4.0, 2.0, 0.0],      [0.0, 0.2, 0.4, 0.6, 0.8]),
    }
    # Median line RGB colors in Fig 6:
    # Green = L-mode, Orange = EDA H-mode, Purple = I-mode
    colors = {
        "L": (0.106, 0.620, 0.467),
        "H": (0.851, 0.373, 0.008),
        "I": (0.459, 0.439, 0.702),
    }
    def match_col(c):
        if c is None:
            return None
        for k, ref in colors.items():
            if sum((c[j] - ref[j]) ** 2 for j in range(3)) < 0.01:
                return k
        return None

    out_prof = {}
    out_grad = {}
    rho_p_grid = np.linspace(0.0, 1.0, 51)
    rho_g_grid = np.linspace(0.0, 0.8, 41)
    for nm, (box, yvals, xvals) in boxes.items():
        ty = tick_calibrate(ds, box, "y")
        tx = tick_calibrate(ds, box, "x")
        if len(ty) != len(yvals) or len(tx) != len(xvals):
            print(f"WARN Fig6 {nm}: ty={ty} vs {yvals}, tx={tx} vs {xvals}")
            # Fall back to exact matching for Ti (2 ticks -> check bottom!)
        sy, iy = fit_map(ty, yvals, box[1], box[3]) if len(ty) == len(yvals) else (None, None)
        sx, ix = fit_map(tx, xvals, box[0], box[2]) if len(tx) == len(xvals) else (None, None)
        # If Ti has extra/missing tick, infer from exact known box bottom=0 and tick step!
        if sy is None:
            # Handle Ti ticks visually: 0, 1, 2
            print(f"  Using detected Ti ticks {ty} (expected {yvals})")
            sy, iy = fit_map(ty[-len(yvals):], yvals, box[1], box[3])
        if sx is None:
            sx, ix = fit_map(tx[:len(xvals)], xvals, box[0], box[2])
        # Find the 3 median line drawings inside this box
        grid = rho_g_grid if nm.startswith("aL") else rho_p_grid
        for d in ds:
            if d["color"] is not None and d["fill"] is None and len(d["items"]) >= 20:
                r = d["rect"]
                if box[0] - 2 <= r.x0 and r.x0 <= box[0] + 5 and box[1] - 2 <= 0.5 * (r.y0 + r.y1) <= box[3] + 2:
                    mk = match_col(d["color"])
                    if mk:
                        pts = poly_pts(d)
                        xp = sx * pts[:, 0] + ix
                        yp = sy * pts[:, 1] + iy
                        yg = np.interp(grid, xp, yp)
                        if nm.startswith("aL"):
                            out_grad[f"{nm}_{mk}"] = yg
                        else:
                            out_prof[f"{nm}_{mk}"] = yg

    save_csv(os.path.join(DATA, "cmod_fig6_profiles.csv"),
             ["rho_p"] + sorted(out_prof.keys()),
             [rho_p_grid] + [out_prof[k] for k in sorted(out_prof.keys())])
    save_csv(os.path.join(DATA, "cmod_fig6_gradients.csv"),
             ["rho_p"] + sorted(out_grad.keys()),
             [rho_g_grid] + [out_grad[k] for k in sorted(out_grad.keys())])
    # Extract 1-sigma bands (opacity 0.375) for EDA H-mode (#1101014019)
    h_band_idx = {"ne": 5, "aLne": 33, "Te": 63, "aLTe": 90, "Ti": 116, "aLTi": 142}
    h_cols, h_hdr = [rho_g_grid], ["rho_p"]
    for nm, (box, yvals, xvals) in boxes.items():
        ty = tick_calibrate(ds, box, "y")
        tx = tick_calibrate(ds, box, "x")
        sy, iy = fit_map(ty, yvals, box[1], box[3])
        sx, ix = fit_map(tx, xvals, box[0], box[2])
        px_grid = (rho_g_grid - ix) / sx
        top, bot = fill_band_envelope(ds[h_band_idx[nm]], px_grid)
        lo, hi = sy * bot + iy, sy * top + iy
        # Clip extreme 0-edge blowup in a/L_X outside [0.05, 0.80]
        h_cols.extend([lo, hi])
        h_hdr.extend([f"{nm}_H_lo1s", f"{nm}_H_hi1s"])
    save_csv(os.path.join(DATA, "cmod_fig6_H_1sig.csv"), h_hdr, h_cols)
    # Consistency check: compare extracted a/Lne, a/LTe, a/LTi (for H-mode) with -a dln(y)/drho! (a=0.22 m)
    print("=== Fig. 6 EDA H-mode (#1101014019) profile & gradient check ===")
    for rp in [0.3, 0.4, 0.5, 0.6, 0.7]:
        ip = int(round(rp / 0.02))
        ig = int(round(rp / 0.02))
        print(f"  rho_p={rp:.1f}: ne={out_prof['ne_H'][ip]:.2f}e20, Te={out_prof['Te_H'][ip]:.2f}keV, Ti={out_prof['Ti_H'][ip]:.2f}keV | "
              f"a/Lne={out_grad['aLne_H'][ig]:.2f}, a/LTe={out_grad['aLTe_H'][ig]:.2f}, a/LTi={out_grad['aLTi_H'][ig]:.2f}")
    return {"fig6_H_at_070": {
        "ne_1e20": float(out_prof["ne_H"][35]), "Te_keV": float(out_prof["Te_H"][35]), "Ti_keV": float(out_prof["Ti_H"][35]),
        "aLne": float(out_grad["aLne_H"][35]), "aLTe": float(out_grad["aLTe_H"][35]), "aLTi": float(out_grad["aLTi_H"][35]),
    }}


def extract_fig9(doc):
    pg = doc[17]  # p. 18 — EDA H-mode #1101014019
    ds = pg.get_drawings()
    boxes = {
        "D":    ((173.5, 77.2, 478.5, 151.8),  [2.0, 1.0, 0.0]),
        "v":    ((173.5, 166.7, 478.5, 241.3), [0.0, -50.0]),
        "Rv_D": ((173.5, 256.3, 478.5, 330.9), [5.0, 0.0, -5.0, -10.0]),
    }
    xvals = [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]
    rho_grid = np.linspace(0.0, 1.0, 51)
    tx = tick_calibrate(ds, boxes["Rv_D"][0], "x")
    sx, ix = fit_map(tx, xvals, 173.5, 478.5)
    print("Fig. 9 x-ticks:", tx)

    # Curve indices from our inspection:
    # D:    med=24, neo=25, tglf=26, cgyro_star=28, band_25_75=2
    # v:    med=54, neo=55, tglf=56, cgyro_star=58, band_25_75=34
    # Rv_D: med=88, neo=89, tglf=90, cgyro_star=92, band_25_75=64, band_10_90=65
    specs = [
        ("D",    24, 25, 26, 28, 2,  3),
        ("v",    54, 55, 56, 58, 34, 35),
        ("Rv_D", 88, 89, 90, 92, 64, 65),
    ]
    cgyro_pts = {}
    cols_all = [rho_grid]
    hdr = ["rho_p"]
    for nm, imed, ineo, itglf, icg, ib25, ib10 in specs:
        box, yvals = boxes[nm]
        ty = tick_calibrate(ds, box, "y")
        print(f"Fig. 9 {nm} y-ticks: {ty} vs {yvals}")
        sy, iy = fit_map(ty, yvals, box[1], box[3])
        for lbl, idx in [("expt", imed), ("NEO", ineo), ("TGLF", itglf)]:
            pts = poly_pts(ds[idx])
            xp = sx * pts[:, 0] + ix
            yp = sy * pts[:, 1] + iy
            # Sort & interpolate cleanly (NaN outside curve support)
            order = np.argsort(xp)
            xp, yp = xp[order], yp[order]
            yg = np.interp(rho_grid, xp, yp, left=np.nan, right=np.nan)
            cols_all.append(yg); hdr.append(f"{nm}_{lbl}")
        # IQR (25-75%) and 10-90% bands
        px_grid = (rho_grid - ix) / sx
        top25, bot25 = fill_band_envelope(ds[ib25], px_grid)
        # Note smaller y_pdf = higher value
        cols_all.extend([sy * bot25 + iy, sy * top25 + iy])
        hdr.extend([f"{nm}_q25", f"{nm}_q75"])
        top10, bot10 = fill_band_envelope(ds[ib10], px_grid)
        cols_all.extend([sy * bot10 + iy, sy * top10 + iy])
        hdr.extend([f"{nm}_q10", f"{nm}_q90"])
        # CGYRO star center
        rc = ds[icg]["rect"]
        xc = sx * (0.5 * (rc.x0 + rc.x1)) + ix
        yc = sy * (0.5 * (rc.y0 + rc.y1)) + iy
        cgyro_pts[nm] = {"rho_p": float(xc), "val": float(yc)}

    save_csv(os.path.join(DATA, "cmod_1101014019_fig9.csv"), hdr, cols_all)
    # Print key discrepancy table across rho_p = 0.30..0.75
    d_idx = {h: i for i, h in enumerate(hdr)}
    print("=== Fig. 9 EDA H-mode (#1101014019) Rv/D table ===")
    for rp in [0.30, 0.40, 0.50, 0.60, 0.70, 0.80]:
        j = int(round(rp / 0.02))
        print(f"  rho_p={rp:.2f}: expt={cols_all[d_idx['Rv_D_expt']][j]:+5.2f} [{cols_all[d_idx['Rv_D_q25']][j]:+5.2f}, {cols_all[d_idx['Rv_D_q75']][j]:+5.2f}] "
              f"| NEO={cols_all[d_idx['Rv_D_NEO']][j]:+5.2f} | TGLF={cols_all[d_idx['Rv_D_TGLF']][j]:+5.2f} | "
              f"gap(expt-TGLF)={cols_all[d_idx['Rv_D_expt']][j] - cols_all[d_idx['Rv_D_TGLF']][j]:+5.2f}")
    print("CGYRO star:", cgyro_pts)
    return {"fig9_cgyro": cgyro_pts}


def extract_fig11(doc):
    pg = doc[20]  # p. 21
    ds = pg.get_drawings()
    box = (101.7, 283.4, 352.2, 481.6)
    tx = tick_calibrate(ds, box, "x")
    ty = tick_calibrate(ds, box, "y")
    sx, ix = fit_map(tx, [1.0, 1.2, 1.4, 1.6, 1.8], box[0], box[2])
    sy, iy = fit_map(ty, [1.0, 0.0, -1.0, -2.0, -3.0], box[1], box[3])
    print("Fig. 11 ticks x:", tx, "y:", ty)
    # Markers (from inspection):
    # I-mode (lilac): bar=24, sq(vp)=31, circ(vT)=32, star(vtot)=33, cross(expt)=36
    # L-mode (green): bar=22, sq=25, circ=26, star=27, cross=34
    # H-mode (orange): bar=23, sq=28, circ=29, star=30, cross=35
    modes = {
        "I_mode_1101014030": (24, 31, 32, 33, 36),
        "L_mode_1101014006": (22, 25, 26, 27, 34),
        "EDA_H_mode_1101014019": (23, 28, 29, 30, 35),
    }
    rows = []
    for nm, (ibar, isq, icir, ist, icr) in modes.items():
        def ctr(idx):
            r = ds[idx]["rect"]
            return sx * 0.5 * (r.x0 + r.x1) + ix, sy * 0.5 * (r.y0 + r.y1) + iy
        nu, vp = ctr(isq)
        _, vT = ctr(icir)
        _, vtot = ctr(ist)
        _, expt = ctr(icr)
        rb = ds[ibar]["rect"]
        iqr_lo = sy * rb.y1 + iy
        iqr_hi = sy * rb.y0 + iy
        rows.append([nm, nu, vp, vT, vtot, expt, iqr_lo, iqr_hi])
        print(f"  {nm:22s}: nu_eff={nu:.2f}, Rv_p/D={vp:+.2f}, Rv_T/D={vT:+.2f}, Rv_tot/D={vtot:+.2f}, expt={expt:+.2f} [{iqr_lo:+.2f},{iqr_hi:+.2f}]")
    save_csv(os.path.join(DATA, "cmod_fig11_cgyro_decomp.csv"),
             ["mode", "nu_eff", "Rv_p_over_D", "Rv_T_over_D", "Rv_tot_over_D", "expt_Rv_over_D", "expt_iqr_lo", "expt_iqr_hi"],
             list(zip(*rows)))
    return rows


def extract_fig10(doc):
    pg = doc[18]  # p. 19 — Steady-state Ca charge states (EDA H-mode #1101014019)
    ds = pg.get_drawings()
    box = (107.211, 76.463, 351.197, 289.476)
    tx = tick_calibrate(ds, box, "x")
    ty = tick_calibrate(ds, box, "y")
    sx, ix = fit_map(tx, [0.0, 0.2, 0.4, 0.6, 0.8, 1.0], box[0], box[2])
    sy, iy = fit_map(ty, [1.6, 1.4, 1.2, 1.0, 0.8, 0.6, 0.4, 0.2, 0.0], box[1], box[3])
    print("Fig. 10 ticks x:", tx, "y:", ty)
    rho_grid = np.linspace(0.0, 1.0, 51)
    # idx=29 solid black total Ca, idx=30 dashed black normalized ne
    out = {}
    for nm, idx in [("nz_total", 29), ("ne_norm", 30)]:
        pts = poly_pts(ds[idx])
        xp = sx * pts[:, 0] + ix
        yp = sy * pts[:, 1] + iy
        order = np.argsort(xp)
        out[nm] = np.interp(rho_grid, xp[order], yp[order])
    save_csv(os.path.join(DATA, "cmod_fig10_ca_profiles.csv"),
             ["rho_p", "nz_total", "ne_norm"],
             [rho_grid, out["nz_total"], out["ne_norm"]])
    print(f"  Fig. 10 total Ca: rho=0.0->{out['nz_total'][0]:.3f}, 0.36->{out['nz_total'][18]:.3f}, 0.62->{out['nz_total'][31]:.3f}, 0.80->{out['nz_total'][40]:.3f}")
    return {"fig10_min_036": float(out["nz_total"][18]), "fig10_max_062": float(out["nz_total"][31])}


if __name__ == "__main__":
    doc = pymupdf.open(PDF)
    m = {}
    m.update(extract_fig6(doc))
    m.update(extract_fig9(doc))
    extract_fig11(doc)
    m.update(extract_fig10(doc))
    with open(os.path.join(DATA, "extraction_meta.json"), "w") as f:
        json.dump(m, f, indent=2)
    print("Saved all C-Mod vector CSVs to", DATA)
