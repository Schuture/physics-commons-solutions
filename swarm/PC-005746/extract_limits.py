#!/usr/bin/env python3
"""Extract vector polyline limits and printed table limits from open arXiv PDFs.

Sources (set RPV_PDF_DIR to the directory containing these papers, or pass --fetch):
  - 2012.01581.pdf (CMS displaced dijets, 132 fb^-1, Fig. 7, p. 21)
  - 2502.06694.pdf (ATLAS HSCP dE/dx + ToF, 140 fb^-1, Fig. 13a, p. 29)
  - 2410.09164.pdf (CMS HSCP dE/dx, 101 fb^-1, Fig. 6 right, p. 15)
  - 1806.00843.pdf (CMS scouting + high-mass dijet, Tables 1 & 2, pp. 17-18)
  - 1911.03947.pdf (CMS high-mass dijet, 137 fb^-1, Fig. 6 upper-left, p. 15)
  - 1804.03496.pdf (ATLAS TLA low-mass dijet, 3.6 & 29.3 fb^-1, Fig. 6, p. 9)
  - 2206.09997.pdf (CMS nonresonant pair-produced dijets, 138 fb^-1, Fig. 12, p. 19)

Outputs:
  - data/extracted_limits.json
  - <RPV_PDF_DIR>/overlays/*.png (visual check overlays)
"""
import argparse
import json
from pathlib import Path
import os
import re
import numpy as np
import pymupdf
from PIL import Image, ImageDraw

HERE = Path(__file__).resolve().parent
PDF_DIR = Path(os.environ.get("RPV_PDF_DIR", "papers"))
OUT_JSON = HERE / "data" / "extracted_limits.json"
OVERLAY_DIR = PDF_DIR / "overlays"


def fetch_papers():
    """Explicit, optional download. Do not replace existing user files."""
    import hashlib
    import urllib.request

    sources = json.loads((HERE / "data" / "sources.json").read_text())
    PDF_DIR.mkdir(parents=True, exist_ok=True)
    for group in ("papers", "standalone_figures"):
        for filename, ref in sources[group].items():
            path = PDF_DIR / filename
            if path.exists():
                pdf = path.read_bytes()
            else:
                print("Fetching", ref["url"], flush=True)
                with urllib.request.urlopen(ref["url"], timeout=60) as response:
                    pdf = response.read()
            if hashlib.sha256(pdf).hexdigest() != ref["sha256"]:
                raise ValueError(f"Unexpected PDF digest for {filename}. Check the version in data/sources.json.")
            if not path.exists():
                path.write_bytes(pdf)


def standalone_fig7_check(fig):
    """Compare the two key curves with CMS standalone 90-degree rotated PDFs.

    Use the long-axis ticks of the standalone files, independent of the paper
    page coordinates. The mass and lifetime curves are solid green and solid
    magenta respectively. This is a digitization check on the same CMS data.
    """
    for panel, target, reference in [
        ("a", (1., 0., 1.), fig["left_vs_ctau"]["m1000"]["obs"]),
        ("b", (0., .6, 0.), fig["right_vs_mass"]["ct30"]["obs"]),
    ]:
        with pymupdf.open(PDF_DIR / f"Fig7-{panel}.pdf") as doc:
            paths = doc[0].get_drawings()
        marks = [p["rect"] for p in paths if len(p["items"]) == 1]
        # The page coordinates are rotated, so y gives the horizontal variable.
        tx = sorted({r.y0 for r in marks if r.height == 0 and 11 < r.width < 12 and r.x1 > 460},
                    reverse=True)
        ty = sorted({r.x0 for r in marks if r.width == 0 and 12 < r.height < 13 and r.y1 > 470},
                    reverse=True)
        assert (len(tx), len(ty)) == ((5,11) if panel=="a" else (9,10))
        horiz = np.poly1d(np.polyfit(tx, np.arange(len(tx)) * (1 if panel=="a" else 200), 1))
        vert = np.poly1d(np.polyfit(ty, np.arange(len(ty))-2, 1))
        curve, = [p for p in paths if p.get("color") and np.allclose(p["color"], target)
                  and p["dashes"] == "[] 0" and len(p["items"]) > 5]
        points = np.asarray([[10**horiz(y) if panel=="a" else horiz(y), 10**vert(x)]
                             for x,y in extract_polyline(curve)])
        dx, dy = np.max(np.abs(points / np.asarray(reference)-1), axis=0)
        print(f"CMS Fig. 7{panel} max relative differences: x={dx:.5g}, sigma={dy:.5g}")
        if dx > 1.e-4 or dy > 3.e-5:
            raise ValueError("Standalone CMS curve differs from the paper extraction")



def extract_polyline(dr):
    """Extract ordered (x, y) vertices from a pymupdf drawing path."""
    pts = []
    for it in dr["items"]:
        op = it[0]
        if op == "l":
            p1, p2 = it[1], it[2]
            if not pts or (abs(pts[-1][0] - p1.x) > 1e-4 or abs(pts[-1][1] - p1.y) > 1e-4):
                pts.append((float(p1.x), float(p1.y)))
            pts.append((float(p2.x), float(p2.y)))
        elif op == "c":
            # cubic bezier: keep start/end
            p1, p4 = it[1], it[4]
            if not pts:
                pts.append((float(p1.x), float(p1.y)))
            pts.append((float(p4.x), float(p4.y)))
        elif op == "m":
            pts.append((float(it[1].x), float(it[1].y)))
    return pts


def cal_linear(p1, v1, p2, v2):
    slope = (v2 - v1) / (p2 - p1)
    return lambda p: v1 + slope * (p - p1)


def fit_axis_cal(tick_pairs):
    """Linear least squares from (pdf_coord, data_val) pairs; returns (fn, max_resid)."""
    ps = np.array([t[0] for t in tick_pairs], dtype=float)
    vs = np.array([t[1] for t in tick_pairs], dtype=float)
    m, b = np.polyfit(ps, vs, 1)
    resid = float(np.max(np.abs(m * ps + b - vs)))
    return (lambda p, m=m, b=b: m * float(p) + b), resid


def find_drawing(page, frame, color, dash_substr, min_items=5, max_items=500, col_tol=0.02, width_range=None):
    fx0, fy0, fx1, fy1 = frame
    hits = []
    for idx, dr in enumerate(page.get_drawings()):
        r = dr["rect"]
        if not (r.x0 >= fx0 - 2 and r.x1 <= fx1 + 2 and r.y0 >= fy0 - 2 and r.y1 <= fy1 + 2):
            continue
        if dr.get("color") is None:
            continue
        if not (min_items <= len(dr["items"]) <= max_items):
            continue
        c = dr["color"]
        if max(abs(c[i] - color[i]) for i in range(3)) > col_tol:
            continue
        dash = (dr.get("dashes") or "").strip()
        if dash_substr is not None and dash_substr not in dash:
            continue
        if width_range is not None:
            w = dr.get("width") or 0.0
            if not (width_range[0] <= w <= width_range[1]):
                continue
        hits.append((idx, dr))
    return hits


def dedup_sort(pts, log_x=False, log_y=False):
    arr = np.array(pts, dtype=float)
    # Sort by x
    order = np.argsort(arr[:, 0])
    arr = arr[order]
    # Remove duplicate x keeping mean y
    ux, out_y = [], []
    for x, y in arr:
        if ux and abs(x - ux[-1]) <= 1e-6 * max(1.0, abs(x)):
            out_y[-1].append(y)
        else:
            ux.append(x)
            out_y.append([y])
    res = []
    for x, ys in zip(ux, out_y):
        yv = float(np.mean(ys))
        res.append([float(x), float(yv)])
    return res


def save_overlay(doc, pg_idx, clip_rect, curves_pdf_pts, out_name, dpi=220):
    page = doc[pg_idx]
    pix = page.get_pixmap(dpi=dpi, clip=pymupdf.Rect(*clip_rect))
    img = Image.frombytes("RGB", [pix.width, pix.height], pix.samples)
    draw = ImageDraw.Draw(img)
    sx = pix.width / (clip_rect[2] - clip_rect[0])
    sy = pix.height / (clip_rect[3] - clip_rect[1])
    palette = [(0, 255, 255), (255, 255, 0), (0, 255, 0), (255, 128, 0), (255, 0, 255), (0, 180, 255)]
    for ci, (label, pts) in enumerate(curves_pdf_pts.items()):
        col = palette[ci % len(palette)]
        for x, y in pts:
            px = (x - clip_rect[0]) * sx
            py = (y - clip_rect[1]) * sy
            draw.ellipse([px - 2.5, py - 2.5, px + 2.5, py + 2.5], outline=col, width=1)
    img.save(os.path.join(OVERLAY_DIR, out_name))


def parse_1806_tables():
    """Extract exact printed qq 95% CL upper limits (pb) from CMS 1806.00843 Tables 1 & 2."""
    doc = pymupdf.open(os.path.join(PDF_DIR, "1806.00843.pdf"))
    t1_txt = doc[16].get_text()  # p. 17
    t2_txt = doc[17].get_text()  # p. 18

    def parse_nums(txt, start_mass):
        txt = txt.replace("\u2212", "-").replace("−", "-")
        pat = re.compile(r"(\d+\.\d+)\s*×\s*10\s*([+-]?\d+)")
        rows = []
        tokens = []
        lines = [ln.strip() for ln in txt.splitlines() if ln.strip()]
        started = False
        for ln in lines:
            if not started:
                if ln == start_mass:
                    started = True
                    tokens = [float(ln)]
                continue
            if re.match(r"^\d+\.\d+$", ln):
                val = float(ln)
                if 0.5 <= val <= 9.0:
                    if len(tokens) == 9:
                        rows.append(tokens)
                        tokens = []
                    if len(tokens) == 0:
                        tokens = [val]
            elif 1 <= len(tokens) < 9:
                m = pat.fullmatch(ln)
                if m:
                    tokens.append(float(m.group(1)) * (10.0 ** int(m.group(2))))
        if len(tokens) == 9:
            rows.append(tokens)
        assert rows and abs(rows[0][0] - float(start_mass)) < 1e-9, (start_mass, rows[:1])
        masses = [r[0] for r in rows]
        assert all(masses[i] < masses[i + 1] for i in range(len(masses) - 1)), masses
        return rows

    r1 = parse_nums(t1_txt, "0.60")
    r2 = parse_nums(t2_txt, "1.6")
    # Columns: mass_TeV, gg_obs, gg_exp, qg_obs, qg_exp, qq_obs, qq_exp, RS_obs, RS_exp
    return {
        "source": "arXiv:1806.00843 (CMS, 27 fb^-1 low-mass / 36 fb^-1 high-mass, 13 TeV)",
        "table1_low_mass_qq_pb": [{"m_GeV": r[0] * 1000.0, "obs_pb": r[5], "exp_pb": r[6]} for r in r1],
        "table2_high_mass_qq_pb": [{"m_GeV": r[0] * 1000.0, "obs_pb": r[5], "exp_pb": r[6]} for r in r2],
        "cuts": {"scouting": "|dEta|<1.3, |eta|<2.5", "high_mass": "|dEta|<1.3, |eta|<2.5"},
        "digitization_err_rel": 0.0,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true", help="Download missing PDFs at the pinned URLs first")
    args = parser.parse_args()
    if args.fetch:
        fetch_papers()
    if not (PDF_DIR / "2012.01581.pdf").is_file():
        parser.error("Set RPV_PDF_DIR to the paper directory or use --fetch")
    OVERLAY_DIR.mkdir(parents=True, exist_ok=True)
    out = {}

    # 1. CMS 2012.01581 Fig. 7 (p. 21, 132 fb^-1 displaced dijets)
    doc = pymupdf.open(os.path.join(PDF_DIR, "2012.01581.pdf"))
    p = doc[20]
    fL = (116.21, 129.72, 267.54, 287.04)
    xL, rxL = fit_axis_cal([(117.908, 0), (154.934, 1), (191.960, 2), (228.986, 3), (266.012, 4)])
    yL, ryL = fit_axis_cal([(287.036 - i * 15.7319, -2 + i) for i in range(11)])
    # Color mapping verified visually from cms_disp_fig7.png:
    # green=(0,0.6,0): mX=50 GeV (highest sigma); red=(1,0,0): mX=100 GeV; blue=(0,0,1): mX=300 GeV; magenta=(1,0,1): mX=1000 GeV (lowest sigma)
    cms_disp_left = {}
    ovL = {}
    for label, col in [("m50", (0.0, 0.6, 0.0)), ("m100", (1.0, 0.0, 0.0)), ("m300", (0.0, 0.0, 1.0)), ("m1000", (1.0, 0.0, 1.0))]:
        obs_h = find_drawing(p, fL, col, "[] 0", min_items=20)
        exp_h = find_drawing(p, fL, col, "1.12788", min_items=20)
        assert len(obs_h) == 1 and len(exp_h) == 1, (label, len(obs_h), len(exp_h))
        opts = extract_polyline(obs_h[0][1])
        epts = extract_polyline(exp_h[0][1])
        ovL[f"{label}_obs"] = opts
        cms_disp_left[label] = {
            "obs": dedup_sort([[10.0 ** xL(x), 10.0 ** yL(y)] for x, y in opts]),
            "exp": dedup_sort([[10.0 ** xL(x), 10.0 ** yL(y)] for x, y in epts]),
        }
    save_overlay(doc, 20, (85, 110, 295, 315), ovL, "cms_disp_fig7_left.png")

    fR = (332.11, 129.72, 483.44, 287.04)
    xR, rxR = fit_axis_cal([(332.106 + i * 18.7745, 200.0 * i) for i in range(9)])
    yR, ryR = fit_axis_cal([(287.036 - i * 17.4799, -2 + i) for i in range(10)])
    # Colors cross-checked at the common left and right panel grid points.
    # red=(1,0,0): ctau=3 mm; green=(0,0.6,0): ctau=30 mm; blue=(0,0,1): ctau=300 mm; magenta=(1,0,1): ctau=3000 mm
    cms_disp_right = {}
    ovR = {}
    for label, col in [("ct3", (1.0, 0.0, 0.0)), ("ct30", (0.0, 0.6, 0.0)), ("ct300", (0.0, 0.0, 1.0)), ("ct3000", (1.0, 0.0, 1.0))]:
        obs_h = find_drawing(p, fR, col, "[] 0", min_items=4)
        exp_h = find_drawing(p, fR, col, "1.12788", min_items=4)
        assert len(obs_h) == 1 and len(exp_h) == 1, (label, len(obs_h), len(exp_h))
        opts = extract_polyline(obs_h[0][1])
        epts = extract_polyline(exp_h[0][1])
        ovR[f"{label}_obs"] = opts
        cms_disp_right[label] = {
            "obs": dedup_sort([[xR(x), 10.0 ** yR(y)] for x, y in opts]),
            "exp": dedup_sort([[xR(x), 10.0 ** yR(y)] for x, y in epts]),
        }
    save_overlay(doc, 20, (300, 110, 510, 315), ovR, "cms_disp_fig7_right.png")

    # Check the left panel against the right panel at shared grid points.
    disp_xchk = []
    for m_key, m_val in [("m50", 50.0), ("m100", 100.0), ("m300", 300.0), ("m1000", 1000.0)]:
        ptsL = np.array(cms_disp_left[m_key]["obs"])
        for ct_key, ct_val in [("ct3", 3.0), ("ct30", 30.0), ("ct300", 300.0), ("ct3000", 3000.0)]:
            if ct_val < ptsL[0, 0] or ct_val > ptsL[-1, 0]:
                continue
            ptsR = np.array(cms_disp_right[ct_key]["obs"])
            if m_val < ptsR[0, 0] or m_val > ptsR[-1, 0]:
                continue
            sigL = 10.0 ** np.interp(np.log10(ct_val), np.log10(ptsL[:, 0]), np.log10(ptsL[:, 1]))
            sigR = 10.0 ** np.interp(m_val, ptsR[:, 0], np.log10(ptsR[:, 1]))
            rel = abs(sigL - sigR) / sigL
            disp_xchk.append({"m_GeV": m_val, "ctau_mm": ct_val, "sig_L_fb": float(sigL), "sig_R_fb": float(sigR), "rel_diff": float(rel)})

    out["cms_displaced_2012_01581_fig7"] = {
        "source": "arXiv:2012.01581 (CMS, 132 fb^-1, 13 TeV, Fig. 7, p. 21)",
        "units": {"ctau": "mm", "m": "GeV", "sigma": "fb"},
        "left_vs_ctau": cms_disp_left,
        "right_vs_mass": cms_disp_right,
        "axis_resid": {"rxL": rxL, "ryL": ryL, "rxR": rxR, "ryR": ryR},
        "left_right_crosscheck": disp_xchk,
    }

    # 2. ATLAS 2502.06694 Fig. 13a (p. 29, 140 fb^-1 di-track HSCP stau_LR)
    doc = pymupdf.open(os.path.join(PDF_DIR, "2502.06694.pdf"))
    p = doc[28]
    fA = (120.37, 115.51, 289.88, 241.92)
    xA, rxA = fit_axis_cal([(154.229, 1), (195.323, 2), (236.418, 3), (277.512, 4)])
    yA, ryA = fit_axis_cal([(241.916, 200), (221.528, 300), (201.139, 400), (180.750, 500), (160.362, 600), (139.973, 700), (119.584, 800)])
    # dr[148] solid blue observed, dr[147] dashed black expected, dr[149]/dr[150] +/-1 sigma theory
    obs_h = find_drawing(p, fA, (0.306, 0.541, 0.984), "[] 0", min_items=5)
    exp_h = find_drawing(p, fA, (0.0, 0.0, 0.0), "1.13544", min_items=5)
    th_h = find_drawing(p, fA, (0.306, 0.541, 0.984), ".37848", min_items=5)
    assert len(obs_h) == 1 and len(exp_h) == 1 and len(th_h) == 2, (len(obs_h), len(exp_h), len(th_h))
    opts = extract_polyline(obs_h[0][1])
    epts = extract_polyline(exp_h[0][1])
    t1pts = extract_polyline(th_h[0][1])
    t2pts = extract_polyline(th_h[1][1])
    save_overlay(doc, 28, (95, 100, 305, 265), {"obs": opts, "exp": epts, "th1": t1pts, "th2": t2pts}, "atlas_hscp25_fig13a.png")
    out["atlas_hscp_2502_06694_fig13a"] = {
        "source": "arXiv:2502.06694 (ATLAS, 140 fb^-1, 13 TeV, Fig. 13a, p. 29)",
        "units": {"tau": "ns", "m": "GeV"},
        "obs": dedup_sort([[10.0 ** xA(x), yA(y)] for x, y in opts]),
        "exp": dedup_sort([[10.0 ** xA(x), yA(y)] for x, y in epts]),
        "obs_th_band_1": dedup_sort([[10.0 ** xA(x), yA(y)] for x, y in t1pts]),
        "obs_th_band_2": dedup_sort([[10.0 ** xA(x), yA(y)] for x, y in t2pts]),
        "axis_resid": {"rx": rxA, "ry": ryA},
    }

    # 3. CMS 2410.09164 Fig. 6 right (p. 15, 101 fb^-1 HSCP stau)
    doc = pymupdf.open(os.path.join(PDF_DIR, "2410.09164.pdf"))
    p = doc[14]
    fC = (328.70, 541.38, 481.07, 658.85)
    xC, rxC = fit_axis_cal([(335.120 + i * 16.0387, 200.0 + 100.0 * i) for i in range(10)])
    yC, ryC = fit_axis_cal([(638.378, -4), (599.222, -3), (560.066, -2)])
    # Blue curves: dr[900] (6 pts, 0.3-1.0 TeV, mass), dr[902] (7 pts, 0.25-1.0 TeV, ioniz), dr[904] (7 pts, theory DY stau L/R)
    blue_h = find_drawing(p, fC, (0.341, 0.565, 0.988), "[] 0", min_items=5, width_range=(0.45, 0.6))
    # Sort by rect height/x0: mass starts higher m (~0.3 TeV -> x~352), ioniz starts ~0.25 (x~342.7, y1~637), theory reaches bottom y1~658.9
    dy_mass, dy_ioniz, dy_th = None, None, None
    for idx, dr in blue_h:
        r = dr["rect"]
        pts = extract_polyline(dr)
        if r.y1 > 650:
            dy_th = pts
        elif r.x0 > 348:
            dy_mass = pts
        else:
            dy_ioniz = pts
    assert dy_mass and dy_ioniz and dy_th, (dy_mass is not None, dy_ioniz is not None, dy_th is not None)
    save_overlay(doc, 14, (305, 525, 495, 680), {"dy_mass": dy_mass, "dy_ioniz": dy_ioniz, "dy_th": dy_th}, "cms_hscp24_fig6r.png")
    out["cms_hscp_2410_09164_fig6r"] = {
        "source": "arXiv:2410.09164 (CMS, 101 fb^-1, 13 TeV, Fig. 6 right, p. 15)",
        "units": {"m": "GeV", "sigma": "pb"},
        "obs_dy_ioniz_pb": dedup_sort([[xC(x), 10.0 ** yC(y)] for x, y in dy_ioniz]),
        "obs_dy_mass_pb": dedup_sort([[xC(x), 10.0 ** yC(y)] for x, y in dy_mass]),
        "cms_theory_stau_LR_pb": dedup_sort([[xC(x), 10.0 ** yC(y)] for x, y in dy_th]),
        "axis_resid": {"rx": rxC, "ry": ryC},
    }

    # 4. CMS 1911.03947 Fig. 6 upper-left (p. 15, 137 fb^-1 high-mass qq dijet)
    doc = pymupdf.open(os.path.join(PDF_DIR, "1911.03947.pdf"))
    p = doc[14]
    fD = (116.71, 186.97, 283.24, 347.41)
    xD, rxD = fit_axis_cal([(121.541 + i * 24.1338, 2000.0 + 1000.0 * i) for i in range(7)])
    yD, ryD = fit_axis_cal([(347.413 - i * 22.9211, -5 + i) for i in range(8)])
    # In upper-left panel, inspect black solid/dashed curves
    blk_solid = []
    blk_dash = []
    for idx, dr in enumerate(p.get_drawings()):
        r = dr["rect"]
        if not (r.x0 >= fD[0] - 2 and r.x1 <= fD[2] + 2 and r.y0 >= fD[1] - 2 and r.y1 <= fD[3] + 2):
            continue
        c = dr.get("color")
        if c is None or sum(c) > 0.05:
            continue
        if len(dr["items"]) < 10:
            continue
        dash = (dr.get("dashes") or "").strip()
        if dash == "[] 0" or dash == "":
            blk_solid.append((idx, dr))
        elif "2.1" in dash or "1.5" in dash or "1.1" in dash or "2." in dash or "1." in dash:
            blk_dash.append((idx, dr))
    # Combine the fit and ratio pieces.
    obs_pts = []
    for _, dr in blk_solid:
        obs_pts.extend(extract_polyline(dr))
    exp_pts = []
    for _, dr in blk_dash:
        exp_pts.extend(extract_polyline(dr))
    obs_pts = [pt for pt in obs_pts if fD[0] - 1 <= pt[0] <= fD[2] + 1 and fD[1] - 1 <= pt[1] <= fD[3] + 1]
    exp_pts = [pt for pt in exp_pts if fD[0] - 1 <= pt[0] <= fD[2] + 1 and fD[1] - 1 <= pt[1] <= fD[3] + 1]
    obs_d = dedup_sort([[xD(x), 10.0 ** yD(y)] for x, y in obs_pts]) if obs_pts else []
    exp_d = dedup_sort([[xD(x), 10.0 ** yD(y)] for x, y in exp_pts]) if exp_pts else []
    save_overlay(doc, 14, (90, 170, 295, 370), {"obs": obs_pts, "exp": exp_pts}, "cms_dijet19_fig6ul.png")
    out["cms_dijet_1911_03947_fig6ul"] = {
        "source": "arXiv:1911.03947 (CMS, 137 fb^-1, 13 TeV, Fig. 6 upper-left qq, p. 15)",
        "units": {"m": "GeV", "sigma_B_A": "pb"},
        "obs_pb": obs_d,
        "exp_pb": exp_d,
        "n_solid_paths": len(blk_solid),
        "n_dash_paths": len(blk_dash),
        "axis_resid": {"rx": rxD, "ry": ryD},
    }

    # 5. ATLAS 1804.03496 Fig. 6 (p. 9, 3.6 & 29.3 fb^-1 TLA low-mass dijet)
    doc = pymupdf.open(os.path.join(PDF_DIR, "1804.03496.pdf"))
    p = doc[8]
    fT = (227.12, 108.37, 407.40, 281.70)
    xT, rxT = fit_axis_cal([(239.499, 500.0), (301.705, 1000.0), (363.911, 1500.0)])
    yT, ryT = fit_axis_cal([(252.711, -1), (211.140, 0), (169.669, 1), (128.097, 2)])
    tla_curves = {}
    ovT = {}
    for wkey, col in [("res", (0.0, 0.243, 1.0)), ("w05", (0.6, 0.2, 1.0)), ("w07", (0.0, 0.6, 0.0)), ("w10", (0.801, 0.0, 0.0))]:
        sh = find_drawing(p, fT, col, "[] 0", min_items=4, width_range=(0.5, 0.8))
        dh = find_drawing(p, fT, col, "1.20789", min_items=4, width_range=(0.5, 0.8))
        opts, epts = [], []
        for _, dr in sh:
            opts.extend(extract_polyline(dr))
        for _, dr in dh:
            epts.extend(extract_polyline(dr))
        ovT[f"{wkey}_obs"] = opts
        tla_curves[wkey] = {
            "obs_pb": dedup_sort([[xT(x), 10.0 ** yT(y)] for x, y in opts]),
            "exp_pb": dedup_sort([[xT(x), 10.0 ** yT(y)] for x, y in epts]),
        }
    save_overlay(doc, 8, (200, 95, 420, 305), ovT, "atlas_tla18_fig6.png")
    out["atlas_tla_1804_03496_fig6"] = {
        "source": "arXiv:1804.03496 (ATLAS TLA, 3.6 fb^-1 |y*|<0.3 [450-700 GeV], 29.3 fb^-1 |y*|<0.6 [700-1800 GeV], Fig. 6, p. 9)",
        "units": {"m": "GeV", "sigma_B_A": "pb"},
        "curves": tla_curves,
        "axis_resid": {"rx": rxT, "ry": ryT},
    }

    # 6. CMS 2206.09997 Fig. 12 (p. 19, 138 fb^-1 nonresonant pair-produced dijets)
    doc = pymupdf.open(os.path.join(PDF_DIR, "2206.09997.pdf"))
    p = doc[18]
    fP = (164.07, 245.71, 476.30, 543.46)
    xP, rxP = fit_axis_cal([(165.304 + i * 61.9522, 500.0 + 500.0 * i) for i in range(6)])
    yP, ryP = fit_axis_cal([(543.463 - i * 63.3645, -5 + i) for i in range(5)])
    po = find_drawing(p, fP, (0.0, 0.0, 0.0), "[] 0", min_items=20)
    pe = find_drawing(p, fP, (0.0, 0.0, 0.0), "2.15982", min_items=20)
    ps = find_drawing(p, fP, (0.6, 0.0, 0.0), "3.5997", min_items=20)
    assert len(po) == 1 and len(pe) == 1 and len(ps) == 1, (len(po), len(pe), len(ps))
    opts, epts, spts = extract_polyline(po[0][1]), extract_polyline(pe[0][1]), extract_polyline(ps[0][1])
    save_overlay(doc, 18, (120, 220, 495, 585), {"obs": opts, "exp": epts, "stop_th": spts}, "cms_pair19_fig12.png")
    out["cms_paired_2206_09997_fig12"] = {
        "source": "arXiv:2206.09997 (CMS, 138 fb^-1, 13 TeV, Fig. 12, p. 19)",
        "units": {"m": "GeV", "sigma_B_A": "pb"},
        "obs_pb": dedup_sort([[xP(x), 10.0 ** yP(y)] for x, y in opts]),
        "exp_pb": dedup_sort([[xP(x), 10.0 ** yP(y)] for x, y in epts]),
        "cms_stop_theory_pb": dedup_sort([[xP(x), 10.0 ** yP(y)] for x, y in spts]),
        "axis_resid": {"rx": rxP, "ry": ryP},
    }

    # 7. CMS 1806.00843 Tables 1 & 2 (exact printed text!)
    out["cms_dijet_1806_00843_tables"] = parse_1806_tables()

    if all((PDF_DIR / f"Fig7-{part}.pdf").exists() for part in "ab"):
        standalone_fig7_check(out["cms_displaced_2012_01581_fig7"])

    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)

    print("Saved", OUT_JSON)
    print("CMS 2012.01581 Fig. 7 L vs R cross-check:")
    max_rel = 0.0
    for c in disp_xchk:
        print(f"  m={c['m_GeV']:6.0f} ctau={c['ctau_mm']:6.0f}: L={c['sig_L_fb']:.4g} R={c['sig_R_fb']:.4g} rel={c['rel_diff']:.4f}")
        max_rel = max(max_rel, c["rel_diff"])
    print(f"  max |L-R|/L = {max_rel:.4f}")
    print("ATLAS 2502.06694 Fig. 13a obs pts:", len(out["atlas_hscp_2502_06694_fig13a"]["obs"]))
    for pt in out["atlas_hscp_2502_06694_fig13a"]["obs"]:
        print(f"  tau={pt[0]:10.2f} ns  m={pt[1]:.1f} GeV")
    print("CMS 2410.09164 Fig. 6r ioniz:", len(out["cms_hscp_2410_09164_fig6r"]["obs_dy_ioniz_pb"]),
          "mass:", len(out["cms_hscp_2410_09164_fig6r"]["obs_dy_mass_pb"]),
          "th:", len(out["cms_hscp_2410_09164_fig6r"]["cms_theory_stau_LR_pb"]))
    print("CMS 1911.03947 Fig. 6ul obs:", len(out["cms_dijet_1911_03947_fig6ul"]["obs_pb"]),
          "exp:", len(out["cms_dijet_1911_03947_fig6ul"]["exp_pb"]),
          "paths:", out["cms_dijet_1911_03947_fig6ul"]["n_solid_paths"], out["cms_dijet_1911_03947_fig6ul"]["n_dash_paths"])
    print("ATLAS 1804.03496 Fig. 6 res pts:", len(out["atlas_tla_1804_03496_fig6"]["curves"]["res"]["obs_pb"]))
    print("CMS 2206.09997 Fig. 12 obs:", len(out["cms_paired_2206_09997_fig12"]["obs_pb"]))
    print("CMS 1806.00843 T1 rows:", len(out["cms_dijet_1806_00843_tables"]["table1_low_mass_qq_pb"]),
          "T2 rows:", len(out["cms_dijet_1806_00843_tables"]["table2_high_mass_qq_pb"]))


if __name__ == "__main__":
    main()
