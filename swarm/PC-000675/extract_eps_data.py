#!/usr/bin/env python3
"""
Exact vector PostScript (PV-WAVE EPS) extractor for Lipa et al. (2003),
Phys. Rev. B 68, 174518 (arXiv:cond-mat/0310163).

Parses exact integer-grid primitives (circles, vertical error bars, polylines,
axis boxes, and ticks) directly from the official arXiv source EPS files.
"""
import json
import math
import os
import re
from collections import defaultdict
import numpy as np

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
SRC_DIR = os.path.join(BASE_DIR, "raw_eps")
OUT_DIR = os.path.join(BASE_DIR, "data")
os.makedirs(OUT_DIR, exist_ok=True)


def lipa_eq9(t, side="below",
             alpha=-0.01264, A_minus=5.6537, A_ratio=1.05251,
             B_minus=460.19, ac_minus=-0.0157, bc_minus=0.3311, Delta=0.529):
    """Lipa et al. (2003) Table II line 1 reference function Eq. (9)."""
    t = np.asarray(t, dtype=float)
    if side == "below":
        return (A_minus / alpha) * (t ** (-alpha)) * (1.0 + ac_minus * (t ** Delta) + bc_minus * (t ** (2.0 * Delta))) + B_minus
    else:
        A_plus = A_minus * A_ratio
        return (A_plus / alpha) * (t ** (-alpha)) + B_minus


def parse_ps_paths(path):
    """Execute PV-WAVE PostScript path operators after %%EndPageSetup."""
    s = open(path, "r", encoding="latin-1").read()
    idx = s.find("%%EndPageSetup")
    body = s[idx:]
    draw = re.sub(r"/tmpMat MD.*?svMat SM", " ", body, flags=re.S)
    tokens = re.findall(r"-?\d+(?:\.\d+)?|[A-Za-z][A-Za-z0-9]*", draw)

    stack = []
    cur = None
    path_pts = []
    paths = []
    style = "L0"
    for tok in tokens:
        if re.match(r"^-?\d+(?:\.\d+)?$", tok):
            stack.append(float(tok))
        elif tok in ("L0", "L1", "L2", "L3", "L4", "L5"):
            style = tok
        elif tok == "M":
            if len(stack) >= 2:
                y = stack.pop()
                x = stack.pop()
                cur = (x, y)
                path_pts = [cur]
        elif tok == "P":
            if len(stack) >= 2:
                y = stack.pop()
                x = stack.pop()
                cur = (x, y)
                path_pts.append(cur)
        elif tok == "R":
            if len(stack) >= 2 and cur is not None:
                dy = stack.pop()
                dx = stack.pop()
                cur = (cur[0] + dx, cur[1] + dy)
                path_pts.append(cur)
        elif tok in ("D", "F", "Z"):
            if path_pts:
                paths.append((tok, style, list(path_pts)))
            if tok != "Z":
                path_pts = [cur] if cur is not None else []
        elif tok in ("SL", "K"):
            if stack:
                stack.pop()
        elif tok == "C":
            path_pts = [cur] if cur is not None else []
    return paths


def circle_center_and_radius(pts):
    """Extract circle center from PV-WAVE circle polygon (handles boundary clipping)."""
    xs = np.array([p[0] for p in pts])
    ys = np.array([p[1] for p in pts])
    xmin, xmax = xs.min(), xs.max()
    ymin, ymax = ys.min(), ys.max()
    rx = 0.5 * (xmax - xmin)
    ry = 0.5 * (ymax - ymin)
    cx = 0.5 * (xmin + xmax)
    cy = 0.5 * (ymin + ymax)
    # Note: PV-WAVE circle polygons start at (cx + r, cy) unless clipped
    clipped = (abs(rx - ry) > 2.0) or (xmax >= 13288.0) or (xmin <= 2842.0)
    if clipped:
        # Infer true radius from the unclipped axis
        r = max(rx, ry)
        if rx < ry - 0.5 or xmax >= 13288.0 or xmin <= 2842.0:
            if xmin <= 2850.0:
                cx = xmax - r
            elif xmax >= 13285.0:
                cx = xmin + r
        if ry < rx - 0.5:
            if ymin < 2400 or (9000 < ymin < 9300):
                cy = ymax - r
            else:
                cy = ymin + r
    return float(cx), float(cy), float(max(rx, ry)), bool(clipped)


def deduplicate_points(pts, tol=2.0):
    """Deduplicate identical plotted points (PV-WAVE overlay repeats)."""
    out = []
    for p in pts:
        dup = False
        for q in out:
            if abs(p["x_ps"] - q["x_ps"]) <= tol and abs(p["y_ps"] - q["y_ps"]) <= tol:
                dup = True
                break
        if not dup:
            out.append(p)
    return out


def extract_vertical_segments(paths, x_box, y_box, min_len=2, exclude_box=True):
    """Extract all vertical line segments (including consecutive segments of vertical polylines) strictly inside an axis box."""
    x0, x1 = x_box
    y0, y1 = y_box
    segs = []
    for op, st, pts in paths:
        if op == "D" and st == "L0" and len(pts) >= 2:
            for k in range(len(pts) - 1):
                (xa, ya), (xb, yb) = pts[k], pts[k + 1]
                if abs(xa - xb) <= 1.0 and abs(ya - yb) >= min_len:
                    if exclude_box and (abs(xa - x0) <= 2 or abs(xa - x1) <= 2):
                        continue
                    if x0 - 2 <= xa <= x1 + 2 and y0 - 2 <= min(ya, yb) and max(ya, yb) <= y1 + 2:
                        ylo, yhi = min(ya, yb), max(ya, yb)
                        L = yhi - ylo
                        if (abs(ylo - y0) <= 1 or abs(yhi - y1) <= 1) and L in (57, 58, 102, 104, 114, 115, 204, 209):
                            continue
                        segs.append((0.5 * (xa + xb), ylo, yhi))
    return segs


def match_error_bars(points, v_segs, y0, y1, x_tol=2.5):
    """
    Match vertical error-bar segments to points.
    Handles duplicate x positions (e.g. multiple measurements at close t) by
    best matching the bar midpoint to point y_ps (allowing one-sided clipping at y0/y1).
    """
    # Deduplicate identical vertical segments
    uniq_segs = []
    for seg in v_segs:
        if not any(abs(seg[0] - u[0]) <= 1.0 and abs(seg[1] - u[1]) <= 1.0 and abs(seg[2] - u[2]) <= 1.0 for u in uniq_segs):
            uniq_segs.append(seg)

    used = set()
    # Sort points so those with unique matching bars are matched first
    # Build candidate list for each point
    for p in points:
        p["err_ps"] = None
        p["err_lo_ps"] = None
        p["err_hi_ps"] = None
        p["err_clipped"] = False

    # First pass: greedy exact-center match
    pairs = []
    for i, p in enumerate(points):
        for j, (sx, ylo, yhi) in enumerate(uniq_segs):
            if abs(sx - p["x_ps"]) <= x_tol and (ylo - 2.0 <= p["y_ps"] <= yhi + 2.0):
                up = yhi - p["y_ps"]
                dn = p["y_ps"] - ylo
                clipped_lo = abs(ylo - y0) <= 2.0
                clipped_hi = abs(yhi - y1) <= 2.0
                if clipped_lo and not clipped_hi:
                    asym = 0.0 if dn <= up + 2.0 else abs(up - dn)
                elif clipped_hi and not clipped_lo:
                    asym = 0.0 if up <= dn + 2.0 else abs(up - dn)
                else:
                    asym = abs(up - dn)
                score = asym + 2.0 * abs(sx - p["x_ps"])
                pairs.append((score, i, j, up, dn, clipped_lo, clipped_hi))

    pairs.sort(key=lambda z: z[0])
    used_p = set()
    used_s = set()
    for score, i, j, up, dn, clo, chi in pairs:
        if i in used_p or j in used_s:
            continue
        if score > 25.0 and not (clo or chi):
            continue
        used_p.add(i)
        used_s.add(j)
        p = points[i]
        sx, ylo, yhi = uniq_segs[j]
        p["err_lo_ps"] = dn
        p["err_hi_ps"] = up
        p["err_clipped"] = bool(clo or chi)
        if clo and not chi:
            p["err_ps"] = up
        elif chi and not clo:
            p["err_ps"] = dn
        else:
            p["err_ps"] = 0.5 * (up + dn)
    return len(used_p), len(uniq_segs)


def extract_fig18():
    """Extract Fig. 18 (18devbinavg.eps): Panel (a) bin-avg & Panel (b) individual."""
    paths = parse_ps_paths(f"{SRC_DIR}/18devbinavg.eps")

    # Verify exact panel boxes:
    # Panel (a): x in [2841, 13289] -> log10(t) in [-10, -2]; y in [9126, 14873] -> dev(%) in [-10, +10]
    # Note: zero line explicitly at y = 12000 (0.5*(9126+14873)=11999.5)
    xa0, xa1 = 2841.0, 13289.0
    ya0, ya1 = 9126.0, 14873.0
    # Panel (b): x in [2841, 13289] -> log10(t) in [-7, -2]; y in [2252, 8000] -> dev(%) in [-1.0, +1.0]
    # Note: zero line explicitly at y = 5126 (0.5*(2252+8000)=5126.0)
    xb0, xb1 = 2841.0, 13289.0
    yb0, yb1 = 2252.0, 8000.0

    pts_a = []
    pts_b = []
    surf_curve = []
    for op, st, pts in paths:
        if op == "F" and len(pts) >= 15:
            cx, cy, r, clipped = circle_center_and_radius(pts)
            if cy > 8500:
                log10_t = -10.0 + 8.0 * (cx - xa0) / (xa1 - xa0)
                dev_pct = -10.0 + 20.0 * (cy - ya0) / (ya1 - ya0)
                pts_a.append({"x_ps": cx, "y_ps": cy, "r": r, "clipped": clipped,
                              "log10_t": log10_t, "t": 10.0 ** log10_t, "dev_pct": dev_pct})
            else:
                log10_t = -7.0 + 5.0 * (cx - xb0) / (xb1 - xb0)
                dev_pct = -1.0 + 2.0 * (cy - yb0) / (yb1 - yb0)
                pts_b.append({"x_ps": cx, "y_ps": cy, "r": r, "clipped": clipped,
                              "log10_t": log10_t, "t": 10.0 ** log10_t, "dev_pct": dev_pct})
        elif op == "D" and st == "L2" and len(pts) > 50:
            for x, y in pts:
                log10_t = -10.0 + 8.0 * (x - xa0) / (xa1 - xa0)
                dev_pct = -10.0 + 20.0 * (y - ya0) / (ya1 - ya0)
                surf_curve.append((10.0 ** log10_t, dev_pct))

    # Preserve PS draw order for Panel (b) exact 1-to-1 circle <-> error-bar verification
    segs_a = extract_vertical_segments(paths, (xa0, xa1), (ya0, ya1), min_len=2)
    segs_b = extract_vertical_segments(paths, (xb0, xb1), (yb0, yb1), min_len=2)
    uniq_segs_b = []
    for seg in segs_b:
        if not any(abs(seg[0] - u[0]) <= 1.0 and abs(seg[1] - u[1]) <= 1.0 and abs(seg[2] - u[2]) <= 1.0 for u in uniq_segs_b):
            uniq_segs_b.append(seg)

    # Exact 1-to-1 draw-order match for Panel (b), using exact integer errbar x (sx)
    # which eliminates +/-0.5 PS polygon quantization and clipped-circle x-center bias.
    assert len(pts_b) == len(uniq_segs_b), f"Panel b draw-order count mismatch: {len(pts_b)} vs {len(uniq_segs_b)}"
    max_dx_order = 0.0
    for p, (sx, ylo, yhi) in zip(pts_b, uniq_segs_b):
        dx_ord = abs(sx - p["x_ps"])
        assert dx_ord <= 1.0 and (ylo - 2.0 <= p["y_ps"] <= yhi + 2.0), f"Panel b draw-order mismatch: {p} vs {(sx, ylo, yhi)}"
        max_dx_order = max(max_dx_order, dx_ord)
        p["cx_ps"] = p["x_ps"]
        p["x_ps"] = float(sx)
        p["log10_t"] = -7.0 + 5.0 * (p["x_ps"] - xb0) / (xb1 - xb0)
        p["t"] = 10.0 ** p["log10_t"]
        up = yhi - p["y_ps"]
        dn = p["y_ps"] - ylo
        clo = abs(ylo - yb0) <= 2.0
        chi = abs(yhi - yb1) <= 2.0
        p["err_lo_ps"] = dn
        p["err_hi_ps"] = up
        p["err_clipped"] = bool(clo or chi)
        p["err_ps"] = up if (clo and not chi) else (dn if (chi and not clo) else 0.5 * (up + dn))

    pts_a = sorted(pts_a, key=lambda p: p["t"])
    pts_b = sorted(pts_b, key=lambda p: (p["t"], p["err_ps"]))

    ma, nsa = match_error_bars(pts_a, segs_a, ya0, ya1)
    mb, nsb = len(pts_b), len(uniq_segs_b)

    # Convert error bars and reconstruct C_p(t) and sigma_C(t)
    for p in pts_a:
        p["sigma_dev_pct"] = (20.0 * p["err_ps"] / (ya1 - ya0)) if p["err_ps"] is not None else None
        cp_ref = float(lipa_eq9(p["t"], "below"))
        p["cp_ref"] = cp_ref
        p["cp"] = cp_ref * (1.0 + p["dev_pct"] / 100.0)
        p["sigma_cp"] = (cp_ref * p["sigma_dev_pct"] / 100.0) if p["sigma_dev_pct"] is not None else None

    for p in pts_b:
        p["sigma_dev_pct"] = (2.0 * p["err_ps"] / (yb1 - yb0)) if p["err_ps"] is not None else None
        cp_ref = float(lipa_eq9(p["t"], "below"))
        p["cp_ref"] = cp_ref
        p["cp"] = cp_ref * (1.0 + p["dev_pct"] / 100.0)
        p["sigma_cp"] = (cp_ref * p["sigma_dev_pct"] / 100.0) if p["sigma_dev_pct"] is not None else None

    print(f"Fig 18(a) bin-avg below T_l: {len(pts_a)} pts, {ma} matched errbars (out of {nsa} segs)")
    print(f"Fig 18(b) indiv   below T_l: {len(pts_b)} pts, {mb} matched errbars (1-to-1 PS draw order, max|sx-cx|={max_dx_order:.1f} PS)")
    # Check unmatched points in panel (a) and (b)
    unm_a = [p for p in pts_a if p["sigma_dev_pct"] is None]
    unm_b = [p for p in pts_b if p["sigma_dev_pct"] is None]
    if unm_a:
        print(f"  Panel (a) pts without visible errbar (>1.5 units): {len(unm_a)} (t range: {unm_a[0]['t']:.2e} .. {unm_a[-1]['t']:.2e})")
    if unm_b:
        print(f"  Panel (b) pts without errbar: {len(unm_b)} (t range: {unm_b[0]['t']:.2e} .. {unm_b[-1]['t']:.2e})")
    # Check symmetry of matched error bars in panel (b)
    asyms = [abs(p["err_hi_ps"] - p["err_lo_ps"]) for p in pts_b if p["err_ps"] is not None and not p["err_clipped"]]
    print(f"  Panel (b) unclipped errbar symmetry |up-dn| (PS units): max={max(asyms):.1f}, median={np.median(asyms):.1f}")

    return {"panel_a": pts_a, "panel_b": pts_b, "surface_curve": surf_curve}


def extract_fig15():
    """Extract Fig. 15 (15specheat.eps): bin-avg C_p(t) BOTH below and above T_lambda + fit curves."""
    paths = parse_ps_paths(f"{SRC_DIR}/15specheat.eps")
    # Box: x in [2841, 13289] -> log10(|t|) in [-10, -2]
    # Ticks verified: y=3271 -> 40, 5308 -> 60, 7344 -> 80, 9381 -> 100, 11418 -> 120
    # Exact linear: y = 2252.4 + (Cp - 30) * 101.84 (so y0=2252 -> Cp=30, y1=12436 -> Cp=130)
    x0, x1 = 2841.0, 13289.0
    y0, y1 = 2252.0, 12436.0
    cp0, cp1 = 30.0, 130.0

    below = []
    above = []
    curves = []
    for op, st, pts in paths:
        if op == "F" and len(pts) >= 15:
            cx, cy, r, clipped = circle_center_and_radius(pts)
            log10_t = -10.0 + 8.0 * (cx - x0) / (x1 - x0)
            cp = cp0 + (cp1 - cp0) * (cy - y0) / (y1 - y0)
            below.append({"x_ps": cx, "y_ps": cy, "log10_t": log10_t, "t": 10.0 ** log10_t, "cp": cp})
        elif op == "D" and st == "L0" and 15 <= len(pts) <= 40:
            cx, cy, r, clipped = circle_center_and_radius(pts)
            log10_t = -10.0 + 8.0 * (cx - x0) / (x1 - x0)
            cp = cp0 + (cp1 - cp0) * (cy - y0) / (y1 - y0)
            above.append({"x_ps": cx, "y_ps": cy, "log10_t": log10_t, "t": 10.0 ** log10_t, "cp": cp})
        elif op == "D" and len(pts) > 100:
            cpts = []
            for x, y in pts:
                log10_t = -10.0 + 8.0 * (x - x0) / (x1 - x0)
                cp = cp0 + (cp1 - cp0) * (y - y0) / (y1 - y0)
                cpts.append((10.0 ** log10_t, cp))
            curves.append((st, cpts))

    below = sorted(deduplicate_points(below), key=lambda p: p["t"])
    above = sorted(deduplicate_points(above), key=lambda p: p["t"])

    segs = extract_vertical_segments(paths, (x0, x1), (y0, y1), min_len=2)
    mb, _ = match_error_bars(below, segs, y0, y1)
    ma, _ = match_error_bars(above, segs, y0, y1)
    for p in below + above:
        p["sigma_cp"] = ((cp1 - cp0) * p["err_ps"] / (y1 - y0)) if p["err_ps"] is not None else None

    # Validate plotted Eq.(9) curves against analytical lipa_eq9!
    print(f"Fig 15: {len(below)} pts below T_l ({mb} errbars), {len(above)} pts above T_l ({ma} errbars)")
    for idx, (st, cpts) in enumerate(curves[:2]):
        ts = np.array([c[0] for c in cpts])
        cps = np.array([c[1] for c in cpts])
        err_below = np.max(np.abs(cps - lipa_eq9(ts, "below")))
        err_above = np.max(np.abs(cps - lipa_eq9(ts, "above")))
        print(f"  Fig 15 curve[{idx}] ({st}, {len(cpts)} pts): max|C-Eq9_below|={err_below:.4f}, max|C-Eq9_above|={err_above:.4f} J/mol K")

    return {"below": below, "above": above}


def extract_fig17():
    """Extract Fig. 17 (17binlambda.eps): linear scale -0.2 to +0.2 uK around T_lambda."""
    paths = parse_ps_paths(f"{SRC_DIR}/17binlambda.eps")
    # Box: x in [2841, 13289] -> dT (uK) in [-0.2, +0.2]
    # Ticks: y=2252 -> 60, 4289 -> 80, 6326 -> 90? Wait check spacing: 12436-2252=10184, 5 intervals of 2036.8!
    # Labels: y=4064 -> '80', y=8137 -> '100', y=11986 -> '120' -> wait: ticks at 2252, 4289, 6326, 8363, 10400, 12436
    # So 4289=80, 6326=90, 8363=100, 10400=110, 12436=120 => 2252=70! Let's verify against embedded Eq.(9) curve!
    x0, x1 = 2841.0, 13289.0
    y0, y1 = 2252.0, 12436.0
    cp0, cp1 = 70.0, 120.0
    T_lambda = 2.1768  # K

    pts_all = []
    curves = []
    for op, st, pts in paths:
        if op == "F" and len(pts) >= 15:
            cx, cy, r, clipped = circle_center_and_radius(pts)
            dT_uK = -0.2 + 0.4 * (cx - x0) / (x1 - x0)
            cp = cp0 + (cp1 - cp0) * (cy - y0) / (y1 - y0)
            pts_all.append({"x_ps": cx, "y_ps": cy, "dT_uK": dT_uK,
                            "t": abs(dT_uK * 1e-6) / T_lambda,
                            "side": "below" if dT_uK < 0 else "above", "cp": cp})
        elif op == "D" and len(pts) > 50:
            cpts = []
            for x, y in pts:
                dT_uK = -0.2 + 0.4 * (x - x0) / (x1 - x0)
                cp = cp0 + (cp1 - cp0) * (y - y0) / (y1 - y0)
                cpts.append((dT_uK, cp))
            curves.append(cpts)

    pts_all = sorted(deduplicate_points(pts_all), key=lambda p: p["dT_uK"])
    print(f"Fig 17: {len(pts_all)} pts across [-0.2, +0.2] uK")
    for idx, cpts in enumerate(curves[:2]):
        dTs = np.array([c[0] for c in cpts])
        cps = np.array([c[1] for c in cpts])
        side = "below" if np.mean(dTs) < 0 else "above"
        ts = np.abs(dTs * 1e-6) / T_lambda
        mask = ts > 1e-10
        err = np.max(np.abs(cps[mask] - lipa_eq9(ts[mask], side)))
        print(f"  Fig 17 curve[{idx}] ({side}, {len(cpts)} pts): max|C-Eq9|={err:.4f} J/mol K")
    return {"points": pts_all}


def extract_fig4_and_fig9():
    """Extract Fig. 4 (4calibrat.eps, 100 mK ground) and Fig. 9 (9fcalghrt.eps, 50 mK flight)."""
    # Fig 4: x in [2841, 13289] -> dT (mK) in [-100, 0]; y in [2252, 12436] -> T-Tfit (uK) in [-20, +20]
    p4 = parse_ps_paths(f"{SRC_DIR}/4calibrat.eps")
    x0, x1 = 2841.0, 13289.0
    y0, y1 = 2252.0, 12436.0
    grt4 = []
    curves4 = defaultdict(list)
    for op, st, pts in p4:
        if op == "D" and st == "L0" and 15 <= len(pts) <= 40:
            cx, cy, r, clipped = circle_center_and_radius(pts)
            dT_mK = -100.0 + 100.0 * (cx - x0) / (x1 - x0)
            resid_uK = -20.0 + 40.0 * (cy - y0) / (y1 - y0)
            grt4.append({"x_ps": cx, "y_ps": cy, "dT_mK": dT_mK, "resid_uK": resid_uK})
        elif op == "D" and len(pts) > 50:
            cpts = [(-100.0 + 100.0 * (x - x0) / (x1 - x0),
                     -20.0 + 40.0 * (y - y0) / (y1 - y0)) for x, y in pts]
            curves4[st].append(cpts)
    grt4 = sorted(deduplicate_points(grt4), key=lambda p: p["dT_mK"])
    print(f"Fig 4 (ground 100 mK cal): {len(grt4)} GRT pts; curves by style: { {k: [len(v) for v in vs] for k, vs in curves4.items()} }")

    # Fig 9: x in [2841, 13289] -> dT (mK) in [-50, 0]; y in [2252, 12436] -> T_GRT - T_HRT (uK) in [-10, +10]
    p9 = parse_ps_paths(f"{SRC_DIR}/9fcalghrt.eps")
    grt9 = []
    for op, st, pts in p9:
        if op == "F" and len(pts) >= 15:
            cx, cy, r, clipped = circle_center_and_radius(pts)
            dT_mK = -50.0 + 50.0 * (cx - x0) / (x1 - x0)
            resid_uK = -10.0 + 20.0 * (cy - y0) / (y1 - y0)
            grt9.append({"x_ps": cx, "y_ps": cy, "dT_mK": dT_mK, "resid_uK": resid_uK, "clipped": clipped})
    grt9 = sorted(deduplicate_points(grt9), key=lambda p: p["dT_mK"])
    print(f"Fig 9 (flight 50 mK cal): {len(grt9)} GRT pts (rms={np.std([p['resid_uK'] for p in grt9]):.2f} uK)")
    return {"fig4_grt": grt4, "fig4_curves": dict(curves4), "fig9_grt": grt9}


def extract_fig5():
    """Extract Fig. 5 (5preflicp.eps): heater power dependence dC/C (%) vs Power (W)."""
    paths = parse_ps_paths(f"{SRC_DIR}/5preflicp.eps")
    # Box: x in [2841, 13289] -> log10(P_W) in [-9, -3]; y in [2252, 12436] -> dC/C (%) in [-0.5, +2.5]
    # Verify y=3950 is horizontal zero line: 2252 + 0.5/3.0 * 10184 = 3949.33! EXACT!
    x0, x1 = 2841.0, 13289.0
    y0, y1 = 2252.0, 12436.0
    pts_circ = []
    pts_sq = []
    model_curve = []
    for op, st, pts in paths:
        if op == "F" and len(pts) >= 15:
            cx, cy, r, clipped = circle_center_and_radius(pts)
            log10_P = -9.0 + 6.0 * (cx - x0) / (x1 - x0)
            dC_pct = -0.5 + 3.0 * (cy - y0) / (y1 - y0)
            pts_circ.append({"x_ps": cx, "y_ps": cy, "P_W": 10.0 ** log10_P, "dC_pct": dC_pct})
        elif op == "D" and len(pts) == 5:
            xs = [p[0] for p in pts]; ys = [p[1] for p in pts]
            cx, cy = 0.5 * (min(xs) + max(xs)), 0.5 * (min(ys) + max(ys))
            log10_P = -9.0 + 6.0 * (cx - x0) / (x1 - x0)
            dC_pct = -0.5 + 3.0 * (cy - y0) / (y1 - y0)
            pts_sq.append({"x_ps": cx, "y_ps": cy, "P_W": 10.0 ** log10_P, "dC_pct": dC_pct})
        elif op == "D" and len(pts) > 100:
            for x, y in pts:
                log10_P = -9.0 + 6.0 * (x - x0) / (x1 - x0)
                dC_pct = -0.5 + 3.0 * (y - y0) / (y1 - y0)
                model_curve.append((10.0 ** log10_P, dC_pct))

    segs = extract_vertical_segments(paths, (x0, x1), (y0, y1), min_len=2)
    mc, _ = match_error_bars(pts_circ, segs, y0, y1)
    for p in pts_circ:
        p["sigma_dC_pct"] = (3.0 * p["err_ps"] / (y1 - y0)) if p["err_ps"] is not None else None
    print(f"Fig 5 (heater power): {len(pts_circ)} circ pts ({mc} errbars), {len(pts_sq)} sq pts, curve={len(model_curve)} pts")
    return {"circ": sorted(pts_circ, key=lambda p: p["P_W"]),
            "sq": sorted(pts_sq, key=lambda p: p["P_W"]),
            "model_curve": model_curve}


def extract_fig8():
    """Extract Fig. 8 (8fracdev.eps): ground specific heat deviations from zero-gravity Eq. (9)."""
    paths = parse_ps_paths(f"{SRC_DIR}/8fracdev.eps")
    # Box: x in [2841, 13289] -> log10(t) in [-6, -2]; y in [2252, 12436] -> dev(%) in [0.00, 0.60]
    x0, x1 = 2841.0, 13289.0
    y0, y1 = 2252.0, 12436.0
    pts_g = []
    for op, st, pts in paths:
        if op == "F" and len(pts) >= 15:
            cx, cy, r, clipped = circle_center_and_radius(pts)
            log10_t = -6.0 + 4.0 * (cx - x0) / (x1 - x0)
            dev_pct = 0.0 + 0.60 * (cy - y0) / (y1 - y0)
            t = 10.0 ** log10_t
            cp_ref = float(lipa_eq9(t, "below"))
            pts_g.append({"x_ps": cx, "y_ps": cy, "log10_t": log10_t, "t": t,
                          "dev_pct": dev_pct, "cp_ref": cp_ref,
                          "cp": cp_ref * (1.0 + dev_pct / 100.0)})
    pts_g = sorted(pts_g, key=lambda p: p["t"])
    print(f"Fig 8 (ground calorimeter dev): {len(pts_g)} pts, t in [{pts_g[0]['t']:.2e}, {pts_g[-1]['t']:.2e}]")
    return {"points": pts_g}


if __name__ == "__main__":
    f18 = extract_fig18()
    f15 = extract_fig15()
    f17 = extract_fig17()
    f49 = extract_fig4_and_fig9()
    f5 = extract_fig5()
    f8 = extract_fig8()

    with open(f"{OUT_DIR}/fig18_deviations.json", "w") as f:
        json.dump(f18, f, indent=1)
    with open(f"{OUT_DIR}/fig15_specheat.json", "w") as f:
        json.dump(f15, f, indent=1)
    with open(f"{OUT_DIR}/fig17_lambda.json", "w") as f:
        json.dump(f17, f, indent=1)
    with open(f"{OUT_DIR}/fig4_fig9_calibration.json", "w") as f:
        json.dump(f49, f, indent=1)
    with open(f"{OUT_DIR}/fig5_power.json", "w") as f:
        json.dump(f5, f, indent=1)
    with open(f"{OUT_DIR}/fig8_ground.json", "w") as f:
        json.dump(f8, f, indent=1)
    print("\nAll extracted datasets saved to", OUT_DIR)
