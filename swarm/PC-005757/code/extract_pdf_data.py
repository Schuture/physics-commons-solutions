#!/usr/bin/env python3
"""Optional digitization of the published vector plots.

The analysis scripts work offline with the supplied data. To reproduce the
digitization from this folder's parent (the directory containing code/), use

    python3 code/extract_pdf_data.py sources --download --output-dir extracted

Omit --download to use an existing source tree. Only the files listed in
data/figure_sources.json are used, verified against their SHA-256 digests.
Tick/box calibration, plot rounding and series selection limit the precision.
"""
import argparse
import csv
from hashlib import sha256
from io import BytesIO
import json
import os
from pathlib import Path
import shutil
import tarfile
from urllib.request import urlopen

import numpy as np
import pymupdf as fitz

DATA = Path(__file__).resolve().parents[1] / "data"


def prepare_figures(source_root, download):
    """Read the specified arXiv versions and verify selected source figures."""
    manifest = json.loads((DATA / "figure_sources.json").read_text())
    for version, hashes in manifest.items():
        dirname = source_root / ("src_" + version.split("v")[0])
        if download and not all((dirname / name).is_file() for name in hashes):
            url = "https://arxiv.org/src/" + version
            print("Reading", url)
            with urlopen(url, timeout=60) as response:
                contents = response.read()
            with tarfile.open(fileobj=BytesIO(contents)) as archive:
                for member in archive:
                    name = member.name.removeprefix("./")
                    if not member.isfile() or name not in hashes:
                        continue
                    payload = archive.extractfile(member).read()
                    if sha256(payload).hexdigest() != hashes[name]:
                        raise ValueError(f"Digest mismatch in {version} for {name}")
                    path = dirname / name
                    if not path.exists():
                        path.parent.mkdir(exist_ok=True, parents=True)
                        path.write_bytes(payload)
        for name, expected in hashes.items():
            path = dirname / name
            if not path.is_file():
                raise FileNotFoundError(f"Missing {path}. Use --download to obtain the source graphics.")
            if sha256(path.read_bytes()).hexdigest() != expected:
                raise ValueError(f"Digest mismatch for {path}. Use a fresh source directory.")
        print(f"Verified {len(hashes)} input files for arXiv:{version}.")


def axis_map(start, stop, value, span):
    """Map two tick positions to value and value + span in data units."""
    if stop <= start:
        raise ValueError("Expected increasing PDF coordinates")

    def convert(t):
        return value + (t - start) / (stop - start) * span

    return convert


def read_drawings(path):
    with fitz.open(path) as doc:
        return doc[0].get_drawings()


def color_match(c, target, tol=0.05):
    if c is None:
        return False
    return len(c) == 3 and all(abs(c[i] - target[i]) < tol for i in range(3))


def extract_axis_ticks(drawings, x0, x1, y0, y1, max_tick=12.0):
    """Return sorted unique x-ticks on bottom axis and y-ticks on left axis."""
    xt, yt = [], []
    for d in drawings:
        if len(d["items"]) != 1 or d["color"] is None or not color_match(d["color"], (0, 0, 0)):
            continue
        it = d["items"][0]
        if it[0] != "l":
            continue
        p1, p2 = it[1], it[2]
        # vertical tick touching bottom axis (y1) or top axis (y0)
        if abs(p1.x - p2.x) < 1e-2 and 1.0 < abs(p1.y - p2.y) < max_tick:
            if abs(p1.y - y1) < 1.0 or abs(p2.y - y1) < 1.0:
                xt.append(round(0.5 * (p1.x + p2.x), 4))
        # horizontal tick touching left axis (x0)
        if abs(p1.y - p2.y) < 1e-2 and 1.0 < abs(p1.x - p2.x) < max_tick:
            if abs(p1.x - x0) < 1.0 or abs(p2.x - x0) < 1.0:
                yt.append(round(0.5 * (p1.y + p2.y), 4))
    return sorted(set(xt)), sorted(set(yt))


def extract_errorbars(drawings, col_rgb, x_map, y_map, y_tol=0.1, min_x=None, max_x=None, min_y=None, max_y=None):
    """Group vertical errorbar segments (items=1, vertical, matching color, fill=None) by x."""
    bars = []
    for d in drawings:
        if len(d["items"]) != 1 or d["fill"] is not None or not color_match(d["color"], col_rgb):
            continue
        it = d["items"][0]
        if it[0] != "l":
            continue
        p1, p2 = it[1], it[2]
        if abs(p1.x - p2.x) < 0.05 and abs(p1.y - p2.y) > y_tol:
            xc = 0.5 * (p1.x + p2.x)
            ylo_pdf, yhi_pdf = max(p1.y, p2.y), min(p1.y, p2.y)
            if min_x is not None and not (min_x <= xc <= max_x):
                continue
            if min_y is not None and not (min_y <= yhi_pdf and ylo_pdf <= max_y):
                continue
            y_mid_pdf = 0.5 * (ylo_pdf + yhi_pdf)
            xv = x_map(xc)
            yc = y_map(y_mid_pdf)
            yerr = 0.5 * abs(y_map(yhi_pdf) - y_map(ylo_pdf))
            bars.append((xv, yc, yerr))
    bars.sort(key=lambda t: t[0])
    return bars


def polygon_band_to_xy(drawing, x_map, y_map):
    """Extract upper and lower envelopes of a filled closed polygon band.

    Splits the closed perimeter between argmin(x) and argmax(x) into its two
    x-monotonic branches and linearly interpolates both onto the sorted union
    of interior x coordinates, avoiding vertex-rounding dropouts.
    """
    pts = []
    for it in drawing["items"]:
        if it[0] == "l":
            pts.append((it[1].x, it[1].y))
            pts.append((it[2].x, it[2].y))
        elif it[0] == "re":
            r = it[1]
            pts.extend([(r.x0, r.y0), (r.x1, r.y0), (r.x1, r.y1), (r.x0, r.y1)])
    # Deduplicate consecutive points and drop closing duplicate
    uniq = []
    for p in pts:
        if not uniq or abs(p[0] - uniq[-1][0]) > 1e-6 or abs(p[1] - uniq[-1][1]) > 1e-6:
            uniq.append(p)
    if len(uniq) > 1 and abs(uniq[0][0] - uniq[-1][0]) < 1e-6 and abs(uniq[0][1] - uniq[-1][1]) < 1e-6:
        uniq.pop()
    data = np.array([(x_map(px), y_map(py)) for px, py in uniq], dtype=float)
    # Rotate perimeter so index 0 is argmin(x)
    i_min = int(np.argmin(data[:, 0]))
    ring = np.roll(data, -i_min, axis=0)
    i_max = int(np.argmax(ring[:, 0]))
    b1 = ring[: i_max + 1]
    b2 = np.vstack([ring[i_max:], ring[0:1]])[::-1]
    # Keep strictly ascending unique x on each branch
    def clean_branch(b):
        order = np.argsort(b[:, 0])
        b = b[order]
        ux, inv = np.unique(np.round(b[:, 0], 10), return_inverse=True)
        uy = np.array([np.mean(b[inv == k, 1]) for k in range(len(ux))])
        return ux, uy
    x1, y1 = clean_branch(b1)
    x2, y2 = clean_branch(b2)
    x_lo = max(x1[0], x2[0])
    x_hi = min(x1[-1], x2[-1])
    xs = np.unique(np.concatenate([x1[(x1 >= x_lo) & (x1 <= x_hi)], x2[(x2 >= x_lo) & (x2 <= x_hi)]]))
    # Thin near-identical x values (< 1e-8)
    keep = [0]
    for k in range(1, len(xs)):
        if xs[k] - xs[keep[-1]] > 1e-8:
            keep.append(k)
    xs = xs[keep]
    yb1 = np.interp(xs, x1, y1)
    yb2 = np.interp(xs, x2, y2)
    lo, hi = np.minimum(yb1, yb2), np.maximum(yb1, yb2)
    # A vertical closing segment has both upper and lower vertices at the
    # same x. Taking a branch mean there spuriously halves the band width.
    for i in (0, -1):
        edge_y = data[np.abs(data[:, 0] - xs[i]) < 1e-8, 1]
        lo[i], hi[i] = np.min(edge_y), np.max(edge_y)
    return np.column_stack([xs, lo, hi])


def write_csv(path, header, rows):
    with open(path, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header)
        for r in rows:
            w.writerow([f"{v:.8g}" if isinstance(v, (float, np.floating)) else v for v in r])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source_root", type=Path, help="parent of src_<id> directories")
    parser.add_argument("--download", action="store_true", help="obtain missing figures from arXiv")
    parser.add_argument("--output-dir", type=Path, default=DATA, help="destination (default: supplied data/)")
    args = parser.parse_args()
    prepare_figures(args.source_root, args.download)
    TMP, OUT = args.source_root, args.output_dir
    OUT.mkdir(parents=True, exist_ok=True)
    # ------------------------------------------------------------------
    # 1. BMW 2025 (arXiv:2305.04570) TFF_disc.pdf: Q^2 * F_disc(-Q^2,-Q^2)
    # ------------------------------------------------------------------
    ds = read_drawings(os.path.join(TMP, "src_2305.04570/figs/TFF_disc.pdf"))
    # Frame: (53.901, 24.472, 202.155, 189.915); x in [0, 3], y in [-0.0008, 0.0004]
    x0, x1, y0, y1 = 53.901, 202.155, 24.472, 189.915
    x_map = axis_map(x0, x1, 0, 3.0)
    y_map = axis_map(y0, y1, 0.0004, -0.0012)
    # Check y=0 line
    y_zero_check = y_map(79.624)
    print(f"[BMW TFF_disc] y(79.624) = {y_zero_check:.3e} (expect 0), dx tick 0.5 -> x({78.613:.3f})={x_map(78.613):.5f}")


    bars_p0 = extract_errorbars(ds, (0.0, 0.0, 0.0), x_map, y_map, y_tol=1.5, min_x=x0 + 0.5, max_x=x1 - 0.5, min_y=55.0, max_y=y1)
    # Filter out grid lines / axis ticks / frame lines: error bars in plot have length < 45 pt and exclude vertical ticks at x=78.613 etc.
    bars_p0 = [(x, y, e) for (x, y, e) in bars_p0 if 0.00001 < e < 0.00025 and y < 0.00015 and x > 0.01]
    # Also remove short x-ticks near bottom y=-0.0008 or top y=0.0004
    bars_p0 = [(x, y, e) for (x, y, e) in bars_p0 if not (abs(y + 0.00078) < 0.00004 or abs(y - 0.00038) < 0.00004)]
    # Deduplicate any double-drawn bars at identical (x,y)
    dedup = []
    for row in bars_p0:
        if not dedup or abs(row[0] - dedup[-1][0]) > 1e-4 or abs(row[1] - dedup[-1][1]) > 1e-6:
            dedup.append(row)
    bars_p0 = dedup

    bars_p1 = extract_errorbars(ds, (0.0, 0.45, 0.7), x_map, y_map, y_tol=1.5, min_x=x0 + 0.5, max_x=x1 - 0.5, min_y=55.0, max_y=y1)
    bars_p1 = [(x, y, e) for (x, y, e) in bars_p1 if 0.00001 < e < 0.00025]

    rows = [("p0", x, y, e) for x, y, e in bars_p0] + [("p1", x, y, e) for x, y, e in bars_p1]
    write_csv(os.path.join(OUT, "bmw2025_tff_disc.csv"), ["frame", "Q2_GeV2", "Q2_Fdisc_GeV", "err_GeV"], rows)

    band_d = [d for d in ds if d["fill"] is not None and color_match(d["fill"], (0.9, 0.12, 0.06))][0]
    band = polygon_band_to_xy(band_d, x_map, y_map)
    write_csv(os.path.join(OUT, "bmw2025_tff_disc_band.csv"), ["Q2_GeV2", "low_GeV", "high_GeV"], band)
    print(f"  extracted p0={len(bars_p0)}, p1={len(bars_p1)}, band_pts={len(band)}")
    # Check p0 against peak visible in plot (-0.00063 around Q2=0.5-0.8)
    print("  BMW p0 sample:", [(round(x, 3), round(y, 6), round(e, 6)) for x, y, e in bars_p0[:5]])
    print("  BMW p0 peak:", min(bars_p0, key=lambda r: r[1]))

    # ------------------------------------------------------------------
    # 2. BMW 2025 (arXiv:2305.04570) amu_disc.pdf: a_mu^{pi0,disc} x 10^11 vs a^2 [fm^2]
    # ------------------------------------------------------------------
    ds = read_drawings(os.path.join(TMP, "src_2305.04570/figs/amu_disc.pdf"))
    # Frame: (29.427, 24.472, 202.155, 189.915); x in [0, 0.02], y in [-1.6, 0.5]
    x0, x1, y0, y1 = 29.427, 202.155, 24.472, 189.915
    # Verify y-ticks: y=0 at 63.865, -0.5 at 103.254, -1.0 at 142.646, 0.5 at 24.472
    dy_half = 103.254 - 63.865  # 39.389 per 0.5 unit
    x_map = axis_map(x0, x1, 0, 0.02)
    y_map = axis_map(y0, y0 + 2 * dy_half, 0.5, -1.0)
    print(f"[BMW amu_disc] y(142.646)={y_map(142.646):.5f} (-1), y(189.915)={y_map(189.915):.5f} (-1.6)")
    # Find filled black circles for exact centers, match vertical errorbars
    pts = []
    for d in ds:
        if d["fill"] is not None and color_match(d["fill"], (0, 0, 0)) and len(d["items"]) == 2:
            r = d["rect"]
            pts.append((0.5 * (r.x0 + r.x1), 0.5 * (r.y0 + r.y1)))
    ebars = []
    for d in ds:
        if len(d["items"]) == 1 and d["fill"] is None and color_match(d["color"], (0, 0, 0)):
            it = d["items"][0]
            if it[0] == "l":
                p1, p2 = it[1], it[2]
                if abs(p1.x - p2.x) < 0.05 and 10.0 < abs(p1.y - p2.y) < 80.0:
                    ebars.append((0.5 * (p1.x + p2.x), min(p1.y, p2.y), max(p1.y, p2.y)))
    bmw_amu_rows = []
    for px, py in sorted(pts):
        m = [e for e in ebars if abs(e[0] - px) < 0.5 and e[1] <= py <= e[2]]
        if m:
            _, yhi, ylo = m[0]
            bmw_amu_rows.append((x_map(px), y_map(py), 0.5 * abs(y_map(yhi) - y_map(ylo))))
    write_csv(os.path.join(OUT, "bmw2025_amu_disc.csv"), ["a2_fm2", "amu_disc_1e11", "err_1e11"], bmw_amu_rows)

    band_d = [d for d in ds if d["fill"] is not None and color_match(d["fill"], (0.0, 0.62, 0.45)) and len(d["items"]) > 10][0]
    band = polygon_band_to_xy(band_d, x_map, y_map)
    write_csv(os.path.join(OUT, "bmw2025_amu_disc_band.csv"), ["a2_fm2", "low_1e11", "high_1e11"], band)
    print(f"  extracted {len(bmw_amu_rows)} ensembles, band at a2=0: {band[0]}")
    for r in bmw_amu_rows:
        print(f"    a^2={r[0]:.5f} fm^2 (a={np.sqrt(r[0]):.4f} fm): {r[1]:+.3f}({r[2]:.3f})")

    # ------------------------------------------------------------------
    # 3. Lin et al. 2025 (arXiv:2411.06349) fqq_dis_24D.pdf
    # ------------------------------------------------------------------
    ds = read_drawings(os.path.join(TMP, "src_2411.06349/fqq_dis_24D.pdf"))
    # Frame: (55.837, 22.675, 279.037, 188.995)
    x0, x1, y0, y1 = 55.837, 279.037, 22.675, 188.995
    xt, yt = extract_axis_ticks(ds, x0, x1, y0, y1, max_tick=10.0)
    print(f"[Lin fqq_dis_24D] xt={xt}, yt={yt}")
    # Matplotlib ticks: xt = [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0], yt = [0.0008, 0.0006, 0.0004, 0.0002, 0.0000] (top to bottom)
    x_map = axis_map(xt[0], xt[-1], 0, 3.0)
    y_map = axis_map(yt[0], yt[-1], 0.0008, -0.0008)
    # Note: yt from sorted ascending y_pdf goes from top (0.0008) to bottom (0.0000)
    d_pt = [d for d in ds if d["fill"] is not None and color_match(d["fill"], (0.12, 0.47, 0.71)) and len(d["items"]) > 10][0]
    d_u1 = [d for d in ds if d["fill"] is not None and color_match(d["fill"], (1.00, 0.50, 0.05)) and len(d["items"]) > 10][0]
    b_pt = polygon_band_to_xy(d_pt, x_map, y_map)
    b_u1 = polygon_band_to_xy(d_u1, x_map, y_map)
    rows = [("point", x, lo, hi, 0.5 * (lo + hi), 0.5 * (hi - lo)) for x, lo, hi in b_pt] + \
           [("U1", x, lo, hi, 0.5 * (lo + hi), 0.5 * (hi - lo)) for x, lo, hi in b_u1]
    write_csv(os.path.join(OUT, "lin2025_fqq_disc_24D.csv"), ["estimator", "Q2_GeV2", "low_GeV", "high_GeV", "mid_GeV", "err_GeV"], rows)
    print(f"  pt peak: {b_pt[np.argmax(0.5*(b_pt[:,1]+b_pt[:,2]))]}, U1 peak: {b_u1[np.argmax(0.5*(b_u1[:,1]+b_u1[:,2]))]}")

    # ------------------------------------------------------------------
    # 4. Mainz 2023 (arXiv:2311.07330) disconnected_contribution_TFF_doublevirt.pdf (E250)
    # ------------------------------------------------------------------
    ds = read_drawings(os.path.join(TMP, "src_2311.07330/disconnected_contribution_TFF_doublevirt.pdf"))
    x0, x1, y0, y1 = 60.841, 417.961, 10.997, 277.109
    xt, yt = extract_axis_ticks(ds, x0, x1, y0, y1, max_tick=10.0)
    print(f"[Mainz E250 DeltaF] xt={xt} (len={len(xt)}), yt={yt} (len={len(yt)})")
    # xt: 0.0, 0.2, ..., 1.4 (8 ticks); yt: 0.01, 0.00, -0.01, ..., -0.05 (7 ticks)
    x_map = axis_map(xt[0], xt[-1], 0, 1.4)
    y_map = axis_map(yt[0], yt[-1], 0.01, -0.06)
    ebars_mz = extract_errorbars(ds, (0.0, 0.0, 1.0), x_map, y_map, y_tol=1.0, min_x=x0 + 1, max_x=x1 - 1, min_y=y0, max_y=y1)
    # Exclude legend bar near bottom right (y < -0.04)
    ebars_mz = [(x, y, e) for x, y, e in ebars_mz if not (x > 0.7 and y < -0.04)]
    write_csv(os.path.join(OUT, "mainz2023_e250_ratio_dv.csv"), ["Q2_GeV2", "Fdisc_over_Fconn", "err"], ebars_mz)
    print(f"  extracted {len(ebars_mz)} points, mean={np.mean([r[1] for r in ebars_mz]):+.5f}")

    # ------------------------------------------------------------------
    # 5. Mainz 2019 (arXiv:1903.09471) Damu_disc_ll.pdf
    # ------------------------------------------------------------------
    ds = read_drawings(os.path.join(TMP, "src_1903.09471/plots/Damu_disc_ll.pdf"))
    x0, x1, y0, y1 = 29.398, 347.101, 24.398, 223.898
    xt, yt = extract_axis_ticks(ds, x0, x1, y0, y1, max_tick=10.0)
    print(f"[Mainz 2019 Damu_disc] xt={xt}, yt={yt}")
    # x in [0, 0.25], y in [-2.5, 0.5]
    x_map = axis_map(x0, x1, 0, 0.25)
    y_map = axis_map(y0, y1, 0.5, -3.0)
    m19_rows = []
    for label, col in [("a0.086", (0.0, 0.0, 1.0)), ("a0.064", (1.0, 0.0, 0.0)), ("a0.050", (0.0, 0.5, 0.0))]:
        eb = extract_errorbars(ds, col, x_map, y_map, y_tol=5.0, min_x=x0 + 5, max_x=x1 - 5, min_y=y0, max_y=y1 - 20)
        for x, y, e in eb:
            m19_rows.append((label, x, y, e))
    write_csv(os.path.join(OUT, "mainz2019_damu_disc.csv"), ["lattice_spacing", "mK2_minus_mpi2_GeV2", "Damu_disc_1e11", "err_1e11"], m19_rows)
    print(f"  extracted {len(m19_rows)} points:", [(a, round(x, 4), round(y, 3), round(e, 3)) for a, x, y, e in m19_rows])

    # ------------------------------------------------------------------
    # 6. ETMC 2023 (arXiv:2308.12458) cC211 & cD211 orbit 10
    # ------------------------------------------------------------------
    for ens in ["cC211", "cD211"]:
        cdir = ens[:2]
        pdf_p = os.path.join(TMP, f"src_2308.12458/fig/{cdir}/amplitudes/plots_tilde_A_wraparound_parts_selection_{ens}_orbit10_rev.pdf")
        ds = read_drawings(pdf_p)
        x0, x1, y0, y1 = 43.770, 244.179, 16.146, 155.478
        xt, yt = extract_axis_ticks(ds, x0, x1, y0, y1, max_tick=10.0)
        print(f"[ETMC {ens}] xt={xt}, yt={yt}")
        # xt: -20, -10, 0, 10, 20; yt (top to bottom): 6, 5, 4, 3, 2, 1, 0, -1 (x 1e-2)
        x_map = axis_map(xt[0], xt[-1], -20, 40.0)
        y_map = axis_map(yt[0], yt[-1], 0.06, -0.07)
        # Check which series colors exist
        cols = {
            "full": (0.0, 0.0, 0.0),
            "conn": (0.9, 0.62, 0.0),
            "10xVdisc_l": (0.34, 0.71, 0.91),
            "10xVdisc_s": (0.0, 0.62, 0.45),
            "10xVdisc_c": (0.94, 0.89, 0.26),
        }
        et_rows = []
        for name, col in cols.items():
            eb = extract_errorbars(ds, col, x_map, y_map, y_tol=0.1, min_x=x0 + 1, max_x=x1 - 1, min_y=y0, max_y=y1)
            # exclude legend area (x_tau > 4 and y > 2.5e-2)
            eb = [(x, y, e) for x, y, e in eb if not (x > 4.0 and y > 2.5e-2)]
            # Deduplicate by nearest integer tau
            by_tau = {}
            for x, y, e in eb:
                t = int(round(x))
                if abs(x - t) < 0.35:
                    if t not in by_tau or e > by_tau[t][1]:
                        by_tau[t] = (y, e)
            if sorted(by_tau) != list(range(-20, 21)):
                raise ValueError(f"Unexpected ETMC {ens} {name} time samples")
            for t in sorted(by_tau):
                y, e = by_tau[t]
                et_rows.append((name, t, y, e))
        write_csv(os.path.join(OUT, f"etmc2023_{ens}_Atilde.csv"), ["component", "tau_a", "Atilde", "err"], et_rows)
        # Print tau=0 summary
        t0 = {n: (y, e) for n, t, y, e in et_rows if t == 0}
        print(f"  {ens} tau=0:", {k: (round(v[0], 6), round(v[1], 6)) for k, v in t0.items()})

    # ------------------------------------------------------------------
    # 7. Su, Liu, Sun 2026 (arXiv:2607.27868) sumover.pdf (C24P29)
    # ------------------------------------------------------------------
    ds = read_drawings(os.path.join(TMP, "src_2607.27868/figure/sumover.pdf"))
    x0, x1, y0, y1 = 51.050, 704.702, 36.888, 385.000
    xt, yt = extract_axis_ticks(ds, x0, x1, y0, y1, max_tick=10.0)
    print(f"[Su 2026 sumover] xt={xt}, yt={yt}")
    # xt: -20,-15,-10,-5,0,5,10,15,20; yt (top to bottom): 25, 20, 15, 10, 5, 0
    x_map = axis_map(xt[0], xt[-1], -20, 40.0)
    y_map = axis_map(yt[0], yt[-1], 25.0, -25.0)
    su_rows = []
    for name, col in [("full", (0.30, 0.69, 0.29)), ("conn", (0.13, 0.40, 0.67)), ("100xdisc", (0.70, 0.09, 0.17))]:
        # The two shortest error bars in the connected series are below 0.04 pt.
        eb = extract_errorbars(ds, col, x_map, y_map, y_tol=0.01, min_x=x0 + 1, max_x=x1 - 1, min_y=y0, max_y=y1)
        eb = [(x, y, e) for x, y, e in eb if not (x > 2.0 and y > 17.0)]
        by_tau = {int(round(x)): (x, y, e) for x, y, e in eb}
        if sorted(by_tau) != list(range(-18, 19)):
            raise ValueError(f"Unexpected Su {name} time samples")
        for t in sorted(by_tau):
            xv, yv, ev = by_tau[t]
            su_rows.append((name, t, xv, yv, ev))
    write_csv(os.path.join(OUT, "su2026_c24p29_Atau.csv"), ["component", "tau_a", "tau_plot", "A_GeV", "err_GeV"], su_rows)
    for nm in ["full", "conn", "100xdisc"]:
        s0 = [r for r in su_rows if r[0] == nm and r[1] == 0]
        print(f"  Su2026 {nm} count={len([r for r in su_rows if r[0]==nm])}, tau=0={s0}")

    # ------------------------------------------------------------------
    # 7b. Lin 2025 (arXiv:2411.06349) amu_rslice.pdf
    # ------------------------------------------------------------------
    ds = read_drawings(os.path.join(TMP, "src_2411.06349/amu_rslice.pdf"))
    x0, x1, y0, y1 = 46.512, 325.512, 24.203, 190.523
    xt, yt = extract_axis_ticks(ds, x0, x1, y0, y1, max_tick=10.0)
    # xt: 0.0 to 4.0 by 0.5; yt (top to bottom): 60, 40, 20, 0, -20
    x_map = axis_map(xt[0], xt[-1], 0, 4.0)
    y_map = axis_map(yt[0], yt[-1], 60.0, -80.0)
    rs_rows = []
    for name, col in [("conn_64I", (0.12, 0.47, 0.71)), ("10xdisc_64I", (1.0, 0.5, 0.05)), ("10xdisc_24D", (0.17, 0.63, 0.17))]:
        # The first nonzero-radius bars are only 0.012 and 0.063 pt long
        # in the two disconnected series. The zero-height origin adds nothing.
        eb = extract_errorbars(ds, col, x_map, y_map, y_tol=0.001, min_x=x0 + 0.5, max_x=x1 - 0.5, min_y=y0, max_y=y1)
        eb = [(x, y, e) for x, y, e in eb if not (x > 2.3 and y > 28.0)]
        for x, y, e in eb:
            rs_rows.append((name, x, y, e))
    write_csv(os.path.join(OUT, "lin2025_amu_rslice.csv"), ["series", "r_fm", "integrand_1e11_per_fm", "err"], rs_rows)
    # Each series has the same 19 positive-radius bins. The Riemann sums
    # with the rescaling of the disconnected series are made by the analysis.
    for nm in ["conn_64I", "10xdisc_64I", "10xdisc_24D"]:
        radii = sorted(r[1] for r in rs_rows if r[0] == nm)
        assert len(radii) == 19 and 0.22 < radii[0] < 0.23 and 3.95 < radii[-1] < 3.97
        print(f"  [Lin rslice] {nm}: n={len(radii)}, r_min={radii[0]:.4f}, r_max={radii[-1]:.4f}")

    # ------------------------------------------------------------------
    # 8. Mainz 2023 (arXiv:2311.07330) disconnected_and_connected_A1.pdf (E250)
    # ------------------------------------------------------------------
    ds = read_drawings(os.path.join(TMP, "src_2311.07330/disconnected_and_connected_A1.pdf"))
    x0, x1, y0, y1 = 60.841, 417.961, 7.200, 273.312
    xt, yt = extract_axis_ticks(ds, x0, x1, y0, y1, max_tick=10.0)
    print(f"[Mainz E250 A1] xt={xt}, yt={yt}")
    x_map = axis_map(xt[0], xt[-1], -20, 40.0)
    y_map = axis_map(yt[0], yt[-1], 0.04, -0.05)
    e250_a1 = []
    for name, col in [("conn", (0.0, 0.5, 0.0)), ("-10xdisc", (1.0, 0.0, 0.0))]:
        eb = extract_errorbars(ds, col, x_map, y_map, y_tol=0.1, min_x=x0 + 1, max_x=x1 - 1, min_y=y0, max_y=y1)
        eb = [(x, y, e) for x, y, e in eb if not (x > 6.0 and y > 0.030)]
        for x, y, e in eb:
            e250_a1.append((name, int(round(x)), y, e))
    write_csv(os.path.join(OUT, "mainz2023_e250_A1.csv"), ["component", "tau_a", "A1", "err"], e250_a1)
    print("  E250 A1 tau=0:", [r for r in e250_a1 if r[1] == 0])

    # ------------------------------------------------------------------
    # 9. Mainz 2019 ancillary TFF.dat (copy for self-contained HLbL check)
    # ------------------------------------------------------------------
    shutil.copyfile(os.path.join(TMP, "src_1903.09471/anc/TFF.dat"), os.path.join(OUT, "mainz2019_TFF.dat"))
    print("Wrote files to", OUT)


if __name__ == "__main__":
    main()
