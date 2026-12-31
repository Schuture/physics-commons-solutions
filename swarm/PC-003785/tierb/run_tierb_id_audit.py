#!/usr/bin/env python3
"""
Initial-data shear and mean-curvature audit for PC-003785 Tier B (3+1D octant BSSN).
Quantifies the constraint-induced longitudinal traceless extrinsic curvature A_ij
and mean curvature K across T3, FLRW, and AF boundaries for matched peak-L4 profiles
(and legacy additive FLRW profiles for direct comparison) across oblate (c/a=0.5),
spherical (c/a=1.0), and prolate (c/a=2.0) lumps at:
  1. Reviewer benchmark: spherical R_vol = 4.667, n = 40 (T3 L=14, FLRW/AF L=24)
  2. Matched R_vol = 3.0, n = 48 (T3 L=12, FLRW/AF L=24)
  3. Matched near-60 R_vol (oblate 5.715, spherical 5.054, prolate 5.474), n = 48 (T3 L=14, FLRW/AF L=24)

Outputs: tierb_initial_shear_K.csv

Usage:
  OMP_NUM_THREADS=2 python3 -u run_tierb_id_audit.py
"""

import csv
import json
import math
import os
import subprocess
import time
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

from scipy import integrate, optimize

OUT_DIR = Path(__file__).resolve().parent
SRC = OUT_DIR / "bssn3d_oct.cpp"
BUILD_DIR = Path(os.environ.get("TMPDIR", str(OUT_DIR)))
BUILD_DIR.mkdir(parents=True, exist_ok=True)
BIN = BUILD_DIR / "bssn3d_oct_rev"


def compile_solver():
    if not BIN.exists() or SRC.stat().st_mtime > BIN.stat().st_mtime:
        subprocess.check_call(
            ["g++", "-O3", "-std=c++17", "-fopenmp", "-Wall", "-Wextra", str(SRC), "-o", str(BIN)]
        )


def flrw_N(phi0):
    def rhs(N, y):
        p, v = y
        H = math.sqrt((8.0 * math.pi / 3.0) * (0.5 * v * v + 0.5 * p * p))
        return [v / H, -3.0 * v - p / H]

    def ev(N, y):
        p, v = y
        return 1.0 - 4.0 * math.pi * v * v / ((8.0 * math.pi / 3.0) * (0.5 * v * v + 0.5 * p * p))

    ev.terminal = True
    ev.direction = -1
    sol = integrate.solve_ivp(rhs, (0.0, 200.0), [phi0, 0.0], events=ev, rtol=1e-11, atol=1e-13)
    return float(sol.t_events[0][0]) if len(sol.t_events[0]) else float(sol.t[-1])


def ac_from_Rvol(R_vol, ratio):
    return R_vol * (ratio ** (-1.0 / 3.0)), R_vol * (ratio ** (2.0 / 3.0))


def main():
    compile_solver()
    phi65 = optimize.brentq(lambda p: flrw_N(p) - 65.0, 2.5, 4.0)
    m65 = math.sqrt(3.0 / (4.0 * math.pi)) / phi65

    cases = []
    # 1. Spherical R_vol=4.667, n=40 (matched L4 + legacy additive FLRW)
    for dom, pmode, L, lam, pbg in [
        ("T3",   "lp",       14.0, 0.0, 0.55),
        ("FLRW", "lp",       24.0, 2.8, 0.55),
        ("FLRW", "additive", 24.0, 2.8, 0.55),
        ("AF",   "lp",       24.0, 2.8, 0.00),
    ]:
        cases.append(("sph_4667_n40", "spherical", 1.0, 4.667, dom, pmode, 40, L, lam, pbg))

    # 2. Matched R_vol=3.0, n=48
    for ratio, shape in [(0.5, "oblate"), (1.0, "spherical"), (2.0, "prolate")]:
        for dom, pmode, L, lam, pbg in [
            ("T3",   "lp", 12.0, 0.0, 0.55),
            ("FLRW", "lp", 24.0, 2.8, 0.55),
            ("AF",   "lp", 24.0, 2.8, 0.00),
        ]:
            cases.append(("matched_Rvol3_n48", shape, ratio, 3.0, dom, pmode, 48, L, lam, pbg))

    # 3. Matched near-60 R_vol (AF threshold radii), n=48 (matched L4 + legacy additive FLRW)
    for ratio, shape, Rv in [(0.5, "oblate", 5.715), (1.0, "spherical", 5.054), (2.0, "prolate", 5.474)]:
        for dom, pmode, L, lam, pbg in [
            ("T3",   "lp",       14.0, 0.0, 0.55),
            ("FLRW", "lp",       24.0, 2.8, 0.55),
            ("FLRW", "additive", 24.0, 2.8, 0.55),
            ("AF",   "lp",       24.0, 2.8, 0.00),
        ]:
            cases.append(("near60_n48", shape, ratio, Rv, dom, pmode, 48, L, lam, pbg))

    rows = []
    for group, shape, ratio, Rv, dom, pmode, n, L, lam, pbg in cases:
        a, c = ac_from_Rvol(Rv, ratio)
        t0 = time.time()
        cmd = [
            str(BIN), "--dom", dom, "--prof_mode", pmode, "--prof_p", "4", "--per_norm", "0",
            "--n", str(n), "--L", str(L), "--lam", str(lam),
            "--a", f"{a:.6f}", "--c", f"{c:.6f}",
            "--phi0", f"{phi65:.10f}", "--phi_bg", str(pbg), "--m", f"{m65:.10f}",
            "--sor_max", "1500", "--sor_tol", "1e-8", "--id_only",
        ]
        r = json.loads(subprocess.check_output(cmd).decode().strip())
        row = {
            "group": group, "shape": shape, "c_over_a": ratio, "R_vol": Rv,
            "domain": dom, "prof_mode": pmode, "n": n, "L": L,
            "max_abs_Aij": round(r["max_abs_Aij"], 4),
            "max_sqrt_A2": round(r["max_sqrt_A2"], 4),
            "max_omA": round(r["max_omA"], 4),
            "A_0_norm": round(r["A_0_norm"], 4),
            "A_zz_0": round(r["A_zz_0"], 4),
            "K_bg": round(r["K_bg"], 4),
            "K_0": round(r["K_0"], 4),
            "K_corner": round(r["K_corner"], 4),
        }
        rows.append(row)
        print(
            f"{group:17s} {shape:9s} {dom:4s}({pmode[:3]}) R={Rv:5.3f} n={n}: "
            f"max|A|={row['max_sqrt_A2']:.4f} max|Aij|={row['max_abs_Aij']:.4f} "
            f"omA={row['max_omA']:.4f} A0={row['A_0_norm']:.4f} "
            f"K_bg={row['K_bg']:.4f} K0={row['K_0']:.4f} Kcor={row['K_corner']:.4f} ({time.time()-t0:.1f}s)"
        )

    out_csv = OUT_DIR / "tierb_initial_shear_K.csv"
    keys = [
        "group", "shape", "c_over_a", "R_vol", "domain", "prof_mode", "n", "L",
        "max_abs_Aij", "max_sqrt_A2", "max_omA", "A_0_norm", "A_zz_0",
        "K_bg", "K_0", "K_corner",
    ]
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)
    print(f"Wrote {out_csv} ({len(rows)} rows).")


if __name__ == "__main__":
    main()
