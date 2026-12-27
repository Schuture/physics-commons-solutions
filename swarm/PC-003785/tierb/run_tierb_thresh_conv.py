#!/usr/bin/env python3
"""
Threshold resolution study for PC-003785 Tier B (3+1D octant BSSN):
Computes 60 e-fold critical proper-volume radii R_vol^(60) across all three
l=2 shapes (oblate c/a=0.5, spherical c/a=1.0, prolate c/a=2.0) and all three
boundary domains (T3 L=14, FLRW L=24 lam=2.8, AF L=24 lam=2.8) at n = 32, 48,
plus high-resolution verification points at n = 64 (T3) and n = 56 (FLRW).

Evaluates runs at fixed late time t = 4.0 (stop_on_infl = 0, eliminating
step-dependent check_every stopping jitter) and records both:
  - N_extrap   : cell-center (dx0/2, dx0/2, dx0/2) diagnostic (as in original run_tierb.py)
  - N_extrap_0 : O(dx0^4) origin-extrapolated diagnostic at (0, 0, 0)
along with initial longitudinal shear (max |A_ij|, max sqrt(A_ij A^ij), max omega_A)
and mean curvature (K_bg, K_0, K_min, K_corner).

Usage:
  OMP_NUM_THREADS=2 python3 -u run_tierb_thresh_conv.py [--resume]
"""

import csv
import json
import math
import os
import subprocess
import sys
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
        print(f"Compiling {SRC} -> {BIN}...")
        subprocess.check_call(
            ["g++", "-O3", "-std=c++17", "-fopenmp", "-Wall", "-Wextra", str(SRC), "-o", str(BIN)]
        )


def run_bssn(args, timeout=900):
    t0 = time.time()
    out = subprocess.check_output([str(BIN)] + [str(x) for x in args], timeout=timeout).decode().strip()
    d = json.loads(out)
    d["wall_s"] = round(time.time() - t0, 3)
    return d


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
    a = R_vol * (ratio ** (-1.0 / 3.0))
    c = R_vol * (ratio ** (2.0 / 3.0))
    return a, c


def linear_R60(r1, n1, r2, n2):
    slope = (n2 - n1) / (r2 - r1)
    r60 = r1 + (60.0 - n1) / slope
    return r60, slope


def save_outputs(runs, summary, meta):
    with open(OUT_DIR / "results_tierb_thresh_conv.json", "w") as f:
        json.dump({"meta": meta, "summary": summary, "runs": runs}, f, indent=2)
    if runs:
        keys = sorted({k for r in runs for k in r.keys()})
        with open(OUT_DIR / "tierb_thresh_conv_runs.csv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=keys)
            w.writeheader()
            w.writerows(runs)
    if summary:
        keys = sorted({k for r in summary for k in r.keys()})
        with open(OUT_DIR / "tierb_thresh_conv_summary.csv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=keys)
            w.writeheader()
            w.writerows(summary)


def main():
    t_start = time.time()
    compile_solver()

    phi65 = optimize.brentq(lambda p: flrw_N(p) - 65.0, 2.5, 4.0)
    m65 = math.sqrt(3.0 / (4.0 * math.pi)) / phi65
    print(f"Calibrated quad_65: phi0={phi65:.8f}, m={m65:.8f}")

    shapes = [
        ("oblate", 0.5),
        ("spherical", 1.0),
        ("prolate", 2.0),
    ]
    doms = [
        ("T3",   "T3",   14.0, 0.0, 0.55),
        ("FLRW", "FLRW", 24.0, 2.8, 0.55),
        ("AF",   "AF",   24.0, 2.8, 0.00),
    ]
    # Tight brackets centered on expected origin-extrapolated R_vol^(60) at fixed t=4.0
    brackets = {
        ("oblate",    "T3"):   (5.00, 5.20),
        ("oblate",    "FLRW"): (5.00, 5.20),
        ("oblate",    "AF"):   (5.60, 5.80),
        ("spherical", "T3"):   (4.50, 4.66),
        ("spherical", "FLRW"): (4.50, 4.66),
        ("spherical", "AF"):   (4.96, 5.14),
        ("prolate",   "T3"):   (4.85, 5.05),
        ("prolate",   "FLRW"): (4.85, 5.05),
        ("prolate",   "AF"):   (5.38, 5.58),
    }

    resume = "--resume" in sys.argv[1:]
    runs = []
    summary = []
    meta = {"phi65": phi65, "m65": m65, "tmax": 4.0, "stop_on_infl": 0, "sor_max": 1500}
    done_keys = set()
    n48_info = {}
    res_path = OUT_DIR / "results_tierb_thresh_conv.json"
    if resume and res_path.exists():
        prev = json.loads(res_path.read_text())
        runs = prev.get("runs", [])
        summary = prev.get("summary", [])
        for s in summary:
            done_keys.add((s["shape"], s["domain"], s["n"]))
            if s["n"] == 48:
                n48_info[(s["shape"], s["domain"])] = (s["R60_orig"], s["slope_orig"], s["slope_cell"])
        print(f"Resumed from {res_path}: {len(runs)} runs, {len(summary)} summary entries already complete.")

    def eval_point(shape, ratio, label, dom, L, lam, pbg, n, Rv, sor_max=1500):
        a, c = ac_from_Rvol(Rv, ratio)
        r = run_bssn([
            "--dom", dom, "--n", n, "--L", L, "--lam", lam,
            "--a", f"{a:.6f}", "--c", f"{c:.6f}",
            "--phi0", f"{phi65:.10f}", "--phi_bg", pbg, "--m", f"{m65:.10f}",
            "--tmax", "4.0", "--stop_on_infl", "0", "--sor_max", sor_max,
        ])
        rec = {
            "shape": shape, "c_over_a": ratio, "domain": label, "n": n, "L": L,
            "R_vol": round(Rv, 6), "a": round(a, 5), "c": round(c, 5),
            "dx0": r["dx0"], "t_final": r["t_final"],
            "N_c": r["N_c"], "N_extrap": r["N_extrap"],
            "N_c_0": r["N_c_0"], "N_extrap_0": r["N_extrap_0"],
            "K_bg": r["K_bg"], "K_0": r["K_0"], "K_min": r["K_min"], "K_corner": r["K_corner"],
            "max_abs_Aij": r["max_abs_Aij"], "max_sqrt_A2": r["max_sqrt_A2"],
            "max_omA": r["max_omA"], "A_0_norm": r["A_0_norm"],
            "id_H_l2": r["id_H_l2"], "id_M_l2": r["id_M_l2"],
            "H_l2": r["max_H_l2"], "M_l2": r["max_M_l2"],
            "infl": r["infl_confirmed"], "bh": r["ever_bh"], "blew": r["blew_up"],
            "bdry_hit": r["bdry_hit_x"] or r["bdry_hit_z"],
            "wall_s": r["wall_s"],
        }
        runs.append(rec)
        print(
            f"  [{shape:9s} {label:4s} n={n:2d} R={Rv:.4f}] ({r['wall_s']:5.1f}s) "
            f"N_cell={r['N_extrap']:.4f} N_orig={r['N_extrap_0']:.4f} "
            f"idH={r['id_H_l2']:.1e} H={r['max_H_l2']:.1e} bdry={rec['bdry_hit']}"
        )
        return rec

    # Stage 1 & 2: Full 2-point bracket (extended if needed) at n = 32 and n = 48
    for n in [32, 48]:
        print(f"\n=== Resolution n = {n} (fixed t = 4.0, all 3 shapes x 3 domains) ===")
        for shape, ratio in shapes:
            for label, dom, L, lam, pbg in doms:
                if (shape, label, n) in done_keys:
                    continue
                r1, r2 = brackets[(shape, label)]
                rec1 = eval_point(shape, ratio, label, dom, L, lam, pbg, n, r1)
                rec2 = eval_point(shape, ratio, label, dom, L, lam, pbg, n, r2)
                pts = [(r1, rec1), (r2, rec2)]
                if rec1["N_extrap_0"] > 60.0:
                    r0 = round(r1 - 0.16, 4)
                    rec0 = eval_point(shape, ratio, label, dom, L, lam, pbg, n, r0)
                    pts.insert(0, (r0, rec0))
                elif rec2["N_extrap_0"] < 60.0:
                    r3 = round(r2 + 0.16, 4)
                    rec3 = eval_point(shape, ratio, label, dom, L, lam, pbg, n, r3)
                    pts.append((r3, rec3))
                pa, pb = pts[0], pts[-1]
                for i in range(len(pts) - 1):
                    if pts[i][1]["N_extrap_0"] <= 60.0 <= pts[i + 1][1]["N_extrap_0"]:
                        pa, pb = pts[i], pts[i + 1]
                        break
                r60_0, slope_0 = linear_R60(pa[0], pa[1]["N_extrap_0"], pb[0], pb[1]["N_extrap_0"])
                r60_c, slope_c = linear_R60(pa[0], pa[1]["N_extrap"],   pb[0], pb[1]["N_extrap"])
                srow = {
                    "shape": shape, "c_over_a": ratio, "domain": label, "n": n, "L": L,
                    "method": "2pt_bracket_t4",
                    "R_lo": pa[0], "R_hi": pb[0],
                    "N0_lo": pa[1]["N_extrap_0"], "N0_hi": pb[1]["N_extrap_0"],
                    "Nc_lo": pa[1]["N_extrap"],   "Nc_hi": pb[1]["N_extrap"],
                    "R60_orig": round(r60_0, 5), "slope_orig": round(slope_0, 4),
                    "R60_cell": round(r60_c, 5), "slope_cell": round(slope_c, 4),
                    "H_l2_hi": pb[1]["H_l2"],
                }
                summary.append(srow)
                done_keys.add((shape, label, n))
                if n == 48:
                    n48_info[(shape, label)] = (r60_0, slope_0, slope_c)
                print(
                    f"    -> {shape:9s} {label:4s} n={n}: "
                    f"R60_orig={r60_0:.4f} (slope={slope_0:.3f}), R60_cell={r60_c:.4f}"
                )
        save_outputs(runs, summary, meta)

    # Stage 3: High-resolution verification at n = 64 (T3) and n = 56 (FLRW) right at R60_orig(n=48)
    print("\n=== Stage 3: High-res verification (n=64 for T3; n=56 for FLRW) ===")
    for shape, ratio in shapes:
        for label, dom, L, lam, pbg in doms:
            if label == "AF":
                continue
            n_hi = 64 if label == "T3" else 56
            if (shape, label, n_hi) in done_keys:
                continue
            r_ref, slope_0, slope_c = n48_info[(shape, label)]
            rec = eval_point(shape, ratio, label, dom, L, lam, pbg, n_hi, r_ref, sor_max=1500)
            r60_0_hi = r_ref + (60.0 - rec["N_extrap_0"]) / slope_0
            r60_c_hi = r_ref + (60.0 - rec["N_extrap"]) / slope_c
            srow = {
                "shape": shape, "c_over_a": ratio, "domain": label, "n": n_hi, "L": L,
                "method": "1pt_n48slope_t4",
                "R_lo": round(r_ref, 5), "R_hi": round(r_ref, 5),
                "N0_lo": rec["N_extrap_0"], "N0_hi": rec["N_extrap_0"],
                "Nc_lo": rec["N_extrap"],   "Nc_hi": rec["N_extrap"],
                "R60_orig": round(r60_0_hi, 5), "slope_orig": round(slope_0, 4),
                "R60_cell": round(r60_c_hi, 5), "slope_cell": round(slope_c, 4),
                "H_l2_hi": rec["H_l2"],
            }
            summary.append(srow)
            done_keys.add((shape, label, n_hi))
            print(
                f"    -> {shape:9s} {label:4s} n={n_hi}: "
                f"R60_orig={r60_0_hi:.4f}, R60_cell={r60_c_hi:.4f}"
            )
            save_outputs(runs, summary, meta)

    meta["total_wall_s"] = round(time.time() - t_start, 2)
    save_outputs(runs, summary, meta)
    print(f"\nCompleted threshold resolution study in {meta['total_wall_s']:.1f}s!")


if __name__ == "__main__":
    main()
