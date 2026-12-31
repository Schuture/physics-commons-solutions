#!/usr/bin/env python3
"""
Matched-profile threshold resolution study for PC-003785 Tier B (3+1D octant BSSN):
  Stage 0: Direct profile-matching audit at n = 32, t = 2.0 at the AF 60 e-fold radii
           comparing AF, FLRW (legacy additive), FLRW (un-normalized lp_raw p=4),
           FLRW (peak-matched lp p=4), FLRW (lp p=6 where stable), and T3 (L=14, lp p=4).
  Stage 1: Full 2-point bracketed fixed-time (t = 4.0) 60 e-fold critical proper-volume
           radii R_vol^(60) across all three l=2 shapes (oblate 0.5, spherical 1.0, prolate 2.0)
           and all three domains (T3 L=14, FLRW L=24 lam=2.8, AF L=24 lam=2.8) using the
           matched peak-L4 profile (per_norm=0) at n = 48 (plus n = 32 for AF all shapes and
           spherical FLRW/T3, where the L4 transition elbow is stable at n = 32).
  Stage 2: High-resolution verification at n = 56 (FLRW) and n = 64 (T3) right at R60_orig(n=48).

Outputs:
  - tierb_matched_profile_check.csv
  - results_tierb_thresh_conv.json
  - tierb_thresh_conv_runs.csv
  - tierb_thresh_conv_summary.csv

Usage:
  OMP_NUM_THREADS=2 python3 -u run_tierb_thresh_conv.py [--resume] [--skip_hires]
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


def save_outputs(prof_chk, runs, summary, meta):
    with open(OUT_DIR / "results_tierb_thresh_conv.json", "w") as f:
        json.dump({"meta": meta, "profile_check_n32_t2": prof_chk, "summary": summary, "runs": runs}, f, indent=2)
    if prof_chk:
        keys = sorted({k for r in prof_chk for k in r.keys()})
        with open(OUT_DIR / "tierb_matched_profile_check.csv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=keys)
            w.writeheader()
            w.writerows(prof_chk)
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
    # Tight brackets centered on matched R_vol^(60) (~AF threshold radii) at fixed t=4.0
    brackets = {
        "oblate":    (5.60, 5.80),
        "spherical": (4.96, 5.14),
        "prolate":   (5.38, 5.58),
    }

    resume = "--resume" in sys.argv[1:]
    skip_hires = "--skip_hires" in sys.argv[1:]
    prof_chk = []
    runs = []
    summary = []
    meta = {
        "phi65": phi65, "m65": m65, "tmax": 4.0, "stop_on_infl": 0, "sor_max": 1500,
        "prof_mode": "lp", "prof_p": 4.0, "per_norm": 0,
    }
    done_prof = set()
    done_keys = set()
    n48_info = {}
    res_path = OUT_DIR / "results_tierb_thresh_conv.json"
    if resume and res_path.exists():
        prev = json.loads(res_path.read_text())
        prof_chk = prev.get("profile_check_n32_t2", [])
        runs = prev.get("runs", [])
        summary = prev.get("summary", [])
        for r in prof_chk:
            done_prof.add((r["shape"], r["label"]))
        for s in summary:
            done_keys.add((s["shape"], s["domain"], s["n"]))
            if s["n"] == 48:
                n48_info[(s["shape"], s["domain"])] = (s["R60_orig"], s["slope_orig"], s["slope_cell"])
        print(f"Resumed: {len(prof_chk)} prof_chk, {len(runs)} runs, {len(summary)} summary entries.")

    # Stage 0: Direct profile-matching audit at n=32, t=2.0 at AF threshold radii
    print("\n=== Stage 0: Profile-matching audit at n = 32, t = 2.0 (AF threshold radii) ===")
    af_rad = [("oblate", 0.5, 5.7147), ("spherical", 1.0, 5.0540), ("prolate", 2.0, 5.4742)]
    for shape, ratio, Rv in af_rad:
        a, c = ac_from_Rvol(Rv, ratio)
        specs = [
            ("AF",            "AF",   24.0, 2.8, 0.00, "lp",       4),
            ("FLRW_additive", "FLRW", 24.0, 2.8, 0.55, "additive", 1),
            ("FLRW_lp_raw4",  "FLRW", 24.0, 2.8, 0.55, "lp_raw",   4),
            ("FLRW_lp4",      "FLRW", 24.0, 2.8, 0.55, "lp",       4),
            ("T3_L14_lp4",    "T3",   14.0, 0.0, 0.55, "lp",       4),
        ]
        if shape != "oblate":
            specs.append(("FLRW_lp6", "FLRW", 24.0, 2.8, 0.55, "lp", 6))
        for lbl, dom, L, lam, pbg, pm, pp in specs:
            if (shape, lbl) in done_prof:
                continue
            r = run_bssn([
                "--dom", dom, "--prof_mode", pm, "--prof_p", pp, "--per_norm", "0",
                "--n", "32", "--L", L, "--lam", lam,
                "--a", f"{a:.6f}", "--c", f"{c:.6f}",
                "--phi0", f"{phi65:.10f}", "--phi_bg", pbg, "--m", f"{m65:.10f}",
                "--tmax", "2.0", "--stop_on_infl", "0", "--sor_max", "1500",
            ])
            rec = {
                "shape": shape, "c_over_a": ratio, "R_vol": Rv, "label": lbl, "domain": dom,
                "prof_mode": pm, "prof_p": pp, "n": 32, "tmax": 2.0,
                "N_extrap": r["N_extrap"], "N_extrap_0": r["N_extrap_0"],
                "A_0_norm": r["A_0_norm"], "max_sqrt_A2": r["max_sqrt_A2"], "K_bg": r["K_bg"],
                "id_H_l2": r["id_H_l2"], "H_l2": r["max_H_l2"],
                "blew": r["blew_up"], "wall_s": r["wall_s"],
            }
            prof_chk.append(rec)
            done_prof.add((shape, lbl))
            print(
                f"  [{shape:9s} {lbl:13s}] N_cell={r['N_extrap']:.4f} N_orig={r['N_extrap_0']:.4f} "
                f"A0={r['A_0_norm']:.3f} |A|={r['max_sqrt_A2']:.3f} H={r['max_H_l2']:.1e} ({r['wall_s']:.1f}s)"
            )
    save_outputs(prof_chk, runs, summary, meta)

    def eval_point(shape, ratio, label, dom, L, lam, pbg, n, Rv, sor_max=1500):
        a, c = ac_from_Rvol(Rv, ratio)
        r = run_bssn([
            "--dom", dom, "--prof_mode", "lp", "--prof_p", "4", "--per_norm", "0",
            "--n", n, "--L", L, "--lam", lam,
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
            f"blew={r['blew_up']} H={r['max_H_l2']:.1e} bdry={rec['bdry_hit']}"
        )
        return rec

    # Stage 1a: n = 32 where stable at t = 4.0 (all AF shapes, plus spherical FLRW and T3)
    print("\n=== Stage 1a: Resolution n = 32 (fixed t = 4.0; AF all shapes + spherical FLRW/T3) ===")
    for shape, ratio in shapes:
        for label, dom, L, lam, pbg in doms:
            if label != "AF" and shape != "spherical":
                continue
            if (shape, label, 32) in done_keys:
                continue
            r1, r2 = brackets[shape]
            rec1 = eval_point(shape, ratio, label, dom, L, lam, pbg, 32, r1)
            rec2 = eval_point(shape, ratio, label, dom, L, lam, pbg, 32, r2)
            r60_0, slope_0 = linear_R60(r1, rec1["N_extrap_0"], r2, rec2["N_extrap_0"])
            r60_c, slope_c = linear_R60(r1, rec1["N_extrap"],   r2, rec2["N_extrap"])
            srow = {
                "shape": shape, "c_over_a": ratio, "domain": label, "n": 32, "L": L,
                "method": "2pt_bracket_t4",
                "R_lo": r1, "R_hi": r2,
                "N0_lo": rec1["N_extrap_0"], "N0_hi": rec2["N_extrap_0"],
                "Nc_lo": rec1["N_extrap"],   "Nc_hi": rec2["N_extrap"],
                "R60_orig": round(r60_0, 5), "slope_orig": round(slope_0, 4),
                "R60_cell": round(r60_c, 5), "slope_cell": round(slope_c, 4),
                "H_l2_hi": rec2["H_l2"],
            }
            summary.append(srow)
            done_keys.add((shape, label, 32))
            print(f"    -> {shape:9s} {label:4s} n=32: R60_orig={r60_0:.4f}, R60_cell={r60_c:.4f}")
    save_outputs(prof_chk, runs, summary, meta)

    # Stage 1b: Full 2-point bracket at n = 48 across ALL 3 shapes x ALL 3 domains (all stable at t=4.0!)
    print("\n=== Stage 1b: Resolution n = 48 (fixed t = 4.0, all 3 shapes x 3 domains, matched L4) ===")
    for shape, ratio in shapes:
        for label, dom, L, lam, pbg in doms:
            if (shape, label, 48) in done_keys:
                continue
            r1, r2 = brackets[shape]
            rec1 = eval_point(shape, ratio, label, dom, L, lam, pbg, 48, r1)
            rec2 = eval_point(shape, ratio, label, dom, L, lam, pbg, 48, r2)
            r60_0, slope_0 = linear_R60(r1, rec1["N_extrap_0"], r2, rec2["N_extrap_0"])
            r60_c, slope_c = linear_R60(r1, rec1["N_extrap"],   r2, rec2["N_extrap"])
            srow = {
                "shape": shape, "c_over_a": ratio, "domain": label, "n": 48, "L": L,
                "method": "2pt_bracket_t4",
                "R_lo": r1, "R_hi": r2,
                "N0_lo": rec1["N_extrap_0"], "N0_hi": rec2["N_extrap_0"],
                "Nc_lo": rec1["N_extrap"],   "Nc_hi": rec2["N_extrap"],
                "R60_orig": round(r60_0, 5), "slope_orig": round(slope_0, 4),
                "R60_cell": round(r60_c, 5), "slope_cell": round(slope_c, 4),
                "H_l2_hi": rec2["H_l2"],
            }
            summary.append(srow)
            done_keys.add((shape, label, 48))
            n48_info[(shape, label)] = (r60_0, slope_0, slope_c)
            print(f"    -> {shape:9s} {label:4s} n=48: R60_orig={r60_0:.4f} (slope={slope_0:.3f}), R60_cell={r60_c:.4f}")
            save_outputs(prof_chk, runs, summary, meta)

    # Stage 2: High-res verification at n = 56 (FLRW) and n = 64 (T3) right at R60_orig(n=48)
    if not skip_hires:
        print("\n=== Stage 2: High-res verification (n=56 FLRW, n=64 T3, all 3 shapes) ===")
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
                print(f"    -> {shape:9s} {label:4s} n={n_hi}: R60_orig={r60_0_hi:.4f}, R60_cell={r60_c_hi:.4f}")
                save_outputs(prof_chk, runs, summary, meta)

    meta["total_wall_s"] = round(time.time() - t_start, 2)
    save_outputs(prof_chk, runs, summary, meta)
    print(f"\nCompleted matched Tier B threshold resolution study in {meta['total_wall_s']:.1f}s!")


if __name__ == "__main__":
    main()
