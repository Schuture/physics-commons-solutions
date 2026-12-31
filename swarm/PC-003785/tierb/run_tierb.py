#!/usr/bin/env python3
"""
Standalone reproducible production driver for PC-003785 Tier B (3+1D octant BSSN):
Matched non-spherical l=2 prolate (c/a=2.0), spherical (c/a=1.0), and oblate (c/a=0.5)
inflaton lumps (V = 0.5 m^2 phi^2, eps = 0, Pi = 0, psi = 1, A_ij^TT = 0, with
constraint-induced longitudinal shear A_ij != 0 via exact Poisson-U M_i = 0) using
matched peak-L4 profiles (prof_mode=lp, prof_p=4, per_norm=0) comparing:
  - T3   : true Cartesian three-torus (reflective octant at x,y,z = 0, L; uniform grid)
  - FLRW : asymptotically homogeneous expanding FLRW (phi_bg = 0.55, sinh-stretched)
  - AF   : asymptotically flat Painleve-Gullstrand exterior (phi_bg = 0.0, sinh-stretched)

Note: Fixed-time (t = 4.0) origin-extrapolated 60 e-fold thresholds R_vol^(60) are
computed in run_tierb_thresh_conv.py (results_tierb_thresh_conv.json / tierb_thresh_conv_summary.csv).
Exp B2, B4, B5 here evaluate at fixed t = 1.5 (stop_on_infl = 0) so all three domains
stay well inside the causal interior and free of late-time elbow stretching at steep R_vol = 3.0.

Usage:
  OMP_NUM_THREADS=2 python3 -u run_tierb.py [--skip_b1]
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

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import integrate, optimize

OUT_DIR = Path(__file__).resolve().parent
SRC = OUT_DIR / "bssn3d_oct.cpp"
BUILD_DIR = Path(os.environ.get("TMPDIR", str(OUT_DIR)))
BUILD_DIR.mkdir(parents=True, exist_ok=True)
BIN = BUILD_DIR / "bssn3d_oct_rev"


def compile_solver():
    if not BIN.exists() or SRC.stat().st_mtime > BIN.stat().st_mtime:
        print("Compiling bssn3d_oct.cpp...")
        subprocess.check_call(["g++", "-O3", "-std=c++17", "-fopenmp", "-Wall", "-Wextra", str(SRC), "-o", str(BIN)])


def run_bssn(args, timeout=600):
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


def main():
    t_start = time.time()
    compile_solver()
    skip_b1 = "--skip_b1" in sys.argv[1:]

    phi60 = optimize.brentq(lambda p: flrw_N(p) - 60.0, 2.5, 4.0)
    m60 = math.sqrt(3.0 / (4.0 * math.pi)) / phi60
    phi65 = optimize.brentq(lambda p: flrw_N(p) - 65.0, 2.5, 4.0)
    m65 = math.sqrt(3.0 / (4.0 * math.pi)) / phi65
    print(f"Calibrated: quad60=({phi60:.6f},{m60:.6f}), quad65=({phi65:.6f},{m65:.6f})")

    prev_path = OUT_DIR / "results_tierb.json"
    prev = json.loads(prev_path.read_text()) if (skip_b1 and prev_path.exists()) else {}

    # =========================================================================
    # Exp B1: Homogeneous FLRW + Spherical AF(60) benchmark (2607.06441 Fig. 9)
    # =========================================================================
    if skip_b1 and "expB1_homog" in prev and "expB1_af60" in prev:
        bench_homog = prev["expB1_homog"]
        af60_rows = prev["expB1_af60"]
        print("\nExp B1: Reused exact unchanged homogeneous & AF(60) benchmarks.")
    else:
        print("\nExp B1: Benchmarks (homogeneous T3/FLRW & spherical AF60)...")
        bench_homog = {
            "T3_n16": run_bssn(["--dom","T3","--n","16","--L","10","--a","1e9","--c","1e9","--phi0",phi65,"--phi_bg",phi65,"--m",m65,"--tmax","5.0","--stop_on_infl","0"]),
            "FLRW_n24": run_bssn(["--dom","FLRW","--n","24","--L","24","--lam","2.8","--a","1e9","--c","1e9","--phi0",phi65,"--phi_bg",phi65,"--m",m65,"--tmax","5.0","--stop_on_infl","0"]),
        }
        af60_rows = []
        for sig in [1.8, 2.0, 2.2, 2.5, 3.0, 4.0, 5.0]:
            r = run_bssn(["--dom","AF","--n","32","--L","24","--lam","2.8","--a",sig,"--c",sig,"--phi0",phi60,"--phi_bg","0.0","--m",m60,"--tmax","5.0","--stop_on_infl","1"])
            af60_rows.append({"sigma": sig, "infl": r["infl_confirmed"], "bh": r["ever_bh"], "blew": r["blew_up"],
                              "N_c": r["N_c"], "N_extrap": r["N_extrap"], "H_l2": r["max_H_l2"], "M_l2": r["max_M_l2"],
                              "C_pg": r["C_pg"], "bdry_hit": r["bdry_hit_x"] or r["bdry_hit_z"]})

    # =========================================================================
    # Exp B2: Matched Non-Spherical l=2 Comparison at R_vol=3.0 (48^3, fixed t=1.5, matched L4)
    # =========================================================================
    print("\nExp B2: Matched l=2 comparison at R_vol=3.0 (quad65, n=48, t=1.5, matched L4)...")
    matched_rows = []
    dom_specs = [
        ("T3",   "T3",   12.0, 0.0, 0.55),
        ("FLRW", "FLRW", 24.0, 2.8, 0.55),
        ("AF",   "AF",   24.0, 2.8, 0.00),
    ]
    for ratio, shape in [(0.5, "oblate"), (1.0, "spherical"), (2.0, "prolate")]:
        a, c = ac_from_Rvol(3.0, ratio)
        for label, dom, L, lam, pbg in dom_specs:
            r = run_bssn(["--dom",dom,"--prof_mode","lp","--prof_p","4","--per_norm","0",
                          "--n","48","--L",L,"--lam",lam,"--a",f"{a:.5f}","--c",f"{c:.5f}",
                          "--phi0",phi65,"--phi_bg",pbg,"--m",m65,"--tmax","1.5","--stop_on_infl","0"])
            row = {
                "shape": shape, "c_over_a": ratio, "a": round(a, 4), "c": round(c, 4), "R_vol": 3.0,
                "domain": label, "n": 48, "L": L, "dx0": r["dx0"], "K_bg": r["K_bg"], "C_pg": r["C_pg"],
                "infl": r["infl_confirmed"], "bh": r["ever_bh"], "blew": r["blew_up"],
                "t_final": r["t_final"], "N_c": r["N_c"], "N_extrap": r["N_extrap"],
                "N_c_0": r["N_c_0"], "N_extrap_0": r["N_extrap_0"],
                "A_0_norm": r["A_0_norm"], "max_sqrt_A2": r["max_sqrt_A2"],
                "id_H_l2": r["id_H_l2"], "id_M_l2": r["id_M_l2"], "H_l2": r["max_H_l2"], "M_l2": r["max_M_l2"],
                "R3_peak": r["max_R3_peak"], "r_at_R3_pk": r["r_at_max_R3"],
                "bdry_hit_x": r["bdry_hit_x"], "bdry_hit_z": r["bdry_hit_z"],
                "wall_s": r["wall_s"],
            }
            matched_rows.append(row)
            print(f"  {shape:9s} {label:4s} n=48 ({r['wall_s']:5.1f}s): N_orig={r['N_extrap_0']:.4f} N_cell={r['N_extrap']:.4f} "
                  f"bh={str(r['ever_bh']):5s} blew={str(r['blew_up']):5s} H={r['max_H_l2']:.2e} bdry={r['bdry_hit_x']},{r['bdry_hit_z']}")

    # =========================================================================
    # Exp B4: Box-size convergence T3 -> FLRW & AF/FLRW L-independence (prolate c/a=2.0, R_vol=3.0, t=1.5)
    # =========================================================================
    print("\nExp B4: Box-size convergence & outer L-independence (prolate c/a=2.0, R_vol=3.0, t=1.5, matched L4)...")
    a_p, c_p = ac_from_Rvol(3.0, 2.0)
    box_t3_rows = []
    for L in [8.0, 10.0, 12.0, 14.0]:
        nL = int(round(4.0 * L))  # fixed dx = 0.25!
        if L == 12.0:
            rt = [r for r in matched_rows if r["shape"] == "prolate" and r["domain"] == "T3"][0]
            box_t3_rows.append({"domain": "T3", "L": 12.0, "n": 48, "dx0": rt["dx0"], "blew": rt["blew"],
                                "N_extrap": rt["N_extrap"], "N_extrap_0": rt["N_extrap_0"],
                                "H_l2": rt["H_l2"], "M_l2": rt["M_l2"], "K_bg": rt["K_bg"]})
            print(f"  T3   L=12.0 (n=48, reused): N_orig={rt['N_extrap_0']:.4f}, H={rt['H_l2']:.2e}")
            continue
        r = run_bssn(["--dom","T3","--prof_mode","lp","--prof_p","4","--per_norm","0",
                      "--n",nL,"--L",L,"--a",f"{a_p:.5f}","--c",f"{c_p:.5f}",
                      "--phi0",phi65,"--phi_bg","0.55","--m",m65,"--tmax","1.5","--stop_on_infl","0"])
        box_t3_rows.append({"domain": "T3", "L": L, "n": nL, "dx0": r["dx0"], "blew": r["blew_up"],
                            "N_extrap": r["N_extrap"], "N_extrap_0": r["N_extrap_0"],
                            "H_l2": r["max_H_l2"], "M_l2": r["max_M_l2"], "K_bg": r["K_bg"]})
        print(f"  T3   L={L:4.1f} (n={nL:2d}, dx={r['dx0']:.3f}): N_orig={r['N_extrap_0']:.4f}, H={r['max_H_l2']:.2e}")
    rf_ref = [r for r in matched_rows if r["shape"] == "prolate" and r["domain"] == "FLRW"][0]
    box_t3_rows.append({"domain": "FLRW", "L": float("inf"), "n": 48, "dx0": rf_ref["dx0"], "blew": rf_ref["blew"],
                        "N_extrap": rf_ref["N_extrap"], "N_extrap_0": rf_ref["N_extrap_0"],
                        "H_l2": rf_ref["H_l2"], "M_l2": rf_ref["M_l2"], "K_bg": rf_ref["K_bg"]})

    dom_indep_rows = []
    for label, dom, pbg in [("FLRW", "FLRW", 0.55), ("AF", "AF", 0.0)]:
        for L, lam in [(20.0, 2.5), (24.0, 2.8), (32.0, 3.2)]:
            if L == 24.0:
                rm = [r for r in matched_rows if r["shape"] == "prolate" and r["domain"] == label][0]
                dom_indep_rows.append({"domain": label, "L": 24.0, "lam": 2.8, "dx0": rm["dx0"], "blew": rm["blew"],
                                       "N_extrap": rm["N_extrap"], "N_extrap_0": rm["N_extrap_0"],
                                       "H_l2": rm["H_l2"], "M_l2": rm["M_l2"],
                                       "C_pg": rm["C_pg"], "bdry_hit": rm["bdry_hit_x"] or rm["bdry_hit_z"]})
                print(f"  {label:4s} L=24.0 lam=2.8 (reused): N_orig={rm['N_extrap_0']:.4f}, H={rm['H_l2']:.2e}")
                continue
            r = run_bssn(["--dom",dom,"--prof_mode","lp","--prof_p","4","--per_norm","0",
                          "--n","48","--L",L,"--lam",lam,"--a",f"{a_p:.5f}","--c",f"{c_p:.5f}",
                          "--phi0",phi65,"--phi_bg",pbg,"--m",m65,"--tmax","1.5","--stop_on_infl","0"])
            dom_indep_rows.append({"domain": label, "L": L, "lam": lam, "dx0": r["dx0"], "blew": r["blew_up"],
                                   "N_extrap": r["N_extrap"], "N_extrap_0": r["N_extrap_0"],
                                   "H_l2": r["max_H_l2"], "M_l2": r["max_M_l2"],
                                   "C_pg": r["C_pg"], "bdry_hit": r["bdry_hit_x"] or r["bdry_hit_z"]})
            print(f"  {label:4s} L={L:4.1f} lam={lam:.1f}: N_orig={r['N_extrap_0']:.4f}, H={r['max_H_l2']:.2e}, bdry={r['bdry_hit_x'] or r['bdry_hit_z']}")

    # =========================================================================
    # Exp B5: 3-Resolution Convergence Ladder (24, 32, 48) on prolate c/a=2.0, R_vol=3.0, t=1.5
    # =========================================================================
    print("\nExp B5: Convergence ladder (n=24,32,48) prolate c/a=2.0, R_vol=3.0, t=1.5 (matched L4)...")
    conv_rows = []
    for label, dom, L, lam, pbg in dom_specs:
        for n in [24, 32, 48]:
            if n == 48:
                m48 = [r for r in matched_rows if r["shape"] == "prolate" and r["domain"] == label][0]
                conv_rows.append({"shape": "prolate", "domain": label, "n": 48, "dx0": m48["dx0"],
                                  "infl": m48["infl"], "bh": m48["bh"], "blew": m48["blew"],
                                  "N_c": m48["N_c"], "N_extrap": m48["N_extrap"], "N_extrap_0": m48["N_extrap_0"],
                                  "id_H_l2": m48["id_H_l2"], "id_M_l2": m48["id_M_l2"],
                                  "H_l2": m48["H_l2"], "M_l2": m48["M_l2"], "wall_s": m48["wall_s"]})
                print(f"  CONV pro {label:4s} n=48 (reused): N_orig={m48['N_extrap_0']:.4f}, H={m48['H_l2']:.2e}, M={m48['M_l2']:.2e}")
                continue
            r = run_bssn(["--dom",dom,"--prof_mode","lp","--prof_p","4","--per_norm","0",
                          "--n",n,"--L",L,"--lam",lam,"--a",f"{a_p:.5f}","--c",f"{c_p:.5f}",
                          "--phi0",phi65,"--phi_bg",pbg,"--m",m65,"--tmax","1.5","--stop_on_infl","0"])
            conv_rows.append({"shape": "prolate", "domain": label, "n": n, "dx0": r["dx0"],
                              "infl": r["infl_confirmed"], "bh": r["ever_bh"], "blew": r["blew_up"],
                              "N_c": r["N_c"], "N_extrap": r["N_extrap"], "N_extrap_0": r["N_extrap_0"],
                              "id_H_l2": r["id_H_l2"], "id_M_l2": r["id_M_l2"],
                              "H_l2": r["max_H_l2"], "M_l2": r["max_M_l2"], "wall_s": r["wall_s"]})
            print(f"  CONV pro {label:4s} n={n:2d} ({r['wall_s']:5.1f}s): N_orig={r['N_extrap_0']:.4f}, H={r['max_H_l2']:.2e}, M={r['max_M_l2']:.2e}")

    conv_orders = {}
    for label, *_ in dom_specs:
        sub = sorted([r for r in conv_rows if r["shape"] == "prolate" and r["domain"] == label], key=lambda x: x["n"])
        conv_orders[label] = {
            f"{sub[i]['n']}->{sub[i+1]['n']}": {
                "p_H": math.log(sub[i]["H_l2"] / sub[i+1]["H_l2"]) / math.log(sub[i+1]["n"] / sub[i]["n"]) if (sub[i+1]["H_l2"] and sub[i+1]["H_l2"] > 0) else None,
                "p_M": math.log(sub[i]["M_l2"] / sub[i+1]["M_l2"]) / math.log(sub[i+1]["n"] / sub[i]["n"]) if (sub[i+1]["M_l2"] and sub[i+1]["M_l2"] > 0) else None,
            } for i in range(len(sub) - 1)
        }

    # Sync tierb_thresholds.csv from results_tierb_thresh_conv.json if available
    tc_path = OUT_DIR / "results_tierb_thresh_conv.json"
    thresh_rows = []
    if tc_path.exists():
        tc = json.loads(tc_path.read_text())
        for s in tc.get("summary", []):
            if s["n"] == 48:
                thresh_rows.append({
                    "shape": s["shape"], "c_over_a": s["c_over_a"], "domain": s["domain"],
                    "n": s["n"], "L": s["L"], "R_vol_60_orig": s["R60_orig"], "R_vol_60_cell": s["R60_cell"],
                    "H_l2_hi": s["H_l2_hi"],
                })

    results = {
        "profile_matching": "peak-matched L4 floor [(phi0^4 - phi_bg^4) G^4 + phi_bg^4]^(1/4), per_norm=0",
        "calibration": {"quad_60": {"phi0": phi60, "m": m60}, "quad_65": {"phi0": phi65, "m": m65}},
        "expB1_homog": bench_homog,
        "expB1_af60": af60_rows,
        "expB2_matched_Rvol3_n48": matched_rows,
        "expB3_thresholds_t4_n48": thresh_rows,
        "expB4_box_t3_to_flrw": box_t3_rows,
        "expB4_domain_independence": dom_indep_rows,
        "expB5_convergence": conv_rows,
        "expB5_convergence_orders": conv_orders,
        "total_wall_s": round(time.time() - t_start, 2),
    }
    with open(OUT_DIR / "results_tierb.json", "w") as f:
        json.dump(results, f, indent=2)

    for fname, rows in [
        ("tierb_af60.csv", af60_rows),
        ("tierb_matched_Rvol3_n48.csv", matched_rows),
        ("tierb_box_t3.csv", box_t3_rows),
        ("tierb_convergence.csv", conv_rows),
    ]:
        with open(OUT_DIR / fname, "w", newline="") as f:
            keys = sorted({k for r in rows for k in r.keys()})
            w = csv.DictWriter(f, fieldnames=keys)
            w.writeheader()
            w.writerows(rows)
    if thresh_rows:
        with open(OUT_DIR / "tierb_thresholds.csv", "w", newline="") as f:
            keys = sorted({k for r in thresh_rows for k in r.keys()})
            w = csv.DictWriter(f, fieldnames=keys)
            w.writeheader()
            w.writerows(thresh_rows)

    print(f"\nDone in {time.time() - t_start:.1f}s! Saved matched Tier B results to {OUT_DIR}")


if __name__ == "__main__":
    main()
