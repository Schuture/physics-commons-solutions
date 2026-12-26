#!/usr/bin/env python3
"""
Standalone reproducible production driver for PC-003785 Tier B (3+1D octant BSSN):
Matched non-spherical l=2 prolate (c/a=2.0), spherical (c/a=1.0), and oblate (c/a=0.5)
Gaussian inflaton lumps (V = 0.5 m^2 phi^2, eps = 0, Pi = 0, psi = 1, exact Poisson-U M_i = 0)
comparing:
  - T3   : true Cartesian three-torus (reflective octant at x,y,z = 0, L; uniform grid)
  - FLRW : asymptotically homogeneous expanding FLRW (phi_bg = 0.55, sinh-stretched)
  - AF   : asymptotically flat Painleve-Gullstrand exterior (phi_bg = 0.0, sinh-stretched)

Usage:
  OMP_NUM_THREADS=5 python3 -u .tmp/pc003785_tierb/run_tierb.py
"""

import csv
import json
import math
import os
import subprocess
import time
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "5")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import integrate, optimize

ROOT = Path(__file__).resolve().parent.parent.parent
OUT_DIR = ROOT / ".tmp" / "pc003785_tierb"
SRC = OUT_DIR / "bssn3d_oct.cpp"
BIN = OUT_DIR / "bssn3d_oct"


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
    # ratio = c / a, (a^2 * c)^(1/3) = R_vol => a = R_vol * ratio^(-1/3), c = R_vol * ratio^(2/3)
    a = R_vol * (ratio ** (-1.0 / 3.0))
    c = R_vol * (ratio ** (2.0 / 3.0))
    return a, c


def bisect_Rvol(pred_fn, base_args, ratio, r_lo, r_hi, tol=0.10, max_it=8):
    def eval_r(rv):
        a, c = ac_from_Rvol(rv, ratio)
        r = run_bssn(list(base_args) + ["--a", f"{a:.5f}", "--c", f"{c:.5f}"])
        return pred_fn(r), r

    ok_lo, rlo = eval_r(r_lo)
    ok_hi, rhi = eval_r(r_hi)
    if ok_lo:
        return {"bracketed": False, "status": "below_lo", "R_vol": r_lo, "N_extrap": rlo.get("N_extrap")}
    if not ok_hi:
        return {"bracketed": False, "status": "above_hi", "R_vol": r_hi, "N_extrap": rhi.get("N_extrap")}
    lo, hi, rl, rh = r_lo, r_hi, rlo, rhi
    for _ in range(max_it):
        if hi - lo <= tol:
            break
        mid = 0.5 * (lo + hi)
        ok_m, rm = eval_r(mid)
        if ok_m:
            hi, rh = mid, rm
        else:
            lo, rl = mid, rm
    return {
        "bracketed": True, "R_lo": lo, "R_hi": hi, "R_vol": 0.5 * (lo + hi),
        "N_lo": rl.get("N_extrap"), "N_hi": rh.get("N_extrap"),
        "H_l2_hi": rh.get("max_H_l2"), "M_l2_hi": rh.get("max_M_l2"),
        "bh_hi": rh.get("ever_bh"), "bdry_hit_hi": rh.get("bdry_hit_x") or rh.get("bdry_hit_z"),
    }


def bisect_phi0(base_args, ratio, R_vol, m_fixed, p_lo, p_hi, tol=0.025, max_it=8):
    a, c = ac_from_Rvol(R_vol, ratio)
    def eval_p(p0):
        r = run_bssn(list(base_args) + ["--a", f"{a:.5f}", "--c", f"{c:.5f}", "--phi0", f"{p0:.6f}", "--m", f"{m_fixed:.8f}"])
        ok = r["ok"] and (not r["blew_up"]) and r["infl_confirmed"] and r["N_extrap"] >= 60.0
        return ok, r

    ok_lo, rlo = eval_p(p_lo)
    ok_hi, rhi = eval_p(p_hi)
    if ok_lo or not ok_hi:
        return {"bracketed": False, "ok_lo": ok_lo, "ok_hi": ok_hi, "N_lo": rlo.get("N_extrap"), "N_hi": rhi.get("N_extrap")}
    lo, hi, rl, rh = p_lo, p_hi, rlo, rhi
    for _ in range(max_it):
        if hi - lo <= tol:
            break
        mid = 0.5 * (lo + hi)
        ok_m, rm = eval_p(mid)
        if ok_m:
            hi, rh = mid, rm
        else:
            lo, rl = mid, rm
    return {
        "bracketed": True, "phi0_lo": lo, "phi0_hi": hi, "phi0": 0.5 * (lo + hi),
        "N_lo": rl.get("N_extrap"), "N_hi": rh.get("N_extrap"),
        "H_l2_hi": rh.get("max_H_l2"), "bdry_hit_hi": rh.get("bdry_hit_x") or rh.get("bdry_hit_z"),
    }


def main():
    t_start = time.time()
    compile_solver()

    phi60 = optimize.brentq(lambda p: flrw_N(p) - 60.0, 2.5, 4.0)
    m60 = math.sqrt(3.0 / (4.0 * math.pi)) / phi60
    phi65 = optimize.brentq(lambda p: flrw_N(p) - 65.0, 2.5, 4.0)
    m65 = math.sqrt(3.0 / (4.0 * math.pi)) / phi65
    print(f"Calibrated: quad60=({phi60:.6f},{m60:.6f}), quad65=({phi65:.6f},{m65:.6f})")

    # =========================================================================
    # Exp B1: Homogeneous FLRW + Spherical AF(60) benchmark (2607.06441 Fig. 9)
    # =========================================================================
    print("\nExp B1: Benchmarks (homogeneous T3/FLRW & spherical AF60)...")
    bench_homog = {
        "T3_n16": run_bssn(["--dom","T3","--n","16","--L","10","--a","1e9","--c","1e9","--phi0",phi65,"--phi_bg",phi65,"--m",m65,"--tmax","5.0","--stop_on_infl","0"]),
        "FLRW_n24": run_bssn(["--dom","FLRW","--n","24","--L","24","--lam","2.8","--a","1e9","--c","1e9","--phi0",phi65,"--phi_bg",phi65,"--m",m65,"--tmax","5.0","--stop_on_infl","0"]),
    }
    for k, v in bench_homog.items():
        print(f"  HOMOG {k}: N_ext={v['N_extrap']:.4f}, blew={v['blew_up']}, H={v['max_H_l2']:.2e}, M={v['max_M_l2']:.2e}")

    af60_rows = []
    for sig in [1.8, 2.0, 2.2, 2.5, 3.0, 4.0, 5.0]:
        r = run_bssn(["--dom","AF","--n","32","--L","24","--lam","2.8","--a",sig,"--c",sig,"--phi0",phi60,"--phi_bg","0.0","--m",m60,"--tmax","5.0","--stop_on_infl","1"])
        af60_rows.append({"sigma": sig, "infl": r["infl_confirmed"], "bh": r["ever_bh"], "blew": r["blew_up"],
                          "N_c": r["N_c"], "N_extrap": r["N_extrap"], "H_l2": r["max_H_l2"], "M_l2": r["max_M_l2"],
                          "C_pg": r["C_pg"], "bdry_hit": r["bdry_hit_x"] or r["bdry_hit_z"]})
        print(f"  AF60 sig={sig:.1f}: infl={r['infl_confirmed']}, bh={r['ever_bh']}, blew={r['blew_up']}, N_ext={r['N_extrap']:.2f}, H={r['max_H_l2']:.2e}")

    # =========================================================================
    # Exp B2: Matched Non-Spherical l=2 Comparison at R_vol=3.0 (48^3!)
    # =========================================================================
    print("\nExp B2: Matched l=2 comparison at R_vol=3.0 (quad65, n=48)...")
    matched_rows = []
    dom_specs = [
        ("T3",   "T3",   12.0, 0.0, 0.55),
        ("FLRW", "FLRW", 24.0, 2.8, 0.55),
        ("AF",   "AF",   24.0, 2.8, 0.00),
    ]
    for ratio, shape in [(0.5, "oblate"), (1.0, "spherical"), (2.0, "prolate")]:
        a, c = ac_from_Rvol(3.0, ratio)
        for label, dom, L, lam, pbg in dom_specs:
            r = run_bssn(["--dom",dom,"--n","48","--L",L,"--lam",lam,"--a",f"{a:.5f}","--c",f"{c:.5f}",
                          "--phi0",phi65,"--phi_bg",pbg,"--m",m65,"--tmax","5.5","--stop_on_infl","1"])
            row = {
                "shape": shape, "c_over_a": ratio, "a": round(a, 4), "c": round(c, 4), "R_vol": 3.0,
                "domain": label, "n": 48, "L": L, "dx0": r["dx0"], "K_bg": r["K_bg"], "C_pg": r["C_pg"],
                "infl": r["infl_confirmed"], "bh": r["ever_bh"], "blew": r["blew_up"],
                "t_final": r["t_final"], "N_c": r["N_c"], "N_extrap": r["N_extrap"],
                "id_H_l2": r["id_H_l2"], "id_M_l2": r["id_M_l2"], "H_l2": r["max_H_l2"], "M_l2": r["max_M_l2"],
                "R3_peak": r["max_R3_peak"], "r_at_R3_pk": r["r_at_max_R3"],
                "bdry_hit_x": r["bdry_hit_x"], "bdry_hit_z": r["bdry_hit_z"],
                "r_sh0_x": r["r_sh0_x"], "r_sh0_z": r["r_sh0_z"], "r_in_sh_x": r["r_in_sh_x"], "r_in_sh_z": r["r_in_sh_z"],
                "sh_in_x": r["sh_in_x"], "sh_in_z": r["sh_in_z"],
                "t_hc_x": r["t_hc_x"], "r_hc0_x": r["r_hc0_x"], "r_in_hc_x": r["r_in_hc_x"], "hc_in_x": r["hc_in_x"],
                "t_hc_z": r["t_hc_z"], "r_hc0_z": r["r_hc0_z"], "r_in_hc_z": r["r_in_hc_z"], "hc_in_z": r["hc_in_z"],
                "wall_s": r["wall_s"],
            }
            matched_rows.append(row)
            print(f"  {shape:9s} {label:4s} n=48 ({r['wall_s']:4.1f}s): N_ext={r['N_extrap']:.4f} bh={str(r['ever_bh']):5s} "
                  f"R3pk={r['max_R3_peak']:.2f} H={r['max_H_l2']:.2e} bdry={r['bdry_hit_x']},{r['bdry_hit_z']} "
                  f"sh_in={r['sh_in_x']},{r['sh_in_z']} hc_in={r['hc_in_x']},{r['hc_in_z']}")

    # =========================================================================
    # Exp B3: Thresholds R_vol^(infl), R_vol^(60), phi0^(60) (R_vol=4.0)
    # =========================================================================
    print("\nExp B3: Bisected thresholds (n=32 fast, n=48 for oblate/verification)...")
    thresh_rows = []
    # For T3, use L=14.0 so even prolate R_vol=5.0 (c=7.94) fits cleanly inside L=14!
    dom_t_specs = [
        ("T3",   "T3",   14.0, 0.0, 0.55),
        ("FLRW", "FLRW", 24.0, 2.8, 0.55),
        ("AF",   "AF",   24.0, 2.8, 0.00),
    ]
    for ratio, shape in [(0.5, "oblate"), (1.0, "spherical"), (2.0, "prolate")]:
        nb = 48 if (ratio == 0.5) else 32
        for label, dom, L, lam, pbg in dom_t_specs:
            # For oblate n=48 use slightly looser tol to keep runtime crisp
            tol_r = 0.14 if nb == 48 else 0.10
            base = ["--dom",dom,"--n",nb,"--L",L,"--lam",lam,"--phi0",phi65,"--phi_bg",pbg,"--m",m65,"--tmax","5.5","--stop_on_infl","1"]
            b_infl = bisect_Rvol(lambda r: r["ok"] and r["infl_confirmed"] and (not r["blew_up"]), base, ratio, 1.4, 4.0, tol=tol_r, max_it=7)
            b_60   = bisect_Rvol(lambda r: r["ok"] and r["infl_confirmed"] and (not r["blew_up"]) and r["N_extrap"] >= 60.0, base, ratio, 3.5, 6.8, tol=0.14, max_it=7)
            base_p = ["--dom",dom,"--n",nb,"--L",L,"--lam",lam,"--phi_bg",pbg,"--tmax","5.5","--stop_on_infl","1"]
            b_phi  = bisect_phi0(base_p, ratio, 4.0, m65, 3.00, 3.50, tol=0.025, max_it=7)
            row = {
                "shape": shape, "c_over_a": ratio, "domain": label, "n_bisect": nb, "L": L,
                "R_vol_infl": b_infl.get("R_vol"), "R_infl_ok": b_infl["bracketed"],
                "R_vol_60": b_60.get("R_vol"), "R_60_ok": b_60["bracketed"], "H_60": b_60.get("H_l2_hi"),
                "phi0_60_R4": b_phi.get("phi0"), "phi0_60_ok": b_phi["bracketed"],
            }
            thresh_rows.append(row)
            print(f"  {shape:9s} {label:4s} (n={nb}): R_infl={row['R_vol_infl'] and round(row['R_vol_infl'],3)} "
                  f"R_60={row['R_vol_60'] and round(row['R_vol_60'],3)} phi0_60={row['phi0_60_R4'] and round(row['phi0_60_R4'],3)}")

    # =========================================================================
    # Exp B4: Box-size convergence T3 -> FLRW & AF/FLRW L-independence (prolate c/a=2.0, R_vol=3.0)
    # =========================================================================
    print("\nExp B4: Box-size convergence (prolate c/a=2.0, R_vol=3.0)...")
    a_p, c_p = ac_from_Rvol(3.0, 2.0)
    box_t3_rows = []
    for L in [6.0, 8.0, 10.0, 14.0]:
        nL = int(round(4.0 * L))  # fixed dx = 0.25!
        r = run_bssn(["--dom","T3","--n",nL,"--L",L,"--a",f"{a_p:.5f}","--c",f"{c_p:.5f}","--phi0",phi65,"--phi_bg","0.55","--m",m65,"--tmax","5.5","--stop_on_infl","1"])
        box_t3_rows.append({"domain": "T3", "L": L, "n": nL, "dx0": r["dx0"], "infl": r["infl_confirmed"],
                            "N_extrap": r["N_extrap"], "H_l2": r["max_H_l2"], "M_l2": r["max_M_l2"], "K_bg": r["K_bg"]})
        print(f"  T3   L={L:4.1f} (n={nL:2d}, dx={r['dx0']:.3f}): N_ext={r['N_extrap']:.4f}, H={r['max_H_l2']:.2e}")
    rf_ref = run_bssn(["--dom","FLRW","--n","48","--L","24","--lam","2.8","--a",f"{a_p:.5f}","--c",f"{c_p:.5f}","--phi0",phi65,"--phi_bg","0.55","--m",m65,"--tmax","5.5","--stop_on_infl","1"])
    box_t3_rows.append({"domain": "FLRW", "L": float("inf"), "n": 48, "dx0": rf_ref["dx0"], "infl": rf_ref["infl_confirmed"],
                        "N_extrap": rf_ref["N_extrap"], "H_l2": rf_ref["max_H_l2"], "M_l2": rf_ref["max_M_l2"], "K_bg": rf_ref["K_bg"]})
    print(f"  FLRW L= inf (n=48, dx={rf_ref['dx0']:.3f}): N_ext={rf_ref['N_extrap']:.4f}, H={rf_ref['max_H_l2']:.2e}")

    dom_indep_rows = []
    for label, dom, pbg in [("FLRW", "FLRW", 0.55), ("AF", "AF", 0.0)]:
        for L, lam in [(20.0, 2.5), (24.0, 2.8), (32.0, 3.2)]:
            r = run_bssn(["--dom",dom,"--n","48","--L",L,"--lam",lam,"--a",f"{a_p:.5f}","--c",f"{c_p:.5f}","--phi0",phi65,"--phi_bg",pbg,"--m",m65,"--tmax","5.5","--stop_on_infl","1"])
            dom_indep_rows.append({"domain": label, "L": L, "lam": lam, "dx0": r["dx0"], "infl": r["infl_confirmed"],
                                   "N_extrap": r["N_extrap"], "H_l2": r["max_H_l2"], "M_l2": r["max_M_l2"],
                                   "C_pg": r["C_pg"], "bdry_hit": r["bdry_hit_x"] or r["bdry_hit_z"]})
            print(f"  {label:4s} L={L:4.1f} lam={lam:.1f} (dx0={r['dx0']:.3f}): N_ext={r['N_extrap']:.4f}, H={r['max_H_l2']:.2e}, bdry={r['bdry_hit_x'] or r['bdry_hit_z']}")

    # =========================================================================
    # Exp B5: 4-Resolution Convergence Ladder (24, 32, 48, 64) on prolate c/a=2.0 (+ oblate 64^3!)
    # =========================================================================
    print("\nExp B5: 4-res convergence ladder (n=24,32,48,64) prolate c/a=2.0 + oblate c/a=0.5 n=64...")
    conv_rows = []
    for label, dom, L, lam, pbg in dom_specs:
        for n in [24, 32, 48, 64]:
            r = run_bssn(["--dom",dom,"--n",n,"--L",L,"--lam",lam,"--a",f"{a_p:.5f}","--c",f"{c_p:.5f}",
                          "--phi0",phi65,"--phi_bg",pbg,"--m",m65,"--tmax","5.5","--stop_on_infl","1"], timeout=900)
            conv_rows.append({"shape": "prolate", "domain": label, "n": n, "dx0": r["dx0"],
                              "infl": r["infl_confirmed"], "bh": r["ever_bh"], "blew": r["blew_up"],
                              "N_c": r["N_c"], "N_extrap": r["N_extrap"],
                              "id_H_l2": r["id_H_l2"], "id_M_l2": r["id_M_l2"],
                              "H_l2": r["max_H_l2"], "M_l2": r["max_M_l2"], "wall_s": r["wall_s"]})
            print(f"  CONV pro {label:4s} n={n:2d} ({r['wall_s']:5.1f}s): N_ext={r['N_extrap']:.4f}, H={r['max_H_l2']:.2e}, M={r['max_M_l2']:.2e}")
    # One resolution beyond 48^3 on oblate too!
    a_o, c_o = ac_from_Rvol(3.0, 0.5)
    for label, dom, L, lam, pbg in dom_specs:
        r = run_bssn(["--dom",dom,"--n","64","--L",L,"--lam",lam,"--a",f"{a_o:.5f}","--c",f"{c_o:.5f}",
                      "--phi0",phi65,"--phi_bg",pbg,"--m",m65,"--tmax","5.5","--stop_on_infl","1"], timeout=900)
        conv_rows.append({"shape": "oblate", "domain": label, "n": 64, "dx0": r["dx0"],
                          "infl": r["infl_confirmed"], "bh": r["ever_bh"], "blew": r["blew_up"],
                          "N_c": r["N_c"], "N_extrap": r["N_extrap"],
                          "id_H_l2": r["id_H_l2"], "id_M_l2": r["id_M_l2"],
                          "H_l2": r["max_H_l2"], "M_l2": r["max_M_l2"], "wall_s": r["wall_s"]})
        print(f"  CONV obl {label:4s} n=64 ({r['wall_s']:5.1f}s): N_ext={r['N_extrap']:.4f}, bh={r['ever_bh']}, H={r['max_H_l2']:.2e}, M={r['max_M_l2']:.2e}")

    # Convergence orders for prolate 24->32->48->64
    conv_orders = {}
    for label, *_ in dom_specs:
        sub = sorted([r for r in conv_rows if r["shape"] == "prolate" and r["domain"] == label], key=lambda x: x["n"])
        conv_orders[label] = {
            f"{sub[i]['n']}->{sub[i+1]['n']}": {
                "p_H": math.log(sub[i]["H_l2"] / sub[i+1]["H_l2"]) / math.log(sub[i+1]["n"] / sub[i]["n"]) if sub[i+1]["H_l2"] > 0 else None,
                "p_M": math.log(sub[i]["M_l2"] / sub[i+1]["M_l2"]) / math.log(sub[i+1]["n"] / sub[i]["n"]) if sub[i+1]["M_l2"] > 0 else None,
            } for i in range(len(sub) - 1)
        }

    results = {
        "calibration": {"quad_60": {"phi0": phi60, "m": m60}, "quad_65": {"phi0": phi65, "m": m65}},
        "expB1_homog": bench_homog,
        "expB1_af60": af60_rows,
        "expB2_matched_Rvol3_n48": matched_rows,
        "expB3_thresholds": thresh_rows,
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
        ("tierb_thresholds.csv", thresh_rows),
        ("tierb_box_t3.csv", box_t3_rows),
        ("tierb_convergence.csv", conv_rows),
    ]:
        with open(OUT_DIR / fname, "w", newline="") as f:
            keys = sorted({k for r in rows for k in r.keys()})
            w = csv.DictWriter(f, fieldnames=keys)
            w.writeheader()
            w.writerows(rows)

    # Generate 2 clean figures
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4))
    ax = axes[0]
    ratios = [0.5, 1.0, 2.0]
    for label, col, mk in [("T3", "#d62728", "^"), ("FLRW", "#2ca02c", "s"), ("AF", "#1f77b4", "o")]:
        sub = sorted([r for r in matched_rows if r["domain"] == label], key=lambda x: x["c_over_a"])
        ax.plot([r["c_over_a"] for r in sub], [r["N_extrap"] for r in sub], marker=mk, color=col, lw=1.8, label=label)
    ax.set_xticks(ratios)
    ax.set_xticklabels(["0.5\n(oblate)", "1.0\n(sph.)", "2.0\n(prolate)"])
    ax.set_xlabel(r"Axis ratio $c/a$ (matched $R_{\rm vol}=3.0\,L_{\rm infl}$)")
    ax.set_ylabel(r"Extrapolated $N_e$ ($\phi_0=\phi_{65}$, $48^3$)")
    ax.set_title(r"3+1D Non-Spherical $\ell=2$ Boundary Bias")
    ax.legend(fontsize=8.5)
    ax.grid(alpha=0.3)

    ax = axes[1]
    for label, col, mk in [("T3", "#d62728", "^"), ("FLRW", "#2ca02c", "s"), ("AF", "#1f77b4", "o")]:
        sub = sorted([r for r in thresh_rows if r["domain"] == label and r["R_60_ok"]], key=lambda x: x["c_over_a"])
        if sub:
            ax.plot([r["c_over_a"] for r in sub], [r["R_vol_60"] for r in sub], marker=mk, color=col, label=f"{label} ($N_e\\geq 60$)")
        subi = sorted([r for r in thresh_rows if r["domain"] == label and r["R_infl_ok"]], key=lambda x: x["c_over_a"])
        if subi:
            ax.plot([r["c_over_a"] for r in subi], [r["R_vol_infl"] for r in subi], marker=mk, ls="--", color=col, alpha=0.65, label=f"{label} (infl. onset)")
    ax.set_xticks(ratios)
    ax.set_xticklabels(["0.5\n(oblate)", "1.0\n(sph.)", "2.0\n(prolate)"])
    ax.set_xlabel(r"Axis ratio $c/a$")
    ax.set_ylabel(r"Critical $R_{\rm vol} / L_{\rm infl}$")
    ax.set_title(r"3+1D Critical Proper-Volume Radius vs. $c/a$")
    ax.legend(fontsize=7.5, ncol=2)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(OUT_DIR / "fig4_3d_nonspherical_bias.png", dpi=150)
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4))
    ax = axes[0]
    t3s = [r for r in box_t3_rows if r["domain"] == "T3"]
    fref = [r for r in box_t3_rows if r["domain"] == "FLRW"][0]
    ax.plot([r["L"] for r in t3s], [r["N_extrap"] for r in t3s], "o-", color="#d62728", label=r"3D $T^3$ ($\Delta x = 0.25$)")
    ax.axhline(fref["N_extrap"], color="#2ca02c", ls="--", label=r"3D FLRW ($L=\infty$)")
    ax.set_xlabel(r"$T^3$ half-box size $L / L_{\rm infl}$ (period $= 2L$)")
    ax.set_ylabel(r"Extrapolated $N_e$ (prolate $c/a=2.0, R_{\rm vol}=3.0$)")
    ax.set_title(r"3+1D Finite-Volume Convergence: $T^3 \to$ FLRW")
    ax.legend(fontsize=8.5)
    ax.grid(alpha=0.3)

    ax = axes[1]
    for label, col, mk in [("T3", "#d62728", "^"), ("FLRW", "#2ca02c", "s"), ("AF", "#1f77b4", "o")]:
        sub = sorted([r for r in conv_rows if r["shape"] == "prolate" and r["domain"] == label], key=lambda x: x["n"])
        ax.loglog([r["n"] for r in sub], [r["H_l2"] for r in sub], marker=mk, color=col, label=f"prolate {label}")
    ns = np.array([24, 64], dtype=float)
    ax.loglog(ns, 2e-2 * (ns / 24.0) ** (-2), "k--", alpha=0.5, label=r"$N^{-2}$ ref.")
    ax.set_xlabel(r"Grid points per octant axis $N$")
    ax.set_ylabel(r"$\max_t \|\mathcal{H}\|_2$ (interior)")
    ax.set_title(r"3+1D Prolate Constraint Convergence ($24^3\text{--}64^3$)")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3, which="both")
    fig.tight_layout()
    fig.savefig(OUT_DIR / "fig5_3d_boxsize_and_conv.png", dpi=150)
    plt.close(fig)

    print(f"\nDone in {time.time() - t_start:.1f}s! Saved Tier B results to {OUT_DIR}")


if __name__ == "__main__":
    main()
