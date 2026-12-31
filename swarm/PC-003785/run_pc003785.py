#!/usr/bin/env python3
"""
Standalone reproducible production driver for PC-003785 (Tier A, partial):
Matched full-GR 1+1D spherical comparison of asymptotically flat (AF),
asymptotically expanding FLRW, and closed reflective S^3 (PER_EQ) boundaries
for inhomogeneous inflation with non-zero momentum (Pi != 0) and shear (A^r_r != 0),
plus Starobinsky plateau check, forward null-ray diagnostics, and convergence ladders.

Matched initial profile (default in gr1d_iso_sph.cpp):
  phi(r) = [ (phi0^4 - phi_bg^4) * G(r)^4 + phi_bg^4 ]^{1/4}   (peak-matched L_4 floor)
with unsubtracted periodic image sum G_per(r) = sum_k exp(-(r-2kL)^2/sigma^2) / sum_k exp(-(2kL)^2/sigma^2)
on PER_EQ so the core lump profile matches AF identically to O((phi_bg/phi0)^4) < 1e-3.
A profile-matching sensitivity check comparing legacy additive (p=1), un-normalized
(g^4 + phi_bg^4)^(1/4), and peak-matched L_p (p=4, 6, 8) is included in Exp 2.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -u run_pc003785.py
"""

import csv
import json
import math
import os
import subprocess
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import integrate, optimize

OUT_DIR = Path(__file__).resolve().parent
TMP_DIR = Path(os.environ.get("TMPDIR", str(OUT_DIR / ".tmp_build")))
TMP_DIR.mkdir(parents=True, exist_ok=True)
SRC = OUT_DIR / "gr1d_iso_sph.cpp"
BIN = TMP_DIR / "gr1d_iso_sph"


def compile_solver():
    if not BIN.exists() or SRC.stat().st_mtime > BIN.stat().st_mtime:
        print("Compiling gr1d_iso_sph.cpp...")
        subprocess.check_call(["g++", "-O3", "-std=c++17", "-Wall", "-Wextra", str(SRC), "-o", str(BIN)])


def run_gr(args, timeout=180):
    cmd = [str(BIN)] + [str(x) for x in args]
    out = subprocess.check_output(cmd, timeout=timeout).decode().strip()
    return json.loads(out)


def flrw_N(phi0, pot="quad"):
    gam = math.sqrt(16.0 * math.pi / 3.0)

    def V(p):
        if pot == "quad":
            return 0.5 * p * p, p
        e = math.exp(-gam * p)
        return (1.0 - e) ** 2, 2.0 * gam * e * (1.0 - e)

    def rhs(N, y):
        p, v = y
        Vv, dVv = V(p)
        H = math.sqrt((8.0 * math.pi / 3.0) * (0.5 * v * v + Vv))
        return [v / H, -3.0 * v - dVv / H]

    def ev(N, y):
        p, v = y
        Vv, _ = V(p)
        return 1.0 - 4.0 * math.pi * v * v / ((8.0 * math.pi / 3.0) * (0.5 * v * v + Vv))

    ev.terminal = True
    ev.direction = -1
    sol = integrate.solve_ivp(rhs, (0.0, 200.0), [phi0, 0.0], events=ev, rtol=1e-11, atol=1e-13)
    return float(sol.t_events[0][0]) if len(sol.t_events[0]) else float(sol.t[-1])


def bisect_sigma_for(pred_fn, base_args, sig_lo, sig_hi, tol=0.02, max_it=14):
    """Bisect coordinate sigma in [sig_lo, sig_hi] for monotonic boolean predicate."""
    def eval_s(sig):
        args = list(base_args)
        if "--rmax_auto" in args:
            idx = args.index("--rmax_auto")
            args.pop(idx)
            rmax_val = max(25.0, 4.5 * sig)
            args += ["--rmax", f"{rmax_val:.4f}"]
        r = run_gr(args + ["--sigma", f"{sig:.6f}"])
        return pred_fn(r), r

    ok_lo, r_lo = eval_s(sig_lo)
    ok_hi, r_hi = eval_s(sig_hi)
    if ok_lo:
        return {"bracketed": False, "status": "below_lo", "sigma": sig_lo, "sigma_prop": r_lo.get("sigma_prop"), "N_extrap": r_lo.get("N_extrap")}
    if not ok_hi:
        return {"bracketed": False, "status": "above_hi", "sigma": sig_hi, "sigma_prop": r_hi.get("sigma_prop"), "N_extrap": r_hi.get("N_extrap")}
    a, b = sig_lo, sig_hi
    ra, rb = r_lo, r_hi
    for _ in range(max_it):
        if b - a <= tol:
            break
        mid = 0.5 * (a + b)
        ok_m, r_m = eval_s(mid)
        if ok_m:
            b, rb = mid, r_m
        else:
            a, ra = mid, r_m
    return {
        "bracketed": True,
        "sigma_lo": a, "sigma_hi": b, "sigma": 0.5 * (a + b),
        "sigma_prop_lo": ra.get("sigma_prop"), "sigma_prop_hi": rb.get("sigma_prop"),
        "sigma_prop": 0.5 * (ra["sigma_prop"] + rb["sigma_prop"]),
        "N_extrap_hi": rb.get("N_extrap"),
        "H_l2_hi": rb.get("max_H_l2"),
        "ever_bh_lo": ra.get("ever_bh"),
    }


def bisect_phi0_for_60(base_args, p_lo, p_hi, m_fixed, tol=0.01, max_it=12):
    """Bisect central amplitude phi0 (at fixed potential mass m_fixed!) for N_extrap >= 60.0."""
    def eval_p(p0):
        r = run_gr(list(base_args) + ["--phi0", f"{p0:.6f}", "--m", f"{m_fixed:.8f}"])
        ok = r["ok"] and (not r.get("blew_up", False)) and r.get("infl_confirmed", False) and r.get("N_extrap", 0.0) >= 60.0
        return ok, r

    ok_lo, r_lo = eval_p(p_lo)
    ok_hi, r_hi = eval_p(p_hi)
    if ok_lo or not ok_hi:
        return {"bracketed": False, "ok_lo": ok_lo, "ok_hi": ok_hi, "N_lo": r_lo.get("N_extrap"), "N_hi": r_hi.get("N_extrap")}
    a, b = p_lo, p_hi
    ra, rb = r_lo, r_hi
    for _ in range(max_it):
        if b - a <= tol:
            break
        mid = 0.5 * (a + b)
        ok_m, r_m = eval_p(mid)
        if ok_m:
            b, rb = mid, r_m
        else:
            a, ra = mid, r_m
    return {
        "bracketed": True,
        "phi0_lo": a, "phi0_hi": b, "phi0": 0.5 * (a + b),
        "N_lo": ra.get("N_extrap"), "N_hi": rb.get("N_extrap"),
        "H_l2_hi": rb.get("max_H_l2"),
    }


def main():
    compile_solver()

    # --- Calibrate potentials ---
    phi60_q = optimize.brentq(lambda p: flrw_N(p, "quad") - 60.0, 2.5, 4.0)
    m60_q = math.sqrt(3.0 / (4.0 * math.pi)) / phi60_q
    phi65_q = optimize.brentq(lambda p: flrw_N(p, "quad") - 65.0, 2.5, 4.0)
    m65_q = math.sqrt(3.0 / (4.0 * math.pi)) / phi65_q
    phi5_q = optimize.brentq(lambda p: flrw_N(p, "quad") - 5.0, 0.5, 1.5)
    m5_q = math.sqrt(3.0 / (4.0 * math.pi)) / phi5_q
    phi65_s = optimize.brentq(lambda p: flrw_N(p, "star") - 65.0, 0.5, 2.0)
    N_bg_055 = flrw_N(0.55, "quad")
    N_bg_09 = flrw_N(0.9, "quad")
    N_bg_s01 = flrw_N(0.1, "star")

    print(f"Calibrated: quad60=({phi60_q:.6f},{m60_q:.6f}), quad65=({phi65_q:.6f},{m65_q:.6f}), "
          f"quad5=({phi5_q:.6f},{m5_q:.6f}), star65={phi65_s:.6f}")
    print(f"Background e-folds: quad(0.55)={N_bg_055:.3f}, quad(0.9)={N_bg_09:.3f}, star(0.1)={N_bg_s01:.3f}")

    # =========================================================================
    # Experiment 1: Exact benchmarks reproducing arXiv:2607.06441 & 2509.26470
    # =========================================================================
    print("\nExp 1: Benchmarks (homogeneous FLRW, eps_crit, weak/strong branches, Fig 9)...")
    bench_flrw = {
        "quad_60": run_gr(["--dom","FLRW","--nr","100","--rmax","20","--sigma","1000","--phi0",phi60_q,"--phi_bg",phi60_q,"--m",m60_q,"--tmax","5.0","--stop_on_infl","0"]),
        "quad_65": run_gr(["--dom","FLRW","--nr","100","--rmax","20","--sigma","1000","--phi0",phi65_q,"--phi_bg",phi65_q,"--m",m65_q,"--tmax","5.0","--stop_on_infl","0"]),
        "quad_5":  run_gr(["--dom","FLRW","--nr","100","--rmax","20","--sigma","1000","--phi0",phi5_q,"--phi_bg",phi5_q,"--m",m5_q,"--tmax","3.0","--stop_on_infl","0"]),
        "star_65": run_gr(["--dom","FLRW","--pot","star","--nr","100","--rmax","20","--sigma","1000","--phi0",phi65_s,"--phi_bg",phi65_s,"--tmax","5.0","--stop_on_infl","0"]),
    }
    for k, v in bench_flrw.items():
        print(f"  FLRW {k}: N_c={v['N_c']:.4f}, N_ext={v['N_extrap']:.4f}, H_l2={v['max_H_l2']:.2e}, M_l2={v['max_M_l2']:.2e}")

    eps_crit_rows = []
    for sig in [0.77, 1.0, 1.5, 2.0, 3.0, 5.0, 10.0]:
        rmx = max(20.0, 4.0 * sig)
        if run_gr(["--dom","AF","--nr","300","--rmax",rmx,"--sigma",sig,"--eps","1.0","--phi0",phi60_q,"--m",m60_q,"--id_only"])["ok"]:
            ec = 1.0
        else:
            lo, hi = 0.0, 1.0
            for _ in range(18):
                mid = 0.5 * (lo + hi)
                if run_gr(["--dom","AF","--nr","300","--rmax",rmx,"--sigma",sig,"--eps",mid,"--phi0",phi60_q,"--m",m60_q,"--id_only"])["ok"]:
                    lo = mid
                else:
                    hi = mid
            ec = lo
        eps_crit_rows.append({"sigma": sig, "eps_crit": ec, "eps_crit_times_sigma2": ec * sig * sig})
        print(f"  eps_crit(sigma={sig:5.2f}) = {ec:.5f}  (eps_crit*sigma^2 = {ec*sig*sig:.5f})")

    branches_077 = {}
    for br in ["weak", "strong"]:
        branches_077[br] = run_gr(["--dom","AF","--nr","600","--rmax","20","--sigma","0.77","--eps","0.45","--branch",br,
                                   "--phi0",phi60_q,"--m",m60_q,"--tmax","4.0","--stop_on_infl","1","--id_sub","2","--check_every","20"])
        r = branches_077[br]
        print(f"  Fig1 sigma=0.77 eps=0.45 {br:6s}: psi_c={r['psi_c']:.4f}, sig_p={r['sigma_prop']:.3f}, "
              f"infl={r['infl_confirmed']}, bh={r['ever_bh']}, N_ext={r['N_extrap']:.2f}")

    fig9_rows = []
    for sig in [1.5, 2.0, 2.25, 2.5, 3.0, 4.0, 5.0, 7.0]:
        r = run_gr(["--dom","AF","--nr","300","--rmax",max(25.0, 4.0*sig),"--sigma",sig,"--eps","0.0",
                    "--phi0",phi60_q,"--m",m60_q,"--tmax","6.0","--stop_on_infl","1","--check_every","20"])
        fig9_rows.append({"sigma": sig, "sigma_prop": r["sigma_prop"], "infl": r["infl_confirmed"],
                          "bh": r["ever_bh"], "blew": r["blew_up"], "N_c": r["N_c"], "N_extrap": r["N_extrap"],
                          "H_l2": r["max_H_l2"], "bdry_hit": r["bdry_reached_origin"]})
    print("  Fig9 AF(60) transition: " + ", ".join(f"{x['sigma']}:{x['N_extrap']:.1f}({'I' if x['infl'] else 'B'})" for x in fig9_rows))

    # =========================================================================
    # Experiment 2a: Profile-Matching Sensitivity Audit at Pi0 = 0 (quad_65)
    # =========================================================================
    print("\nExp 2a: Profile-matching sensitivity audit at Pi0=0 (AF vs additive vs lp_raw vs lp p=4,6,8)...")
    prof_sens_rows = []
    pred_60 = lambda r: r["ok"] and r.get("infl_confirmed", False) and not r.get("blew_up", False) and r.get("N_extrap", 0.0) >= 60.0
    pred_60_t4 = lambda r: r["ok"] and not r.get("blew_up", False) and r.get("N_extrap", 0.0) >= 60.0
    for lbl, dom, pbg, pmode, pp, rmax in [
        ("AF",              "AF",     0.00, "lp",       4, None),
        ("FLRW_additive",   "FLRW",   0.55, "additive", 1, None),
        ("FLRW_lp_raw_p4",  "FLRW",   0.55, "lp_raw",   4, None),
        ("FLRW_lp_p4",      "FLRW",   0.55, "lp",       4, None),
        ("FLRW_lp_p6",      "FLRW",   0.55, "lp",       6, None),
        ("FLRW_lp_p8",      "FLRW",   0.55, "lp",       8, None),
        ("PER_EQ_L12_lp4",  "PER_EQ", 0.55, "lp",       4, 12.0),
    ]:
        base_soi = ["--dom",dom,"--nr","450","--eps","0.0","--Pi0","0.0","--phi0",phi65_q,"--phi_bg",pbg,"--m",m65_q,
                    "--tmax","6.0","--stop_on_infl","1","--check_every","20","--prof_mode",pmode,"--prof_p",pp]
        base_t4  = ["--dom",dom,"--nr","900","--eps","0.0","--Pi0","0.0","--phi0",phi65_q,"--phi_bg",pbg,"--m",m65_q,
                    "--tmax","4.0","--stop_on_infl","0","--check_every","40","--prof_mode",pmode,"--prof_p",pp]
        if rmax is None:
            base_soi += ["--rmax_auto"]
            base_t4  += ["--rmax", "30.0"]
        else:
            base_soi += ["--rmax", str(rmax)]
            base_t4  += ["--rmax", str(rmax)]
        b_soi = bisect_sigma_for(pred_60, base_soi, 4.2, 5.4, tol=0.004, max_it=14)
        b_t4  = bisect_sigma_for(pred_60_t4, base_t4, 4.2, 5.4, tol=0.004, max_it=14)
        r_chk = run_gr(base_t4 + ["--sigma", "4.96"])
        row = {
            "label": lbl, "domain": dom, "phi_bg": pbg, "prof_mode": pmode, "prof_p": pp,
            "sig60_soi1": round(b_soi["sigma_prop"], 4) if b_soi["bracketed"] else None,
            "sig60_t4_nr900": round(b_t4["sigma_prop"], 4) if b_t4["bracketed"] else None,
            "N_at_496_t4": round(r_chk["N_extrap"], 4),
            "H_at_496_t4": r_chk["max_H_l2"],
        }
        prof_sens_rows.append(row)
        print(f"  {lbl:16s}: sig60(soi=1)={row['sig60_soi1']:.4f}, sig60(t=4,nr=900)={row['sig60_t4_nr900']:.4f}, "
              f"N(4.96,t=4)={row['N_at_496_t4']:.4f}, H={row['H_at_496_t4']:.2e}")

    # =========================================================================
    # Experiment 2b: Matched Boundary-Bias Comparison with Pi0 != 0 (lp p=4)
    # =========================================================================
    print("\nExp 2b: Matched Pi0 threshold & amplitude scans (quad phi65, matched L4 floor)...")
    pi_vals = [-0.30, -0.15, 0.00, 0.15, 0.30]
    pi_thresh_rows = []
    pi_fixed_rows = []

    dom_specs = [
        ("AF",     "AF",     25.0, 0.00),
        ("FLRW",   "FLRW",   25.0, 0.55),
        ("PER_EQ", "PER_EQ", 12.0, 0.55),
    ]
    for label, dom, rmax, pbg in dom_specs:
        for Pi0 in pi_vals:
            rf = run_gr(["--dom",dom,"--nr","600","--rmax",rmax,"--sigma","2.5","--eps","0.0","--Pi0",Pi0,
                         "--phi0",phi65_q,"--phi_bg",pbg,"--m",m65_q,"--tmax","6.0","--stop_on_infl","1","--check_every","20"])
            pi_fixed_rows.append({
                "domain": label, "Pi0": Pi0, "sigma": 2.5, "sigma_prop": rf["sigma_prop"],
                "infl": rf["infl_confirmed"], "bh": rf["ever_bh"], "blew": rf["blew_up"],
                "N_c": rf["N_c"], "N_extrap": rf["N_extrap"], "omA_peak": rf["omega_A_peak"],
                "H_l2": rf["max_H_l2"], "bdry_hit": rf["bdry_reached_origin"],
            })

            base = ["--dom",dom,"--nr","450","--eps","0.0","--Pi0",Pi0,"--phi0",phi65_q,"--phi_bg",pbg,"--m",m65_q,"--tmax","6.0","--stop_on_infl","1","--check_every","20"]
            if dom == "PER_EQ":
                base += ["--rmax", str(rmax)]
                hi_sig = 11.5
            else:
                base += ["--rmax_auto"]
                hi_sig = 14.5 if Pi0 == -0.30 else 10.0
            b_infl = bisect_sigma_for(lambda r: r["ok"] and r.get("infl_confirmed", False) and not r.get("blew_up", False),
                                      base, 1.0, min(hi_sig, 5.5), tol=0.02, max_it=12)
            b_60 = bisect_sigma_for(pred_60, base, 2.0, hi_sig, tol=0.02, max_it=13)

            base_amp = ["--dom",dom,"--nr","450","--rmax",rmax,"--sigma","4.0","--eps","0.0","--Pi0",Pi0,"--phi_bg",pbg,"--tmax","6.0","--stop_on_infl","1","--check_every","20"]
            b_amp = bisect_phi0_for_60(base_amp, 2.95, 3.70, m65_q, tol=0.01, max_it=12)

            row = {
                "domain": label, "Pi0": Pi0, "phi_bg": pbg, "rmax": rmax,
                "sig_infl": round(b_infl["sigma_prop"], 4) if b_infl["bracketed"] else None,
                "sig_infl_ok": b_infl["bracketed"],
                "sig_60": round(b_60["sigma_prop"], 4) if b_60["bracketed"] else None,
                "sig_60_ok": b_60["bracketed"],
                "phi0_60": round(b_amp["phi0"], 4) if b_amp["bracketed"] else None,
                "phi0_60_ok": b_amp["bracketed"],
                "N_at_sig25": round(rf["N_extrap"], 4), "infl_at_sig25": rf["infl_confirmed"], "bh_at_sig25": rf["ever_bh"],
            }
            pi_thresh_rows.append(row)
            print(f"  {label:6s} Pi0={Pi0:+.2f}: sig_infl={str(row['sig_infl']):>7s}, "
                  f"sig_60={str(row['sig_60']):>7s}, phi0_60(sig=4)={str(row['phi0_60']):>7s}, "
                  f"N(2.5)={rf['N_extrap']:.2f}({'I' if rf['infl_confirmed'] else 'B'})")

    # Onset resolution check (Pi0=0, nr=450, 900, 1800) demonstrating unequal-dr artifact
    print("\nExp 2c: Onset sig_infl resolution check at Pi0=0 (nr=450, 900, 1800)...")
    onset_res_rows = []
    for nr in [450, 900, 1800]:
        for lbl, dom, rmax, pbg in [("AF","AF",25.0,0.0), ("FLRW","FLRW",25.0,0.55), ("PER_EQ","PER_EQ",12.0,0.55)]:
            b = ["--dom",dom,"--nr",nr,"--rmax",rmax,"--eps","0.0","--Pi0","0.0","--phi0",phi65_q,"--phi_bg",pbg,"--m",m65_q,"--tmax","6.0","--stop_on_infl","1","--check_every","20"]
            bo = bisect_sigma_for(lambda r: r["ok"] and r.get("infl_confirmed", False) and not r.get("blew_up", False), b, 1.4, 3.0, tol=0.01, max_it=12)
            onset_res_rows.append({"domain": lbl, "nr": nr, "rmax": rmax, "dr": round(rmax/nr, 5), "sig_infl": round(bo["sigma_prop"], 4) if bo["bracketed"] else None})
        sub = [r for r in onset_res_rows if r["nr"] == nr]
        print(f"  nr={nr:4d}: " + ", ".join(f"{r['domain']}(dr={r['dr']:.4f})={r['sig_infl']:.4f}" for r in sub))

    # Pi0=-0.30 resolution convergence at sig=12.5, t=2.0 (showing AF and FLRW converge together)
    print("\nExp 2d: Pi0=-0.30 convergence check (sig=12.5, t=2.0, nr=600, 1200, 2400)...")
    pim030_conv = []
    for dom, pbg in [("AF", 0.0), ("FLRW", 0.55)]:
        for nr in [600, 1200, 2400]:
            r = run_gr(["--dom",dom,"--nr",nr,"--rmax","60.0","--sigma","12.5","--eps","0.0","--Pi0","-0.30",
                        "--phi0",phi65_q,"--phi_bg",pbg,"--m",m65_q,"--tmax","2.0","--stop_on_infl","0","--check_every","40"])
            pim030_conv.append({"domain": dom, "nr": nr, "N_extrap": round(r["N_extrap"], 4), "H_l2": r["max_H_l2"], "r_H": r["r_H"]})
            print(f"  Pi0=-0.30 {dom:4s} nr={nr:4d}: N_ext(t=2)={r['N_extrap']:.4f}, H_l2={r['max_H_l2']:.2e}")

    # Box-size bias scan: PER_EQ converging to FLRW + matched AF reference (sigma=3.0, fixed dr=0.04)
    print("\nExp 2e: PER_EQ box-size scan (sigma=3.0, matched L4, dr=0.04)...")
    box_scan_rows = []
    for pbg, Ls in [(0.55, [10.0, 12.0, 16.0, 20.0, 30.0]), (0.9, [6.0, 8.0, 10.0, 15.0])]:
        for L in Ls:
            for Pi0 in [-0.15, 0.0, 0.15]:
                r = run_gr(["--dom","PER_EQ","--nr",max(250, int(25*L)),"--rmax",L,"--sigma","3.0","--eps","0.0","--Pi0",Pi0,
                            "--phi0",phi65_q,"--phi_bg",pbg,"--m",m65_q,"--tmax","6.0","--stop_on_infl","1","--check_every","20"])
                if r["ok"]:
                    box_scan_rows.append({"domain": "PER_EQ", "phi_bg": pbg, "L": L, "sigma": 3.0, "Pi0": Pi0, "infl": r["infl_confirmed"],
                                          "bh": r["ever_bh"], "N_extrap": r["N_extrap"], "H_l2": r["max_H_l2"]})
        for Pi0 in [-0.15, 0.0, 0.15]:
            r = run_gr(["--dom","FLRW","--nr","750","--rmax","30.0","--sigma","3.0","--eps","0.0","--Pi0",Pi0,
                        "--phi0",phi65_q,"--phi_bg",pbg,"--m",m65_q,"--tmax","6.0","--stop_on_infl","1","--check_every","20"])
            box_scan_rows.append({"domain": "FLRW", "phi_bg": pbg, "L": float("inf"), "sigma": 3.0, "Pi0": Pi0, "infl": r["infl_confirmed"],
                                  "bh": r["ever_bh"], "N_extrap": r["N_extrap"], "H_l2": r["max_H_l2"]})
    # Also matched AF reference at sigma=3.0, dr=0.04
    for Pi0 in [-0.15, 0.0, 0.15]:
        r = run_gr(["--dom","AF","--nr","750","--rmax","30.0","--sigma","3.0","--eps","0.0","--Pi0",Pi0,
                    "--phi0",phi65_q,"--phi_bg","0.0","--m",m65_q,"--tmax","6.0","--stop_on_infl","1","--check_every","20"])
        box_scan_rows.append({"domain": "AF", "phi_bg": 0.0, "L": float("inf"), "sigma": 3.0, "Pi0": Pi0, "infl": r["infl_confirmed"],
                              "bh": r["ever_bh"], "N_extrap": r["N_extrap"], "H_l2": r["max_H_l2"]})
    for r in box_scan_rows:
        if r["Pi0"] == 0.0:
            print(f"  {r['domain']:6s} pbg={r['phi_bg']} L={r['L']:5.1f} Pi0=0: N_ext={r['N_extrap']:.3f}, H_l2={r['H_l2']:.2e}")

    # =========================================================================
    # Experiment 3a: Matched Independent Shear A0 scan (sig=2.5 legacy & sig=4.0 well-resolved)
    # =========================================================================
    print("\nExp 3a: Matched shear A0 scan (quad phi65, eps=0.05, sigma=2.5, Pi0=0.0, nr=450)...")
    shear_rows = []
    for label, dom, rmax, pbg in dom_specs:
        for A0 in [-0.80, -0.50, -0.30, 0.00, 0.30, 0.50, 0.80]:
            r = run_gr(["--dom",dom,"--init","shear","--nr","450","--rmax",rmax,"--sigma","2.5","--eps","0.05",
                        "--Pi0","0.0","--A0",A0,"--phi0",phi65_q,"--phi_bg",pbg,"--m",m65_q,"--tmax","6.0","--stop_on_infl","1","--check_every","20"])
            if r["ok"]:
                shear_rows.append({
                    "domain": label, "A0": A0, "psi_c": r["psi_c"], "sigma_prop": r["sigma_prop"],
                    "omega_A_peak": r["omega_A_peak"], "R3_peak": r["R3_peak"], "r_R3_peak": r["r_R3_peak"],
                    "infl": r["infl_confirmed"], "bh": r["ever_bh"], "blew": r["blew_up"],
                    "N_c": r["N_c"], "N_extrap": r["N_extrap"],
                    "id_max_H": r["id_max_H"], "t0_H_l2": r["t0_H_l2"], "t0_M_l2": r["t0_M_l2"],
                    "H_l2": r["max_H_l2"],
                    "hc_in": r["hc_entered_infl_horizon"], "hcb_in": r["hcb_entered_infl_horizon"],
                })
                print(f"  {label:6s} A0={A0:+.2f}: psi_c={r['psi_c']:.3f}, sig_p={r['sigma_prop']:.3f}, omA={r['omega_A_peak']:.3f}, "
                      f"infl={r['infl_confirmed']}, bh={r['ever_bh']}, N_ext={r['N_extrap']:.2f}, t0H={r['t0_H_l2']:.1e}, H_l2={r['max_H_l2']:.1e}")
            else:
                shear_rows.append({"domain": label, "A0": A0, "ok": False})

    print("\nExp 3a-ii: Well-resolved matched shear scan (eps=0.02, sigma=4.0, t=2.0, nr=450 & 900)...")
    shear_sig4_rows = []
    for label, dom, rmax, pbg in [("AF","AF",30.0,0.0), ("FLRW","FLRW",30.0,0.55), ("PER_EQ","PER_EQ",12.0,0.55)]:
        for A0 in [-0.50, -0.30, 0.00, 0.30, 0.50]:
            for nr in [450, 900]:
                r = run_gr(["--dom",dom,"--init","shear","--nr",nr,"--rmax",rmax,"--sigma","4.0","--eps","0.02",
                            "--Pi0","0.0","--A0",A0,"--phi0",phi65_q,"--phi_bg",pbg,"--m",m65_q,"--tmax","2.0","--stop_on_infl","0","--check_every","40"])
                if r["ok"]:
                    shear_sig4_rows.append({
                        "domain": label, "A0": A0, "nr": nr, "psi_c": r["psi_c"], "sigma_prop": r["sigma_prop"],
                        "omega_A_peak": r["omega_A_peak"], "R3_peak": r["R3_peak"],
                        "N_c": r["N_c"], "N_extrap": r["N_extrap"], "r_H": r["r_H"],
                        "bh": r["ever_bh"], "t0_H_l2": r["t0_H_l2"], "H_l2": r["max_H_l2"],
                    })
                    if nr == 900:
                        print(f"  sig4 {label:6s} A0={A0:+.2f} (nr=900): sig_p={r['sigma_prop']:.4f}, N_ext(t=2)={r['N_extrap']:.4f}, rH={r['r_H']:.4f}, t0H={r['t0_H_l2']:.1e}, H={r['max_H_l2']:.2e}")

    # =========================================================================
    # Experiment 3b: Matched Starobinsky Plateau Check (phi_bg = 0.1)
    # =========================================================================
    print("\nExp 3b: Matched Starobinsky plateau (phi65_s, N_bg(0.1)=0.184, sigma=2.5 & late-time t=4.0 sig_60)...")
    star_rows = []
    for label, dom, rmax, pbg in [("AF","AF",25.0,0.0), ("FLRW","FLRW",25.0,0.1),
                                  ("PER_EQ_L5","PER_EQ",5.0,0.1), ("PER_EQ_L8","PER_EQ",8.0,0.1), ("PER_EQ_L10","PER_EQ",10.0,0.1)]:
        for Pi0 in [-0.20, 0.00, 0.20]:
            r = run_gr(["--dom",dom,"--pot","star","--nr",max(250, int(25*rmax)) if dom=="PER_EQ" else 300,
                        "--rmax",rmax,"--sigma","2.5","--eps","0.0","--Pi0",Pi0,
                        "--phi0",phi65_s,"--phi_bg",pbg,"--tmax","4.0","--stop_on_infl","0","--check_every","40"])
            if r["ok"]:
                star_rows.append({
                    "domain": label, "L": rmax, "Pi0": Pi0, "infl": r["infl_confirmed"], "bh": r["ever_bh"],
                    "N_c": r["N_c"], "N_extrap": r["N_extrap"], "H_l2": r["max_H_l2"],
                    "bdry_hit": r["bdry_reached_origin"],
                })
                print(f"  STAR(t=4) {label:10s} Pi0={Pi0:+.2f}: infl={r['infl_confirmed']}, N_ext={r['N_extrap']:.3f}, H_l2={r['max_H_l2']:.2e}")

    star_sig60 = {}
    for label, dom, rmax, pbg, pmode in [
        ("AF",             "AF",     25.0, 0.0, "lp"),
        ("FLRW_lp4",       "FLRW",   25.0, 0.1, "lp"),
        ("FLRW_additive",  "FLRW",   25.0, 0.1, "additive"),
        ("PER_EQ_L10",     "PER_EQ", 10.0, 0.1, "lp"),
        ("PER_EQ_L20",     "PER_EQ", 20.0, 0.1, "lp"),
    ]:
        base = ["--dom",dom,"--pot","star","--nr","450","--eps","0.0","--Pi0","0.0","--phi0",phi65_s,"--phi_bg",pbg,
                "--tmax","4.0","--stop_on_infl","0","--check_every","40","--prof_mode",pmode]
        if dom == "PER_EQ":
            base += ["--rmax", str(rmax)]; hi_s = min(rmax - 0.5, 9.5)
        else:
            base += ["--rmax_auto"]; hi_s = 9.5
        star_sig60[label] = bisect_sigma_for(pred_60_t4, base, 5.5, hi_s, tol=0.008, max_it=14)
        print(f"  STAR sig_60 (t=4.0) [{label:13s}]: {star_sig60[label].get('sigma_prop'):.4f}")

    # =========================================================================
    # Experiment 4: Direct Forward Null-Ray Causal-Connection Tests (matched L4)
    # =========================================================================
    print("\nExp 4: Forward null-ray causal-connection tests (matched L4)...")
    causal_cases = [
        ("AF_strong_sig077_eps045", ["--dom","AF","--nr","600","--rmax","20","--sigma","0.77","--eps","0.45","--branch","strong","--phi0",phi65_q,"--m",m65_q,"--tmax","5.0","--stop_on_infl","1","--id_sub","2","--check_every","10"]),
        ("AF_weak_sig077_eps045",   ["--dom","AF","--nr","600","--rmax","20","--sigma","0.77","--eps","0.45","--branch","weak","--phi0",phi65_q,"--m",m65_q,"--tmax","5.0","--stop_on_infl","1","--id_sub","2","--check_every","10"]),
        ("AF_strong_sig15_eps022",  ["--dom","AF","--nr","600","--rmax","20","--sigma","1.5","--eps","0.22","--branch","strong","--phi0",phi65_q,"--m",m65_q,"--tmax","5.0","--stop_on_infl","1","--id_sub","2","--check_every","10"]),
        ("AF_shear_sig25_A0m80",    ["--dom","AF","--init","shear","--nr","450","--rmax","25","--sigma","2.5","--eps","0.05","--A0","-0.80","--phi0",phi65_q,"--m",m65_q,"--tmax","6.0","--stop_on_infl","1","--check_every","15"]),
        ("FLRW_shear_sig25_A0p00",  ["--dom","FLRW","--init","shear","--nr","450","--rmax","25","--sigma","2.5","--eps","0.05","--A0","0.00","--phi0",phi65_q,"--phi_bg","0.55","--m",m65_q,"--tmax","6.0","--stop_on_infl","1","--check_every","15"]),
        ("FLRW_shear_sig25_A0m80",  ["--dom","FLRW","--init","shear","--nr","450","--rmax","25","--sigma","2.5","--eps","0.05","--A0","-0.80","--phi0",phi65_q,"--phi_bg","0.55","--m",m65_q,"--tmax","6.0","--stop_on_infl","1","--check_every","15"]),
        ("PER_shear_sig25_A0m80",   ["--dom","PER_EQ","--init","shear","--nr","450","--rmax","12","--sigma","2.5","--eps","0.05","--A0","-0.80","--phi0",phi65_q,"--phi_bg","0.55","--m",m65_q,"--tmax","6.0","--stop_on_infl","1","--check_every","15"]),
        ("AF_large_sig55_eps001",   ["--dom","AF","--nr","450","--rmax","30","--sigma","5.5","--eps","0.01","--phi0",phi65_q,"--m",m65_q,"--tmax","6.0","--stop_on_infl","1","--check_every","15"]),
        ("FLRW_large_sig55_eps001", ["--dom","FLRW","--nr","450","--rmax","30","--sigma","5.5","--eps","0.01","--phi0",phi65_q,"--phi_bg","0.55","--m",m65_q,"--tmax","6.0","--stop_on_infl","1","--check_every","15"]),
        ("PER_large_sig55_eps001",  ["--dom","PER_EQ","--nr","450","--rmax","12","--sigma","5.5","--eps","0.01","--phi0",phi65_q,"--phi_bg","0.55","--m",m65_q,"--tmax","6.0","--stop_on_infl","1","--check_every","15"]),
    ]
    causal_rows = []
    for name, args in causal_cases:
        ray_p = TMP_DIR / f"ray_{name}.csv"
        r = run_gr(args + ["--ray_file", str(ray_p)])
        if not r["ok"]:
            causal_rows.append({"case": name, "ok": False})
            continue
        causal_rows.append({"case": name, **{k: r.get(k) for k in [
            "ok","psi_c","sigma_prop","R3_peak","r_R3_peak","r_hc_max","infl_confirmed","ever_bh",
            "N_extrap","t_final","r_H","R_H","r_in_pk_end","r_in_hcb_end","r_out_0_end","r_in_bdry_end",
            "hc_reached_origin","t_hc_hits_origin","hc_entered_infl_horizon","hcb_entered_infl_horizon",
            "bdry_reached_origin","max_H_l2","max_M_l2"]}})
        print(f"  {name:24s}: R3pk={r['R3_peak']:.2f}@{r['r_R3_peak']:.2f} infl={r['infl_confirmed']} N_ext={r['N_extrap']:.2f} hc_in={r['hc_entered_infl_horizon']}")

    # =========================================================================
    # Experiment 5: Convergence Ladder & Outer Domain-Size Independence (matched L4)
    # =========================================================================
    print("\nExp 5: 4-resolution convergence ladder & rmax domain-size independence (matched L4)...")
    conv_rows = []
    conv_configs = [
        ("AF_quad_Pi015",    ["--dom","AF","--rmax","25","--sigma","3.0","--eps","0.0","--Pi0","0.15","--phi0",phi65_q,"--m",m65_q,"--tmax","2.0","--stop_on_infl","0","--id_sub","2","--check_every","40"]),
        ("FLRW_quad_Pi015",  ["--dom","FLRW","--rmax","25","--sigma","3.0","--eps","0.0","--Pi0","0.15","--phi0",phi65_q,"--phi_bg","0.55","--m",m65_q,"--tmax","2.0","--stop_on_infl","0","--id_sub","2","--check_every","40"]),
        ("PER_quad_Pi015",   ["--dom","PER_EQ","--rmax","12","--sigma","3.0","--eps","0.0","--Pi0","0.15","--phi0",phi65_q,"--phi_bg","0.55","--m",m65_q,"--tmax","2.0","--stop_on_infl","0","--id_sub","2","--check_every","40"]),
        ("FLRW_star_Pi000",  ["--dom","FLRW","--pot","star","--rmax","25","--sigma","2.5","--eps","0.0","--Pi0","0.0","--phi0",phi65_s,"--phi_bg","0.1","--tmax","2.0","--stop_on_infl","0","--id_sub","2","--check_every","40"]),
    ]
    for name, base in conv_configs:
        for nr in [150, 300, 600, 1200]:
            r = run_gr(base + ["--nr", nr])
            conv_rows.append({"config": name, "nr": nr, "H_l2": r["max_H_l2"], "H_linf": r["max_H_linf"],
                              "M_l2": r["max_M_l2"], "M_linf": r["max_M_linf"], "N_c": r["N_c"], "N_extrap": r["N_extrap"]})
            print(f"  CONV {name:16s} nr={nr:4d}: H_l2={r['max_H_l2']:.3e}, M_l2={r['max_M_l2']:.3e}, N_c={r['N_c']:.6f}, N_ext={r['N_extrap']:.4f}")

    dom_indep_rows = []
    for dom, pbg in [("AF", 0.0), ("FLRW", 0.55)]:
        for rmax in [20.0, 30.0, 40.0]:
            nr = int(16 * rmax)
            r = run_gr(["--dom",dom,"--nr",nr,"--rmax",rmax,"--sigma","3.0","--eps","0.0","--Pi0","0.15",
                        "--phi0",phi65_q,"--phi_bg",pbg,"--m",m65_q,"--tmax","5.0","--stop_on_infl","1","--check_every","20"])
            dom_indep_rows.append({"domain": dom, "rmax": rmax, "nr": nr, "infl": r["infl_confirmed"],
                                   "N_c": r["N_c"], "N_extrap": r["N_extrap"], "H_l2": r["max_H_l2"], "bdry_hit": r["bdry_reached_origin"]})
            print(f"  RMAX {dom:4s} rmax={rmax:4.1f} (nr={nr}): N_ext={r['N_extrap']:.5f}, H_l2={r['max_H_l2']:.2e}, bdry_hit={r['bdry_reached_origin']}")

    conv_orders = {}
    for name, _ in conv_configs:
        sub = sorted([r for r in conv_rows if r["config"] == name], key=lambda x: x["nr"])
        conv_orders[name] = {
            f"{sub[i]['nr']}->{sub[i+1]['nr']}": {
                "p_H_l2": math.log2(sub[i]["H_l2"] / sub[i+1]["H_l2"]) if sub[i+1]["H_l2"] > 0 else None,
                "p_M_l2": math.log2(sub[i]["M_l2"] / sub[i+1]["M_l2"]) if sub[i+1]["M_l2"] > 0 else None,
            } for i in range(len(sub) - 1)
        }

    # Save JSON + CSVs
    results = {
        "profile_matching": "peak-matched L4 floor [(phi0^4 - phi_bg^4) G^4 + phi_bg^4]^(1/4), unsubtracted periodic image sum per_norm=0",
        "calibration": {
            "quad_60": {"phi0": phi60_q, "m": m60_q},
            "quad_65": {"phi0": phi65_q, "m": m65_q},
            "quad_5":  {"phi0": phi5_q,  "m": m5_q},
            "star_65": {"phi0": phi65_s},
            "N_bg_quad_055": N_bg_055, "N_bg_quad_09": N_bg_09, "N_bg_star_01": N_bg_s01,
        },
        "exp1_benchmarks": {
            "flrw": bench_flrw,
            "eps_crit": eps_crit_rows,
            "branches_077": branches_077,
            "fig9_af60": fig9_rows,
        },
        "exp2_profile_sensitivity": prof_sens_rows,
        "exp2_pi_thresholds": pi_thresh_rows,
        "exp2_pi_fixed_sig25": pi_fixed_rows,
        "exp2_onset_resolution": onset_res_rows,
        "exp2_pim030_conv": pim030_conv,
        "exp2_box_size_scan": box_scan_rows,
        "exp3_shear_scan": shear_rows,
        "exp3_shear_wellresolved_sig4": shear_sig4_rows,
        "exp3_starobinsky": star_rows,
        "exp3_starobinsky_sig60": star_sig60,
        "exp4_causal_connection": causal_rows,
        "exp5_convergence": conv_rows,
        "exp5_convergence_orders": conv_orders,
        "exp5_domain_independence": dom_indep_rows,
    }
    with open(OUT_DIR / "results.json", "w") as f:
        json.dump(results, f, indent=2)

    for fname, rows in [
        ("eps_crit_fig2.csv", eps_crit_rows),
        ("fig9_af60.csv", fig9_rows),
        ("profile_sensitivity.csv", prof_sens_rows),
        ("pi_thresholds.csv", pi_thresh_rows),
        ("shear_scan.csv", shear_rows),
        ("shear_scan_sig4.csv", shear_sig4_rows),
        ("starobinsky_scan.csv", star_rows),
        ("causal_connection.csv", causal_rows),
        ("convergence.csv", conv_rows),
    ]:
        with open(OUT_DIR / fname, "w", newline="") as f:
            keys = sorted({k for r in rows for k in r.keys()})
            w = csv.DictWriter(f, fieldnames=keys)
            w.writeheader()
            w.writerows(rows)

    # --- Generate 3 clean summary figures ---
    # Fig 1: Fig 9 benchmark + Matched Pi0 60 e-fold thresholds (plus unmatched additive point at Pi0=0)
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4))
    ax = axes[0]
    ax.plot([r["sigma_prop"] for r in fig9_rows], [r["N_extrap"] for r in fig9_rows], "o-", color="#1f77b4", label=r"AF ($\Pi_0=0$, $N_{\rm FLRW}=60$)")
    ax.axvline(2.5, ls="--", color="gray", alpha=0.7, label=r"2607.06441: $\sigma_{\rm prop}\approx 2.5 L_{\rm infl}$")
    ax.axhline(60, ls=":", color="black", alpha=0.5)
    ax.set_xlabel(r"$\sigma_{\rm prop} / L_{\rm infl}$")
    ax.set_ylabel(r"Extrapolated $N_e$")
    ax.set_title("Benchmark vs. arXiv:2607.06441 Fig. 9")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)

    ax = axes[1]
    for label, col, mk in [("AF", "#1f77b4", "o"), ("FLRW", "#2ca02c", "s"), ("PER_EQ", "#d62728", "^")]:
        sub = [r for r in pi_thresh_rows if r["domain"] == label and r["sig_60_ok"] and r["Pi0"] >= -0.15]
        if sub:
            ax.plot([r["Pi0"] for r in sub], [r["sig_60"] for r in sub], marker=mk, color=col, lw=1.8, label=f"{label} matched $L_4$ ($N_e\\geq 60$)")
    add_pt = [r for r in prof_sens_rows if r["label"] == "FLRW_additive"][0]
    ax.scatter([0.0], [add_pt["sig60_soi1"]], marker="x", s=85, color="black", zorder=5, label=r"Legacy unmatched FLRW ($p=1$, $\Pi_0=0$)")
    ax.set_xlabel(r"Initial momentum $\Pi_0$ ($L_{\rm infl}^{-1}$)")
    ax.set_ylabel(r"Critical $\sigma_{\rm prop}^{(60)} / L_{\rm infl}$")
    ax.set_title(r"Matched 60 e-Fold Threshold vs. $\Pi_0$ ($\phi_0=\phi_{65}$)")
    ax.legend(fontsize=7.8)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(OUT_DIR / "fig1_boundary_thresholds.png", dpi=150)
    plt.close(fig)

    # Fig 2: Matched Shear scan (well-resolved sig=4.0, nr=900, t=2.0) AND box-size convergence
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4))
    ax = axes[0]
    for label, col, mk in [("AF", "#1f77b4", "o"), ("FLRW", "#2ca02c", "s"), ("PER_EQ", "#d62728", "^")]:
        sub = sorted([r for r in shear_sig4_rows if r["domain"] == label and r["nr"] == 900], key=lambda x: x["sigma_prop"])
        if sub:
            ax.plot([r["sigma_prop"] for r in sub], [r["N_extrap"] for r in sub], marker=mk, color=col, lw=1.8, label=f"{label} (matched $L_4$)")
    ax.set_xlabel(r"$\sigma_{\rm prop} / L_{\rm infl}$ ($A_0 \in [-0.5, +0.5]$)")
    ax.set_ylabel(r"Extrapolated $N_e$ ($t=2.0$, $N_r=900$)")
    ax.set_title(r"Matched Shear Family ($\sigma=4.0, \epsilon=0.02$, York-Scaled)")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)

    ax = axes[1]
    for pbg, col in [(0.55, "#1f77b4"), (0.9, "#d62728")]:
        for Pi0, ls in [(-0.15, "-"), (0.15, "--")]:
            sub = [r for r in box_scan_rows if r["domain"] == "PER_EQ" and r["phi_bg"] == pbg and abs(r["Pi0"] - Pi0) < 1e-9]
            ref = [r for r in box_scan_rows if r["domain"] == "FLRW" and r["phi_bg"] == pbg and abs(r["Pi0"] - Pi0) < 1e-9]
            if sub:
                ax.plot([r["L"] for r in sub], [r["N_extrap"] for r in sub], "o" + ls, color=col,
                        label=rf"$S^3$: $\phi_{{\rm bg}}={pbg}, \Pi_0={Pi0:+.2f}$")
            if ref:
                ax.axhline(ref[0]["N_extrap"], color=col, ls=":", alpha=0.6)
    ax.set_xlabel(r"Closed $S^3$ half-size $L / L_{\rm infl}$ (dotted = FLRW $L=\infty$)")
    ax.set_ylabel(r"Extrapolated $N_e$ ($\sigma=3.0$, matched $L_4$)")
    ax.set_title("Finite-Volume Convergence: $S^3$ $\\to$ FLRW")
    ax.legend(fontsize=7.5)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(OUT_DIR / "fig2_shear_and_boxsize.png", dpi=150)
    plt.close(fig)

    # Fig 3: Null-ray causal diagram + constraint convergence ladder
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4))
    ax = axes[0]
    for cname, col, lbl in [
        ("AF_strong_sig077_eps045", "#d62728", r"AF strong ($\sigma=0.77, \epsilon=0.45$)"),
        ("FLRW_shear_sig25_A0m80", "#2ca02c", r"FLRW shear ($\sigma=2.5, A_0=-0.80$)"),
        ("FLRW_large_sig55_eps001", "#1f77b4", r"FLRW large ($\sigma=5.5, \epsilon=0.01$)"),
    ]:
        rp = TMP_DIR / f"ray_{cname}.csv"
        if rp.exists():
            arr = np.genfromtxt(rp, delimiter=",", names=True)
            ax.plot(arr["r_in_pk"], arr["t"], "-", color=col, label=lbl + " (in from peak)")
            ax.plot(arr["r_out_0"], arr["t"], "--", color=col, alpha=0.55)
            if cname == "AF_strong_sig077_eps045":
                ax.plot(arr["r_in_hcb"], arr["t"], ":", color=col, alpha=0.8, label=r"AF strong (in from $r_{\rm hc}$)")
    ax.set_xlabel(r"Coordinate radius $r / L_{\rm infl}$")
    ax.set_ylabel(r"Coordinate time $t / L_{\rm infl}$")
    ax.set_title("Null Rays: High-Curvature Region vs. Origin Light Cone")
    ax.set_xlim(0, 2.5)
    ax.legend(fontsize=7.2)
    ax.grid(alpha=0.3)

    ax = axes[1]
    for name, col, mk in [
        ("AF_quad_Pi015", "#1f77b4", "o"),
        ("FLRW_quad_Pi015", "#2ca02c", "s"),
        ("PER_quad_Pi015", "#d62728", "^"),
        ("FLRW_star_Pi000", "#9467bd", "D"),
    ]:
        sub = [r for r in conv_rows if r["config"] == name]
        ax.loglog([r["nr"] for r in sub], [r["H_l2"] for r in sub], marker=mk, color=col, label=name)
    nrs = np.array([150, 1200], dtype=float)
    ax.loglog(nrs, 5e-2 * (nrs / 150.0) ** (-2), "k--", alpha=0.5, label=r"$N_r^{-2}$ ref.")
    ax.set_xlabel(r"Radial grid points $N_r$")
    ax.set_ylabel(r"$\max_t \|\mathcal{H}\|_2$ (interior)")
    ax.set_title("Hamiltonian Constraint Convergence ($t=2.0$, matched $L_4$)")
    ax.legend(fontsize=7.5)
    ax.grid(alpha=0.3, which="both")
    fig.tight_layout()
    fig.savefig(OUT_DIR / "fig3_causal_and_convergence.png", dpi=150)
    plt.close(fig)

    print(f"\nSaved PC-003785 Tier A outputs to {OUT_DIR / 'results.json'}, CSVs, and 3 PNG figures.")


if __name__ == "__main__":
    main()
