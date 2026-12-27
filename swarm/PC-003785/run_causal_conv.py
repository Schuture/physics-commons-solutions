#!/usr/bin/env python3
"""
Resolution convergence study for the 1+1D causal-connection runs in PC-003785:
  1. AF_strong_sig15_eps022 at nr = 600, 1200, 2400, 4800, 9600
     (demonstrating non-convergence of N_extrap due to isotropic-shift compression
      driving r_H < dr/2 before confirmation, while infl_confirmed=True and hc_in=True persist)
  2. Off-center sheared high-curvature shells (A0 = -0.80, sigma = 2.5, eps = 0.05)
     across AF, FLRW, and PER_EQ at nr = 450, 900, 1800.

Outputs: causal_convergence.csv

Usage:
  OMP_NUM_THREADS=1 python3 -u run_causal_conv.py
"""

import csv
import json
import math
import os
import subprocess
import time
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

from scipy import integrate, optimize

OUT_DIR = Path(__file__).resolve().parent
SRC = OUT_DIR / "gr1d_iso_sph.cpp"
BUILD_DIR = Path(os.environ.get("TMPDIR", str(OUT_DIR)))
BUILD_DIR.mkdir(parents=True, exist_ok=True)
BIN = BUILD_DIR / "gr1d_iso_sph_rev"


def compile_solver():
    if not BIN.exists() or SRC.stat().st_mtime > BIN.stat().st_mtime:
        subprocess.check_call(
            ["g++", "-O3", "-std=c++17", "-Wall", "-Wextra", str(SRC), "-o", str(BIN)]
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


def main():
    compile_solver()
    phi65 = optimize.brentq(lambda p: flrw_N(p) - 65.0, 2.5, 4.0)
    m65 = math.sqrt(3.0 / (4.0 * math.pi)) / phi65

    rows = []

    print("=== 1. AF_strong_sig15_eps022 resolution ladder (nr = 600..9600) ===")
    for nr in [600, 1200, 2400, 4800, 9600]:
        t0 = time.time()
        ce = 20 if nr == 9600 else 10
        cmd = [
            str(BIN), "--dom", "AF", "--nr", str(nr), "--rmax", "20",
            "--sigma", "1.5", "--eps", "0.22", "--branch", "strong",
            "--phi0", f"{phi65:.10f}", "--m", f"{m65:.10f}",
            "--tmax", "5.0", "--stop_on_infl", "1", "--id_sub", "2", "--check_every", str(ce),
        ]
        r = json.loads(subprocess.check_output(cmd).decode().strip())
        row = {
            "case": "AF_strong_sig15_eps022", "domain": "AF", "nr": nr, "rmax": 20.0,
            "dr": round(20.0 / nr, 6), "psi_c": r["psi_c"], "sigma_prop": r["sigma_prop"],
            "R3_peak": r["R3_peak"], "r_R3_peak": r["r_R3_peak"], "r_hc_max": r["r_hc_max"],
            "t_final": r["t_final"], "tau_c": r["tau_c"], "N_c": r["N_c"],
            "N_extrap": r["N_extrap"], "phi_c": r["phi_c"], "Pi_c": r["Pi_c"],
            "r_H": r["r_H"], "infl_confirmed": r["infl_confirmed"], "ever_bh": r["ever_bh"],
            "hc_entered_infl_horizon": r["hc_entered_infl_horizon"],
            "hcb_entered_infl_horizon": r["hcb_entered_infl_horizon"],
            "max_H_l2": r["max_H_l2"], "max_M_l2": r["max_M_l2"],
            "wall_s": round(time.time() - t0, 2),
        }
        rows.append(row)
        print(
            f"  nr={nr:5d} ({row['wall_s']:5.2f}s): N_ext={row['N_extrap']:.4f} "
            f"t={row['t_final']:.4f} rH={row['r_H']:.5f} H={row['max_H_l2']:.2e} "
            f"infl={row['infl_confirmed']} bh={row['ever_bh']} hc_in={row['hc_entered_infl_horizon']}"
        )

    print("\n=== 2. Sheared off-center high-curvature shells (A0 = -0.80, nr = 450..1800) ===")
    for name, dom, rmax, pbg in [
        ("AF_shear_sig25_A0m80",   "AF",     25.0, 0.00),
        ("FLRW_shear_sig25_A0m80", "FLRW",   25.0, 0.55),
        ("PER_shear_sig25_A0m80",  "PER_EQ", 12.0, 0.55),
    ]:
        for nr in [450, 900, 1800]:
            t0 = time.time()
            cmd = [
                str(BIN), "--dom", dom, "--init", "shear", "--nr", str(nr), "--rmax", str(rmax),
                "--sigma", "2.5", "--eps", "0.05", "--A0", "-0.80",
                "--phi0", f"{phi65:.10f}", "--phi_bg", str(pbg), "--m", f"{m65:.10f}",
                "--tmax", "6.0", "--stop_on_infl", "1", "--check_every", "15",
            ]
            r = json.loads(subprocess.check_output(cmd).decode().strip())
            row = {
                "case": name, "domain": dom, "nr": nr, "rmax": rmax,
                "dr": round(rmax / nr, 6), "psi_c": r["psi_c"], "sigma_prop": r["sigma_prop"],
                "R3_peak": r["R3_peak"], "r_R3_peak": r["r_R3_peak"], "r_hc_max": r["r_hc_max"],
                "t_final": r["t_final"], "tau_c": r["tau_c"], "N_c": r["N_c"],
                "N_extrap": r["N_extrap"], "phi_c": r["phi_c"], "Pi_c": r["Pi_c"],
                "r_H": r["r_H"], "infl_confirmed": r["infl_confirmed"], "ever_bh": r["ever_bh"],
                "hc_entered_infl_horizon": r["hc_entered_infl_horizon"],
                "hcb_entered_infl_horizon": r["hcb_entered_infl_horizon"],
                "max_H_l2": r["max_H_l2"], "max_M_l2": r["max_M_l2"],
                "wall_s": round(time.time() - t0, 2),
            }
            rows.append(row)
            print(
                f"  {name:22s} nr={nr:4d} ({row['wall_s']:4.2f}s): N_ext={row['N_extrap']:.4f} "
                f"R3pk={row['R3_peak']:.3f}@{row['r_R3_peak']:.2f} H={row['max_H_l2']:.2e} "
                f"hc_in={row['hc_entered_infl_horizon']} hcb_in={row['hcb_entered_infl_horizon']}"
            )

    out_csv = OUT_DIR / "causal_convergence.csv"
    keys = list(rows[0].keys())
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)
    print(f"Wrote {out_csv} ({len(rows)} rows).")


if __name__ == "__main__":
    main()
