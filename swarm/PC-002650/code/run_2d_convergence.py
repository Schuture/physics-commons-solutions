#!/usr/bin/env python3
"""PC-002650: 2D Hall-MHD grid-convergence audit (64x48, 96x72, 128x96) and rusanov=0 check.

Usage:
  python3 submission/code/run_2d_convergence.py --bin ./hall_mhd_3d --out submission/data/convergence_2d.json --workers 2
  python3 submission/code/run_2d_convergence.py --bin ./hall_mhd_3d --filter E2_128_e002_a355
"""
import argparse
import csv
import json
import math
import os
import subprocess
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
import numpy as np


def zs_val(b, th_deg, alpha_deg, delta=0.5):
    ar = math.radians(alpha_deg)
    thr = math.radians(th_deg)
    b1l = math.sin(ar)
    b2l = b * math.sin(thr - ar)
    return delta * math.atanh((b1l - b2l) / (b1l + b2l))


# (tag, nx, nz, b, r, theta_deg, beta1, alpha_deg, eta, nu, rusanov, Drho, use_zs, t_end)
CASES = [
    # E2 (b=2, r=4, theta=90, SD=35.51, CS=bisect=45.00) at eta=0.002 on 128x96 (z_s-centered)
    ("E2_128_e002_a320", 128, 96, 2.0, 4.0, 90.0, 4.0, 32.0, 0.002, 0.002, 0.08, 0.001, True, 50.0),
    ("E2_128_e002_a355", 128, 96, 2.0, 4.0, 90.0, 4.0, 35.5, 0.002, 0.002, 0.08, 0.001, True, 50.0),
    ("E2_128_e002_a450", 128, 96, 2.0, 4.0, 90.0, 4.0, 45.0, 0.002, 0.002, 0.08, 0.001, True, 50.0),
    ("E2_128_e002_a488", 128, 96, 2.0, 4.0, 90.0, 4.0, 48.8, 0.002, 0.002, 0.08, 0.001, True, 50.0),
    # E3 (b=3, r=4, theta=90, SD=36.32, bisect=45.00, CS=47.10) at eta=0.002 on 128x96 (z_s-centered)
    ("E3_128_e002_a363", 128, 96, 3.0, 4.0, 90.0, 10.0, 36.3, 0.002, 0.002, 0.08, 0.001, True, 50.0),
    ("E3_128_e002_a450", 128, 96, 3.0, 4.0, 90.0, 10.0, 45.0, 0.002, 0.002, 0.08, 0.001, True, 50.0),
    # E2 at eta=0.004 on 64x48 (exact 35.5 deg) and 96x72 (matching E2_loweta 64x48 flags: pert_z0=0, rus=0.08, Drho=0.002)
    ("E2_64_e004_a355", 64, 48, 2.0, 4.0, 90.0, 4.0, 35.5, 0.004, 0.004, 0.08, 0.002, False, 50.0),
    ("E2_96_e004_a355", 96, 72, 2.0, 4.0, 90.0, 4.0, 35.5, 0.004, 0.004, 0.08, 0.002, False, 50.0),
    ("E2_96_e004_a450", 96, 72, 2.0, 4.0, 90.0, 4.0, 45.0, 0.004, 0.004, 0.08, 0.002, False, 50.0),
    # E3 at eta=0.004 on 96x72 (matching E3_eta004 64x48 flags: pert_z0=0, rus=0.08, Drho=0.002)
    ("E3_96_e004_a363", 96, 72, 3.0, 4.0, 90.0, 10.0, 36.3, 0.004, 0.004, 0.08, 0.002, False, 50.0),
    ("E3_96_e004_a410", 96, 72, 3.0, 4.0, 90.0, 10.0, 41.0, 0.004, 0.004, 0.08, 0.002, False, 50.0),
    # E2 at eta=0.008 on 96x72 and 128x96 (matching E2_64x48 flags: pert_z0=0, rus=0.10, Drho=0.002)
    ("E2_96_e008_a320", 96, 72, 2.0, 4.0, 90.0, 4.0, 32.0, 0.008, 0.008, 0.10, 0.002, False, 50.0),
    ("E2_96_e008_a355", 96, 72, 2.0, 4.0, 90.0, 4.0, 35.5, 0.008, 0.008, 0.10, 0.002, False, 50.0),
    ("E2_96_e008_a400", 96, 72, 2.0, 4.0, 90.0, 4.0, 40.0, 0.008, 0.008, 0.10, 0.002, False, 50.0),
    ("E2_96_e008_a450", 96, 72, 2.0, 4.0, 90.0, 4.0, 45.0, 0.008, 0.008, 0.10, 0.002, False, 50.0),
    ("E2_128_e008_a355", 128, 96, 2.0, 4.0, 90.0, 4.0, 35.5, 0.008, 0.008, 0.10, 0.002, False, 50.0),
    ("E2_128_e008_a450", 128, 96, 2.0, 4.0, 90.0, 4.0, 45.0, 0.008, 0.008, 0.10, 0.002, False, 50.0),
    # E3 at eta=0.008 on 96x72 (matching E3_64x48 flags: pert_z0=0, rus=0.10, Drho=0.002)
    ("E3_96_e008_a363", 96, 72, 3.0, 4.0, 90.0, 10.0, 36.3, 0.008, 0.008, 0.10, 0.002, False, 50.0),
    ("E3_96_e008_a450", 96, 72, 3.0, 4.0, 90.0, 10.0, 45.0, 0.008, 0.008, 0.10, 0.002, False, 50.0),
    # Rusanov=0 stability check at low explicit viscosity on 64x48
    ("E2_64_e008_r0_a355", 64, 48, 2.0, 4.0, 90.0, 4.0, 35.5, 0.008, 0.008, 0.0, 0.002, True, 50.0),
    ("E2_64_e008_r0_a450", 64, 48, 2.0, 4.0, 90.0, 4.0, 45.0, 0.008, 0.008, 0.0, 0.002, True, 50.0),
    ("E2_64_e002_r0_a355", 64, 48, 2.0, 4.0, 90.0, 4.0, 35.5, 0.002, 0.002, 0.0, 0.001, True, 50.0),
    ("E2_64_e002_r0_a488", 64, 48, 2.0, 4.0, 90.0, 4.0, 48.8, 0.002, 0.002, 0.0, 0.001, True, 50.0),
    # Delta-independent fixed-viscosity error separation (rusanov=0, nu=0.025, Drho=0.015) on 64x48 and 96x72
    ("E2_64_e008_fv_a355", 64, 48, 2.0, 4.0, 90.0, 4.0, 35.5, 0.008, 0.025, 0.0, 0.015, True, 50.0),
    ("E2_64_e008_fv_a450", 64, 48, 2.0, 4.0, 90.0, 4.0, 45.0, 0.008, 0.025, 0.0, 0.015, True, 50.0),
    ("E2_96_e008_fv_a355", 96, 72, 2.0, 4.0, 90.0, 4.0, 35.5, 0.008, 0.025, 0.0, 0.015, True, 50.0),
    ("E2_96_e008_fv_a450", 96, 72, 2.0, 4.0, 90.0, 4.0, 45.0, 0.008, 0.025, 0.0, 0.015, True, 50.0),
    ("E2_64_e002_fv_a355", 64, 48, 2.0, 4.0, 90.0, 4.0, 35.5, 0.002, 0.025, 0.0, 0.015, True, 50.0),
    ("E2_64_e002_fv_a450", 64, 48, 2.0, 4.0, 90.0, 4.0, 45.0, 0.002, 0.025, 0.0, 0.015, True, 50.0),
    ("E2_96_e002_fv_a355", 96, 72, 2.0, 4.0, 90.0, 4.0, 35.5, 0.002, 0.025, 0.0, 0.015, True, 50.0),
    ("E2_96_e002_fv_a450", 96, 72, 2.0, 4.0, 90.0, 4.0, 45.0, 0.002, 0.025, 0.0, 0.015, True, 50.0),
    ("E3_64_e008_fv_a363", 64, 48, 3.0, 4.0, 90.0, 10.0, 36.3, 0.008, 0.025, 0.0, 0.015, True, 50.0),
    ("E3_64_e008_fv_a450", 64, 48, 3.0, 4.0, 90.0, 10.0, 45.0, 0.008, 0.025, 0.0, 0.015, True, 50.0),
    ("E3_96_e008_fv_a363", 96, 72, 3.0, 4.0, 90.0, 10.0, 36.3, 0.008, 0.025, 0.0, 0.015, True, 50.0),
    ("E3_96_e008_fv_a450", 96, 72, 3.0, 4.0, 90.0, 10.0, 45.0, 0.008, 0.025, 0.0, 0.015, True, 50.0),
    ("E3_64_e002_fv_a363", 64, 48, 3.0, 4.0, 90.0, 10.0, 36.3, 0.002, 0.025, 0.0, 0.015, True, 50.0),
    ("E3_64_e002_fv_a450", 64, 48, 3.0, 4.0, 90.0, 10.0, 45.0, 0.002, 0.025, 0.0, 0.015, True, 50.0),
    ("E3_96_e002_fv_a363", 96, 72, 3.0, 4.0, 90.0, 10.0, 36.3, 0.002, 0.025, 0.0, 0.015, True, 50.0),
    ("E3_96_e002_fv_a450", 96, 72, 3.0, 4.0, 90.0, 10.0, 45.0, 0.002, 0.025, 0.0, 0.015, True, 50.0),
]


def summarize_ts(ts_path, t_end):
    with open(ts_path, newline="") as f:
        rows = list(csv.DictReader(f))
    ts = np.array([float(x["t"]) for x in rows])
    psi = np.array([float(x["psi_rec"]) for x in rows])
    maxJ = max(float(x["max_J"]) for x in rows)
    maxu = max(float(x["max_u"]) for x in rows)
    dE_rel = float(rows[-1]["dE_rel"])
    divB1 = float(rows[-1]["divB"])
    m = ts >= 0.2 * t_end
    m_late = ts >= 0.5 * t_end
    slope = float(np.polyfit(ts[m], psi[m], 1)[0])
    slope_late = float(np.polyfit(ts[m_late], psi[m_late], 1)[0])
    dpsi = float(psi[m][-1] - psi[m][0])
    return {
        "slope_nl": round(slope, 6),
        "slope_late": round(slope_late, 6),
        "dpsi_nl": round(dpsi, 5),
        "psi_end": round(float(psi[-1]), 5),
        "maxJ": round(maxJ, 2),
        "maxu": round(maxu, 4),
        "dE_rel": float(f"{dE_rel:.4e}"),
        "divB1": float(f"{divB1:.3e}"),
    }


def run_one(cfg, bin_path, workdir):
    tag, nx, nz, b, r, th, beta1, alpha, eta, nu, rus, drho, use_zs, t_end = cfg
    a0 = 90.0 - alpha
    pz0 = zs_val(b, th, alpha) if use_zs else 0.0
    out_pref = os.path.join(workdir, tag)
    cmd = [
        bin_path, "--test=run", f"--nx={nx}", "--ny=1", f"--nz={nz}",
        "--Lx=24", "--Ly=24", "--Lz=12",
        f"--b={b}", f"--r={r}", f"--theta={th}", f"--beta1={beta1}",
        "--delta=0.5", "--di=1.0", f"--alpha0={a0}",
        f"--eta={eta}", f"--nu={nu}", f"--Drho={drho}", f"--rusanov={rus}",
        "--pert_uz=0.6", "--pert_wxy=2.5", "--pert_wz=2.0", f"--pert_z0={pz0:.4f}",
        f"--t_end={t_end}", "--diag_every=25", f"--out={out_pref}",
    ]
    env = dict(os.environ, OMP_NUM_THREADS="1")
    t0 = time.time()
    proc = subprocess.run(cmd, env=env, capture_output=True, text=True)
    wall = round(time.time() - t0, 1)
    rec = {
        "tag": tag, "nx": nx, "nz": nz, "b": b, "r": r, "theta": th, "beta1": beta1,
        "alpha": alpha, "eta": eta, "nu": nu, "rusanov": rus, "Drho": drho,
        "pert_z0": round(pz0, 4), "t_end": t_end, "wall": wall,
    }
    if proc.returncode != 0:
        rec["ok"] = False
        rec["err"] = proc.stderr.strip().splitlines()[-1] if proc.stderr.strip() else f"exit {proc.returncode}"
    else:
        rec["ok"] = True
        rec.update(summarize_ts(out_pref + "_ts.csv", t_end))
    print(f"{'OK  ' if rec['ok'] else 'FAIL'} {tag:22s}: {rec.get('slope_nl', rec.get('err'))} (wall={wall}s)", flush=True)
    return tag, rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bin", default="./hall_mhd_3d")
    ap.add_argument("--out", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "convergence_2d.json"))
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--filter", default="")
    args = ap.parse_args()

    selected = [c for c in CASES if args.filter in c[0]]
    with tempfile.TemporaryDirectory() as td:
        with ThreadPoolExecutor(max_workers=args.workers) as ex:
            results = dict(ex.map(lambda c: run_one(c, args.bin, td), selected))
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, "w") as f:
        json.dump(results, f, indent=2)
    print(f"Saved {args.out}")


if __name__ == "__main__":
    main()
