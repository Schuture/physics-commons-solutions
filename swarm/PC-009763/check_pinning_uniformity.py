#!/usr/bin/env python3
"""Quantify spatial uniformity of pinning protocols in 3D binary harmonic spheres.

Compares:
  - template        : Kob & Berthier (2013) dense-liquid template equilibrated at rho=0.672,
                      then rescaled to box L and mapped to closest unique bulk particles.
  - dilute_template : Legacy unrescaled template equilibrated at rho=c*0.675 in box L.
  - random          : i.i.d. uniform random selection of c*N particles.

Metrics (averaged over n_rep realizations per c):
  - pin_nn_mean, pin_nn_min : nearest-neighbor pin-pin distance
  - fano_3x3x3              : Var(n_pin) / Mean(n_pin) across 27 cubic sub-boxes of side L/3
                              (for i.i.d. random pins without replacement, expectation ~ 1 - c;
                               uniform templates suppress sub-box density fluctuations sharply)
"""
import csv
import math
import os
import subprocess
import sys
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
TMP_DIR = os.path.abspath(os.environ.get("REV_TMP", os.path.join(os.getcwd(), ".tmp", "rev")))
BIN = os.path.join(TMP_DIR, "sim_harmonic")
C0_BULK = os.path.join(TMP_DIR, "c0_bulk_T60_r1.dat")
OUT_CSV = os.path.join(SCRIPT_DIR, "data", "pinning_protocol_comparison.csv")


def load_c0(path):
    with open(path) as f:
        hdr = f.readline().split()
        N, rho, L = int(hdr[0]), float(hdr[1]), float(hdr[2])
        arr = np.loadtxt(f)
    return N, rho, L, arr


def analyze_pins(path, nsub=3):
    N, rho, L, arr = load_c0(path)
    pin = arr[:, 1] > 0.5
    pos = arr[pin, 2:5]
    n_pin = len(pos)
    # Nearest-neighbor pin-pin distances (PBC)
    d = pos[:, None, :] - pos[None, :, :]
    d -= L * np.round(d / L)
    dist = np.sqrt(np.sum(d ** 2, axis=-1))
    np.fill_diagonal(dist, np.inf)
    nn = np.min(dist, axis=1)
    # Sub-box Fano factor Var(n)/Mean(n) across nsub^3 cubic cells
    ix = np.clip((pos[:, 0] / L * nsub).astype(int), 0, nsub - 1)
    iy = np.clip((pos[:, 1] / L * nsub).astype(int), 0, nsub - 1)
    iz = np.clip((pos[:, 2] / L * nsub).astype(int), 0, nsub - 1)
    counts = np.zeros((nsub, nsub, nsub), dtype=float)
    np.add.at(counts, (ix, iy, iz), 1.0)
    mean_c = float(np.mean(counts))
    var_c = float(np.var(counts, ddof=0))
    fano = var_c / mean_c if mean_c > 0 else float("nan")
    return float(np.mean(nn)), float(np.std(nn) / np.mean(nn)), float(np.min(nn)), fano


def main():
    os.makedirs(os.path.join(TMP_DIR, "pin_cmp"), exist_ok=True)
    os.makedirs(os.path.join(SCRIPT_DIR, "data"), exist_ok=True)
    if not os.path.exists(BIN) or not os.path.exists(C0_BULK):
        print("Missing binary or c0_bulk_T60_r1.dat", file=sys.stderr)
        sys.exit(1)

    rows = []
    n_rep = 8
    for c in (0.06, 0.10, 0.16, 0.22):
        for pm in ("template", "dilute_template", "random"):
            nn_m, nn_cv, nn_min, fanos = [], [], [], []
            for r in range(n_rep):
                out_c0 = os.path.join(TMP_DIR, "pin_cmp", f"c0_c{int(round(c*100))}_{pm}_r{r}.dat")
                cmd = [
                    BIN, "bulk", f"load_c0={C0_BULK}", "repin=1", "T=6.0", f"c={c}",
                    f"pin_mode={pm}", f"pin_seed={50000 + r * 17 + int(round(c*1000))}",
                    "t_run=0.05", "dt=0.05", "phase=eq", "n_out=1",
                    f"save_c0={out_c0}", "out=/dev/null",
                ]
                subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
                m, cv, mn, fa = analyze_pins(out_c0)
                nn_m.append(m); nn_cv.append(cv); nn_min.append(mn); fanos.append(fa)
            rows.append(dict(
                c=c, pin_mode=pm, n_rep=n_rep,
                pin_nn_mean=round(float(np.mean(nn_m)), 4),
                pin_nn_mean_se=round(float(np.std(nn_m, ddof=1) / math.sqrt(n_rep)), 4),
                pin_nn_min=round(float(np.mean(nn_min)), 4),
                pin_nn_cv=round(float(np.mean(nn_cv)), 4),
                fano_3x3x3=round(float(np.mean(fanos)), 4),
                fano_3x3x3_se=round(float(np.std(fanos, ddof=1) / math.sqrt(n_rep)), 4),
            ))

    with open(OUT_CSV, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"Wrote {len(rows)} rows to {OUT_CSV}")
    for r in rows:
        print(f"  c={r['c']:.2f} {r['pin_mode']:16s} nn_mean={r['pin_nn_mean']:.3f}+/-{r['pin_nn_mean_se']:.3f} "
              f"nn_min={r['pin_nn_min']:.3f} fano={r['fano_3x3x3']:.3f}+/-{r['fano_3x3x3_se']:.3f}")


if __name__ == "__main__":
    main()
