#!/usr/bin/env python3
"""Convergence check for flat_gb_and_asymm.py at theta=7.34 deg (m=13,n=1)
with larger Lx (kx_mult=2 -> Lx/2 = 23.4 a >> l_d = 6.76 a!) for riesz 3, 6, 12
and yukawa 2, 4, plus check riesz 12 at (4,1) and (3,1) and (2,1) with larger boxes
and verify exact E_d(s)/(Ya^2) with the periodic dipole constant C_p(aspect)!
"""
import math, os, subprocess, sys
import numpy as np
sys.path.insert(0, ".tmp/PC-015712")
from flat_constants import riesz_ewald_moduli, strain_energy_and_moduli_direct
from measure_core_fast import perfect_e0_shifted, verify_quad_defects
from flat_gb_and_asymm import build_symmetric_tilt_bicrystal

BIN = ".tmp/PC-015712/flat_disl"
OUT = ".tmp/PC-015712/gb_conv"
os.makedirs(OUT, exist_ok=True)


def main():
    cases = [
        ("riesz", 3.0, 8.5, 13, 1, 2, 1),
        ("riesz", 6.0, 5.5, 13, 1, 2, 1),
        ("riesz", 12.0, 4.0, 13, 1, 2, 1),
        ("riesz", 12.0, 4.0, 13, 1, 3, 2),  # bigger box convergence!
        ("riesz", 12.0, 4.0, 10, 1, 2, 2),
        ("riesz", 12.0, 4.0, 7, 1, 2, 2),
        ("riesz", 12.0, 4.0, 3, 1, 2, 2),
        ("riesz", 12.0, 5.0, 13, 1, 2, 1),  # rcut convergence!
        ("yukawa", 2.0, 6.5, 13, 1, 2, 1),
        ("yukawa", 4.0, 4.5, 13, 1, 2, 1),
        ("yukawa", 4.0, 4.5, 13, 1, 3, 2),
        ("yukawa", 4.0, 4.5, 7, 1, 2, 2),
        ("yukawa", 4.0, 4.5, 3, 1, 2, 2),
        ("yukawa", 4.0, 6.0, 13, 1, 2, 1),  # rcut convergence!
    ]
    print(f"{'pot':>7} {'p':>4} {'rc':>4} {'m,n':>5} {'kx,ky':>5} {'th°':>6} {'N':>5} {'Lx':>5} {'Ly':>5} {'n5,n7':>9} {'gamma/Ya':>10} {'E_d_gb/Ya2':>10} {'l_d':>5}")
    for mode, param, rcut, m, n, kx, ky in cases:
        if mode == "riesz":
            Y = riesz_ewald_moduli(param, a=1.0)["Y"]
        else:
            Y = strain_energy_and_moduli_direct(
                lambda r, k=param: np.exp(-k * r) / r,
                lambda r, k=param: -np.exp(-k * r) * (k * r + 1.0) / (r * r),
                lambda r, k=param: np.exp(-k * r) * (k * k * r * r + 2.0 * k * r + 2.0) / (r * r * r),
                r_cut_shells=max(40, int(math.ceil(28.0 / param))), a=1.0
            )["Y"]
        e0 = perfect_e0_shifted(mode, param, rcut)
        fin = os.path.join(OUT, f"bi_{m}_{n}_{kx}_{ky}.dat")
        fout = os.path.join(OUT, f"bi_{m}_{n}_{kx}_{ky}_{mode}_{param}_{rcut}.dat")
        N, Lx, Ly, th = build_symmetric_tilt_bicrystal(m, n, kx, fin, ky_mult=ky)
        if min(Lx, Ly) < 3.05 * rcut:
            ky_u = max(ky, int(math.ceil(3.05 * rcut / (Ly / ky))))
            kx_u = max(kx, int(math.ceil(3.05 * rcut / (Lx / kx))))
            N, Lx, Ly, th = build_symmetric_tilt_bicrystal(m, n, kx_u, fin, ky_mult=ky_u)
            kx, ky = kx_u, ky_u
        res = subprocess.run([BIN, fin, fout, mode, str(param), str(rcut), "600", "1e-7"],
                             capture_output=True, text=True, check=True)
        E = float([t.split("=")[1] for t in res.stdout.strip().split() if t.startswith("E=")][0])
        n5, n7, _ = verify_quad_defects(fout)
        gam = (E - N * e0) / (2.0 * Ly * Y)
        epd = (E - N * e0) / (n7 * Y) if n7 > 0 else float("nan")
        ld = 2.0 * Ly / n7 if n7 > 0 else float("nan")
        print(f"{mode:>7} {param:4.1f} {rcut:4.1f} {m:2d},{n:<2d} {kx},{ky:<3d} {th:6.2f} {N:5d} {Lx:5.1f} {Ly:5.1f} ({n5:2d},{n7:2d}) {gam:10.5f} {epd:10.5f} {ld:5.2f}", flush=True)


if __name__ == "__main__":
    main()
