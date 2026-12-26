#!/usr/bin/env python3
"""Reproduce periodic-invariant 2D Fourier structure-tensor X-line angles for PC-002650 3D runs.

Reads submission/PC-002650/data/r3d_{tag}_{mid_slice,slice}.csv (or a directory passed as argv[1])
and computes the ridge orientation angle alpha = phi_ridge - alpha0 (mod 180 deg) from the
smallest-eigenvalue eigenvector of the power-weighted wavevector tensor
    T_ij = sum_{k != 0} |F(k)|^2 k_i k_j
along with the anisotropy ratio an = lambda_max / lambda_min.
"""
import csv
import json
import math
import os
import sys
import numpy as np

RUNS = [
    ("E2_3d", 0.0, 90.0, 48, 48),
    ("E2_3d_rot22", 22.5, 90.0, 48, 48),
    ("E2_3d_64x48", 0.0, 90.0, 64, 64),
    ("E3_3d", 0.0, 90.0, 48, 48),
    ("E4_3d", 0.0, 90.0, 48, 48),
    ("L18_3d", 0.0, 82.87498, 48, 48),
]


def load_fields(path, nx, ny):
    j2 = np.zeros((nx, ny))
    bz = np.zeros((nx, ny))
    ep = np.zeros((nx, ny))
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            i, j = int(r["i"]), int(r["j"])
            j2[i, j] = float(r["J2_max"])
            bz[i, j] = float(r["Bz_mid"])
            ep[i, j] = float(r["Epar_max"])
    return j2, bz, ep


def fft_structure_angle(field, alpha0, Lx=24.0, Ly=24.0):
    nx, ny = field.shape
    f = field - np.mean(field)
    pwr = np.abs(np.fft.fft2(f)) ** 2
    pwr[0, 0] = 0.0
    kx = 2.0 * math.pi * np.fft.fftfreq(nx, d=Lx / nx)
    ky = 2.0 * math.pi * np.fft.fftfreq(ny, d=Ly / ny)
    KX, KY = np.meshgrid(kx, ky, indexing="ij")
    Txx = float(np.sum(pwr * KX * KX))
    Txy = float(np.sum(pwr * KX * KY))
    Tyy = float(np.sum(pwr * KY * KY))
    vals, vecs = np.linalg.eigh(np.array([[Txx, Txy], [Txy, Tyy]]))
    # Smallest eigenvalue eigenvector is tangent to the periodic ridge (perp to dominant k).
    vx, vy = vecs[:, 0]
    phi = math.degrees(math.atan2(vy, vx))
    ang = (phi - alpha0) % 180.0
    an = float(vals[1] / max(vals[0], 1e-30))
    return [round(ang, 2), round(an, 2)]


def main():
    data_dir = sys.argv[1] if len(sys.argv) > 1 else "submission/PC-002650/data"
    out = {}
    for tag, a0, th0, nx, ny in RUNS:
        entry = {"alpha0": int(a0) if a0 == int(a0) else a0,
                 "theta": int(th0) if th0 == int(th0) else th0,
                 "nx": nx, "ny": ny}
        for label, suf in [("mid", "_mid_slice.csv"), ("end", "_slice.csv")]:
            p = os.path.join(data_dir, f"r3d_{tag}{suf}")
            j2, bz, ep = load_fields(p, nx, ny)
            entry[label] = {
                "dJ2": fft_structure_angle(j2, a0),
                "Bz": fft_structure_angle(bz, a0),
                "dEpar": fft_structure_angle(ep, a0),
            }
        out[tag] = entry
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
