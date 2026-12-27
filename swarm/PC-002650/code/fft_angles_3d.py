#!/usr/bin/env python3
"""Reproduce periodic-invariant 2D Fourier structure-tensor X-line angles for PC-002650 3D runs.

Reads data/r3d_{tag}_{mid_slice,slice}.csv (or a directory passed as argv[1])
and computes the ridge orientation angle alpha = phi_ridge - alpha0 (mod 180 deg) from the
smallest-eigenvalue eigenvector of the power-weighted wavevector tensor
    T_ij = sum_{k != 0} |F(k)|^2 k_i k_j
along with the anisotropy ratio an = lambda_max / lambda_min.
Pass --audit as a second argument to also report cross-diagnostic/time spreads,
dominant discrete periodic Fourier modes (m, n), and peak current/velocity decay.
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


def fft_structure_angle(field, alpha0, Lx=24.0, Ly=24.0, drop_fundamental=False):
    nx, ny = field.shape
    f = field - np.mean(field)
    pwr = np.abs(np.fft.fft2(f)) ** 2
    pwr[0, 0] = 0.0
    kx = 2.0 * math.pi * np.fft.fftfreq(nx, d=Lx / nx)
    ky = 2.0 * math.pi * np.fft.fftfreq(ny, d=Ly / ny)
    KX, KY = np.meshgrid(kx, ky, indexing="ij")
    if drop_fundamental:
        mx = np.round(kx * Lx / (2.0 * math.pi)).astype(int)
        my = np.round(ky * Ly / (2.0 * math.pi)).astype(int)
        MX, MY = np.meshgrid(mx, my, indexing="ij")
        pwr[(np.abs(MX) <= 1) & (np.abs(MY) <= 1)] = 0.0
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


def top_fourier_modes(field, alpha0, top_k=4):
    nx, ny = field.shape
    f = field - np.mean(field)
    pwr = np.abs(np.fft.fft2(f)) ** 2
    pwr[0, 0] = 0.0
    tot = float(np.sum(pwr))
    modes = []
    for ix in range(nx):
        m = ix if ix <= nx // 2 else ix - nx
        for iy in range(ny):
            n = iy if iy <= ny // 2 else iy - ny
            if m > 0 or (m == 0 and n > 0):
                phi = math.degrees(math.atan2(m, -n)) % 180.0
                ang = (phi - alpha0) % 180.0
                modes.append((2.0 * float(pwr[ix, iy]) / max(tot, 1e-30), m, n, round(ang, 1)))
    modes.sort(reverse=True)
    return [{"m": m, "n": n, "pct": round(100.0 * fr, 1), "alpha_deg": ang} for fr, m, n, ang in modes[:top_k]]


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    audit = "--audit" in sys.argv[1:]
    data_dir = args[0] if args else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data")
    out = {}
    audit_out = {}
    for tag, a0, th0, nx, ny in RUNS:
        entry = {"alpha0": int(a0) if a0 == int(a0) else a0,
                 "theta": int(th0) if th0 == int(th0) else th0,
                 "nx": nx, "ny": ny}
        mode_info = {}
        for label, suf in [("mid", "_mid_slice.csv"), ("end", "_slice.csv")]:
            p = os.path.join(data_dir, f"r3d_{tag}{suf}")
            j2, bz, ep = load_fields(p, nx, ny)
            entry[label] = {
                "dJ2": fft_structure_angle(j2, a0),
                "Bz": fft_structure_angle(bz, a0),
                "dEpar": fft_structure_angle(ep, a0),
            }
            if audit:
                mode_info[label] = top_fourier_modes(j2, a0, top_k=4)
                if label == "end":
                    end_hik = {
                        "dJ2": fft_structure_angle(j2, a0, drop_fundamental=True),
                        "dEpar": fft_structure_angle(ep, a0, drop_fundamental=True),
                    }
        out[tag] = entry
        if audit:
            ts_path = os.path.join(data_dir, f"r3d_{tag}_ts.csv")
            with open(ts_path, newline="") as f:
                ts_rows = list(csv.DictReader(f))
            j0 = float(ts_rows[0]["max_J"])
            j1 = float(ts_rows[-1]["max_J"])
            u1 = float(ts_rows[-1]["max_u"])
            end_angs = [entry["end"][k][0] for k in ("dJ2", "dEpar", "Bz")]
            audit_out[tag] = {
                "J0": round(j0, 3),
                "J1": round(j1, 3),
                "u1": round(u1, 4),
                "end_diag_range_deg": [min(end_angs), max(end_angs)],
                "end_diag_spread_deg": round(max(end_angs) - min(end_angs), 2),
                "dJ2_mid_to_end_shift_deg": round(entry["end"]["dJ2"][0] - entry["mid"]["dJ2"][0], 2),
                "end_high_k": end_hik,
                "top_dJ2_modes": mode_info,
            }
    if audit:
        print(json.dumps({"fft_angles": out, "audit": audit_out}, indent=2))
    else:
        print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
