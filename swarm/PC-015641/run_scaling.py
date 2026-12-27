#!/usr/bin/env python3
"""
Generate exact expanded-ensemble subensemble configs for fixed physical droplet
excess M = V*(rbar - rho_S) in [M_lo, M_hi] at x_n = 0.01830, beta_G = 8.0,
beta_H = 0.3450806 (2205.07238 O(a)-improved x=0.0152473, a*g_3^2 = 0.5455087).

Usage:
  python3 run_scaling.py make_ee --L 24 --mode raw --Mhi 20000
"""
import argparse, math, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
os.makedirs(DATA, exist_ok=True)

def write_ee_cfg(path, L, mode, M_hi=16000.0, rho_S=3.10, tag="ee", n_bins=40):
    V = L**3
    # Fixed physical spherical window hierarchy (independent of L!)
    # Check if mode == smeared1: rho_s peak is slightly lower than raw |Phi|^2 peak!
    # We'll adjust w_lo / w_hi based on measured rho_S (raw ~ 3.1, sm1 ~ 1.7?)
    if mode == "smeared1":
        # 1-step covariant smoothing reduces bare UV variance <Phi^2> from ~3.1 to ~1.5-2.0
        # while keeping broken phase peak around ~14-15 (we'll verify exact numbers in pilot!)
        wins = [
            # (r_in, r_out, o_lo, o_hi, M_lo, M_hi, w_lo, w_hi)
            (1.5, 2.5, -1e30, 14.0, -1e30,  2200.0, 0.5, 11.0),
            (2.8, 3.8,   3.0, 15.0, -1e30,  5500.0, 3.0, 13.5),
            (4.2, 5.2,   4.0, 16.0, -1e30, 12000.0, 4.0, 14.0),
        ]
        r_full_lo = rho_S + 2500.0 / V
        r_full_hi = rho_S + M_hi / V
    else:
        wins = [
            # Small window (V_w ~ 45 sites): NO condensation barrier!
            # Covers entire symmetric phase (o_lo = -1e30) up to small nucleus.
            (1.5, 2.5, -1e30, 15.0, -1e30,  2500.0, 1.5, 12.0),
            # Medium window (V_w ~ 180 sites): grows radius ~2.5 -> 4.0
            (2.8, 3.8,   4.2, 16.0, -1e30,  6000.0, 4.2, 14.0),
            # Bubble window (V_w ~ 470 sites): grows radius ~4.0 -> 5.5
            (4.2, 5.2,   5.2, 17.0, -1e30, 13000.0, 5.2, 15.0),
        ]
        r_full_lo = rho_S + 2500.0 / V
        r_full_hi = rho_S + M_hi / V

    with open(path, "w") as f:
        f.write("# full_vol r_in r_out o_lo o_hi rbar_lo rbar_hi w_file eta n_bins w_lo w_hi\n")
        for i, (ri, ro, ol, oh, mlo, mhi, wl, wh) in enumerate(wins):
            rb_lo = -1e30 if mlo < -1e20 else rho_S + mlo / V
            rb_hi = rho_S + mhi / V
            # Adjust w_hi slightly if window exceeds box size (small L)
            f.write(f"0 {ri:.2f} {ro:.2f} {ol} {oh} {rb_lo} {rb_hi:.6f} data/W_{tag}_{i}.txt 0.0 {n_bins} {wl:.3f} {wh:.3f}\n")
        # Final ensemble: FULL VOLUME over M in [2500, M_hi] (or exact overlap with wins[-1])
        # Note: w_lo/w_hi for full_vol is in rho_bar (which equals rbar for raw, ~rho_S_sm + ... for smeared1)
        if mode == "smeared1":
            f.write(f"1 0 0 -1e30 1e30 {r_full_lo:.6f} {r_full_hi:.6f} data/W_{tag}_3.txt 0.0 {n_bins} 1.0 6.0\n")
        else:
            f.write(f"1 0 0 {r_full_lo:.6f} {r_full_hi:.6f} -1e30 1e30 data/W_{tag}_3.txt 0.0 {n_bins} {r_full_lo:.4f} {r_full_hi:.4f}\n")
    return path

def write_global_cfg(path, L, M_lo=-1500.0, M_hi=16000.0, rho_S=3.10, tag="gl", n_bins=50):
    V = L**3
    lo = max(2.2, rho_S + M_lo / V)
    hi = rho_S + M_hi / V
    with open(path, "w") as f:
        f.write("# full_vol r_in r_out o_lo o_hi rbar_lo rbar_hi w_file eta n_bins w_lo w_hi\n")
        f.write(f"1 0 0 {lo:.6f} {hi:.6f} -1e30 1e30 data/W_{tag}.txt 0.0 {n_bins} {lo:.4f} {hi:.4f}\n")
    return path

def write_lowk_cfg(path, L, q_hi=1.0, M_hi=16000.0, rho_S=3.10, tag="lk", n_bins=40):
    V = L**3
    r_hi = rho_S + M_hi / V
    with open(path, "w") as f:
        f.write("# full_vol r_in r_out o_lo o_hi rbar_lo rbar_hi w_file eta n_bins w_lo w_hi\n")
        f.write(f"1 0 0 0.0 {q_hi:.4f} -1e30 {r_hi:.6f} data/W_{tag}.txt 0.0 {n_bins} 0.0 {q_hi:.4f}\n")
    return path

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["make_ee", "make_gl", "make_lk"])
    ap.add_argument("--L", type=int, required=True)
    ap.add_argument("--mode", default="raw")
    ap.add_argument("--Mhi", type=float, default=16000.0)
    ap.add_argument("--qhi", type=float, default=0.8)
    ap.add_argument("--rhoS", type=float, default=3.10)
    ap.add_argument("--tag", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    if a.cmd == "make_ee":
        write_ee_cfg(a.out, a.L, a.mode, a.Mhi, a.rhoS, a.tag)
    elif a.cmd == "make_gl":
        write_global_cfg(a.out, a.L, -1500.0, a.Mhi, a.rhoS, a.tag)
    else:
        write_lowk_cfg(a.out, a.L, a.qhi, a.Mhi, a.rhoS, a.tag)
