#!/usr/bin/env python3
"""
Independent coordinate-level verification + full analysis & publication figure generator
for PC-004469 (Gardner criticality vs localized defect excitations in cooled 3D soft-sphere glasses).
"""
import os, sys, struct, glob, json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

def verify_raw_bin(bin_path, kappa=3.5, large_only=True):
    """Independently read raw clone & IS coordinates dumped by gardner_sim and recompute
    Delta_AB, q_T, masking levels m=0..4, cluster counts, and IS classification in pure NumPy."""
    with open(bin_path, "rb") as f:
        N, Nc, has_is, _ = struct.unpack("4i", f.read(16))
        L, T, Delta_ref = struct.unpack("3d", f.read(24))
        px = np.frombuffer(f.read(8*N), dtype=np.float64)
        py = np.frombuffer(f.read(8*N), dtype=np.float64)
        pz = np.frombuffer(f.read(8*N), dtype=np.float64)
        sig = np.frombuffer(f.read(8*N), dtype=np.float64)
        is_large = np.frombuffer(f.read(4*N), dtype=np.int32)
        clones = []
        for c in range(Nc):
            ux = np.frombuffer(f.read(8*N), dtype=np.float64)
            uy = np.frombuffer(f.read(8*N), dtype=np.float64)
            uz = np.frombuffer(f.read(8*N), dtype=np.float64)
            clones.append(np.stack([ux, uy, uz], axis=1))
        clones_is = []
        if has_is:
            for c in range(Nc):
                ux = np.frombuffer(f.read(8*N), dtype=np.float64)
                uy = np.frombuffer(f.read(8*N), dtype=np.float64)
                uz = np.frombuffer(f.read(8*N), dtype=np.float64)
                clones_is.append(np.stack([ux, uy, uz], axis=1))

    ref = np.stack([px, py, pz], axis=1)
    active = (is_large == 1) if large_only else np.ones(N, dtype=bool)
    d_thresh2 = (kappa ** 2) * max(Delta_ref, 1e-12)
    two_aT2 = 2.0 * (1.5 ** 2) * max(Delta_ref, 1e-12)
    r_excls = [-1.0, 0.0, 1.5, 2.5, 3.5]

    pair_qT = {m: [] for m in range(5)}
    pair_dAB = {m: [] for m in range(5)}
    pair_fdef = []
    pair_dIS = []
    pair_PAB = []
    pair_vib_dAB = []
    pair_vib_qT = []
    pair_vib_q2_var = []

    for a in range(Nc):
        for b in range(a + 1, Nc):
            dr = clones[a] - clones[b]
            dr -= dr.mean(axis=0, keepdims=True)
            d2 = np.sum(dr ** 2, axis=1)
            qT = np.exp(-d2 / two_aT2)
            cores = np.where(d2 > d_thresh2)[0]
            pair_fdef.append(len(cores) / N)

            if len(cores) > 0:
                diff = ref[:, None, :] - ref[cores][None, :, :]
                diff -= L * np.round(diff / L)
                min_r2 = np.min(np.sum(diff ** 2, axis=2), axis=1)
            else:
                min_r2 = np.full(N, 1e9)

            for m, re in enumerate(r_excls):
                if m == 0:
                    keep = active
                elif m == 1:
                    keep = active & (d2 <= d_thresh2)
                else:
                    keep = active & (min_r2 > re * re + 1e-12)
                if keep.sum() >= 10:
                    pair_qT[m].append(qT[keep].mean())
                    pair_dAB[m].append(d2[keep].mean())

            if has_is:
                dr_is = clones_is[a] - clones_is[b]
                dr_is -= dr_is.mean(axis=0, keepdims=True)
                d2_is = np.sum(dr_is ** 2, axis=1)
                s2 = d2_is.sum()
                s4 = np.sum(d2_is ** 2)
                pair_dIS.append(s2 / N)
                pair_PAB.append((s2 * s2 / s4) if s4 > 1e-30 else 0.0)
                dr_vib = dr - dr_is
                dr_vib -= dr_vib.mean(axis=0, keepdims=True)
                d2_vib = np.sum(dr_vib ** 2, axis=1)
                q_vib = np.exp(-d2_vib / two_aT2)
                pair_vib_dAB.append(d2_vib[active].mean())
                pair_vib_qT.append(q_vib[active].mean())
                pair_vib_q2_var.append(q_vib[active].var())

    out = {
        "N": N, "Nc": Nc, "L": L, "T": T, "Delta_ref": Delta_ref,
        "fdef": float(np.mean(pair_fdef)),
        "dAB": {m: float(np.mean(pair_dAB[m])) if len(pair_dAB[m]) else None for m in range(5)},
        "qT": {m: float(np.mean(pair_qT[m])) if len(pair_qT[m]) else None for m in range(5)},
    }
    if has_is:
        dIS_arr = np.array(pair_dIS)
        PAB_arr = np.array(pair_PAB)
        q_vib_arr = np.array(pair_vib_qT)
        out["dIS"] = float(dIS_arr.mean())
        out["frac_same_IS"] = float(np.mean(dIS_arr < 1e-8))
        diff_mask = dIS_arr >= 1e-8
        out["PAB_diff"] = float(PAB_arr[diff_mask].mean()) if diff_mask.any() else 0.0
        out["vib_dAB"] = float(np.mean(pair_vib_dAB))
        out["vib_qT"] = float(q_vib_arr.mean())
        out["vib_chi_qT_sample"] = float(active.sum() * np.var(q_vib_arr) / max(np.mean(pair_vib_q2_var), 1e-12))
    return out

def fit_oz_xi(k_vals, Sk_vals, Sk_se, k_max=2.5):
    """Fit Ornstein-Zernike S(k) = S0 / (1 + (k * xi)^2) on low-k shells (k <= k_max)."""
    mask = (k_vals <= k_max) & (Sk_vals > 0) & (Sk_se > 0)
    if mask.sum() < 3:
        mask = (Sk_vals > 0) & (Sk_se > 0)
    k = k_vals[mask]
    y = 1.0 / Sk_vals[mask]
    # Propagate error: sigma(1/S) = sigma(S) / S^2
    sy = Sk_se[mask] / (Sk_vals[mask] ** 2)
    w = 1.0 / np.maximum(sy ** 2, 1e-12)
    x = k ** 2
    # Weighted linear fit y = a + b * x => S0 = 1/a, xi^2 = b/a
    W = np.sum(w)
    Wx = np.sum(w * x)
    Wy = np.sum(w * y)
    Wxx = np.sum(w * x * x)
    Wxy = np.sum(w * x * y)
    det = W * Wxx - Wx * Wx
    if det <= 0:
        return np.nan, np.nan, np.nan, np.nan
    a = (Wxx * Wy - Wx * Wxy) / det
    b = (W * Wxy - Wx * Wy) / det
    var_a = Wxx / det
    var_b = W / det
    cov_ab = -Wx / det
    S0 = 1.0 / a if a > 0 else np.nan
    S0_se = np.sqrt(var_a) / (a * a) if a > 0 else np.nan
    xi2 = b / a if a > 0 else np.nan
    xi2_se = np.sqrt(var_b / (a * a) + (b * b) * var_a / (a ** 4) - 2 * b * cov_ab / (a ** 3)) if a > 0 else np.nan
    return S0, S0_se, xi2, xi2_se

if __name__ == "__main__":
    for bp in sys.argv[1:]:
        print(bp, json.dumps(verify_raw_bin(bp), indent=2))
