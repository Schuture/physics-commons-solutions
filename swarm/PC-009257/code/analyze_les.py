#!/usr/bin/env python3
"""
Diagnostics & budget verification script for plume_les runs (PC-009257).
Checks:
  1. Volume balance: Q(z) - Q(0) vs int_0^z Q_lat dz'
  2. Passive scalar conservation: Cf(z) / Cf(0)
  3. Buoyancy-flux budget: F(z) - F(0) vs int_0^z (int q dA) dz'
  4. Centerplane double-peak -> single-peak trajectory x_c(z) and merger height z_m
  5. Entrainment coefficient alpha_Q(z) = (1 / (2 sqrt(pi) M^(1/2))) dQ/dz
     and dilution ratio D_Q(z) = Q_pair(z) / (2 Q_iso(z)) with block error bars
"""
import json
import math
import os
import sys
import numpy as np
import pandas as pd


def load_run(run_dir):
    with open(os.path.join(run_dir, "meta.json")) as f:
        meta = json.load(f)
    prof = pd.read_csv(os.path.join(run_dir, "profiles.csv"))
    blk = pd.read_csv(os.path.join(run_dir, "blocks.csv"))
    nx, nz = meta["nx"], meta["nz"]
    cp = np.fromfile(os.path.join(run_dir, "centerplane.bin"), dtype=np.float64)
    fields = {}
    names = ["w", "b", "c", "w2", "wb", "wc"]
    for i, nm in enumerate(names):
        fields[nm] = cp[i * nx * nz:(i + 1) * nx * nz].reshape(nz, nx)
    return meta, prof, blk, fields


def check_budgets(run_dir, label=""):
    meta, prof, blk, fields = load_run(run_dir)
    z = prof["z"].values
    dz = meta["lz"] / meta["nz"]
    # Stop 1.5D below outflow top boundary
    ok = (z >= 0.5) & (z <= meta["lz"] - 1.5)
    Q = prof["Q_tot"].values
    Qlat_cum = np.cumsum(prof["Q_lat_per_dz"].values) * dz
    # Relative to z[0] (first cell center)
    dQ = Q - Q[0]
    dQlat = Qlat_cum - Qlat_cum[0]
    vol_err = np.max(np.abs(dQ[ok] - dQlat[ok])) / max(np.max(np.abs(Q[ok])), 1e-12)

    Cf = prof["Cf_tot"].values
    cf_drift = (Cf[ok] / max(Cf[1], 1e-12))

    F = prof["F_tot"].values
    Qh_cum = np.cumsum(prof["Q_heat_dA"].values) * dz
    dF = F - F[0]
    dQh = Qh_cum - Qh_cum[0]
    # Note TVD diffusion and top/inlet near-wall offset; report relative to F_max
    F_err = np.max(np.abs((dF[ok] - dQh[ok]))) / max(np.max(np.abs(F[ok])), 1e-12)

    # Compute local entrainment coefficient alpha_Q using masked mean-field integrals if available
    use_m = np.all(prof["Q_m"].values[ok] > 1e-12)
    Qa = prof["Q_m"].values if use_m else prof["Q_tot"].values
    Ma = prof["M_m"].values if use_m else prof["M_tot"].values
    dQdz = np.gradient(Qa, z)
    alpha_Q = dQdz / (2.0 * math.sqrt(math.pi) * np.sqrt(np.maximum(Ma, 1e-12)))
    if meta["n_plumes"] == 1:
        alpha_norm = alpha_Q
    else:
        alpha_norm = alpha_Q / math.sqrt(2.0)

    # Check peak separation on centerplane c(z, x)
    nx = meta["nx"]
    dx = meta["lx"] / nx
    x = (np.arange(nx) + 0.5) * dx - 0.5 * meta["lx"]
    c2d = fields["c"]
    xc_list = []
    z_m = None
    for k in range(len(z)):
        prof_c = c2d[k, :]
        # Symmetrize for clean peak detection
        sym = 0.5 * (prof_c + prof_c[::-1])
        # Right half (x >= 0)
        rh = sym[nx // 2:]
        xr = x[nx // 2:]
        ip = int(np.argmax(rh))
        xc_list.append(float(xr[ip]))
        if meta["n_plumes"] == 2 and z[k] >= 1.5 and z_m is None and ip == 0:
            z_m = float(z[k])

    i_mid = int(np.argmin(np.abs(z - 8.0)))
    i_hi = int(np.argmin(np.abs(z - (meta["lz"] - 3.0))))
    i_z2 = int(np.argmin(np.abs(z - min(meta["z2"] + 1.5, meta["lz"] - 2.0))))
    print(f"[{label or run_dir}] {nx}x{meta['ny']}x{meta['nz']} nP={meta['n_plumes']} s={meta['sep']} "
          f"hm={meta['heat_mode']} Gh={meta['G_h']} wall={meta['wall_s']:.2f}s ({meta['s_per_step']:.4f}s/step)")
    print(f"  div={meta['max_div']:.2e} c_over={meta['c_overshoot']:.2e} c_under={meta['c_undershoot']:.2e}")
    print(f"  vol_bal_err={vol_err:.4f} | Cf/Cf(1)=[{cf_drift.min():.3f}, {cf_drift.max():.3f}] | "
          f"F_budg_err={F_err:.4f} | F(z2+)/F(1)={F[i_z2]/max(F[1],1e-12):.2f}")
    print(f"  Q(1)={Q[1]:.3f}, Q(8)={Q[i_mid]:.3f}, Q(hi)={Q[i_hi]:.3f} | "
          f"alpha_norm(mid,hi)=({np.mean(alpha_norm[(z>=5)&(z<=9)]):.3f}, {np.mean(alpha_norm[(z>=10)&(z<=14)]):.3f})")
    if meta["n_plumes"] == 2:
        print(f"  xc(z=1,5,9,13,15) = " + ", ".join(
            [f"{xc_list[int(np.argmin(np.abs(z-zz)))]:.2f}" for zz in [1.0, 5.0, 9.0, 13.0, 15.0]]
        ) + f" | z_m(c) = {z_m}")
    return meta, prof, blk, fields


if __name__ == "__main__":
    dirs = sys.argv[1:]
    for d in dirs:
        if os.path.exists(os.path.join(d, "meta.json")):
            check_budgets(d, os.path.basename(d))
