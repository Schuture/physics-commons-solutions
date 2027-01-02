#!/usr/bin/env python3
"""
validate_uniform_icw.py — Verify the corrected LH-ICW initial condition in uniform
background fields B0 = +xhat and B0 = -xhat (and verify the cold linear theory
decomposition of the original buggy u = -bxs (k/omega) dB condition at B0 = -xhat).

Usage:
  OMP_NUM_THREADS=2 python3 validate_uniform_icw.py \
      --bin .tmp/hybrid2d --out_dir .tmp/val
"""

import argparse
import json
import os
import subprocess
import numpy as np
import pandas as pd


def fit_two_branch_complex(t, z, om_icw, om_whist, bx0):
    """Fit complex mode z(t) = (1/N) sum (By + i Bz) exp(-i kx x) to the two cold
    Hall-MHD circularly polarized roots for B_y + i B_z = dB exp(i(kx x - omega t)):
      omega^2 + sgn(Bx0)*kx^2*omega - kx^2 = 0
      - For Bx0 = +1: LH-ICW has omega = +om_icw  => exp(-i om_icw t),
                      RH-Whistler has omega = -om_whist => exp(+i om_whist t).
      - For Bx0 = -1: LH-ICW has omega = -om_icw  => exp(+i om_icw t),
                      RH-Whistler has omega = +om_whist => exp(-i om_whist t).
    """
    s = 1.0 if bx0 >= 0 else -1.0
    e_icw = np.exp(-1j * s * om_icw * t)
    e_wh  = np.exp(+1j * s * om_whist * t)
    A = np.column_stack([e_icw, e_wh])
    coeffs, _, _, _ = np.linalg.lstsq(A, z, rcond=None)
    resid = z - A @ coeffs
    return coeffs[0], coeffs[1], float(np.sqrt(np.mean(np.abs(resid) ** 2)))


def measure_signed_omega(t, z):
    """Unwrapped linear regression of phase(z) = -omega * t."""
    ang = np.unwrap(np.angle(z))
    slope, intercept = np.polyfit(t, ang, 1)
    omega_meas = -slope
    amp_mean = float(np.mean(np.abs(z)))
    amp_std = float(np.std(np.abs(z)))
    return float(omega_meas), amp_mean, amp_std


def run_test(bin_path, out_prefix, bx0, kx=0.5, dB=0.02, beta=0.02,
             nx=128, ny=16, ppc=64, dt=0.015, nsteps=2000, nthreads=2):
    lx = 4.0 * np.pi / kx  # exact 2 wavelengths
    ly = 4.0
    cmd = [
        bin_path,
        "--mode", "test_icw",
        "--bx0", f"{bx0:.1f}",
        "--dB", f"{dB}",
        "--kx", f"{kx}", "--ky", "0.0",
        "--nx", str(nx), "--ny", str(ny),
        "--lx", f"{lx:.10f}", "--ly", f"{ly:.10f}",
        "--beta_i", f"{beta}", "--beta_e", f"{beta}",
        "--ppc", str(ppc), "--dt", f"{dt}", "--subcycles", "4",
        "--nsteps", str(nsteps), "--diag", "5",
        "--eta", "0.0", "--eta4", "0.0", "--smooth", "0",
        "--out", out_prefix,
    ]
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(nthreads)
    res = subprocess.run(cmd, env=env, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(res.stderr)
    df = pd.read_csv(out_prefix + "_diag.csv")
    t = df["t"].values
    z = df["mode_re"].values + 1j * df["mode_im"].values

    om_icw = kx * (np.sqrt(1.0 + 0.25 * kx * kx) - 0.5 * kx)
    om_wh  = kx * (np.sqrt(1.0 + 0.25 * kx * kx) + 0.5 * kx)
    om_th = (1.0 if bx0 >= 0 else -1.0) * om_icw

    om_meas, amp_mean, amp_std = measure_signed_omega(t, z)
    c_icw, c_wh, fit_rms = fit_two_branch_complex(t, z, om_icw, om_wh, bx0)
    etot = df["Etot"].values
    dE_rel = float((np.max(etot) - np.min(etot)) / etot[0])

    return {
        "bx0": bx0,
        "kx": kx,
        "dB": dB,
        "beta": beta,
        "omega_icw_theory_signed": float(om_th),
        "omega_whistler_theory_signed": float((-1.0 if bx0 >= 0 else 1.0) * om_wh),
        "omega_measured_signed": om_meas,
        "rel_omega_err": float(abs(om_meas - om_th) / abs(om_th)),
        "mode_amp_mean_over_dB": float(amp_mean / dB),
        "mode_amp_cv": float(amp_std / (amp_mean + 1e-30)),
        "c_icw_abs_over_dB": float(abs(c_icw) / dB),
        "c_whistler_abs_over_dB": float(abs(c_wh) / dB),
        "fit_rms_over_dB": float(fit_rms / dB),
        "divB_max": float(df["divB_max"].max()),
        "rel_dEtot": dE_rel,
    }


def run_warm_amp_test(bin_path, out_prefix, bx0, kx=0.5, dB=0.30, beta=0.3,
                      nx=128, ny=32, ppc=64, dt=0.015, nsteps=1000, nthreads=2):
    """Finite-amplitude uniform-B0 ICW symmetry check (Bx0 = +1 vs -1) at production parameters."""
    lx = 4.0 * np.pi / kx
    ly = 12.0
    cmd = [
        bin_path,
        "--mode", "test_icw",
        "--bx0", f"{bx0:.1f}",
        "--dB", f"{dB}",
        "--kx", f"{kx}", "--ky", "0.0",
        "--nx", str(nx), "--ny", str(ny),
        "--lx", f"{lx:.10f}", "--ly", f"{ly:.10f}",
        "--beta_i", f"{beta}", "--beta_e", f"{beta}",
        "--ppc", str(ppc), "--dt", f"{dt}", "--subcycles", "4",
        "--nsteps", str(nsteps), "--diag", "15",
        "--fpc_t0", "3.0", "--fpc_t1", "15.0",
        "--eta", "1e-4", "--eta4", "5e-4", "--smooth", "1",
        "--out", out_prefix,
    ]
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(nthreads)
    res = subprocess.run(cmd, env=env, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(res.stderr)
    df = pd.read_csv(out_prefix + "_diag.csv")
    t = df["t"].values
    i_late = max(1, int(0.75 * len(df)))
    return {
        "bx0": bx0,
        "dB": dB,
        "beta": beta,
        "dEth_i": float(df["Eth_i"].iloc[-1] - df["Eth_i"].iloc[0]),
        "int_PiD_all": float(np.trapezoid(df["PiD_all"].values, t)),
        "int_ptheta_all": float(np.trapezoid(df["neg_ptheta_all"].values, t)),
        "dln_mu_out": float(np.log(df["mu_out"].iloc[i_late:].mean() / df["mu_out"].iloc[0])),
        "dS_maxw": float(1.5 * np.log(df["Eth_i"].iloc[-1] / df["Eth_i"].iloc[0])),
        "divB_max": float(df["divB_max"].max()),
    }


def main():
    script_dir = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser()
    ap.add_argument("--bin", default=".tmp/hybrid2d")
    ap.add_argument("--out_dir", default=".tmp/val")
    ap.add_argument("--json_out", default=os.path.join(script_dir, "hybrid_results", "uniform_icw_validation.json"))
    ap.add_argument("--nthreads", type=int, default=2)
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)

    kx = 0.5
    om_icw = kx * (np.sqrt(1.0 + 0.25 * kx * kx) - 0.5 * kx)
    om_wh  = kx * (np.sqrt(1.0 + 0.25 * kx * kx) + 0.5 * kx)
    c_wh_buggy_th = 2.0 * om_wh / (om_wh + om_icw)
    c_icw_buggy_th = 1.0 - c_wh_buggy_th

    results = {
        "cold_linear_theory": {
            "kx": kx,
            "omega_icw": float(om_icw),
            "omega_whistler": float(om_wh),
            "buggy_bx_neg1_c_whistler_over_dB": float(c_wh_buggy_th),
            "buggy_bx_neg1_c_icw_over_dB": float(c_icw_buggy_th),
        },
        "uniform_B0_plus_x": run_test(
            args.bin, os.path.join(args.out_dir, "val_icw_bxp1"),
            bx0=+1.0, nthreads=args.nthreads
        ),
        "uniform_B0_minus_x": run_test(
            args.bin, os.path.join(args.out_dir, "val_icw_bxm1"),
            bx0=-1.0, nthreads=args.nthreads
        ),
        "uniform_B0_minus_x_production_like": run_test(
            args.bin, os.path.join(args.out_dir, "val_icw_bxm1_b03"),
            bx0=-1.0, dB=0.02, beta=0.3, nthreads=args.nthreads
        ),
        "warm_finite_amp_B0_plus_x": run_warm_amp_test(
            args.bin, os.path.join(args.out_dir, "nosheet_icw_bxp1"),
            bx0=+1.0, nthreads=args.nthreads
        ),
        "warm_finite_amp_B0_minus_x": run_warm_amp_test(
            args.bin, os.path.join(args.out_dir, "nosheet_icw_bxm1"),
            bx0=-1.0, nthreads=args.nthreads
        ),
    }

    print(json.dumps(results, indent=2))
    if args.json_out:
        os.makedirs(os.path.dirname(os.path.abspath(args.json_out)), exist_ok=True)
        with open(args.json_out, "w") as f:
            json.dump(results, f, indent=2)


if __name__ == "__main__":
    main()
