#!/usr/bin/env python3
"""
PC-002792 Residual-Excess Diagnostics:
1. Fine-threshold scan (nu in [-2.70, -2.30], step 0.05; N_sim=5,000) on
   N_side=32 deg_then_smooth full-sky and Southern local (S_loc) loops to
   quantify threshold-boundary structure of the N_side=32 loop excess and
   the PR3 NILC vs SMICA/Commander/SEVEM Southern excess.
2. Direct paired injection of +/-(SMICA - SMICA-noSZ) into N=200 beam-consistent
   Northern C_l^N Gaussian skies at N_side=128 to test whether the +18
   North-only component offset between SMICA (340) and SMICA-noSZ (322) is
   an unbiased scatter effect or requires spatial correlation / foreground modeling.

Usage:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 \
  PYTHONUSERBASE=$PWD/.local python3 run_residual_diagnostics.py
"""
import json
import os
import sys
import time

os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "2")
local_sp = os.path.abspath("./.local/lib/python3.10/site-packages")
if os.path.isdir(local_sp) and local_sp not in sys.path:
    sys.path.insert(0, local_sp)

import numpy as np
import healpy as hp
from scipy.stats import kurtosis, skew

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)
import run_analysis as ra

DATA_DIR = os.path.join(SCRIPT_DIR, "data")
OUT_JSON = os.path.join(SCRIPT_DIR, "residual_diagnostics.json")


def main():
    t0 = time.time()
    bundle = np.load(os.path.join(DATA_DIR, "planck_multiscale_bundle.npz"))
    th = np.loadtxt(os.path.join(DATA_DIR, "planck_theory_cl.txt"))
    LMAX = 384
    Cl_th = np.zeros(LMAX + 1)
    el_t = th[:LMAX - 1, 0].astype(int)
    Cl_th[el_t] = th[:LMAX - 1, 1] * (2.0 * np.pi) / (el_t * (el_t + 1))

    # 1. Fine-threshold scan at N_side=32 (full sky & Southern S_loc, N_sim=5,000)
    tris32, edges32, dedges32 = ra.build_triangulation_with_dual(32)
    mk_df32 = bundle["mask_common_degfirst_sm320_ns32"] < 0.9
    mk_sm32 = bundle["mask_common_sm320_ns32"] < 0.9
    theta32, _ = hp.pix2ang(32, np.arange(hp.nside2npix(32)))
    is_north32 = theta32 < (0.5 * np.pi)
    mk_S_df32 = mk_df32 | is_north32
    mk_S_sm32 = mk_sm32 | is_north32
    unm_df32 = ~mk_df32
    unm_S_df32 = ~mk_S_df32
    unm_S_sm32 = ~mk_S_sm32

    NUS_FINE = np.round(np.arange(-2.70, -2.29, 0.05), 2)
    lmax32 = 192
    Cl_sm32 = Cl_th[:lmax32 + 1] * (hp.gauss_beam(np.radians(320.0 / 60.0), lmax=lmax32) ** 2)

    N_FINE = 5_000
    np.random.seed(20265032)
    sim_full_df = np.empty((N_FINE, len(NUS_FINE)), dtype=np.int32)
    sim_S_df = np.empty((N_FINE, len(NUS_FINE)), dtype=np.int32)
    sim_S_sm = np.empty((N_FINE, len(NUS_FINE)), dtype=np.int32)

    for k in range(N_FINE):
        ms = hp.synfast(Cl_sm32, 32, lmax=lmax32, pixwin=False, new=True)
        zf = (ms - ms[unm_df32].mean()) / ms[unm_df32].std()
        _, a1, _, _, _ = ra.fast_relative_betti_s2(zf, mk_df32, tris32, edges32, dedges32, NUS_FINE)
        sim_full_df[k] = a1
        zSd = (ms - ms[unm_S_df32].mean()) / ms[unm_S_df32].std()
        _, a1, _, _, _ = ra.fast_relative_betti_s2(zSd, mk_S_df32, tris32, edges32, dedges32, NUS_FINE)
        sim_S_df[k] = a1
        zSs = (ms - ms[unm_S_sm32].mean()) / ms[unm_S_sm32].std()
        _, a1, _, _, _ = ra.fast_relative_betti_s2(zSs, mk_S_sm32, tris32, edges32, dedges32, NUS_FINE)
        sim_S_sm[k] = a1

    def eval_fine(sim_mat, mask_bool, map_names):
        unm = ~mask_bool
        out = {
            "nus": NUS_FINE.tolist(),
            "sim_mean": sim_mat.mean(axis=0).tolist(),
            "sim_std": sim_mat.std(axis=0).tolist(),
            "maps": {},
        }
        for mn in map_names:
            m = bundle[f"{mn}_sm320_ns32"].astype(np.float64)
            z = (m - m[unm].mean()) / m[unm].std()
            _, b1, _, b1i, _ = ra.fast_relative_betti_s2(z, mask_bool, tris32, edges32, dedges32, NUS_FINE)
            rows = []
            for j, nu in enumerate(NUS_FINE):
                rows.append({
                    "nu": float(nu),
                    "b1": int(b1[j]),
                    "b1_int": int(b1i[j]),
                    "z": float((b1[j] - sim_mat[:, j].mean()) / max(float(sim_mat[:, j].std()), 1e-9)),
                    "p_upper": float(np.mean(sim_mat[:, j] >= b1[j])),
                })
            out["maps"][mn] = rows
        return out

    maps_scan = ["pr3_smica", "pr3_smica_nosz", "pr3_commander", "pr3_nilc", "pr3_sevem", "pr4_sevem"]
    fine_full_df = eval_fine(sim_full_df, mk_df32, maps_scan)
    fine_S_df = eval_fine(sim_S_df, mk_S_df32, maps_scan)
    fine_S_sm = eval_fine(sim_S_sm, mk_S_sm32, maps_scan)

    # 2. Direct paired injection of +/-(SMICA - SMICA-noSZ) into N=200 Northern C_l^N skies at N_side=128
    tris128, edges128, dedges128 = ra.build_triangulation_with_dual(128)
    mk128 = bundle["mask_common_sm80_ns128"] < 0.9
    theta128, _ = hp.pix2ang(128, np.arange(hp.nside2npix(128)))
    is_north128 = theta128 < (0.5 * np.pi)
    mk_N128 = mk128 | (~is_north128)
    unm_N128 = ~mk_N128
    mk_S128 = mk128 | is_north128
    unm_S128 = ~mk_S128

    m_sm = bundle["pr3_smica_sm80_ns128"].astype(np.float64)
    m_nsz = bundle["pr3_smica_nosz_sm80_ns128"].astype(np.float64)
    diff_sz = m_sm - m_nsz

    bl80 = hp.gauss_beam(np.radians(80.0 / 60.0), lmax=LMAX)
    bl5 = hp.gauss_beam(np.radians(5.0 / 60.0), lmax=LMAX)
    Cl_N_2b = Cl_th * (bl80 ** 2) * (bl5 ** 2)
    Cl_N_2b[2:31] *= 0.5777545270945912

    N_INJ = 200
    np.random.seed(20265128)
    db_plus = np.empty(N_INJ, dtype=np.int32)
    db_minus = np.empty(N_INJ, dtype=np.int32)
    nu_arr = np.array([0.5])
    for k in range(N_INJ):
        ms = hp.synfast(Cl_N_2b, 128, lmax=LMAX, pixwin=False, new=True)
        z0 = (ms - ms[unm_N128].mean()) / ms[unm_N128].std()
        b0_0, _, _, _, _ = ra.fast_relative_betti_s2(z0, mk_N128, tris128, edges128, dedges128, nu_arr)
        mp = ms + diff_sz
        zp = (mp - mp[unm_N128].mean()) / mp[unm_N128].std()
        b0_p, _, _, _, _ = ra.fast_relative_betti_s2(zp, mk_N128, tris128, edges128, dedges128, nu_arr)
        mm = ms - diff_sz
        zm = (mm - mm[unm_N128].mean()) / mm[unm_N128].std()
        b0_m, _, _, _, _ = ra.fast_relative_betti_s2(zm, mk_N128, tris128, edges128, dedges128, nu_arr)
        db_plus[k] = b0_p[0] - b0_0[0]
        db_minus[k] = b0_m[0] - b0_0[0]

    comb = np.concatenate([db_plus, db_minus])
    smica_nosz_diag = {
        "N_sim_pairs": N_INJ,
        "diff_stats_North": {
            "mean_uK": float(diff_sz[unm_N128].mean()),
            "std_uK": float(diff_sz[unm_N128].std()),
            "skew": float(skew(diff_sz[unm_N128])),
            "kurtosis": float(kurtosis(diff_sz[unm_N128])),
            "min_uK": float(diff_sz[unm_N128].min()),
            "max_uK": float(diff_sz[unm_N128].max()),
        },
        "diff_stats_South": {
            "mean_uK": float(diff_sz[unm_S128].mean()),
            "std_uK": float(diff_sz[unm_S128].std()),
            "skew": float(skew(diff_sz[unm_S128])),
            "kurtosis": float(kurtosis(diff_sz[unm_S128])),
            "min_uK": float(diff_sz[unm_S128].min()),
            "max_uK": float(diff_sz[unm_S128].max()),
        },
        "plus_diff_injection": {
            "mean_db0_p0p5": float(db_plus.mean()),
            "std_db0_p0p5": float(db_plus.std()),
            "frac_ge_18": float(np.mean(db_plus >= 18)),
            "max_db0": int(db_plus.max()),
            "min_db0": int(db_plus.min()),
        },
        "minus_diff_injection": {
            "mean_db0_p0p5": float(db_minus.mean()),
            "std_db0_p0p5": float(db_minus.std()),
            "frac_ge_18": float(np.mean(db_minus >= 18)),
            "max_db0": int(db_minus.max()),
            "min_db0": int(db_minus.min()),
        },
        "combined_pm": {
            "mean_abs_db0": float(np.mean(np.abs(comb))),
            "std_db0": float(comb.std()),
            "z_equiv_of_plus18": float(18.0 / comb.std()),
            "frac_ge_18": float(np.mean(comb >= 18)),
        },
    }

    out = {
        "ns32_fine_threshold_full_degfirst": fine_full_df,
        "ns32_fine_threshold_S_loc_degfirst": fine_S_df,
        "ns32_fine_threshold_S_loc_smoothfirst": fine_S_sm,
        "ns128_north_smica_minus_nosz_injection": smica_nosz_diag,
        "runtime_seconds": float(time.time() - t0),
    }
    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)
    print(f"DONE in {out['runtime_seconds']:.1f}s -> {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()
