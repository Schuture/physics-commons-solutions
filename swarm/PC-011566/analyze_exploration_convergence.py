#!/usr/bin/env python3
"""Analyze 4x exploration-time convergence on 20 configs each of IPL12 Tp=0.70 and 0.18.

Computes cumulative single-barrier bistable TLS counts K(t_exp) at 1x, 2x, 3x, 4x
the baseline MD duration (900, 1800, 2700, 3600 steps per replica) strictly inside
[0.05, 0.70)W with exact avoided-crossing Delta_0 >= 1e-4 W, using the ensemble
chi_* and n0_Ji values fixed from the 460-configuration library.
"""
from __future__ import annotations

import argparse
import csv
import io
import json
import os
import zipfile
from pathlib import Path

os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")

import analyze_scaled as sc
import dw_micro_analysis as dw

BASE = Path(__file__).resolve().parent


def analyze_tconv(src: Path | None = None, out_root: Path = BASE):
    data = out_root / "data"
    results = {}
    z = zipfile.ZipFile(data / "scaled_tconv_paths.zip") if src is None else None
    try:
        for lbl in ("ipl12_Tp0.70", "ipl12_Tp0.18"):
            ens = json.loads((data / f"scaled_ens_{lbl}.json").read_text())
            chi_med = ens["chi_c_med"]
            V_box = ens["N"] / ens["rho"]
            if z is not None:
                text = z.read(f"{lbl}/double_wells.csv").decode("ascii")
                n_cfg = 20
            else:
                text = (src / lbl / "double_wells.csv").read_text(encoding="ascii")
                n_cfg = len(list((src / lbl).glob("cfg_*.cbin")))
            cands = sc.read_scaled_paths(lbl, text)
            accepted = [r for r in cands if r["accepted"]]

            lam_out = {}
            for lam in (0.025, 0.040, 0.060):
                W = lam * ((lam * chi_med / 96.0) ** (1.0 / 3.0))
                E_lo, E_hi, dmin = 0.05 * W, 0.70 * W, 1e-4 * W
                exposure = n_cfg * V_box * (E_hi - E_lo)
                n0_ji = ens["lambda_sweep"][f"{lam:.4f}"]["bins"]["W_0.05_0.70"]["dmin_sweep"]["1e-04"]["pred"]["n0_band"]

                hit_steps = []
                for r in accepted:
                    if r["n_min"] > 0 or r["dE"] > E_hi:
                        continue
                    gap, wt = dw.solve_path(r, lam, 500)
                    if E_lo <= gap < E_hi and wt > 0.05:
                        d0, _, _ = sc.exact_delta0_and_wkb(r, lam, size=500)
                        if d0 >= dmin:
                            hit_steps.append(int(r["step"]))

                horizons = {}
                for mult in (1, 2, 3, 4):
                    smax = 900 * mult
                    K = sum(st <= smax for st in hit_steps)
                    K_1b_tot = sum(r["n_min"] == 0 and r["step"] <= smax for r in accepted)
                    n_dir = K / exposure
                    horizons[f"{mult}x"] = dict(
                        steps_per_rep=smax, K_1b=K, n_1b_paths=K_1b_tot,
                        n0_direct_1b=n_dir, ratio_A4=(n_dir / n0_ji if n0_ji > 0 else None),
                    )
                lam_out[f"{lam:.4f}"] = dict(W=W, n0_Ji_A4=n0_ji, hit_steps=sorted(hit_steps), horizons=horizons)
            results[lbl] = dict(n_cfg=n_cfg, n_dw_ok=len(accepted), n_dw_1b=sum(r["n_min"] == 0 for r in accepted),
                                lambda_sweep=lam_out)
    finally:
        if z is not None:
            z.close()

    (data / "scaled_tconv.json").write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    for lbl, obj in results.items():
        print(f"\n=== {lbl} (n_cfg={obj['n_cfg']}, ok={obj['n_dw_ok']}, 1b={obj['n_dw_1b']}) ===")
        for lam_s, lo in obj["lambda_sweep"].items():
            hs = " | ".join(f"{k}: K={v['K_1b']}(1b={v['n_1b_paths']}) R={v['ratio_A4']:.2f}"
                            for k, v in lo["horizons"].items())
            print(f"  L={lam_s}: {hs} | steps={lo['hit_steps']}")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("src", type=Path, nargs="?", default=None)
    p.add_argument("--out", type=Path, default=BASE)
    args = p.parse_args()
    analyze_tconv(args.src, args.out)
