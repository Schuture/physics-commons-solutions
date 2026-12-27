#!/usr/bin/env python3
"""Reproducible diagnostic script for DESI DR2 Eq. (15) (b=0.5) & power-law (b=0) thawing p<=30 / p<=100 MAPs."""
import json
import os
import sys
import numpy as np
from scipy.optimize import minimize

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)
import cosmology as co
import likelihood as lk

DATA_DIR = os.path.join(SCRIPT_DIR, "data")
OUT_DIR = os.path.join(SCRIPT_DIR, "results")


def run_opt(lik, b_val, p_max, lcdm_map, pL, chi2_l):
    lik.set_model({"type": "Thawing", "b": b_val})

    def obj(x):
        if not (0.015 <= x[0] <= 0.03 and 0.1 <= x[1] <= 0.2 and 0.4 <= x[2] <= 1.0
                and -1.0 <= x[3] <= 1.0 and 0.0 <= x[4] <= p_max):
            return 1e30
        return float(lik.chi2_batch(x[None, :])[0])

    wb0, wbc0, h0 = lcdm_map[:3]
    starts = [
        [wb0, wbc0, h0, -0.7, 5.0],
        [wb0, wbc0, h0, -0.3, 15.0],
        [wb0, wbc0, h0, 0.2, min(30.0, p_max)],
        [wb0, wbc0, h0, 0.8, min(30.0, p_max)],
    ]
    if p_max > 35.0:
        starts.extend([
            [wb0, wbc0, h0, 0.2, 50.0],
            [wb0, wbc0, h0, 0.8, 90.0],
        ])
    best = None
    for x0 in starts:
        rm = minimize(obj, x0, method="Nelder-Mead", options={"maxiter": 4000, "xatol": 1e-7, "fatol": 1e-7})
        if best is None or rm.fun < best.fun:
            best = rm
    _, pts = lik.chi2_batch(np.array([best.x]), return_parts=True)
    a_chk = 1.0 / (1.0 + np.array([0.05, 0.1, 0.2]))
    _, lnf_chk = co.de_w_and_lnf({"type": "Thawing", "b": b_val}, a_chk, np.array([best.x[3:]]))
    return dict(
        chi2=float(best.fun), dchi2=float(best.fun - chi2_l),
        w0=float(best.x[3]), p=float(best.x[4]),
        dBAO=float(pts["chi2_bao"][0] - pL["chi2_bao"][0]),
        dCMB=float(pts["chi2_cmb"][0] - pL["chi2_cmb"][0]),
        dSN=float(pts["chi2_sn"][0] - pL["chi2_sn"][0]),
        f_de_005_01_02=np.exp(lnf_chk[0]).tolist(),
    )


def main():
    b2 = json.load(open(os.path.join(OUT_DIR, "block2_parametric.json")))
    b5_path = os.path.join(OUT_DIR, "block5_robustness.json")
    b5 = json.load(open(b5_path))

    for tag, b_val in [("eq15", 0.5), ("pow", 0.0)]:
        d30, d100 = {}, {}
        for sn in ["none", "pantheonplus", "union3", "desy5", "dovekie"]:
            lik = lk.JointLikelihood(DATA_DIR, sn_name=sn, cmb_mode="desi25")
            lik.set_model({"type": "LCDM"})
            lcdm_map = b2[sn]["LCDM"]["x_map"]
            _, pL = lik.chi2_batch(np.array([lcdm_map]), return_parts=True)
            chi2_l = b2[sn]["LCDM"]["chi2_map"]
            d30[sn] = run_opt(lik, b_val, 30.0, lcdm_map, pL, chi2_l)
            d100[sn] = run_opt(lik, b_val, 100.0, lcdm_map, pL, chi2_l)
            print(
                f"[Thaw {tag:4s} p<=30 ] {sn:12s}: dchi2={d30[sn]['dchi2']:+6.2f} "
                f"(BAO={d30[sn]['dBAO']:+5.2f} CMB={d30[sn]['dCMB']:+5.2f} SN={d30[sn]['dSN']:+6.2f}) "
                f"w0={d30[sn]['w0']:+.3f} p={d30[sn]['p']:.2f}"
            )
            print(
                f"[Thaw {tag:4s} p<=100] {sn:12s}: dchi2={d100[sn]['dchi2']:+6.2f} "
                f"w0={d100[sn]['w0']:+.3f} p={d100[sn]['p']:.1f}"
            )
        b5[f"thawing_{tag}_p30_decomp"] = d30
        b5[f"thawing_{tag}_p100_decomp"] = d100
    b5["thawing_p100_diag"] = {sn: b5["thawing_eq15_p100_decomp"][sn] for sn in ["pantheonplus", "union3", "desy5", "dovekie"]}
    with open(b5_path, "w") as f:
        json.dump(b5, f, indent=2)
    print("Updated", b5_path)


if __name__ == "__main__":
    main()
