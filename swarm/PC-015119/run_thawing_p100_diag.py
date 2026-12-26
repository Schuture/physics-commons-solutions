#!/usr/bin/env python3
"""Reproducible diagnostic script for Thawing_alg p <= 100 (and p <= 30) multi-start MAP decomposition."""
import json
import os
import sys
import numpy as np
from scipy.optimize import minimize

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)
import likelihood as lk

DATA_DIR = os.path.join(SCRIPT_DIR, "data")
OUT_DIR = os.path.join(SCRIPT_DIR, "results")


def main():
    b2 = json.load(open(os.path.join(OUT_DIR, "block2_parametric.json")))
    b5_path = os.path.join(OUT_DIR, "block5_robustness.json")
    b5 = json.load(open(b5_path))

    thaw100 = {}
    for sn in ["pantheonplus", "union3", "desy5", "dovekie"]:
        lik = lk.JointLikelihood(DATA_DIR, sn_name=sn, cmb_mode="desi25")
        lik.set_model({"type": "LCDM"})
        _, pL = lik.chi2_batch(np.array([b2[sn]["LCDM"]["x_map"]]), return_parts=True)
        chi2_l = b2[sn]["LCDM"]["chi2_map"]
        lik.set_model({"type": "Thawing"})

        def obj(x):
            if not (0.015 < x[0] < 0.03 and 0.1 < x[1] < 0.2 and 0.4 < x[2] < 1.0 and -1.0 <= x[3] <= 1.0 and 0.0 <= x[4] <= 100.0):
                return 1e30
            return float(lik.chi2_batch(x[None, :])[0])

        best = None
        for x0 in [
            [0.02223, 0.14208, 0.675, 0.2, 60.0],
            [0.02223, 0.14208, 0.675, -0.3, 20.0],
            [0.02223, 0.14208, 0.675, 0.8, 95.0],
        ]:
            rm = minimize(obj, x0, method="Nelder-Mead", options={"maxiter": 3500})
            if best is None or rm.fun < best.fun:
                best = rm
        _, pts = lik.chi2_batch(np.array([best.x]), return_parts=True)
        thaw100[sn] = dict(
            chi2=float(best.fun), dchi2=float(best.fun - chi2_l),
            w0=float(best.x[3]), p=float(best.x[4]),
            dBAO=float(pts["chi2_bao"][0] - pL["chi2_bao"][0]),
            dCMB=float(pts["chi2_cmb"][0] - pL["chi2_cmb"][0]),
            dSN=float(pts["chi2_sn"][0] - pL["chi2_sn"][0]),
        )
        print(f"[Thaw p<=100] {sn:12s}: dchi2={thaw100[sn]['dchi2']:+6.2f} "
              f"(BAO={thaw100[sn]['dBAO']:+5.2f} CMB={thaw100[sn]['dCMB']:+5.2f} SN={thaw100[sn]['dSN']:+6.2f}) "
              f"w0={best.x[3]:+.3f} p={best.x[4]:.1f}")

    b5["thawing_p100_diag"] = thaw100
    with open(b5_path, "w") as f:
        json.dump(b5, f, indent=2)
    print("Updated", b5_path)


if __name__ == "__main__":
    main()
