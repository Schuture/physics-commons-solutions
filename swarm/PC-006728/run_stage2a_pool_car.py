#!/usr/bin/env python3
"""Reproduce results/stage2a_pool_car.json: full 5,565-node Leroux-CAR Delaunay
check on pooled 1996-2012 Brazil AIDS deaths (196,075 deaths, 1,193 zeros)."""
import json
import os
import sys
import time
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT)
import models as M


def main():
    sys.stdout.reconfigure(line_buffering=True)
    t0 = time.time()
    pan = pd.read_csv(os.path.join(ROOT, "data", "brazil_aids_panel.csv"))
    yp = pan["aids_sum_1996_2012"].values.astype(float)
    xp = pan["pop_sum_1996_2012"].values.astype(float) / 17.0
    x0 = float(np.exp(np.mean(np.log(xp))))
    A = M.build_delaunay_adj(pan["lat"].values, pan["lon"].values)
    out = {"x0": x0, "n": len(yp), "zeros": int((yp == 0).sum()), "sum_y": int(yp.sum())}
    for ms in ("power", "quadratic", "rate_logistic"):
        fc = M.fit_leroux_car_nb2_laplace(
            yp, xp, pan["lat"].values, pan["lon"].values, A,
            mean_spec=ms, het=True, x0=x0, max_outer=35, compute_se=False,
        )
        out[ms] = {
            "k": int(fc["k"]), "loglik": float(fc["loglik"]),
            "aic": float(fc["aic"]), "bic": float(fc["bic"]),
            "params": [float(v) for v in fc["params"]],
            "rho": float(fc["rho"]), "tau": float(fc["tau"]), "u_sd": float(fc["u_sd"]),
        }
        print(f"CAR pool96-12 {ms:14s}: ll={fc['loglik']:.2f} rho={fc['rho']:.4f} tau={fc['tau']:.3f}")
    out["lrt_quad"] = 2.0 * (out["quadratic"]["loglik"] - out["power"]["loglik"])
    out["lrt_rl"] = 2.0 * (out["rate_logistic"]["loglik"] - out["power"]["loglik"])
    out["runtime_sec"] = float(time.time() - t0)
    out_path = os.path.join(ROOT, "results", "stage2a_pool_car.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {out_path} in {time.time() - t0:.1f}s (LRT q={out['lrt_quad']:.1f}, rl={out['lrt_rl']:.1f})")


if __name__ == "__main__":
    main()
