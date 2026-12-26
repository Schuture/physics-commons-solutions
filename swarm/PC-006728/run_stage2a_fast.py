#!/usr/bin/env python3
"""Stage 2A (fast ~3 min): Brazil AIDS 1996-2012 panel + pooled 2006-2010 & 1996-2012.
Fits NB2-het (power, quad, pw, rate_logistic), ZINB2-het check on key years,
UF-FE (power, rate_logistic), and lrGP100 (power, quad, pw-rescanned, rate_logistic).
"""
import json
import os
import sys
import time
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT)
import models as M

RES_DIR = os.path.join(ROOT, "results")
os.makedirs(RES_DIR, exist_ok=True)


def sfit(f, extra=None):
    d = {
        "mean_spec": f["mean_spec"], "family": f["family"],
        "n": int(f["n"]), "k": int(f["k"]), "x0": float(f["x0"]),
        "params": [float(v) for v in f["params"]],
        "se": [None if not np.isfinite(v) else float(v) for v in f["se"]],
        "loglik": float(f["loglik"]), "aic": float(f["aic"]), "bic": float(f["bic"]),
        "success": bool(f["success"]), "max_grad": float(f["max_grad"]),
    }
    for key in ("rho", "tau", "sigma_sp", "u_sd"):
        if key in f and f[key] is not None:
            d[key] = float(f[key])
    if extra:
        d.update(extra)
    return d


def fit_one(name, y, x, Z_sp, uf, do_zinb=False, rescan_pw=False):
    x0 = float(np.exp(np.mean(np.log(x))))
    r = {"name": name, "n": int(len(y)), "zeros": int((y == 0).sum()),
         "zero_frac": float((y == 0).mean()), "sum_y": int(y.sum()), "x0": x0}
    fits = {}
    for ms in ("power", "quadratic", "piecewise", "rate_logistic"):
        f = M.fit_count_model(y, x, ms, "nb2_het", x0=x0, n_starts=4, profile_zc_grid=19)
        fits[ms] = f
        r[f"nb2_het_{ms}"] = sfit(f)
    if do_zinb:
        fz = M.fit_count_model(y, x, "rate_logistic", "zinb2_het", x0=x0, zi_deg=1, n_starts=4)
        r["zinb2_het_rate_logistic"] = sfit(fz)
    for ms in ("power", "quadratic", "rate_logistic"):
        fg = M.fit_lowrank_gp_nb2(y, x, Z_sp, mean_spec=ms, het=True, x0=x0)
        r[f"gp_{ms}"] = sfit(fg)
    # Piecewise GP100 (optional 7-pt rescan for pooled series)
    if rescan_pw:
        best_fp, best_xc = None, None
        for xc_c in np.geomspace(35000, 280000, 7):
            fp = M.fit_lowrank_gp_nb2(y, x, Z_sp, mean_spec="piecewise", het=True, x0=x0, zc_fixed=float(np.log(xc_c / x0)))
            if best_fp is None or fp["loglik"] > best_fp["loglik"]:
                best_fp, best_xc = fp, float(xc_c)
        r["gp_piecewise"] = sfit(best_fp, {"xc_best": best_xc})
    else:
        zc_pw = float(fits["piecewise"]["params"][3])
        fp = M.fit_lowrank_gp_nb2(y, x, Z_sp, mean_spec="piecewise", het=True, x0=x0, zc_fixed=zc_pw)
        r["gp_piecewise"] = sfit(fp)

    xg = np.geomspace(1000.0, 1e7, 31)
    br, _ = M.local_slope_curve(fits["rate_logistic"], xg)
    rl_p = fits["rate_logistic"]["params"]
    gp_rl_p = r["gp_rate_logistic"]["params"]
    r["summary_curve"] = {
        "x_grid": [float(v) for v in xg],
        "beta_ratelog": [float(v) for v in br],
        "rl_xc": float(x0 * np.exp(rl_p[2])),
        "rl_w": float(np.exp(rl_p[3])),
        "rl_r0_100k": float(1e5 * np.exp(rl_p[0]) / x0),
        "rl_r1_100k": float(1e5 * np.exp(rl_p[1]) / x0),
        "gp_rl_xc": float(x0 * np.exp(gp_rl_p[2])),
        "gp_rl_r0_100k": float(1e5 * np.exp(gp_rl_p[0]) / x0),
        "gp_rl_r1_100k": float(1e5 * np.exp(gp_rl_p[1]) / x0),
        "quad_b2": float(fits["quadratic"]["params"][2]),
        "gp_quad_b2": float(r["gp_quadratic"]["params"][2]),
        "lrt_quad_nb2het": float(2 * (fits["quadratic"]["loglik"] - fits["power"]["loglik"])),
        "lrt_pw_nb2het": float(2 * (fits["piecewise"]["loglik"] - fits["power"]["loglik"])),
        "lrt_rl_nb2het": float(2 * (fits["rate_logistic"]["loglik"] - fits["power"]["loglik"])),
        "lrt_quad_gp": float(2 * (r["gp_quadratic"]["loglik"] - r["gp_power"]["loglik"])),
        "lrt_pw_gp": float(2 * (r["gp_piecewise"]["loglik"] - r["gp_power"]["loglik"])),
        "lrt_rl_gp": float(2 * (r["gp_rate_logistic"]["loglik"] - r["gp_power"]["loglik"])),
    }
    print(f"  [{name:14s}] n={len(y):4d} z%={100*r['zero_frac']:4.1f} | "
          f"NB2h LRT(q/pw/rl)={r['summary_curve']['lrt_quad_nb2het']:5.1f}/{r['summary_curve']['lrt_pw_nb2het']:5.1f}/{r['summary_curve']['lrt_rl_nb2het']:5.1f} | "
          f"GP100 LRT(q/pw/rl)={r['summary_curve']['lrt_quad_gp']:5.1f}/{r['summary_curve']['lrt_pw_gp']:5.1f}/{r['summary_curve']['lrt_rl_gp']:5.1f} | "
          f"xc_rl={r['summary_curve']['rl_xc']:.0f} gp_xc={r['summary_curve']['gp_rl_xc']:.0f} "
          f"gp_b2={r['summary_curve']['gp_quad_b2']:+.3f}", flush=True)
    return r


def main():
    sys.stdout.reconfigure(line_buffering=True)
    t0 = time.time()
    pan = pd.read_csv(os.path.join(ROOT, "data", "brazil_aids_panel.csv"))
    lat, lon, uf = pan["lat"].values, pan["lon"].values, pan["uf"].values
    Z100, _, ell = M.build_lowrank_matern32_basis(lat, lon, M=100, seed=0)

    panel = {}
    for yr in ("1996", "2000", "2005", "2008", "2009", "2010", "2011", "2012"):
        mk = pan[f"pop_{yr}"].values > 0
        panel[yr] = fit_one(f"br_aids_{yr}", pan[f"aids_{yr}"].values[mk].astype(float),
                            pan[f"pop_{yr}"].values[mk].astype(float),
                            Z100[mk] if not mk.all() else Z100, uf[mk],
                            do_zinb=(yr in ("1996", "2005", "2012")), rescan_pw=False)
    panel["pool_2006_2010"] = fit_one(
        "br_aids_06_10", pan["aids_sum_2006_2010"].values.astype(float),
        pan["pop_sum_2006_2010"].values.astype(float) / 5.0, Z100, uf, do_zinb=True, rescan_pw=True)
    panel["pool_1996_2012"] = fit_one(
        "br_aids_96_12", pan["aids_sum_1996_2012"].values.astype(float),
        pan["pop_sum_1996_2012"].values.astype(float) / 17.0, Z100, uf, do_zinb=True, rescan_pw=True)

    out = {"gp_M": 100, "length_km": float(ell), "brazil_aids_panel": panel, "runtime_sec": float(time.time() - t0)}
    out_path = os.path.join(RES_DIR, "stage2a_aids_panel.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {out_path} in {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
