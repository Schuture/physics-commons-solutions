#!/usr/bin/env python3
"""Stage 1c (parallel core): Polish lrGP400 cubic (warm-started), lrGP100 piecewise
profile CI, and CAR-delaunay cross-checks on br_ext_2010 and us_covid_2020_05_01."""
import json
import os
import sys
import time
import numpy as np
import pandas as pd
from scipy.optimize import minimize

ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT)
import models as M

RES_DIR = os.path.join(ROOT, "results")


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


def fit_gp_with_init(y, x, Z_sp, mean_spec, init_p, x0):
    n, M_k = Z_sp.shape
    z = np.log(x / x0); ln_x0 = np.log(x0)
    km = M.mean_nparams(mean_spec)
    w_state = {"w": np.zeros(M_k)}

    def lap_eval(p, ret=False):
        pm = p[:km]; g0, g1, log_sig = p[km], p[km + 1], p[km + 2]
        sig = float(np.exp(np.clip(log_sig, -6.0, 3.0))); tau = 1.0 / (sig * sig)
        eta0 = np.clip(M.eval_log_mean(pm, z, ln_x0, mean_spec), -25.0, 20.0)
        la = np.clip(g0 + g1 * z, -14.0, 8.0); r = np.exp(-la)
        wv = w_state["w"].copy()
        for _ in range(25):
            e = np.clip(eta0 + Z_sp @ wv, -25.0, 22.0); mu = np.exp(e); rpm = r + mu
            g = Z_sp.T @ (r * (y - mu) / rpm) - tau * wv
            if np.max(np.abs(g)) < 1e-9:
                break
            wt = np.maximum(r * mu * (r + y) / (rpm * rpm), 1e-12)
            H = (Z_sp.T * wt) @ Z_sp + tau * np.eye(M_k)
            step = np.linalg.solve(H, g)
            f0 = float(np.sum(M.logpmf_nb_logr(y, e, -la))) - 0.5 * tau * float(wv @ wv)
            als = 1.0
            while als > 1e-4:
                wn = wv + als * step; en = np.clip(eta0 + Z_sp @ wn, -25.0, 22.0)
                if float(np.sum(M.logpmf_nb_logr(y, en, -la))) - 0.5 * tau * float(wn @ wn) >= f0 - 1e-10:
                    wv = wn; break
                als *= 0.5
            else:
                break
        e = np.clip(eta0 + Z_sp @ wv, -25.0, 22.0); mu = np.exp(e); rpm = r + mu
        wt = np.maximum(r * mu * (r + y) / (rpm * rpm), 1e-12)
        H = (Z_sp.T * wt) @ Z_sp + tau * np.eye(M_k)
        LH = np.linalg.cholesky(H); ldH = 2.0 * float(np.sum(np.log(np.diag(LH))))
        ll = float(np.sum(M.logpmf_nb_logr(y, e, -la))) - 0.5 * tau * float(wv @ wv) + 0.5 * M_k * np.log(tau) - 0.5 * ldH
        w_state["w"] = wv
        return (ll, wv, sig) if ret else (-ll if np.isfinite(ll) else 1e30)

    bnds = [(-25, 25)] * km + [(-12, 6), (-4, 4), (-5, 2.5)]
    res = minimize(lap_eval, init_p, method="L-BFGS-B", bounds=bnds, options={"ftol": 1e-10, "gtol": 1e-5, "eps": 1e-4, "maxiter": 200})
    ll, wv, sig = lap_eval(res.x, ret=True)
    return {"mean_spec": mean_spec, "family": f"nb2_het_lrGP_M{M_k}", "n": n, "k": len(res.x),
            "x0": x0, "params": [float(v) for v in res.x], "loglik": float(ll),
            "aic": float(2 * len(res.x) - 2 * ll), "bic": float(len(res.x) * np.log(n) - 2 * ll),
            "sigma_sp": float(sig), "success": bool(res.success)}


def main():
    sys.stdout.reconfigure(line_buffering=True)
    t0 = time.time()
    out = {}
    with open(os.path.join(RES_DIR, "stage1_brazil_aids_2010.json")) as f:
        s1 = json.load(f)

    br = pd.read_csv(os.path.join(ROOT, "data", "brazil_2010.csv"))
    y, x = br["aids"].values.astype(float), br["pop"].values.astype(float)
    lat, lon = br["lat"].values, br["lon"].values
    x0 = float(s1["x0"])

    # 1. Warm-start lrGP400 cubic from lrGP400 quadratic!
    print("=== 1c.1 Warm-started lrGP400 cubic ===", flush=True)
    Z400, _, _ = M.build_lowrank_matern32_basis(lat, lon, M=400, seed=0)
    qp = s1["lowrank_gp"]["M400_quadratic"]["params"]
    init_c = np.array([qp[0], qp[1], qp[2], 0.0, qp[3], qp[4], qp[5]])
    fc4 = fit_gp_with_init(y, x, Z400, "cubic", init_c, x0)
    out["lrGP400_cubic_polished"] = fc4
    print(f"  lrGP400 cubic polished: ll={fc4['loglik']:.2f} (vs quad={s1['lowrank_gp']['M400_quadratic']['loglik']:.2f}), p={np.round(fc4['params'][:4],4)}", flush=True)

    # 2. Spatial lrGP100 piecewise profile scan over xc in [15k..500k]
    print("=== 1c.2 Spatial lrGP100 piecewise profile scan ===", flush=True)
    Z100, _, _ = M.build_lowrank_matern32_basis(lat, lon, M=100, seed=0)
    xcs = np.geomspace(15000, 600000, 15)
    prof_ll = []
    for xc in xcs:
        fp = M.fit_lowrank_gp_nb2(y, x, Z100, mean_spec="piecewise", het=True, x0=x0, zc_fixed=float(np.log(xc / x0)))
        prof_ll.append(float(fp["loglik"]))
    bi = int(np.argmax(prof_ll))
    out["lrGP100_piecewise_profile"] = {
        "xc": [float(v) for v in xcs], "loglik": prof_ll,
        "xc_best": float(xcs[bi]), "ll_max": float(prof_ll[bi]),
    }
    print(f"  lrGP100 pw profile peak: xc={xcs[bi]:.0f}, ll={prof_ll[bi]:.2f}", flush=True)

    # 3. Spatial lrGP400 piecewise at lrGP100 optimal xc
    xc_best = float(xcs[bi])
    fp4 = M.fit_lowrank_gp_nb2(y, x, Z400, mean_spec="piecewise", het=True, x0=x0, zc_fixed=float(np.log(xc_best / x0)))
    out["lrGP400_piecewise_at_gp_xc"] = sfit(fp4, {"xc": xc_best})
    print(f"  lrGP400 pw @ xc={xc_best:.0f}: ll={fp4['loglik']:.2f}, p={np.round(fp4['params'][:3],4)}", flush=True)

    # 4. Also check full Brazil AIDS 2010 spatial lrGP100 on all 3 ablation subsets? No, do N=4372 vs N=5565!
    print("=== 1c.3 Spatial lrGP100 Ablation (N=4372 vs N=5565) ===", flush=True)
    mk4372 = br["in_aids_dat"].values == 1
    Z4372, _, _ = M.build_lowrank_matern32_basis(lat[mk4372], lon[mk4372], M=100, seed=0)
    x0_43 = float(np.exp(np.mean(np.log(x[mk4372]))))
    f43_p = M.fit_lowrank_gp_nb2(y[mk4372], x[mk4372], Z4372, mean_spec="power", het=True, x0=x0_43)
    f43_q = M.fit_lowrank_gp_nb2(y[mk4372], x[mk4372], Z4372, mean_spec="quadratic", het=True, x0=x0_43)
    f43_r = M.fit_lowrank_gp_nb2(y[mk4372], x[mk4372], Z4372, mean_spec="rate_logistic", het=True, x0=x0_43)
    out["lrGP100_ablation_4372"] = {
        "power": sfit(f43_p), "quadratic": sfit(f43_q), "rate_logistic": sfit(f43_r),
        "lrt_quad": float(2 * (f43_q["loglik"] - f43_p["loglik"])),
        "lrt_rl": float(2 * (f43_r["loglik"] - f43_p["loglik"])),
    }
    print(f"  lrGP100 N=4372: b_pow={f43_p['params'][1]:.3f}, b2={f43_q['params'][2]:+.4f} (LRT={2*(f43_q['loglik']-f43_p['loglik']):.2f}), RL_LRT={2*(f43_r['loglik']-f43_p['loglik']):.2f}", flush=True)

    # 5. Also check CAR-delaunay power vs rate_logistic on br_ext_2010 and us_covid_2020_05_01/12_31?
    # Just one quick external-data CAR check: br_ext_2010 (5565) and us_covid_2020_12_31 (3112)!
    print("=== 1c.4 CAR-delaunay check on BR Ext 2010 & US COVID Dec 2020 ===", flush=True)
    A_br = M.build_delaunay_adj(lat, lon)
    ye = br["ext"].values.astype(float)
    fep = M.fit_leroux_car_nb2_laplace(ye, x, lat, lon, A_br, mean_spec="power", het=True, x0=x0, max_outer=30, compute_se=False)
    feq = M.fit_leroux_car_nb2_laplace(ye, x, lat, lon, A_br, mean_spec="quadratic", het=True, x0=x0, max_outer=30, compute_se=False)
    out["car_br_ext_2010"] = {"power": sfit(fep), "quadratic": sfit(feq), "lrt_quad": float(2 * (feq["loglik"] - fep["loglik"]))}
    print(f"  CAR BR Ext 2010: pow={fep['loglik']:.2f} (b={fep['params'][1]:.3f}), quad={feq['loglik']:.2f} (b2={feq['params'][2]:+.4f}, LRT={2*(feq['loglik']-fep['loglik']):.2f})", flush=True)

    us = pd.read_csv(os.path.join(ROOT, "data", "us_covid_counties.csv"))
    us = us[us["contig"] == 1].reset_index(drop=True)
    A_us = M.build_delaunay_adj(us["lat"].values, us["lon"].values)
    xu = us["pop"].values.astype(float); x0u = float(np.exp(np.mean(np.log(xu))))
    yu_dec = us["deaths_2020_12_31"].values.astype(float)
    fup = M.fit_leroux_car_nb2_laplace(yu_dec, xu, us["lat"].values, us["lon"].values, A_us, mean_spec="power", het=True, x0=x0u, max_outer=30, compute_se=False)
    fuq = M.fit_leroux_car_nb2_laplace(yu_dec, xu, us["lat"].values, us["lon"].values, A_us, mean_spec="quadratic", het=True, x0=x0u, max_outer=30, compute_se=False)
    out["car_us_covid_2020_12_31"] = {"power": sfit(fup), "quadratic": sfit(fuq), "lrt_quad": float(2 * (fuq["loglik"] - fup["loglik"]))}
    print(f"  CAR US Dec20   : pow={fup['loglik']:.2f} (b={fup['params'][1]:.3f}), quad={fuq['loglik']:.2f} (b2={fuq['params'][2]:+.4f}, LRT={2*(fuq['loglik']-fup['loglik']):.2f})", flush=True)

    out["runtime_sec"] = float(time.time() - t0)
    with open(os.path.join(RES_DIR, "stage1c_polish.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved stage1c_polish.json in {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
