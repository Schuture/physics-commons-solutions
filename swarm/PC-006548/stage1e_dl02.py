#!/usr/bin/env python3
"""
Stage 1e high-resolution (dl=0.02) critical-scaling sweep and dl=0.03 bracket
for Eq. (eqn:qlFlowPerturbed) of arXiv:2605.05445v2 (c=0.013, eps=0.25, w0=0.2, W=1.0).
Reproduces stage1e_dl02_results.json using the roundoff-free split-FFT solver
in stage1c_clean_scaling.py and model fits in analyze_flows.py, plus a 4-parameter
free-beta fit log(Gamma_c) = a * (-log(theta_c - theta_0))^beta + c.
"""
import json
import math
import os
import sys
import numpy as np
from scipy.optimize import least_squares

BASE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, BASE)
from stage1c_clean_scaling import solve_perturbed_split
from analyze_flows import fit_critical_models


def fit_free_beta(ths, Gs):
    ths = np.asarray(ths, dtype=float)
    logG = np.log(np.asarray(Gs, dtype=float))
    n = len(ths)
    tc_lo = float(np.max(ths)) + 1e-4
    tc_hi = tc_lo + 0.5

    def resid(p):
        D = p[0] - ths
        return p[1] * (np.maximum(-np.log(D), 1e-30) ** p[2]) + p[3] - logG

    r = least_squares(
        resid,
        [tc_lo + 0.005, 2.0, 0.5, 0.0],
        bounds=([tc_lo, 0.01, 0.05, -30.0], [tc_hi, 50.0, 2.5, 30.0]),
        max_nfev=30000,
    )
    rss = float(np.sum(r.fun ** 2))
    rmse = math.sqrt(rss / n)
    s2 = max(rss / n, 1e-30)
    ll = -0.5 * n * (math.log(2.0 * math.pi * s2) + 1.0)
    k = 4
    aic = 2 * k - 2 * ll
    bic = k * math.log(n) - 2 * ll
    return {
        "model": "logG = a*(-log D)^beta + c",
        "params": [float(v) for v in r.x],
        "k": k,
        "rmse": rmse,
        "aic": aic,
        "bic": bic,
    }


def main():
    out = {}

    # 1. Bracket G_th_m05 crossing at dl=0.03, Gamma_max=240, ell_max=280
    lo, hi = 0.118, 0.125
    for _ in range(6):
        m = 0.5 * (lo + hi)
        rm = solve_perturbed_split(
            m, c=0.013, eps=0.25, w0=0.2, W=1.0,
            ell_max=280.0, dl=0.03, Gamma_max=240.0,
            div_thr=1e30, record_every=0.5,
        )
        if rm["G_th_m05"] is not None:
            lo = m
        else:
            hi = m
    out["bracket_dl003"] = [lo, hi]
    print(f"bracket_dl003: [{lo:.8f}, {hi:.8f}]", flush=True)

    # 2. High-resolution dl=0.02 sweep (Gamma_max=240, ell_max=260)
    th_list = [0.0, 0.03, 0.05, 0.07, 0.085, 0.098, 0.107, 0.114, 0.118, 0.121, 0.1235, 0.1255, 0.127]
    sweep = []
    for th0 in th_list:
        r = solve_perturbed_split(
            th0, c=0.013, eps=0.25, w0=0.2, W=1.0,
            ell_max=260.0, dl=0.02, Gamma_max=240.0,
            div_thr=1e30, record_every=0.5,
        )
        sweep.append(r)
        print(
            f"  th0={th0:.4f}: G_0={r['G_th_neg']} G_m05={r['G_th_m05']} "
            f"G_m1={r['G_th_m1']} G_m2={r['G_th_m2']} th_end={r['theta_end']:+.4f}",
            flush=True,
        )
    out["sweep_dl002"] = sweep

    # 3. Critical-scaling fits (including free_beta) for G_th_m05, G_th_m1, G_th_m2
    for metric in ["G_th_m05", "G_th_m1", "G_th_m2"]:
        pts = [r for r in sweep if r[metric] is not None and r[metric] >= 5.0]
        ths = np.array([r["theta0"] for r in pts])
        Gs = np.array([r[metric] for r in pts])
        wcs = np.exp(-Gs)
        fits = fit_critical_models(ths, wcs)
        fits["free_beta"] = fit_free_beta(ths, Gs)
        out[f"fits_{metric}"] = fits

    with open(os.path.join(BASE, "stage1e_dl02_results.json"), "w") as f:
        json.dump(out, f, indent=2)
    print("Saved stage1e_dl02_results.json", flush=True)


if __name__ == "__main__":
    main()
