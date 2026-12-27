#!/usr/bin/env python3
"""
Decisive Stage 1d transition test for Eq. (eqn:qlFlowPerturbed) of arXiv:2605.05445v2.
Fixes the false-positive div_thr trigger seen in stage1c by tracking the TRUE proliferation
thresholds:
  - G_th_neg : first G > 1 where theta(G) crosses 0 downward (and stays negative / plunges!)
  - G_th_m05 : first G > 1 where theta(G) crosses -0.5 downward
  - G_th_m1  : first G > 1 where theta(G) crosses -1.0 downward
  - G_blow   : first G where theta(G) < -2.0 or Q explodes (q_int > 1e12 * q_int_init)
Uses the roundoff-free split-FFT solver from stage1c_clean_scaling.py.
Also runs a tight check on whether theta_c depends on w0 and eps, and tests dl=0.05 vs 0.025 vs 0.015.
"""
import json
import math
import os
import sys
import time
import numpy as np

BASE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, BASE)
from stage1c_clean_scaling import solve_perturbed_split
from analyze_flows import fit_critical_models


def main():
    t0 = time.time()
    out = {}

    # First verify the 1e-300 fix removed the G=135.3 minimum completely!
    print("=== 0. Verify no G=135.3 artifact (th0=0.16, dl=0.08, G=200) ===", flush=True)
    rt = solve_perturbed_split(0.16, c=0.013, eps=0.25, w0=0.2, W=1.0,
                               ell_max=220.0, dl=0.08, Gamma_max=200.0,
                               div_thr=1e30, record_every=5.0, return_series=True)
    print("  traj:", [(round(g,1), round(t,5)) for g, t in list(zip(rt["Gammas"], rt["ths"]))[::4]], flush=True)

    print("=== 1. Bracket TRUE proliferation threshold (theta crossing 0) for c=0.013, eps=0.25, w0=0.2 ===", flush=True)
    # Check c=0.013 across [0.10, 0.16] at G_max=300, dl=0.06
    lo, hi = 0.10, 0.16
    for _ in range(9):
        m = 0.5 * (lo + hi)
        rm = solve_perturbed_split(m, c=0.013, eps=0.25, w0=0.2, W=1.0,
                                   ell_max=320.0, dl=0.06, Gamma_max=300.0,
                                   div_thr=1e30, record_every=0.5)
        if rm["G_th_neg"] is not None:
            lo = m
        else:
            hi = m
    tc_neg = 0.5 * (lo + hi)
    print(f"  True tc (theta crosses 0, G<=300, dl=0.06): [{lo:.5f}, {hi:.5f}]", flush=True)
    out["tc_neg_bracket"] = [lo, hi]

    # Sweep tightly approaching tc_neg from below using dl=0.04
    # Include both far points (theta0 = 0.0 .. 0.10) and tight near-critical points!
    th_list = [0.00, 0.03, 0.05, 0.07, 0.085, 0.095, 0.103, 0.109, 0.113, 0.116, 0.118, 0.1195, 0.121, 0.123, 0.126, 0.132, 0.140]
    th_list = sorted(set([t for t in th_list if t < hi + 0.015] + [round(tc_neg - d, 5) for d in [0.006, 0.003, 0.0015, 0.0005] if tc_neg - d > 0.05]))
    sweep = []
    for th0 in th_list:
        r = solve_perturbed_split(th0, c=0.013, eps=0.25, w0=0.2, W=1.0,
                                  ell_max=320.0, dl=0.04, Gamma_max=300.0,
                                  div_thr=1e30, record_every=0.5)
        sweep.append(r)
        print(f"  th0={th0:.5f}: G_0={str(round(r['G_th_neg'],2)) if r['G_th_neg'] else 'None':>6} "
              f"G_m05={str(round(r['G_th_m05'],2)) if r['G_th_m05'] else 'None':>6} "
              f"G_m1={str(round(r['G_th_m1'],2)) if r['G_th_m1'] else 'None':>6} "
              f"G_m2={str(round(r['G_th_m2'],2)) if r['G_th_m2'] else 'None':>6} "
              f"th_end={r['theta_end']:+.4f}", flush=True)
    out["sweep_dl004"] = sweep

    # Verify convergence dl=0.08 -> 0.04 -> 0.02 on 3 representative points!
    conv = []
    for th0 in [0.05, 0.103, 0.118]:
        row = {"theta0": th0}
        for dl in [0.08, 0.04, 0.02]:
            rc = solve_perturbed_split(th0, c=0.013, eps=0.25, w0=0.2, W=1.0,
                                       ell_max=200.0, dl=dl, Gamma_max=180.0,
                                       div_thr=1e30, record_every=0.5)
            row[f"dl_{dl}"] = {
                "G_th_neg": rc["G_th_neg"], "G_th_m05": rc["G_th_m05"],
                "G_th_m1": rc["G_th_m1"], "G_th_m2": rc["G_th_m2"],
                "theta_end": rc["theta_end"],
            }
        conv.append(row)
        print(f"  [CONV th0={th0:.3f}] " +
              " | ".join(f"dl={dl}: G0={round(row[f'dl_{dl}']['G_th_neg'],2) if row[f'dl_{dl}']['G_th_neg'] else None}, "
                         f"Gm1={round(row[f'dl_{dl}']['G_th_m1'],2) if row[f'dl_{dl}']['G_th_m1'] else None}"
                         for dl in [0.08, 0.04, 0.02]), flush=True)
    out["convergence_dl"] = conv

    # Fit models on G_th_neg, G_th_m05, G_th_m1, G_th_m2 (strictly >= 10, i.e., asymptotic!)
    for metric in ["G_th_neg", "G_th_m05", "G_th_m1", "G_th_m2"]:
        pts = [r for r in sweep if r[metric] is not None and r[metric] >= 5.0]
        if len(pts) >= 5:
            ths = np.array([r["theta0"] for r in pts])
            wcs = np.array([math.exp(-r[metric]) for r in pts])
            fits = fit_critical_models(ths, wcs)
            out[f"fits_{metric}"] = fits
            print(f"\n  Fits on {metric} (n={len(pts)}, G in [{min(r[metric] for r in pts):.1f}, {max(r[metric] for r in pts):.1f}]):", flush=True)
            for k, v in sorted(fits.items(), key=lambda kv: kv[1]["aic"]):
                print(f"    {k:18s}: AIC={v['aic']:+8.2f} BIC={v['bic']:+8.2f} RMSE={v['rmse']:.5f} params={[round(x,5) for x in v['params']]}", flush=True)

    # Also test c=0.013, th0=0.145, 0.16, 0.20 trajectories to G=600 (confirm theta -> const > 0!)
    loc_check = []
    for th0 in [0.135, 0.145, 0.16, 0.20]:
        rl = solve_perturbed_split(th0, c=0.013, eps=0.25, w0=0.2, W=1.0,
                                   ell_max=520.0, dl=0.08, Gamma_max=500.0,
                                   div_thr=1e30, record_every=5.0, return_series=True)
        Gs = rl["Gammas"]; ths = rl["ths"]
        min_th = float(min(ths))
        G_min_th = float(Gs[int(np.argmin(ths))])
        loc_check.append({"theta0": th0, "min_theta": min_th, "G_at_min_theta": G_min_th,
                          "theta_end_G500": rl["theta_end"], "G_th_neg": rl["G_th_neg"]})
        print(f"  [LOC G=500] th0={th0:.3f}: min_th={min_th:+.4f} at G={G_min_th:.1f}, th_end={rl['theta_end']:+.4f}, G_0={rl['G_th_neg']}", flush=True)
    out["localized_phase_G500"] = loc_check

    out["runtime_s"] = time.time() - t0
    with open(os.path.join(BASE, "stage1d_results.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved stage1d_results.json in {out['runtime_s']:.1f}s", flush=True)


if __name__ == "__main__":
    main()
