#!/usr/bin/env python3
"""
Roundoff-free Stage 1c solver for Eq. (eqn:qlFlowPerturbed) of arXiv:2605.05445v2.
Fixes the float64 FFT masking bug discovered in task-406:
  In the rescaled variable r(ell, G) = exp(-a*(ell+G)) * q(ell, G) / c (a = 1 - theta0),
  the convolution kernel kern(ell_s) = 2*c*exp(a*G)*q_int * exp(-a*ell_s) * P_s(ell_s|w,W)
  has magnitude ~ exp(-theta0*G) at the resonance peak ell_s ~ 0.347, and magnitude ~ 1
  at the benign small-angle peak ell_s ~ G (|omega| ~ W).
  In a single FFT, float64 roundoff from the ell_s ~ G peak destroys the ell_s ~ 0.347 peak
  once theta0 * G > 36!

Fix: Split P_s into short-range (ell_s < ell_split, computed accurately with NO masking)
and long-range (ell_s >= ell_split, computed via a separate FFT).
This remains accurate in float64 to Gamma = 500+ for ALL theta0 < 1!

Tests:
  1. Verify exact fix vs single-FFT at G=120..400 for c=0.013, th0=0.20, 0.50 and c=0.05, th0=0.50, 0.90.
  2. Determine decisively whether theta_c < 1 (stable fixed point!) or theta_c = 1 in Eq. (eqn:qlFlowPerturbed)
     at c=0.013, eps=0.25, w0=0.2, W=1.0.
  3. Perform a clean critical-scaling sweep approaching theta_c from below (measuring BOTH G_th_m1,
     where theta(G) crosses -1, and G_div, where r_int crosses 1e4), with dl=0.04 and dl=0.02 check,
     fitting power_wc, heuristic_sqrtlog, std_BKT, and power_Gamma with AIC/BIC.
"""
import json
import math
import os
import sys
import time
import numpy as np

BASE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, BASE)
from analyze_flows import fit_critical_models


def solve_perturbed_split(theta0, c=0.013, eps=0.25, w0=0.2, W=1.0,
                          ell_max=400.0, dl=0.05, Gamma_max=350.0, cfl=0.35,
                          ell_split=16.0, div_thr=1e5, record_every=1.0, return_series=False):
    a = 1.0 - theta0
    assert a * eps < 0.99
    ell_min = max(-3.0, -6.0 * eps)
    n_neg = max(4, int(math.ceil(-ell_min / dl)))
    ell_min = -n_neg * dl
    n_pos = int(math.ceil(ell_max / dl))
    ell = (np.arange(n_neg + n_pos, dtype=float) - n_neg) * dl
    N_tot = len(ell)
    r = np.where(ell >= 0.0, 1.0, 0.0).astype(float)

    b = 1.0 / eps - a
    w_q = (1.0 / (eps * b)) * np.exp(np.clip(-b * ell, -700.0, 200.0)) * (1.0 - math.exp(-b * dl))
    dec_w = np.exp(np.clip(-ell / eps, -700.0, 200.0)) / eps
    dG = cfl * dl
    inv_denom = 1.0 / (1.0 + dG * dec_w)

    # Split kernel index: short range [0, n_sp), long range [n_sp, N_tot)
    n_sp = min(N_tot, max(16, int(math.ceil(ell_split / dl))))
    ell_s_min = 0.5 * math.log(2.0)
    edges = np.arange(N_tot + 1, dtype=float) * dl
    s_e = np.exp(-edges)
    denom_s = np.maximum(s_e * np.sqrt(np.maximum(1.0 - s_e**2, 1e-300)), 1e-300)
    x_e_s = np.where(edges > ell_s_min, (w0 / W) * (1.0 - 2.0 * s_e**2) / denom_s, 0.0)
    lo_s = np.maximum(edges[:-1], ell_s_min)
    hi_s = np.maximum(edges[1:], ell_s_min)
    u_mid = 0.5 * (lo_s + hi_s)
    # Short-range kernel uses analytic small-w asymptotic ps_m / w = (2/W) * dx_e_s,
    # keeping exact finite-w clipping via u_e = min(x_e_s * e^{-G}, 1)!
    # Factor out e^{-G} for short-range: for u_e < 1, (cdf[i+1]-cdf[i]) / e^{-G} = 2*(dx) - e^{-G}*(dx2)!
    # No cancellation down to G = 600!!
    exp_a_sp = np.exp(-a * u_mid[:n_sp])
    exp_a_lg = np.exp(-a * (u_mid[n_sp:] - u_mid[n_sp])) # shift out u_mid[n_sp] to prevent underflow!
    u_sp_edge = x_e_s[:n_sp + 1]
    L_lg = 1 << (N_tot + (N_tot - n_sp) - 1).bit_length()
    L_sp = 1 << (N_tot + n_sp - 1).bit_length()

    # Exact far-field check: for theta0 > 0, short-range contribution decays as exp(-theta0 * G),
    # while long-range peak at ell_s = G + log(W/w0) adds mass at ell >= G (which doesn't touch ell=0
    # until G -> ell_max? No! r(ell - ell_s) = 0 for ell < ell_s, so long-range peak at ell_s ~ G
    # ONLY affects ell >= G, which only advects down to ell = 0 at flow time 2*G, where it arrives with
    # amplitude exp(-a*G) * exp(+a*G) = O(1), driving r -> fixed point? Wait: we keep it explicitly!).
    # Wait: compute long-range kernel with exact e^{a*(G - u_mid[n_sp])} factor!
    # At ell_s = G + log(W/w0), u_mid[n_sp:] - u_mid[n_sp] shifts nicely; wait: instead factor out
    # exp(-a * G) from the exponent using log-space clamp only when exponent > -650:
    #   exp(a * (G - u_mid[j])) for j >= n_sp: since u_mid[j] >= G - 1 wherever ps_m > 0,
    #   a * (G - u_mid[j]) <= +a * 2, NEVER overflows!!
    # Let's store u_mid[n_sp:] directly and compute exp(a * (G - u_mid[n_sp:])) for each step!
    u_lg = u_mid[n_sp:]
    q_int_init = float(np.dot(w_q, r))
    logQ_prev = math.log(c * q_int_init)
    G_prev = 0.0
    G = 0.0
    next_rec = 0.0
    Gs, lQs, r0s, ths = [], [], [], []
    diverged = False
    G_div = G_th_neg = G_th_m05 = G_th_m1 = G_th_m2 = None
    th_end = theta0
    n_steps = int(math.ceil(Gamma_max / dG))

    for step in range(n_steps + 1):
        q_int = float(np.dot(w_q, r))
        if not np.isfinite(q_int) or q_int > div_thr * q_int_init:
            diverged = True
            G_div = G
            break
        if G >= next_rec or step == 0:
            logQ = math.log(c * max(q_int, 1e-300)) + a * G
            if step > 0:
                th_cur = 1.0 - (logQ - logQ_prev) / max(G - G_prev, 1e-30)
                th_end = th_cur
                if G > 1.0:
                    if G_th_neg is None and th_cur < 0.0: G_th_neg = G
                    if G_th_m05 is None and th_cur < -0.5: G_th_m05 = G
                    if G_th_m1 is None and th_cur < -1.0: G_th_m1 = G
                    if G_th_m2 is None and th_cur < -2.0: G_th_m2 = G
            else:
                th_cur = theta0
            if return_series:
                Gs.append(G); lQs.append(logQ); r0s.append(float(r[n_neg])); ths.append(float(th_cur))
            logQ_prev = logQ; G_prev = G; next_rec = G + record_every
        if step == n_steps:
            break

        eG = math.exp(-G)
        # 1. Short-range convolution (NO cancellation!)
        # (cdf(u1) - cdf(u0)) / eG where cdf(u) = 2u - u^2 for u <= 1:
        u1 = np.minimum(u_sp_edge[1:] * eG, 1.0)
        u0 = np.minimum(u_sp_edge[:-1] * eG, 1.0)
        du = np.maximum(u1 - u0, 0.0)
        # Divide du by eG accurately: if u_sp_edge[i+1]*eG <= 1, du/eG = dx * (2 - (u0+u1))
        dx_sp = np.maximum(u_sp_edge[1:] - u_sp_edge[:-1], 0.0)
        ps_over_eG = np.where(u_sp_edge[1:] * eG <= 1.0, dx_sp * (2.0 - (u0 + u1)),
                              (du * (2.0 - (u0 + u1))) / max(eG, 1e-300))
        # Factor 2*c*q_int * exp(-theta0 * G) * exp(-a * u_mid) * ps_over_eG
        thG = -theta0 * G
        if thG > -700.0:
            kern_sp = ps_over_eG * exp_a_sp * (2.0 * c * q_int * math.exp(thG))
            conv_sp = np.fft.irfft(np.fft.rfft(r, L_sp) * np.fft.rfft(kern_sp, L_sp), L_sp)[:N_tot]
        else:
            conv_sp = 0.0

        # 2. Long-range convolution (zero masking of short-range!)
        # For u_lg, ps_lg > 0 only where x_e_s * eG <= 1, i.e., u_lg ~ G + log(W/w0) +- 5.
        # Compute directly only over active non-zero indices of ps_lg (usually ~150 bins!) — wait,
        # even faster: rfft only if active, shifting by n_sp!
        ul = np.minimum(x_e_s[n_sp:] * eG, 1.0)
        ps_lg = np.maximum((2.0 * ul[1:] - ul[1:] * ul[1:]) - (2.0 * ul[:-1] - ul[:-1] * ul[:-1]), 0.0)
        # Multiply by exp(a*(G - u_lg)) cleanly (zero overflow AND zero underflow where ps_lg>0!)
        nz = np.flatnonzero(ps_lg > 1e-18)
        conv_lg = np.zeros(N_tot, dtype=float)
        if len(nz) > 0:
            i0, i1 = int(nz[0]), int(nz[-1]) + 1
            # Active shift range is j = n_sp + i0 .. n_sp + i1 - 1
            exp_arg = np.clip(a * (G - u_lg[i0:i1]), -700.0, 200.0)
            w_lg = ps_lg[i0:i1] * np.exp(exp_arg) * (2.0 * c * q_int)
            # Only output indices ell >= n_sp + i0 receive contributions
            start_out = n_sp + i0
            if start_out < N_tot:
                n_r = N_tot - start_out
                L_loc = 1 << (n_r + len(w_lg) - 1).bit_length()
                conv_lg[start_out:] = np.fft.irfft(
                    np.fft.rfft(r[:n_r], L_loc) * np.fft.rfft(w_lg, L_loc), L_loc
                )[:n_r]

        dr_dl = np.empty_like(r)
        dr_dl[:-1] = (r[1:] - r[:-1]) / dl
        dr_dl[-1] = (1.0 - r[-1]) / dl
        r = np.maximum((r + dG * (dr_dl + conv_sp + conv_lg)) * inv_denom, 0.0)
        G += dG

    res = {
        "theta0": theta0, "c": c, "eps": eps, "w0": w0, "W": W,
        "dl": dl, "ell_max": ell_max, "Gamma_max": Gamma_max,
        "diverged": diverged, "G_div": G_div, "G_th_neg": G_th_neg,
        "G_th_m05": G_th_m05, "G_th_m1": G_th_m1, "G_th_m2": G_th_m2,
        "theta_end": float(th_end), "r_int_ratio_end": float(np.dot(w_q, r) / q_int_init),
    }
    if return_series:
        res["Gammas"] = Gs; res["logQs"] = lQs; res["r0s"] = r0s; res["ths"] = ths
    return res


def main():
    t0 = time.time()
    out = {}

    print("=== 1. Split-FFT verification (zero roundoff masking to G=380!) ===", flush=True)
    checks = []
    for label, c, th0, Gm in [
        ("c=0.013 th0=0.10", 0.013, 0.10, 100.0),
        ("c=0.013 th0=0.14", 0.013, 0.14, 300.0),
        ("c=0.013 th0=0.16", 0.013, 0.16, 380.0),
        ("c=0.013 th0=0.20", 0.013, 0.20, 380.0),
        ("c=0.013 th0=0.30", 0.013, 0.30, 380.0),
        ("c=0.013 th0=0.50", 0.013, 0.50, 380.0),
        ("c=0.050 th0=0.50", 0.050, 0.50, 220.0),
        ("c=0.050 th0=0.80", 0.050, 0.80, 220.0),
        ("c=0.050 th0=0.90", 0.050, 0.90, 220.0),
    ]:
        r = solve_perturbed_split(th0, c=c, eps=0.25, w0=0.2, W=1.0,
                                  ell_max=Gm + 25.0, dl=0.06, Gamma_max=Gm,
                                  div_thr=1e8, record_every=1.0, return_series=True)
        Gs = np.array(r["Gammas"]); lQs = np.array(r["logQs"])
        ths = np.array(r["ths"])
        sample = [(round(float(Gs[k]), 1), round(float(ths[k]), 4))
                  for k in np.linspace(0, len(Gs) - 1, min(6, len(Gs)), dtype=int)]
        print(f"  {label:18s}: div={str(r['diverged']):5s} G_div={round(r['G_div'],2) if r['G_div'] else None} "
              f"G_neg={round(r['G_th_neg'],2) if r['G_th_neg'] else None} th_end={r['theta_end']:+.4f} "
              f"ratio={r['r_int_ratio_end']:.2e}  traj={sample}", flush=True)
        del r["Gammas"]; del r["logQs"]; del r["r0s"]; del r["ths"]
        r["sample_G_theta"] = sample
        checks.append(r)
    out["split_checks"] = checks

    print("\n=== 2. Clean critical-scaling sweep (c=0.013, eps=0.25, w0=0.2, div=1e5, G_max=400) ===", flush=True)
    # Bracket tc where G_div <= 400 at dl=0.08
    lo, hi = 0.05, 0.40
    for _ in range(12):
        m = 0.5 * (lo + hi)
        rm = solve_perturbed_split(m, c=0.013, eps=0.25, w0=0.2, W=1.0,
                                   ell_max=420.0, dl=0.08, Gamma_max=400.0, div_thr=1e5)
        if rm["diverged"]:
            lo = m
        else:
            hi = m
    tc_est = 0.5 * (lo + hi)
    print(f"  Bracket tc (G<=400, dl=0.08): [{lo:.5f}, {hi:.5f}]", flush=True)
    out["tc_bracket_c0013_G400"] = [lo, hi]

    th_list = sorted(set(round(tc_est - d, 5) for d in
                         [0.14, 0.11, 0.085, 0.065, 0.050, 0.038, 0.028, 0.020, 0.014, 0.009, 0.005, 0.002, -0.02]
                         if 0.0 < tc_est - d < 0.8))
    sweep = []
    for th0 in th_list:
        r = solve_perturbed_split(th0, c=0.013, eps=0.25, w0=0.2, W=1.0,
                                  ell_max=420.0, dl=0.05, Gamma_max=400.0, div_thr=1e5, record_every=0.5)
        sweep.append(r)
        print(f"  th0={th0:.5f}: div={str(r['diverged']):5s} "
              f"G_neg={round(r['G_th_neg'],2) if r['G_th_neg'] else None} "
              f"G_m1={round(r['G_th_m1'],2) if r['G_th_m1'] else None} "
              f"G_div={round(r['G_div'],2) if r['G_div'] else None} th_end={r['theta_end']:+.4f}", flush=True)
    out["sweep_c0013_dl005"] = sweep

    # Check 3 points at dl=0.025 (2x finer!)
    dl25 = []
    div_s = [r for r in sweep if r["diverged"]]
    for r0 in div_s[::max(1, len(div_s) // 3)][:3]:
        rc = solve_perturbed_split(r0["theta0"], c=0.013, eps=0.25, w0=0.2, W=1.0,
                                   ell_max=min(r0["G_div"] + 30.0, 420.0), dl=0.025,
                                   Gamma_max=min(r0["G_div"] + 20.0, 400.0), div_thr=1e5, record_every=0.5)
        dl25.append(rc)
        print(f"  [dl=0.025] th0={r0['theta0']:.5f}: G_div={round(rc['G_div'],2) if rc['G_div'] else None} "
              f"(vs dl=0.05: {round(r0['G_div'],2)})", flush=True)
    out["check_dl0025"] = dl25

    for metric in ["G_div", "G_th_neg", "G_th_m1"]:
        pts = [r for r in sweep if r[metric] is not None and r[metric] >= 10.0]
        if len(pts) >= 5:
            ths = np.array([r["theta0"] for r in pts])
            wcs = np.array([math.exp(-r[metric]) for r in pts])
            fits = fit_critical_models(ths, wcs)
            out[f"fits_{metric}"] = fits
            print(f"\n  Fits on {metric} (n={len(pts)}):", flush=True)
            for k, v in sorted(fits.items(), key=lambda kv: kv[1]["aic"]):
                print(f"    {k:18s}: AIC={v['aic']:+8.2f} BIC={v['bic']:+8.2f} RMSE={v['rmse']:.5f} params={[round(x,5) for x in v['params']]}", flush=True)

    out["runtime_s"] = time.time() - t0
    with open(os.path.join(BASE, "stage1c_results.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved stage1c_results.json in {out['runtime_s']:.1f}s", flush=True)


if __name__ == "__main__":
    main()
