#!/usr/bin/env python3
"""
Exact analytically amplitude-marginalized Bayesian evidence & posterior check
for late-time power-law tail vs (M0) Gaussian noise and (M1) single free damped sinusoid.

Uses exact closed-form Gaussian integral over linear amplitude A in [0, A_max]
(via scipy.special.log_ndtr), avoiding thermodynamic-integration quadrature bias
when the out-of-band noise wall (cap_fac=1e12) spans 12 orders of magnitude.
Checks grid-refinement convergence on both M2 (p_grid) and M1 (wf, log_tau grid).
"""
import json
import math
import os
import sys
import numpy as np
from scipy.optimize import minimize
from scipy.special import log_ndtr

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import analyze_measurability as am


def log_amp_marg(wd, wt, A_max):
    """Exact log int_0^{A_max} (1/A_max) exp(-0.5 |wd - a*wt|^2) da."""
    ww = float(np.dot(wt, wt))
    dw = float(np.dot(wd, wt))
    dd = float(np.dot(wd, wd))
    if ww <= 0.0:
        return -0.5 * dd
    sig = 1.0 / math.sqrt(ww)
    ahat = dw / ww
    ll_pk = -0.5 * (dd - ahat * dw)
    u1 = (A_max - ahat) / sig
    u0 = -ahat / sig
    if u0 > 0.0:
        b1 = float(log_ndtr(-u1)); b0 = float(log_ndtr(-u0))
        ldiff = b0 + math.log(max(1e-300, 1.0 - math.exp(min(0.0, b1 - b0))))
    else:
        a1 = float(log_ndtr(u1)); a0 = float(log_ndtr(u0))
        ldiff = a1 + math.log(max(1e-300, 1.0 - math.exp(min(0.0, a0 - a1)))) if a1 >= a0 else -1e300
    return ll_pk + 0.5 * math.log(2.0 * math.pi) + math.log(sig / A_max) + ldiff


def max_ll_amp(wd, wt, A_max):
    ww = float(np.dot(wt, wt))
    if ww <= 0.0:
        return -0.5 * float(np.dot(wd, wd))
    a_opt = max(0.0, min(A_max, float(np.dot(wd, wt)) / ww))
    r = wd - a_opt * wt
    return -0.5 * float(np.dot(r, r))


def exact_bayes_real_tail(label, det, wf_name, tp, M_src, z, t_start_M, t_end_M=900.0, N_t=180,
                          add_noise=False, seed=101, dl_ov=None, pure_tail=True):
    M_det = M_src * (1.0 + z)
    DL = am.luminosity_distance_mpc(z) if dl_ov is None else dl_ov
    ts_M, tdl = am.build_td_like(det, M_det, t_start_M, t_end_M, N_t=N_t)
    sc = am.strain_scale(M_det, DL, 1.0, mode="20", opt_or_avg="opt", is_lisa=det.is_lisa)
    base = np.maximum(1.0, ts_M + tp["c_t"]) / (200.0 + tp["c_t"])
    Aref = tp["A200"] * sc
    if pure_tail:
        hc = Aref * (base ** tp["p_t"]) * math.cos(tp["phi_t"])
    else:
        du, h = am.load_wf(wf_name)
        hc = am.interp_wf(du, h, ts_M, (tp["A200"], tp["c_t"], tp["p_t"], tp["phi_t"])).real * sc
    W = tdl.W
    wd_clean = W @ hc
    rng = np.random.default_rng(seed)
    wd = wd_clean + rng.normal(size=len(wd_clean)) if add_noise else wd_clean.copy()
    rho = float(np.linalg.norm(wd_clean))
    lnZ0 = -0.5 * float(np.dot(wd, wd))
    fi = am.fisher_tail_only(tdl, ts_M, Aref, tp["c_t"], tp["p_t"], tp["phi_t"], False, True)

    # M2: uniform a2 in [0, 10], p in [-7.0, -0.5]
    Amax_m2 = 10.0
    p_grid = np.linspace(-7.0, -0.5, 651)
    log_m2 = np.array([log_amp_marg(wd, W @ (Aref * (base ** pv) * math.cos(tp["phi_t"])), Amax_m2) for pv in p_grid])
    mx2 = float(np.max(log_m2))
    w2 = np.exp(log_m2 - mx2)
    Z2_norm = float(np.trapezoid(w2, p_grid))
    post_p = w2 / Z2_norm
    p_mean = float(np.trapezoid(p_grid * post_p, p_grid))
    p_std = float(math.sqrt(np.trapezoid(((p_grid - p_mean) ** 2) * post_p, p_grid)))
    lnZ2 = mx2 + math.log(Z2_norm / 6.5)
    lnZ2_c = float(np.max(log_m2[::2])) + math.log(float(np.trapezoid(np.exp(log_m2[::2] - np.max(log_m2[::2])), p_grid[::2])) / 6.5)

    # M1: free damped sinusoid, uniform af in [0, 40], wf in [0, 0.1], log(tau) in [log 10, log 4000]
    Amax_m1 = 40.0
    dt = ts_M - t_start_M
    wf_g = np.linspace(0.0, 0.1, 81)
    lt_g = np.linspace(math.log(10.0), math.log(4000.0), 81)
    ph_g = np.linspace(0.0, 2.0 * math.pi, 16, endpoint=False)
    log_m1_2d = np.full((len(wf_g), len(lt_g)), -1e300)
    best_l1 = -1e300
    best_m1_par = (0.0, 0.0, 0.0)
    for j, lt in enumerate(lt_g):
        tau = math.exp(lt)
        ef = Aref * np.exp(-dt / tau)
        for i, wf in enumerate(wf_g):
            if wf == 0.0:
                wt = W @ ef
                log_m1_2d[i, j] = log_amp_marg(wd, wt, Amax_m1)
                lm = max_ll_amp(wd, wt, Amax_m1)
                if lm > best_l1:
                    best_l1 = lm; best_m1_par = (0.0, tau, 0.0)
            else:
                wc = W @ (ef * np.cos(wf * dt))
                ws = W @ (ef * np.sin(wf * dt))
                vals = []
                for ph in ph_g:
                    wt = math.cos(ph) * wc - math.sin(ph) * ws
                    vals.append(log_amp_marg(wd, wt, Amax_m1))
                    lm = max_ll_amp(wd, wt, Amax_m1)
                    if lm > best_l1:
                        best_l1 = lm; best_m1_par = (float(wf), tau, float(ph))
                vm = max(vals)
                log_m1_2d[i, j] = vm + math.log(sum(math.exp(v - vm) for v in vals) / len(ph_g))
    vol_m1 = 0.1 * (math.log(4000.0) - math.log(10.0))
    mx1 = float(np.max(log_m1_2d))
    lnZ1 = mx1 + math.log(float(np.trapezoid(np.trapezoid(np.exp(log_m1_2d - mx1), lt_g, axis=1), wf_g)) / vol_m1)
    sub = log_m1_2d[::2, ::2]; mx1c = float(np.max(sub))
    lnZ1_c = mx1c + math.log(float(np.trapezoid(np.trapezoid(np.exp(sub - mx1c), lt_g[::2], axis=1), wf_g[::2])) / vol_m1)

    def neg_ll_m2(p):
        a2, pv = p
        if not (0.0 <= a2 <= Amax_m2 and -7.0 <= pv <= -0.5):
            return 1e30
        r = wd - W @ (a2 * Aref * (base ** pv) * math.cos(tp["phi_t"]))
        return 0.5 * float(np.dot(r, r))
    s2 = minimize(neg_ll_m2, [1.0, tp["p_t"]], method="Nelder-Mead")

    dp = p_grid[1] - p_grid[0]
    cdf = np.cumsum(post_p) * dp
    p_lo = float(np.interp(0.15865, cdf, p_grid))
    p_hi = float(np.interp(0.84135, cdf, p_grid))
    lap_m2 = (-float(s2.fun) - lnZ0) + math.log(2.0 * math.pi * (fi["rel_sig_A200"] * fi["sig_p"]) / (Amax_m2 * 6.5))
    return dict(
        label=label, detector=det.name, pure_tail=pure_tail, M_src=M_src, z=z, DL_mpc=DL,
        t_start_M=t_start_M, add_noise=add_noise, rho_window=rho,
        lnB_tail_noise=float(lnZ2 - lnZ0), lnB_tail_noise_coarse=float(lnZ2_c - lnZ0),
        lnB_tail_noise_laplace=float(lap_m2),
        lnB_tail_freeDS=float(lnZ2 - lnZ1), lnB_tail_freeDS_coarse=float(lnZ2_c - lnZ1_c),
        dLL_tail_vs_freeDS=float((-float(s2.fun)) - best_l1),
        best_M1_wf_tau_phi=list(best_m1_par),
        post_p_mean=p_mean, post_p_std=p_std, post_p_68=[p_lo, p_hi],
        fisher_p_std=fi["sig_p"], fisher_rel_A200=fi["rel_sig_A200"],
        prior_A200_rel=[0.0, Amax_m2], prior_p=[-7.0, -0.5],
        prior_M1_wf=[0.0, 0.1], prior_M1_tau=[10.0, 4000.0],
    )


def main():
    rpath = os.path.join(HERE, "data", "results", "measurability_results.json")
    with open(rpath) as f:
        res = json.load(f)
    tail_db = res["clean_tail_params"]
    dets = am.make_detectors()
    cases = [
        ("ET-D-tri_M100_2Mpc_HO400_tail_As",  dets["ET-D-tri"], "rad_D400_l2m0", tail_db["rad_D400"], 100.0, 0.0, 67.0,  False, 2.0,  True),
        ("ET-D-tri_M100_2Mpc_HO400_tail_Ns",  dets["ET-D-tri"], "rad_D400_l2m0", tail_db["rad_D400"], 100.0, 0.0, 67.0,  True,  2.0,  True),
        ("ET-D-tri_M100_0.5Mpc_HO400_tail",   dets["ET-D-tri"], "rad_D400_l2m0", tail_db["rad_D400"], 100.0, 0.0, 67.0,  False, 0.5,  True),
        ("ET-D-tri_M100_2Mpc_HO400_RWZ_As",   dets["ET-D-tri"], "rad_D400_l2m0", tail_db["rad_D400"], 100.0, 0.0, 120.0, False, 2.0,  False),
        ("LISA_M1e6_50Mpc_HO400_tail_As",     dets["LISA"],     "rad_D400_l2m0", tail_db["rad_D400"], 1e6,   0.0, 67.0,  False, 50.0, True),
        ("LISA_M1e6_20Mpc_HO400_tail_As",     dets["LISA"],     "rad_D400_l2m0", tail_db["rad_D400"], 1e6,   0.0, 67.0,  False, 20.0, True),
        ("LISA_M1e6_z0.5_HO400_RWZ_Null",     dets["LISA"],     "rad_D400_l2m0", tail_db["rad_D400"], 1e6,   0.5, 120.0, False, None, False),
    ]
    out = {}
    for lbl, det, wfn, tp, Ms, z, tc, noisy, dlov, pure in cases:
        rec = exact_bayes_real_tail(lbl, det, wfn, tp, Ms, z, tc, 900.0, 180, noisy, 101, dlov, pure)
        out[lbl] = rec
        print(f"  {lbl:34s}: rho={rec['rho_window']:5.2f} lnB(t/n)={rec['lnB_tail_noise']:+7.2f} (c {rec['lnB_tail_noise_coarse']:+7.2f}) "
              f"lnB(t/DS)={rec['lnB_tail_freeDS']:+6.2f} (c {rec['lnB_tail_freeDS_coarse']:+6.2f}) "
              f"dLL={rec['dLL_tail_vs_freeDS']:+5.2f} M1best=({rec['best_M1_wf_tau_phi'][0]:.4f},{rec['best_M1_wf_tau_phi'][1]:.0f}) "
              f"p={rec['post_p_mean']:.2f}+/-{rec['post_p_std']:.3f} (Fish {rec['fisher_p_std']:.3f})")
    res["exact_bayesian_evidence"] = out
    # Drop the superseded broken-TI key so JSON contains zero misleading numbers!
    res.pop("bayesian_mcmc_benchmarks", None)
    with open(rpath, "w") as f:
        json.dump(res, f, indent=2)
    print("Saved exact_bayesian_evidence and removed superseded TI block.")


if __name__ == "__main__":
    main()
