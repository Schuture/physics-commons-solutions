"""Mock-catalog injection-recovery calibration for PC-014743.

Generates N_CAT = 50 synthetic detected BBH catalogs (n = 257 events each, matching GWTC5!)
at true f_det in {0.00, 0.05, 0.15} (PBH-zero, m_c=20 Msun, sigma=0.6, early_2body) on top
of a realistic pop1+2g foreground, assigns correlated (M_c, q, chi_eff, z) measurement
posteriors, PROJECTS each event down to GWOSC-style medians + 90% CIs, and runs the EXACT
summary-likelihood bound (split_normal AND mc_corr!) to measure empirical 90%/95% CL
coverage and any bias induced by lacking full Zenodo PE HDF5 files.
"""
from __future__ import annotations
import json
import os
import time
import numpy as np

import selection_and_models as sm
from hierarchical_inference import (
    p_det_net, draw_event_samples, build_selection_pool,
    precompute_pbh_grid, prepare_eval_cache, eval_abh_ratio_cached, marginal_pbh_bound,
)

OUT_DIR = os.path.dirname(os.path.abspath(__file__))


def sample_detected_pop(rng, n_need: int, fn_pop, sel_pool):
    """Exact importance sampling of detected events from fn_pop(theta) * p_det(theta)."""
    p_raw = fn_pop(sel_pool["m1"], sel_pool["q"], sel_pool["chi"], sel_pool["z"])
    w = np.maximum(p_raw * sel_pool["w_pdet"], 0.0)
    w /= np.sum(w)
    ess = float(1.0 / np.sum(w ** 2))
    idx = rng.choice(len(w), size=n_need, replace=True, p=w)
    return [
        (float(sel_pool["m1"][k]), float(sel_pool["q"][k]), float(sel_pool["chi"][k]), float(sel_pool["z"][k]))
        for k in idx
    ], ess


def make_mock_gwosc_event(rng, m1_t, q_t, chi_t, z_t, idx: int, n_pe: int = 400):
    """Simulate a correlated LVK posterior in (ln M_c, q, chi_eff, z) around true values
    (including realistic random noise shift of the posterior center!), then project down
    to GWOSC-style medians + 90% CIs.
    """
    m2_t = m1_t * q_t
    mc_t = ((m1_t * m2_t) ** 0.6) / ((m1_t + m2_t) ** 0.2)
    # Realistic fractional measurement widths matching GWTC5 typical SNR~10-20
    s_lmc = rng.uniform(0.04, 0.09)
    s_q = rng.uniform(0.08, 0.17)
    s_chi = rng.uniform(0.07, 0.15)
    s_lz = rng.uniform(0.14, 0.28)
    # Correlated shift of posterior center (mimics detector noise realization; q-chi_eff corr = +0.35!)
    z_vec = rng.normal(0.0, 1.0, 4)
    lmc_c = np.log(mc_t) + s_lmc * z_vec[0]
    q_c = np.clip(q_t + s_q * (0.35 * z_vec[3] + np.sqrt(1 - 0.35**2) * z_vec[1]), 0.10, 0.96)
    chi_c = np.clip(chi_t + s_chi * z_vec[3], -0.85, 0.85)
    lz_c = np.log(max(z_t, 0.02)) + s_lz * z_vec[2]
    # Draw correlated posterior samples around shifted center
    zz = rng.normal(0.0, 1.0, (4, n_pe))
    lmc_s = lmc_c + s_lmc * zz[0]
    q_s = np.clip(q_c + s_q * (0.35 * zz[3] + np.sqrt(1 - 0.35**2) * zz[1]), 0.06, 0.999)
    chi_s = np.clip(chi_c + s_chi * zz[3], -0.99, 0.99)
    z_s = np.clip(np.exp(lz_c + s_lz * zz[2]), 0.005, 1.85)
    mc_s = np.exp(lmc_s)
    m1_s = np.clip(mc_s * ((1.0 + q_s) ** 0.2) / (q_s ** 0.6), 2.0, 150.0)
    m2_s = np.clip(m1_s * q_s, 1.5, m1_s)

    def pct(arr):
        p5, p50, p95 = np.percentile(arr, [5.0, 50.0, 95.0])
        return float(p50), float(p5 - p50), float(p95 - p50)

    m1m, m1l, m1h = pct(m1_s)
    m2m, m2l, m2h = pct(m2_s)
    mcm, mcl, mch = pct(mc_s)
    cm, cl, ch = pct(chi_s)
    zm, zl, zh = pct(z_s)
    return {
        "name": f"MOCK_{idx:03d}", "catalog": "MOCK", "gps": float(idx), "far": 0.01, "p_astro": 1.0, "snr": 12.0,
        "m1": m1m, "m1_lo": m1l, "m1_hi": m1h,
        "m2": m2m, "m2_lo": m2l, "m2_hi": m2h,
        "mc": mcm, "mc_lo": mcl, "mc_hi": mch,
        "chi": cm, "chi_lo": cl, "chi_hi": ch,
        "z": zm, "z_lo": zl, "z_hi": zh,
        "m_final": None,
    }


def main():
    t0 = time.time()
    rng = np.random.default_rng(777)
    # Build dense selection/sampling pool (n_sel=60000 for high importance-sampling ESS)
    sel_pool = build_selection_pool("GWTC5", n_sel=60000, seed=999)
    mc_grid = np.geomspace(3.0, 80.0, 15)

    # Load fitted GWTC5 pop1+2g medians if available, else canonical values
    inf_path = os.path.join(OUT_DIR, "inference_results.json")
    if os.path.exists(inf_path):
        b = json.load(open(inf_path))["benchmarks"]["GWTC5_pop12g"]
        true_vec = np.array([b["alpha"], b["f_2g"], b["m_max1"], 10.0, b["kappa"], b["mu_chi1"], b["sig_chi1"], 0.45])
    else:
        true_vec = np.array([3.4, 0.14, 54.0, 10.0, 2.7, 0.03, 0.10, 0.45])
    true_abh = {
        "alpha": float(true_vec[0]), "m_min": 5.0, "delta_m": 3.5, "m_max1": float(true_vec[2]),
        "f_2g": float(true_vec[1]), "lam": float(true_vec[7]), "lam_low": 0.72, "mu_low": float(true_vec[3]), "sig_low": 1.8,
        "mu_high": 33.5, "sig_high": 4.2, "beta_q": 1.1, "beta_q2": 1.8,
        "kappa": float(true_vec[4]), "mu_chi1": float(true_vec[5]), "sig_chi1": float(true_vec[6]),
        "mu_chi2": 0.14, "sig_chi2": 0.28,
    }
    # 12 perturbed ABH draws around truth mimicking real foreground marginalization uncertainty
    lo_b = np.array([1.5, 0.02, 40.0, 7.0, -1.0, -0.10, 0.04, 0.05])
    hi_b = np.array([5.5, 0.55, 88.0, 14.0, 6.0, 0.18, 0.25, 0.85])
    sig_b = np.array([0.22, 0.04, 3.0, 0.4, 0.5, 0.015, 0.015, 0.05])
    abh_vecs = [true_vec] + [np.clip(true_vec + rng.normal(0, sig_b), lo_b + 1e-3, hi_b - 1e-3) for _ in range(11)]

    N_EV = 257
    N_CAT = 50
    MC_INJ = 20.0
    SIG_INJ = 0.6

    fn_abh = lambda m1, q, c, z: sm.abh_pop12g_pdf(m1, q, c, z, true_abh, use_spin=True)
    fn_pbh = lambda m1, q, c, z: sm.pbh_pdf(m1, q, c, z, MC_INJ, SIG_INJ, spin_mode="zero", z_mode="early_2body", use_spin=True)

    results = {}
    ess_abh_rec, ess_pbh_rec = None, None
    for f_true in (0.00, 0.05, 0.15):
        n_pbh = int(round(f_true * N_EV))
        n_abh = N_EV - n_pbh
        cov90_sn, cov95_sn, f95_sn, fmed_sn, lnb_sn = [], [], [], [], []
        cov90_mc, cov95_mc, f95_mc, fmed_mc, lnb_mc = [], [], [], [], []
        for ic in range(N_CAT):
            pts, ess_a = sample_detected_pop(rng, n_abh, fn_abh, sel_pool)
            ess_abh_rec = ess_a
            if n_pbh > 0:
                p_pts, ess_p = sample_detected_pop(rng, n_pbh, fn_pbh, sel_pool)
                pts += p_pts
                ess_pbh_rec = ess_p
            mock_evs = [make_mock_gwosc_event(rng, *p, idx=j) for j, p in enumerate(pts)]
            for shape, c90, c95, u95, fm, lb in [
                ("split_normal", cov90_sn, cov95_sn, f95_sn, fmed_sn, lnb_sn),
                ("mc_corr", cov90_mc, cov95_mc, f95_mc, fmed_mc, lnb_mc),
            ]:
                evs = draw_event_samples(mock_evs, n_s=160, shape=shape, seed=100 + ic)
                cache = prepare_eval_cache(evs, sel_pool, m_min_fixed=5.0)
                r_abh = np.array([eval_abh_ratio_cached(cache, "pop1+2g", v)[0] for v in abh_vecs])
                pg = precompute_pbh_grid(evs, sel_pool, mc_grid, sig=SIG_INJ, spin_mode="zero", z_mode="early_2body")
                bd = marginal_pbh_bound(r_abh, pg)
                c90.append(int(bd["f_det_90"] >= f_true))
                c95.append(int(bd["f_det_95"] >= f_true))
                u95.append(bd["f_det_95"])
                fm.append(bd["f_det_med"])
                lb.append(bd["ln_B"])
        results[f"f_true_{f_true:.2f}"] = {
            "f_true": f_true,
            "n_cat": N_CAT,
            "mc_inj": MC_INJ,
            "split_normal": {
                "cov_90": round(float(np.mean(cov90_sn)), 3),
                "cov_95": round(float(np.mean(cov95_sn)), 3),
                "med_f_det_med": round(float(np.median(fmed_sn)), 4),
                "bias_med": round(float(np.median(fmed_sn) - f_true), 4),
                "med_f_det_95": round(float(np.median(f95_sn)), 4),
                "med_lnB": round(float(np.median(lnb_sn)), 2),
                "frac_lnB_gt_3": round(float(np.mean(np.array(lnb_sn) > 3.0)), 3),
            },
            "mc_corr": {
                "cov_90": round(float(np.mean(cov90_mc)), 3),
                "cov_95": round(float(np.mean(cov95_mc)), 3),
                "med_f_det_med": round(float(np.median(fmed_mc)), 4),
                "bias_med": round(float(np.median(fmed_mc) - f_true), 4),
                "med_f_det_95": round(float(np.median(f95_mc)), 4),
                "med_lnB": round(float(np.median(lnb_mc)), 2),
                "frac_lnB_gt_3": round(float(np.mean(np.array(lnb_mc) > 3.0)), 3),
            },
        }
        print(f"f_true={f_true:.2f} (50 mocks, n={N_EV}):")
        print(f"  split_normal: cov90={np.mean(cov90_sn):.2f}, cov95={np.mean(cov95_sn):.2f}, bias={np.median(fmed_sn)-f_true:+.4f}, med_f95={np.median(f95_sn):.4f}, med_lnB={np.median(lnb_sn):+.2f}")
        print(f"  mc_corr     : cov90={np.mean(cov90_mc):.2f}, cov95={np.mean(cov95_mc):.2f}, bias={np.median(fmed_mc)-f_true:+.4f}, med_f95={np.median(f95_mc):.4f}, med_lnB={np.median(lnb_mc):+.2f}")

    out = {"runtime_s": round(time.time() - t0, 1), "n_cat": N_CAT, "n_ev": N_EV,
           "mc_inj": MC_INJ, "sigma_inj": SIG_INJ,
           "true_vec": [round(float(v), 4) for v in true_vec],
           "ess_abh": round(float(ess_abh_rec or 0.0), 1),
           "ess_pbh": round(float(ess_pbh_rec or 0.0), 1),
           "results": results}
    with open(os.path.join(OUT_DIR, "mock_validation.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"DONE in {time.time() - t0:.1f} s -> work/PC-014743/mock_validation.json")


if __name__ == "__main__":
    main()
