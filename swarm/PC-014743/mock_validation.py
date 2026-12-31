"""Mock-catalog injection-recovery calibration for PC-014743 (with LVK PE-prior posteriors).

Generates N_CAT = 50 synthetic detected BBH catalogs (n = 257 events each, matching GWTC5)
at true f_det in {0.00, 0.05, 0.15} (PBH-zero, m_c=20 Msun, sigma=0.6, early_2body) on top
of the fitted pop1+2g foreground.

For each mock event, draws posterior samples UNDER THE EXACT LVK PE PRIOR:
  p(theta | d_i) propto L(d_i | theta) * pi_PE(m_1, q, chi_eff, z)
via exact Bayes' theorem importance resampling (weight w = pi_PE * |d(m1,q,chi,z)/d(ln Mc,q,chi,ln z)|
= pi_PE * m_1 * z from the correlated Gaussian likelihood in (ln M_c, q, chi_eff, ln z)).

Evaluates four recovery pipelines on every mock catalog so the PE-prior correction is directly
tested and separated from summary-projection error:
  1. full_pe_corrected   : unprojected mock PE samples WITH dividing by pi_PE
  2. full_pe_uncorrected : unprojected mock PE samples WITHOUT dividing by pi_PE
  3. split_normal        : projected GWOSC-style medians + 90% CIs (prior-consistent QMC) WITH dividing by pi_PE
  4. mc_corr             : projected correlated-(M_c, q) summary (prior-consistent QMC) WITH dividing by pi_PE
"""
from __future__ import annotations
from concurrent.futures import ProcessPoolExecutor
import json
import os
import time
import numpy as np

import selection_and_models as sm
from hierarchical_inference import (
    DEFAULT_A_MAX, DEFAULT_PE_PRIOR_MODE,
    draw_event_samples, build_selection_pool,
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


def make_mock_gwosc_event(rng, m1_t, q_t, chi_t, z_t, idx: int, n_pe: int = 256,
                          n_prop: int = 3500, a_max: float = DEFAULT_A_MAX):
    """Simulate a correlated LVK posterior drawn under the exact LVK 'cosmo' PE prior:
      p(theta | d_i) propto L(d_i | theta) * pi_PE(m_1, q, chi_eff, z)
    Returns (gwosc_summary_dict, (m1_s, q_s, chi_s, z_s), mock_pe_ess).
    """
    m2_t = m1_t * q_t
    mc_t = ((m1_t * m2_t) ** 0.6) / ((m1_t + m2_t) ** 0.2)
    s_lmc = rng.uniform(0.04, 0.09)
    s_q = rng.uniform(0.08, 0.17)
    s_chi = rng.uniform(0.07, 0.15)
    s_lz = rng.uniform(0.14, 0.28)

    # Correlated noisy maximum-likelihood realization around true parameters (q-chi_eff corr = +0.35)
    z_vec = rng.normal(0.0, 1.0, 4)
    lmc_c = np.log(mc_t) + s_lmc * z_vec[0]
    q_c = np.clip(q_t + s_q * (0.35 * z_vec[3] + np.sqrt(1.0 - 0.35 ** 2) * z_vec[1]), 0.10, 0.96)
    chi_c = np.clip(chi_t + s_chi * z_vec[3], -0.85, 0.85)
    lz_c = np.log(max(z_t, 0.02)) + s_lz * z_vec[2]

    # Importance-resample from Gaussian likelihood in u = (ln M_c, q, chi_eff, ln z)
    # with exact Jacobian |d(m1, q, chi, z) / d(ln M_c, q, chi, ln z)| = m1 * z
    chi_lim = float(a_max) - 1e-3
    zz = rng.normal(0.0, 1.0, (4, n_prop))
    lmc_p = lmc_c + s_lmc * zz[0]
    q_p = q_c + s_q * (0.35 * zz[3] + np.sqrt(1.0 - 0.35 ** 2) * zz[1])
    chi_p = chi_c + s_chi * zz[3]
    z_p = np.exp(lz_c + s_lz * zz[2])
    mc_p = np.exp(lmc_p)

    ok = (q_p > 0.05) & (q_p <= 1.0) & (np.abs(chi_p) < chi_lim) & (z_p > 0.002) & (z_p < 1.95)
    q_safe = np.clip(q_p, 0.05, 1.0)
    m1_p = np.where(ok, mc_p * ((1.0 + q_safe) ** 0.2) / (q_safe ** 0.6), 0.0)
    m2_p = m1_p * q_p
    ok &= (m1_p >= 1.5) & (m1_p <= 198.0) & (m2_p >= 1.0)
    if np.sum(ok) < 25:
        q_p = np.clip(q_p, 0.06, 0.999)
        chi_p = np.clip(chi_p, -chi_lim, chi_lim)
        z_p = np.clip(z_p, 0.005, 1.90)
        m1_p = np.clip(mc_p * ((1.0 + q_p) ** 0.2) / (q_p ** 0.6), 1.6, 195.0)
        m2_p = np.clip(m1_p * q_p, 1.0, m1_p)
        ok = np.ones(n_prop, dtype=bool)

    m1_v, q_v, chi_v, z_v = m1_p[ok], q_p[ok], chi_p[ok], z_p[ok]
    m2_v, mc_v = m2_p[ok], mc_p[ok]
    pi_v = sm.pe_prior_pdf(m1_v, q_v, chi_v, z_v, mode=DEFAULT_PE_PRIOR_MODE, a_max=a_max, use_spin=True)
    w = np.maximum(pi_v * (m1_v * z_v), 0.0)
    w_sum = float(np.sum(w))
    w = w / w_sum if w_sum > 0.0 else np.ones_like(w) / len(w)
    ess = float(1.0 / np.sum(w ** 2))
    idx_s = rng.choice(len(w), size=n_pe, replace=True, p=w)
    m1_s, q_s, chi_s, z_s = m1_v[idx_s], q_v[idx_s], chi_v[idx_s], z_v[idx_s]
    m2_s, mc_s = m2_v[idx_s], mc_v[idx_s]

    def pct(arr):
        p5, p50, p95 = np.percentile(arr, [5.0, 50.0, 95.0])
        return float(p50), float(p5 - p50), float(p95 - p50)

    m1m, m1l, m1h = pct(m1_s)
    m2m, m2l, m2h = pct(m2_s)
    mcm, mcl, mch = pct(mc_s)
    cm, cl, ch = pct(chi_s)
    zm, zl, zh = pct(z_s)
    summary = {
        "name": f"MOCK_{idx:03d}", "catalog": "MOCK", "gps": float(idx), "far": 0.01, "p_astro": 1.0, "snr": 12.0,
        "m1": m1m, "m1_lo": m1l, "m1_hi": m1h,
        "m2": m2m, "m2_lo": m2l, "m2_hi": m2h,
        "mc": mcm, "mc_lo": mcl, "mc_hi": mch,
        "chi": cm, "chi_lo": cl, "chi_hi": ch,
        "z": zm, "z_lo": zl, "z_hi": zh,
        "m_final": None,
    }
    return summary, (m1_s, q_s, chi_s, z_s), ess


def _eval_batch_worker(args: dict):
    """Run a batch of mock catalogs for one f_true value on a worker core."""
    f_true = args["f_true"]
    ic_list = args["ic_list"]
    true_vec = np.array(args["true_vec"])
    abh_vecs = [np.array(v) for v in args["abh_vecs"]]
    N_EV = args["n_ev"]
    MC_INJ = args["mc_inj"]
    SIG_INJ = args["sigma_inj"]
    N_PE = args["n_pe"]

    sel_pool = build_selection_pool("GWTC5", n_sel=16384, seed=999)
    mc_grid = np.geomspace(3.0, 80.0, 15)
    true_abh = {
        "alpha": float(true_vec[0]), "m_min": 5.0, "delta_m": 3.5, "m_max1": float(true_vec[2]),
        "f_2g": float(true_vec[1]), "lam": float(true_vec[7]), "lam_low": 0.72, "mu_low": float(true_vec[3]), "sig_low": 1.8,
        "mu_high": 33.5, "sig_high": 4.2, "beta_q": 1.1, "beta_q2": 1.8,
        "kappa": float(true_vec[4]), "mu_chi1": float(true_vec[5]), "sig_chi1": float(true_vec[6]),
        "mu_chi2": 0.14, "sig_chi2": 0.28,
    }
    fn_abh = lambda m1, q, c, z: sm.abh_pop12g_pdf(m1, q, c, z, true_abh, use_spin=True)
    fn_pbh = lambda m1, q, c, z: sm.pbh_pdf(m1, q, c, z, MC_INJ, SIG_INJ, spin_mode="zero", z_mode="early_2body", use_spin=True)

    n_pbh = int(round(f_true * N_EV))
    n_abh = N_EV - n_pbh

    keys = ("full_pe_corrected", "full_pe_uncorrected", "split_normal", "mc_corr")
    rec = {k: {"c90": [], "c95": [], "f95": [], "fmed": [], "lnb": []} for k in keys}
    pe_esses = []
    ess_abh_rec, ess_pbh_rec = 0.0, 0.0

    for ic in ic_list:
        rng = np.random.default_rng(77700 + int(round(f_true * 1000)) * 100 + ic)
        pts, ess_a = sample_detected_pop(rng, n_abh, fn_abh, sel_pool)
        ess_abh_rec = ess_a
        if n_pbh > 0:
            p_pts, ess_p = sample_detected_pop(rng, n_pbh, fn_pbh, sel_pool)
            pts += p_pts
            ess_pbh_rec = ess_p

        mock_evs = []
        m1_l, q_l, ch_l, z_l = [], [], [], []
        for j, p in enumerate(pts):
            su, (a, b, c, d), ess_pe = make_mock_gwosc_event(rng, *p, idx=j, n_pe=N_PE)
            mock_evs.append(su)
            m1_l.append(a); q_l.append(b); ch_l.append(c); z_l.append(d)
            pe_esses.append(ess_pe)

        evs_full = {
            "m1": np.array(m1_l), "q": np.array(q_l), "chi": np.array(ch_l), "z": np.array(z_l),
            "has_chi": np.ones(N_EV, dtype=bool), "n_ev": N_EV, "n_s": N_PE,
        }
        evs_sn = draw_event_samples(mock_evs, n_s=N_PE, shape="split_normal", seed=100 + ic)
        evs_mc = draw_event_samples(mock_evs, n_s=N_PE, shape="mc_corr", seed=100 + ic)

        for label, evs, pmode in (
            ("full_pe_corrected", evs_full, DEFAULT_PE_PRIOR_MODE),
            ("full_pe_uncorrected", evs_full, "none"),
            ("split_normal", evs_sn, DEFAULT_PE_PRIOR_MODE),
            ("mc_corr", evs_mc, DEFAULT_PE_PRIOR_MODE),
        ):
            cache = prepare_eval_cache(evs, sel_pool, m_min_fixed=5.0, pe_prior_mode=pmode)
            r_abh = np.array([eval_abh_ratio_cached(cache, "pop1+2g", v)[0] for v in abh_vecs])
            pg = precompute_pbh_grid(evs, sel_pool, mc_grid, sig=SIG_INJ, spin_mode="zero",
                                     z_mode="early_2body", pe_prior_mode=pmode)
            bd = marginal_pbh_bound(r_abh, pg)
            rec[label]["c90"].append(int(bd["f_det_90"] >= f_true))
            rec[label]["c95"].append(int(bd["f_det_95"] >= f_true))
            rec[label]["f95"].append(bd["f_det_95"])
            rec[label]["fmed"].append(bd["f_det_med"])
            rec[label]["lnb"].append(bd["ln_B"])

    return {"f_true": f_true, "rec": rec, "pe_esses": pe_esses, "ess_abh": ess_abh_rec, "ess_pbh": ess_pbh_rec}


def main():
    t0 = time.time()
    rng = np.random.default_rng(777)

    inf_path = os.path.join(OUT_DIR, "inference_results.json")
    if os.path.exists(inf_path):
        b = json.load(open(inf_path))["benchmarks"]["GWTC5_pop12g"]
        true_vec = np.array([
            b["alpha"], b["f_2g"], b["m_max1"], b.get("mu_low", 9.7),
            b["kappa"], b["mu_chi1"], b["sig_chi1"], b.get("lam", 0.14),
        ])
    else:
        true_vec = np.array([4.77, 0.137, 79.8, 9.65, 2.09, 0.012, 0.048, 0.14])

    lo_b = np.array([1.5, 0.02, 40.0, 7.0, -1.0, -0.10, 0.04, 0.05])
    hi_b = np.array([5.5, 0.55, 88.0, 14.0, 6.0, 0.18, 0.25, 0.85])
    sig_b = np.array([0.22, 0.025, 3.0, 0.4, 0.4, 0.012, 0.010, 0.04])
    abh_vecs = [true_vec] + [np.clip(true_vec + rng.normal(0, sig_b), lo_b + 1e-3, hi_b - 1e-3) for _ in range(11)]

    N_EV = 257
    N_CAT = 50
    MC_INJ = 20.0
    SIG_INJ = 0.6
    N_PE = 128

    jobs = []
    for f_true in (0.00, 0.05, 0.15):
        jobs.append({"f_true": f_true, "ic_list": list(range(0, N_CAT // 2)), "true_vec": true_vec.tolist(),
                     "abh_vecs": [v.tolist() for v in abh_vecs], "n_ev": N_EV, "mc_inj": MC_INJ, "sigma_inj": SIG_INJ, "n_pe": N_PE})
        jobs.append({"f_true": f_true, "ic_list": list(range(N_CAT // 2, N_CAT)), "true_vec": true_vec.tolist(),
                     "abh_vecs": [v.tolist() for v in abh_vecs], "n_ev": N_EV, "mc_inj": MC_INJ, "sigma_inj": SIG_INJ, "n_pe": N_PE})

    merged = {}
    all_pe_ess = []
    ess_abh_rec, ess_pbh_rec = 0.0, 0.0
    with ProcessPoolExecutor(max_workers=2) as ex:
        for res in ex.map(_eval_batch_worker, jobs):
            ft = res["f_true"]
            all_pe_ess.extend(res["pe_esses"])
            if res["ess_abh"] > 0:
                ess_abh_rec = res["ess_abh"]
            if res["ess_pbh"] > 0:
                ess_pbh_rec = res["ess_pbh"]
            if ft not in merged:
                merged[ft] = res["rec"]
            else:
                for k in merged[ft]:
                    for m in merged[ft][k]:
                        merged[ft][k][m].extend(res["rec"][k][m])

    results = {}
    for f_true in (0.00, 0.05, 0.15):
        entry = {"f_true": f_true, "n_cat": N_CAT, "mc_inj": MC_INJ}
        print(f"f_true={f_true:.2f} (50 mocks under LVK cosmo PE prior, n={N_EV}):", flush=True)
        for label in ("full_pe_corrected", "full_pe_uncorrected", "split_normal", "mc_corr"):
            r = merged[f_true][label]
            fmed = np.array(r["fmed"])
            f95 = np.array(r["f95"])
            lnb = np.array(r["lnb"])
            entry[label] = {
                "cov_90": round(float(np.mean(r["c90"])), 3),
                "cov_95": round(float(np.mean(r["c95"])), 3),
                "med_f_det_med": round(float(np.median(fmed)), 4),
                "bias_med": round(float(np.median(fmed) - f_true), 4),
                "med_f_det_95": round(float(np.median(f95)), 4),
                "med_lnB": round(float(np.median(lnb)), 2),
                "frac_lnB_gt_3": round(float(np.mean(lnb > 3.0)), 3),
            }
            e = entry[label]
            print(f"  {label:20s}: cov90={e['cov_90']:.2f}, cov95={e['cov_95']:.2f}, bias={e['bias_med']:+.4f}, med_f95={e['med_f_det_95']:.4f}, med_lnB={e['med_lnB']:+.2f}, FP(>3)={e['frac_lnB_gt_3']:.2f}", flush=True)
        results[f"f_true_{f_true:.2f}"] = entry

    out = {
        "runtime_s": round(time.time() - t0, 1),
        "pe_prior_mode": DEFAULT_PE_PRIOR_MODE,
        "a_max": DEFAULT_A_MAX,
        "n_cat": N_CAT,
        "n_ev": N_EV,
        "n_pe": N_PE,
        "mc_inj": MC_INJ,
        "sigma_inj": SIG_INJ,
        "true_vec": [round(float(v), 4) for v in true_vec],
        "ess_abh": round(float(ess_abh_rec), 1),
        "ess_pbh": round(float(ess_pbh_rec), 1),
        "mock_pe_ess_med": round(float(np.median(all_pe_ess)), 1),
        "mock_pe_ess_min": round(float(np.min(all_pe_ess)), 1),
        "results": results,
    }
    with open(os.path.join(OUT_DIR, "mock_validation.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"DONE in {time.time() - t0:.1f} s -> mock_validation.json", flush=True)


if __name__ == "__main__":
    main()
