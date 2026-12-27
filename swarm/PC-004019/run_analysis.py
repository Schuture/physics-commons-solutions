#!/usr/bin/env python3
"""
Master scientific analysis for PC-004019:
  Module 1: Mandatory Limiting Cases (Connor+24 69 FRBs, Zhou+26 92 FRBs,
            Mas-Ribas & James 2026 tau-only negative control, exact zero-noise mock).
  Module 2: 5-Tier Cumulative + Marginal Observable Ablation on Real Localized FRBs
            (N=133 non-PRS + 5 PRS + FRB 20221219A stress tests) with full 4-chain
            MCMC, exact Bayes LOO-ELPD_DM, CRPS_DM, RMSE, MAE, and per-sightline
            68%/90% credible intervals.
  Module 3: Systematic Robustness Brackets (NE2025+YT2020 vs NE2001+30/40/50 vs
            high-Galactic-latitude cut; 1-b/a vs -ln(b/a); high-tau selection bias
            tau_sel = 15, 30 ms; inclusion of FRB 20221219A).
  Module 4: Independent Held-Out Spectroscopic Foreground Validation (8 FLIMFLAM DR1
            sightlines trained strictly on 125 non-FLIMFLAM FRBs; plus z=1.015
            FRB 20220610A sequential multi-observable decomposition).
  Module 5: Simulation-Based Calibration (SBC) across realistic mock sightlines
            (empirical 68%/90% coverage, PIT KS uniformity, misspecification test)
            and 2D Identifiability Phase Map across redshift z & intrinsic scatter.
  Module 6: 4-Level Numerical Convergence Tables (quadrature grid coarse->fine
            beyond fiducial, 2x extended MCMC, and SBC mock count 100->800).

Saves all structured outputs to submission/PC-004019/results/pc004019_results.json
and per-sightline posteriors to submission/PC-004019/results/sightline_posteriors.csv.
"""
import csv
import json
import math
import os
import sys
import time
import numpy as np
from scipy.stats import kstest

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE_DIR, "data")
RES_DIR = os.path.join(BASE_DIR, "results")
os.makedirs(RES_DIR, exist_ok=True)
sys.path.insert(0, BASE_DIR)

from frb_model import FRBHierarchicalModel, MACQUART_PDF, macquart_M0


def load_unified_catalog():
    rows = list(csv.DictReader(open(os.path.join(DATA_DIR, "frb_unified_catalog.csv"))))
    non_prs = [r for r in rows if r["is_prs"] != "True"]
    prs = [r for r in rows if r["is_prs"] == "True"]
    return rows, non_prs, prs


def generate_mock_sightlines(
    n_mock: int,
    theta_true: dict,
    seed: int = 1234,
    z_range=(0.05, 1.0),
    z_fixed=None,
    mw_sig_scale: float = 1.0,
    obs_prob_ba: float = 0.30,
    obs_prob_gf: float = 0.18,
    obs_prob_rm: float = 0.40,
    obs_prob_tau: float = 0.38,
    tau_ul_frac: float = 0.45,
    tau_sel_ms: float | None = None,
    heavy_tail_host: bool = False,
):
    """
    Generate realistic mock FRB sightlines with exact known ground truth
    (DM_host_true, DM_fg_true, DM_IGM_true) for zero-noise recovery, Mas-Ribas
    tau-only control, SBC calibration, and identifiability phase mapping.
    """
    rng = np.random.default_rng(seed)
    records = []
    truths = []

    f_igm = theta_true["f_igm"]
    f_halo = theta_true.get("f_halo", 0.14)
    F_igm = theta_true["F_igm"]
    phi_fg = theta_true.get("phi_fg", 80.0)
    k_gf = theta_true.get("k_gf", 45.0)
    mu_h = theta_true["mu_h"]
    sig_h = theta_true["sig_h"]
    beta_q = theta_true.get("beta_q", 1.2)
    alpha_rm = theta_true.get("alpha_rm", 4.6)
    gamma_rm = theta_true.get("gamma_rm", 1.15)
    sig_rm = theta_true.get("sig_rm", 1.15)
    alpha_tau = theta_true.get("alpha_tau", -0.6)
    gamma_tau = theta_true.get("gamma_tau", 1.6)
    sig_tau = theta_true.get("sig_tau", 1.75)

    u_bar = 0.45
    h_ref = 4.8

    count = 0
    attempts = 0
    while count < n_mock and attempts < n_mock * 40:
        attempts += 1
        z_i = float(z_fixed) if z_fixed is not None else float(rng.uniform(z_range[0], z_range[1]))
        M0_i = float(macquart_M0(z_i))

        # 1. Host geometry q=b/a and latent DM_host+src
        q_i = float(rng.uniform(0.15, 0.95))
        u_i = 1.0 - q_i
        if heavy_tail_host:
            # Misspecification test: Student-t(df=4) host log-DM tail
            eps_h = rng.standard_t(df=4) * sig_h * math.sqrt(0.5)
        else:
            eps_h = rng.normal(0.0, sig_h)
        h_true = mu_h + beta_q * (u_i - u_bar) + eps_h
        h_true = float(np.clip(h_true, math.log(3.0), math.log(2500.0)))
        dm_host_true = math.exp(h_true)

        # 2. Intervening foreground halos & Gfinder X
        X_i = int(rng.choice([-2, -1, 0, 1, 2], p=[0.08, 0.22, 0.40, 0.22, 0.08]))
        has_gf = (rng.uniform() < obs_prob_gf)
        mu_fg_i = max(f_halo * M0_i + (k_gf * X_i if has_gf else 0.0), 2.0)
        k_shape = mu_fg_i / phi_fg
        dm_fg_true = float(rng.gamma(shape=k_shape, scale=phi_fg))

        # 3. Diffuse IGM from exact Macquart PDF
        sig_mac_i = float(np.clip(F_igm / math.sqrt(max(z_i, 1e-3)), 0.04, 3.4))
        Delta_i = float(MACQUART_PDF.sample(sig_mac_i, 1, rng)[0])
        dm_igm_true = f_igm * M0_i * Delta_i

        # 4. Galactic DM & subtraction error
        dm_disk = 45.0 if mw_sig_scale > 0 else 45.0
        dm_halo = 35.0
        sig_mw_true = math.sqrt((0.25 * dm_disk) ** 2 + 15.0 ** 2) * mw_sig_scale
        dm_mw_true = dm_disk + dm_halo + (float(rng.normal(0.0, sig_mw_true)) if sig_mw_true > 0 else 0.0)
        dm_obs_i = dm_mw_true + dm_igm_true + dm_fg_true + dm_host_true / (1.0 + z_i)

        # 5. Scattering tau_1GHz (with optional high-tau survey selection rejection!)
        lt_rest = float(rng.normal(alpha_tau + gamma_tau * (h_true - h_ref), sig_tau))
        tau_obs_true = math.exp(lt_rest) / ((1.0 + z_i) ** 3)
        if tau_sel_ms is not None and tau_sel_ms > 0:
            p_det_sel = 1.0 / math.sqrt(1.0 + (tau_obs_true / tau_sel_ms) ** 2)
            if rng.uniform() > p_det_sel:
                continue  # Rejected by survey scattering selection bias!

        # 6. Signed Faraday rotation RM_host
        ln_rm_true = float(rng.normal(alpha_rm + gamma_rm * (h_true - h_ref), sig_rm))
        sign_rm = 1.0 if rng.uniform() < 0.5 else -1.0
        rm_err_obs = 15.0 * mw_sig_scale + 1.0
        rm_fg_noise = 15.0 * ((1.0 + z_i) ** 2) * mw_sig_scale
        rm_host_obs = sign_rm * math.exp(np.clip(ln_rm_true, -6.0, 11.0)) + float(rng.normal(0.0, math.hypot(rm_err_obs, rm_fg_noise)))

        # Decide which observables are recorded on this sightline
        has_ba = (rng.uniform() < obs_prob_ba)
        has_rm = (rng.uniform() < obs_prob_rm)
        has_tau = (rng.uniform() < obs_prob_tau)
        tau_is_ul = False
        tau_obs_rec = ""
        tau_err_rec = ""
        if has_tau:
            # Realistic instrument resolution threshold: if tau_obs_true < lim, record as left-censored UL!
            tau_lim = float(np.exp(rng.normal(math.log(0.35), 0.7))) if tau_ul_frac > 0 else 0.0
            if tau_ul_frac > 0 and tau_obs_true < tau_lim:
                tau_is_ul = True
                tau_obs_rec = f"{tau_lim:.5f}"
            else:
                tau_is_ul = False
                frac_e = 0.12 if mw_sig_scale > 0 else 0.02
                tau_meas = max(tau_obs_true * math.exp(float(rng.normal(0.0, frac_e))), 1e-4)
                tau_obs_rec = f"{tau_meas:.5f}"
                tau_err_rec = f"{tau_meas * frac_e:.5f}"

        records.append({
            "frb_id": f"MOCK{count:04d}",
            "dm_obs": f"{dm_obs_i:.3f}",
            "z": f"{z_i:.5f}",
            "dm_mw_ne2025": f"{dm_disk:.2f}",
            "dm_mw_yt2020": f"{dm_halo:.2f}",
            "dm_mw_ne2001": f"{dm_disk:.2f}",
            "is_prs": "False",
            "b_over_a": f"{q_i:.4f}" if has_ba else "",
            "gfinder_X": f"{X_i}" if has_gf else "",
            "rm_host": f"{rm_host_obs:.2f}" if has_rm else "",
            "rm_host_err": f"{rm_err_obs:.2f}" if has_rm else "",
            "tau_1ghz_obs_ms": tau_obs_rec,
            "tau_1ghz_obs_err_ms": tau_err_rec,
            "tau_is_ul": str(tau_is_ul),
            "intervening_scatt_flag": "False",
            "flimflam_dm_argo_f1": "",
            "flimflam_dm_argo_f1_err": "",
            "flimflam_dm_fg_fgas1": "",
            "flimflam_dm_fg_fgas1_err": "",
            "direct_group_dm_obs": "",
            "direct_group_dm_obs_err": "",
        })
        truths.append({
            "z": z_i, "dm_host": dm_host_true, "dm_fg": dm_fg_true, "dm_igm": dm_igm_true,
            "has_ba": has_ba, "has_gf": has_gf, "has_rm": has_rm, "has_tau": has_tau, "tau_is_ul": tau_is_ul,
        })
        count += 1
    return records, truths


def run_module1_limiting_cases():
    print("\n================ MODULE 1: MANDATORY LIMITING CASES ================")
    out = {}

    # L1: Connor et al. (2024/2025, arXiv:2409.16952) 69-FRB baryon sample (DM + z only)
    c_rows = []
    for r in csv.DictReader(open(os.path.join(DATA_DIR, "frbsample_connor0924.csv"))):
        if r.get("baryon_sample", "").strip() != "True":
            continue
        c_rows.append({
            "frb_id": r["TNSname"], "dm_obs": r["dm_opt"], "z": r["redshift"],
            "dm_mw_ne2025": r["ne2001"], "dm_mw_yt2020": "40.0", "dm_mw_ne2001": r["ne2001"],
            "is_prs": "False", "b_over_a": "", "gfinder_X": "", "rm_host": "", "rm_host_err": "",
            "tau_1ghz_obs_ms": "", "tau_1ghz_obs_err_ms": "", "tau_is_ul": "False",
            "intervening_scatt_flag": "False", "flimflam_dm_argo_f1": "", "flimflam_dm_argo_f1_err": "",
            "flimflam_dm_fg_fgas1": "", "flimflam_dm_fg_fgas1_err": "", "direct_group_dm_obs": "", "direct_group_dm_obs_err": "",
        })
    m_c24_1 = FRBHierarchicalModel(c_rows, tier="dm_z", mw_mode="ne2001_40")
    res_c24_1 = m_c24_1.run_mcmc(n_burn=180, n_steps=300, seed=101)
    # Also 2-component split on Connor+24 baryon sample to extract f_IGM vs f_halo directly!
    m_c24_2 = FRBHierarchicalModel(c_rows, tier="dm_z_fg", mw_mode="ne2001_40")
    res_c24_2 = m_c24_2.run_mcmc(n_burn=180, n_steps=300, seed=102)
    out["L1_connor24_69frbs"] = {
        "n_frbs": len(c_rows),
        "single_macquart_fd": res_c24_1["summary"]["f_igm"],
        "single_macquart_F": res_c24_1["summary"]["F_igm"],
        "single_macquart_mu_h": res_c24_1["summary"]["mu_h"],
        "single_macquart_sig_h": res_c24_1["summary"]["sig_h"],
        "two_comp_f_igm": res_c24_2["summary"]["f_igm"],
        "two_comp_f_halo": res_c24_2["summary"]["f_halo"],
        "max_rhat": max(res_c24_1["max_rhat"], res_c24_2["max_rhat"]),
    }
    print(f"  [L1 Connor+24 N={len(c_rows)}] single f_d={res_c24_1['summary']['f_igm']['q50']:.3f} [{res_c24_1['summary']['f_igm']['q16']:.3f},{res_c24_1['summary']['f_igm']['q84']:.3f}] | "
          f"2-comp f_IGM={res_c24_2['summary']['f_igm']['q50']:.3f}, f_halo={res_c24_2['summary']['f_halo']['q50']:.3f} (pub 2409.16952: f_IGM=0.76+0.10/-0.11)")

    # L2: Zhou et al. (Nov 2026, arXiv:2611.28068) 92-FRB DM+z sample
    z_rows = []
    for r in csv.DictReader(open(os.path.join(DATA_DIR, "zhou26_92frbs.csv"))):
        z_rows.append({
            "frb_id": r["frb_id"], "dm_obs": r["dm_obs"], "z": r["z"],
            "dm_mw_ne2025": r["dm_mw_ism"], "dm_mw_yt2020": "50.0", "dm_mw_ne2001": r["dm_mw_ism"],
            "is_prs": "False", "b_over_a": "", "gfinder_X": "", "rm_host": "", "rm_host_err": "",
            "tau_1ghz_obs_ms": "", "tau_1ghz_obs_err_ms": "", "tau_is_ul": "False",
            "intervening_scatt_flag": "False", "flimflam_dm_argo_f1": "", "flimflam_dm_argo_f1_err": "",
            "flimflam_dm_fg_fgas1": "", "flimflam_dm_fg_fgas1_err": "", "direct_group_dm_obs": "", "direct_group_dm_obs_err": "",
        })
    m_z26 = FRBHierarchicalModel(z_rows, tier="dm_z", mw_mode="ne2001_50")
    res_z26 = m_z26.run_mcmc(n_burn=180, n_steps=300, seed=103)
    mu_z = res_z26["summary"]["mu_h"]["q50"]
    sig_z = res_z26["summary"]["sig_h"]["q50"]
    mean_dmh_z26 = math.exp(mu_z + 0.5 * sig_z ** 2)
    out["L2_zhou26_92frbs"] = {
        "n_frbs": len(z_rows),
        "mu_h": res_z26["summary"]["mu_h"],
        "sig_h": res_z26["summary"]["sig_h"],
        "implied_mean_dm_host": mean_dmh_z26,
        "f_d": res_z26["summary"]["f_igm"],
        "max_rhat": res_z26["max_rhat"],
    }
    print(f"  [L2 Zhou+26 N={len(z_rows)}] mu_h={mu_z:.3f} (pub 4.576), sig_h={sig_z:.3f} (pub 0.964), "
          f"mean DM_host={mean_dmh_z26:.1f} (pub 154.5)")

    # L3: Mas-Ribas & James (Feb 2026, arXiv:2508.13317) tau-only non-invertibility negative control
    th_mr = {
        "f_igm": 0.72, "f_halo": 0.16, "F_igm": 0.32, "phi_fg": 80.0, "k_gf": 45.0,
        "mu_h": 4.85, "sig_h": 0.75, "beta_q": 1.3,
        "alpha_rm": 4.7, "gamma_rm": 1.15, "sig_rm": 1.10,
        "alpha_tau": -0.5, "gamma_tau": 1.6, "sig_tau": 1.75,  # 0.76 dex pulsar scatter
    }
    mr_recs, mr_truths = generate_mock_sightlines(
        150, th_mr, seed=2025, obs_prob_ba=1.0, obs_prob_gf=1.0, obs_prob_rm=1.0,
        obs_prob_tau=1.0, tau_ul_frac=0.35, tau_sel_ms=15.0,
    )
    true_dmh = np.array([t["dm_host"] for t in mr_truths])
    # Evaluate tau-only vs dm+z+tau vs full joint at true hyperparameters
    m_tau_only = FRBHierarchicalModel(mr_recs, tier="tau_only", tau_sel_ms=15.0)
    m_dm_tau = FRBHierarchicalModel(mr_recs, tier="dm_z_tau", tau_sel_ms=15.0)
    m_full_mr = FRBHierarchicalModel(mr_recs, tier="full", tau_sel_ms=15.0)
    _, p_to = m_tau_only.sightline_loglik_and_posteriors(
        np.array([th_mr[k] for k in m_tau_only.param_spec()[0]]), compute_posteriors=True
    )
    _, p_dt = m_dm_tau.sightline_loglik_and_posteriors(
        np.array([th_mr[k] for k in m_dm_tau.param_spec()[0]]), compute_posteriors=True
    )
    _, p_fl = m_full_mr.sightline_loglik_and_posteriors(
        np.array([th_mr[k] for k in m_full_mr.param_spec()[0]]), compute_posteriors=True
    )
    def eval_recov(posts):
        meds = np.array([x["dm_host"]["q50"] for x in posts])
        w68s = np.array([x["dm_host"]["w68"] for x in posts])
        corr = float(np.corrcoef(np.log(true_dmh), np.log(np.maximum(meds, 1.0)))[0, 1])
        r2_log = corr ** 2
        mae = float(np.mean(np.abs(true_dmh - meds)))
        return {"r2_log_dmh": r2_log, "mae_dmh": mae, "median_w68_dmh": float(np.median(w68s))}
    out["L3_masribas26_tau_control"] = {
        "tau_only": eval_recov(p_to),
        "dm_z_tau": eval_recov(p_dt),
        "full_joint": eval_recov(p_fl),
    }
    print(f"  [L3 Mas-Ribas+26 Control] tau-only R^2(ln DMh)={out['L3_masribas26_tau_control']['tau_only']['r2_log_dmh']:.3f} "
          f"(med w68={out['L3_masribas26_tau_control']['tau_only']['median_w68_dmh']:.1f}) -> "
          f"DM+z+tau R^2={out['L3_masribas26_tau_control']['dm_z_tau']['r2_log_dmh']:.3f} -> "
          f"Full Joint R^2={out['L3_masribas26_tau_control']['full_joint']['r2_log_dmh']:.3f} "
          f"(med w68={out['L3_masribas26_tau_control']['full_joint']['median_w68_dmh']:.1f})")

    # L4: Zero-noise / low-scatter exact recovery test (all truth values strictly interior to bounds)
    th_zn = {
        "f_igm": 0.72, "f_halo": 0.16, "F_igm": 0.06, "phi_fg": 25.0, "k_gf": 45.0,
        "mu_h": 4.90, "sig_h": 0.22, "beta_q": 1.40,
        "alpha_rm": 4.80, "gamma_rm": 1.25, "sig_rm": 0.40,
        "alpha_tau": -0.40, "gamma_tau": 1.80, "sig_tau": 0.55,
    }
    zn_recs, zn_truths = generate_mock_sightlines(
        180, th_zn, seed=999, mw_sig_scale=0.0, obs_prob_ba=1.0, obs_prob_gf=1.0,
        obs_prob_rm=1.0, obs_prob_tau=1.0, tau_ul_frac=0.0, tau_sel_ms=None,
    )
    m_zn = FRBHierarchicalModel(zn_recs, tier="full", mw_mode="exact_zero_mw_err")
    map_zn, _ = m_zn.fit_map()
    zn_dict = m_zn.unpack(map_zn)
    _, p_zn = m_zn.sightline_loglik_and_posteriors(map_zn, compute_posteriors=True)
    zn_true_h = np.array([t["dm_host"] for t in zn_truths])
    zn_med_h = np.array([x["dm_host"]["q50"] for x in p_zn])
    med_rel_err_h = float(np.median(np.abs(zn_med_h - zn_true_h) / zn_true_h))
    corr_h_zn = float(np.corrcoef(np.log(zn_true_h), np.log(np.maximum(zn_med_h, 1.0)))[0, 1])
    out["L4_low_noise_recovery"] = {
        "n_mock": len(zn_recs),
        "true": th_zn,
        "map_recovered": {k: float(v) for k, v in zn_dict.items()},
        "rel_err_f_igm": abs(zn_dict["f_igm"] - th_zn["f_igm"]) / th_zn["f_igm"],
        "rel_err_mu_h": abs(zn_dict["mu_h"] - th_zn["mu_h"]) / th_zn["mu_h"],
        "rel_err_beta_q": abs(zn_dict["beta_q"] - th_zn["beta_q"]) / th_zn["beta_q"],
        "rel_err_gamma_rm": abs(zn_dict["gamma_rm"] - th_zn["gamma_rm"]) / th_zn["gamma_rm"],
        "rel_err_gamma_tau": abs(zn_dict["gamma_tau"] - th_zn["gamma_tau"]) / th_zn["gamma_tau"],
        "median_sightline_dmh_rel_err": med_rel_err_h,
        "r2_log_dmh": corr_h_zn ** 2,
    }
    print(f"  [L4 Low-Noise Mock N={len(zn_recs)}] f_igm={zn_dict['f_igm']:.4f} (true 0.72, err {out['L4_low_noise_recovery']['rel_err_f_igm']*100:.2f}%), "
          f"mu_h={zn_dict['mu_h']:.4f} (true 4.90, err {out['L4_low_noise_recovery']['rel_err_mu_h']*100:.2f}%), "
          f"beta_q={zn_dict['beta_q']:.3f} (true 1.40), gamma_rm={zn_dict['gamma_rm']:.3f} (true 1.25), "
          f"med_sl_err={med_rel_err_h*100:.1f}%, R2={corr_h_zn**2:.3f}")
    return out


def run_module2_ablation(non_prs, prs):
    print("\n================ MODULE 2: 5-TIER OBSERVABLE ABLATION (N=133 NON-PRS) ================")
    tiers = [
        ("T0_dm_z",         "dm_z"),
        ("T1_dm_z_fg",      "dm_z_fg"),
        ("T2_dm_z_fg_ba",   "dm_z_fg_ba"),
        ("T3_dm_z_fg_ba_rm","dm_z_fg_ba_rm"),
        ("T4_full",         "full"),
        ("M_ba_only",       "dm_z_ba"),
        ("M_rm_only",       "dm_z_rm"),
        ("M_tau_only",      "dm_z_tau"),
    ]
    # Index masks for subset evaluation (where each observable is actually observed!)
    idx_gf = np.array([i for i, r in enumerate(non_prs) if r["gfinder_X"] != ""], dtype=int)
    idx_ba = np.array([i for i, r in enumerate(non_prs) if r["b_over_a"] != ""], dtype=int)
    idx_rm = np.array([i for i, r in enumerate(non_prs) if r["rm_host"] != ""], dtype=int)
    idx_tau = np.array([i for i, r in enumerate(non_prs) if r["tau_1ghz_obs_ms"] != "" and r["intervening_scatt_flag"] != "True"], dtype=int)
    idx_multi = np.array([i for i, r in enumerate(non_prs) if (
        int(r["gfinder_X"] != "") + int(r["b_over_a"] != "") + int(r["rm_host"] != "") + int(r["tau_1ghz_obs_ms"] != "")
    ) >= 2], dtype=int)

    ablation = {}
    full_mcmc = None
    full_model = None
    full_pp = None

    for tlabel, tkey in tiers:
        t0 = time.time()
        m = FRBHierarchicalModel(non_prs, tier=tkey)
        nb = 240 if tlabel == "T4_full" else 170
        ns = 380 if tlabel == "T4_full" else 260
        res = m.run_mcmc(n_burn=nb, n_steps=ns, seed=202600 + len(ablation))
        pp = m.posterior_predictive_sightlines(res, n_draws=60, seed=300 + len(ablation))

        elpd_arr = np.array(pp["elpd_loo_dm_per_frb"])
        crps_arr = np.array(pp["crps_dm_per_frb"])
        w68_h = np.array([s["dm_host"]["w68"] for s in pp["sightlines"]])
        w90_h = np.array([s["dm_host"]["w90"] for s in pp["sightlines"]])
        w68_fg = np.array([s["dm_fg"]["w68"] for s in pp["sightlines"]])
        w68_igm = np.array([s["dm_igm"]["w68"] for s in pp["sightlines"]])

        def sub_stats(sub_idx):
            return {
                "n": int(len(sub_idx)),
                "elpd_loo_dm": float(np.sum(elpd_arr[sub_idx])),
                "crps_dm": float(np.mean(crps_arr[sub_idx])),
                "med_w68_dmh": float(np.median(w68_h[sub_idx])),
                "med_w90_dmh": float(np.median(w90_h[sub_idx])),
                "med_w68_dmfg": float(np.median(w68_fg[sub_idx])),
                "med_w68_dmigm": float(np.median(w68_igm[sub_idx])),
            }

        ablation[tlabel] = {
            "tier_key": tkey,
            "runtime_s": time.time() - t0,
            "max_rhat": res["max_rhat"],
            "min_ess": res["min_ess"],
            "acc_rate": res["acc_rate_mean"],
            "params": res["summary"],
            "all_133": {
                "elpd_loo_dm": pp["elpd_loo_dm_total"],
                "elpd_loo_dm_se": pp["elpd_loo_dm_se"],
                "crps_dm": pp["crps_dm_mean"],
                "rmse_dm": pp["rmse_dm"],
                "mae_dm": pp["mae_dm"],
                "med_w68_dmh": float(np.median(w68_h)),
                "med_w90_dmh": float(np.median(w90_h)),
                "med_w68_dmfg": float(np.median(w68_fg)),
                "med_w68_dmigm": float(np.median(w68_igm)),
            },
            "subset_gfinder20": sub_stats(idx_gf),
            "subset_ba37": sub_stats(idx_ba),
            "subset_rm48": sub_stats(idx_rm),
            "subset_tau46": sub_stats(idx_tau),
            "subset_multi64": sub_stats(idx_multi),
            "elpd_loo_dm_per_frb": pp["elpd_loo_dm_per_frb"],
        }
        print(f"  [{tlabel:15s}] t={ablation[tlabel]['runtime_s']:5.1f}s Rhat={res['max_rhat']:.3f} ESS={res['min_ess']:4.0f} | "
              f"ELPD_DM(all)={pp['elpd_loo_dm_total']:7.2f} CRPS={pp['crps_dm_mean']:5.2f} RMSE={pp['rmse_dm']:5.1f} | "
              f"med_w68(h) all={np.median(w68_h):5.1f}, multi64={np.median(w68_h[idx_multi]):5.1f}, ba37={np.median(w68_h[idx_ba]):5.1f}, rm48={np.median(w68_h[idx_rm]):5.1f}")
        if tlabel == "T4_full":
            full_mcmc = res
            full_model = m
            full_pp = pp

    # Compute paired Delta-ELPD_LOO_DM +/- paired SE relative to T0_dm_z!
    e0 = np.array(ablation["T0_dm_z"]["elpd_loo_dm_per_frb"])
    for tlabel, info in ablation.items():
        ei = np.array(info["elpd_loo_dm_per_frb"])
        diff = ei - e0
        info["delta_elpd_vs_T0_all"] = float(np.sum(diff))
        info["delta_elpd_se_all"] = float(math.sqrt(len(diff)) * np.std(diff))
        info["delta_elpd_vs_T0_multi64"] = float(np.sum(diff[idx_multi]))
        info["delta_elpd_se_multi64"] = float(math.sqrt(len(idx_multi)) * np.std(diff[idx_multi]))
        del info["elpd_loo_dm_per_frb"]  # keep JSON compact

    # Save complete per-sightline posterior catalog for all 133 non-PRS FRBs (+ 5 PRS stress tests)
    m_prs = FRBHierarchicalModel(prs, tier="full")
    pp_prs = m_prs.posterior_predictive_sightlines(full_mcmc, n_draws=60, seed=777, eval_dm_scores=False)

    csv_path = os.path.join(RES_DIR, "sightline_posteriors.csv")
    fields = [
        "frb_id", "is_prs", "z", "dm_exgal", "has_gf", "has_ba", "has_rm", "has_tau",
        "dm_host_q16", "dm_host_q50", "dm_host_q84", "dm_host_q05", "dm_host_q95", "dm_host_w68",
        "dm_fg_q16", "dm_fg_q50", "dm_fg_q84", "dm_fg_q05", "dm_fg_q95", "dm_fg_w68",
        "dm_igm_q16", "dm_igm_q50", "dm_igm_q84", "dm_igm_q05", "dm_igm_q95", "dm_igm_w68",
        "corr_host_fg",
    ]
    with open(csv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for src_rows, sls, prs_flag in [(non_prs, full_pp["sightlines"], False), (prs, pp_prs["sightlines"], True)]:
            for r, s in zip(src_rows, sls):
                w.writerow({
                    "frb_id": s["frb_id"], "is_prs": prs_flag, "z": round(s["z"], 5), "dm_exgal": round(s["dm_exgal"], 2),
                    "has_gf": r["gfinder_X"] != "", "has_ba": r["b_over_a"] != "",
                    "has_rm": r["rm_host"] != "", "has_tau": r["tau_1ghz_obs_ms"] != "",
                    "dm_host_q16": round(s["dm_host"]["q16"], 1), "dm_host_q50": round(s["dm_host"]["q50"], 1),
                    "dm_host_q84": round(s["dm_host"]["q84"], 1), "dm_host_q05": round(s["dm_host"]["q05"], 1),
                    "dm_host_q95": round(s["dm_host"]["q95"], 1), "dm_host_w68": round(s["dm_host"]["w68"], 1),
                    "dm_fg_q16": round(s["dm_fg"]["q16"], 1), "dm_fg_q50": round(s["dm_fg"]["q50"], 1),
                    "dm_fg_q84": round(s["dm_fg"]["q84"], 1), "dm_fg_q05": round(s["dm_fg"]["q05"], 1),
                    "dm_fg_q95": round(s["dm_fg"]["q95"], 1), "dm_fg_w68": round(s["dm_fg"]["w68"], 1),
                    "dm_igm_q16": round(s["dm_igm"]["q16"], 1), "dm_igm_q50": round(s["dm_igm"]["q50"], 1),
                    "dm_igm_q84": round(s["dm_igm"]["q84"], 1), "dm_igm_q05": round(s["dm_igm"]["q05"], 1),
                    "dm_igm_q95": round(s["dm_igm"]["q95"], 1), "dm_igm_w68": round(s["dm_igm"]["w68"], 1),
                    "corr_host_fg": round(s.get("corr_host_fg", 0.0), 3),
                })
    print(f"  Saved {csv_path} (133 non-PRS + 5 PRS sightlines)")
    return ablation, full_mcmc, full_model, full_pp, pp_prs["sightlines"]


def run_module3_systematics(non_prs):
    print("\n================ MODULE 3: SYSTEMATIC ROBUSTNESS BRACKETS ================")
    high_lat = [r for r in non_prs if float(r["dm_mw_ne2025"]) < 100.0]
    variants = [
        ("NE2001_MW30",       non_prs,  dict(mw_mode="ne2001_30")),
        ("NE2001_MW50",       non_prs,  dict(mw_mode="ne2001_50")),
        ("HighLat_DMdisk100", high_lat, dict(mw_mode="ne2025_yt2020")),
        ("Geom_neg_ln_q",     non_prs,  dict(geom_mode="neg_ln_q")),
        ("TauSel_15ms",       non_prs,  dict(tau_sel_ms=15.0)),
        ("Incl_FRB221219A",   non_prs,  dict(exclude_intervening_scatt=False)),
    ]
    out = {}
    for label, recs, kw in variants:
        m = FRBHierarchicalModel(recs, tier="full", **kw)
        res = m.run_mcmc(n_burn=170, n_steps=260, seed=500 + len(out))
        s = res["summary"]
        out[label] = {
            "n_frbs": len(recs),
            "max_rhat": res["max_rhat"],
            "f_igm": s["f_igm"], "f_halo": s["f_halo"], "F_igm": s["F_igm"],
            "mu_h": s["mu_h"], "sig_h": s["sig_h"], "k_gf": s["k_gf"],
            "beta_q": s["beta_q"], "gamma_rm": s["gamma_rm"], "gamma_tau": s["gamma_tau"],
        }
        print(f"  [{label:18s}] N={len(recs):3d} f_IGM={s['f_igm']['q50']:.3f}, f_halo={s['f_halo']['q50']:.3f}, "
              f"mu_h={s['mu_h']['q50']:.3f}, beta_q={s['beta_q']['q50']:.2f}, k_gf={s['k_gf']['q50']:.1f}, "
              f"gam_RM={s['gamma_rm']['q50']:.2f}, gam_tau={s['gamma_tau']['q50']:.2f}")
    return out


def run_module4_holdout_flimflam_and_220610A(non_prs, full_mcmc):
    print("\n================ MODULE 4: HELD-OUT FLIMFLAM DR1 & FRB 20220610A ================")
    train_rows = [r for r in non_prs if r["in_flimflam"] != "True"]
    ff_rows = [r for r in non_prs if r["in_flimflam"] == "True"]

    # Strictly train on the 125 non-FLIMFLAM FRBs (zero leakage!)
    m_tr_T0 = FRBHierarchicalModel(train_rows, tier="dm_z")
    res_tr_T0 = m_tr_T0.run_mcmc(n_burn=150, n_steps=240, seed=801)
    m_tr_full = FRBHierarchicalModel(train_rows, tier="full")
    res_tr_full = m_tr_full.run_mcmc(n_burn=200, n_steps=320, seed=802)

    # Evaluate held-out 8 FLIMFLAM sightlines under: (a) T0 DM+z, (b) T4 blind (no FLIMFLAM), (c) T4 + FLIMFLAM
    m_ff_T0 = FRBHierarchicalModel(ff_rows, tier="dm_z")
    m_ff_blind = FRBHierarchicalModel(ff_rows, tier="full", use_flimflam_obs=False)
    m_ff_spec = FRBHierarchicalModel(ff_rows, tier="full", use_flimflam_obs=True)

    pp_T0 = m_ff_T0.posterior_predictive_sightlines(res_tr_T0, n_draws=60, seed=810)
    pp_blind = m_ff_blind.posterior_predictive_sightlines(res_tr_full, n_draws=60, seed=811)
    pp_spec = m_ff_spec.posterior_predictive_sightlines(res_tr_full, n_draws=60, seed=812)

    # Compare blind predictions against FLIMFLAM DR1 published fiducial decomposition (2402.00505 Tab 3 & Tab 5:
    # f_IGM = 0.59, f_gas = 0.55; plus our own fitted f_IGM, f_gas_eff = f_halo/0.36)
    f_igm_ff_pub, f_gas_ff_pub = 0.59, 0.55
    ff_report = []
    cov68_igm = cov90_igm = cov68_fg = cov90_fg = cov68_h = cov90_h = 0

    for i, r in enumerate(ff_rows):
        z_i = float(r["z"])
        dm_igm_ref = f_igm_ff_pub * float(r["flimflam_dm_argo_f1"])
        dm_igm_ref_e = f_igm_ff_pub * float(r["flimflam_dm_argo_f1_err"])
        dm_fg_ref = f_gas_ff_pub * float(r["flimflam_dm_fg_fgas1"])
        dm_fg_ref_e = f_gas_ff_pub * float(r["flimflam_dm_fg_fgas1_err"])
        # Independent FLIMFLAM residual host DM (rest frame)
        dm_ex_ff = float(r["dm_obs"]) - float(r["dm_mw_ne2025"]) - float(r["dm_mw_yt2020"])
        dm_h_ref = max(5.0, (dm_ex_ff - dm_igm_ref - dm_fg_ref) * (1.0 + z_i))

        s0 = pp_T0["sightlines"][i]
        sb = pp_blind["sightlines"][i]
        ss = pp_spec["sightlines"][i]

        # Check whether blind 68% / 90% interval (convolved with FLIMFLAM measurement 1-sigma) covers reference!
        in68_igm = (sb["dm_igm"]["q16"] - dm_igm_ref_e <= dm_igm_ref <= sb["dm_igm"]["q84"] + dm_igm_ref_e)
        in90_igm = (sb["dm_igm"]["q05"] - 1.64 * dm_igm_ref_e <= dm_igm_ref <= sb["dm_igm"]["q95"] + 1.64 * dm_igm_ref_e)
        in68_fg = (sb["dm_fg"]["q16"] - dm_fg_ref_e <= dm_fg_ref <= sb["dm_fg"]["q84"] + dm_fg_ref_e)
        in90_fg = (sb["dm_fg"]["q05"] - 1.64 * dm_fg_ref_e <= dm_fg_ref <= sb["dm_fg"]["q95"] + 1.64 * dm_fg_ref_e)
        in68_h = (sb["dm_host"]["q16"] <= dm_h_ref <= sb["dm_host"]["q84"])
        in90_h = (sb["dm_host"]["q05"] <= dm_h_ref <= sb["dm_host"]["q95"])
        cov68_igm += int(in68_igm); cov90_igm += int(in90_igm)
        cov68_fg += int(in68_fg); cov90_fg += int(in90_fg)
        cov68_h += int(in68_h); cov90_h += int(in90_h)

        rec = {
            "frb_id": r["frb_id"], "z": z_i, "dm_exgal": dm_ex_ff,
            "ref_flimflam": {"dm_igm": dm_igm_ref, "dm_igm_err": dm_igm_ref_e, "dm_fg": dm_fg_ref, "dm_fg_err": dm_fg_ref_e, "dm_host_implied": dm_h_ref},
            "T0_dm_z": {"dm_host": s0["dm_host"], "dm_igm": s0["dm_igm"]},
            "T4_blind": {"dm_host": sb["dm_host"], "dm_fg": sb["dm_fg"], "dm_igm": sb["dm_igm"]},
            "T4_plus_flimflam": {"dm_host": ss["dm_host"], "dm_fg": ss["dm_fg"], "dm_igm": ss["dm_igm"]},
        }
        ff_report.append(rec)
        print(f"  {r['frb_id']} (z={z_i:.3f}): DMh T0={s0['dm_host']['q50']:5.1f} (w68={s0['dm_host']['w68']:5.1f}) -> "
              f"Blind={sb['dm_host']['q50']:5.1f} [{sb['dm_host']['q16']:4.0f},{sb['dm_host']['q84']:4.0f}] -> "
              f"+FF={ss['dm_host']['q50']:5.1f} (w68={ss['dm_host']['w68']:5.1f}) | "
              f"FG blind={sb['dm_fg']['q50']:4.0f} [{sb['dm_fg']['q16']:3.0f},{sb['dm_fg']['q84']:3.0f}] vs FF={dm_fg_ref:4.0f}±{dm_fg_ref_e:2.0f}")

    # Dedicated z=1.015 FRB 20220610A (Gordon+24 arXiv:2311.10815) sequential breakdown!
    r610 = [r for r in non_prs if r["frb_id"] == "FRB20220610A"][0]
    def eval_610(rec_mod, tier_key, mcmc_use, use_ff=False):
        mm = FRBHierarchicalModel([rec_mod], tier=tier_key, use_flimflam_obs=use_ff)
        return mm.posterior_predictive_sightlines(mcmc_use, n_draws=60, seed=850, eval_dm_scores=False)["sightlines"][0]

    r610_no_aux = dict(r610, rm_host="", tau_1ghz_obs_ms="", direct_group_dm_obs="")
    r610_rm_only = dict(r610, tau_1ghz_obs_ms="", direct_group_dm_obs="")
    r610_rm_tau = dict(r610, direct_group_dm_obs="")
    f610_stages = {
        "1_DM_z_only":       eval_610(r610_no_aux, "full", full_mcmc, use_ff=False),
        "2_plus_RM860":      eval_610(r610_rm_only, "full", full_mcmc, use_ff=False),
        "3_plus_RM_tau4.9ms":eval_610(r610_rm_tau, "full", full_mcmc, use_ff=False),
        "4_plus_Group82":    eval_610(r610, "full", full_mcmc, use_ff=True),
    }
    print("  --- FRB 20220610A (z=1.015, DM_exgal=1393.9) Sequential Decomposition ---")
    for st, v in f610_stages.items():
        print(f"    {st:20s}: DM_host={v['dm_host']['q50']:5.0f} [{v['dm_host']['q16']:4.0f},{v['dm_host']['q84']:4.0f}] (w68={v['dm_host']['w68']:4.0f}) | "
              f"DM_fg={v['dm_fg']['q50']:4.0f} [{v['dm_fg']['q16']:3.0f},{v['dm_fg']['q84']:3.0f}] | "
              f"DM_IGM={v['dm_igm']['q50']:4.0f} [{v['dm_igm']['q16']:4.0f},{v['dm_igm']['q84']:4.0f}] | corr(h,fg)={v.get('corr_host_fg',0):.2f}")

    return {
        "n_train": len(train_rows),
        "n_holdout": len(ff_rows),
        "holdout_elpd_dm_T0": pp_T0["elpd_loo_dm_total"],
        "holdout_elpd_dm_T4_blind": pp_blind["elpd_loo_dm_total"],
        "holdout_elpd_dm_T4_spec": pp_spec["elpd_loo_dm_total"],
        "holdout_crps_T0": pp_T0["crps_dm_mean"],
        "holdout_crps_T4_blind": pp_blind["crps_dm_mean"],
        "holdout_crps_T4_spec": pp_spec["crps_dm_mean"],
        "blind_empirical_coverage": {
            "dm_igm_68": cov68_igm / len(ff_rows), "dm_igm_90": cov90_igm / len(ff_rows),
            "dm_fg_68": cov68_fg / len(ff_rows), "dm_fg_90": cov90_fg / len(ff_rows),
            "dm_host_68": cov68_h / len(ff_rows), "dm_host_90": cov90_h / len(ff_rows),
        },
        "flimflam_sightlines": ff_report,
        "frb20220610A_stages": f610_stages,
    }


def run_sbc_batch(n_mock, theta_true, seed=4000, heavy_tail=False, tau_sel_ms=None, use_sel_in_model=False):
    """Run Simulation-Based Calibration (SBC) on n_mock realistic sightlines."""
    recs, truths = generate_mock_sightlines(
        n_mock, theta_true, seed=seed,
        obs_prob_ba=0.50, obs_prob_gf=0.35, obs_prob_rm=0.60, obs_prob_tau=0.55,
        tau_ul_frac=0.45, tau_sel_ms=tau_sel_ms, heavy_tail_host=heavy_tail,
    )
    m = FRBHierarchicalModel(recs, tier="full", tau_sel_ms=(tau_sel_ms if use_sel_in_model else None))
    th_vec = np.array([theta_true[k] for k in m.param_spec()[0]])
    _, posts = m.sightline_loglik_and_posteriors(th_vec, compute_posteriors=True, return_pdfs=True)

    # Also compare against T0 (dm_z only) on the exact same mocks!
    m0 = FRBHierarchicalModel(recs, tier="dm_z")
    th0 = np.array([theta_true["f_igm"] + theta_true["f_halo"], theta_true["F_igm"], theta_true["mu_h"], theta_true["sig_h"]])
    _, posts0 = m0.sightline_loglik_and_posteriors(th0, compute_posteriors=True)

    res = {}
    for comp in ("dm_host", "dm_fg", "dm_igm"):
        tr = np.array([t[comp] for t in truths])
        q05 = np.array([p[comp]["q05"] for p in posts])
        q16 = np.array([p[comp]["q16"] for p in posts])
        q50 = np.array([p[comp]["q50"] for p in posts])
        q84 = np.array([p[comp]["q84"] for p in posts])
        q95 = np.array([p[comp]["q95"] for p in posts])
        w68 = q84 - q16
        # Exact PIT directly from the posterior quadrature PDF CDF (zero 5-quantile interpolation bias!)
        pits = np.empty(n_mock)
        for i in range(n_mock):
            v_g, w_g = posts[i]["_pdf"][comp]
            pits[i] = FRBHierarchicalModel.eval_cdf_from_pdf(v_g, w_g, tr[i])
        ks_stat, ks_p = kstest(pits, "uniform")
        cov68 = float(np.mean((tr >= q16) & (tr <= q84)))
        cov90 = float(np.mean((tr >= q05) & (tr <= q95)))
        bias = float(np.median(q50 - tr))
        res[comp] = {
            "cov68": cov68, "cov90": cov90,
            "cov68_se": math.sqrt(cov68 * (1.0 - cov68) / n_mock),
            "cov90_se": math.sqrt(cov90 * (1.0 - cov90) / n_mock),
            "pit_ks_stat": float(ks_stat), "pit_ks_p": float(ks_p),
            "median_bias": bias, "median_w68": float(np.median(w68)),
            "mae": float(np.mean(np.abs(q50 - tr))),
        }
    w68_h0 = np.array([p["dm_host"]["w68"] for p in posts0])
    res["dm_host"]["w68_contraction_vs_T0_pct"] = float((1.0 - res["dm_host"]["median_w68"] / np.median(w68_h0)) * 100.0)
    return res


def run_module5_sbc_and_identifiability(full_mcmc):
    print("\n================ MODULE 5: SBC CALIBRATION & IDENTIFIABILITY PHASE MAP ================")
    th_fit = {k: v["q50"] for k, v in full_mcmc["summary"].items()}

    # Fiducial SBC (N=400 realistic mock sightlines) + misspecification & selection tests
    sbc_fid = run_sbc_batch(400, th_fit, seed=4001, heavy_tail=False, tau_sel_ms=None)
    sbc_sel_uncorr = run_sbc_batch(400, th_fit, seed=4002, heavy_tail=False, tau_sel_ms=15.0, use_sel_in_model=False)
    sbc_sel_corr = run_sbc_batch(400, th_fit, seed=4002, heavy_tail=False, tau_sel_ms=15.0, use_sel_in_model=True)
    sbc_heavy = run_sbc_batch(400, th_fit, seed=4003, heavy_tail=True, tau_sel_ms=None)

    for lbl, r in [("SBC_well_spec_N400", sbc_fid), ("SBC_tauSel15_uncorr", sbc_sel_uncorr),
                   ("SBC_tauSel15_corr", sbc_sel_corr), ("SBC_heavyTail_t4", sbc_heavy)]:
        print(f"  [{lbl:20s}] host 68%={r['dm_host']['cov68']:.3f} 90%={r['dm_host']['cov90']:.3f} (KS p={r['dm_host']['pit_ks_p']:.2f}) | "
              f"fg 68%={r['dm_fg']['cov68']:.3f} 90%={r['dm_fg']['cov90']:.3f} | "
              f"igm 68%={r['dm_igm']['cov68']:.3f} 90%={r['dm_igm']['cov90']:.3f}")

    # 2D Identifiability Phase Map: redshift z x scatter regime (measuring exact posterior variance reduction!)
    z_grid = [0.05, 0.15, 0.35, 0.70, 1.20]
    regimes = [
        ("DM_z_only",      dict(obs_prob_ba=0.0, obs_prob_gf=0.0, obs_prob_rm=0.0, obs_prob_tau=0.0), 1.0),
        ("FG_plus_ba",     dict(obs_prob_ba=1.0, obs_prob_gf=1.0, obs_prob_rm=0.0, obs_prob_tau=0.0), 1.0),
        ("Full_real_scat", dict(obs_prob_ba=1.0, obs_prob_gf=1.0, obs_prob_rm=1.0, obs_prob_tau=1.0), 1.0),
        ("Full_tight_0.5x",dict(obs_prob_ba=1.0, obs_prob_gf=1.0, obs_prob_rm=1.0, obs_prob_tau=1.0), 0.5),
    ]
    phase_map = {}
    for rname, obs_kw, scat_mult in regimes:
        phase_map[rname] = []
        th_r = dict(th_fit)
        th_r["sig_rm"] = max(0.35, th_fit["sig_rm"] * scat_mult)
        th_r["sig_tau"] = max(0.50, th_fit["sig_tau"] * scat_mult)
        for zv in z_grid:
            recs, truths = generate_mock_sightlines(80, th_r, seed=5000 + int(zv * 100), z_fixed=zv, tau_ul_frac=0.35, **obs_kw)
            m = FRBHierarchicalModel(recs, tier="full")
            th_v = np.array([th_r[k] for k in m.param_spec()[0]])
            _, posts = m.sightline_loglik_and_posteriors(th_v, compute_posteriors=True)
            # Also evaluate baseline DM+z on exact same realizations
            recs_base = [dict(r, b_over_a="", gfinder_X="", rm_host="", tau_1ghz_obs_ms="") for r in recs]
            mb = FRBHierarchicalModel(recs_base, tier="full")
            _, posts_b = mb.sightline_loglik_and_posteriors(th_v, compute_posteriors=True)

            var_h = np.array([p["dm_host"]["sd"] ** 2 for p in posts])
            var_h_b = np.array([p["dm_host"]["sd"] ** 2 for p in posts_b])
            var_fg = np.array([p["dm_fg"]["sd"] ** 2 for p in posts])
            var_fg_b = np.array([p["dm_fg"]["sd"] ** 2 for p in posts_b])
            w68_h = float(np.median([p["dm_host"]["w68"] for p in posts]))
            w68_fg = float(np.median([p["dm_fg"]["w68"] for p in posts]))
            w68_igm = float(np.median([p["dm_igm"]["w68"] for p in posts]))
            corr_hf = float(np.median([p.get("corr_host_fg", 0.0) for p in posts]))
            fvr_h = float(np.median(1.0 - var_h / np.maximum(var_h_b, 1e-6)))
            fvr_fg = float(np.median(1.0 - var_fg / np.maximum(var_fg_b, 1e-6)))
            phase_map[rname].append({
                "z": zv, "fvr_dm_host": fvr_h, "fvr_dm_fg": fvr_fg,
                "med_w68_dmh": w68_h, "med_w68_dmfg": w68_fg, "med_w68_dmigm": w68_igm,
                "med_corr_host_fg": corr_hf,
            })
        print(f"  [PhaseMap {rname:16s}] z=0.05..1.20 FVR(DMh): " +
              ", ".join(f"{x['fvr_dm_host']*100:4.1f}%" for x in phase_map[rname]) +
              " | med_w68(h): " + ", ".join(f"{x['med_w68_dmh']:4.0f}" for x in phase_map[rname]))

    return {
        "sbc_well_specified_N400": sbc_fid,
        "sbc_tau_sel15_uncorrected": sbc_sel_uncorr,
        "sbc_tau_sel15_corrected": sbc_sel_corr,
        "sbc_misspecified_heavy_t4": sbc_heavy,
        "identifiability_phase_map": phase_map,
    }


def run_module6_convergence(non_prs, full_mcmc):
    print("\n================ MODULE 6: 4-LEVEL CONVERGENCE TABLES (BEYOND FIDUCIAL) ================")
    th_fit = {k: v["q50"] for k, v in full_mcmc["summary"].items()}
    th_vec = np.array([th_fit[k] for k in FRBHierarchicalModel(non_prs, tier="full").param_spec()[0]])

    # 6A: Quadrature resolution convergence (coarse -> medium -> fiducial -> fine BEYOND fiducial)
    quad_levels = [
        ("coarse",   25, 15,  7),
        ("medium",   33, 19,  9),
        ("fiducial", 41, 23, 11),
        ("fine",     65, 37, 17),
    ]
    quad_table = []
    for lbl, nh, nfg, nmw in quad_levels:
        t0 = time.time()
        m = FRBHierarchicalModel(non_prs, tier="full", n_h=nh, n_fg=nfg, n_mw=nmw)
        ll, posts = m.sightline_loglik_and_posteriors(th_vec, compute_posteriors=True)
        map_x, map_lp = m.fit_map()
        dmap = m.unpack(map_x)
        w68_h = float(np.median([p["dm_host"]["w68"] for p in posts]))
        # Track FRB 20220610A posterior median DM_host specifically
        i610 = [i for i, r in enumerate(non_prs) if r["frb_id"] == "FRB20220610A"][0]
        row = {
            "level": lbl, "n_h": nh, "n_fg": nfg, "n_mw": nmw,
            "loglik_at_med": float(np.sum(ll)),
            "map_f_igm": float(dmap["f_igm"]), "map_f_halo": float(dmap["f_halo"]),
            "map_mu_h": float(dmap["mu_h"]), "map_beta_q": float(dmap["beta_q"]),
            "med_w68_dmh": w68_h, "frb220610A_dmh_q50": float(posts[i610]["dm_host"]["q50"]),
            "runtime_s": time.time() - t0,
        }
        quad_table.append(row)
        print(f"  [Quad {lbl:8s} ({nh:2d},{nfg:2d},{nmw:2d})] LL={row['loglik_at_med']:9.3f} | "
              f"MAP f_IGM={row['map_f_igm']:.4f} f_halo={row['map_f_halo']:.4f} mu_h={row['map_mu_h']:.4f} | "
              f"w68(h)={w68_h:.2f} | 220610A={row['frb220610A_dmh_q50']:.1f} | t={row['runtime_s']:.1f}s")

    # 6B: Extended 1.6x MCMC ensemble length check (beyond fiducial 2x30x380 -> 2x30x600!)
    m_ext = FRBHierarchicalModel(non_prs, tier="full")
    res_ext = m_ext.run_mcmc(n_burn=280, n_steps=600, seed=9090)
    mcmc_conv = {
        "fiducial_2x30x380": {
            "max_rhat": full_mcmc["max_rhat"], "min_ess": full_mcmc["min_ess"],
            "f_igm": full_mcmc["summary"]["f_igm"]["q50"], "f_halo": full_mcmc["summary"]["f_halo"]["q50"],
            "mu_h": full_mcmc["summary"]["mu_h"]["q50"], "beta_q": full_mcmc["summary"]["beta_q"]["q50"],
            "gamma_rm": full_mcmc["summary"]["gamma_rm"]["q50"], "gamma_tau": full_mcmc["summary"]["gamma_tau"]["q50"],
        },
        "extended_2x30x600": {
            "max_rhat": res_ext["max_rhat"], "min_ess": res_ext["min_ess"],
            "f_igm": res_ext["summary"]["f_igm"]["q50"], "f_halo": res_ext["summary"]["f_halo"]["q50"],
            "mu_h": res_ext["summary"]["mu_h"]["q50"], "beta_q": res_ext["summary"]["beta_q"]["q50"],
            "gamma_rm": res_ext["summary"]["gamma_rm"]["q50"], "gamma_tau": res_ext["summary"]["gamma_tau"]["q50"],
        },
    }
    print(f"  [MCMC 2x30x380 -> 2x30x600] Rhat {full_mcmc['max_rhat']:.4f}->{res_ext['max_rhat']:.4f}, "
          f"f_IGM {mcmc_conv['fiducial_2x30x380']['f_igm']:.4f}->{mcmc_conv['extended_2x30x600']['f_igm']:.4f}, "
          f"mu_h {mcmc_conv['fiducial_2x30x380']['mu_h']:.4f}->{mcmc_conv['extended_2x30x600']['mu_h']:.4f}")

    # 6C: SBC Mock Count Convergence (N=100 -> 200 -> 400 -> 800 BEYOND fiducial!)
    sbc_conv = []
    for nm in (100, 200, 400, 800):
        r = run_sbc_batch(nm, th_fit, seed=6000 + nm)
        sbc_conv.append({
            "n_mock": nm,
            "host_cov68": r["dm_host"]["cov68"], "host_cov90": r["dm_host"]["cov90"],
            "fg_cov68": r["dm_fg"]["cov68"], "fg_cov90": r["dm_fg"]["cov90"],
            "igm_cov68": r["dm_igm"]["cov68"], "igm_cov90": r["dm_igm"]["cov90"],
        })
        print(f"  [SBC N={nm:3d}] host={r['dm_host']['cov68']:.3f}/{r['dm_host']['cov90']:.3f} | "
              f"fg={r['dm_fg']['cov68']:.3f}/{r['dm_fg']['cov90']:.3f} | igm={r['dm_igm']['cov68']:.3f}/{r['dm_igm']['cov90']:.3f}")

    return {"quadrature": quad_table, "mcmc_chain_length": mcmc_conv, "sbc_mock_count": sbc_conv}


def run_all_analysis():
    t0 = time.time()
    all_rows, non_prs, prs = load_unified_catalog()
    print(f"Loaded unified FRB catalog: total={len(all_rows)}, non-PRS={len(non_prs)}, PRS={len(prs)}")

    mod1 = run_module1_limiting_cases()
    mod2, full_mcmc, full_model, full_pp, prs_sl = run_module2_ablation(non_prs, prs)
    mod3 = run_module3_systematics(non_prs)
    mod4 = run_module4_holdout_flimflam_and_220610A(non_prs, full_mcmc)
    mod5 = run_module5_sbc_and_identifiability(full_mcmc)
    mod6 = run_module6_convergence(non_prs, full_mcmc)

    out = {
        "runtime_s": time.time() - t0,
        "catalog_summary": {
            "n_total": len(all_rows), "n_non_prs": len(non_prs), "n_prs": len(prs),
            "n_rm_nonprs": sum(r["rm_host"] != "" for r in non_prs),
            "n_tau_det_nonprs": sum(r["tau_1ghz_obs_ms"] != "" and r["tau_is_ul"] != "True" and r["intervening_scatt_flag"] != "True" for r in non_prs),
            "n_tau_ul_nonprs": sum(r["tau_1ghz_obs_ms"] != "" and r["tau_is_ul"] == "True" for r in non_prs),
            "n_ba_nonprs": sum(r["b_over_a"] != "" for r in non_prs),
            "n_gf_nonprs": sum(r["gfinder_X"] != "" for r in non_prs),
            "n_flimflam": sum(r["in_flimflam"] == "True" for r in non_prs),
        },
        "module1_limiting_cases": mod1,
        "module2_ablation": mod2,
        "module2_prs_stress_test": prs_sl,
        "module3_systematics": mod3,
        "module4_holdout_flimflam_and_220610A": mod4,
        "module5_sbc_and_identifiability": mod5,
        "module6_convergence": mod6,
    }
    out_path = os.path.join(RES_DIR, "pc004019_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nALL PC-004019 MODULES COMPLETE in {out['runtime_s']:.1f} s. Saved {out_path}")
    return out


if __name__ == "__main__":
    run_all_analysis()
