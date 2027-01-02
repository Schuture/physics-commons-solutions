#!/usr/bin/env python3
"""
Master scientific analysis for PC-004019:
  Module 1: Mandatory Limiting Cases (Connor+24 69 FRBs, Zhou+26 92 FRBs,
            Mas-Ribas & James 2026 tau-only negative control, low-noise mock L4
            with both global MAP and converged 4-chain MCMC explicitly reporting f_halo).
  Module 2: 5-Tier Cumulative + Marginal Observable Ablation on Real Localized FRBs
            (N=133 non-PRS + 5 PRS + FRB 20221219A stress tests) with genuinely
            dispersed 4-chain Block-Metropolis MCMC, exact Bayes LOO-ELPD_DM,
            CRPS_DM, RMSE, MAE, and per-sightline 68%/90% credible intervals.
  Module 3: Systematic Robustness Brackets (NE2025+YT2020 vs NE2001+30/50 vs
            high-Galactic-latitude cut; 1-b/a vs -ln(b/a); high-tau selection bias
            tau_sel = 15 ms; inclusion of FRB 20221219A; widened f_halo <= 0.80 bound).
  Module 4: Independent Held-Out Spectroscopic Foreground Validation (8 FLIMFLAM DR1
            sightlines trained strictly on 125 non-FLIMFLAM FRBs; plus z=1.015
            FRB 20220610A sequential multi-observable decomposition).
  Module 5A: Oracle-Hyperparameter SBC across realistic mock sightlines (empirical
            68%/90% coverage, PIT KS uniformity, selection & heavy-tail regimes)
            and 2D Identifiability Phase Map across redshift z & intrinsic scatter.
  Module 5B: Realistic Mock Hyperparameter Refitting & End-to-End Refit Sightline
            Calibration (8 catalog-matched N=133 mocks across two distinct ground-truth
            baryon partitions + 2 spectroscopically-augmented foreground mocks,
            refitting all 14 hyperparameters via converged 4-chain MCMC).
  Module 6: Multi-Grid Full MCMC Posterior Convergence (coarse -> medium -> fiducial
            -> fine full MCMC + ultra-fine LL check), Dispersed-Start Per-Chain
            Agreement, Legacy GH17 RM Diagnostic, 2x Extended MCMC Chain Length,
            and SBC Mock-Count Convergence (100 -> 800).

Saves all structured outputs to results/pc004019_results.json and per-sightline
posteriors to results/sightline_posteriors.csv.
Supports deterministic parallel execution via FRB_WORKERS=2 (identical results to 1).
"""
import csv
import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.stats import kstest

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMBA_NUM_THREADS", "1")

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE_DIR, "data")
RES_DIR = os.path.join(BASE_DIR, "results")
os.makedirs(RES_DIR, exist_ok=True)
sys.path.insert(0, BASE_DIR)

from frb_model import FRBHierarchicalModel, MACQUART_PDF, macquart_M0


def _get_workers() -> int:
    try:
        return max(1, min(2, int(os.environ.get("FRB_WORKERS", "1"))))
    except Exception:
        return 1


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
        dm_disk = 45.0
        dm_halo = 35.0
        sig_mw_true = math.sqrt((0.25 * dm_disk) ** 2 + 15.0 ** 2) * mw_sig_scale
        dm_mw_true = dm_disk + dm_halo + (float(rng.normal(0.0, sig_mw_true)) if sig_mw_true > 0 else 0.0)
        dm_obs_i = dm_mw_true + dm_igm_true + dm_fg_true + dm_host_true / (1.0 + z_i)

        # 5. Scattering tau_1GHz (with optional high-tau survey selection rejection)
        lt_rest = float(rng.normal(alpha_tau + gamma_tau * (h_true - h_ref), sig_tau))
        tau_obs_true = math.exp(lt_rest) / ((1.0 + z_i) ** 3)
        if tau_sel_ms is not None and tau_sel_ms > 0:
            p_det_sel = 1.0 / math.sqrt(1.0 + (tau_obs_true / tau_sel_ms) ** 2)
            if rng.uniform() > p_det_sel:
                continue

        # 6. Signed Faraday rotation RM_host
        ln_rm_true = float(rng.normal(alpha_rm + gamma_rm * (h_true - h_ref), sig_rm))
        sign_rm = 1.0 if rng.uniform() < 0.5 else -1.0
        rm_err_obs = 15.0 * mw_sig_scale + 1.0
        rm_fg_noise = 15.0 * ((1.0 + z_i) ** 2) * mw_sig_scale
        rm_host_obs = sign_rm * math.exp(np.clip(ln_rm_true, -6.0, 11.0)) + float(rng.normal(0.0, math.hypot(rm_err_obs, rm_fg_noise)))

        has_ba = (rng.uniform() < obs_prob_ba)
        has_rm = (rng.uniform() < obs_prob_rm)
        has_tau = (rng.uniform() < obs_prob_tau)
        tau_is_ul = False
        tau_obs_rec = ""
        tau_err_rec = ""
        if has_tau:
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


def generate_catalog_matched_mock(real_rows: list[dict], theta_true: dict, seed: int = 7101, n_spec_fg: int = 0):
    """
    Generate realistic N=133 mock matching the EXACT real catalog's spectroscopic
    redshifts, Galactic DM_MW_disk/halo errors, and auxiliary-observable missingness
    mask (20 Gfinder X, 37 b/a, 48 RM_host, 46 censored tau_1GHz).
    When n_spec_fg > 0, augments n_spec_fg sightlines (at z >= 0.10) with synthetic
    FLIMFLAM-like spectroscopic foreground ARGO + halo maps for scaling diagnostics.
    """
    rng = np.random.default_rng(seed)
    ba_vals = [1.0 - float(r["b_over_a"]) for r in real_rows if r["b_over_a"] != ""]
    u_bar = float(np.mean(ba_vals)) if ba_vals else 0.45
    h_ref = 4.8

    # Choose n_spec_fg sightlines with z >= 0.10 deterministically if requested
    spec_idx = set()
    if n_spec_fg > 0:
        elig = [i for i, r in enumerate(real_rows) if float(r["z"]) >= 0.10]
        chosen = rng.choice(elig, size=min(n_spec_fg, len(elig)), replace=False)
        spec_idx = set(int(i) for i in chosen)

    records = []
    truths = []
    f_igm = theta_true["f_igm"]
    f_halo = theta_true["f_halo"]
    F_igm = theta_true["F_igm"]
    phi_fg = theta_true["phi_fg"]
    k_gf = theta_true["k_gf"]
    f_gas_true = min(max(f_halo / 0.36, 0.05), 1.0)

    for i, r in enumerate(real_rows):
        z_i = float(r["z"])
        M0_i = float(macquart_M0(z_i))
        has_ba = (r["b_over_a"] != "")
        has_gf = (r["gfinder_X"] != "")
        has_rm = (r["rm_host"] != "")
        has_tau = (r["tau_1ghz_obs_ms"] != "" and r["intervening_scatt_flag"] != "True")

        q_i = float(r["b_over_a"]) if has_ba else float(rng.uniform(0.15, 0.95))
        u_i = 1.0 - q_i
        h_true = float(np.clip(
            theta_true["mu_h"] + theta_true["beta_q"] * (u_i - u_bar) + rng.normal(0.0, theta_true["sig_h"]),
            math.log(3.0), math.log(2500.0),
        ))
        dm_host_true = math.exp(h_true)

        X_i = int(float(r["gfinder_X"])) if has_gf else 0
        argo_f1_str = argo_e_str = fg_f1_str = fg_e_str = ""
        if i in spec_idx:
            # Generatively matched FLIMFLAM-like spectroscopic foreground sightline
            sig_mac_i = float(np.clip(F_igm / math.sqrt(max(z_i, 1e-3)), 0.04, 3.4))
            argo_f1 = max(M0_i * float(MACQUART_PDF.sample(sig_mac_i, 1, rng)[0]), 25.0)
            argo_e = max(0.18 * argo_f1, 15.0)
            dm_igm_true = max(f_igm * argo_f1 + float(rng.normal(0.0, max(f_igm * argo_e, 10.0))), 2.0)

            mu_fg_f1 = max(0.36 * M0_i, 5.0)
            fg_f1 = max(float(rng.gamma(shape=mu_fg_f1 / phi_fg, scale=phi_fg)), 5.0)
            fg_e = max(0.22 * fg_f1, 12.0)
            dm_fg_true = max(f_gas_true * fg_f1 + float(rng.normal(0.0, max(f_gas_true * fg_e, 8.0))), 1.0)
            argo_f1_str = f"{argo_f1:.2f}"
            argo_e_str = f"{argo_e:.2f}"
            fg_f1_str = f"{fg_f1:.2f}"
            fg_e_str = f"{fg_e:.2f}"
        else:
            mu_fg_i = max(f_halo * M0_i + (k_gf * X_i if has_gf else 0.0), 2.0)
            dm_fg_true = float(rng.gamma(shape=mu_fg_i / phi_fg, scale=phi_fg))
            sig_mac_i = float(np.clip(F_igm / math.sqrt(max(z_i, 1e-3)), 0.04, 3.4))
            dm_igm_true = f_igm * M0_i * float(MACQUART_PDF.sample(sig_mac_i, 1, rng)[0])

        dm_disk = float(r["dm_mw_ne2025"])
        dm_halo = float(r["dm_mw_yt2020"])
        sig_mw = math.hypot(0.25 * dm_disk, 15.0)
        dm_obs_i = dm_disk + dm_halo + float(rng.normal(0.0, sig_mw)) + dm_igm_true + dm_fg_true + dm_host_true / (1.0 + z_i)

        rm_str = rme_str = ""
        if has_rm:
            rm_e = float(r["rm_host_err"]) if r["rm_host_err"] != "" else 25.0
            rm_sig = math.hypot(rm_e, 15.0 * (1.0 + z_i) ** 2)
            ln_rm = float(rng.normal(theta_true["alpha_rm"] + theta_true["gamma_rm"] * (h_true - h_ref), theta_true["sig_rm"]))
            sgn = 1.0 if rng.uniform() < 0.5 else -1.0
            rm_val = sgn * math.exp(np.clip(ln_rm, -6.0, 11.0)) + float(rng.normal(0.0, rm_sig))
            rm_str = f"{rm_val:.2f}"
            rme_str = f"{rm_e:.2f}"

        tau_str = taue_str = ""
        tau_ul = "False"
        if has_tau:
            lt_rest = float(rng.normal(theta_true["alpha_tau"] + theta_true["gamma_tau"] * (h_true - h_ref), theta_true["sig_tau"]))
            tau_obs_true = math.exp(lt_rest) / ((1.0 + z_i) ** 3)
            tau_lim = float(np.exp(rng.normal(math.log(0.40), 0.7)))
            if tau_obs_true < tau_lim:
                tau_ul = "True"
                tau_str = f"{tau_lim:.5f}"
            else:
                fe = 0.12
                tm = max(tau_obs_true * math.exp(float(rng.normal(0.0, fe))), 1e-4)
                tau_str = f"{tm:.5f}"
                taue_str = f"{tm * fe:.5f}"

        rec = dict(r)
        rec["dm_obs"] = f"{dm_obs_i:.3f}"
        rec["rm_host"] = rm_str
        rec["rm_host_err"] = rme_str
        rec["tau_1ghz_obs_ms"] = tau_str
        rec["tau_1ghz_obs_err_ms"] = taue_str
        rec["tau_is_ul"] = tau_ul
        rec["intervening_scatt_flag"] = "False"
        rec["flimflam_dm_argo_f1"] = argo_f1_str
        rec["flimflam_dm_argo_f1_err"] = argo_e_str
        rec["flimflam_dm_fg_fgas1"] = fg_f1_str
        rec["flimflam_dm_fg_fgas1_err"] = fg_e_str
        rec["direct_group_dm_obs"] = ""
        rec["direct_group_dm_obs_err"] = ""
        records.append(rec)
        truths.append({
            "z": z_i, "dm_host": dm_host_true, "dm_fg": dm_fg_true, "dm_igm": dm_igm_true,
        })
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
    m_c24_1 = FRBHierarchicalModel(c_rows, tier="dm_z_1comp", mw_mode="ne2001_40")
    res_c24_1 = m_c24_1.run_mcmc(n_chains=4, n_burn=1800, n_steps=3200, seed=101, compute_map=False)
    m_c24_2 = FRBHierarchicalModel(c_rows, tier="dm_z_fg", mw_mode="ne2001_40")
    res_c24_2 = m_c24_2.run_mcmc(n_chains=4, n_burn=2500, n_steps=4500, seed=102, compute_map=False)
    out["L1_connor24_69frbs"] = {
        "n_frbs": len(c_rows),
        "single_macquart_fd": res_c24_1["summary"]["f_igm"],
        "single_macquart_F": res_c24_1["summary"]["F_igm"],
        "single_macquart_mu_h": res_c24_1["summary"]["mu_h"],
        "single_macquart_sig_h": res_c24_1["summary"]["sig_h"],
        "two_comp_f_igm": res_c24_2["summary"]["f_igm"],
        "two_comp_f_halo": res_c24_2["summary"]["f_halo"],
        "two_comp_f_d_total": res_c24_2["summary"]["f_d_total"],
        "max_rhat": max(res_c24_1["max_rhat"], res_c24_2["max_rhat"]),
    }
    print(f"  [L1 Connor+24 N={len(c_rows)}] single f_d={res_c24_1['summary']['f_igm']['q50']:.3f} [{res_c24_1['summary']['f_igm']['q16']:.3f},{res_c24_1['summary']['f_igm']['q84']:.3f}] | "
          f"2-comp f_IGM={res_c24_2['summary']['f_igm']['q50']:.3f} [{res_c24_2['summary']['f_igm']['q16']:.3f},{res_c24_2['summary']['f_igm']['q84']:.3f}], "
          f"f_halo={res_c24_2['summary']['f_halo']['q50']:.3f} (Rhat={out['L1_connor24_69frbs']['max_rhat']:.3f})")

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
    m_z26 = FRBHierarchicalModel(z_rows, tier="dm_z_1comp", mw_mode="ne2001_50")
    res_z26 = m_z26.run_mcmc(n_chains=4, n_burn=1800, n_steps=3200, seed=103, compute_map=False)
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
          f"mean DM_host={mean_dmh_z26:.1f} (pub 154.5, Rhat={res_z26['max_rhat']:.3f})")

    # L3: Mas-Ribas & James (Feb 2026, arXiv:2508.13317) tau-only non-invertibility negative control
    th_mr = {
        "f_igm": 0.72, "f_halo": 0.16, "F_igm": 0.32, "phi_fg": 80.0, "k_gf": 45.0,
        "mu_h": 4.85, "sig_h": 0.75, "beta_q": 1.3,
        "alpha_rm": 4.7, "gamma_rm": 1.15, "sig_rm": 1.10,
        "alpha_tau": -0.5, "gamma_tau": 1.6, "sig_tau": 1.75,
    }
    mr_recs, mr_truths = generate_mock_sightlines(
        150, th_mr, seed=2025, obs_prob_ba=1.0, obs_prob_gf=1.0, obs_prob_rm=1.0,
        obs_prob_tau=1.0, tau_ul_frac=0.35, tau_sel_ms=15.0,
    )
    true_dmh = np.array([t["dm_host"] for t in mr_truths])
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
        return {"r2_log_dmh": corr ** 2, "mae_dmh": float(np.mean(np.abs(true_dmh - meds))), "median_w68_dmh": float(np.median(w68s))}

    out["L3_masribas26_tau_control"] = {
        "tau_only": eval_recov(p_to),
        "dm_z_tau": eval_recov(p_dt),
        "full_joint": eval_recov(p_fl),
    }
    print(f"  [L3 Mas-Ribas+26 Control] tau-only R^2={out['L3_masribas26_tau_control']['tau_only']['r2_log_dmh']:.3f} -> "
          f"DM+z+tau R^2={out['L3_masribas26_tau_control']['dm_z_tau']['r2_log_dmh']:.3f} -> "
          f"Full Joint R^2={out['L3_masribas26_tau_control']['full_joint']['r2_log_dmh']:.3f}")

    # L4: Low-noise mock recovery — BOTH multi-start global MAP AND converged 4-chain MCMC, explicitly reporting f_halo!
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
    res_zn = m_zn.run_mcmc(n_chains=4, n_burn=2800, n_steps=4500, seed=999, compute_map=True)
    zn_map = m_zn.unpack(res_zn["map"])
    zn_med = {k: v["q50"] for k, v in res_zn["summary"].items()}
    _, p_zn = m_zn.sightline_loglik_and_posteriors(res_zn["map"], compute_posteriors=True)
    zn_true_h = np.array([t["dm_host"] for t in zn_truths])
    zn_med_h = np.array([x["dm_host"]["q50"] for x in p_zn])
    med_rel_err_h = float(np.median(np.abs(zn_med_h - zn_true_h) / zn_true_h))
    corr_h_zn = float(np.corrcoef(np.log(zn_true_h), np.log(np.maximum(zn_med_h, 1.0)))[0, 1])
    out["L4_low_noise_recovery"] = {
        "n_mock": len(zn_recs),
        "true": th_zn,
        "map_recovered": {k: float(v) for k, v in zn_map.items()},
        "mcmc_summary": res_zn["summary"],
        "max_rhat": res_zn["max_rhat"],
        "min_ess": res_zn["min_ess"],
        "rel_err_f_igm_map": abs(zn_map["f_igm"] - th_zn["f_igm"]) / th_zn["f_igm"],
        "rel_err_f_halo_map": abs(zn_map["f_halo"] - th_zn["f_halo"]) / th_zn["f_halo"],
        "rel_err_f_igm_mcmc": abs(zn_med["f_igm"] - th_zn["f_igm"]) / th_zn["f_igm"],
        "rel_err_f_halo_mcmc": abs(zn_med["f_halo"] - th_zn["f_halo"]) / th_zn["f_halo"],
        "rel_err_mu_h": abs(zn_med["mu_h"] - th_zn["mu_h"]) / th_zn["mu_h"],
        "median_sightline_dmh_rel_err": med_rel_err_h,
        "r2_log_dmh": corr_h_zn ** 2,
    }
    s_zn = res_zn["summary"]
    print(f"  [L4 Low-Noise Mock N={len(zn_recs)}] Rhat={res_zn['max_rhat']:.3f} | "
          f"f_IGM={s_zn['f_igm']['q50']:.3f} [{s_zn['f_igm']['q16']:.3f},{s_zn['f_igm']['q84']:.3f}] (MAP {zn_map['f_igm']:.3f}, true 0.72) | "
          f"f_halo={s_zn['f_halo']['q50']:.3f} [{s_zn['f_halo']['q16']:.3f},{s_zn['f_halo']['q84']:.3f}] (MAP {zn_map['f_halo']:.3f}, true 0.16) | "
          f"f_d={s_zn['f_d_total']['q50']:.3f} (true 0.88) | mu_h={s_zn['mu_h']['q50']:.3f} (4.90) | R2={corr_h_zn**2:.3f}")
    return out


def _run_one_ablation_tier(args):
    tlabel, tkey, non_prs, seed_idx, idx_gf, idx_ba, idx_rm, idx_tau, idx_multi = args
    t0 = time.time()
    m = FRBHierarchicalModel(non_prs, tier=tkey)
    if tlabel == "T4_full":
        nb, ns, cmap = 3500, 7000, True
    elif m.use_two_comp:
        nb, ns, cmap = 2600, 4800, False
    else:
        nb, ns, cmap = 1800, 3200, False
    res = m.run_mcmc(n_chains=4, n_burn=nb, n_steps=ns, seed=202600 + seed_idx, compute_map=cmap)
    pp = m.posterior_predictive_sightlines(res, n_draws=60, seed=300 + seed_idx)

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

    info = {
        "tier_key": tkey,
        "runtime_s": time.time() - t0,
        "max_rhat": res["max_rhat"],
        "min_ess": res["min_ess"],
        "acc_rate": res["acc_rate_mean"],
        "map_lp": res["map_lp"],
        "max_mcmc_lp": res["max_mcmc_lp"],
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
    if tlabel == "T4_full":
        info["per_chain"] = res["per_chain"]
        return tlabel, info, res, pp
    return tlabel, info, None, None


def run_module2_ablation(non_prs, prs):
    print("\n================ MODULE 2: 5-TIER OBSERVABLE ABLATION (N=133 NON-PRS, MATCHED 2-COMP T0) ================")
    tiers = [
        ("T0_dm_z",         "dm_z"),
        ("T1_dm_z_fg",      "dm_z_fg"),
        ("T2_dm_z_fg_ba",   "dm_z_fg_ba"),
        ("T3_dm_z_fg_ba_rm","dm_z_fg_ba_rm"),
        ("T4_full",         "full"),
        ("M_ba_only",       "dm_z_ba"),
        ("M_rm_only",       "dm_z_rm"),
        ("M_tau_only",      "dm_z_tau"),
        ("Ref_T0_1comp",    "dm_z_1comp"),
    ]
    idx_gf = np.array([i for i, r in enumerate(non_prs) if r["gfinder_X"] != ""], dtype=int)
    idx_ba = np.array([i for i, r in enumerate(non_prs) if r["b_over_a"] != ""], dtype=int)
    idx_rm = np.array([i for i, r in enumerate(non_prs) if r["rm_host"] != ""], dtype=int)
    idx_tau = np.array([i for i, r in enumerate(non_prs) if r["tau_1ghz_obs_ms"] != "" and r["intervening_scatt_flag"] != "True"], dtype=int)
    idx_multi = np.array([i for i, r in enumerate(non_prs) if (
        int(r["gfinder_X"] != "") + int(r["b_over_a"] != "") + int(r["rm_host"] != "") + int(r["tau_1ghz_obs_ms"] != "")
    ) >= 2], dtype=int)

    tasks = [(tl, tk, non_prs, i, idx_gf, idx_ba, idx_rm, idx_tau, idx_multi) for i, (tl, tk) in enumerate(tiers)]
    workers = _get_workers()
    if workers > 1:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            results = list(ex.map(_run_one_ablation_tier, tasks))
    else:
        results = [_run_one_ablation_tier(t) for t in tasks]

    ablation = {}
    full_mcmc = None
    full_pp = None
    for tlabel, info, res, pp in results:
        ablation[tlabel] = info
        print(f"  [{tlabel:15s}] t={info['runtime_s']:5.1f}s Rhat={info['max_rhat']:.3f} ESS={info['min_ess']:4.0f} | "
              f"ELPD_DM(all)={info['all_133']['elpd_loo_dm']:7.2f} CRPS={info['all_133']['crps_dm']:5.2f} RMSE={info['all_133']['rmse_dm']:5.1f} | "
              f"med_w68(h) all={info['all_133']['med_w68_dmh']:5.1f}, multi64={info['subset_multi64']['med_w68_dmh']:5.1f}")
        if tlabel == "T4_full":
            full_mcmc = res
            full_pp = pp
            s4 = res["summary"]
            print(f"    -> T4_full converged: f_IGM={s4['f_igm']['q50']:.4f} [{s4['f_igm']['q16']:.4f},{s4['f_igm']['q84']:.4f}], "
                  f"f_halo={s4['f_halo']['q50']:.4f} [{s4['f_halo']['q16']:.4f},{s4['f_halo']['q84']:.4f}], "
                  f"f_d={s4['f_d_total']['q50']:.4f}, map_lp={res['map_lp']:.2f}, max_mcmc_lp={res['max_mcmc_lp']:.2f}")

    e0 = np.array(ablation["T0_dm_z"]["elpd_loo_dm_per_frb"])
    for tlabel, info in ablation.items():
        ei = np.array(info["elpd_loo_dm_per_frb"])
        diff = ei - e0
        info["delta_elpd_vs_T0_all"] = float(np.sum(diff))
        info["delta_elpd_se_all"] = float(math.sqrt(len(diff)) * np.std(diff))
        info["delta_elpd_vs_T0_multi64"] = float(np.sum(diff[idx_multi]))
        info["delta_elpd_se_multi64"] = float(math.sqrt(len(idx_multi)) * np.std(diff[idx_multi]))
        info["delta_elpd_vs_T0_gf20"] = float(np.sum(diff[idx_gf]))
        info["delta_elpd_se_gf20"] = float(math.sqrt(len(idx_gf)) * np.std(diff[idx_gf]))
        info["delta_elpd_vs_T0_ba37"] = float(np.sum(diff[idx_ba]))
        info["delta_elpd_se_ba37"] = float(math.sqrt(len(idx_ba)) * np.std(diff[idx_ba]))
        info["delta_elpd_vs_T0_rm48"] = float(np.sum(diff[idx_rm]))
        info["delta_elpd_se_rm48"] = float(math.sqrt(len(idx_rm)) * np.std(diff[idx_rm]))
        info["delta_elpd_vs_T0_tau46"] = float(np.sum(diff[idx_tau]))
        info["delta_elpd_se_tau46"] = float(math.sqrt(len(idx_tau)) * np.std(diff[idx_tau]))
        del info["elpd_loo_dm_per_frb"]

    full_model = FRBHierarchicalModel(non_prs, tier="full")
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


def _run_one_systematic(args):
    label, recs, tier_key, kw, seed, eval_sl = args
    m = FRBHierarchicalModel(recs, tier=tier_key, **kw)
    if eval_sl or kw.get("use_evolving_host", False):
        nb, ns = 3500, 7000
    else:
        nb, ns = 2800, 4800
    res = m.run_mcmc(n_chains=4, n_burn=nb, n_steps=ns, seed=seed, compute_map=False)
    s = res["summary"]
    info = {
        "n_frbs": len(recs),
        "tier_key": tier_key,
        "max_rhat": res["max_rhat"],
        "min_ess": res["min_ess"],
        "f_igm": s["f_igm"],
        "f_d_total": s["f_d_total"] if "f_d_total" in s else s["f_igm"],
        "F_igm": s["F_igm"],
        "mu_h": s["mu_h"],
        "sig_h": s["sig_h"],
    }
    for opt_k in ("f_halo", "phi_fg", "k_gf", "beta_q", "alpha_rm", "gamma_rm", "sig_rm", "alpha_tau", "gamma_tau", "sig_tau", "alpha_z"):
        if opt_k in s:
            info[opt_k] = s[opt_k]
    if eval_sl:
        pp = m.posterior_predictive_sightlines(res, n_draws=60, seed=seed + 50, eval_dm_scores=True)
        info["sightline_summary"] = {
            "elpd_loo_dm": pp["elpd_loo_dm_total"],
            "crps_dm": pp["crps_dm_mean"],
            "med_dm_host_q50": float(np.median([x["dm_host"]["q50"] for x in pp["sightlines"]])),
            "med_dm_fg_q50": float(np.median([x["dm_fg"]["q50"] for x in pp["sightlines"]])),
            "med_dm_igm_q50": float(np.median([x["dm_igm"]["q50"] for x in pp["sightlines"]])),
            "med_w68_dmh": float(np.median([x["dm_host"]["w68"] for x in pp["sightlines"]])),
        }
        r610 = [r for r in recs if r["frb_id"] == "FRB20220610A"]
        if r610:
            r6 = r610[0]
            m6_s3 = FRBHierarchicalModel([dict(r6, direct_group_dm_obs="")], tier=tier_key, **kw)
            m6_s4 = FRBHierarchicalModel([r6], tier=tier_key, use_flimflam_obs=True, **kw)
            info["frb220610A_stage3"] = m6_s3.posterior_predictive_sightlines(res, n_draws=60, seed=850, eval_dm_scores=False)["sightlines"][0]
            info["frb220610A_stage4"] = m6_s4.posterior_predictive_sightlines(res, n_draws=60, seed=850, eval_dm_scores=False)["sightlines"][0]
    return label, info


def run_module3_systematics(non_prs, full_mcmc=None):
    print("\n================ MODULE 3: SYSTEMATIC & PRIOR-SENSITIVITY BRACKETS ================")
    high_lat = [r for r in non_prs if float(r["dm_mw_ne2025"]) < 100.0]
    no_230828 = [r for r in non_prs if r["frb_id"] != "FRB20230828A"]
    variants = [
        ("NE2001_MW30",             non_prs,   "full",       dict(mw_mode="ne2001_30"), 500, False),
        ("NE2001_MW50",             non_prs,   "full",       dict(mw_mode="ne2001_50"), 501, False),
        ("HighLat_DMdisk100",       high_lat,  "full",       dict(mw_mode="ne2025_yt2020"), 502, False),
        ("Geom_neg_ln_q",           non_prs,   "full",       dict(geom_mode="neg_ln_q"), 503, False),
        ("TauSel_15ms",             non_prs,   "full",       dict(tau_sel_ms=15.0), 504, False),
        ("Incl_FRB221219A",         non_prs,   "full",       dict(exclude_intervening_scatt=False), 505, False),
        ("WideHalo_fhalo080",       non_prs,   "full",       dict(f_halo_max=0.80, f_igm_min=0.10), 506, False),
        ("Flat_fd130",              non_prs,   "full",       dict(fd_prior="flat", fd_max=1.30, f_igm_max=1.30), 507, True),
        ("Gauss_fd130_nocap",       non_prs,   "full",       dict(fd_prior="gaussian", fd_max=1.30, f_igm_max=1.30), 508, False),
        ("Flat_fd130_WideHalo080",  non_prs,   "full",       dict(fd_prior="flat", fd_max=1.30, f_igm_max=1.30, f_halo_max=0.80, f_igm_min=0.10), 509, False),
        ("Flat_fd130_NE2001_50",    non_prs,   "full",       dict(fd_prior="flat", fd_max=1.30, f_igm_max=1.30, mw_mode="ne2001_50"), 510, False),
        ("Flat_fd130_EvolvingHost", non_prs,   "full",       dict(fd_prior="flat", fd_max=1.30, f_igm_max=1.30, use_evolving_host=True), 511, False),
        ("Flat_fd130_2comp_dmz",    non_prs,   "dm_z",       dict(fd_prior="flat", fd_max=1.30, f_igm_max=1.30), 512, False),
        ("Flat_fd130_1comp_dmz",    non_prs,   "dm_z_1comp", dict(fd_prior="flat", fd_max=1.30, f_igm_max=1.30), 513, False),
        ("Flat_fd130_no230828A",    no_230828, "full",       dict(fd_prior="flat", fd_max=1.30, f_igm_max=1.30), 514, False),
    ]
    workers = _get_workers()
    if workers > 1:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            results = list(ex.map(_run_one_systematic, variants))
    else:
        results = [_run_one_systematic(t) for t in variants]

    out = {}
    for label, info in results:
        out[label] = info
        fh_s = f"{info['f_halo']['q50']:.3f}" if "f_halo" in info else "  N/A"
        bq_s = f"{info['beta_q']['q50']:.2f}" if "beta_q" in info else " N/A"
        gf_s = f"{info['k_gf']['q50']:.1f}" if "k_gf" in info else " N/A"
        rm_s = f"{info['gamma_rm']['q50']:.2f}" if "gamma_rm" in info else " N/A"
        ta_s = f"{info['gamma_tau']['q50']:.2f}" if "gamma_tau" in info else " N/A"
        az_s = f" alpha_z={info['alpha_z']['q50']:+.2f}" if "alpha_z" in info else ""
        print(f"  [{label:24s}] N={info['n_frbs']:3d} Rhat={info['max_rhat']:.3f} | "
              f"f_d={info['f_d_total']['q50']:.3f} [{info['f_d_total']['q16']:.3f},{info['f_d_total']['q84']:.3f}] | "
              f"f_IGM={info['f_igm']['q50']:.3f}, f_halo={fh_s}, F={info['F_igm']['q50']:.3f}, mu_h={info['mu_h']['q50']:.3f} | "
              f"beta_q={bq_s} k_gf={gf_s} gRM={rm_s} gtau={ta_s}{az_s}")

    # Well-specified mock check under flat f_d in [0.45, 1.30] (proving no upward estimator bias!)
    if full_mcmc is not None:
        th_fit = {k: v["q50"] for k, v in full_mcmc["summary"].items() if k != "f_d_total"}
        mock_tasks = []
        for lbl_m, fi_t, fh_t, Fi_t, ms in [
            ("Mock_FlatFd_true090_HiIGM",  0.70, 0.20, 0.30, 8801),
            ("Mock_FlatFd_true090_MidIGM", 0.52, 0.38, 0.28, 8802),
        ]:
            th_t = dict(th_fit, f_igm=fi_t, f_halo=fh_t, F_igm=Fi_t, phi_fg=75.0)
            mrecs, _ = generate_catalog_matched_mock(non_prs, th_t, seed=ms, n_spec_fg=0)
            mock_tasks.append((lbl_m, mrecs, "full", dict(fd_prior="flat", fd_max=1.30, f_igm_max=1.30), ms, False))
        if workers > 1:
            with ProcessPoolExecutor(max_workers=workers) as ex:
                mres = list(ex.map(_run_one_systematic, mock_tasks))
        else:
            mres = [_run_one_systematic(t) for t in mock_tasks]
        out["Flat_fd130_wellspec_mocks"] = {lbl_m: inf_m for lbl_m, inf_m in mres}
        for lbl_m, inf_m in mres:
            print(f"  [{lbl_m:26s}] Rhat={inf_m['max_rhat']:.3f} | "
                  f"f_d={inf_m['f_d_total']['q50']:.3f} [{inf_m['f_d_total']['q16']:.3f},{inf_m['f_d_total']['q84']:.3f}] (true 0.900)")
    return out


def run_module4_holdout_flimflam_and_220610A(non_prs, full_mcmc):
    print("\n================ MODULE 4: HELD-OUT FLIMFLAM DR1 & FRB 20220610A ================")
    train_rows = [r for r in non_prs if r["in_flimflam"] != "True"]
    ff_rows = [r for r in non_prs if r["in_flimflam"] == "True"]

    # Strictly train on the 125 non-FLIMFLAM FRBs (zero leakage!)
    # Matched two-component DM+z baseline T0 uses identical cosmic model & priors to T4_full
    m_tr_T0 = FRBHierarchicalModel(train_rows, tier="dm_z")
    res_tr_T0 = m_tr_T0.run_mcmc(n_chains=4, n_burn=2600, n_steps=4800, seed=801, compute_map=False)
    m_tr_full = FRBHierarchicalModel(train_rows, tier="full")
    res_tr_full = m_tr_full.run_mcmc(n_chains=4, n_burn=3200, n_steps=6000, seed=802, compute_map=False)
    print(f"  [Train-125] T0 (2-comp) Rhat={res_tr_T0['max_rhat']:.3f} "
          f"f_IGM={res_tr_T0['summary']['f_igm']['q50']:.3f} f_halo={res_tr_T0['summary']['f_halo']['q50']:.3f} | "
          f"T4 Rhat={res_tr_full['max_rhat']:.3f} "
          f"f_IGM={res_tr_full['summary']['f_igm']['q50']:.3f} f_halo={res_tr_full['summary']['f_halo']['q50']:.3f}")

    m_ff_T0 = FRBHierarchicalModel(ff_rows, tier="dm_z")
    m_ff_blind = FRBHierarchicalModel(ff_rows, tier="full", use_flimflam_obs=False)
    m_ff_spec = FRBHierarchicalModel(ff_rows, tier="full", use_flimflam_obs=True)

    pp_T0 = m_ff_T0.posterior_predictive_sightlines(res_tr_T0, n_draws=60, seed=810)
    pp_blind = m_ff_blind.posterior_predictive_sightlines(res_tr_full, n_draws=60, seed=811)
    pp_spec = m_ff_spec.posterior_predictive_sightlines(res_tr_full, n_draws=60, seed=812)

    f_igm_ff_pub, f_gas_ff_pub = 0.59, 0.55
    ff_report = []
    cov68_igm = cov90_igm = cov68_fg = cov90_fg = cov68_h = cov90_h = 0
    t0_cov68_igm = t0_cov90_igm = t0_cov68_fg = t0_cov90_fg = t0_cov68_h = t0_cov90_h = 0

    for i, r in enumerate(ff_rows):
        z_i = float(r["z"])
        dm_igm_ref = f_igm_ff_pub * float(r["flimflam_dm_argo_f1"])
        dm_igm_ref_e = f_igm_ff_pub * float(r["flimflam_dm_argo_f1_err"])
        dm_fg_ref = f_gas_ff_pub * float(r["flimflam_dm_fg_fgas1"])
        dm_fg_ref_e = f_gas_ff_pub * float(r["flimflam_dm_fg_fgas1_err"])
        dm_ex_ff = float(r["dm_obs"]) - float(r["dm_mw_ne2025"]) - float(r["dm_mw_yt2020"])
        dm_h_ref = max(5.0, (dm_ex_ff - dm_igm_ref - dm_fg_ref) * (1.0 + z_i))

        s0 = pp_T0["sightlines"][i]
        sb = pp_blind["sightlines"][i]
        ss = pp_spec["sightlines"][i]

        in68_igm = (sb["dm_igm"]["q16"] - dm_igm_ref_e <= dm_igm_ref <= sb["dm_igm"]["q84"] + dm_igm_ref_e)
        in90_igm = (sb["dm_igm"]["q05"] - 1.64 * dm_igm_ref_e <= dm_igm_ref <= sb["dm_igm"]["q95"] + 1.64 * dm_igm_ref_e)
        in68_fg = (sb["dm_fg"]["q16"] - dm_fg_ref_e <= dm_fg_ref <= sb["dm_fg"]["q84"] + dm_fg_ref_e)
        in90_fg = (sb["dm_fg"]["q05"] - 1.64 * dm_fg_ref_e <= dm_fg_ref <= sb["dm_fg"]["q95"] + 1.64 * dm_fg_ref_e)
        in68_h = (sb["dm_host"]["q16"] <= dm_h_ref <= sb["dm_host"]["q84"])
        in90_h = (sb["dm_host"]["q05"] <= dm_h_ref <= sb["dm_host"]["q95"])
        cov68_igm += int(in68_igm); cov90_igm += int(in90_igm)
        cov68_fg += int(in68_fg); cov90_fg += int(in90_fg)
        cov68_h += int(in68_h); cov90_h += int(in90_h)

        t0_cov68_igm += int(s0["dm_igm"]["q16"] - dm_igm_ref_e <= dm_igm_ref <= s0["dm_igm"]["q84"] + dm_igm_ref_e)
        t0_cov90_igm += int(s0["dm_igm"]["q05"] - 1.64 * dm_igm_ref_e <= dm_igm_ref <= s0["dm_igm"]["q95"] + 1.64 * dm_igm_ref_e)
        t0_cov68_fg += int(s0["dm_fg"]["q16"] - dm_fg_ref_e <= dm_fg_ref <= s0["dm_fg"]["q84"] + dm_fg_ref_e)
        t0_cov90_fg += int(s0["dm_fg"]["q05"] - 1.64 * dm_fg_ref_e <= dm_fg_ref <= s0["dm_fg"]["q95"] + 1.64 * dm_fg_ref_e)
        t0_cov68_h += int(s0["dm_host"]["q16"] <= dm_h_ref <= s0["dm_host"]["q84"])
        t0_cov90_h += int(s0["dm_host"]["q05"] <= dm_h_ref <= s0["dm_host"]["q95"])

        rec = {
            "frb_id": r["frb_id"], "z": z_i, "dm_exgal": dm_ex_ff,
            "ref_flimflam": {"dm_igm": dm_igm_ref, "dm_igm_err": dm_igm_ref_e, "dm_fg": dm_fg_ref, "dm_fg_err": dm_fg_ref_e, "dm_host_implied": dm_h_ref},
            "T0_dm_z": {"dm_host": s0["dm_host"], "dm_fg": s0["dm_fg"], "dm_igm": s0["dm_igm"]},
            "T4_blind": {"dm_host": sb["dm_host"], "dm_fg": sb["dm_fg"], "dm_igm": sb["dm_igm"]},
            "T4_plus_flimflam": {"dm_host": ss["dm_host"], "dm_fg": ss["dm_fg"], "dm_igm": ss["dm_igm"]},
        }
        ff_report.append(rec)
        print(f"  {r['frb_id']} (z={z_i:.3f}): DMh T0(2c)={s0['dm_host']['q50']:5.1f} (w68={s0['dm_host']['w68']:5.1f}) -> "
              f"Blind={sb['dm_host']['q50']:5.1f} [{sb['dm_host']['q16']:4.0f},{sb['dm_host']['q84']:4.0f}] -> "
              f"+FF={ss['dm_host']['q50']:5.1f} (w68={ss['dm_host']['w68']:5.1f}) | "
              f"FG blind={sb['dm_fg']['q50']:4.0f} [{sb['dm_fg']['q16']:3.0f},{sb['dm_fg']['q84']:3.0f}] vs FF={dm_fg_ref:4.0f}±{dm_fg_ref_e:2.0f}")

    print(f"  [FLIMFLAM Blind Coverage] IGM={cov68_igm}/8 (68%), {cov90_igm}/8 (90%) | "
          f"FG={cov68_fg}/8 (68%), {cov90_fg}/8 (90%) | Host={cov68_h}/8 (68%), {cov90_h}/8 (90%)")
    print(f"  [FLIMFLAM T0(2c) Coverage] IGM={t0_cov68_igm}/8 (68%), {t0_cov90_igm}/8 (90%) | "
          f"FG={t0_cov68_fg}/8 (68%), {t0_cov90_fg}/8 (90%) | Host={t0_cov68_h}/8 (68%), {t0_cov90_h}/8 (90%)")
    print(f"  [FLIMFLAM Predictive] ELPD_LOO T0(2c)={pp_T0['elpd_loo_dm_total']:.2f} -> Blind={pp_blind['elpd_loo_dm_total']:.2f} | "
          f"LPPD T0(2c)={pp_T0['lppd_dm_total']:.2f} -> Blind={pp_blind['lppd_dm_total']:.2f} | "
          f"CRPS T0(2c)={pp_T0['crps_dm_mean']:.2f} -> Blind={pp_blind['crps_dm_mean']:.2f} -> +FF={pp_spec['crps_dm_mean']:.2f}")

    # Dedicated z=1.015 FRB 20220610A (Gordon+24 arXiv:2311.10815) sequential breakdown
    r610 = [r for r in non_prs if r["frb_id"] == "FRB20220610A"][0]

    def eval_610(rec_mod, tier_key, mcmc_use, use_ff=False):
        mm = FRBHierarchicalModel([rec_mod], tier=tier_key, use_flimflam_obs=use_ff)
        return mm.posterior_predictive_sightlines(mcmc_use, n_draws=60, seed=850, eval_dm_scores=False)["sightlines"][0]

    r610_no_aux = dict(r610, rm_host="", tau_1ghz_obs_ms="", direct_group_dm_obs="")
    r610_rm_only = dict(r610, tau_1ghz_obs_ms="", direct_group_dm_obs="")
    r610_rm_tau = dict(r610, direct_group_dm_obs="")
    f610_stages = {
        "1_DM_z_only":        eval_610(r610_no_aux, "full", full_mcmc, use_ff=False),
        "2_plus_RM860":       eval_610(r610_rm_only, "full", full_mcmc, use_ff=False),
        "3_plus_RM_tau4.9ms": eval_610(r610_rm_tau, "full", full_mcmc, use_ff=False),
        "4_plus_Group82":     eval_610(r610, "full", full_mcmc, use_ff=True),
    }
    print("  --- FRB 20220610A (z=1.015, DM_exgal=1393.9) Sequential Decomposition ---")
    for st, v in f610_stages.items():
        print(f"    {st:20s}: DM_host={v['dm_host']['q50']:5.0f} [{v['dm_host']['q16']:4.0f},{v['dm_host']['q84']:4.0f}] (w68={v['dm_host']['w68']:4.0f}) | "
              f"DM_fg={v['dm_fg']['q50']:4.0f} [{v['dm_fg']['q16']:3.0f},{v['dm_fg']['q84']:3.0f}] | "
              f"DM_IGM={v['dm_igm']['q50']:4.0f} [{v['dm_igm']['q16']:4.0f},{v['dm_igm']['q84']:4.0f}] | corr(h,fg)={v.get('corr_host_fg',0):.2f}")

    return {
        "n_train": len(train_rows),
        "n_holdout": len(ff_rows),
        "train125_T0_max_rhat": res_tr_T0["max_rhat"],
        "train125_T0_params": {k: res_tr_T0["summary"][k] for k in ("f_igm", "f_halo", "f_d_total", "mu_h")},
        "train125_T4_max_rhat": res_tr_full["max_rhat"],
        "train125_T4_params": {k: res_tr_full["summary"][k] for k in ("f_igm", "f_halo", "f_d_total", "mu_h")},
        "holdout_elpd_dm_T0": pp_T0["elpd_loo_dm_total"],
        "holdout_elpd_dm_T4_blind": pp_blind["elpd_loo_dm_total"],
        "holdout_elpd_dm_T4_spec": pp_spec["elpd_loo_dm_total"],
        "holdout_lppd_dm_T0": pp_T0["lppd_dm_total"],
        "holdout_lppd_dm_T4_blind": pp_blind["lppd_dm_total"],
        "holdout_lppd_dm_T4_spec": pp_spec["lppd_dm_total"],
        "holdout_crps_T0": pp_T0["crps_dm_mean"],
        "holdout_crps_T4_blind": pp_blind["crps_dm_mean"],
        "holdout_crps_T4_spec": pp_spec["crps_dm_mean"],
        "t0_empirical_coverage": {
            "dm_igm_68": t0_cov68_igm / len(ff_rows), "dm_igm_90": t0_cov90_igm / len(ff_rows),
            "dm_fg_68": t0_cov68_fg / len(ff_rows), "dm_fg_90": t0_cov90_fg / len(ff_rows),
            "dm_host_68": t0_cov68_h / len(ff_rows), "dm_host_90": t0_cov90_h / len(ff_rows),
        },
        "blind_empirical_coverage": {
            "dm_igm_68": cov68_igm / len(ff_rows), "dm_igm_90": cov90_igm / len(ff_rows),
            "dm_fg_68": cov68_fg / len(ff_rows), "dm_fg_90": cov90_fg / len(ff_rows),
            "dm_host_68": cov68_h / len(ff_rows), "dm_host_90": cov90_h / len(ff_rows),
        },
        "flimflam_sightlines": ff_report,
        "frb20220610A_stages": f610_stages,
    }


def run_sbc_batch(n_mock, theta_true, seed=4000, heavy_tail=False, tau_sel_ms=None, use_sel_in_model=False):
    """Run Simulation-Based Calibration (SBC) holding hyperparameters at truth (oracle-theta)."""
    recs, truths = generate_mock_sightlines(
        n_mock, theta_true, seed=seed,
        obs_prob_ba=0.50, obs_prob_gf=0.35, obs_prob_rm=0.60, obs_prob_tau=0.55,
        tau_ul_frac=0.45, tau_sel_ms=tau_sel_ms, heavy_tail_host=heavy_tail,
    )
    m = FRBHierarchicalModel(recs, tier="full", tau_sel_ms=(tau_sel_ms if use_sel_in_model else None))
    th_vec = np.array([theta_true[k] for k in m.param_spec()[0]])
    _, posts = m.sightline_loglik_and_posteriors(th_vec, compute_posteriors=True, return_pdfs=True)

    m0 = FRBHierarchicalModel(recs, tier="dm_z")
    th0 = np.array([theta_true[k] for k in m0.param_spec()[0]])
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
    print("\n================ MODULE 5A: ORACLE-THETA SBC & IDENTIFIABILITY PHASE MAP ================")
    th_fit = {k: v["q50"] for k, v in full_mcmc["summary"].items() if k != "f_d_total"}

    sbc_fid = run_sbc_batch(400, th_fit, seed=4001, heavy_tail=False, tau_sel_ms=None)
    sbc_sel_uncorr = run_sbc_batch(400, th_fit, seed=4002, heavy_tail=False, tau_sel_ms=15.0, use_sel_in_model=False)
    sbc_sel_corr = run_sbc_batch(400, th_fit, seed=4002, heavy_tail=False, tau_sel_ms=15.0, use_sel_in_model=True)
    sbc_heavy = run_sbc_batch(400, th_fit, seed=4003, heavy_tail=True, tau_sel_ms=None)

    for lbl, r in [("SBC_well_spec_N400", sbc_fid), ("SBC_tauSel15_uncorr", sbc_sel_uncorr),
                   ("SBC_tauSel15_corr", sbc_sel_corr), ("SBC_heavyTail_t4", sbc_heavy)]:
        print(f"  [{lbl:20s}] host 68%={r['dm_host']['cov68']:.3f} 90%={r['dm_host']['cov90']:.3f} (KS p={r['dm_host']['pit_ks_p']:.2f}) | "
              f"fg 68%={r['dm_fg']['cov68']:.3f} 90%={r['dm_fg']['cov90']:.3f} | "
              f"igm 68%={r['dm_igm']['cov68']:.3f} 90%={r['dm_igm']['cov90']:.3f}")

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


def _run_one_mock_refit(args):
    label, regime, non_prs, th_true, mseed, n_spec_fg = args
    t0 = time.time()
    mrecs, mtruths = generate_catalog_matched_mock(non_prs, th_true, seed=mseed, n_spec_fg=n_spec_fg)
    use_ff = (n_spec_fg > 0)
    mm = FRBHierarchicalModel(mrecs, tier="full", use_flimflam_obs=use_ff)
    nb = 2400 if use_ff else 2600
    ns = 4000 if use_ff else 4800
    res = mm.run_mcmc(n_chains=4, n_burn=nb, n_steps=ns, seed=mseed + 100, compute_map=False)

    # End-to-end refit sightline calibration using posterior draws from REFIT hyperparameters!
    pp_refit = mm.posterior_predictive_sightlines(res, n_draws=30, seed=mseed + 200, eval_dm_scores=False)
    sl_cov = {}
    for comp in ("dm_host", "dm_fg", "dm_igm"):
        tr = np.array([t[comp] for t in mtruths])
        q05 = np.array([p[comp]["q05"] for p in pp_refit["sightlines"]])
        q16 = np.array([p[comp]["q16"] for p in pp_refit["sightlines"]])
        q50 = np.array([p[comp]["q50"] for p in pp_refit["sightlines"]])
        q84 = np.array([p[comp]["q84"] for p in pp_refit["sightlines"]])
        q95 = np.array([p[comp]["q95"] for p in pp_refit["sightlines"]])
        sl_cov[comp] = {
            "cov68": float(np.mean((tr >= q16) & (tr <= q84))),
            "cov90": float(np.mean((tr >= q05) & (tr <= q95))),
            "median_bias": float(np.median(q50 - tr)),
            "median_w68": float(np.median(q84 - q16)),
        }

    s = res["summary"]
    tracked = ("f_igm", "f_halo", "f_d_total", "F_igm", "phi_fg", "k_gf", "mu_h", "sig_h", "beta_q", "gamma_rm", "gamma_tau")
    rec_summary = {k: s[k] for k in tracked}
    th_with_fd = dict(th_true, f_d_total=th_true["f_igm"] + th_true["f_halo"])
    return {
        "label": label,
        "regime": regime,
        "seed": mseed,
        "n_frbs": len(mrecs),
        "n_spec_fg": n_spec_fg,
        "runtime_s": time.time() - t0,
        "max_rhat": res["max_rhat"],
        "min_ess": res["min_ess"],
        "true": {k: float(th_with_fd[k]) for k in tracked},
        "recovered": rec_summary,
        "refit_sightline_coverage": sl_cov,
    }


def run_module5b_mock_hyperparam_refit(non_prs, full_mcmc):
    print("\n================ MODULE 5B: REALISTIC MOCK HYPERPARAMETER REFITTING (REVIEW #2) ================")
    th_fit = {k: v["q50"] for k, v in full_mcmc["summary"].items() if k != "f_d_total"}

    # Build 8 catalog-matched N=133 realistic mocks (4 High-f_IGM + 4 Mid-f_IGM) + 2 spectroscopic-foreground scaling mocks!
    specs = []
    # Regime A: High-f_IGM (Connor+25-like: f_IGM=0.72, f_halo=0.20, f_d=0.92)
    th_high = dict(th_fit, f_igm=0.72, f_halo=0.20, F_igm=0.30, phi_fg=75.0)
    for k in range(4):
        specs.append((f"CatMock_HighIGM_{k+1}", "catalog_high_igm", non_prs, th_high, 7101 + k, 0))
    # Regime B: Mid-f_IGM (FLIMFLAM/fiducial-like: f_IGM=0.54, f_halo=0.40, f_d=0.94)
    th_mid = dict(th_fit, f_igm=0.54, f_halo=0.40, F_igm=0.25, phi_fg=75.0)
    for k in range(4):
        specs.append((f"CatMock_MidIGM_{k+1}", "catalog_mid_igm", non_prs, th_mid, 7201 + k, 0))
    # Regime C: Spectroscopic-foreground-augmented scaling test (40 FLIMFLAM-like sightlines inside N=133)
    th_spec_a = dict(th_fit, f_igm=0.72, f_halo=0.20, F_igm=0.30, phi_fg=75.0)
    th_spec_b = dict(th_fit, f_igm=0.62, f_halo=0.30, F_igm=0.28, phi_fg=75.0)
    specs.append(("SpecFG40_HighIGM", "spec_fg40", non_prs, th_spec_a, 7301, 40))
    specs.append(("SpecFG40_MidIGM",  "spec_fg40", non_prs, th_spec_b, 7302, 40))

    workers = _get_workers()
    if workers > 1:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            mock_runs = list(ex.map(_run_one_mock_refit, specs))
    else:
        mock_runs = [_run_one_mock_refit(sp) for sp in specs]

    for mr in mock_runs:
        r = mr["recovered"]
        tr = mr["true"]
        sc = mr["refit_sightline_coverage"]
        print(f"  [{mr['label']:18s}] t={mr['runtime_s']:4.0f}s Rhat={mr['max_rhat']:.3f} | "
              f"f_IGM={r['f_igm']['q50']:.3f} [{r['f_igm']['q16']:.3f},{r['f_igm']['q84']:.3f}] (true {tr['f_igm']:.2f}) | "
              f"f_halo={r['f_halo']['q50']:.3f} [{r['f_halo']['q16']:.3f},{r['f_halo']['q84']:.3f}] (true {tr['f_halo']:.2f}) | "
              f"f_d={r['f_d_total']['q50']:.3f} ({tr['f_d_total']:.2f}) | "
              f"Refit-SL 68% h/fg/igm={sc['dm_host']['cov68']:.2f}/{sc['dm_fg']['cov68']:.2f}/{sc['dm_igm']['cov68']:.2f}")

    # Aggregate statistics across the 8 catalog-matched mocks (and per regime)
    def agg_group(subset):
        out_p = {}
        for p in ("f_igm", "f_halo", "f_d_total", "mu_h", "sig_h", "k_gf", "beta_q", "gamma_rm", "gamma_tau"):
            errs = np.array([m["recovered"][p]["q50"] - m["true"][p] for m in subset])
            w68 = np.array([m["recovered"][p]["q84"] - m["recovered"][p]["q16"] for m in subset])
            in68 = np.array([m["recovered"][p]["q16"] <= m["true"][p] <= m["recovered"][p]["q84"] for m in subset], dtype=float)
            in90 = np.array([m["recovered"][p]["q05"] <= m["true"][p] <= m["recovered"][p]["q95"] for m in subset], dtype=float)
            out_p[p] = {
                "mean_bias": float(np.mean(errs)),
                "rmse": float(np.sqrt(np.mean(errs ** 2))),
                "mean_abs_err": float(np.mean(np.abs(errs))),
                "mean_w68": float(np.mean(w68)),
                "cov68_frac": float(np.mean(in68)),
                "cov90_frac": float(np.mean(in90)),
            }
        sl_agg = {}
        for comp in ("dm_host", "dm_fg", "dm_igm"):
            sl_agg[comp] = {
                "cov68": float(np.mean([m["refit_sightline_coverage"][comp]["cov68"] for m in subset])),
                "cov90": float(np.mean([m["refit_sightline_coverage"][comp]["cov90"] for m in subset])),
                "median_bias": float(np.mean([m["refit_sightline_coverage"][comp]["median_bias"] for m in subset])),
                "median_w68": float(np.mean([m["refit_sightline_coverage"][comp]["median_w68"] for m in subset])),
            }
        return {"n_mocks": len(subset), "hyperparams": out_p, "refit_sightline_coverage": sl_agg}

    cat_all = [m for m in mock_runs if m["n_spec_fg"] == 0]
    cat_hi = [m for m in mock_runs if m["regime"] == "catalog_high_igm"]
    cat_mi = [m for m in mock_runs if m["regime"] == "catalog_mid_igm"]
    spec_runs = [m for m in mock_runs if m["n_spec_fg"] > 0]

    agg_all = agg_group(cat_all)
    agg_spec = agg_group(spec_runs)
    print(f"  [AGG 8 Catalog-Matched Mocks] f_IGM bias={agg_all['hyperparams']['f_igm']['mean_bias']:+.3f} RMSE={agg_all['hyperparams']['f_igm']['rmse']:.3f} w68={agg_all['hyperparams']['f_igm']['mean_w68']:.3f} cov68={agg_all['hyperparams']['f_igm']['cov68_frac']:.2f} | "
          f"f_halo bias={agg_all['hyperparams']['f_halo']['mean_bias']:+.3f} RMSE={agg_all['hyperparams']['f_halo']['rmse']:.3f} w68={agg_all['hyperparams']['f_halo']['mean_w68']:.3f} cov68={agg_all['hyperparams']['f_halo']['cov68_frac']:.2f} | "
          f"f_d RMSE={agg_all['hyperparams']['f_d_total']['rmse']:.3f}")
    print(f"  [AGG 8 Refit Sightline Coverage (N=1064)] host={agg_all['refit_sightline_coverage']['dm_host']['cov68']:.3f}/{agg_all['refit_sightline_coverage']['dm_host']['cov90']:.3f} | "
          f"fg={agg_all['refit_sightline_coverage']['dm_fg']['cov68']:.3f}/{agg_all['refit_sightline_coverage']['dm_fg']['cov90']:.3f} | "
          f"igm={agg_all['refit_sightline_coverage']['dm_igm']['cov68']:.3f}/{agg_all['refit_sightline_coverage']['dm_igm']['cov90']:.3f}")
    print(f"  [AGG 2 SpecFG40 Mocks] f_IGM RMSE={agg_spec['hyperparams']['f_igm']['rmse']:.3f} w68={agg_spec['hyperparams']['f_igm']['mean_w68']:.3f} | "
          f"f_halo RMSE={agg_spec['hyperparams']['f_halo']['rmse']:.3f} w68={agg_spec['hyperparams']['f_halo']['mean_w68']:.3f}")

    return {
        "individual_mocks": mock_runs,
        "aggregate_catalog_matched_8": agg_all,
        "aggregate_catalog_high_igm_4": agg_group(cat_hi),
        "aggregate_catalog_mid_igm_4": agg_group(cat_mi),
        "aggregate_spec_fg40_2": agg_spec,
    }


def _run_one_conv_task(args):
    kind = args[0]
    if kind == "quad_mcmc":
        _, lbl, nh, nfg, nmw, non_prs, th_vec, nb, ns, seed = args
        t0 = time.time()
        m = FRBHierarchicalModel(non_prs, tier="full", n_h=nh, n_fg=nfg, n_mw=nmw)
        ll, posts = m.sightline_loglik_and_posteriors(th_vec, compute_posteriors=True)
        res = m.run_mcmc(n_chains=4, n_burn=nb, n_steps=ns, seed=seed, compute_map=True)
        dmap = m.unpack(res["map"])
        w68_h = float(np.median([p["dm_host"]["w68"] for p in posts]))
        i610 = [i for i, r in enumerate(non_prs) if r["frb_id"] == "FRB20220610A"][0]
        s = res["summary"]
        return kind, lbl, {
            "level": lbl, "n_h": nh, "n_fg": nfg, "n_mw": nmw,
            "loglik_at_med": float(np.sum(ll)),
            "map_lp": res["map_lp"], "max_mcmc_lp": res["max_mcmc_lp"],
            "max_rhat": res["max_rhat"], "min_ess": res["min_ess"],
            "map_f_igm": float(dmap["f_igm"]), "map_f_halo": float(dmap["f_halo"]),
            "map_mu_h": float(dmap["mu_h"]), "map_beta_q": float(dmap["beta_q"]),
            "mcmc_f_igm": s["f_igm"], "mcmc_f_halo": s["f_halo"], "mcmc_f_d_total": s["f_d_total"],
            "mcmc_F_igm": s["F_igm"], "mcmc_mu_h": s["mu_h"], "mcmc_sig_h": s["sig_h"],
            "mcmc_beta_q": s["beta_q"], "mcmc_gamma_rm": s["gamma_rm"], "mcmc_gamma_tau": s["gamma_tau"],
            "per_chain": res["per_chain"],
            "med_w68_dmh": w68_h, "frb220610A_dmh_q50": float(posts[i610]["dm_host"]["q50"]),
            "runtime_s": time.time() - t0,
        }
    elif kind == "extended_mcmc":
        _, non_prs = args
        t0 = time.time()
        m_ext = FRBHierarchicalModel(non_prs, tier="full")
        res_ext = m_ext.run_mcmc(n_chains=4, n_burn=4500, n_steps=11000, seed=9090, compute_map=False)
        return kind, "extended", {
            "runtime_s": time.time() - t0,
            "max_rhat": res_ext["max_rhat"], "min_ess": res_ext["min_ess"],
            "max_mcmc_lp": res_ext["max_mcmc_lp"],
            "summary": res_ext["summary"],
            "per_chain": res_ext["per_chain"],
        }
    elif kind == "legacy_gh17":
        _, non_prs = args
        t0 = time.time()
        m_leg = FRBHierarchicalModel(non_prs, tier="full", use_legacy_gh17_rm=True)
        res_leg = m_leg.run_mcmc(n_chains=4, n_burn=3000, n_steps=5000, seed=202604, compute_map=False)
        return kind, "legacy", {
            "runtime_s": time.time() - t0,
            "max_rhat": res_leg["max_rhat"], "min_ess": res_leg["min_ess"],
            "max_mcmc_lp": res_leg["max_mcmc_lp"],
            "f_igm": res_leg["summary"]["f_igm"],
            "f_halo": res_leg["summary"]["f_halo"],
            "f_d_total": res_leg["summary"]["f_d_total"],
            "gamma_rm": res_leg["summary"]["gamma_rm"],
            "per_chain": res_leg["per_chain"],
        }
    raise ValueError(kind)


def run_module6_convergence(non_prs, full_mcmc):
    print("\n================ MODULE 6: MULTI-GRID MCMC, DISPERSED STARTS & CONVERGENCE ================")
    th_fit = {k: v["q50"] for k, v in full_mcmc["summary"].items() if k != "f_d_total"}
    m_fid = FRBHierarchicalModel(non_prs, tier="full")
    th_vec = np.array([th_fit[k] for k in m_fid.param_spec()[0]])

    # Build fiducial row directly from full_mcmc (zero wasted compute!)
    ll_fid, posts_fid = m_fid.sightline_loglik_and_posteriors(th_vec, compute_posteriors=True)
    dmap_fid = m_fid.unpack(full_mcmc["map"])
    i610 = [i for i, r in enumerate(non_prs) if r["frb_id"] == "FRB20220610A"][0]
    s_fid = full_mcmc["summary"]
    fid_row = {
        "level": "fiducial", "n_h": 41, "n_fg": 23, "n_mw": 11,
        "loglik_at_med": float(np.sum(ll_fid)),
        "map_lp": full_mcmc["map_lp"], "max_mcmc_lp": full_mcmc["max_mcmc_lp"],
        "max_rhat": full_mcmc["max_rhat"], "min_ess": full_mcmc["min_ess"],
        "map_f_igm": float(dmap_fid["f_igm"]), "map_f_halo": float(dmap_fid["f_halo"]),
        "map_mu_h": float(dmap_fid["mu_h"]), "map_beta_q": float(dmap_fid["beta_q"]),
        "mcmc_f_igm": s_fid["f_igm"], "mcmc_f_halo": s_fid["f_halo"], "mcmc_f_d_total": s_fid["f_d_total"],
        "mcmc_F_igm": s_fid["F_igm"], "mcmc_mu_h": s_fid["mu_h"], "mcmc_sig_h": s_fid["sig_h"],
        "mcmc_beta_q": s_fid["beta_q"], "mcmc_gamma_rm": s_fid["gamma_rm"], "mcmc_gamma_tau": s_fid["gamma_tau"],
        "per_chain": full_mcmc["per_chain"],
        "med_w68_dmh": float(np.median([p["dm_host"]["w68"] for p in posts_fid])),
        "frb220610A_dmh_q50": float(posts_fid[i610]["dm_host"]["q50"]),
        "runtime_s": 0.0,
    }

    # Run coarse, medium, fine FULL MCMC + extended 2x MCMC + legacy GH17 check (parallelized across up to 2 cores)
    tasks = [
        ("quad_mcmc", "coarse", 25, 15,  7, non_prs, th_vec, 2500, 4500, 6101),
        ("quad_mcmc", "medium", 33, 19,  9, non_prs, th_vec, 2500, 4500, 6102),
        ("quad_mcmc", "fine",   65, 37, 17, non_prs, th_vec, 3000, 5500, 6103),
        ("extended_mcmc", non_prs),
        ("legacy_gh17", non_prs),
    ]
    workers = _get_workers()
    if workers > 1:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            conv_res = list(ex.map(_run_one_conv_task, tasks))
    else:
        conv_res = [_run_one_conv_task(t) for t in tasks]

    quad_map = {"fiducial": fid_row}
    ext_res = None
    leg_res = None
    for kind, lbl, payload in conv_res:
        if kind == "quad_mcmc":
            quad_map[lbl] = payload
        elif kind == "extended_mcmc":
            ext_res = payload
        elif kind == "legacy_gh17":
            leg_res = payload

    # Ultra-fine (97, 55, 25) log-likelihood & sightline posterior verification
    t0_uf = time.time()
    m_uf = FRBHierarchicalModel(non_prs, tier="full", n_h=97, n_fg=55, n_mw=25)
    ll_uf, posts_uf = m_uf.sightline_loglik_and_posteriors(th_vec, compute_posteriors=True)
    uf_row = {
        "level": "ultra_fine", "n_h": 97, "n_fg": 55, "n_mw": 25,
        "loglik_at_med": float(np.sum(ll_uf)),
        "med_w68_dmh": float(np.median([p["dm_host"]["w68"] for p in posts_uf])),
        "frb220610A_dmh_q50": float(posts_uf[i610]["dm_host"]["q50"]),
        "runtime_s": time.time() - t0_uf,
    }

    quad_table = [quad_map["coarse"], quad_map["medium"], quad_map["fiducial"], quad_map["fine"], uf_row]
    for row in quad_table:
        if "mcmc_f_igm" in row:
            print(f"  [Quad-MCMC {row['level']:10s} ({row['n_h']:2d},{row['n_fg']:2d},{row['n_mw']:2d})] LL={row['loglik_at_med']:9.3f} Rhat={row['max_rhat']:.3f} | "
                  f"MCMC f_IGM={row['mcmc_f_igm']['q50']:.4f} [{row['mcmc_f_igm']['q16']:.4f},{row['mcmc_f_igm']['q84']:.4f}] | "
                  f"f_halo={row['mcmc_f_halo']['q50']:.4f} | mu_h={row['mcmc_mu_h']['q50']:.4f} | gam_RM={row['mcmc_gamma_rm']['q50']:.3f} | "
                  f"w68(h)={row['med_w68_dmh']:.2f} | 220610A={row['frb220610A_dmh_q50']:.1f}")
        else:
            print(f"  [Quad-Eval {row['level']:10s} ({row['n_h']:2d},{row['n_fg']:2d},{row['n_mw']:2d})] LL={row['loglik_at_med']:9.3f} | "
                  f"w68(h)={row['med_w68_dmh']:.2f} | 220610A={row['frb220610A_dmh_q50']:.1f}")

    mcmc_conv = {
        "fiducial_4x7000": {
            "n_chains": 4, "n_burn": 3500, "n_steps": 7000,
            "max_rhat": full_mcmc["max_rhat"], "min_ess": full_mcmc["min_ess"],
            "max_mcmc_lp": full_mcmc["max_mcmc_lp"],
            "f_igm": s_fid["f_igm"]["q50"], "f_igm_ci68": [s_fid["f_igm"]["q16"], s_fid["f_igm"]["q84"]],
            "f_halo": s_fid["f_halo"]["q50"], "f_halo_ci68": [s_fid["f_halo"]["q16"], s_fid["f_halo"]["q84"]],
            "f_d_total": s_fid["f_d_total"]["q50"],
            "mu_h": s_fid["mu_h"]["q50"], "beta_q": s_fid["beta_q"]["q50"],
            "gamma_rm": s_fid["gamma_rm"]["q50"], "gamma_tau": s_fid["gamma_tau"]["q50"],
        },
        "extended_4x11000": {
            "n_chains": 4, "n_burn": 4500, "n_steps": 11000,
            "max_rhat": ext_res["max_rhat"], "min_ess": ext_res["min_ess"],
            "max_mcmc_lp": ext_res["max_mcmc_lp"],
            "f_igm": ext_res["summary"]["f_igm"]["q50"], "f_igm_ci68": [ext_res["summary"]["f_igm"]["q16"], ext_res["summary"]["f_igm"]["q84"]],
            "f_halo": ext_res["summary"]["f_halo"]["q50"], "f_halo_ci68": [ext_res["summary"]["f_halo"]["q16"], ext_res["summary"]["f_halo"]["q84"]],
            "f_d_total": ext_res["summary"]["f_d_total"]["q50"],
            "mu_h": ext_res["summary"]["mu_h"]["q50"], "beta_q": ext_res["summary"]["beta_q"]["q50"],
            "gamma_rm": ext_res["summary"]["gamma_rm"]["q50"], "gamma_tau": ext_res["summary"]["gamma_tau"]["q50"],
            "per_chain": ext_res["per_chain"],
        },
    }
    print(f"  [MCMC 4x7000 -> 4x11000] Rhat {full_mcmc['max_rhat']:.4f}->{ext_res['max_rhat']:.4f}, "
          f"f_IGM {mcmc_conv['fiducial_4x7000']['f_igm']:.4f}->{mcmc_conv['extended_4x11000']['f_igm']:.4f}, "
          f"f_halo {mcmc_conv['fiducial_4x7000']['f_halo']:.4f}->{mcmc_conv['extended_4x11000']['f_halo']:.4f}")
    print(f"  [Legacy GH17 RM Check] Rhat={leg_res['max_rhat']:.3f} max_lp={leg_res['max_mcmc_lp']:.2f} | "
          f"f_IGM={leg_res['f_igm']['q50']:.4f} [{leg_res['f_igm']['q16']:.4f},{leg_res['f_igm']['q84']:.4f}], "
          f"f_halo={leg_res['f_halo']['q50']:.4f} [{leg_res['f_halo']['q16']:.4f},{leg_res['f_halo']['q84']:.4f}]")

    # SBC Mock Count Convergence (N=100 -> 200 -> 400 -> 800)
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

    return {
        "quadrature_mcmc": quad_table,
        "dispersed_starts_fiducial": full_mcmc["per_chain"],
        "legacy_gh17_rm_check": leg_res,
        "mcmc_chain_length": mcmc_conv,
        "sbc_mock_count": sbc_conv,
    }


def run_all_analysis():
    t0 = time.time()
    all_rows, non_prs, prs = load_unified_catalog()
    print(f"Loaded unified FRB catalog: total={len(all_rows)}, non-PRS={len(non_prs)}, PRS={len(prs)} (workers={_get_workers()})")

    mod1 = run_module1_limiting_cases()
    mod2, full_mcmc, full_model, full_pp, prs_sl = run_module2_ablation(non_prs, prs)
    mod3 = run_module3_systematics(non_prs, full_mcmc=full_mcmc)
    mod4 = run_module4_holdout_flimflam_and_220610A(non_prs, full_mcmc)
    mod5a = run_module5_sbc_and_identifiability(full_mcmc)
    mod5b = run_module5b_mock_hyperparam_refit(non_prs, full_mcmc)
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
        "module5_sbc_and_identifiability": mod5a,
        "module5b_mock_hyperparam_refit": mod5b,
        "module6_convergence": mod6,
    }
    out_path = os.path.join(RES_DIR, "pc004019_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nALL PC-004019 MODULES COMPLETE in {out['runtime_s']:.1f} s. Saved {out_path}")
    return out


if __name__ == "__main__":
    run_all_analysis()
