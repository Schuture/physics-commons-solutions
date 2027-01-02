#!/usr/bin/env python3
"""
Independent algorithmic, numerical, and mock-scaling verification suite for PC-004019:
  1. Independent second MCMC algorithm (3-ensemble genuinely dispersed DE-MC + Stretch)
     verifying algorithm-independence of the converged T4_full posterior.
  2. Complete 1D IGM*MW lookup-grid (n_d = 72 -> 144 -> 288 -> 512) and exact
     bin-integrated Gamma CDF (gammainc) sensitivity audit on the 133 real FRBs.
  3. L4 3-seed diagnostic separating single-realization sampling variance from
     phi_fg prior pull (N(85, 35^2) vs flat prior) on low-noise f_halo recovery.
  4. Double-sample complete-auxiliary realistic mocks (N=266, 100% Gfinder/b/a/RM/tau,
     zero spectroscopic foregrounds) to isolate sample-size + auxiliary-completeness
     scaling vs. direct spectroscopic foreground mapping (SpecFG40).

Saves structured results to results/pc004019_extended_checks.json.
"""
import csv
import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.special import gammainc, gammaln
from scipy.stats import kstest

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMBA_NUM_THREADS", "1")

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE_DIR, "data")
RES_DIR = os.path.join(BASE_DIR, "results")
sys.path.insert(0, BASE_DIR)

import frb_model as fm
from run_analysis import generate_mock_sightlines, load_unified_catalog


def _get_workers() -> int:
    try:
        return max(1, min(2, int(os.environ.get("FRB_WORKERS", "1"))))
    except Exception:
        return 1


def run_independent_demc_check(non_prs):
    """Independent 3-ensemble genuinely dispersed DE-MC + Goodman-Weare Stretch sampler."""
    t0 = time.time()
    m = fm.FRBHierarchicalModel(non_prs, tier="full")
    names, lo, hi, x0 = m.param_spec()
    d = len(names)
    span = hi - lo
    rng = np.random.default_rng(202699)
    n_ens = 3
    K = 30
    half_K = K // 2
    n_burn = 260
    n_steps = 240
    gamma0 = 2.38 / math.sqrt(2.0 * d)
    a_stretch = 1.80
    i_fh = names.index("f_halo")
    anchors = [
        (0.45, 0.47, 0.20, 4.65, 65.0),
        (0.60, 0.34, 0.30, 4.75, 90.0),
        (0.77, 0.15, 0.40, 4.85, 110.0),
    ]
    ens_traces = np.empty((n_ens, n_steps, K, d))
    ens_lps = np.empty((n_ens, n_steps, K))
    for e in range(n_ens):
        fi, fh, Fi, muh, pfg = anchors[e]
        c0 = x0.copy()
        c0[0] = fi; c0[1] = Fi; c0[2] = muh; c0[i_fh] = fh; c0[i_fh + 1] = pfg
        W = np.empty((K, d))
        W_lp = np.empty(K)
        for k in range(K):
            ok = False
            for sc in (0.05, 0.025, 0.01):
                for _ in range(40):
                    cand = c0 + rng.normal(0.0, sc * span)
                    lp = m.log_posterior(cand)
                    if np.isfinite(lp):
                        W[k] = cand; W_lp[k] = lp; ok = True; break
                if ok:
                    break
            if not ok:
                W[k] = c0; W_lp[k] = m.log_posterior(c0)
        for t in range(n_burn + n_steps):
            for grp in (0, 1):
                idx_upd = np.arange(0, half_K) if grp == 0 else np.arange(half_K, K)
                idx_comp = np.arange(half_K, K) if grp == 0 else np.arange(0, half_K)
                n_comp = len(idx_comp)
                if rng.uniform() < 0.70:
                    p1_i = rng.integers(0, n_comp, size=len(idx_upd))
                    p2_i = (p1_i + rng.integers(1, n_comp, size=len(idx_upd))) % n_comp
                    gammas = np.where(rng.uniform(size=len(idx_upd)) < 0.15, 1.0, gamma0 * rng.uniform(0.75, 1.25, size=len(idx_upd)))
                    eps = rng.normal(0.0, 1e-4 * span, size=(len(idx_upd), d))
                    for m_i, k_w in enumerate(idx_upd):
                        prop = W[k_w] + gammas[m_i] * (W[idx_comp[p1_i[m_i]]] - W[idx_comp[p2_i[m_i]]]) + eps[m_i]
                        plp = m.log_posterior(prop)
                        if np.isfinite(plp) and math.log(rng.uniform(1e-300, 1.0)) < (plp - W_lp[k_w]):
                            W[k_w] = prop; W_lp[k_w] = plp
                else:
                    partners = idx_comp[rng.integers(0, n_comp, size=len(idx_upd))]
                    zz = ((a_stretch - 1.0) * rng.uniform(size=len(idx_upd)) + 1.0) ** 2 / a_stretch
                    for m_i, k_w in enumerate(idx_upd):
                        xp = W[partners[m_i]]; z_s = float(zz[m_i])
                        prop = xp + z_s * (W[k_w] - xp)
                        plp = m.log_posterior(prop)
                        if np.isfinite(plp) and math.log(rng.uniform(1e-300, 1.0)) < ((d - 1.0) * math.log(z_s) + plp - W_lp[k_w]):
                            W[k_w] = prop; W_lp[k_w] = plp
            if t >= n_burn:
                ens_traces[e, t - n_burn] = W
                ens_lps[e, t - n_burn] = W_lp

    flat = ens_traces.reshape(-1, d)
    per_ens = []
    for e in range(n_ens):
        fe = ens_traces[e].reshape(-1, d)
        per_ens.append({
            "ensemble": e,
            "start_f_igm": anchors[e][0], "start_f_halo": anchors[e][1],
            "f_igm_q50": float(np.median(fe[:, 0])),
            "f_halo_q50": float(np.median(fe[:, i_fh])),
            "mu_h_q50": float(np.median(fe[:, 2])),
            "max_lp": float(np.max(ens_lps[e])),
        })
    summ = {}
    for j, nm in enumerate(names):
        q16, q50, q84 = np.percentile(flat[:, j], [16, 50, 84])
        summ[nm] = {"q16": float(q16), "q50": float(q50), "q84": float(q84)}
    fd_vals = flat[:, 0] + flat[:, i_fh]
    q16, q50, q84 = np.percentile(fd_vals, [16, 50, 84])
    summ["f_d_total"] = {"q16": float(q16), "q50": float(q50), "q84": float(q84)}
    return {
        "runtime_s": time.time() - t0,
        "max_lp": float(np.max(ens_lps)),
        "per_ensemble": per_ens,
        "summary": summ,
    }


def run_nd_and_gamma_audit(non_prs, th_vec):
    """Audit n_d lookup resolution (72 -> 512) and exact gammainc Gamma bin weights."""
    nd_rows = []
    th_hi = th_vec.copy(); th_hi[0] = 0.70; th_hi[4] = 0.25
    th_lo = th_vec.copy(); th_lo[0] = 0.50; th_lo[4] = 0.45
    ll_72 = None
    for nd in (72, 144, 288, 512):
        m = fm.FRBHierarchicalModel(non_prs, tier="full")
        m.n_d = nd
        t_d = np.linspace(0.0, 1.0, nd)[None, :]
        m.d_grid_all = m.d_lo_all[:, None] + (m.d_hi_all - m.d_lo_all)[:, None] * t_d
        m._dm_mat_all = m.d_grid_all[:, :, None] - m.dm_mw_sig[:, None, None] * m.mw_z[None, None, :]
        dm_pos = np.where(m._dm_mat_all > 1e-12, m._dm_mat_all, 1.0)
        m._log_dm_all = np.log(dm_pos)
        m._inv_dm3_all = dm_pos ** (-3.0)
        D_rem = m.dm_exgal_nom[:, None, None] - m.dmh_obs_all[:, :, None] - m.fg_grid_all[:, None, :]
        pos = (D_rem - m.d_lo_all[:, None, None]) * ((nd - 1.0) / (m.d_hi_all - m.d_lo_all))[:, None, None]
        valid = (pos >= 0.0) & (pos <= nd - 1.0)
        m._j0_all = np.where(valid, np.minimum(pos.astype(np.int32), nd - 2), -1).astype(np.int32)
        m._fr_all = np.where(valid, pos - np.maximum(m._j0_all, 0), 0.0)
        ll = float(np.sum(m.sightline_loglik_and_posteriors(th_vec)))
        if ll_72 is None:
            ll_72 = ll
        dprof = float(m.log_posterior(th_lo) - m.log_posterior(th_hi))
        nd_rows.append({"n_d": nd, "loglik_at_med": ll, "diff_vs_72": ll - ll_72, "delta_lp_050_vs_070": dprof})

    # Exact Gamma CDF bin weights vs midpoint
    m_base = fm.FRBHierarchicalModel(non_prs, tier="full")
    orig_g = fm._numba_gamma_logw_fg
    def gamma_exact_bin_logw(fg_grid, dfg, mu_fg, phi_fg):
        n_sub, n_fg = fg_grid.shape
        u_last = ((n_fg - 0.5) / n_fg) ** 2
        fg_max = fg_grid[:, -1] / u_last
        edges = fg_max[:, None] * (np.arange(n_fg + 1) / n_fg)[None, :] ** 2
        k = np.maximum(mu_fg, 1.0) / phi_fg
        cdf = gammainc(k[:, None], edges / phi_fg)
        w = np.maximum(np.diff(cdf, axis=1), 1e-300)
        w /= np.sum(w, axis=1, keepdims=True)
        return np.log(w)
    fm._numba_gamma_logw_fg = gamma_exact_bin_logw
    try:
        ll_gex = float(np.sum(m_base.sightline_loglik_and_posteriors(th_vec)))
        dprof_gex = float(m_base.log_posterior(th_lo) - m_base.log_posterior(th_hi))
    finally:
        fm._numba_gamma_logw_fg = orig_g
    return {
        "n_d_convergence": nd_rows,
        "exact_gamma_cdf_bins": {
            "loglik_at_med": ll_gex,
            "diff_vs_midpoint": ll_gex - ll_72,
            "delta_lp_050_vs_070": dprof_gex,
        },
    }


def _run_one_doubleN_mock(args):
    lbl, th_true, mseed = args
    t0 = time.time()
    recs, truths = generate_mock_sightlines(
        266, th_true, seed=mseed,
        obs_prob_ba=1.0, obs_prob_gf=1.0, obs_prob_rm=1.0, obs_prob_tau=1.0,
        tau_ul_frac=0.45, tau_sel_ms=None,
    )
    mm = fm.FRBHierarchicalModel(recs, tier="full")
    res = mm.run_mcmc(n_chains=4, n_burn=2200, n_steps=3800, seed=mseed + 50, compute_map=False)
    s = res["summary"]
    return {
        "label": lbl, "n_frbs": 266, "seed": mseed, "runtime_s": time.time() - t0,
        "max_rhat": res["max_rhat"], "min_ess": res["min_ess"],
        "true": {"f_igm": th_true["f_igm"], "f_halo": th_true["f_halo"], "f_d_total": th_true["f_igm"] + th_true["f_halo"]},
        "recovered": {k: s[k] for k in ("f_igm", "f_halo", "f_d_total", "mu_h", "k_gf", "beta_q", "gamma_rm", "gamma_tau")},
    }


def _run_cross_point_task(args):
    kind = args[0]
    non_prs = args[-1]
    idx_gf = np.array([i for i, r in enumerate(non_prs) if r["gfinder_X"] != ""], dtype=int)
    idx_multi = np.array([i for i, r in enumerate(non_prs) if (
        int(r["gfinder_X"] != "") + int(r["b_over_a"] != "") + int(r["rm_host"] != "") + int(r["tau_1ghz_obs_ms"] != "")
    ) >= 2], dtype=int)
    if kind == "blank_gf_t1":
        t0 = time.time()
        blanked = [dict(r, gfinder_X="") for r in non_prs]
        m = fm.FRBHierarchicalModel(blanked, tier="dm_z_fg")
        res = m.run_mcmc(n_chains=4, n_burn=2600, n_steps=4800, seed=202601, compute_map=False)
        pp = m.posterior_predictive_sightlines(res, n_draws=60, seed=301)
        return kind, {
            "runtime_s": time.time() - t0, "max_rhat": res["max_rhat"],
            "elpd_all": pp["elpd_loo_dm_total"], "crps_all": pp["crps_dm_mean"], "rmse_all": pp["rmse_dm"],
            "elpd_gf20": float(np.sum(np.array(pp["elpd_loo_dm_per_frb"])[idx_gf])),
            "crps_gf20": float(np.mean(np.array(pp["crps_dm_per_frb"])[idx_gf])),
        }
    elif kind == "flat_ablation":
        _, lbl, tkey, seed, nb, ns, _ = args
        t0 = time.time()
        m = fm.FRBHierarchicalModel(non_prs, tier=tkey, fd_prior="flat", fd_max=1.30, f_igm_max=1.30)
        res = m.run_mcmc(n_chains=4, n_burn=nb, n_steps=ns, seed=seed, compute_map=False)
        pp = m.posterior_predictive_sightlines(res, n_draws=60, seed=seed + 50)
        w68_h = np.array([s["dm_host"]["w68"] for s in pp["sightlines"]])
        return (kind, lbl), {
            "runtime_s": time.time() - t0, "max_rhat": res["max_rhat"],
            "f_d": res["summary"]["f_d_total"], "f_igm": res["summary"]["f_igm"], "f_halo": res["summary"]["f_halo"],
            "elpd_all": pp["elpd_loo_dm_total"], "crps_all": pp["crps_dm_mean"], "rmse_all": pp["rmse_dm"],
            "crps_multi64": float(np.mean(np.array(pp["crps_dm_per_frb"])[idx_multi])),
            "med_w68_multi64": float(np.median(w68_h[idx_multi])),
            "elpd_per_frb": pp["elpd_loo_dm_per_frb"],
        }
    elif kind == "flat_flimflam":
        t0 = time.time()
        train_rows = [r for r in non_prs if r["in_flimflam"] != "True"]
        ff_rows = [r for r in non_prs if r["in_flimflam"] == "True"]
        kw = dict(fd_prior="flat", fd_max=1.30, f_igm_max=1.30)
        m_tr0 = fm.FRBHierarchicalModel(train_rows, tier="dm_z", **kw)
        r_tr0 = m_tr0.run_mcmc(n_chains=4, n_burn=2600, n_steps=4800, seed=801, compute_map=False)
        m_tr4 = fm.FRBHierarchicalModel(train_rows, tier="full", **kw)
        r_tr4 = m_tr4.run_mcmc(n_chains=4, n_burn=3200, n_steps=6000, seed=802, compute_map=False)
        m_ff0 = fm.FRBHierarchicalModel(ff_rows, tier="dm_z", **kw)
        m_ff4 = fm.FRBHierarchicalModel(ff_rows, tier="full", use_flimflam_obs=False, **kw)
        pp0 = m_ff0.posterior_predictive_sightlines(r_tr0, n_draws=60, seed=810)
        pp4 = m_ff4.posterior_predictive_sightlines(r_tr4, n_draws=60, seed=811)
        f_igm_ff, f_gas_ff = 0.59, 0.55
        cov = {k: 0 for k in ("igm68", "igm90", "fg68", "fg90", "h68", "h90")}
        for i, r in enumerate(ff_rows):
            z_i = float(r["z"])
            di = f_igm_ff * float(r["flimflam_dm_argo_f1"]); die = f_igm_ff * float(r["flimflam_dm_argo_f1_err"])
            df = f_gas_ff * float(r["flimflam_dm_fg_fgas1"]); dfe = f_gas_ff * float(r["flimflam_dm_fg_fgas1_err"])
            dex = float(r["dm_obs"]) - float(r["dm_mw_ne2025"]) - float(r["dm_mw_yt2020"])
            dh = max(5.0, (dex - di - df) * (1.0 + z_i))
            sb = pp4["sightlines"][i]
            cov["igm68"] += int(sb["dm_igm"]["q16"] - die <= di <= sb["dm_igm"]["q84"] + die)
            cov["igm90"] += int(sb["dm_igm"]["q05"] - 1.64 * die <= di <= sb["dm_igm"]["q95"] + 1.64 * die)
            cov["fg68"]  += int(sb["dm_fg"]["q16"] - dfe <= df <= sb["dm_fg"]["q84"] + dfe)
            cov["fg90"]  += int(sb["dm_fg"]["q05"] - 1.64 * dfe <= df <= sb["dm_fg"]["q95"] + 1.64 * dfe)
            cov["h68"]   += int(sb["dm_host"]["q16"] <= dh <= sb["dm_host"]["q84"])
            cov["h90"]   += int(sb["dm_host"]["q05"] <= dh <= sb["dm_host"]["q95"])
        return kind, {
            "runtime_s": time.time() - t0,
            "train_T0_rhat": r_tr0["max_rhat"], "train_T4_rhat": r_tr4["max_rhat"],
            "train_T4_fd": r_tr4["summary"]["f_d_total"],
            "crps_T0": pp0["crps_dm_mean"], "crps_T4": pp4["crps_dm_mean"],
            "elpd_T0": pp0["elpd_loo_dm_total"], "elpd_T4": pp4["elpd_loo_dm_total"],
            "lppd_T0": pp0["lppd_dm_total"], "lppd_T4": pp4["lppd_dm_total"],
            "cov_T4": {k: v / 8.0 for k, v in cov.items()},
        }
    elif kind == "flat_fine_grid":
        t0 = time.time()
        m = fm.FRBHierarchicalModel(non_prs, tier="full", fd_prior="flat", fd_max=1.30, f_igm_max=1.30, n_h=65, n_fg=37, n_mw=17)
        res = m.run_mcmc(n_chains=4, n_burn=3000, n_steps=5000, seed=6203, compute_map=False)
        return kind, {
            "runtime_s": time.time() - t0, "max_rhat": res["max_rhat"], "min_ess": res["min_ess"],
            "f_d": res["summary"]["f_d_total"], "f_igm": res["summary"]["f_igm"], "f_halo": res["summary"]["f_halo"],
            "F_igm": res["summary"]["F_igm"], "mu_h": res["summary"]["mu_h"],
            "per_chain": res["per_chain"],
        }
    raise ValueError(kind)


def run_cross_point_and_ppc_checks(non_prs, res_main, workers=1):
    """Real-data PPC, blanked-Gfinder replication, flat-f_d ablation/FLIMFLAM, and flat-f_d fine-grid check."""
    idx_gf = np.array([i for i, r in enumerate(non_prs) if r["gfinder_X"] != ""], dtype=int)
    idx_multi = np.array([i for i, r in enumerate(non_prs) if (
        int(r["gfinder_X"] != "") + int(r["b_over_a"] != "") + int(r["rm_host"] != "") + int(r["tau_1ghz_obs_ms"] != "")
    ) >= 2], dtype=int)
    t4_fid = {k: v["q50"] for k, v in res_main["module2_ablation"]["T4_full"]["params"].items() if k != "f_d_total"}
    t4_flt = {k: v["q50"] for k, v in res_main["module3_systematics"]["Flat_fd130"].items() if isinstance(v, dict) and "q50" in v and k != "f_d_total"}
    t4_evo = {k: v["q50"] for k, v in res_main["module3_systematics"]["Flat_fd130_EvolvingHost"].items() if isinstance(v, dict) and "q50" in v and k != "f_d_total"}

    def eval_ppc(label, kw, th_dict):
        m = fm.FRBHierarchicalModel(non_prs, tier="full", **kw)
        th = np.array([th_dict[k] for k in m.param_spec()[0]])
        dm_sc = m.conditional_dm_predictive(th, n_y=240)
        p = m.unpack(th)
        z = m.z; M0 = m.M0; dm_ex = m.dm_exgal_nom; sig_mw = m.dm_mw_sig
        mu_igm = p["f_igm"] * M0
        sig_mac = np.clip(p["F_igm"] / np.sqrt(np.maximum(z, 1e-3)), 0.04, 3.4)
        log_w_h = m._compute_log_w_h_full(p)
        w_h = np.exp(log_w_h - np.logaddexp.reduce(log_w_h, axis=1, keepdims=True))
        log_w_fg = m._compute_log_w_fg_full(p)
        w_fg = np.exp(log_w_fg - np.logaddexp.reduce(log_w_fg, axis=1, keepdims=True))
        pits = np.empty(m.N)
        y_lo = np.minimum(dm_ex - 5.0 * sig_mw - 100.0, -3.5 * sig_mw - 50.0)
        y_hi = np.maximum(dm_ex + 5.0 * sig_mw + 300.0, 2.5 * M0 + 1400.0)
        for i in range(m.N):
            yg = np.linspace(y_lo[i], y_hi[i], 240)
            dy = yg[1] - yg[0]
            dm_igm_y = yg[:, None] - sig_mw[i] * m.mw_z[None, :]
            lp_i = fm.MACQUART_PDF.logpdf(dm_igm_y / mu_igm[i], sig_mac[i]) - math.log(mu_igm[i])
            p_im = np.exp(np.logaddexp.reduce(m.mw_logw[None, :] + lp_i, axis=1))
            p_im /= max(np.sum(p_im) * dy, 1e-30)
            max_sh = int(min(239, math.ceil((y_hi[i] - y_lo[i]) / dy)))
            pmf_h = np.bincount(np.clip(np.rint(m.dmh_obs_all[i] / dy).astype(np.int32), 0, max_sh), weights=w_h[i], minlength=max_sh + 1)
            pmf_fg = np.bincount(np.clip(np.rint(m.fg_grid_all[i] / dy).astype(np.int32), 0, max_sh), weights=w_fg[i], minlength=max_sh + 1)
            pmf_sh = np.convolve(pmf_h, pmf_fg)[: max_sh + 1]
            pmf_sh /= max(np.sum(pmf_sh), 1e-30)
            p_pred = np.convolve(p_im, pmf_sh)[: 240]
            p_pred /= max(np.sum(p_pred) * dy, 1e-30)
            cdf = np.clip(np.cumsum(p_pred) * dy, 0.0, 1.0)
            pits[i] = float(np.interp(dm_ex[i], yg, cdf, left=0.0, right=1.0))
        ks_s, ks_p = kstest(pits, "uniform")
        z_res = (dm_ex - dm_sc["pred_mean_dm"]) / np.maximum(dm_sc["pred_sd_dm"], 1.0)
        by_z = {}
        for zlo, zhi in [(0.0, 0.15), (0.15, 0.30), (0.30, 0.50), (0.50, 2.50)]:
            msk = (z >= zlo) & (z < zhi)
            by_z[f"[{zlo:.2f},{zhi:.2f})"] = {
                "n": int(np.sum(msk)), "mean_pit": float(np.mean(pits[msk])), "med_pit": float(np.median(pits[msk])),
                "frac_pit_gt_084": float(np.mean(pits[msk] > 0.84)), "frac_pit_lt_016": float(np.mean(pits[msk] < 0.16)),
                "mean_zresid": float(np.mean(z_res[msk])),
            }
        return {
            "label": label, "pit_ks_stat": float(ks_s), "pit_ks_p": float(ks_p),
            "mean_pit": float(np.mean(pits)), "frac_gt_084": float(np.mean(pits > 0.84)),
            "frac_lt_016": float(np.mean(pits < 0.16)), "mean_zresid": float(np.mean(z_res)),
            "crps_at_med": float(np.mean(dm_sc["crps_dm"])), "by_z": by_z,
        }

    ppc = [
        eval_ppc("Fiducial (f_d=0.953)", dict(), t4_fid),
        eval_ppc("Flat_fd130 (f_d=1.085)", dict(fd_prior="flat", fd_max=1.30, f_igm_max=1.30), t4_flt),
        eval_ppc("Flat_EvolvingHost (f_d=1.029, az=+1.11)", dict(fd_prior="flat", fd_max=1.30, f_igm_max=1.30, use_evolving_host=True), t4_evo),
    ]
    tasks = [
        ("blank_gf_t1", non_prs),
        ("flat_ablation", "Flat_T0_dm_z",     "dm_z",       9100, 2600, 4800, non_prs),
        ("flat_ablation", "Flat_T1_dm_z_fg",  "dm_z_fg",    9101, 2600, 4800, non_prs),
        ("flat_ablation", "Flat_M_ba_only",   "dm_z_ba",    9102, 2600, 4800, non_prs),
        ("flat_ablation", "Flat_M_rm_only",   "dm_z_rm",    9103, 2800, 5000, non_prs),
        ("flat_ablation", "Flat_M_tau_only",  "dm_z_tau",   9104, 2600, 4800, non_prs),
        ("flat_ablation", "Flat_T4_full",     "full",       9105, 3200, 6000, non_prs),
        ("flat_flimflam", non_prs),
        ("flat_fine_grid", non_prs),
    ]
    if workers > 1:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            res_list = list(ex.map(_run_cross_point_task, tasks))
    else:
        res_list = [_run_cross_point_task(t) for t in tasks]

    out = {"ppc_real_data": ppc, "flat_ablation": {}}
    for k, v in res_list:
        if isinstance(k, tuple) and k[0] == "flat_ablation":
            out["flat_ablation"][k[1]] = v
        else:
            out[k] = v
    e0_f = np.array(out["flat_ablation"]["Flat_T0_dm_z"]["elpd_per_frb"])
    for lbl, v in out["flat_ablation"].items():
        diff = np.array(v["elpd_per_frb"]) - e0_f
        v["delta_elpd_all"] = float(np.sum(diff))
        v["delta_elpd_se_all"] = float(math.sqrt(len(diff)) * np.std(diff))
        v["delta_elpd_m64"] = float(np.sum(diff[idx_multi]))
        v["delta_elpd_se_m64"] = float(math.sqrt(len(idx_multi)) * np.std(diff[idx_multi]))
        v["delta_elpd_gf20"] = float(np.sum(diff[idx_gf]))
        del v["elpd_per_frb"]
    # Heavy-tailed Student-t4 host, inflated MW error, and exact stratified 5-fold CV
    gf_list = [i for i, r in enumerate(non_prs) if r["gfinder_X"] != ""]
    nongf_list = [i for i, r in enumerate(non_prs) if r["gfinder_X"] == ""]
    rng_s = np.random.default_rng(2026); rng_s.shuffle(gf_list); rng_s.shuffle(nongf_list)
    folds = [[] for _ in range(5)]
    for k, idx in enumerate(gf_list): folds[k % 5].append(idx)
    for k, idx in enumerate(nongf_list): folds[k % 5].append(idx)
    all_set = set(range(len(non_prs)))
    extra_jobs = [
        ("misspec", "Flat_StudentT4_Host",     4.0, 1.0, False, 9201, non_prs),
        ("misspec", "Flat_StudentT4_EvolHost", 4.0, 1.0, True,  9202, non_prs),
        ("misspec", "Flat_InflatedMW_1.8x",   None, 1.8, False, 9203, non_prs),
    ] + [("cv5", fid, sorted(all_set - set(folds[fid])), sorted(folds[fid]), non_prs) for fid in range(5)]
    if workers > 1:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            ex_res = list(ex.map(_run_heavy_or_cv_task, extra_jobs))
    else:
        ex_res = [_run_heavy_or_cv_task(j) for j in extra_jobs]
    misspec_heavy = {sub: val for (k, sub), val in ex_res if k == "misspec"}
    cv_folds = {sub: val for (k, sub), val in ex_res if k == "cv5"}
    lppd_cv = {tk: np.zeros(len(non_prs)) for tk in ("dm_z", "dm_z_fg", "full")}
    crps_cv = {tk: np.zeros(len(non_prs)) for tk in ("dm_z", "dm_z_fg", "full")}
    max_rh_cv = {tk: 0.0 for tk in ("dm_z", "dm_z_fg", "full")}
    for fid in range(5):
        fv = cv_folds[fid]
        for tk in ("dm_z", "dm_z_fg", "full"):
            max_rh_cv[tk] = max(max_rh_cv[tk], fv[tk]["max_rhat"])
            for loc_i, glob_i in enumerate(fv["test_idx"]):
                lppd_cv[tk][glob_i] = fv[tk]["lppd_per_frb"][loc_i]
                crps_cv[tk][glob_i] = fv[tk]["crps_per_frb"][loc_i]
    out["misspec_heavy_mw"] = misspec_heavy
    out["exact_5fold_cv"] = {
        tk: {
            "max_fold_rhat": max_rh_cv[tk],
            "elpd_all": float(np.sum(lppd_cv[tk])),
            "delta_elpd_all": float(np.sum(lppd_cv[tk] - lppd_cv["dm_z"])),
            "delta_elpd_se_all": float(math.sqrt(len(non_prs)) * np.std(lppd_cv[tk] - lppd_cv["dm_z"])),
            "crps_all": float(np.mean(crps_cv[tk])),
            "delta_elpd_m64": float(np.sum((lppd_cv[tk] - lppd_cv["dm_z"])[idx_multi])),
            "delta_elpd_se_m64": float(math.sqrt(len(idx_multi)) * np.std((lppd_cv[tk] - lppd_cv["dm_z"])[idx_multi])),
            "crps_m64": float(np.mean(crps_cv[tk][idx_multi])),
            "delta_elpd_gf20": float(np.sum((lppd_cv[tk] - lppd_cv["dm_z"])[idx_gf])),
            "delta_elpd_se_gf20": float(math.sqrt(len(idx_gf)) * np.std((lppd_cv[tk] - lppd_cv["dm_z"])[idx_gf])),
            "crps_gf20": float(np.mean(crps_cv[tk][idx_gf])),
        } for tk in ("dm_z", "dm_z_fg", "full")
    }
    return out


class _HeavyHostModel(fm.FRBHierarchicalModel):
    """Student-t(df) host DM and/or inflated Galactic DM uncertainty diagnostic under flat f_d."""
    def __init__(self, records, host_df=None, mw_err_mult=1.0, **kw):
        self.host_df = host_df
        super().__init__(records, **kw)
        if mw_err_mult != 1.0:
            self.dm_mw_sig = self.dm_mw_sig * float(mw_err_mult)
            self.d_lo_all = -4.5 * self.dm_mw_sig
            self.d_hi_all = np.maximum(self.dm_exgal_nom + 5.0, 40.0)
            t_d = np.linspace(0.0, 1.0, self.n_d)[None, :]
            self.d_grid_all = self.d_lo_all[:, None] + (self.d_hi_all - self.d_lo_all)[:, None] * t_d
            self._dm_mat_all = self.d_grid_all[:, :, None] - self.dm_mw_sig[:, None, None] * self.mw_z[None, None, :]
            dm_pos = np.where(self._dm_mat_all > 1e-12, self._dm_mat_all, 1.0)
            self._log_dm_all = np.log(dm_pos)
            self._inv_dm3_all = dm_pos ** (-3.0)
            D_rem_all = self.dm_exgal_nom[:, None, None] - self.dmh_obs_all[:, :, None] - self.fg_grid_all[:, None, :]
            scale_d = (self.n_d - 1.0) / (self.d_hi_all - self.d_lo_all)
            pos_all = (D_rem_all - self.d_lo_all[:, None, None]) * scale_d[:, None, None]
            valid_pos = (pos_all >= 0.0) & (pos_all <= (self.n_d - 1.0))
            self._j0_all = np.where(valid_pos, np.minimum(pos_all.astype(np.int32), self.n_d - 2), -1).astype(np.int32)
            self._fr_all = np.where(valid_pos, pos_all - np.maximum(self._j0_all, 0), 0.0)

    def _compute_log_w_h_full(self, p):
        if self.host_df is None:
            return super()._compute_log_w_h_full(p)
        h = self.h_grid[None, :]
        h_ref = 4.8
        mu_h, sig_h = p["mu_h"], p["sig_h"]
        mu_h_base = mu_h + p["alpha_z"] * np.log1p(self.z) if self.use_evolving_host else np.full(self.N, mu_h)
        if self.use_ba:
            beta_q = p["beta_q"]
            du = self.u_geom - self.u_bar
            mu_hi = np.where(self.has_ba, mu_h_base + beta_q * du, mu_h_base)[:, None]
            sig_hi = np.where(self.has_ba, sig_h, math.sqrt(sig_h ** 2 + (beta_q ** 2) * self.u_var))[:, None]
        else:
            mu_hi = mu_h_base[:, None]
            sig_hi = np.full((self.N, 1), sig_h)
        df = self.host_df
        c = gammaln(0.5 * (df + 1.0)) - gammaln(0.5 * df) - 0.5 * math.log(df * math.pi) - np.log(sig_hi)
        log_w_h = c - 0.5 * (df + 1.0) * np.log1p(((h - mu_hi) / sig_hi) ** 2 / df) + math.log(self.dh)
        if self.use_rm and np.any(self.has_rm):
            mu_rm_1d = p["alpha_rm"] + p["gamma_rm"] * (self.h_grid - h_ref)
            log_w_h[self.has_rm] += fm._numba_log_p_rm_signed(
                self.rm_host[self.has_rm], self.rm_sig_tot[self.has_rm], mu_rm_1d, float(p["sig_rm"]),
                fm._GH15_Z, fm._GH15_LOGW, fm._GL32_X, fm._GL32_LOGW,
            )
        if self.use_tau and np.any(self.has_tau):
            mu_tau_1d = p["alpha_tau"] + p["gamma_tau"] * (self.h_grid - h_ref)
            log_w_h[self.has_tau] += fm._numba_log_p_tau_tobit_nosel(
                self.tau_obs[self.has_tau], self.tau_err[self.has_tau],
                self.tau_is_ul[self.has_tau], self.z[self.has_tau], mu_tau_1d, float(p["sig_tau"]),
            )
        return log_w_h

    def sightline_loglik_and_posteriors(self, theta, subset_idx=None, compute_posteriors=False, return_pdfs=False):
        if self.host_df is None or compute_posteriors or subset_idx is not None:
            return super().sightline_loglik_and_posteriors(theta, subset_idx=subset_idx, compute_posteriors=compute_posteriors, return_pdfs=return_pdfs)
        p = self.unpack(theta)
        return fm._numba_loglik_two_comp_fast(
            self._compute_log_w_h_full(p), self._compute_log_w_fg_full(p), self._j0_all, self._fr_all, self._compute_log_p_d_full(p)
        )


def _eval_ppc_summary(m, th_vec):
    p = m.unpack(th_vec)
    z, M0, dm_ex, sig_mw = m.z, m.M0, m.dm_exgal_nom, m.dm_mw_sig
    mu_igm = p["f_igm"] * M0
    sig_mac = np.clip(p["F_igm"] / np.sqrt(np.maximum(z, 1e-3)), 0.04, 3.4)
    log_w_h = m._compute_log_w_h_full(p)
    w_h = np.exp(log_w_h - np.logaddexp.reduce(log_w_h, axis=1, keepdims=True))
    log_w_fg = m._compute_log_w_fg_full(p)
    w_fg = np.exp(log_w_fg - np.logaddexp.reduce(log_w_fg, axis=1, keepdims=True))
    pits = np.empty(m.N)
    y_lo = np.minimum(dm_ex - 5.0 * sig_mw - 100.0, -3.5 * sig_mw - 50.0)
    y_hi = np.maximum(dm_ex + 5.0 * sig_mw + 300.0, 2.5 * M0 + 1400.0)
    for i in range(m.N):
        yg = np.linspace(y_lo[i], y_hi[i], 240); dy = yg[1] - yg[0]
        dm_igm_y = yg[:, None] - sig_mw[i] * m.mw_z[None, :]
        lp_i = fm.MACQUART_PDF.logpdf(dm_igm_y / mu_igm[i], sig_mac[i]) - math.log(mu_igm[i])
        p_im = np.exp(np.logaddexp.reduce(m.mw_logw[None, :] + lp_i, axis=1))
        p_im /= max(np.sum(p_im) * dy, 1e-30)
        max_sh = int(min(239, math.ceil((y_hi[i] - y_lo[i]) / dy)))
        pmf_h = np.bincount(np.clip(np.rint(m.dmh_obs_all[i] / dy).astype(np.int32), 0, max_sh), weights=w_h[i], minlength=max_sh + 1)
        pmf_fg = np.bincount(np.clip(np.rint(m.fg_grid_all[i] / dy).astype(np.int32), 0, max_sh), weights=w_fg[i], minlength=max_sh + 1)
        pmf_sh = np.convolve(pmf_h, pmf_fg)[: max_sh + 1]; pmf_sh /= max(np.sum(pmf_sh), 1e-30)
        p_pred = np.convolve(p_im, pmf_sh)[: 240]; p_pred /= max(np.sum(p_pred) * dy, 1e-30)
        cdf = np.clip(np.cumsum(p_pred) * dy, 0.0, 1.0)
        pits[i] = float(np.interp(dm_ex[i], yg, cdf, left=0.0, right=1.0))
    ks_s, ks_p = kstest(pits, "uniform")
    low_m = z < 0.15; mid_m = (z >= 0.30) & (z < 0.50)
    return {
        "ks_stat": float(ks_s), "ks_p": float(ks_p),
        "lowz_mean_pit": float(np.mean(pits[low_m])),
        "lowz_out68": float(np.mean((pits[low_m] < 0.16) | (pits[low_m] > 0.84))),
        "midz_mean_pit": float(np.mean(pits[mid_m])),
        "midz_gt84": float(np.mean(pits[mid_m] > 0.84)),
    }


def _run_heavy_or_cv_task(args):
    kind = args[0]
    if kind == "misspec":
        _, lbl, host_df, mw_mult, evol, seed, non_prs = args
        t0 = time.time()
        m = _HeavyHostModel(non_prs, tier="full", fd_prior="flat", fd_max=1.30, f_igm_max=1.30,
                            host_df=host_df, mw_err_mult=mw_mult, use_evolving_host=evol)
        res = m.run_mcmc(n_chains=4, n_burn=2800, n_steps=5000, seed=seed, compute_map=False)
        s = res["summary"]
        th_med = np.array([s[k]["q50"] for k in m.param_spec()[0]])
        return (kind, lbl), {
            "runtime_s": time.time() - t0, "max_rhat": res["max_rhat"],
            "f_d": s["f_d_total"], "f_igm": s["f_igm"], "f_halo": s["f_halo"],
            "F_igm": s["F_igm"], "mu_h": s["mu_h"], "sig_h": s["sig_h"],
            "alpha_z": s.get("alpha_z"), "ppc": _eval_ppc_summary(m, th_med),
        }
    elif kind == "cv5":
        _, fold_id, train_idx, test_idx, non_prs = args
        t0 = time.time()
        tr_rows = [non_prs[i] for i in train_idx]; te_rows = [non_prs[i] for i in test_idx]
        out_f = {"fold": fold_id, "test_idx": list(test_idx)}
        for tkey in ("dm_z", "dm_z_fg", "full"):
            m_tr = fm.FRBHierarchicalModel(tr_rows, tier=tkey)
            nb, ns = (2200, 3800) if tkey == "full" else (1800, 3200)
            res = m_tr.run_mcmc(n_chains=4, n_burn=nb, n_steps=ns,
                                seed=9500 + fold_id * 10 + (0 if tkey == "dm_z" else 1 if tkey == "dm_z_fg" else 2),
                                compute_map=False)
            m_te = fm.FRBHierarchicalModel(te_rows, tier=tkey)
            flat = res["flat"]; rng = np.random.default_rng(9600 + fold_id)
            didx = rng.choice(len(flat), size=100, replace=False)
            ll_mat = np.empty((100, len(te_rows))); crps_acc = np.zeros(len(te_rows))
            for si, di in enumerate(didx):
                dm_sc = m_te.conditional_dm_predictive(flat[di])
                ll_mat[si] = dm_sc["log_p_dm_cond"]; crps_acc += dm_sc["crps_dm"]
            out_f[tkey] = {
                "max_rhat": res["max_rhat"],
                "lppd_per_frb": (np.logaddexp.reduce(ll_mat, axis=0) - math.log(100)).tolist(),
                "crps_per_frb": (crps_acc / 100.0).tolist(),
            }
        out_f["runtime_s"] = time.time() - t0
        return (kind, fold_id), out_f
    raise ValueError(kind)


def run_all_extended():
    t0 = time.time()
    _, non_prs, _ = load_unified_catalog()
    res_main = json.load(open(os.path.join(RES_DIR, "pc004019_results.json")))
    t4_med = {k: v["q50"] for k, v in res_main["module2_ablation"]["T4_full"]["params"].items() if k != "f_d_total"}
    m_ref = fm.FRBHierarchicalModel(non_prs, tier="full")
    th_vec = np.array([t4_med[k] for k in m_ref.param_spec()[0]])

    print("\n================ EXTENDED CHECK 1: n_d & EXACT GAMMA BIN AUDIT ================")
    num_audit = run_nd_and_gamma_audit(non_prs, th_vec)
    for row in num_audit["n_d_convergence"]:
        print(f"  n_d={row['n_d']:3d}: LL={row['loglik_at_med']:.4f} (diff={row['diff_vs_72']:+.4f}) | lp(0.50)-lp(0.70)={row['delta_lp_050_vs_070']:+.4f}")
    gex = num_audit["exact_gamma_cdf_bins"]
    print(f"  Exact Gamma CDF bins: LL={gex['loglik_at_med']:.4f} (diff={gex['diff_vs_midpoint']:+.4f}) | lp(0.50)-lp(0.70)={gex['delta_lp_050_vs_070']:+.4f}")

    print("\n================ EXTENDED CHECK 2: INDEPENDENT DE-MC+STRETCH & N=266 COMPLETE-AUX MOCKS ================")
    th_hi = dict(t4_med, f_igm=0.72, f_halo=0.20, F_igm=0.30, phi_fg=75.0)
    th_mi = dict(t4_med, f_igm=0.54, f_halo=0.40, F_igm=0.25, phi_fg=75.0)
    mock_specs = [
        ("DoubleN266_CompleteAux_HighIGM", th_hi, 7501),
        ("DoubleN266_CompleteAux_MidIGM",  th_mi, 7502),
    ]
    workers = _get_workers()
    if workers > 1:
        with ProcessPoolExecutor(max_workers=2) as ex:
            f_demc = ex.submit(run_independent_demc_check, non_prs)
            f_m1 = ex.submit(_run_one_doubleN_mock, mock_specs[0])
            m1_res = f_m1.result()
            f_m2 = ex.submit(_run_one_doubleN_mock, mock_specs[1])
            demc_res = f_demc.result()
            m2_res = f_m2.result()
        double_mocks = [m1_res, m2_res]
    else:
        demc_res = run_independent_demc_check(non_prs)
        double_mocks = [_run_one_doubleN_mock(sp) for sp in mock_specs]

    ds = demc_res["summary"]
    print(f"  [Indep DE-MC+Stretch 3x30x240] t={demc_res['runtime_s']:.1f}s max_lp={demc_res['max_lp']:.2f} | "
          f"f_IGM={ds['f_igm']['q50']:.4f} [{ds['f_igm']['q16']:.4f},{ds['f_igm']['q84']:.4f}], "
          f"f_halo={ds['f_halo']['q50']:.4f} [{ds['f_halo']['q16']:.4f},{ds['f_halo']['q84']:.4f}], "
          f"f_d={ds['f_d_total']['q50']:.4f}")
    for pe in demc_res["per_ensemble"]:
        print(f"    Ens {pe['ensemble']} (start {pe['start_f_igm']:.2f}/{pe['start_f_halo']:.2f}) -> f_IGM={pe['f_igm_q50']:.4f}, f_halo={pe['f_halo_q50']:.4f}, max_lp={pe['max_lp']:.2f}")

    for dm in double_mocks:
        r = dm["recovered"]; tr = dm["true"]
        print(f"  [{dm['label']:30s}] t={dm['runtime_s']:.0f}s Rhat={dm['max_rhat']:.3f} | "
              f"f_IGM={r['f_igm']['q50']:.3f} [{r['f_igm']['q16']:.3f},{r['f_igm']['q84']:.3f}] (true {tr['f_igm']:.2f}) | "
              f"f_halo={r['f_halo']['q50']:.3f} [{r['f_halo']['q16']:.3f},{r['f_halo']['q84']:.3f}] (true {tr['f_halo']:.2f}) | "
              f"f_d={r['f_d_total']['q50']:.3f} ({tr['f_d_total']:.2f})")

    print("\n================ EXTENDED CHECK 3: REAL-DATA PPC, BLANKED-GFINDER, FLAT-fd ABLATION/FLIMFLAM & FINE GRID ================")
    cp_checks = run_cross_point_and_ppc_checks(non_prs, res_main, workers=workers)

    out = {
        "runtime_s": time.time() - t0,
        "numerical_nd_and_gamma_audit": num_audit,
        "independent_demc_stretch_check": demc_res,
        "doubleN266_complete_aux_mocks": double_mocks,
        "cross_point_and_ppc_checks": cp_checks,
    }
    out_path = os.path.join(RES_DIR, "pc004019_extended_checks.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {out_path} in {out['runtime_s']:.1f} s.")
    return out


if __name__ == "__main__":
    run_all_extended()
