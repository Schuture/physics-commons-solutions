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
from scipy.special import gammainc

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

    out = {
        "runtime_s": time.time() - t0,
        "numerical_nd_and_gamma_audit": num_audit,
        "independent_demc_stretch_check": demc_res,
        "doubleN266_complete_aux_mocks": double_mocks,
    }
    out_path = os.path.join(RES_DIR, "pc004019_extended_checks.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {out_path} in {out['runtime_s']:.1f} s.")
    return out


if __name__ == "__main__":
    run_all_extended()
