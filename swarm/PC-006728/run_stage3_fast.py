#!/usr/bin/env python3
"""Stage 3 (fast warm-started, exact same statistical tests!):
1. Spatial Block CV: Brazil AIDS 2010 (27-UF LOSO + 10/20-block k-means), US COVID May20 & Dec20 (states)
2. Spatial Block Bootstrap: UF-27 (B=250) & KM-30 (B=250)
3. SBC / Parametric Bootstrap: H0 non-spatial (B=200), H0 spatial GP (B=80), H1 planted (B=80)
4. Convergence checks: opt tol, piecewise tau, spline K=3..12, Laplace vs IS (S=100..4000)
"""
import json
import os
import sys
import time
import numpy as np
import pandas as pd
from sklearn.cluster import KMeans
from scipy.optimize import minimize

ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT)
import models as M

RES_DIR = os.path.join(ROOT, "results")
os.makedirs(RES_DIR, exist_ok=True)


def fast_nb2h(y, x, x0, mean_spec, p_init, extra=None, zc_grid=None):
    """Fast single/few-start L-BFGS-B NB2-het fit using exact warm start."""
    z = np.log(x / x0); ln_x0 = np.log(x0)
    km = M.mean_nparams(mean_spec, extra)
    bnds = M._mean_bounds(mean_spec, z, km) + [(-14.0, 8.0), (-5.0, 5.0)]
    def nll(p):
        ll = np.sum(M.count_loglik_vec(y, z, ln_x0, p, mean_spec, "nb2_het", extra))
        return -float(ll) if np.isfinite(ll) else 1e30
    if mean_spec == "piecewise" and zc_grid is not None:
        best = None
        for zc in zc_grid:
            def nll_f(q):
                pp = np.array([q[0], q[1], q[2], zc, q[3], q[4]])
                return nll(pp)
            q0 = np.array([p_init[0], p_init[1], p_init[2], p_init[4], p_init[5]])
            r = minimize(nll_f, q0, method="L-BFGS-B", bounds=bnds[:3] + bnds[4:], options={"ftol": 1e-10, "gtol": 1e-6})
            if best is None or r.fun < best[0]:
                best = (r.fun, np.array([r.x[0], r.x[1], r.x[2], zc, r.x[3], r.x[4]]))
        p0 = best[1]
        r = minimize(nll, np.clip(p0, [b[0]+1e-5 for b in bnds], [b[1]-1e-5 for b in bnds]),
                     method="L-BFGS-B", bounds=bnds, options={"ftol": 1e-11, "gtol": 1e-7})
        return r.x, -float(r.fun)
    p0 = np.clip(np.asarray(p_init, dtype=float), [b[0]+1e-5 for b in bnds], [b[1]-1e-5 for b in bnds])
    r = minimize(nll, p0, method="L-BFGS-B", bounds=bnds, options={"ftol": 1e-11, "gtol": 1e-7})
    return r.x, -float(r.fun)


def spatial_block_cv(y, x, blocks, x0, full_inits, label="cv"):
    uniq = np.unique(blocks)
    ms_list = ("iso", "power", "affine_pos", "quadratic", "cubic", "piecewise", "rate_logistic", "spline_5")
    oos_ll = {ms: np.zeros(len(y)) for ms in ms_list}
    oos_brier0 = {ms: np.zeros(len(y)) for ms in ms_list}
    ln_x0 = np.log(x0)
    z_all = np.log(x / x0)
    _, knots_all = M.make_natural_spline_basis(z_all, K=5)
    zc_g = np.quantile(z_all, np.linspace(0.25, 0.96, 11))

    # Poisson power baseline
    oos_pois = np.zeros(len(y))
    for b in uniq:
        te = blocks == b; tr = ~te
        yt, xt, zt = y[tr], x[tr], z_all[tr]
        ye, xe, ze = y[te], x[te], z_all[te]
        # Poisson
        rp = minimize(lambda p: -float(np.sum(M.count_loglik_vec(yt, zt, ln_x0, p, "power", "poisson"))),
                      np.array([-0.8, 1.2]), method="L-BFGS-B", bounds=[(-25, 25), (-10, 10)])
        oos_pois[te] = M.count_loglik_vec(ye, ze, ln_x0, rp.x, "power", "poisson")
        for ms in ms_list:
            if ms == "spline_5":
                Bt, kn = M.make_natural_spline_basis(zt, K=5)
                Be, _ = M.make_natural_spline_basis(ze, knots=kn)
                pf, _ = fast_nb2h(yt, xt, x0, ms, full_inits[ms], extra={"B": Bt, "knots": kn})
                ex_e = {"B": Be, "knots": kn}
            elif ms == "piecewise":
                pf, _ = fast_nb2h(yt, xt, x0, ms, full_inits[ms], extra={"tau": 0.0}, zc_grid=zc_g)
                ex_e = {"tau": 0.0}
            else:
                pf, _ = fast_nb2h(yt, xt, x0, ms, full_inits[ms])
                ex_e = None
            oos_ll[ms][te] = M.count_loglik_vec(ye, ze, ln_x0, pf, ms, "nb2_het", ex_e)
            p0 = np.exp(M.count_loglik_vec(np.zeros_like(ye), ze, ln_x0, pf, ms, "nb2_het", ex_e))
            oos_brier0[ms][te] = ((ye == 0).astype(float) - p0) ** 2

    res = {"label": label, "n_blocks": int(len(uniq)), "poisson_power_oos_ll": float(oos_pois.sum()), "models": {}}
    ref = oos_ll["power"]
    for ms in ms_list:
        d = oos_ll[ms] - ref
        blk_d = np.array([d[blocks == b].sum() for b in uniq])
        se_blk = float(np.std(blk_d, ddof=1) * np.sqrt(len(uniq))) if len(uniq) > 1 else 0.0
        res["models"][ms] = {
            "oos_ll": float(oos_ll[ms].sum()),
            "delta_oos_ll_vs_power": float(d.sum()),
            "block_se_delta": se_blk,
            "brier_zero": float(oos_brier0[ms].mean()),
        }
    print(f"  CV [{label}, B={len(uniq)}]: " + " | ".join(f"{m}:{res['models'][m]['delta_oos_ll_vs_power']:+.1f}(±{res['models'][m]['block_se_delta']:.1f})" for m in ("quadratic", "piecewise", "rate_logistic", "spline_5")), flush=True)
    return res


def get_full_inits(y, x, x0):
    inits = {}
    for ms in ("iso", "power", "affine_pos", "quadratic", "cubic", "piecewise", "rate_logistic", "spline_5"):
        f = M.fit_count_model(y, x, ms, "nb2_het", x0=x0, n_starts=6, profile_zc_grid=25)
        inits[ms] = f["params"]
    return inits


def spatial_block_bootstrap(y, x, blocks, x0, full_inits, B=250, seed=0):
    rng = np.random.default_rng(seed)
    uniq = np.unique(blocks)
    blk_idx = [np.where(blocks == b)[0] for b in uniq]
    G = len(uniq)
    b_pow, b2_quad, lrt_quad, lrt_rl, xc_rl, pw_db = (np.empty(B) for _ in range(6))
    x_pts = np.array([3000., 10000., 30000., 100000., 300000., 1000000., 3000000.])
    b_rl_grid = np.empty((B, len(x_pts)))
    z_pts = np.log(x_pts / x0)
    zc_fix = float(np.log(200000.0 / x0))
    pw_init = full_inits["piecewise"].copy(); pw_init[3] = zc_fix

    for b in range(B):
        chosen = rng.integers(0, G, size=G)
        idx = np.concatenate([blk_idx[c] for c in chosen])
        yb, xb = y[idx], x[idx]
        pp, llp = fast_nb2h(yb, xb, x0, "power", full_inits["power"])
        pq, llq = fast_nb2h(yb, xb, x0, "quadratic", full_inits["quadratic"])
        pr, llr = fast_nb2h(yb, xb, x0, "rate_logistic", full_inits["rate_logistic"])
        # piecewise with fixed xc=200k
        zb = np.log(xb / x0)
        q_pw, _ = fast_nb2h(yb, xb, x0, "piecewise", pw_init, extra={"tau": 0.0}, zc_grid=[zc_fix])
        b_pow[b] = pp[1]; b2_quad[b] = pq[2]
        lrt_quad[b] = 2.0 * (llq - llp); lrt_rl[b] = 2.0 * (llr - llp)
        xc_rl[b] = x0 * np.exp(pr[2]); pw_db[b] = q_pw[2]
        h = 1e-4
        lm_p = M.eval_log_mean(pr[:4], z_pts + h, np.log(x0), "rate_logistic")
        lm_m = M.eval_log_mean(pr[:4], z_pts - h, np.log(x0), "rate_logistic")
        b_rl_grid[b] = (lm_p - lm_m) / (2 * h)

    def summ(arr):
        q = np.quantile(arr, [0.025, 0.16, 0.5, 0.84, 0.975])
        return {"mean": float(np.mean(arr)), "sd": float(np.std(arr, ddof=1)),
                "q025": float(q[0]), "q16": float(q[1]), "q50": float(q[2]), "q84": float(q[3]), "q975": float(q[4])}

    out = {
        "B": B, "n_blocks": int(G),
        "b_pow": summ(b_pow), "b2_quad": summ(b2_quad),
        "frac_b2_neg": float(np.mean(b2_quad < 0)),
        "lrt_quad": summ(lrt_quad), "lrt_rl": summ(lrt_rl), "xc_rl": summ(xc_rl),
        "pw_db_at_200k": summ(pw_db), "frac_pw_db_neg": float(np.mean(pw_db < 0)),
        "x_pts": [float(v) for v in x_pts],
        "beta_rl_pts": [summ(b_rl_grid[:, j]) for j in range(len(x_pts))],
    }
    print(f"  Block boot (B={B}, G={G}): b2={out['b2_quad']['q50']:.4f} [{out['b2_quad']['q025']:.4f}, {out['b2_quad']['q975']:.4f}], "
          f"frac(b2<0)={out['frac_b2_neg']:.4f}, db@200k={out['pw_db_at_200k']['q50']:.3f} [{out['pw_db_at_200k']['q025']:.3f}, {out['pw_db_at_200k']['q975']:.3f}]", flush=True)
    return out


def sim_nb2(x, x0, mean_spec, params, u=None, rng=None):
    z = np.log(x / x0); km = M.mean_nparams(mean_spec)
    lm = M.eval_log_mean(params[:km], z, np.log(x0), mean_spec)
    if u is not None:
        lm = lm + u
    la = params[km] + params[km + 1] * z
    mu = np.exp(np.clip(lm, -20, 20))
    r = np.exp(-np.clip(la, -12, 8))
    return rng.poisson(np.clip(rng.gamma(shape=r, scale=mu / r), 0, 1e9)).astype(float)


def sbc_parametric_bootstrap(y, x, lat, lon, x0, full_inits, B_null=200, B_sp=80, B_alt=80, seed=10):
    rng = np.random.default_rng(seed)
    p_pow, ll_pow = fast_nb2h(y, x, x0, "power", full_inits["power"])
    p_quad, ll_quad = fast_nb2h(y, x, x0, "quadratic", full_inits["quadratic"])
    zc_g = np.quantile(np.log(x / x0), np.linspace(0.20, 0.96, 11))
    p_pw, ll_pw = fast_nb2h(y, x, x0, "piecewise", full_inits["piecewise"], extra={"tau": 0.0}, zc_grid=zc_g)
    p_rl, ll_rl = fast_nb2h(y, x, x0, "rate_logistic", full_inits["rate_logistic"])
    obs_q = 2 * (ll_quad - ll_pow); obs_pw = 2 * (ll_pw - ll_pow); obs_rl = 2 * (ll_rl - ll_pow)

    # Spatial GP generator for H0-spatial FPR check!
    Z_sp, _, _ = M.build_lowrank_matern32_basis(lat, lon, M=100, seed=0)
    gp_pow = M.fit_lowrank_gp_nb2(y, x, Z_sp, mean_spec="power", het=True, x0=x0)
    sig_sp = gp_pow["sigma_sp"]; p_gp = gp_pow["params"][:4]
    u_var = (sig_sp ** 2) * np.sum(Z_sp * Z_sp, axis=1)

    # 1. H0 non-spatial
    nq, npw, nrl = np.empty(B_null), np.empty(B_null), np.empty(B_null)
    q_init_null = np.array([p_pow[0], p_pow[1], 0.0, p_pow[2], p_pow[3]])
    pw_init_null = np.array([p_pow[0], p_pow[1], 0.0, float(np.log(150000/x0)), p_pow[2], p_pow[3]])
    r_avg = float(np.log(y.sum() / np.exp(np.log(x / x0)).sum()))
    rl_init_null = np.array([r_avg - 0.1, r_avg + 0.1, 1.5, np.log(0.8), p_pow[2], p_pow[3]])

    for b in range(B_null):
        ys = sim_nb2(x, x0, "power", p_pow, rng=rng)
        pp, lp = fast_nb2h(ys, x, x0, "power", p_pow)
        _, lq = fast_nb2h(ys, x, x0, "quadratic", q_init_null)
        _, lpw = fast_nb2h(ys, x, x0, "piecewise", pw_init_null, extra={"tau": 0.0}, zc_grid=zc_g)
        _, lrl1 = fast_nb2h(ys, x, x0, "rate_logistic", rl_init_null)
        _, lrl2 = fast_nb2h(ys, x, x0, "rate_logistic", p_rl)
        nq[b] = max(0.0, 2.0 * (lq - lp))
        npw[b] = max(0.0, 2.0 * (lpw - lp))
        nrl[b] = max(0.0, 2.0 * (max(lrl1, lrl2) - lp))

    # 2. H0 spatial GP (naive non-spatial test FPR!)
    sq, srl = np.empty(B_sp), np.empty(B_sp)
    for b in range(B_sp):
        u_draw = Z_sp @ rng.normal(0.0, sig_sp, size=Z_sp.shape[1]) - 0.5 * u_var
        ys = sim_nb2(x, x0, "power", p_gp, u=u_draw, rng=rng)
        _, lp = fast_nb2h(ys, x, x0, "power", p_pow)
        _, lq = fast_nb2h(ys, x, x0, "quadratic", q_init_null)
        _, lrl1 = fast_nb2h(ys, x, x0, "rate_logistic", rl_init_null)
        _, lrl2 = fast_nb2h(ys, x, x0, "rate_logistic", p_rl)
        sq[b] = max(0.0, 2.0 * (lq - lp))
        srl[b] = max(0.0, 2.0 * (max(lrl1, lrl2) - lp))

    # 3. H1 planted rate_logistic
    rec = np.empty((B_alt, 6)); aq, arl = np.empty(B_alt), np.empty(B_alt)
    for b in range(B_alt):
        ys = sim_nb2(x, x0, "rate_logistic", p_rl, rng=rng)
        _, lp = fast_nb2h(ys, x, x0, "power", p_pow)
        _, lq = fast_nb2h(ys, x, x0, "quadratic", p_quad)
        pr, lrl = fast_nb2h(ys, x, x0, "rate_logistic", p_rl)
        rec[b] = pr; aq[b] = 2 * (lq - lp); arl[b] = 2 * (lrl - lp)

    conv = [{"B": B_s, "q95_quad": float(np.quantile(nq[:B_s], 0.95)),
             "q95_pw_davies": float(np.quantile(npw[:B_s], 0.95)),
             "q95_rl": float(np.quantile(nrl[:B_s], 0.95))}
            for B_s in (50, 100, 150, B_null) if B_s <= B_null]
    out = {
        "observed_lrt": {"quad": float(obs_q), "pw_davies": float(obs_pw), "rl": float(obs_rl)},
        "null_nonspatial": {
            "B": B_null,
            "quad_q95": float(np.quantile(nq, 0.95)), "quad_q99": float(np.quantile(nq, 0.99)),
            "quad_p_boot": float((np.sum(nq >= obs_q) + 1) / (B_null + 1)),
            "quad_fpr_chi2_005": float(np.mean(nq > 3.841)),
            "pw_q95": float(np.quantile(npw, 0.95)), "pw_q99": float(np.quantile(npw, 0.99)),
            "pw_p_boot": float((np.sum(npw >= obs_pw) + 1) / (B_null + 1)),
            "rl_q95": float(np.quantile(nrl, 0.95)), "rl_q99": float(np.quantile(nrl, 0.99)),
            "rl_p_boot": float((np.sum(nrl >= obs_rl) + 1) / (B_null + 1)),
            "rl_fpr_chi2_df2_005": float(np.mean(nrl > 5.991)),
            "convergence": conv,
        },
        "null_spatial_gp_naive_test": {
            "B": B_sp, "sigma_sp_true": float(sig_sp),
            "quad_q95": float(np.quantile(sq, 0.95)), "quad_fpr_chi2_005": float(np.mean(sq > 3.841)),
            "quad_p_naive_boot": float((np.sum(sq >= obs_q) + 1) / (B_sp + 1)),
            "rl_q95": float(np.quantile(srl, 0.95)), "rl_fpr_chi2_df2_005": float(np.mean(srl > 5.991)),
            "rl_p_naive_boot": float((np.sum(srl >= obs_rl) + 1) / (B_sp + 1)),
        },
        "planted_rate_logistic": {
            "B": B_alt, "p_true": [float(v) for v in p_rl],
            "p_mean": [float(v) for v in np.mean(rec, axis=0)],
            "p_sd": [float(v) for v in np.std(rec, axis=0, ddof=1)],
            "xc_true": float(x0 * np.exp(p_rl[2])),
            "xc_median": float(np.median(x0 * np.exp(rec[:, 2]))),
            "xc_iqr": [float(v) for v in np.quantile(x0 * np.exp(rec[:, 2]), [0.25, 0.75])],
            "power_rl_at_null95": float(np.mean(arl > np.quantile(nrl, 0.95))),
            "power_q_at_null95": float(np.mean(aq > np.quantile(nq, 0.95))),
        },
    }
    print(f"  SBC null (B={B_null}): q95 quad={out['null_nonspatial']['quad_q95']:.2f} (p={out['null_nonspatial']['quad_p_boot']:.4f}), "
          f"pw={out['null_nonspatial']['pw_q95']:.2f} (p={out['null_nonspatial']['pw_p_boot']:.4f}), "
          f"rl={out['null_nonspatial']['rl_q95']:.2f} (p={out['null_nonspatial']['rl_p_boot']:.4f})", flush=True)
    print(f"  SBC spatial-H0 naive FPR: quad={out['null_spatial_gp_naive_test']['quad_fpr_chi2_005']:.3f} (q95={out['null_spatial_gp_naive_test']['quad_q95']:.2f}), "
          f"rl={out['null_spatial_gp_naive_test']['rl_fpr_chi2_df2_005']:.3f} (q95={out['null_spatial_gp_naive_test']['rl_q95']:.2f})", flush=True)
    print(f"  SBC planted H1 power: rl={out['planted_rate_logistic']['power_rl_at_null95']:.3f}, quad={out['planted_rate_logistic']['power_q_at_null95']:.3f}", flush=True)
    return out


def convergence_checks(y, x, lat, lon, x0):
    conv = {}
    tol_rows = []
    for gtol, ftol in [(1e-5, 1e-8), (1e-7, 1e-10), (1e-9, 1e-12), (1e-11, 1e-14)]:
        fr = M.fit_count_model(y, x, "rate_logistic", "nb2_het", x0=x0, n_starts=6, gtol=gtol, ftol=ftol)
        tol_rows.append({"gtol": gtol, "ftol": ftol, "loglik": float(fr["loglik"]),
                         "xc": float(x0 * np.exp(fr["params"][2])), "max_grad": float(fr["max_grad"])})
    conv["optimizer_tol"] = tol_rows

    tau_rows = []
    for tau in (0.5, 0.2, 0.05, 0.01, 0.0):
        fpw = M.fit_count_model(y, x, "piecewise", "nb2_het", x0=x0, pw_tau=tau, profile_zc_grid=25)
        tau_rows.append({"tau": tau, "loglik": float(fpw["loglik"]),
                         "b1": float(fpw["params"][1]), "db": float(fpw["params"][2]),
                         "xc": float(x0 * np.exp(fpw["params"][3]))})
    conv["piecewise_tau"] = tau_rows

    spl_rows = []
    x_eval = np.array([3000., 10000., 30000., 100000., 300000., 1000000., 3000000.])
    for K in (3, 4, 5, 6, 8, 12):
        fs = M.fit_count_model(y, x, f"spline_{K}", "nb2_het", x0=x0, n_starts=4)
        bs, _ = M.local_slope_curve(fs, x_eval)
        spl_rows.append({"K": K, "k_params": int(fs["k"]), "loglik": float(fs["loglik"]),
                         "aic": float(fs["aic"]), "bic": float(fs["bic"]),
                         "beta_at_pts": [float(v) for v in bs]})
    conv["spline_knots"] = {"x_eval": [float(v) for v in x_eval], "rows": spl_rows}

    Z_sp, _, _ = M.build_lowrank_matern32_basis(lat, lon, M=100, seed=0)
    is_rows = []
    for S in (100, 400, 1600, 4000):
        fg = M.fit_lowrank_gp_nb2(y, x, Z_sp, mean_spec="rate_logistic", het=True, x0=x0, is_samples=S, seed=99)
        is_rows.append({"S": S, "laplace_ll": float(fg["loglik"]), "is_ll": float(fg["is_ll"]),
                        "is_se": float(fg["is_se"]), "is_ess": float(fg["is_ess"]),
                        "diff_is_minus_lap": float(fg["is_ll"] - fg["loglik"])})
    conv["laplace_vs_is_M100"] = is_rows
    return conv


def main():
    sys.stdout.reconfigure(line_buffering=True)
    t0 = time.time()
    df = pd.read_csv(os.path.join(ROOT, "data", "brazil_2010.csv"))
    y, x = df["aids"].values.astype(float), df["pop"].values.astype(float)
    lat, lon, uf = df["lat"].values, df["lon"].values, df["uf"].values
    x0 = float(np.exp(np.mean(np.log(x))))
    inits_br = get_full_inits(y, x, x0)

    out = {}
    print("=== 1. Spatial Block CV (Brazil AIDS 2010) ===", flush=True)
    xyz = M.latlon_to_xyz(lat, lon)
    cv_res = {"uf_27": spatial_block_cv(y, x, uf, x0, inits_br, "br_aids_uf27")}
    for B_blk in (10, 20, 40):
        blk = KMeans(n_clusters=B_blk, random_state=42, n_init=10).fit_predict(xyz)
        cv_res[f"kmeans_{B_blk}"] = spatial_block_cv(y, x, blk, x0, inits_br, f"br_aids_km{B_blk}")
    out["spatial_cv_brazil_aids"] = cv_res

    print("=== 1b. Spatial Block CV (US COVID 2020) ===", flush=True)
    us = pd.read_csv(os.path.join(ROOT, "data", "us_covid_counties.csv"))
    us = us[us["contig"] == 1].reset_index(drop=True)
    xu = us["pop"].values.astype(float); x0u = float(np.exp(np.mean(np.log(xu))))
    ym = us["deaths_2020_05_01"].values.astype(float)
    yd = us["deaths_2020_12_31"].values.astype(float)
    out["spatial_cv_us_covid"] = {
        "2020_05_01_states": spatial_block_cv(ym, xu, us["state_fips"].values, x0u, get_full_inits(ym, xu, x0u), "us_may20"),
        "2020_12_31_states": spatial_block_cv(yd, xu, us["state_fips"].values, x0u, get_full_inits(yd, xu, x0u), "us_dec20"),
    }

    print("=== 2. Spatial Block Bootstrap (Brazil AIDS 2010) ===", flush=True)
    blk30 = KMeans(n_clusters=30, random_state=7, n_init=10).fit_predict(xyz)
    out["block_bootstrap_uf27"] = spatial_block_bootstrap(y, x, uf, x0, inits_br, B=250, seed=1)
    out["block_bootstrap_km30"] = spatial_block_bootstrap(y, x, blk30, x0, inits_br, B=250, seed=2)

    print("=== 3. SBC / Parametric Bootstrap ===", flush=True)
    out["sbc"] = sbc_parametric_bootstrap(y, x, lat, lon, x0, inits_br, B_null=200, B_sp=80, B_alt=80, seed=10)

    print("=== 4. Convergence Checks ===", flush=True)
    out["convergence"] = convergence_checks(y, x, lat, lon, x0)
    print("  Opt tol diff:", out["convergence"]["optimizer_tol"][-1]["loglik"] - out["convergence"]["optimizer_tol"][0]["loglik"], flush=True)
    print("  Laplace vs IS (S=4000):", out["convergence"]["laplace_vs_is_M100"][-1], flush=True)

    out["runtime_sec"] = float(time.time() - t0)
    out_path = os.path.join(RES_DIR, "stage3_cv_boot_sbc_conv.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
