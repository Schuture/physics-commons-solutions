#!/usr/bin/env python3
"""Stage 1: Brazil AIDS 2010 — literature ablation, full factorial zero/dispersion
table, spatial UF-FE / Low-rank GP / full 5565-node Leroux-CAR GLMM, Moran's I,
and within-region stratification."""
import json
import os
import sys
import time
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT)
import models as M

RES_DIR = os.path.join(ROOT, "results")
os.makedirs(RES_DIR, exist_ok=True)


def serialize_fit(f, extra_fields=None):
    d = {
        "mean_spec": f["mean_spec"],
        "family": f["family"],
        "zi_deg": int(f.get("zi_deg", 0)),
        "n": int(f["n"]),
        "k": int(f["k"]),
        "x0": float(f["x0"]),
        "params": [float(v) for v in f["params"]],
        "se": [None if not np.isfinite(v) else float(v) for v in f["se"]],
        "loglik": float(f["loglik"]),
        "aic": float(f["aic"]),
        "bic": float(f["bic"]),
        "success": bool(f["success"]),
        "max_grad": float(f["max_grad"]),
    }
    for key in ("rho", "tau", "sigma_sp", "u_sd", "is_ll", "is_se", "is_ess"):
        if key in f and f[key] is not None:
            d[key] = float(f[key])
    if extra_fields:
        d.update(extra_fields)
    return d


def bin_calibration(y, x, fit, bins=None):
    if bins is None:
        bins = [0, 5000, 10000, 20000, 50000, 100000, 300000, 1e6, 2e7]
    z = np.log(x / fit["x0"])
    ln_x0 = np.log(fit["x0"])
    km = M.mean_nparams(fit["mean_spec"], fit["extra"])
    log_mu = np.clip(M.eval_log_mean(fit["params"][:km], z, ln_x0, fit["mean_spec"], fit["extra"]), -30, 25)
    mu = np.exp(log_mu)
    rest = fit["params"][km:]
    fam = fit["family"]
    if fam == "poisson":
        p0 = np.exp(-mu)
        var_pred = mu
        mean_pred = mu
    elif fam in ("nb2", "nb1", "nbp", "nb2_het", "nb2_het2"):
        if fam == "nb2":
            r = np.exp(-rest[0]) * np.ones_like(mu)
        elif fam == "nb1":
            r = mu / np.exp(rest[0])
        elif fam == "nbp":
            r = np.exp((2.0 - rest[1]) * log_mu - rest[0])
        elif fam == "nb2_het":
            r = np.exp(-(rest[0] + rest[1] * z))
        else:
            r = np.exp(-(rest[0] + rest[1] * z + rest[2] * z * z))
        p0 = np.exp(M.logpmf_nb_logr(np.zeros_like(mu), log_mu, np.log(np.clip(r, 1e-10, 1e18))))
        var_pred = mu + mu * mu / r
        mean_pred = mu
    elif fam in ("zinb2", "zinb2_het"):
        from scipy.special import expit
        if fam == "zinb2":
            r = np.exp(-rest[0]) * np.ones_like(mu); eta = rest[1:]
        else:
            r = np.exp(-(rest[0] + rest[1] * z)); eta = rest[2:]
        lp = eta[0] if fit["zi_deg"] == 0 else eta[0] + eta[1] * z
        pi = expit(np.clip(lp, -20, 20))
        p0_nb = np.exp(M.logpmf_nb_logr(np.zeros_like(mu), log_mu, np.log(np.clip(r, 1e-10, 1e18))))
        p0 = pi + (1 - pi) * p0_nb
        mean_pred = (1 - pi) * mu
        var_pred = (1 - pi) * (mu + mu * mu / r + pi * mu * mu)
    else:
        return []
    df_c = pd.DataFrame({"x": x, "y": y, "mp": mean_pred, "vp": var_pred, "p0": p0})
    df_c["bin"] = pd.cut(df_c["x"], bins=bins)
    out = []
    for b, g in df_c.groupby("bin", observed=True):
        m_obs = float(g["y"].mean())
        m_prd = float(g["mp"].mean())
        v_obs = float(g["y"].var(ddof=1)) if len(g) > 1 else 0.0
        # Total predicted variance = E[Var(Y|x)] + Var(E[Y|x])
        v_prd = float(g["vp"].mean() + g["mp"].var(ddof=0))
        z_obs = float((g["y"] == 0).mean())
        z_prd = float(g["p0"].mean())
        out.append({
            "bin": str(b), "n": int(len(g)),
            "mean_obs": m_obs, "mean_pred": m_prd,
            "zero_obs": z_obs, "zero_pred": z_prd,
            "fano_obs": v_obs / m_obs if m_obs > 0 else None,
            "fano_pred": v_prd / m_prd if m_prd > 0 else None,
        })
    return out


def main():
    t0 = time.time()
    df = pd.read_csv(os.path.join(ROOT, "data", "brazil_2010.csv"))
    y = df["aids"].values.astype(float)
    x = df["pop"].values.astype(float)
    lat = df["lat"].values
    lon = df["lon"].values
    uf = df["uf"].values
    region = df["region"].values
    x0 = float(np.exp(np.mean(np.log(x))))
    results = {"x0": x0, "n": len(df)}

    # Quick flush printing helper
    import functools
    pflush = functools.partial(print, flush=True)
    # ------------------------------------------------------------------
    # 1. Literature ablation: N=1812 (y>0) vs N=4372 (in_aids_dat) vs N=5565 (full)
    # ------------------------------------------------------------------
    pflush("=== 1. Literature Ablation (subsetting zeros) ===")
    ablation = {}
    for label, mask in [
        ("pos_only_1812", y > 0),
        ("in_aids_dat_4372", df["in_aids_dat"].values == 1),
        ("full_5565", np.ones(len(df), dtype=bool)),
    ]:
        ys, xs = y[mask], x[mask]
        x0s = float(np.exp(np.mean(np.log(xs))))
        # OLS on log y (only defined for y>0)
        sub = {"n": int(mask.sum()), "zeros": int((ys == 0).sum()), "sum_y": int(ys.sum())}
        if (ys > 0).all():
            b_ols, c_ols = np.polyfit(np.log(xs), np.log(ys), 1)
            sub["ols_loglog_beta"] = float(b_ols)
            # Leitao 2016 log-normal free delta
            fln = M.fit_cont_model(ys, xs, "power", "lognormal_het", x0=x0s)
            sub["lognormal_het_power"] = serialize_fit(fln)
            # Ribeiro 2019 style: a + b*x^beta on raw y (nonlinear LS)
            from scipy.optimize import least_squares
            def res_rib(p):
                return ys - (p[0] + p[1] * (xs ** p[2]))
            rr = least_squares(res_rib, [-1.0, 1e-4, 1.0])
            sub["ribeiro_nls_a_b_beta"] = [float(v) for v in rr.x]
            # Fixed beta=1: a + b*x
            X1 = np.column_stack([np.ones_like(xs), xs])
            ab, *_ = np.linalg.lstsq(X1, ys, rcond=None)
            sub["ribeiro_ols_a_b"] = [float(ab[0]), float(ab[1]), float(-ab[0] / ab[1])]
        else:
            # OLS on log(y+1) just as diagnostic
            b_ols1, _ = np.polyfit(np.log(xs), np.log1p(ys), 1)
            sub["ols_log_yp1_beta"] = float(b_ols1)
        for ms in ("power", "quadratic", "piecewise", "rate_logistic"):
            fn = M.fit_count_model(ys, xs, ms, "nb2_het", x0=x0s, profile_zc_grid=19)
            sub[f"nb2_het_{ms}"] = serialize_fit(fn)
        fp = M.fit_count_model(ys, xs, "power", "poisson", x0=x0s)
        sub["poisson_power"] = serialize_fit(fp)
        ablation[label] = sub
        pflush(f"  {label}: pois_b={fp['params'][1]:.3f}, nb2het_pow_b={sub['nb2_het_power']['params'][1]:.3f}, "
              f"nb2het_quad_b2={sub['nb2_het_quadratic']['params'][2]:.4f}, "
              f"dAIC(ratelog-pow)={sub['nb2_het_rate_logistic']['aic']-sub['nb2_het_power']['aic']:.2f}")
    results["ablation"] = ablation

    # ------------------------------------------------------------------
    # 2. Full factorial table on Brazil AIDS 2010 (N=5565, all zeros)
    # ------------------------------------------------------------------
    pflush("\n=== 2. Full Factorial Model Table (N=5565) ===")
    families = ["poisson", "nb2", "nb1", "nbp", "nb2_het", "nb2_het2", "zinb2", "zinb2_het", "hnb2", "hnb2_het"]
    mean_specs = ["iso", "power", "affine_pos", "threshold_hard", "shifted_power", "quadratic", "cubic", "piecewise", "rate_logistic", "spline_5"]
    fits = {}
    table = []
    for fam in families:
        for ms in mean_specs:
            # Skip redundant threshold_hard / affine_pos on all ZINB/HNB variants except core ones
            if fam in ("zinb2", "hnb2", "nb1", "nb2_het2") and ms in ("affine_pos", "threshold_hard", "shifted_power", "spline_5"):
                continue
            extra = {"eta": 1e-4} if ms == "threshold_hard" else None
            zd = 1
            f = M.fit_count_model(y, x, ms, fam, x0=x0, zi_deg=zd, n_starts=5, profile_zc_grid=21, extra=extra)
            fits[(fam, ms)] = f
            table.append(serialize_fit(f))
            if fam in ("poisson", "nb2", "nbp", "nb2_het", "zinb2_het", "hnb2_het"):
                pflush(f"  {fam:10s} | {ms:14s} | k={f['k']:2d} | ll={f['loglik']:9.2f} | AIC={f['aic']:9.2f} | BIC={f['bic']:9.2f}")

    # Also test threshold_hard sensitivity to floor eta = 1e-2, 1e-4, 1e-6, 1e-8
    th_sens = {}
    for eta in (1e-2, 1e-4, 1e-6, 1e-8):
        ft = M.fit_count_model(y, x, "threshold_hard", "nb2_het", x0=x0, extra={"eta": eta})
        th_sens[str(eta)] = serialize_fit(ft)
    results["threshold_hard_eta_sensitivity"] = th_sens
    # Also count positive cities below Ribeiro's Pc = 10090
    results["pos_below_ribeiro_Pc_10090"] = {
        "n_cities_below": int((x < 10090).sum()),
        "n_pos_below": int(((x < 10090) & (y > 0)).sum()),
        "n_deaths_below": int(y[x < 10090].sum()),
    }

    # Also test ZINB with constant pi (zi_deg=0) and quadratic pi (zi_deg=2)
    zi_extra = {}
    for zd in (0, 1, 2):
        fz = M.fit_count_model(y, x, "rate_logistic", "zinb2_het", x0=x0, zi_deg=zd, n_starts=6)
        zi_extra[f"zinb2_het_ratelog_zideg{zd}"] = serialize_fit(fz)
        fzp = M.fit_count_model(y, x, "power", "zinb2_het", x0=x0, zi_deg=zd, n_starts=6)
        zi_extra[f"zinb2_het_power_zideg{zd}"] = serialize_fit(fzp)
    results["zi_degree_checks"] = zi_extra
    results["factorial_table"] = table

    # Pairwise Vuong tests (BIC-corrected and AIC-corrected)
    vuong_pairs = [
        (("nb2_het", "rate_logistic"), ("nb2_het", "power")),
        (("nb2_het", "rate_logistic"), ("nb2_het", "quadratic")),
        (("nb2_het", "rate_logistic"), ("nb2_het", "piecewise")),
        (("nb2_het", "rate_logistic"), ("nb2_het", "affine_pos")),
        (("nb2_het", "rate_logistic"), ("nb2_het", "shifted_power")),
        (("nb2_het", "piecewise"), ("nb2_het", "power")),
        (("nb2_het", "quadratic"), ("nb2_het", "power")),
        (("nb2_het", "rate_logistic"), ("hnb2_het", "rate_logistic")),
        (("nb2_het", "rate_logistic"), ("zinb2_het", "rate_logistic")),
        (("nb2_het", "rate_logistic"), ("nb2", "rate_logistic")),
        (("nb2_het", "rate_logistic"), ("poisson", "rate_logistic")),
    ]
    vuongs = []
    for k1, k2 in vuong_pairs:
        zb, pb = M.vuong_test(fits[k1], fits[k2], bic_corr=True)
        za, pa = M.vuong_test(fits[k1], fits[k2], bic_corr=False)
        vuongs.append({"m1": f"{k1[0]}|{k1[1]}", "m2": f"{k2[0]}|{k2[1]}", "z_bic": zb, "p_bic": pb, "z_aic": za, "p_aic": pa})
    results["vuong_tests"] = vuongs

    # Dunn-Smyth residual KS + bin-by-bin calibration for key models
    print("\n=== 3. Residual Diagnostics & Calibration ===")
    diag = {}
    A_del = M.build_delaunay_adj(lat, lon)
    A_k10 = M.build_knn_adj(lat, lon, k=10)
    for key in [
        ("poisson", "power"), ("nb2", "power"), ("nb2_het", "power"),
        ("nb2_het", "quadratic"), ("nb2_het", "piecewise"),
        ("nb2_het", "rate_logistic"), ("zinb2_het", "rate_logistic"),
    ]:
        f = fits[key]
        rq, ks_s, ks_p = M.dunn_smyth_residuals_count(y, x, f, seed=42)
        mi_del = M.morans_i(rq, A_del, n_perm=199, seed=1)
        mi_k10 = M.morans_i(rq, A_k10, n_perm=199, seed=2)
        bcal = bin_calibration(y, x, f)
        diag[f"{key[0]}|{key[1]}"] = {
            "ds_ks_stat": ks_s, "ds_ks_p": ks_p,
            "moran_del": mi_del, "moran_k10": mi_k10,
            "bin_calibration": bcal,
        }
        print(f"  {key[0]:10s}|{key[1]:14s} | KS={ks_s:.4f} (p={ks_p:.3f}) | Moran_del={mi_del['I']:.4f} (z={mi_del['z']:.2f})")
    results["diagnostics"] = diag

    # Local slope beta(x) curves on grid
    x_grid = np.geomspace(1000, 1e7, 41)
    curves = {"x_grid": [float(v) for v in x_grid]}
    for ms in ("power", "quadratic", "cubic", "piecewise", "rate_logistic", "spline_5"):
        b_c, m_c = M.local_slope_curve(fits[("nb2_het", ms)], x_grid)
        curves[f"nb2_het_{ms}"] = {"beta": [float(v) for v in b_c], "mean": [float(v) for v in m_c]}
    # Also spline_5 marginal rate curves for key population points
    for ms in ("power", "quadratic", "piecewise", "rate_logistic"):
        p_pts = np.array([2000, 5000, 10000, 20000, 50000, 100000, 200000, 500000, 1000000, 5000000], dtype=float)
        bp, mp = M.local_slope_curve(fits[("nb2_het", ms)], p_pts)
        curves[f"pts_nb2_het_{ms}"] = {"x": [float(v) for v in p_pts], "beta": [float(v) for v in bp], "rate100k": [float(1e5 * mv / xv) for mv, xv in zip(mp, p_pts)]}
    results["slope_curves"] = curves

    # Piecewise profile likelihood curve over zc
    zc_prof = np.linspace(np.log(3000 / x0), np.log(1500000 / x0), 35)
    prof_ll = []
    for zc in zc_prof:
        fp = M.fit_count_model(y, x, "piecewise", "nb2_het", x0=x0, extra={"tau": 0.0},
                               init_params=np.array([-1.1, 1.38, -0.32, zc, -0.34, -0.29]), n_starts=1)
        # Re-fit with zc fixed
        from scipy.optimize import minimize
        z_arr = np.log(x / x0)
        def nll_zc(q):
            pp = np.array([q[0], q[1], q[2], zc, q[3], q[4]])
            return -float(np.sum(M.count_loglik_vec(y, z_arr, np.log(x0), pp, "piecewise", "nb2_het", {"tau": 0.0})))
        r = minimize(nll_zc, np.array([-1.1, 1.38, -0.32, -0.34, -0.29]), method="L-BFGS-B",
                     bounds=[(-25, 25), (-10, 10), (-10, 10), (-14, 8), (-5, 5)])
        prof_ll.append(-float(r.fun))
    results["piecewise_profile"] = {
        "xc": [float(x0 * np.exp(zc)) for zc in zc_prof],
        "loglik": prof_ll,
    }

    # ------------------------------------------------------------------
    # 4. Spatial Autocorrelation Models
    # ------------------------------------------------------------------
    print("\n=== 4. Spatial Models (UF FE, Low-rank GP, Leroux-CAR GLMM) ===")
    spatial_res = {}

    # 4a. 27 UF fixed effects
    uf_fits = {}
    for ms in ("iso", "power", "quadratic", "cubic", "piecewise", "rate_logistic", "spline_5"):
        fu = M.fit_uf_fe_nb2(y, x, uf, mean_spec=ms, het=True, x0=x0, profile_zc_grid=21)
        uf_fits[ms] = fu
        # Residual Moran's I after UF FE
        from scipy.stats import nbinom as sp_nbinom
        rng = np.random.default_rng(42)
        mu_u = np.exp(fu["log_mu"]); r_u = np.exp(-fu["log_alpha"])
        p_u = np.clip(r_u / (r_u + mu_u), 1e-15, 1 - 1e-15)
        Fh = sp_nbinom.cdf(y, r_u, p_u); Fl = np.where(y > 0, sp_nbinom.cdf(y - 1, r_u, p_u), 0.0)
        from scipy.stats import norm
        rq_u = norm.ppf(np.clip(rng.uniform(Fl, Fh), 1e-12, 1 - 1e-12))
        mi_u = M.morans_i(rq_u, A_del, n_perm=199, seed=3) if ms in ("power", "rate_logistic") else None
        spatial_res[f"uf_fe_{ms}"] = serialize_fit(fu, {"moran_del": mi_u} if mi_u else None)
        print(f"  UF-FE  | {ms:14s} | k={fu['k']:2d} | ll={fu['loglik']:9.2f} | AIC={fu['aic']:9.2f} | BIC={fu['bic']:9.2f}"
              + (f" | Moran_del={mi_u['I']:.4f} (z={mi_u['z']:.2f})" if mi_u else ""))

    # 4b. Low-rank Matérn-3/2 Spatial GP (M=50, 100, 200, 400 — convergence!)
    gp_res = {}
    for M_knots in (50, 100, 200, 400):
        Z_sp, _, ell = M.build_lowrank_matern32_basis(lat, lon, M=M_knots, seed=0)
        for ms in ("power", "quadratic", "piecewise", "rate_logistic"):
            is_n = 1000 if (M_knots in (100, 200) and ms in ("power", "rate_logistic")) else 0
            zc_fix = float(fits[("nb2_het", "piecewise")]["params"][3]) if ms == "piecewise" else None
            fg = M.fit_lowrank_gp_nb2(y, x, Z_sp, mean_spec=ms, het=True, x0=x0, is_samples=is_n, seed=7, zc_fixed=zc_fix)
            mi_g = None
            if ms in ("power", "rate_logistic"):
                from scipy.stats import nbinom as sp_nbinom, norm
                rng = np.random.default_rng(42)
                mu_g = np.exp(fg["eta0"] + fg["u"]); r_g = np.exp(-fg["log_alpha"])
                p_g = np.clip(r_g / (r_g + mu_g), 1e-15, 1 - 1e-15)
                Fh = sp_nbinom.cdf(y, r_g, p_g); Fl = np.where(y > 0, sp_nbinom.cdf(y - 1, r_g, p_g), 0.0)
                rq_g = norm.ppf(np.clip(rng.uniform(Fl, Fh), 1e-12, 1 - 1e-12))
                mi_g = M.morans_i(rq_g, A_del, n_perm=99, seed=4)
            gp_res[f"M{M_knots}_{ms}"] = serialize_fit(fg, {"length_km": ell, "moran_del": mi_g} if mi_g else {"length_km": ell})
            is_str = f" | IS={fg['is_ll']:.2f}±{fg['is_se']:.2f}" if fg["is_ll"] is not None else ""
            m_str = f" | Moran={mi_g['I']:.4f}" if mi_g else ""
            pflush(f"  lrGP{M_knots:<3d}| {ms:14s} | k={fg['k']:2d} | ll={fg['loglik']:9.2f} | AIC={fg['aic']:9.2f} | sig={fg['sigma_sp']:.3f}{is_str}{m_str}")
    results["lowrank_gp"] = gp_res

    # Checkpoint after lrGP
    with open(os.path.join(RES_DIR, "stage1_brazil_aids_2010.json"), "w") as f:
        json.dump(results, f, indent=2)

    # 4c. Full 5565-node Leroux-CAR NB2-het GLMM (Delaunay primary + k=6,10,15 graph check!)
    car_res = {}
    zc_pw = float(fits[("nb2_het", "piecewise")]["params"][3])
    for gname, A_g in [("delaunay", A_del), ("knn6", M.build_knn_adj(lat, lon, 6)), ("knn10", A_k10), ("knn15", M.build_knn_adj(lat, lon, 15))]:
        ms_list = ("iso", "power", "quadratic", "cubic", "piecewise", "rate_logistic", "spline_5") if gname == "delaunay" else ("power", "quadratic", "rate_logistic")
        for ms in ms_list:
            do_se = (gname == "delaunay" and ms in ("power", "quadratic", "rate_logistic"))
            if gname == "delaunay" and ms == "piecewise":
                best_fc = None
                for xc_cand in np.geomspace(50000, 300000, 5):
                    fc_t = M.fit_leroux_car_nb2_laplace(y, x, lat, lon, A_g, mean_spec="piecewise", het=True, x0=x0, zc_fixed=float(np.log(xc_cand / x0)), max_outer=40, compute_se=False)
                    if best_fc is None or fc_t["loglik"] > best_fc["loglik"]:
                        best_fc = fc_t
                fc = best_fc
            else:
                fc = M.fit_leroux_car_nb2_laplace(y, x, lat, lon, A_g, mean_spec=ms, het=True, x0=x0, zc_fixed=(zc_pw if ms == "piecewise" else None), max_outer=45, compute_se=do_se)
            mi_c = None
            if ms in ("power", "rate_logistic"):
                from scipy.stats import nbinom as sp_nbinom, norm
                rng = np.random.default_rng(42)
                mu_c = np.exp(fc["eta0"] + fc["u"]); r_c = np.exp(-fc["log_alpha"])
                p_c = np.clip(r_c / (r_c + mu_c), 1e-15, 1 - 1e-15)
                Fh = sp_nbinom.cdf(y, r_c, p_c); Fl = np.where(y > 0, sp_nbinom.cdf(y - 1, r_c, p_c), 0.0)
                rq_c = norm.ppf(np.clip(rng.uniform(Fl, Fh), 1e-12, 1 - 1e-12))
                mi_c = M.morans_i(rq_c, A_g, n_perm=99, seed=5)
            extra_f = {"moran": mi_c} if mi_c else {}
            if ms == "piecewise" and fc.get("zc_fixed") is not None:
                extra_f["xc_best"] = float(x0 * np.exp(fc["zc_fixed"]))
            car_res[f"{gname}_{ms}"] = serialize_fit(fc, extra_f)
            m_str = f" | Moran={mi_c['I']:.4f} (z={mi_c['z']:.2f})" if mi_c else ""
            pflush(f"  CAR-{gname:8s} | {ms:14s} | k={fc['k']:2d} | ll={fc['loglik']:9.2f} | AIC={fc['aic']:9.2f} | BIC={fc['bic']:9.2f} | rho={fc['rho']:.4f} tau={fc['tau']:.3f} u_sd={fc['u_sd']:.3f}{m_str}")
            # Checkpoint each CAR model
            spatial_res["car"] = car_res
            results["spatial"] = spatial_res
            with open(os.path.join(RES_DIR, "stage1_brazil_aids_2010.json"), "w") as f:
                json.dump(results, f, indent=2)

    # Also check homoscedastic NB2 + Leroux-CAR (to verify het dispersion matters inside CAR too!)
    for ms in ("power", "quadratic", "rate_logistic"):
        fch = M.fit_leroux_car_nb2_laplace(y, x, lat, lon, A_del, mean_spec=ms, het=False, x0=x0, max_outer=45, compute_se=False)
        car_res[f"delaunay_nb2hom_{ms}"] = serialize_fit(fch)
        pflush(f"  CAR-hom      | {ms:14s} | k={fch['k']:2d} | ll={fch['loglik']:9.2f} | rho={fch['rho']:.4f} tau={fch['tau']:.3f}")

    # Also check degree / marginal variance correlation with log population!
    deg_del = np.asarray(A_del.sum(axis=1)).ravel()
    results["spatial_degree_logpop_corr"] = float(np.corrcoef(np.log(x), deg_del)[0, 1])
    # Compute exact marginal var v_i = tau^-1 (Q^-1)_ii via 200 Hutchinson probes for CAR-delaunay rate_logistic
    rl_car = car_res["delaunay_rate_logistic"]
    rho_rl, tau_rl = rl_car["rho"], rl_car["tau"]
    import scipy.sparse as sp, scipy.sparse.linalg as spla
    n = len(y)
    L_d = sp.diags(deg_del, format="csc") - A_del.tocsc()
    Q_rl = ((1.0 - rho_rl) * sp.eye(n, format="csc") + rho_rl * L_d).tocsc()
    luQ = spla.splu(Q_rl, permc_spec="MMD_AT_PLUS_A")
    rng = np.random.default_rng(123)
    diag_est = np.zeros(n)
    S_h = 200
    for _ in range(S_h):
        rv = rng.choice([-1.0, 1.0], size=n)
        diag_est += rv * luQ.solve(rv)
    diag_est /= S_h
    v_i = diag_est / tau_rl
    # Also exact correlation between v_i and log(x)
    corr_v_z = float(np.corrcoef(v_i, np.log(x))[0, 1])
    # Slope of v_i / 2 on z = log(x/x0): potential Jensen shift bias in beta!
    slope_halfv = float(np.polyfit(np.log(x / x0), 0.5 * v_i, 1)[0])
    results["car_marginal_var_check"] = {
        "mean_vi": float(np.mean(v_i)), "std_vi": float(np.std(v_i)),
        "corr_vi_logpop": corr_v_z, "slope_half_vi_on_logpop": slope_halfv,
        "q05_q50_q95_vi": [float(q) for q in np.quantile(v_i, [0.05, 0.5, 0.95])],
    }
    print(f"  CAR Jensen check: mean(v_i)={np.mean(v_i):.3f}, std={np.std(v_i):.3f}, corr(v_i,logx)={corr_v_z:.3f}, slope(0.5*v_i, logx)={slope_halfv:.4f}")

    # Store CAR-delaunay spatial field + beta curves for plotting
    spatial_res["car"] = car_res
    results["spatial"] = spatial_res

    # ------------------------------------------------------------------
    # 5. Within-macro-region fits (5 independent regions!)
    # ------------------------------------------------------------------
    print("\n=== 5. Within Macro-Region Fits ===")
    reg_names = {1: "North", 2: "Northeast", 3: "Southeast", 4: "South", 5: "Center-West"}
    reg_res = {}
    for rcode, rname in reg_names.items():
        mask = region == rcode
        yr, xr = y[mask], x[mask]
        x0r = float(np.exp(np.mean(np.log(xr))))
        fp = M.fit_count_model(yr, xr, "power", "nb2_het", x0=x0r)
        fq = M.fit_count_model(yr, xr, "quadratic", "nb2_het", x0=x0r)
        fr = M.fit_count_model(yr, xr, "rate_logistic", "nb2_het", x0=x0r)
        reg_res[rname] = {
            "n": int(mask.sum()), "zeros": int((yr == 0).sum()), "sum_y": int(yr.sum()),
            "power": serialize_fit(fp), "quadratic": serialize_fit(fq), "rate_logistic": serialize_fit(fr),
            "lrt_quad_vs_pow": float(2 * (fq["loglik"] - fp["loglik"])),
            "lrt_ratelog_vs_pow": float(2 * (fr["loglik"] - fp["loglik"])),
        }
        print(f"  {rname:12s} n={mask.sum():4d} zeros={int((yr==0).sum()):4d} | b_pow={fp['params'][1]:.3f} | b2={fq['params'][2]:+.4f} (LRT={2*(fq['loglik']-fp['loglik']):.2f}) | RL_LRT={2*(fr['loglik']-fp['loglik']):.2f}")
    results["regions"] = reg_res

    results["runtime_sec"] = float(time.time() - t0)
    out_path = os.path.join(RES_DIR, "stage1_brazil_aids_2010.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved {out_path} in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
