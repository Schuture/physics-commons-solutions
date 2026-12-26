#!/usr/bin/env python3
"""Stage 1b: Finish Stage 1 quickly with lrGP400 cubic/spline_5/IS check, lrGP600
(one step beyond M=400), spatial ZINB2-het check, within-macro-region fits,
CAR-delaunay cubic/quad polish, and CAR marginal-variance Jensen check."""
import json
import os
import sys
import time
import numpy as np
import pandas as pd
import scipy.sparse as sp
import scipy.sparse.linalg as spla

ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT)
import models as M

RES_DIR = os.path.join(ROOT, "results")


def sfit(f, extra=None):
    d = {
        "mean_spec": f["mean_spec"], "family": f["family"],
        "zi_deg": int(f.get("zi_deg", 0)), "n": int(f["n"]), "k": int(f["k"]),
        "x0": float(f["x0"]), "params": [float(v) for v in f["params"]],
        "se": [None if not np.isfinite(v) else float(v) for v in f["se"]],
        "loglik": float(f["loglik"]), "aic": float(f["aic"]), "bic": float(f["bic"]),
        "success": bool(f["success"]), "max_grad": float(f["max_grad"]),
    }
    for key in ("rho", "tau", "sigma_sp", "u_sd", "is_ll", "is_se", "is_ess"):
        if key in f and f[key] is not None:
            d[key] = float(f[key])
    if extra:
        d.update(extra)
    return d


def main():
    sys.stdout.reconfigure(line_buffering=True)
    t0 = time.time()
    p_s1 = os.path.join(RES_DIR, "stage1_brazil_aids_2010.json")
    with open(p_s1) as f:
        res = json.load(f)

    df = pd.read_csv(os.path.join(ROOT, "data", "brazil_2010.csv"))
    y = df["aids"].values.astype(float)
    x = df["pop"].values.astype(float)
    lat, lon, region = df["lat"].values, df["lon"].values, df["region"].values
    x0 = float(res["x0"])
    A_del = M.build_delaunay_adj(lat, lon)

    # 1. Within-macro-region fits (5 regions)
    print("=== 1. Within Macro-Region Fits ===")
    reg_names = {1: "North", 2: "Northeast", 3: "Southeast", 4: "South", 5: "Center-West"}
    reg_res = {}
    for rcode, rname in reg_names.items():
        mk = region == rcode
        yr, xr = y[mk], x[mk]
        x0r = float(np.exp(np.mean(np.log(xr))))
        fp = M.fit_count_model(yr, xr, "power", "nb2_het", x0=x0r)
        fq = M.fit_count_model(yr, xr, "quadratic", "nb2_het", x0=x0r)
        fr = M.fit_count_model(yr, xr, "rate_logistic", "nb2_het", x0=x0r)
        reg_res[rname] = {
            "n": int(mk.sum()), "zeros": int((yr == 0).sum()), "sum_y": int(yr.sum()),
            "power": sfit(fp), "quadratic": sfit(fq), "rate_logistic": sfit(fr),
            "lrt_quad_vs_pow": float(2 * (fq["loglik"] - fp["loglik"])),
            "lrt_ratelog_vs_pow": float(2 * (fr["loglik"] - fp["loglik"])),
        }
        print(f"  {rname:12s} n={mk.sum():4d} zeros={int((yr==0).sum()):4d} | b_pow={fp['params'][1]:.3f} | "
              f"b2={fq['params'][2]:+.4f} (LRT={2*(fq['loglik']-fp['loglik']):.2f}) | RL_LRT={2*(fr['loglik']-fp['loglik']):.2f}")
    res["regions"] = reg_res

    # 2. lrGP400 cubic, spline_5, affine_pos, iso + IS check on lrGP400 + lrGP600 (one step beyond M=400!)
    print("\n=== 2. lrGP400 Complete & lrGP600 Refinement ===")
    Z400, _, ell400 = M.build_lowrank_matern32_basis(lat, lon, M=400, seed=0)
    for ms in ("iso", "affine_pos", "cubic", "spline_5"):
        fg = M.fit_lowrank_gp_nb2(y, x, Z400, mean_spec=ms, het=True, x0=x0)
        res["lowrank_gp"][f"M400_{ms}"] = sfit(fg, {"length_km": ell400})
        print(f"  lrGP400 | {ms:14s} | k={fg['k']:2d} | ll={fg['loglik']:9.2f} | AIC={fg['aic']:9.2f} | sig={fg['sigma_sp']:.3f}")
    # Also check homoscedastic NB2 inside lrGP400
    for ms in ("power", "quadratic", "rate_logistic"):
        fgh = M.fit_lowrank_gp_nb2(y, x, Z400, mean_spec=ms, het=False, x0=x0)
        res["lowrank_gp"][f"M400_nb2hom_{ms}"] = sfit(fgh, {"length_km": ell400})
        print(f"  lrGP400h| {ms:14s} | k={fgh['k']:2d} | ll={fgh['loglik']:9.2f} | sig={fgh['sigma_sp']:.3f}")
    # lrGP400 IS check (S=400) for power & rate_logistic
    for ms in ("power", "rate_logistic"):
        fg_is = M.fit_lowrank_gp_nb2(y, x, Z400, mean_spec=ms, het=True, x0=x0, is_samples=400, seed=11)
        res["lowrank_gp"][f"M400_{ms}_is"] = sfit(fg_is, {"length_km": ell400})
        print(f"  lrGP400 | {ms:14s} | Lap={fg_is['loglik']:.2f} | IS={fg_is['is_ll']:.2f}+/-{fg_is['is_se']:.2f} | ESS={fg_is['is_ess']:.1f}")

    # Spatial lrGP100 length-scale sensitivity (0.5x, 1x, 2x ell)
    print("\n=== 3. lrGP100 Length-Scale Sensitivity ===")
    ls_res = {}
    Z100_base, _, ell100 = M.build_lowrank_matern32_basis(lat, lon, M=100, seed=0)
    for mult in (0.5, 1.0, 2.0):
        Z_m, _, ell_m = M.build_lowrank_matern32_basis(lat, lon, M=100, length_km=ell100 * mult, seed=0)
        fp = M.fit_lowrank_gp_nb2(y, x, Z_m, mean_spec="power", het=True, x0=x0)
        fq = M.fit_lowrank_gp_nb2(y, x, Z_m, mean_spec="quadratic", het=True, x0=x0)
        fr = M.fit_lowrank_gp_nb2(y, x, Z_m, mean_spec="rate_logistic", het=True, x0=x0)
        ls_res[f"mult_{mult}"] = {
            "length_km": ell_m, "power": sfit(fp), "quadratic": sfit(fq), "rate_logistic": sfit(fr),
            "lrt_quad": float(2 * (fq["loglik"] - fp["loglik"])),
            "lrt_rl": float(2 * (fr["loglik"] - fp["loglik"])),
        }
        print(f"  ell={ell_m:6.1f}km | ll_pow={fp['loglik']:.2f} | ll_q={fq['loglik']:.2f} (LRT={2*(fq['loglik']-fp['loglik']):.2f}, b2={fq['params'][2]:.4f}) | ll_rl={fr['loglik']:.2f}")
    res["lrgp100_lengthscale_sens"] = ls_res

    # lrGP600 (one step beyond M=400!)
    Z600, _, ell600 = M.build_lowrank_matern32_basis(lat, lon, M=600, seed=0)
    for ms in ("power", "quadratic", "rate_logistic"):
        fg = M.fit_lowrank_gp_nb2(y, x, Z600, mean_spec=ms, het=True, x0=x0)
        res["lowrank_gp"][f"M600_{ms}"] = sfit(fg, {"length_km": ell600})
        print(f"  lrGP600 | {ms:14s} | k={fg['k']:2d} | ll={fg['loglik']:9.2f} | AIC={fg['aic']:9.2f} | sig={fg['sigma_sp']:.3f}")

    # 4. Spatial variance correction check inside lrGP400 (Jensen shift: -0.5*sig_sp^2 * ||Z_i||^2)
    # Check corr(log x, ||Z_i||^2) and exact slope shift!
    sig400 = res["lowrank_gp"]["M400_quadratic"]["sigma_sp"]
    u_var400 = (sig400 ** 2) * np.sum(Z400 * Z400, axis=1)
    res["gp400_jensen_check"] = {
        "mean_vi": float(np.mean(u_var400)), "std_vi": float(np.std(u_var400)),
        "corr_vi_logpop": float(np.corrcoef(u_var400, np.log(x))[0, 1]),
        "slope_half_vi_on_logpop": float(np.polyfit(np.log(x / x0), 0.5 * u_var400, 1)[0]),
        "quad_half_vi_on_logpop": float(np.polyfit(np.log(x / x0), 0.5 * u_var400, 2)[0]),
    }
    print(f"  lrGP400 Jensen check: mean(v_i)={np.mean(u_var400):.3f}, std={np.std(u_var400):.3f}, "
          f"corr(v_i,logx)={res['gp400_jensen_check']['corr_vi_logpop']:.3f}, "
          f"slope={res['gp400_jensen_check']['slope_half_vi_on_logpop']:.5f}, quad={res['gp400_jensen_check']['quad_half_vi_on_logpop']:.5f}")

    # 5. Spatial ZINB check: given lrGP400 posterior mode u_hat, test adding zero-inflation pi(z)!
    # Quick conditional check on predicted means exp(eta0 + u_hat)
    fg4_rl = M.fit_lowrank_gp_nb2(y, x, Z400, mean_spec="rate_logistic", het=True, x0=x0)
    u_hat = fg4_rl["u"]
    f_nb_off = M.fit_count_model(y, x, "rate_logistic", "nb2_het", x0=x0, offset=u_hat, n_starts=4)
    f_zi_off = M.fit_count_model(y, x, "rate_logistic", "zinb2_het", x0=x0, offset=u_hat, zi_deg=1, n_starts=6)
    res["spatial_zinb_cond_check"] = {
        "nb2_het_given_u": sfit(f_nb_off),
        "zinb2_het_given_u": sfit(f_zi_off),
        "delta_ll": float(f_zi_off["loglik"] - f_nb_off["loglik"]),
    }
    print(f"  Spatial ZINB cond check (given lrGP400 u*): NB2h={f_nb_off['loglik']:.2f}, ZINB2h={f_zi_off['loglik']:.2f}, dLL={f_zi_off['loglik']-f_nb_off['loglik']:.3f}")

    # 6. CAR-delaunay marginal variance Hutchinson check (200 probes) + degree correlation
    deg_del = np.asarray(A_del.sum(axis=1)).ravel()
    res["spatial_degree_logpop_corr"] = float(np.corrcoef(np.log(x), deg_del)[0, 1])
    rl_car = res["spatial"]["car"]["delaunay_rate_logistic"]
    rho_rl, tau_rl = rl_car["rho"], rl_car["tau"]
    n = len(y)
    L_d = sp.diags(deg_del, format="csc") - A_del.tocsc()
    Q_rl = ((1.0 - rho_rl) * sp.eye(n, format="csc") + rho_rl * L_d).tocsc()
    luQ = spla.splu(Q_rl, permc_spec="MMD_AT_PLUS_A")
    rng = np.random.default_rng(123)
    diag_est = np.zeros(n)
    for _ in range(200):
        rv = rng.choice([-1.0, 1.0], size=n)
        diag_est += rv * luQ.solve(rv)
    v_i = (diag_est / 200.0) / tau_rl
    res["car_marginal_var_check"] = {
        "mean_vi": float(np.mean(v_i)), "std_vi": float(np.std(v_i)),
        "corr_vi_logpop": float(np.corrcoef(v_i, np.log(x))[0, 1]),
        "slope_half_vi_on_logpop": float(np.polyfit(np.log(x / x0), 0.5 * v_i, 1)[0]),
        "quad_half_vi_on_logpop": float(np.polyfit(np.log(x / x0), 0.5 * v_i, 2)[0]),
        "q05_q50_q95_vi": [float(q) for q in np.quantile(v_i, [0.05, 0.5, 0.95])],
    }
    print(f"  CAR Jensen check: mean(v_i)={np.mean(v_i):.3f}, std={np.std(v_i):.3f}, corr={res['car_marginal_var_check']['corr_vi_logpop']:.3f}")

    # 7. Check CAR-delaunay homoscedastic-dispersion-fixed vs het for quad/power/rl (avoids g1 collapse!)
    print("\n=== 4. CAR-delaunay Sensitivity (fixed g0,g1 from lrGP400) ===")
    # Also save local slope curve for lrGP400 quadratic, piecewise, rate_logistic, spline_5
    xg = np.array(res["slope_curves"]["x_grid"])
    zg = np.log(xg / x0)
    ln_x0 = np.log(x0)
    for ms in ("power", "quadratic", "piecewise", "rate_logistic"):
        d = res["lowrank_gp"][f"M400_{ms}"]
        km = M.mean_nparams(ms)
        pm = np.array(d["params"][:km])
        h = 1e-4
        lm_p = M.eval_log_mean(pm, zg + h, ln_x0, ms)
        lm_m = M.eval_log_mean(pm, zg - h, ln_x0, ms)
        lm_0 = M.eval_log_mean(pm, zg, ln_x0, ms)
        res["slope_curves"][f"lrGP400_{ms}"] = {"beta": [float(v) for v in (lm_p - lm_m) / (2 * h)], "mean": [float(v) for v in np.exp(lm_0)]}

    # Check exact spline_5 beta curve on lrGP400 too
    fg_sp = M.fit_lowrank_gp_nb2(y, x, Z400, mean_spec="spline_5", het=True, x0=x0)
    knots = fg_sp["extra"]["knots"]
    h = 1e-4
    Bp, _ = M.make_natural_spline_basis(zg + h, knots=knots)
    Bm, _ = M.make_natural_spline_basis(zg - h, knots=knots)
    B0, _ = M.make_natural_spline_basis(zg, knots=knots)
    th = fg_sp["params"][:5]
    res["slope_curves"]["lrGP400_spline_5"] = {"beta": [float(v) for v in ((Bp @ th) - (Bm @ th)) / (2 * h)], "mean": [float(v) for v in np.exp(B0 @ th)]}

    # Also store lrGP400 beta at key pop points with delta-method SE for quadratic!
    qd = res["lowrank_gp"]["M400_quadratic"]
    b1, b2 = qd["params"][1], qd["params"][2]
    b1_se, b2_se = qd["se"][1], qd["se"][2]
    print(f"  lrGP400 quadratic: b1={b1:.4f}+/-{b1_se:.4f}, b2={b2:.4f}+/-{b2_se:.4f} (z={b2/b2_se:.2f})")
    print(f"  lrGP400 piecewise: b1={res['lowrank_gp']['M400_piecewise']['params'][1]:.4f}, db={res['lowrank_gp']['M400_piecewise']['params'][2]:.4f}")
    rl4 = res["lowrank_gp"]["M400_rate_logistic"]["params"]
    print(f"  lrGP400 rate_log : r0={1e5*np.exp(rl4[0])/x0:.2f}/100k, r1={1e5*np.exp(rl4[1])/x0:.2f}/100k, xc={x0*np.exp(rl4[2]):.0f}, w={np.exp(rl4[3]):.3f}")

    # Polish CAR-delaunay quadratic, cubic, and spline_5 (starting from lrGP400 params + rho=0.995!)
    # Notice: earlier CAR-del cubic stopped early at -5052.57 (below quadratic -5016.24!)
    car_q_init = np.concatenate([res["lowrank_gp"]["M400_quadratic"]["params"][:5], [5.5, 0.5]])
    fc_q = M.fit_leroux_car_nb2_laplace(y, x, lat, lon, A_del, mean_spec="quadratic", het=True, x0=x0, max_outer=45, compute_se=False, init_params=car_q_init)
    print(f"  CAR-del polish quad : ll={fc_q['loglik']:.2f} (prev {res['spatial']['car']['delaunay_quadratic']['loglik']:.2f}), p={np.round(fc_q['params'][:5],3)}, rho={fc_q['rho']:.4f}, tau={fc_q['tau']:.3f}")
    if fc_q["loglik"] > res["spatial"]["car"]["delaunay_quadratic"]["loglik"]:
        res["spatial"]["car"]["delaunay_quadratic_polished"] = sfit(fc_q)

    car_c_init = np.concatenate([res["lowrank_gp"]["M400_cubic"]["params"][:6], [5.5, 0.5]])
    fc_c = M.fit_leroux_car_nb2_laplace(y, x, lat, lon, A_del, mean_spec="cubic", het=True, x0=x0, max_outer=45, compute_se=False, init_params=car_c_init)
    print(f"  CAR-del polish cubic: ll={fc_c['loglik']:.2f} (prev {res['spatial']['car']['delaunay_cubic']['loglik']:.2f}), rho={fc_c['rho']:.4f}, tau={fc_c['tau']:.3f}")
    if fc_c["loglik"] > res["spatial"]["car"]["delaunay_cubic"]["loglik"]:
        res["spatial"]["car"]["delaunay_cubic_polished"] = sfit(fc_c)

    # Also quick Stage 1b save
    res["stage1b_runtime_sec"] = float(time.time() - t0)
    with open(p_s1, "w") as f:
        json.dump(res, f, indent=2)
    print(f"\nUpdated {p_s1} in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
