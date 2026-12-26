#!/usr/bin/env python3
"""Stage 2: Multi-year temporal stability (Brazil AIDS 1996-2012 + pooled) and
multi-indicator / cross-country comparison (Brazil external causes & GDP,
US county COVID-19 deaths across sparsity waves, US MSA roads & GDP)."""
import json
import os
import sys
import time
import numpy as np
import pandas as pd
from scipy.stats import nbinom as sp_nbinom, norm

ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT)
import models as M

RES_DIR = os.path.join(ROOT, "results")
os.makedirs(RES_DIR, exist_ok=True)


def sfit(f, extra=None):
    d = {
        "mean_spec": f["mean_spec"], "family": f["family"],
        "n": int(f["n"]), "k": int(f["k"]), "x0": float(f["x0"]),
        "params": [float(v) for v in f["params"]],
        "se": [None if not np.isfinite(v) else float(v) for v in f["se"]],
        "loglik": float(f["loglik"]), "aic": float(f["aic"]), "bic": float(f["bic"]),
        "success": bool(f["success"]), "max_grad": float(f["max_grad"]),
    }
    for key in ("rho", "tau", "sigma_sp", "u_sd"):
        if key in f and f[key] is not None:
            d[key] = float(f[key])
    if extra:
        d.update(extra)
    return d


def analyze_count_series(name, y, x, lat, lon, groups, A_del, Z_sp=None, do_car=False, do_zinb=True, x0=None):
    if x0 is None:
        x0 = float(np.exp(np.mean(np.log(x))))
    res = {"name": name, "n": int(len(y)), "zeros": int((y == 0).sum()), "zero_frac": float((y == 0).mean()), "sum_y": int(y.sum()), "x0": x0}

    # Non-spatial fits
    ms_list = ("iso", "power", "affine_pos", "shifted_power", "quadratic", "cubic", "piecewise", "rate_logistic", "spline_5")
    fits = {}
    for ms in ms_list:
        f = M.fit_count_model(y, x, ms, "nb2_het", x0=x0, n_starts=6, profile_zc_grid=25)
        fits[ms] = f
        res[f"nb2_het_{ms}"] = sfit(f)
    for fam in ("poisson", "nb2", "nbp"):
        for ms in ("power", "quadratic"):
            f = M.fit_count_model(y, x, ms, fam, x0=x0, n_starts=4)
            res[f"{fam}_{ms}"] = sfit(f)
    if do_zinb:
        for ms in ("power", "quadratic", "rate_logistic"):
            fz = M.fit_count_model(y, x, ms, "zinb2_het", x0=x0, zi_deg=1, n_starts=6)
            res[f"zinb2_het_{ms}"] = sfit(fz)
        fh = M.fit_count_model(y, x, "rate_logistic", "hnb2_het", x0=x0, zi_deg=1, n_starts=5)
        res["hnb2_het_rate_logistic"] = sfit(fh)

    # Residual Moran's I before spatial modeling
    rq, ks_s, ks_p = M.dunn_smyth_residuals_count(y, x, fits["rate_logistic"], seed=42)
    rq_p, ks_sp, ks_pp = M.dunn_smyth_residuals_count(y, x, fits["power"], seed=42)
    res["diag_nb2_het_power"] = {"ds_ks": ks_sp, "ds_p": ks_pp, "moran_del": M.morans_i(rq_p, A_del, n_perm=99, seed=1)}
    res["diag_nb2_het_rate_logistic"] = {"ds_ks": ks_s, "ds_p": ks_p, "moran_del": M.morans_i(rq, A_del, n_perm=99, seed=2)}

    # State/UF fixed effects
    for ms in ("power", "quadratic", "piecewise", "rate_logistic"):
        fu = M.fit_uf_fe_nb2(y, x, groups, mean_spec=ms, het=True, x0=x0, profile_zc_grid=17)
        res[f"uf_fe_{ms}"] = sfit(fu)

    # Low-rank Matérn-3/2 Spatial GP (fast, IS-verified Laplace)
    if Z_sp is not None:
        for ms in ("iso", "power", "quadratic", "piecewise", "rate_logistic"):
            zcf = float(fits["piecewise"]["params"][3]) if ms == "piecewise" else None
            fg = M.fit_lowrank_gp_nb2(y, x, Z_sp, mean_spec=ms, het=True, x0=x0, zc_fixed=zcf)
            extra = {}
            if ms in ("power", "rate_logistic"):
                rng = np.random.default_rng(42)
                mu_g = np.exp(fg["eta0"] + fg["u"]); r_g = np.exp(-fg["log_alpha"])
                p_g = np.clip(r_g / (r_g + mu_g), 1e-15, 1 - 1e-15)
                Fh = sp_nbinom.cdf(y, r_g, p_g); Fl = np.where(y > 0, sp_nbinom.cdf(y - 1, r_g, p_g), 0.0)
                rq_g = norm.ppf(np.clip(rng.uniform(Fl, Fh), 1e-12, 1 - 1e-12))
                extra["moran_del"] = M.morans_i(rq_g, A_del, n_perm=99, seed=3)
            res[f"gp_{ms}"] = sfit(fg, extra)

    # Full Leroux-CAR spatial GLMM (selected headline series)
    if do_car:
        zc_pw = float(fits["piecewise"]["params"][3])
        for ms in ("power", "quadratic", "rate_logistic"):
            fc = M.fit_leroux_car_nb2_laplace(y, x, lat, lon, A_del, mean_spec=ms, het=True, x0=x0, max_outer=40, compute_se=False)
            extra = {}
            if ms in ("power", "rate_logistic"):
                rng = np.random.default_rng(42)
                mu_c = np.exp(fc["eta0"] + fc["u"]); r_c = np.exp(-fc["log_alpha"])
                p_c = np.clip(r_c / (r_c + mu_c), 1e-15, 1 - 1e-15)
                Fh = sp_nbinom.cdf(y, r_c, p_c); Fl = np.where(y > 0, sp_nbinom.cdf(y - 1, r_c, p_c), 0.0)
                rq_c = norm.ppf(np.clip(rng.uniform(Fl, Fh), 1e-12, 1 - 1e-12))
                extra["moran_del"] = M.morans_i(rq_c, A_del, n_perm=99, seed=4)
            res[f"car_{ms}"] = sfit(fc, extra)

    # Derived curve summary: beta(x) at key quantiles & rate_logistic params
    xg = np.geomspace(max(1000.0, float(x.min())), float(x.max()), 31)
    bp, _ = M.local_slope_curve(fits["piecewise"], xg)
    br, mr = M.local_slope_curve(fits["rate_logistic"], xg)
    bq, _ = M.local_slope_curve(fits["quadratic"], xg)
    bs, _ = M.local_slope_curve(fits["spline_5"], xg)
    rl_p = fits["rate_logistic"]["params"]
    res["summary_curve"] = {
        "x_grid": [float(v) for v in xg],
        "beta_quad": [float(v) for v in bq],
        "beta_pw": [float(v) for v in bp],
        "beta_ratelog": [float(v) for v in br],
        "beta_spline5": [float(v) for v in bs],
        "rl_xc": float(x0 * np.exp(rl_p[2])),
        "rl_w": float(np.exp(rl_p[3])),
        "rl_r0_100k": float(1e5 * np.exp(rl_p[0]) / x0),
        "rl_r1_100k": float(1e5 * np.exp(rl_p[1]) / x0),
        "pw_xc": float(x0 * np.exp(fits["piecewise"]["params"][3])),
        "pw_b1": float(fits["piecewise"]["params"][1]),
        "pw_b2": float(fits["piecewise"]["params"][1] + fits["piecewise"]["params"][2]),
        "quad_b2": float(fits["quadratic"]["params"][2]),
        "lrt_quad_nb2het": float(2 * (fits["quadratic"]["loglik"] - fits["power"]["loglik"])),
        "lrt_pw_nb2het": float(2 * (fits["piecewise"]["loglik"] - fits["power"]["loglik"])),
        "lrt_rl_nb2het": float(2 * (fits["rate_logistic"]["loglik"] - fits["power"]["loglik"])),
    }
    if Z_sp is not None:
        res["summary_curve"]["lrt_quad_gp"] = float(2 * (res["gp_quadratic"]["loglik"] - res["gp_power"]["loglik"]))
        res["summary_curve"]["lrt_pw_gp"] = float(2 * (res["gp_piecewise"]["loglik"] - res["gp_power"]["loglik"]))
        res["summary_curve"]["lrt_rl_gp"] = float(2 * (res["gp_rate_logistic"]["loglik"] - res["gp_power"]["loglik"]))
    if do_car:
        res["summary_curve"]["lrt_quad_car"] = float(2 * (res["car_quadratic"]["loglik"] - res["car_power"]["loglik"]))
        res["summary_curve"]["lrt_rl_car"] = float(2 * (res["car_rate_logistic"]["loglik"] - res["car_power"]["loglik"]))
    print(f"  [{name:20s}] n={len(y):4d} z%={100*res['zero_frac']:4.1f} | "
          f"NB2h LRT(q/pw/rl)={res['summary_curve']['lrt_quad_nb2het']:5.1f}/{res['summary_curve']['lrt_pw_nb2het']:5.1f}/{res['summary_curve']['lrt_rl_nb2het']:5.1f} | "
          f"GP LRT(q/pw/rl)={res['summary_curve'].get('lrt_quad_gp', float('nan')):5.1f}/{res['summary_curve'].get('lrt_pw_gp', float('nan')):5.1f}/{res['summary_curve'].get('lrt_rl_gp', float('nan')):5.1f} | "
          f"CAR LRT(q/rl)={res['summary_curve'].get('lrt_quad_car', float('nan')):5.1f}/{res['summary_curve'].get('lrt_rl_car', float('nan')):5.1f} | "
          f"b2={res['summary_curve']['quad_b2']:+.3f} xc_rl={res['summary_curve']['rl_xc']:.0f}", flush=True)
    return res


def analyze_cont_series(name, y, x, lat, lon, M_knots=150):
    x0 = float(np.exp(np.mean(np.log(x))))
    res = {"name": name, "n": int(len(y)), "x0": x0}
    A_del = M.build_delaunay_adj(lat, lon)
    # Non-spatial LogNormal-het (Leitao) & LogNormal-z & Gamma-het
    for fam in ("lognormal_het", "lognormal_z", "gamma_het"):
        for ms in ("iso", "power", "affine_pos", "quadratic", "cubic", "piecewise", "rate_logistic", "spline_5"):
            if fam != "lognormal_het" and ms in ("iso", "affine_pos"):
                continue
            f = M.fit_cont_model(y, x, ms, fam, x0=x0, n_starts=6, profile_zc_grid=25)
            res[f"{fam}_{ms}"] = sfit(f)
    # Spatial exact closed-form LogNormal-z Matérn-3/2 GP!
    Z_sp, _, ell = M.build_lowrank_matern32_basis(lat, lon, M=M_knots, seed=0)
    for ms in ("power", "quadratic", "cubic", "piecewise", "rate_logistic"):
        fg = M.fit_lowrank_gp_cont(y, x, Z_sp, mean_spec=ms, x0=x0)
        res[f"lrGP{M_knots}_{ms}"] = sfit(fg, {"length_km": ell})
    # Moran's I on non-spatial log-residuals
    fpow = res["lognormal_z_power"]
    z = np.log(x / x0)
    r_ns = np.log(y) - (fpow["params"][0] + fpow["params"][1] * z)
    res["moran_del_nonspatial_pow"] = M.morans_i(r_ns, A_del, n_perm=99, seed=1)
    lrt_q = 2 * (res["lognormal_het_quadratic"]["loglik"] - res["lognormal_het_power"]["loglik"])
    lrt_q_sp = 2 * (res[f"lrGP{M_knots}_quadratic"]["loglik"] - res[f"lrGP{M_knots}_power"]["loglik"])
    lrt_pw_sp = 2 * (res[f"lrGP{M_knots}_piecewise"]["loglik"] - res[f"lrGP{M_knots}_power"]["loglik"])
    lrt_rl_sp = 2 * (res[f"lrGP{M_knots}_rate_logistic"]["loglik"] - res[f"lrGP{M_knots}_power"]["loglik"])
    res["summary"] = {
        "lrt_quad_ns": float(lrt_q), "lrt_quad_sp": float(lrt_q_sp),
        "lrt_pw_sp": float(lrt_pw_sp), "lrt_rl_sp": float(lrt_rl_sp),
        "b2_ns": float(res["lognormal_het_quadratic"]["params"][2]),
        "b2_sp": float(res[f"lrGP{M_knots}_quadratic"]["params"][2]),
    }
    print(f"  [{name:20s}] n={len(y):4d} | LN-het b2={res['summary']['b2_ns']:+.4f} LRT(q)={lrt_q:6.1f} | "
          f"lrGP{M_knots} b2={res['summary']['b2_sp']:+.4f} LRT(q/pw/rl)={lrt_q_sp:5.1f}/{lrt_pw_sp:5.1f}/{lrt_rl_sp:5.1f} | "
          f"Moran={res['moran_del_nonspatial_pow']['I']:.3f}", flush=True)
    return res


def main():
    sys.stdout.reconfigure(line_buffering=True)
    t0 = time.time()
    out = {}

    # 1. Brazil AIDS temporal panel (1996-2012 + pooled)
    print("=== 1. Brazil AIDS Multi-Year Panel (1996-2012) ===")
    pan = pd.read_csv(os.path.join(ROOT, "data", "brazil_aids_panel.csv"))
    lat_br, lon_br, uf_br = pan["lat"].values, pan["lon"].values, pan["uf"].values
    A_br = M.build_delaunay_adj(lat_br, lon_br)
    Z_br, _, _ = M.build_lowrank_matern32_basis(lat_br, lon_br, M=150, seed=0)
    aids_panel = {}
    for yr in ("1996", "2000", "2005", "2008", "2009", "2010", "2011", "2012"):
        mk = pan[f"pop_{yr}"].values > 0
        Z_yr = Z_br[mk] if not mk.all() else Z_br
        aids_panel[yr] = analyze_count_series(
            f"br_aids_{yr}", pan[f"aids_{yr}"].values[mk].astype(float),
            pan[f"pop_{yr}"].values[mk].astype(float), lat_br[mk], lon_br[mk], uf_br[mk],
            M.build_delaunay_adj(lat_br[mk], lon_br[mk]) if not mk.all() else A_br,
            Z_sp=Z_yr, do_car=False, do_zinb=(yr in ("1996", "2005", "2012")),
        )
    # Pooled 5-year (2006-2010) and 17-year (1996-2012) using mean annual pop
    aids_panel["pool_2006_2010"] = analyze_count_series(
        "br_aids_06_10", pan["aids_sum_2006_2010"].values.astype(float),
        pan["pop_sum_2006_2010"].values.astype(float) / 5.0, lat_br, lon_br, uf_br, A_br,
        Z_sp=Z_br, do_car=False, do_zinb=True,
    )
    aids_panel["pool_1996_2012"] = analyze_count_series(
        "br_aids_96_12", pan["aids_sum_1996_2012"].values.astype(float),
        pan["pop_sum_1996_2012"].values.astype(float) / 17.0, lat_br, lon_br, uf_br, A_br,
        Z_sp=Z_br, do_car=True, do_zinb=True,
    )
    out["brazil_aids_panel"] = aids_panel

    # 2. Brazil External Causes 2010 (+ 2000, 2012 check)
    print("\n=== 2. Brazil External Causes ===", flush=True)
    br10 = pd.read_csv(os.path.join(ROOT, "data", "brazil_2010.csv"))
    ep = pd.read_csv(os.path.join(ROOT, "data", "brazil_ext_panel.csv"))
    ext_res = {}
    ext_res["2010"] = analyze_count_series(
        "br_ext_2010", br10["ext"].values.astype(float), br10["pop"].values.astype(float),
        br10["lat"].values, br10["lon"].values, br10["uf"].values, A_br,
        Z_sp=Z_br, do_car=True, do_zinb=True,
    )
    for yr in ("2000", "2012"):
        mk = ep[f"pop_{yr}"].values > 0
        ext_res[yr] = analyze_count_series(
            f"br_ext_{yr}", ep[f"ext_{yr}"].values[mk].astype(float), ep[f"pop_{yr}"].values[mk].astype(float),
            ep["lat"].values[mk], ep["lon"].values[mk], ep["uf"].values[mk],
            M.build_delaunay_adj(ep["lat"].values[mk], ep["lon"].values[mk]) if not mk.all() else A_br,
            Z_sp=(Z_br[mk] if not mk.all() else Z_br), do_car=False, do_zinb=False,
        )
    out["brazil_ext"] = ext_res

    # 3. US County COVID-19 Deaths (contiguous 48 + DC, 3112 counties)
    print("\n=== 3. US County COVID-19 Deaths ===", flush=True)
    us = pd.read_csv(os.path.join(ROOT, "data", "us_covid_counties.csv"))
    us = us[us["contig"] == 1].reset_index(drop=True)
    A_us = M.build_delaunay_adj(us["lat"].values, us["lon"].values)
    Z_us, _, _ = M.build_lowrank_matern32_basis(us["lat"].values, us["lon"].values, M=120, seed=0)
    us_res = {}
    for col in ("deaths_2020_05_01", "deaths_2020_07_01", "deaths_2020_10_01", "deaths_2020_12_31", "deaths_2021_12_31", "deaths_2022_12_31"):
        do_c = col in ("deaths_2020_05_01", "deaths_2020_12_31")
        us_res[col] = analyze_count_series(
            f"us_{col[7:]}", us[col].values.astype(float), us["pop"].values.astype(float),
            us["lat"].values, us["lon"].values, us["state_fips"].values, A_us,
            Z_sp=Z_us, do_car=do_c, do_zinb=do_c,
        )
    out["us_covid"] = us_res

    # 4. Continuous benchmarks: Brazil GDP 2010, USA MSA Roads 2013, USA MSA GDP 2013
    print("\n=== 4. Continuous Benchmarks ===")
    cont_res = {}
    cont_res["brazil_gdp_2010"] = analyze_cont_series(
        "br_gdp_2010", br10["gdp"].values.astype(float), br10["pop"].values.astype(float),
        br10["lat"].values, br10["lon"].values, M_knots=150,
    )
    roads = pd.read_csv(os.path.join(ROOT, "data", "usa_roads_2013.csv"))
    cont_res["usa_roads_2013"] = analyze_cont_series(
        "usa_roads_2013", roads["miles"].values.astype(float), roads["pop"].values.astype(float),
        roads["lat"].values, roads["lon"].values, M_knots=60,
    )
    ugdp = pd.read_csv(os.path.join(ROOT, "data", "usa_gdp_2013.csv"))
    cont_res["usa_gdp_2013"] = analyze_cont_series(
        "usa_gdp_2013", ugdp["gdp_musd"].values.astype(float), ugdp["pop"].values.astype(float),
        ugdp["lat"].values, ugdp["lon"].values, M_knots=60,
    )
    out["continuous"] = cont_res

    out["runtime_sec"] = float(time.time() - t0)
    out_path = os.path.join(RES_DIR, "stage2_panel_and_multicountry.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
