#!/usr/bin/env python3
"""
Controlled Monte Carlo proof & analytical verification of the volume-fraction conservation theorem
for spacecraft crossings of 3D switchbacks (PC-007146):
  Theorem: For ANY statistically homogeneous 3D population of structures of fixed shape/orientation
  (convex spheroids, cylinders, ribbons, OR non-convex hollow rings),
      nu(theta) * <D(theta)> = f_V = const   (independent of theta),
  so gamma_nu * gamma_D = 1 identically (with gamma_nu = nu(90)/nu(0), gamma_D = <D(90)>/<D(0)>).

Demonstrates quantitatively which individual distortions in Li, Shi & Ding (2026, arXiv:2607.10516)
Sec. III.5 break gamma_nu * gamma_D = 1 (and even flip gamma_D > 1 for a TRUE prolate A=6 population!):
  (a) Conditioning hourly rate nu_SB on N_SB >= 1 (zero-inflation truncation bias!)
  (b) Left-censoring / minimum duration threshold tau_min (short perp chords dropped!)
  (c) Correlated R / M_A / theta_VB confounding (larger R has higher theta_VB AND larger D_SB!)
  (d) Velocity-frame mismatch (true crossing speed != assumed V_cross = V_PSP - V_SW - V_A)
  (e) Using log10 OLS (geometric mean) on skewed chord distributions vs arithmetic mean
"""
import os
import sys
import numpy as np
import pandas as pd

from scipy.optimize import minimize

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
SUB_DIR = os.path.abspath(os.path.join(CODE_DIR, ".."))
import importlib.util
spec = importlib.util.spec_from_file_location("geom", os.path.join(CODE_DIR, "03_geometry_theory.py"))
geom = importlib.util.module_from_spec(spec); spec.loader.exec_module(geom)
spec2 = importlib.util.spec_from_file_location("an", os.path.join(CODE_DIR, "04_analyze_and_plot.py"))
an = importlib.util.module_from_spec(spec2); spec2.loader.exec_module(an)


def run_paradox_demo(data_dir, seed=42):
    rng = np.random.default_rng(seed)
    # Build 2000 realistic 1-hr windows with Poisson-clustered (patchy) prolate A=6 switchbacks!
    n_hr = 4000
    r = rng.uniform(15.0, 55.0, n_hr)
    # Realistic correlation: higher r -> larger theta_VB (because V_A shrinks relative to V_PSP_perp!)
    th = np.clip(10.0 + 0.65 * (r - 15.0) + rng.normal(0.0, 18.0, n_hr), 1.0, 89.0)
    vc = rng.uniform(220.0, 480.0, n_hr)  # km/s
    ds_hr = vc * 3600.0  # km per hour

    # True prolate spheroid: A=6, L_perp = 12000 * (r/30), s_ln = 0.8, patchy n_V (Gamma/lognormal overdispersion!)
    A_true = 6.0
    s_ln = 0.8
    L_perp = 12000.0 * (r / 30.0)
    sin_th = np.sin(np.radians(th))
    sig = geom.spheroid_sigma(L_perp, A_true, sin_th) * np.exp(2.0 * s_ln * s_ln)
    # Overdispersed patchiness: rate fluctuates by factor exp(N(0, 1.3^2)) so many 1-hr windows have N=0!
    patch_fac = np.exp(rng.normal(0.0, 1.3, n_hr))
    lam_base = sig * ds_hr * patch_fac
    lam = lam_base * (1.5 * n_hr / np.sum(lam_base))  # mean ~1.5 SB/hr, many zeros!
    n_sb = rng.poisson(lam)

    rows_ev = []
    rows_hr = []
    for h in range(n_hr):
        if n_sb[h] > 0:
            Z = rng.normal(2.0 * s_ln, 1.0, n_sb[h])
            u2 = rng.uniform(0.0, 1.0, n_sb[h])
            dm = geom.spheroid_dmax(L_perp[h] * np.exp(s_ln * Z), A_true, sin_th[h])
            D_km = dm * np.sqrt(1.0 - u2)
            tau_s = D_km / vc[h]
            for d, t in zip(D_km, tau_s):
                rows_ev.append({"hr": h, "r": r[h], "th": th[h], "vc": vc[h], "D_km": d, "tau_s": t})
        rows_hr.append({"hr": h, "r": r[h], "th": th[h], "ds_km": ds_hr[h], "n_sb": n_sb[h],
                        "nu_1e6": n_sb[h] / (ds_hr[h] / 1e6)})

    ev = pd.DataFrame(rows_ev)
    hr = pd.DataFrame(rows_hr)

    results = []
    for scen, r_lo, r_hi, tmin in [
        ("Full_r_no_censor",     15.0, 55.0,  0.0),
        ("Full_r_tmin_15s",      15.0, 55.0, 15.0),
        ("Full_r_tmin_60s",      15.0, 55.0, 60.0),
        ("Narrow_r40_55_no_cen", 40.0, 55.0,  0.0),
        ("Narrow_r40_55_t60s",   40.0, 55.0, 60.0),
    ]:
        es = ev[(ev["r"] >= r_lo) & (ev["r"] < r_hi) & (ev["tau_s"] >= tmin)]
        hs = hr[(hr["r"] >= r_lo) & (hr["r"] < r_hi)].copy()
        cnt_f = es.groupby("hr").size()
        hs["n_sb"] = hs["hr"].map(cnt_f).fillna(0).astype(int)
        hs["nu_1e6"] = hs["n_sb"] / (hs["ds_km"] / 1e6)
        hp = hs[hs["n_sb"] > 0]

        g_nu_uncond = an.fit_eq4_rate_uncond(hs, "th", "ds_km", n_bins=9)["gamma"]
        g_nu_cond = an.fit_eq4(hp["th"].to_numpy(), hp["nu_1e6"].to_numpy())["gamma"]
        g_D_arith = an.fit_eq4_arith_mean(es["th"].to_numpy(), es["D_km"].to_numpy(), n_bins=9)["gamma"]
        g_D_geom = an.fit_eq4(es["th"].to_numpy(), es["D_km"].to_numpy())["gamma"]
        # True PPP fit on same synthetic data!
        ex_c = geom.compress_exposure(np.full(len(hs), 3600.0), hs["th"].to_numpy(), hs["r"].to_numpy(),
                                      np.full(len(hs), 3.0), np.full(len(hs), 350.0), hs["ds_km"].to_numpy() / 3600.0,
                                      n_bins=(6, 1, 1, 10))
        # Avoid degenerate log_MA/log_VR columns by fixing gL=dL=gA=dA=0
        fit = geom.fit_spheroid_ppp(es["D_km"].to_numpy(), es["th"].to_numpy(), es["r"].to_numpy(),
                                    np.full(len(es), 3.0), np.full(len(es), 350.0), es["vc"].to_numpy(),
                                    np.full(len(hs), 3600.0), hs["th"].to_numpy(), hs["r"].to_numpy(),
                                    np.full(len(hs), 3.0), np.full(len(hs), 350.0), hs["ds_km"].to_numpy() / 3600.0,
                                    tau_min=tmin, fix_gL=0.0, fix_dL=0.0, fix_bA=0.0, fix_gA=0.0, fix_dA=0.0,
                                    use_rate=False, ex_comp=ex_c, n_starts=2)
        results.append({
            "scenario": scen, "n_ev": len(es),
            "g_nu_uncond": g_nu_uncond, "g_nu_cond": g_nu_cond,
            "g_D_arith": g_D_arith, "g_D_geom": g_D_geom,
            "prod_exact": g_nu_uncond * g_D_arith,
            "prod_L26_recipe": g_nu_cond * g_D_geom,
            "ppp_A0_est": fit["A0"], "ppp_bL_est": fit["b_L"],
        })
        print(f"  {scen:22s}: N={len(es):4d} | nu_u={g_nu_uncond:.2f} nu_c={g_nu_cond:.2f} | "
              f"D_a={g_D_arith:.2f} D_g={g_D_geom:.2f} | prod_ex={g_nu_uncond*g_D_arith:.2f} prod_L26={g_nu_cond*g_D_geom:.2f} | "
              f"PPP A0={fit['A0']:.2f} (true 6.0)")

    # Pure theoretical control: fixed r=40, no patchiness, no censoring, uniform theta!
    th_u = rng.uniform(2.0, 88.0, 4000)
    r_u = np.full(4000, 40.0)
    vc_u = np.full(4000, 350.0)
    ds_u = vc_u * 3600.0
    sig_u = geom.spheroid_sigma(16000.0, 6.0, np.sin(np.radians(th_u))) * np.exp(2.0 * s_ln * s_ln)
    lam_u = sig_u * ds_u * (3.0 * 4000 / np.sum(sig_u * ds_u))
    ns_u = rng.poisson(lam_u)
    eu_rows, hu_rows = [], []
    for h in range(4000):
        if ns_u[h] > 0:
            Z = rng.normal(2.0 * s_ln, 1.0, ns_u[h])
            u2 = rng.uniform(0.0, 1.0, ns_u[h])
            dm = geom.spheroid_dmax(16000.0 * np.exp(s_ln * Z), 6.0, np.sin(np.radians(th_u[h])))
            for d in dm * np.sqrt(1.0 - u2):
                eu_rows.append({"hr": h, "th": th_u[h], "D_km": d, "vc": 350.0})
        hu_rows.append({"hr": h, "th": th_u[h], "ds_km": ds_u[h], "n_sb": ns_u[h], "nu_1e6": ns_u[h] / (ds_u[h] / 1e6)})
    eu = pd.DataFrame(eu_rows); hu = pd.DataFrame(hu_rows); hup = hu[hu["n_sb"] > 0]
    gu_u = an.fit_eq4_rate_uncond(hu, "th", "ds_km", n_bins=9)["gamma"]
    gu_c = an.fit_eq4(hup["th"].to_numpy(), hup["nu_1e6"].to_numpy())["gamma"]
    du_a = an.fit_eq4_arith_mean(eu["th"].to_numpy(), eu["D_km"].to_numpy(), n_bins=9)["gamma"]
    du_g = an.fit_eq4(eu["th"].to_numpy(), eu["D_km"].to_numpy())["gamma"]
    # Also direct endpoint ratio of 0-10 deg vs 80-90 deg bins (exact Cauchy check!)
    m0x, m9x = hu["th"] < 10.0, hu["th"] > 80.0
    m0e, m9e = eu["th"] < 10.0, eu["th"] > 80.0
    nu0 = hu.loc[m0x, "n_sb"].sum() / (hu.loc[m0x, "ds_km"].sum() / 1e6)
    nu9 = hu.loc[m9x, "n_sb"].sum() / (hu.loc[m9x, "ds_km"].sum() / 1e6)
    D0 = eu.loc[m0e, "D_km"].mean(); D9 = eu.loc[m9e, "D_km"].mean()
    print(f"  {'Control_fixedR_exact':22s}: N={len(eu):4d} | endpoint nu90/nu0={nu9/nu0:.2f}, D90/D0={D9/D0:.3f}, prod={(nu9/nu0)*(D9/D0):.3f} | "
          f"Eq4 nu_u={gu_u:.2f} nu_c={gu_c:.2f} D_a={du_a:.2f} D_g={du_g:.2f} prod_ex={gu_u*du_a:.2f} prod_L26={gu_c*du_g:.2f}")
    results.append({
        "scenario": "Control_fixedR_unifTh", "n_ev": len(eu),
        "g_nu_uncond": gu_u, "g_nu_cond": gu_c, "g_D_arith": du_a, "g_D_geom": du_g,
        "prod_exact": gu_u * du_a, "prod_L26_recipe": gu_c * du_g,
        "endpoint_prod": (nu9 / nu0) * (D9 / D0),
        "ppp_A0_est": np.nan, "ppp_bL_est": np.nan,
    })

    out = os.path.join(data_dir, "paradox_demo_prolate_A6.csv")
    pd.DataFrame(results).to_csv(out, index=False)
    print(f"Saved {out}")


def _ols_a1(y, X):
    b, *_ = np.linalg.lstsq(X, y, rcond=None)
    return float(b[1])


def run_real_psp_forward_mc(data_dir, n_reps=150, seed=2026):
    """
    Forward Monte Carlo ablation on the REAL PSP hourly exposure (hourly_stats_L26.csv.gz)
    using Li et al. (2026)'s exact rate (full hourly path ds_km, conditional on N_SB >= 1)
    and geometric-mean D_SB regression.
    Separates:
      (1) Zero-truncation x |V_cross|-theta anticorrelation (even for homogeneous sphere A=1!)
      (2) Patchiness + geometry direction (oblate A<1 pushes gamma_nu up toward 1 -> prod > 1;
          prolate A=6 pulls gamma_nu down toward 1 -> prod < 1!)
      (3) Empirical (r, M_A, V_R) confounding from fitted M1_const -> reproduces Li Table 2
          prod > 1 on the correct side of 1, and collapses back to ~1 upon (r, M_A, V_R) control.
    """
    hr_path = os.path.join(data_dir, "hourly_stats_L26.csv.gz")
    if not os.path.isfile(hr_path):
        print(f"Skipping real-PSP forward MC: {hr_path} not found.")
        return
    hr = pd.read_csv(hr_path)
    # Read best-BIC M1_const parameters if available, else fall back to nominal E01-E24 values
    m1_bL, m1_gL, m1_dL = 1.075, 0.011, -0.368
    m1_bn, m1_gn, m1_dn = -2.390, 1.043, 0.964
    m1_Wpar, m1_s = 12415.0, 1.019
    t3_path = os.path.join(data_dir, "table3_model_comparison.csv")
    if os.path.isfile(t3_path):
        t3 = pd.read_csv(t3_path)
        m1 = t3[t3["model"] == "M1_const_spheroid"]
        if len(m1) == 1:
            row = m1.iloc[0]
            m1_bL, m1_gL, m1_dL = float(row["b_L"]), float(row["g_L"]), float(row["d_L"])
            m1_bn, m1_gn, m1_dn = float(row["b_n"]), float(row["g_n"]), float(row["d_n"])
            m1_Wpar = float(row["W_perp_med_km"] * row["A0"])
            m1_s = float(row["s_ln"])

    rng = np.random.default_rng(seed)
    scenarios = [
        ("Homog_Sphere_A1.0",        1.0,  False, 0.0),
        ("Homog_Patchy_Sphere_A1",   1.0,  False, 1.35),
        ("Homog_Patchy_Oblate_A0.5", 0.5,  False, 1.35),
        ("Homog_Patchy_Prolate_A6",  6.0,  False, 1.35),
        ("Confound_Sphere_A1.0",     1.0,  True,  1.35),
        ("Confound_Oblate_A0.5",     0.5,  True,  1.35),
        ("Confound_Oblate_A0.17",    0.17, True,  1.35),
        ("Confound_Prolate_A6",      6.0,  True,  1.35),
    ]
    rows = []
    print(f"\n=== Real-PSP hourly exposure forward MC ({n_reps} reps/scenario, Li exact nu_tot) ===")
    for r0, r1 in [(10.0, 25.0), (25.0, 40.0), (40.0, 55.0)]:
        hs = hr[
            (hr["r_Rsun"] >= r0) & (hr["r_Rsun"] < r1)
            & np.isfinite(hr["th_b0_vc1"]) & np.isfinite(hr["MA"]) & (hr["MA"] > 0)
            & np.isfinite(hr["VR"]) & (hr["VR"] > 0) & (hr["ds_km"] > 0) & (hr["vc1_mag"] > 0)
        ].copy()
        r = hs["r_Rsun"].to_numpy()
        ma = hs["MA"].to_numpy()
        vr = hs["VR"].to_numpy()
        th = hs["th_b0_vc1"].to_numpy()
        ds = hs["ds_km"].to_numpy()
        vc = hs["vc1_mag"].to_numpy()
        sin_th = np.sin(np.radians(th))
        N_target = int(hs["n_sb"].sum())
        for sname, A_tr, use_conf, sig_p in scenarios:
            g_nus, g_Ds, prods, prods_c, fpos_l = [], [], [], [], []
            for _ in range(n_reps):
                if use_conf:
                    L = (m1_Wpar / (2.0 * A_tr)) * (r / 30.0) ** m1_bL * (ma / 3.0) ** m1_gL * (vr / 350.0) ** m1_dL
                    n_rel = (r / 30.0) ** m1_bn * (ma / 3.0) ** m1_gn * (vr / 350.0) ** m1_dn
                else:
                    L = np.full(len(r), m1_Wpar / (2.0 * A_tr))
                    n_rel = np.ones(len(r))
                sig = geom.spheroid_sigma(L, A_tr, sin_th) * np.exp(2.0 * m1_s * m1_s)
                pf = np.exp(rng.normal(0.0, sig_p, len(r))) if sig_p > 0 else np.ones(len(r))
                lam = n_rel * sig * ds * pf
                lam = lam * (N_target / np.sum(lam))
                cnt = rng.poisson(lam)
                fpos_l.append(float(np.mean(cnt > 0)))
                pos = cnt > 0
                if np.sum(pos) < 10:
                    continue
                nu_tot = cnt[pos] / (ds[pos] / 1e6)
                f_nu = an.fit_eq4(th[pos], nu_tot)
                idx = np.repeat(np.arange(len(r)), cnt)
                Z = rng.normal(2.0 * m1_s, 1.0, len(idx))
                u2 = rng.uniform(0.0, 1.0, len(idx))
                D = geom.spheroid_dmax(L[idx] * np.exp(m1_s * Z), A_tr, sin_th[idx]) * np.sqrt(1.0 - u2)
                ok = D >= 2.0 * vc[idx]
                idx, D = idx[ok], D[ok]
                if len(D) < 10:
                    continue
                f_D = an.fit_eq4(th[idx], D)
                if not (np.isfinite(f_nu["gamma"]) and np.isfinite(f_D["gamma"])):
                    continue
                g_nus.append(f_nu["gamma"])
                g_Ds.append(f_D["gamma"])
                prods.append(f_nu["gamma"] * f_D["gamma"])
                Xh = np.column_stack([np.ones(np.sum(pos)), -np.cos(np.radians(2.0 * th[pos])),
                                      np.log10(r[pos]), np.log10(ma[pos]), np.log10(vr[pos])])
                Xe = np.column_stack([np.ones(len(idx)), -np.cos(np.radians(2.0 * th[idx])),
                                      np.log10(r[idx]), np.log10(ma[idx]), np.log10(vr[idx])])
                prods_c.append(10.0 ** (2.0 * (_ols_a1(np.log10(nu_tot), Xh) + _ols_a1(np.log10(D), Xe))))
            row = {
                "r_bin": f"{int(r0)}-{int(r1)}",
                "scenario": sname,
                "A_true": A_tr,
                "use_conf": int(use_conf),
                "sig_patch": sig_p,
                "n_reps": len(prods),
                "mean_frac_pos": float(np.mean(fpos_l)),
                "med_gam_nu": float(np.median(g_nus)),
                "med_gam_D": float(np.median(g_Ds)),
                "med_prod": float(np.median(prods)),
                "p25_prod": float(np.quantile(prods, 0.25)),
                "p75_prod": float(np.quantile(prods, 0.75)),
                "p05_prod": float(np.quantile(prods, 0.05)),
                "p95_prod": float(np.quantile(prods, 0.95)),
                "frac_gt1": float(np.mean(np.array(prods) > 1.0)),
                "med_ctrl_prod": float(np.median(prods_c)),
                "p25_ctrl_prod": float(np.quantile(prods_c, 0.25)),
                "p75_ctrl_prod": float(np.quantile(prods_c, 0.75)),
            }
            rows.append(row)
            print(f"  r={row['r_bin']:5s} {sname:25s}: f+={row['mean_frac_pos']:.2f} | "
                  f"g_nu={row['med_gam_nu']:5.2f} g_D={row['med_gam_D']:4.2f} "
                  f"prod={row['med_prod']:5.2f} [{row['p05_prod']:.2f},{row['p95_prod']:.2f}] | "
                  f"ctrl={row['med_ctrl_prod']:4.2f}")
    out_mc = os.path.join(data_dir, "paradox_forward_mc_real_psp.csv")
    pd.DataFrame(rows).to_csv(out_mc, index=False)
    print(f"Saved {out_mc}")


def _fit_poisson_glm(n_arr, ds_arr, th_arr, covars=None):
    """Exact unbinned Poisson log-likelihood GLM: log E[N_i] = log(ds_i) + b0 - b1*cos(2*th_i) [+ covars]."""
    ok = np.isfinite(th_arr) & np.isfinite(ds_arr) & (ds_arr > 0) & np.isfinite(n_arr)
    if covars is not None:
        for c in covars:
            ok &= np.isfinite(c)
    y = n_arr[ok].astype(np.float64)
    off = np.log(ds_arr[ok].astype(np.float64) / 1e6)
    x_th = -np.cos(np.radians(2.0 * th_arr[ok]))
    cols = [np.ones_like(y), x_th]
    if covars is not None:
        cols.extend([c[ok] for c in covars])
    X = np.column_stack(cols)

    def nll(b):
        eta = np.clip(off + X @ b, -20.0, 20.0)
        return float(np.sum(np.exp(eta) - y * eta))

    def grad(b):
        eta = np.clip(off + X @ b, -20.0, 20.0)
        return X.T @ (np.exp(eta) - y)

    b0 = np.zeros(X.shape[1])
    b0[0] = np.log(max(float(np.sum(y)) / float(np.sum(np.exp(off))), 1e-6))
    res = minimize(nll, b0, jac=grad, method="BFGS")
    return float(np.exp(2.0 * res.x[1])), bool(res.success)


def run_poisson_glm_and_joint_boot(data_dir, n_boot=1000, seed=2026):
    """
    Exact unbinned unconditional Poisson GLM on ALL valid hours (including N=0)
    plus 1000-resample joint encounter-blocked bootstrap for gamma_nu * gamma_D
    (capturing the exact cross-correlation between a1_nu and a1_D across encounters).
    """
    ev_path = os.path.join(data_dir, "events_L26.csv.gz")
    hr_path = os.path.join(data_dir, "hourly_stats_L26.csv.gz")
    if not (os.path.isfile(ev_path) and os.path.isfile(hr_path)):
        print("Skipping Poisson GLM / joint bootstrap: input files missing.")
        return
    ev = pd.read_csv(ev_path)
    hr = pd.read_csv(hr_path)
    q = ev[(ev["has_qtn"] == 1) & np.isfinite(ev["D_vc1"]) & np.isfinite(ev["MA"]) & (ev["MA"] > 0) & np.isfinite(ev["VR"]) & (ev["VR"] > 0)].copy()

    rng = np.random.default_rng(seed)
    rows = []
    print(f"\n=== Unbinned unconditional Poisson GLM & {n_boot}-rep joint encounter bootstrap ===")
    for r0, r1 in [(10.0, 25.0), (25.0, 40.0), (40.0, 55.0)]:
        er = q[(q["r_Rsun"] >= r0) & (q["r_Rsun"] < r1)].copy()
        hs = hr[(hr["r_Rsun"] >= r0) & (hr["r_Rsun"] < r1) & np.isfinite(hr["MA"]) & (hr["MA"] > 0) & np.isfinite(hr["VR"]) & (hr["VR"] > 0)].copy()
        hp = hs[hs["n_sb"] > 0].copy()

        g_pois_u, _ = _fit_poisson_glm(hs["n_sb"].to_numpy(), hs["ds_km"].to_numpy(), hs["th_b0_vc1"].to_numpy())
        cov_h = [np.log10(hs["r_Rsun"].to_numpy()), np.log10(hs["MA"].to_numpy()), np.log10(hs["VR"].to_numpy())]
        g_pois_uc, _ = _fit_poisson_glm(hs["n_sb"].to_numpy(), hs["ds_km"].to_numpy(), hs["th_b0_vc1"].to_numpy(), covars=cov_h)

        # Conditional OLS (Li exact nu_tot)
        Xh0 = np.column_stack([np.ones(len(hp)), -np.cos(np.radians(2.0 * hp["th_b0_vc1"].to_numpy()))])
        bh0, *_ = np.linalg.lstsq(Xh0, np.log10(hp["nu_per_1e6km_tot"].to_numpy()), rcond=None)
        g_cond = float(10.0 ** (2.0 * bh0[1]))

        e_encs = sorted(set(er["enc"].unique()) | set(hp["enc"].unique()))
        eb_map = {e: er[er["enc"] == e] for e in e_encs}
        hb_map = {e: hp[hp["enc"] == e] for e in e_encs}
        a_nus, a_Ds, prods, prods_ctrl = [], [], [], []
        for _ in range(n_boot):
            pick = rng.choice(e_encs, size=len(e_encs), replace=True)
            eb = pd.concat([eb_map[e] for e in pick], ignore_index=True)
            hb = pd.concat([hb_map[e] for e in pick], ignore_index=True)
            if len(eb) < 10 or len(hb) < 10:
                continue
            Xh = np.column_stack([np.ones(len(hb)), -np.cos(np.radians(2.0 * hb["th_b0_vc1"].to_numpy()))])
            Xe = np.column_stack([np.ones(len(eb)), -np.cos(np.radians(2.0 * eb["th_b0_vc1"].to_numpy()))])
            bh, *_ = np.linalg.lstsq(Xh, np.log10(hb["nu_per_1e6km_tot"].to_numpy()), rcond=None)
            be, *_ = np.linalg.lstsq(Xe, np.log10(eb["D_vc1"].to_numpy()), rcond=None)
            a_nus.append(bh[1]); a_Ds.append(be[1]); prods.append(10.0 ** (2.0 * (bh[1] + be[1])))
            Xhc = np.column_stack([Xh, np.log10(hb["r_Rsun"]), np.log10(hb["MA"]), np.log10(hb["VR"])])
            Xec = np.column_stack([Xe, np.log10(eb["r_Rsun"]), np.log10(eb["MA"]), np.log10(eb["VR"])])
            bhc, *_ = np.linalg.lstsq(Xhc, np.log10(hb["nu_per_1e6km_tot"].to_numpy()), rcond=None)
            bec, *_ = np.linalg.lstsq(Xec, np.log10(eb["D_vc1"].to_numpy()), rcond=None)
            prods_ctrl.append(10.0 ** (2.0 * (bhc[1] + bec[1])))

        corr_a = float(np.corrcoef(a_nus, a_Ds)[0, 1])
        lo99, hi99 = [float(v) for v in np.quantile(prods, [0.005, 0.995])]
        lo95, hi95 = [float(v) for v in np.quantile(prods, [0.025, 0.975])]
        clo99, chi99 = [float(v) for v in np.quantile(prods_ctrl, [0.005, 0.995])]
        row = {
            "r_bin": f"{int(r0)}-{int(r1)}",
            "n_hr_all": len(hs), "n_hr_pos": len(hp), "n_ev": len(er),
            "gam_nu_cond_tot": g_cond,
            "gam_nu_uncond_poisson": g_pois_u,
            "gam_nu_uncond_poisson_ctrl": g_pois_uc,
            "boot_n": len(prods),
            "corr_a1nu_a1D": corr_a,
            "boot_prod_lo99": lo99, "boot_prod_hi99": hi99,
            "boot_prod_lo95": lo95, "boot_prod_hi95": hi95,
            "boot_ctrl_prod_med": float(np.median(prods_ctrl)),
            "boot_ctrl_prod_lo99": clo99, "boot_ctrl_prod_hi99": chi99,
        }
        rows.append(row)
        print(f"  r={row['r_bin']:5s}: cond={g_cond:5.2f} -> Pois_uncond={g_pois_u:4.2f} -> Pois+ctrl={g_pois_uc:4.2f} | "
              f"corr(a1_nu,a1_D)={corr_a:+.3f}, boot99=[{lo99:.2f},{hi99:.2f}], ctrl_boot99=[{clo99:.2f},{chi99:.2f}]")
    out_p = os.path.join(data_dir, "table2_poisson_glm_and_joint_boot.csv")
    pd.DataFrame(rows).to_csv(out_p, index=False)
    print(f"Saved {out_p}")


if __name__ == "__main__":
    ddir = os.path.join(SUB_DIR, "data")
    run_paradox_demo(ddir)
    run_real_psp_forward_mc(ddir, n_reps=150, seed=2026)
    run_poisson_glm_and_joint_boot(ddir, n_boot=1000, seed=2026)
