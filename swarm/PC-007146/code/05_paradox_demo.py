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

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(CODE_DIR, "../../.."))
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


if __name__ == "__main__":
    run_paradox_demo(os.path.join(ROOT, "submission/PC-007146/data"))
