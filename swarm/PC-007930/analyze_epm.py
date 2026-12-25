#!/usr/bin/env python3
"""Quantitative analysis of PC-007930 2D thermal Eshelby EPM dataset."""
import os, re, json, math
import numpy as np
from scipy.optimize import curve_fit
from scipy.stats import chi2 as chi2_dist

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "epm_data")
OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "analysis_out")
os.makedirs(OUT_DIR, exist_ok=True)


def parse_summaries(path):
    rows = []
    if not os.path.exists(path):
        return rows
    with open(path) as f:
        for line in f:
            if not line.startswith("SUMMARY "):
                continue
            d = {}
            for k, v in re.findall(r"(\w+)=([^\s]+)", line):
                m = re.match(r"^([+-]?[\d.eE+-]+)\(([\d.eE+-]+)\)$", v)
                if m:
                    d[k] = float(m.group(1))
                    d[k + "_err"] = float(m.group(2))
                else:
                    v0 = v.rstrip("s")
                    try:
                        d[k] = float(v0)
                    except ValueError:
                        d[k] = v0
            rows.append(d)
    return rows


def wls_stats(y, yhat, yerr):
    r = (y - yhat) / yerr
    c2 = float(np.sum(r * r))
    return c2


def main():
    summary = {}

    # 1. Convergence & AQS limit
    conv = parse_summaries(os.path.join(DATA_DIR, "01_convergence.txt"))
    summary["dt_conv_T3e-3"] = [r for r in conv if r["mode"] == "dyn" and r["T"] == 3e-3]
    summary["dt_conv_T0_gd1e-2"] = [r for r in conv if r["mode"] == "dyn" and r["T"] == 0 and r["gdot"] == 1e-2]
    summary["dt_conv_tau_sb"] = [r for r in conv if r["mode"] == "tau_sb"]
    summary["aqs_limit_L64"] = [r for r in conv if r["mode"] in ("aqs", "dyn") and r["T"] == 0 and int(r["L"]) == 64 and r["nruns"] == 40]

    # 2. Intrinsic tau_SB(L, T)
    tsb = parse_summaries(os.path.join(DATA_DIR, "02_tau_sb.txt"))
    t0 = sorted([r for r in tsb if r["T"] == 0 and r["nruns"] != 40], key=lambda r: r["L"])
    L_t = np.array([r["L"] for r in t0])
    tau = np.array([r["tau"] for r in t0])
    terr = np.array([r["tau_err"] for r in t0])
    mtau = np.array([r["med_tau"] for r in t0])
    weff = np.array([r["weff"] for r in t0])
    werr = np.array([r["weff_err"] for r in t0])

    f_pow = lambda x, a, b: a * x ** b
    f_log = lambda x, a, b: a + b * np.log(x)

    pp, cp = curve_fit(f_pow, L_t, tau, sigma=terr, absolute_sigma=True, p0=[2.0, 0.40])
    pl, cl = curve_fit(f_log, L_t, tau, sigma=terr, absolute_sigma=True, p0=[-7.0, 4.5])
    c2_p = wls_stats(tau, f_pow(L_t, *pp), terr)
    c2_l = wls_stats(tau, f_log(L_t, *pl), terr)
    dof = len(L_t) - 2
    # Holdout L=384
    pp_h, _ = curve_fit(f_pow, L_t[:-1], tau[:-1], sigma=terr[:-1], absolute_sigma=True, p0=[2.0, 0.40])
    pl_h, _ = curve_fit(f_log, L_t[:-1], tau[:-1], sigma=terr[:-1], absolute_sigma=True, p0=[-7.0, 4.5])
    # AQS band width & PR
    pw, cw = curve_fit(f_pow, L_t, weff, sigma=werr, absolute_sigma=True, p0=[0.6, 0.64])
    c2_w = wls_stats(weff, f_pow(L_t, *pw), werr)

    print("=== INTRINSIC tau_SB(L, T=0) (L=16..384) ===")
    print(f"Power law: tau = ({pp[0]:.3f}+/-{np.sqrt(cp[0,0]):.3f}) * L^({pp[1]:.4f}+/-{np.sqrt(cp[1,1]):.4f}), chi2={c2_p:.2f}/{dof} (p={chi2_dist.sf(c2_p, dof):.3f})")
    print(f"Log law:   tau = ({pl[0]:.3f}+/-{np.sqrt(cl[0,0]):.3f}) + ({pl[1]:.3f}+/-{np.sqrt(cl[1,1]):.3f})*ln(L), chi2={c2_l:.2f}/{dof} (p={chi2_dist.sf(c2_l, dof):.4f})")
    print(f"Holdout L=384: actual={tau[-1]:.2f}+/-{terr[-1]:.2f}, pow_pred={f_pow(384,*pp_h):.2f}, log_pred={f_log(384,*pl_h):.2f}")
    print(f"Band width: weff = ({pw[0]:.3f}+/-{np.sqrt(cw[0,0]):.3f}) * L^({pw[1]:.4f}+/-{np.sqrt(cw[1,1]):.4f}), chi2={c2_w:.2f}/{dof}")
    summary["tau_sb_fit"] = {
        "a_pow": float(pp[0]), "a_pow_err": float(np.sqrt(cp[0,0])),
        "beta": float(pp[1]), "beta_err": float(np.sqrt(cp[1,1])),
        "chi2_pow": c2_p, "dof": dof, "p_pow": float(chi2_dist.sf(c2_p, dof)),
        "c0_log": float(pl[0]), "c1_log": float(pl[1]),
        "chi2_log": c2_l, "p_log": float(chi2_dist.sf(c2_l, dof)),
        "holdout_384_actual": float(tau[-1]), "holdout_384_err": float(terr[-1]),
        "holdout_384_pow": float(f_pow(384, *pp_h)), "holdout_384_log": float(f_log(384, *pl_h)),
        "weff_amp": float(pw[0]), "weff_exp": float(pw[1]), "weff_exp_err": float(np.sqrt(cw[1,1])),
    }

    # 3. Main grid (dedup preferring 03b)
    mrows = parse_summaries(os.path.join(DATA_DIR, "03_main_grid.txt")) + \
            parse_summaries(os.path.join(DATA_DIR, "03b_main_tail.txt"))
    md = {}
    for r in mrows:
        md[(r["mode"], int(r["L"]), r["T"], r["gdot"])] = r

    # Peak-stress thermal softening fits: spk(0, gd, L) - spk(T, gd, L) = A * T^mu AND log-corrected Kramers form
    print("\n=== PEAK STRESS THERMAL SOFTENING: spk(T, gdot, L) ===")
    Ts_pos = [3e-4, 1e-3, 3e-3, 1e-2]
    soft_rows = []
    for L in [32, 64, 128]:
        for gd in [3e-2, 1e-2, 3e-3, 1e-3, 3e-4, 1e-4]:
            if ("dyn", L, 0.0, gd) not in md:
                continue
            s0 = md[("dyn", L, 0.0, gd)]["spk"]
            s0e = md[("dyn", L, 0.0, gd)]["spk_err"]
            ts, ds, dse = [], [], []
            for T in Ts_pos:
                if ("dyn", L, T, gd) in md:
                    r = md[("dyn", L, T, gd)]
                    ts.append(T); ds.append(s0 - r["spk"])
                    dse.append(math.hypot(s0e, r["spk_err"]))
            if len(ts) < 4:
                continue
            ts = np.array(ts); ds = np.array(ds); dse = np.array(dse)
            p_js, c_js = curve_fit(lambda T, A: A * T**(2/3), ts, ds, sigma=dse, absolute_sigma=True, p0=[2.0])
            c2_js = wls_stats(ds, p_js[0]*ts**(2/3), dse)
            soft_rows.append((L, gd, s0, p_js[0], math.sqrt(c_js[0,0]), c2_js, ds[-1], ds[-1]/(1e-2**(2/3))))
            if L in (64, 128):
                print(f"L={L:3d} gd={gd:6.0e} spk0={s0:.4f}: A_max(mu=2/3)={p_js[0]:.3f}+/-{math.sqrt(c_js[0,0]):.3f}, chi2={c2_js:.2f}/3")

    # Test Kramers scaling: (spk(0) - spk(T, gd, L))^(3/2) / T  vs  ln(L^2 / gd) across ALL L=16..512, gd=1e-4..3e-2, T=1e-3,3e-3,1e-2
    xs_k, ys_k, yes_k, lbls_k = [], [], [], []
    for (mode, L, T, gd), r in md.items():
        if mode != "dyn" or T not in (1e-3, 3e-3, 1e-2):
            continue
        if ("dyn", L, 0.0, gd) not in md:
            continue
        r0 = md[("dyn", L, 0.0, gd)]
        d = r0["spk"] - r["spk"]
        de = math.hypot(r0["spk_err"], r["spk_err"])
        if d <= 0.015:
            continue
        # x = ln(L^2 * T^(2/3) / gd), y = d^(3/2) / T  (saddle-node Arrhenius: E0*(d)^1.5 / T = ln(C * L^2 * T^(2/3) / gd))
        x = math.log(L * L * (T ** (2.0 / 3.0)) / gd)
        y = (d ** 1.5) / T
        ye = 1.5 * (d ** 0.5) * de / T
        xs_k.append(x); ys_k.append(y); yes_k.append(ye); lbls_k.append((L, T, gd, d))
    xs_k = np.array(xs_k); ys_k = np.array(ys_k); yes_k = np.array(yes_k)
    # Fit y = m * x + b (theoretical slope m = 1/E0 = 1.0 when E0 = 1.0!)
    pk, ck = curve_fit(lambda x, m, b: m * x + b, xs_k, ys_k, sigma=yes_k, absolute_sigma=True, p0=[1.0, -4.0])
    # Also compare with simple power law (NO ln L^2)
    r2_k = 1.0 - np.sum((ys_k - (pk[0]*xs_k + pk[1]))**2) / np.sum((ys_k - np.mean(ys_k))**2)
    # Compare with x_nol = ln(1/gd) (no L^2)
    xs_nl = np.array([math.log(1.0 / g) for (L, T, g, d) in lbls_k])
    pnl, _ = curve_fit(lambda x, m, b: m * x + b, xs_nl, ys_k, sigma=yes_k, absolute_sigma=True, p0=[1.0, 0.0])
    r2_nl = 1.0 - np.sum((ys_k - (pnl[0]*xs_nl + pnl[1]))**2) / np.sum((ys_k - np.mean(ys_k))**2)
    # Compare with x_nolog = T^(2/3) only => y = const
    print(f"\n=== KRAMERS BARRIER TEST (n={len(xs_k)} points, T=1e-3..1e-2, L=16..512, gd=1e-4..3e-2) ===")
    print(f"d^(3/2)/T vs ln(L^2 T^(2/3)/gd): slope={pk[0]:.3f}+/-{math.sqrt(ck[0,0]):.3f}, intercept={pk[1]:.3f}, R^2={r2_k:.4f}")
    print(f"d^(3/2)/T vs ln(1/gd) (no L^2):  slope={pnl[0]:.3f}, R^2={r2_nl:.4f}")
    # Also check strictly for R=0.08 EPM: spk(0) - spk(T) using E0=1.0 predicted x_a(T, gd, L) with fixed prefactor!
    # Solve for effective shift: at gd <= 3e-3 where single-band nucleation holds!
    mask_sb = np.array([g <= 3e-3 for (L, T, g, d) in lbls_k])
    pk_sb, ck_sb = curve_fit(lambda x, m, b: m * x + b, xs_k[mask_sb], ys_k[mask_sb], sigma=yes_k[mask_sb], absolute_sigma=True, p0=[1.0, -4.0])
    r2_sb = 1.0 - np.sum((ys_k[mask_sb] - (pk_sb[0]*xs_k[mask_sb] + pk_sb[1]))**2) / np.sum((ys_k[mask_sb] - np.mean(ys_k[mask_sb]))**2)
    print(f"Single-band subset (gd<=3e-3, n={mask_sb.sum()}): slope={pk_sb[0]:.3f}+/-{math.sqrt(ck_sb[0,0]):.3f}, intercept={pk_sb[1]:.3f}, R^2={r2_sb:.4f}")
    summary["kramers_collapse"] = {
        "n_all": int(len(xs_k)), "slope_all": float(pk[0]), "slope_all_err": float(math.sqrt(ck[0,0])),
        "intercept_all": float(pk[1]), "R2_all": float(r2_k), "R2_no_L": float(r2_nl),
        "n_sb": int(mask_sb.sum()), "slope_sb": float(pk_sb[0]), "slope_sb_err": float(math.sqrt(ck_sb[0,0])),
        "R2_sb": float(r2_sb),
    }

    # 4. Crossover length scale L*(T, gdot) from saturation of xi, pr_p, and nb slope at large L
    print("\n=== CROSSOVER LENGTH SCALE L*(T, gdot) ===")
    lstar_rows = []
    for T in [0.0, 3e-4, 1e-3, 3e-3, 1e-2]:
        for gd in [3e-2, 1e-2, 3e-3]:
            sub = sorted([md[("dyn", L, T, gd)] for L in [16, 32, 64, 128, 256, 512] if ("dyn", L, T, gd) in md], key=lambda r: r["L"])
            if len(sub) < 4:
                continue
            big = [r for r in sub if r["L"] >= 128]
            xi_inf = float(np.mean([r["xi"] for r in big]))
            xi_std = float(np.std([r["xi"] for r in big]))
            pr_inf = float(np.mean([r["pr_p"] for r in big]))
            dg_inf = float(np.mean([r["dgam1090"] for r in big]))
            tau_inf = float(np.mean([r["tau"] for r in big]))
            # Predicted L* from tau_SB(L*) = tau_inf => L* = (tau_inf / a_pow)^(1/beta)
            lstar_from_tau = (tau_inf / pp[0]) ** (1.0 / pp[1])
            lstar_from_nb = sub[-1]["L"] / sub[-1]["nb"]
            lstar_rows.append((T, gd, xi_inf, xi_std, pr_inf, dg_inf, tau_inf, lstar_from_tau, lstar_from_nb, sub[-1]["L"]))
            print(f"T={T:6.0e} gd={gd:6.0e} (Lmax={int(sub[-1]['L']):3d}): xi_inf={xi_inf:5.2f}({xi_std:4.2f}) pr_inf={pr_inf:.3f} dg_inf={dg_inf:.4f} tau_inf={tau_inf:5.2f} L*(tau)={lstar_from_tau:5.1f} L/nb={lstar_from_nb:5.1f}")
    summary["lstar_table"] = [
        {"T": r[0], "gdot": r[1], "xi_inf": r[2], "pr_inf": r[4], "dg_inf": r[5],
         "tau_inf": r[6], "lstar_from_tau": r[7], "L_over_nb": r[8], "Lmax": int(r[9])}
        for r in lstar_rows
    ]

    # 5. Steady-state flow curve Herschel-Bulkley + T^(2/3)
    hrows = parse_summaries(os.path.join(DATA_DIR, "04_highT_steady.txt"))
    print("\n=== STEADY-STATE DYNAMIC YIELD STRESS sigma_y(T) ===")
    Ts_ss = [0.0, 1e-3, 3e-3, 1e-2, 3e-2]
    sy_list, sye_list = [], []
    for T in Ts_ss:
        sub = sorted([r for r in hrows if r["mode"] == "steady" and r["T"] == T], key=lambda r: r["gdot"])
        gds = np.array([r["gdot"] for r in sub])
        sss = np.array([r["sig_ss"] for r in sub])
        sse = np.array([r["sig_ss_err"] for r in sub])
        # Fit with fixed n=0.5 (standard 2D EPM HB exponent) and report lowest gdot too
        p_hb, c_hb = curve_fit(lambda g, sy, K: sy + K * g**0.5, gds, sss, sigma=sse, absolute_sigma=True, p0=[0.35, 0.3])
        sy_list.append(p_hb[0]); sye_list.append(math.sqrt(c_hb[0,0]))
        print(f"T={T:6.0e}: sig_y(HB,n=0.5)={p_hb[0]:.4f}+/-{math.sqrt(c_hb[0,0]):.4f}, K={p_hb[1]:.3f}, lowest(1e-3)={sss[0]:.4f}")
    Ts_ss = np.array(Ts_ss); sy_arr = np.array(sy_list); sye_arr = np.array(sye_list)
    p_sy, c_sy = curve_fit(lambda T, s0, A: s0 - A * T**(2/3), Ts_ss, sy_arr, sigma=sye_arr, absolute_sigma=True, p0=[0.41, 1.2])
    c2_sy = wls_stats(sy_arr, p_sy[0] - p_sy[1]*Ts_ss**(2/3), sye_arr)
    print(f"sigma_y(T) = ({p_sy[0]:.4f}+/-{math.sqrt(c_sy[0,0]):.4f}) - ({p_sy[1]:.3f}+/-{math.sqrt(c_sy[1,1]):.3f}) * T^(2/3), chi2={c2_sy:.2f}/3")
    summary["steady_state"] = {
        "T": Ts_ss.tolist(), "sig_y": sy_arr.tolist(), "sig_y_err": sye_arr.tolist(),
        "sig_y0": float(p_sy[0]), "A_ss": float(p_sy[1]), "A_ss_err": float(math.sqrt(c_sy[1,1])),
        "chi2": c2_sy
    }

    # 6. Barrier exponent test alpha = 1.0, 1.5, 2.0 (05_robustness.txt)
    rrows = parse_summaries(os.path.join(DATA_DIR, "05_robustness.txt"))
    print("\n=== BARRIER EXPONENT TEST (alpha=1.0, 1.5, 2.0; L=64, gdot=1e-3) ===")
    al_out = {}
    for al in [1.0, 1.5, 2.0]:
        sub = sorted([r for r in rrows if r["alpha"] == al and r["R"] == 0.08 and r["det"] == 0], key=lambda r: r["T"])
        s0 = sub[0]["spk"]; s0e = sub[0]["spk_err"]
        ts = np.array([r["T"] for r in sub if r["T"] >= 1e-3])
        ds = np.array([s0 - r["spk"] for r in sub if r["T"] >= 1e-3])
        dse = np.array([math.hypot(s0e, r["spk_err"]) for r in sub if r["T"] >= 1e-3])
        # Fit ds = A * T^mu for alpha=1.5,2.0 (alpha=1.0 only T=1e-2 has significant shift)
        if al >= 1.5:
            p_m, c_m = curve_fit(lambda T, A, mu: A * T**mu, ts, ds, sigma=dse, absolute_sigma=True, p0=[2.0, 1.0/al])
            print(f"alpha={al:.1f} (1/alpha={1/al:.3f}): fitted mu={p_m[1]:.3f}+/-{math.sqrt(c_m[1,1]):.3f}, A={p_m[0]:.3f}")
            al_out[str(al)] = {"pred_mu": 1.0/al, "fit_mu": float(p_m[1]), "fit_mu_err": float(math.sqrt(c_m[1,1])), "ds_at_1e-2": float(ds[-1])}
        else:
            print(f"alpha={al:.1f} (1/alpha=1.000): ds(T=1e-3)={ds[0]:.4f}, ds(T=3e-3)={ds[1]:.4f}, ds(T=1e-2)={ds[2]:.4f}")
            al_out[str(al)] = {"pred_mu": 1.0, "ds_at_1e-2": float(ds[-1])}
    summary["alpha_test"] = al_out

    # Save compact CSV of main grid
    csv_path = os.path.join(OUT_DIR, "epm_main_grid.csv")
    cols = ["mode", "L", "R", "T", "gdot", "alpha", "dt", "nruns", "spk", "spk_err",
            "gpk", "gpk_err", "dsig", "dsig_err", "dgam1090", "dgam1090_err", "med_dg",
            "tau", "tau_err", "med_tau", "edSig", "edGam", "chi_con", "chi_dis",
            "pr_p", "pr_p_err", "weff", "weff_err", "xi", "xi_err", "nb", "nb_err",
            "aniso", "npre", "ndrop", "sig_ss", "sig_ss_err"]
    with open(csv_path, "w") as f:
        f.write(",".join(cols) + "\n")
        for key in sorted(md.keys()):
            r = md[key]
            f.write(",".join(str(r.get(c, "")) for c in cols) + "\n")

    with open(os.path.join(OUT_DIR, "epm_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\nSaved {csv_path} and epm_summary.json")


if __name__ == "__main__":
    main()
