#!/usr/bin/env python3
"""Quantitative analysis of PC-007930 2D thermal Eshelby EPM dataset."""
import os, re, json, math
import numpy as np
from scipy.optimize import curve_fit
from scipy.stats import chi2 as chi2_dist

ROOT = os.environ.get("PC007930_DATA_ROOT", os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(ROOT, "epm_data")
OUT_DIR = os.path.join(ROOT, "analysis_out")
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
                    # Only elapsed carries a unit suffix. Preserve "aqs".
                    v0 = v.rstrip("s") if k == "elapsed" else v
                    try:
                        d[k] = float(v0)
                    except ValueError:
                        d[k] = v0
            d.pop("elapsed", None)
            rows.append(d)
    return rows


def wls_stats(y, yhat, yerr):
    r = (y - yhat) / yerr
    c2 = float(np.sum(r * r))
    return c2


def replay_series(tsb):
    """Separate the two ensembles in 02_tau_sb (run_epm_prod.sh, stage 2).

    The SUMMARY format does not include the seed and prints a default gdot
    even in mode=tau_sb. The replay itself always has zero drive.
    """
    counts = {16: 60, 24: 60, 32: 60, 48: 60, 64: 60, 96: 60,
              128: 30, 192: 30, 256: 16, 384: 6}
    sizes, temperatures = [], []
    for r in tsb:
        if (r["mode"], r["dt"], r["R"], r["alpha"], r["det"]) != ("tau_sb", .05, .08, 1.5, 0):
            raise ValueError(f"Unexpected replay protocol: {r}")
        if r["T"] == 0 and counts.get(r["L"]) == r["nruns"]:
            sizes.append(r)  # seed 201
        elif r["L"] == 64 and r["nruns"] == 40:
            temperatures.append(r)  # seed 202
        else:
            raise ValueError(f"Unrecognized replay row: {r}")
    sizes.sort(key=lambda r: r["L"])
    temperatures.sort(key=lambda r: r["T"])
    if [r["L"] for r in sizes] != sorted(counts):
        raise ValueError("Missing or duplicated size in the T=0 replay series")
    if [r["T"] for r in temperatures] != [0, 1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 2e-2]:
        raise ValueError("Missing or duplicated temperature in the L=64 control")
    return sizes, temperatures


def finite_sizes(md):
    """Keep each finite L separate. End-point changes are descriptive only."""
    fields = ("dsig", "dgam1090", "tau", "pr_p", "xi", "nb")
    keys = ("T", "gdot", "L", "nruns", "chi_dis", "med_tau")
    keys += tuple(k for f in fields for k in (f, f + "_err"))
    print("\n=== MEASURED SIZES (no extrapolation) ===")
    rows, windows = [], []
    for T in (0., 1e-2):
        for gd in (3e-2, 1e-2, 3e-3):
            series = [md["dyn", L, T, gd] for L in (64, 128, 256, 512)]
            for r in series:
                rows.append({k: r[k] for k in keys})
                print(f"T={T:.0e} gd={gd:.0e} L={r['L']:3.0f} n={r['nruns']:2.0f} "
                      f"ds={r['dsig']:.5f} dg={r['dgam1090']:.5f} tau={r['tau']:.4f} "
                      f"P={r['pr_p']:.5f} xi={r['xi']:.3f} nb={r['nb']:.2f}")
            for first in series[:2]:
                last = series[-1]
                windows.append({
                    "T": T, "gdot": gd, "L_start": int(first["L"]), "L_end": int(last["L"]),
                    "percent_change": {f: 100 * (last[f] / first[f] - 1) for f in fields},
                })
    return {"rows": rows, "endpoint_changes": windows}


def window_checks(md, hrows):
    """Paired extensions of the recorded strain, kept outside the main grid."""
    path = os.path.join(DATA_DIR, "06_window_check.txt")
    runs = parse_summaries(path)
    with open(path) as f:
        metadata = re.findall(r"^# gmax=(\S+) seed=(\d+)$", f.read(), re.M)
    if len(runs) != 11 or len(metadata) != len(runs):
        raise ValueError("Expected eleven window checks with strain and seed labels")
    cols = ("spk", "dsig", "dgam1090", "tau", "med_tau", "pr_p", "xi", "nb")
    pairs = []
    for extended, (end, seed) in zip(runs, metadata):
        L, T, rate = int(extended["L"]), extended["T"], extended["gdot"]
        seed = int(seed)
        if seed == 401:
            original, = [r for r in hrows if r["mode"] == "dyn" and r["L"] == L
                         and r["T"] == T and r["gdot"] == rate]
            start = {.05: .75, .08: .60, .10: .55}[T]
        else:
            original = md["dyn", L, T, rate]
            start = .98 if T == .01 else (1.20 if L == 512 else 1.15)
            if seed != (302 if L == 512 else 301):
                raise ValueError("Window check uses a different seed")
        if start >= float(end) or any(original[k] != extended[k]
                                      for k in ("mode", "nruns", "dt", "R", "alpha", "det")):
            raise ValueError("Incompatible window comparison")
        pair = {"L": L, "T": T, "gdot": rate, "seed": seed, "nruns": int(original["nruns"]),
                "original_gmax": start, "extended_gmax": float(end)}
        for label, series in (("original", original), ("extended", extended)):
            pair[label] = {k: v for k, v in series.items() if k.removesuffix("_err") in cols}
        pairs.append(pair)
    return pairs


def main():
    summary = {
        "notes": {
            "uncertainty": "Standard error of each mean, except gpk_err which is a sample standard deviation.",
            "replay": "In tau_sb and aqs the printed gdot is an unused default. In tau_sb the dgam1090 field duplicates the elapsed 10-90% time. Use tau.",
            "finite_size": "Rows are separate measured sizes. Percent changes use 100*(last/first-1) on the tabulated means.",
            "window_checks": "Paired extensions of the end strain using unchanged seeds. These are not independent samples.",
        }
    }

    # 1. Convergence & AQS limit
    conv = parse_summaries(os.path.join(DATA_DIR, "01_convergence.txt"))
    summary["dt_conv_T3e-3"] = [r for r in conv if r["mode"] == "dyn" and r["T"] == 3e-3]
    summary["dt_conv_T0_gd1e-2"] = [r for r in conv if r["mode"] == "dyn" and r["T"] == 0 and r["gdot"] == 1e-2 and r["nruns"] == 30]
    summary["dt_conv_tau_sb"] = [r for r in conv if r["mode"] == "tau_sb"]
    summary["aqs_limit_L64"] = [r for r in conv if r["mode"] in ("aqs", "dyn") and r["T"] == 0 and int(r["L"]) == 64 and r["nruns"] == 40]
    if len(summary["aqs_limit_L64"]) != 9 or sum(r["mode"] == "aqs" for r in summary["aqs_limit_L64"]) != 1:
        raise ValueError("Expected eight rates and one AQS reference at L=64")

    # 2. Sample-specific AQS triggers, with starting stress varying with L.
    tsb = parse_summaries(os.path.join(DATA_DIR, "02_tau_sb.txt"))
    t0, tscan = replay_series(tsb)
    replay_fields = ("L", "nruns", "T", "spk", "spk_err", "tau", "tau_err", "med_tau",
                     "dsig", "dsig_err", "pr_p", "pr_p_err", "weff", "weff_err",
                     "xi", "xi_err", "nb", "nb_err", "aniso")
    summary["replay_size_scan"] = [{k: r[k] for k in replay_fields} for r in t0]
    summary["replay_temperature_control"] = [{k: r[k] for k in replay_fields} for r in tscan]
    L_t = np.array([r["L"] for r in t0])
    tau = np.array([r["tau"] for r in t0])
    terr = np.array([r["tau_err"] for r in t0])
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

    print("=== ZERO-DRIVE REPLAY (T=0, each sample at its own AQS trigger) ===")
    for r in t0:
        print(f"L={r['L']:3.0f} n={r['nruns']:2.0f} start={r['spk']:.5f}+/-{r['spk_err']:.5f} "
              f"tau={r['tau']:.4f}+/-{r['tau_err']:.4f}")
    print("The fitted size dependence includes the change in starting stress.")
    print(f"Replay power fit: tau = ({pp[0]:.3f}+/-{np.sqrt(cp[0,0]):.3f}) * L^({pp[1]:.4f}+/-{np.sqrt(cp[1,1]):.4f}), chi2={c2_p:.2f}/{dof} (p={chi2_dist.sf(c2_p, dof):.3f})")
    print(f"Replay log fit:   tau = ({pl[0]:.3f}+/-{np.sqrt(cl[0,0]):.3f}) + ({pl[1]:.3f}+/-{np.sqrt(cl[1,1]):.3f})*ln(L), chi2={c2_l:.2f}/{dof} (p={chi2_dist.sf(c2_l, dof):.4f})")
    print(f"Holdout L=384: actual={tau[-1]:.2f}+/-{terr[-1]:.2f}, pow_pred={f_pow(384,*pp_h):.2f}, log_pred={f_log(384,*pl_h):.2f}")
    print(f"Replay width diagnostic: weff = ({pw[0]:.3f}+/-{np.sqrt(cw[0,0]):.3f}) * L^({pw[1]:.4f}+/-{np.sqrt(cw[1,1]):.4f}), chi2={c2_w:.2f}/{dof}")
    summary["tau_sb_fit"] = {
        "protocol": "Zero drive from each sample's own pre-avalanche AQS peak. The effective size exponent includes the change in starting stress with L.",
        "fit_to": "Mean 10-90% times, weighted by inverse squared SE, L=16..384, T=0, seed=201",
        "a_pow": float(pp[0]), "a_pow_err": float(np.sqrt(cp[0,0])),
        "beta": float(pp[1]), "beta_err": float(np.sqrt(cp[1,1])),
        "chi2_pow": c2_p, "dof": dof, "p_pow": float(chi2_dist.sf(c2_p, dof)),
        "c0_log": float(pl[0]), "c1_log": float(pl[1]),
        "chi2_log": c2_l, "p_log": float(chi2_dist.sf(c2_l, dof)),
        "holdout_384_actual": float(tau[-1]), "holdout_384_err": float(terr[-1]),
        "holdout_384_pow": float(f_pow(384, *pp_h)), "holdout_384_log": float(f_log(384, *pl_h)),
        "weff_amp": float(pw[0]), "weff_amp_err": float(np.sqrt(cw[0,0])),
        "weff_exp": float(pw[1]), "weff_exp_err": float(np.sqrt(cw[1,1])), "weff_chi2": c2_w,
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

    summary["peak_shift_amplitudes"] = [
        dict(zip(("L", "gdot", "spk0", "A_max", "A_max_err", "chi2", "d_T1e-2", "d_over_T23"), r))
        for r in soft_rows
    ]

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
    # Compare two single-predictor regressions with free slope and intercept.
    pk, ck = curve_fit(lambda x, m, b: m * x + b, xs_k, ys_k, sigma=yes_k, absolute_sigma=True, p0=[1.0, -4.0])
    r2_k = 1.0 - np.sum((ys_k - (pk[0]*xs_k + pk[1]))**2) / np.sum((ys_k - np.mean(ys_k))**2)
    # Compare with x_nol = ln(1/gd) (no L^2)
    xs_nl = np.array([math.log(1.0 / g) for (L, T, g, d) in lbls_k])
    pnl, cnl = curve_fit(lambda x, m, b: m * x + b, xs_nl, ys_k, sigma=yes_k, absolute_sigma=True, p0=[1.0, 0.0])
    r2_nl = 1.0 - np.sum((ys_k - (pnl[0]*xs_nl + pnl[1]))**2) / np.sum((ys_k - np.mean(ys_k))**2)
    # R^2 here scores the fitted curve with unweighted residuals.
    print(f"\n=== KRAMERS BARRIER TEST (n={len(xs_k)} points, T=1e-3..1e-2, L=16..512, gd=1e-4..3e-2) ===")
    print(f"d^(3/2)/T vs ln(L^2 T^(2/3)/gd): slope={pk[0]:.3f}+/-{math.sqrt(ck[0,0]):.3f}, intercept={pk[1]:.3f}, R^2={r2_k:.4f}")
    print(f"d^(3/2)/T vs ln(1/gd) (no L^2):  slope={pnl[0]:.3f}, R^2={r2_nl:.4f}")
    # Descriptive fits only. Repeated seeds and reuse of the T=0 baseline
    # make the errors correlated. The diagonal WLS errors are nominal.
    ln_area = np.array([math.log(L * L) for (L, T, g, d) in lbls_k])
    ln_T = np.array([math.log(T) for (L, T, g, d) in lbls_k])
    design = np.column_stack((np.ones_like(ys_k), ln_area, xs_nl, ln_T))
    def linear_comparison(X):
        Xw = X / yes_k[:, None]
        coefficients = np.linalg.lstsq(Xw, ys_k / yes_k, rcond=None)[0]
        errors = np.sqrt(np.diag(np.linalg.inv(Xw.T @ Xw)))
        resid = ys_k - X @ coefficients
        r2 = 1 - (resid @ resid) / np.sum((ys_k - ys_k.mean())**2)
        return {"coefficients": coefficients.tolist(), "nominal_se": errors.tolist(),
                "R2_unweighted": float(r2)}
    multi = linear_comparison(design)
    corrected = linear_comparison(np.column_stack((np.ones_like(ys_k), xs_nl + 2*ln_T/3)))
    print(f"Intercept, ln(L^2), ln(1/gd), ln(T): {multi}")
    summary["kramers_collapse"] = {
        "n_all": int(len(xs_k)), "slope_all": float(pk[0]), "slope_all_err": float(math.sqrt(ck[0,0])),
        "intercept_all": float(pk[1]), "R2_all": float(r2_k), "R2_no_L": float(r2_nl),
        "slope_no_L": float(pnl[0]), "slope_no_L_err": float(np.sqrt(cnl[0,0])),
        "predictors": ["intercept", "ln(L^2)", "ln(1/gdot)", "ln(T)"],
        "multiple": multi, "log_T23_over_gdot": corrected,
    }

    # 4. Size-resolved values for the two reference temperatures.
    summary["finite_size"] = finite_sizes(md)

    # 5. Steady-state flow curve Herschel-Bulkley + T^(2/3)
    hrows = parse_summaries(os.path.join(DATA_DIR, "04_highT_steady.txt"))
    summary["window_checks"] = window_checks(md, hrows)
    print("\n=== STEADY-STATE DYNAMIC YIELD STRESS sigma_y(T) ===")
    Ts_ss = [0.0, 1e-3, 3e-3, 1e-2, 3e-2]
    summary["thermal_sweep_L64"] = [
        {k:v for k, v in r.items() if k != "elapsed"} for r in hrows
        if r["mode"] == "dyn" and r["L"] == 64 and r["gdot"] == 1e-3
    ]
    sy_list, sye_list, hb_scores = [], [], []
    for T in Ts_ss:
        sub = sorted([r for r in hrows if r["mode"] == "steady" and r["T"] == T], key=lambda r: r["gdot"])
        gds = np.array([r["gdot"] for r in sub])
        sss = np.array([r["sig_ss"] for r in sub])
        sse = np.array([r["sig_ss_err"] for r in sub])
        # Fit with fixed n=0.5 (standard 2D EPM HB exponent) and report lowest gdot too
        p_hb, c_hb = curve_fit(lambda g, sy, K: sy + K * g**0.5, gds, sss, sigma=sse, absolute_sigma=True, p0=[0.35, 0.3])
        hb_scores.append(wls_stats(sss, p_hb[0] + p_hb[1] * np.sqrt(gds), sse))
        sy_list.append(p_hb[0]); sye_list.append(math.sqrt(c_hb[0,0]))
        print(f"T={T:6.0e}: sig_y(HB,n=0.5)={p_hb[0]:.4f}+/-{math.sqrt(c_hb[0,0]):.4f}, K={p_hb[1]:.3f}, lowest(1e-3)={sss[0]:.4f}")
    Ts_ss = np.array(Ts_ss); sy_arr = np.array(sy_list); sye_arr = np.array(sye_list)
    p_sy, c_sy = curve_fit(lambda T, s0, A: s0 - A * T**(2/3), Ts_ss, sy_arr, sigma=sye_arr, absolute_sigma=True, p0=[0.41, 1.2])
    c2_sy = wls_stats(sy_arr, p_sy[0] - p_sy[1]*Ts_ss**(2/3), sye_arr)
    print(f"sigma_y(T) = ({p_sy[0]:.4f}+/-{math.sqrt(c_sy[0,0]):.4f}) - ({p_sy[1]:.3f}+/-{math.sqrt(c_sy[1,1]):.3f}) * T^(2/3), chi2={c2_sy:.2f}/3")
    summary["steady_state"] = {
        "T": Ts_ss.tolist(), "sig_y": sy_arr.tolist(), "sig_y_err": sye_arr.tolist(),
        "sig_y0": float(p_sy[0]), "A_ss": float(p_sy[1]), "A_ss_err": float(math.sqrt(c_sy[1,1])),
        "chi2": c2_sy, "HB_chi2_by_T": hb_scores, "sig_y0_err": float(np.sqrt(c_sy[0,0]))
    }

    # 6. Barrier exponent test alpha = 1.0, 1.5, 2.0 (05_robustness.txt)
    rrows = parse_summaries(os.path.join(DATA_DIR, "05_robustness.txt"))
    print("\n=== BARRIER EXPONENT TEST (alpha=1.0, 1.5, 2.0; L=64, gdot=1e-3) ===")
    summary["controls"] = [{k: v for k, v in r.items() if k != "elapsed"} for r in rrows]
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
        json.dump(summary, f, indent=2, allow_nan=False)
        f.write("\n")
    print(f"\nSaved {csv_path} and epm_summary.json")


if __name__ == "__main__":
    main()
