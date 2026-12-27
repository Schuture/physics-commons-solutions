#!/usr/bin/env python3
"""Reproduce numerical tables for PC-009644 from the compact results."""
import json
import os
import sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import theory

from project_paths import RESULTS as RES


def ms_se(vals):
    v = np.array([x for x in vals if x is not None and np.isfinite(x)], dtype=float)
    if len(v) == 0:
        return np.nan, np.nan
    return float(v.mean()), (float(v.std(ddof=1) / np.sqrt(len(v))) if len(v) > 1 else 0.0)


def fmt_ms(vals, nd=3):
    mu, se = ms_se(vals)
    if not np.isfinite(mu):
        return "   nan"
    if se == 0.0:
        return f"{mu:.{nd}f}"
    return f"{mu:.{nd}f}+/-{se:.{nd}f}"


EVENT = "bp_0.1_200__peak_exc__3.0__4ms"


def readout(row, key):
    """Return the continuous or event-count series statistics for a Part A fit."""
    if key in ("pop_A", "raster64_grid", "sub_64"):
        return row["spikes"][key]
    if key == "tile":
        return row["lfp_cont"]["no_overlap"]["none"]
    if key == "events":
        return row["lfp_thr"]["unscreened_1r"][EVENT]["second_order"]
    return row["lfp_cont"]["unscreened_1r"][key]


def step_errors(by_m, e1):
    """MAPE against analytic time, E1 population time, analytic gain, E1 gain ratio.

    Transform the seed-mean m estimate at each m. Take the same six conditions
    (including the reference m=0.90) with equal weight in all four columns.
    """
    m = np.array([row["m"] for row in e1])
    ref = list(m).index(0.90)
    tau_true = -2.0 / np.log(m)
    tau_obs = np.array([row["pop_A"]["tau_rel"] for row in e1])
    gain_obs = np.array([row["pop_A"]["chi_late"] for row in e1])

    def mape(pred, target):
        return 100.0 * np.mean(np.abs(pred / target - 1.0))

    scores = {}
    for key in ("pop_A", "none", "bp_0.1_200", "synbp_10_0.1_200", "tile",
                "raster64_grid", "sub_64", "syn_20", "bp_4_40", "events"):
        m_est = np.array([np.mean([readout(r, key)["mr_m_30"] for r in by_m[x]]) for x in m])
        tau = -2.0 / np.log(m_est)
        gain = 1.0 / (1.0 - m_est)
        scores[key] = (mape(tau, tau_true), mape(tau, tau_obs),
                       mape(gain, 1.0 / (1.0 - m)),
                       mape(gain / gain[ref], gain_obs / gain_obs[ref]))
    return scores


def late_step_model(e1):
    """Mean response in the late half of each finite step, normalized to 0.90."""
    ref = next(i for i, r in enumerate(e1) if r["m"] == 0.90)
    theory_late = []
    for r in e1:
        k = np.arange(r["Ton"] // 2 + 1, r["Ton"] + 1)
        theory_late.append(np.mean((1 - r["m"]**k) / (1 - r["m"])))
    return np.array(theory_late) / theory_late[ref]


def print_step_test(by_m, e1):
    print("\n=== TABLE 4: PREDICTIONS FROM A AND HELD-OUT POPULATION RESPONSES IN E1 ===")
    print("MAPE (%) | time vs nominal | time vs observed | gain vs nominal | ratio vs observed")
    for key, scores in step_errors(by_m, e1).items():
        print(f"{key:19s}", *(f"{v:7.1f}" for v in scores))
    print("m, nominal time, population time (ms), local RMS and theory (mm)")
    for r in e1:
        print(f"{r['m']:.3f} {r['tau_true']:.2f} {r['pop_A']['tau_rel']:.2f} "
              f"{r['loc_rms_meas']:.2f} {r['loc_rms_th']:.2f}")
    print("Direct late-step ratios, referenced to m=0.90")
    ref = next(row for row in e1 if row["m"] == 0.90)
    print("finite-step model", np.round(late_step_model(e1), 2))
    print("4–40 Hz relative to unfiltered field at 0.90 (%)",
          100 * ref["lfp_1r_bp4"]["late_on"] / ref["lfp_1r_none"]["late_on"])
    for key in ("pop_A", "lfp_1r_none", "lfp_1r_syn20", "lfp_1r_bp01", "lfp_1r_bp1", "lfp_1r_bp4"):
        print(key, np.round([r[key]["chi_late"] / ref[key]["chi_late"] for r in e1], 2))


def print_review_tables(A, B, C, D, E, F, by_m):
    print("\n=== TABLE 8: AVALANCHE SENSITIVITY AND LIF DIAGNOSTICS ===")
    sizes = np.unique(np.geomspace(8, 4096, 20).astype(int))
    print("DFA windows in A (samples)", sizes[(sizes >= 64) & (sizes <= 2048)])
    print("Random-64 maximum duration endpoint",
          max(r["spikes"]["sub_64"]["aval_4ms"]["tau_xmax"] for r in A))
    main_fits = []
    for m, rows in by_m.items():
        for r in rows:
            if m > 0:
                main_fits.extend([r["spikes"]["raster64_grid"]["aval_4ms"],
                                  r["lfp_thr"]["unscreened_1r"][EVENT]])
            if m >= 0.98:
                main_fits.append(r["lfp_thr"]["no_overlap"][EVENT])
    print("Minimum alpha and tau (grid and overlapping field at positive m, tiles at m>=0.98)",
          *(min(fit[k] for fit in main_fits) for k in ("alpha", "tau")))
    for m in (0.0, 0.85):
        tiles = [r["lfp_thr"]["no_overlap"][EVENT] for r in by_m[m]]
        print("Tile, outside analysis domain", m, "formal ratios",
              [(f["tau"] - 1) / (f["alpha"] - 1) for f in tiles])
    for r in by_m[0.995]:
        grid = r["spikes"]["raster64_grid"]["aval_4ms"]
        field = r["lfp_thr"]["unscreened_1r"][EVENT]
        print("m=0.995, seed", r["meta"]["seed"], "signed grid difference",
              grid["gamma_pred"] - grid["gamma_fit"], "field avalanches (n_aval, n_gamma_D)",
              field["n_aval"], field["n_gamma_D"])
    print("setting | alpha, tau, predicted slope, fitted slope, DCC, n_aval, n_gamma_D")

    def row(label, d):
        keys = ("alpha", "tau", "gamma_pred", "gamma_fit", "dcc")
        print(f"{label:44s}", *(f"{d.get(k,np.nan):.5f}" for k in keys),
              d.get("n_aval"), d.get("n_gamma_D"))

    r = next(r for r in A if r["tag"] == "A_m0.950_s41")
    for key, d in r["lfp_thr"]["unscreened_1r"].items():
        row(key, d)
    for k, v in r["spikes"]["raster64_grid"]["aval_bins"].items():
        row("grid bin (ms) " + k, v)
    row("zero recurrence, 20 ms, seed 11",
        A[0]["lfp_thr"]["unscreened_1r"]["syn_20__peak_exc__3.0__4ms"])
    for group in ("full_span", "dE_sweep", "low_rate", "quenched_rg"):
        for r in B[group]:
            label = f"{group} m={r['meta']['m_target']} dE={r['meta']['dE_mm']}"
            row(label, r["lfp_thr"]["unscreened_1r"][EVENT])
            print("  unfiltered field MR", r["lfp_cont"]["unscreened_1r"]["none"]["mr_m_30"])
    for r in C["T_conv"]:
        for prefix in ("spk_aval_", "lfp_aval_"):
            sub = {k[len(prefix):]: v for k, v in r.items() if k.startswith(prefix)}
            row(f"C2 {r['m']}, {r['T_sec']} s, {prefix}", sub)
    for r in D:
        tag = r["tag"]
        row(f"{tag} grid", r["spikes"]["raster64"]["aval_4ms"])
        for k in ("unscreened_1r", "no_overlap"):
            for proxy, d in r["lfp_thr"].items():
                v = d[k]["bp01_200_3SD"]
                row(f"{tag} {k} {proxy}", v)
                if 1 < v.get("alpha", 0) <= 1.05 and np.isfinite(v.get("gamma_fit", np.nan)):
                    raw = (v["tau"] - 1.0) / (v["alpha"] - 1.0)
                    print("  sensitivity only, DCC without 0.05 margin:", abs(raw - v["gamma_fit"]))
        keys = ("spike_lfp", "abs_curr", "net_curr")
        print("  MR (pop, grid, spike field, unsigned, net)",
              *(f"{v:.4f}" for v in [r["spikes"][k]["mr_m_30"] for k in ("pop_A", "raster64")]
                + [r["lfp_cont"][key]["unscreened_1r"]["none"]["mr_m_30"] for key in keys]))
        if "perturb" in r:
            print("  post-step times (unsigned, net)",
                  *(r["perturb"][key]["tau_rel"] for key in ("p_abs_1r", "p_net_1r")))

    print("\n=== TABLE 9: E2 FIELD-LEADING FITS (mr_neg, lags -1 through -30) ===")
    for mode in ("thm2b_xcorr", "thm2b_xcorr_steady"):
        for filt in ("syn_40", "bp_causal_4_40"):
            print(mode, filt, "m, auto, population, grid 64, random 640")
            for r in E[mode]:
                f = r[filt]
                print(f"{r['m']:.3f} {f['lfp_auto_mr30']:.5f}",
                      *(f"{f[k]['mr_neg']:.5f}" for k in ("pop_A", "raster64", "sub_640")))
            for key in ("pop_A", "raster64", "sub_640"):
                err, m, estimate = max((abs(r[filt][key]["mr_neg"] - r["m"]),
                                        r["m"], r[filt][key]["mr_neg"]) for r in E[mode])
                print(f"  {key:9s} max error {err:.9f} at m={m:.2f}, estimate {estimate:.9f}")
    print("Filter gains and LIF cross-correlation checks:", F["H_at_minv"], F["lif2d_thm2b_break"])

    print("\n=== TABLE 10: MEANS AND VARIANCE RATIOS, IN ASCENDING m ORDER ===")
    print("m values", list(by_m))
    for key in ("pop_A", "sub_64", "raster64_grid", "tile", "none", "syn_20", "bp_4_40", "events"):
        for stat in ("var", "fano", "mr_m_30"):
            means = {m: np.mean([readout(r, key)[stat] for r in rs]) for m, rs in by_m.items()}
            if stat == "var":
                print(key, "var/var(0.9)", np.round(np.array(list(means.values())) / means[0.9], 5))
            if stat == "fano" and key in ("pop_A", "sub_64", "none"):
                print(key, "Fano", np.round(list(means.values()), 5))
            if stat == "mr_m_30" and key == "none":
                print("Max |mean MR - m|", max(abs(v - m) for m, v in means.items()))
    mt = A[0]["meta"]
    kid = mt["kern_names"].index("unscreened_1r")
    print("Independent-site Fano prediction", (1-mt["s_bar"])*mt["kern_sum_g2"][kid]/mt["kern_sum_g"][kid])
    print("Max |offspring ratio - target| in A",
          max(abs(r["meta"]["m_hat_true"] - r["meta"]["m_target"]) for r in A))


def main():
    def load(name):
        with open(os.path.join(RES, name + ".json")) as f:
            return json.load(f)

    A, B, C = load("partA_msweep"), load("partB_controls"), load("partC_convergence")
    D, E, F = load("partD_lif2d"), load("partE_followup"), load("partF_thm2b_limits")

    ms = sorted({r["meta"]["m_target"] for r in A})
    by_m = {m: [r for r in A if r["meta"]["m_target"] == m] for m in ms}

    print("=== TABLE 1: MR[1..30] & MR_del[15..80] & DFA_long ACROSS m (PART A, L=20mm, T=300s) ===")
    for m in ms:
        rs = by_m[m]
        print(f"\n--- m = {m:.3f} (n_seeds={len(rs)}, m_hat_true={ms_se([r['meta']['m_hat_true'] for r in rs])[0]:.5f}) ---")
        rows = [
            ("pop_A (f=1)",        lambda r: r["spikes"]["pop_A"], "th_mr_30"),
            ("sub_16000 (0.40)",   lambda r: r["spikes"]["sub_16000"], "th_mr_30"),
            ("sub_2560 (0.064)",   lambda r: r["spikes"]["sub_2560"], "th_mr_30"),
            ("sub_640 (0.016)",    lambda r: r["spikes"]["sub_640"], "th_mr_30"),
            ("sub_160 (0.004)",    lambda r: r["spikes"]["sub_160"], "th_mr_30"),
            ("sub_64 (0.0016)",    lambda r: r["spikes"]["sub_64"], "th_mr_30"),
            ("raster64 (grid)",    lambda r: r["spikes"]["raster64_grid"], None),
            ("LFP tile none",      lambda r: r["lfp_cont"]["no_overlap"]["none"], "th_mr_30"),
            ("LFP lam=0.2 none",   lambda r: r["lfp_cont"]["screened_0.20"]["none"], "th_mr_30"),
            ("LFP lam=0.5 none",   lambda r: r["lfp_cont"]["screened_0.50"]["none"], "th_mr_30"),
            ("LFP lam=1.0 none",   lambda r: r["lfp_cont"]["screened_1.00"]["none"], "th_mr_30"),
            ("LFP lam=2.0 none",   lambda r: r["lfp_cont"]["screened_2.00"]["none"], "th_mr_30"),
            ("LFP 1/r none",       lambda r: r["lfp_cont"]["unscreened_1r"]["none"], "th_mr_30"),
            ("LFP 1/r syn_10",     lambda r: r["lfp_cont"]["unscreened_1r"]["syn_10"], "th_mr_30"),
            ("LFP 1/r syn_20",     lambda r: r["lfp_cont"]["unscreened_1r"]["syn_20"], "th_mr_30"),
            ("LFP 1/r syn_40",     lambda r: r["lfp_cont"]["unscreened_1r"]["syn_40"], "th_mr_30") if "syn_40" in rs[0]["lfp_cont"]["unscreened_1r"] else None,
            ("LFP 1/r bp0.1-200",  lambda r: r["lfp_cont"]["unscreened_1r"]["bp_0.1_200"], "th_mr_30"),
            ("LFP 1/r bp1-100",    lambda r: r["lfp_cont"]["unscreened_1r"]["bp_1_100"], "th_mr_30") if "bp_1_100" in rs[0]["lfp_cont"]["unscreened_1r"] else None,
            ("LFP 1/r bp4-40",     lambda r: r["lfp_cont"]["unscreened_1r"]["bp_4_40"], "th_mr_30"),
            ("LFP 1/r synbp10",    lambda r: r["lfp_cont"]["unscreened_1r"]["synbp_10_0.1_200"], "th_mr_30"),
            ("ThrLFP 1/r bp0.1 3S",lambda r: r["lfp_thr"]["unscreened_1r"]["bp_0.1_200__peak_exc__3.0__4ms"]["second_order"], None),
            ("ThrLFP tile bp0.1 3S",lambda r: r["lfp_thr"]["no_overlap"]["bp_0.1_200__peak_exc__3.0__4ms"]["second_order"], None),
        ]
        for item in rows:
            if item is None:
                continue
            lbl, fn, thk = item
            def safe_get(r, key):
                try:
                    return fn(r)[key]
                except KeyError:
                    return np.nan
            mr30 = fmt_ms([safe_get(r, "mr_m_30") for r in rs], 4)
            th30 = f"{ms_se([safe_get(r, thk) for r in rs])[0]:.4f}" if thk else "  -   "
            mrd = fmt_ms([safe_get(r, "mr_m_del15") for r in rs], 4)
            dfal = fmt_ms([safe_get(r, "dfa_long") for r in rs], 3)
            dfas = fmt_ms([safe_get(r, "dfa_short") for r in rs], 3)
            ti = fmt_ms([safe_get(r, "tau_int") for r in rs], 1)
            print(f"  {lbl:22s} | MR30={mr30:15s} (th={th30}) | MRd15={mrd:15s} | tau_i={ti:13s} | DFAs={dfas:13s} DFAl={dfal:13s}")

    print("\n=== TABLE 2: AVALANCHES (alpha, tau, gamma_fit, gamma_pred, DCC, collapse_err, z_exp) ===")
    for m in ms:
        rs = by_m[m]
        print(f"\n--- m = {m:.3f} ---")
        for lbl, fn in [
            ("raster64_grid 4ms",   lambda r: r["spikes"]["raster64_grid"]["aval_4ms"]),
            ("sub_64 4ms",          lambda r: r["spikes"]["sub_64"]["aval_4ms"]),
            ("LFP tile none 3SD",   lambda r: r["lfp_thr"]["no_overlap"]["none__peak_exc__3.0__4ms"]),
            ("LFP tile bp0.1 3SD",  lambda r: r["lfp_thr"]["no_overlap"]["bp_0.1_200__peak_exc__3.0__4ms"]),
            ("LFP l=0.2 bp0.1 3SD", lambda r: r["lfp_thr"]["screened_0.20"]["bp_0.1_200__peak_exc__3.0__4ms"]),
            ("LFP l=0.5 bp0.1 3SD", lambda r: r["lfp_thr"]["screened_0.50"]["bp_0.1_200__peak_exc__3.0__4ms"]),
            ("LFP l=1.0 bp0.1 3SD", lambda r: r["lfp_thr"]["screened_1.00"]["bp_0.1_200__peak_exc__3.0__4ms"]),
            ("LFP l=2.0 bp0.1 3SD", lambda r: r["lfp_thr"]["screened_2.00"]["bp_0.1_200__peak_exc__3.0__4ms"]),
            ("LFP 1/r none 3SD",    lambda r: r["lfp_thr"]["unscreened_1r"]["none__peak_exc__3.0__4ms"]),
            ("LFP 1/r bp0.1 3SD",   lambda r: r["lfp_thr"]["unscreened_1r"]["bp_0.1_200__peak_exc__3.0__4ms"]),
            ("LFP g0.5 bp0.1 3SD",  lambda r: r["lfp_thr"]["gauss_0.50"]["bp_0.1_200__peak_exc__3.0__4ms"]),
        ]:
            al = fmt_ms([fn(r).get("alpha") for r in rs], 3)
            ks = fmt_ms([fn(r).get("alpha_ks") for r in rs], 3)
            ze = fmt_ms([fn(r).get("alpha_z_exp") for r in rs], 1)
            ta = fmt_ms([fn(r).get("tau") for r in rs], 3)
            ln = ms_se([fn(r).get("alpha_llr_ln") for r in rs])[0]
            gf = fmt_ms([fn(r).get("gamma_fit") for r in rs], 3)
            gp = fmt_ms([fn(r).get("gamma_pred") for r in rs], 3)
            dc = fmt_ms([fn(r).get("dcc") for r in rs], 3)
            ce = fmt_ms([fn(r).get("err_col") for r in rs], 4)
            nv = ms_se([fn(r).get("n_aval") for r in rs])[0]
            xm = ms_se([fn(r).get("alpha_xmax") for r in rs])[0]
            print(f"  {lbl:20s} | n={nv:7.0f} xm={xm:4.0f} | a={al:13s}(KS={ks:13s},zE={ze:9s},LLRln={ln:.2f}) | t={ta:13s} | gf={gf:12s} gp={gp:12s} DCC={dc:12s} col={ce:14s}")

    print("\n=== TABLE 3: PAIR CORR & OVERLAP REVERSAL & BIVARIATE EXCEEDANCE ===")
    for m in [0.0, 0.95, 0.99]:
        rs = by_m[m]
        print(f"--- m = {m:.2f} ---")
        for k in ["no_overlap", "screened_0.20", "screened_0.50", "screened_1.00", "screened_2.00", "unscreened_1r", "gauss_0.50"]:
            p = rs[0]["lfp_pair"][k]
            nn_th = p["th_poisson_nn"]
            exc_3 = theory.thresholded_bivariate_exceedance_ratio(nn_th, 3.0)
            print(f"  {k:14s} | mean_c={ms_se([r['lfp_pair'][k]['none_mean'] for r in rs])[0]:.4f} (P0={p['th_poisson_mean']:.4f}) | nn_c={ms_se([r['lfp_pair'][k]['none_nn'] for r in rs])[0]:.4f} (P0={nn_th:.4f}) | BivNorm@3SD={exc_3:6.1f}x")

    print_step_test(by_m, E["high_snr_perturb"])

    print("\n=== TABLE 5: CONVERGENCE (L, T, dt) ===")
    print("-- System size L --")
    for r in C["L_conv"]:
        mt = r["meta"]
        print(f"  m={mt['m_target']:.2f} L={mt['L_mm']:4.0f}mm N={mt['N']:6d} | pop_MR={r['spikes']['pop_A']['mr_m_30']:.4f} sub64_MR={r['spikes']['sub_64']['mr_m_30']:.4f} lfp1r_MR={r['lfp_cont']['unscreened_1r']['none']['mr_m_30']:.4f} lfp_no_MR={r['lfp_cont']['no_overlap']['none']['mr_m_30']:.4f} | thr1r_a={r['lfp_thr']['unscreened_1r']['bp_0.1_200__peak_exc__3.0__4ms'].get('alpha',np.nan):.3f} DCC={r['lfp_thr']['unscreened_1r']['bp_0.1_200__peak_exc__3.0__4ms'].get('dcc',np.nan):.3f}")
    print("-- Sim length T --")
    for r in C["T_conv"]:
        print(f"  m={r['m']:.2f} T={r['T_steps']:6d} ({r['T_sec']:5.0f}s) | pop={r['pop_mr30']:.4f} sub64={r['sub64_mr30']:.4f} 1r={r['lfp1r_none_mr30']:.4f} syn20={r['lfp1r_syn20_mr30']:.4f} dfa={r['lfp1r_none_dfa_long']:.3f} a_sp={r['spk_aval_alpha']:.3f} a_lf={r['lfp_aval_alpha']:.3f} dcc={r['lfp_aval_dcc']:.3f}")
    print("-- Time step dt (tau_net=40 ms, tau_syn=20 ms) --")
    for r in C["dt_conv"]:
        print(f"  dt={r['dt_ms']:.1f}ms m={r['m_dt']:.5f} | pop_tau={r['pop_tau_ms']:.2f} 1r_tau={r['lfp1r_none_tau_ms']:.2f} syn20_tau={r['lfp1r_syn20_tau_ms']:.2f} (th={r['th_lfp1r_syn20_tau_ms']:.2f})")

    print("\n=== TABLE 6: CONTROLS & LIMITING CASES (PART B) ===")
    print("-- Full-span array (dE=2.5 mm) --")
    for r in B["full_span"]:
        mt = r["meta"]
        print(f"  m={mt['m_target']:.2f} | no_ov_MR={r['lfp_cont']['no_overlap']['none']['mr_m_30']:.4f} 1r_MR={r['lfp_cont']['unscreened_1r']['none']['mr_m_30']:.4f} | thr_1r_a={r['lfp_thr']['unscreened_1r']['bp_0.1_200__peak_exc__3.0__4ms'].get('alpha',np.nan):.3f} n={r['lfp_thr']['unscreened_1r']['bp_0.1_200__peak_exc__3.0__4ms'].get('n_aval',0)} | pair_nn_1r={r['lfp_pair']['unscreened_1r']['none_nn']:.4f}")
    print("-- Low rate 0.1 Hz (isolated avalanches) --")
    for r in B["low_rate"]:
        mt = r["meta"]
        sp = r["spikes"]["pop_A_aval_raw"]
        s64 = r["spikes"]["raster64_grid"]["aval_4ms"]
        l1 = r["lfp_thr"]["unscreened_1r"]["bp_0.1_200__peak_exc__3.0__4ms"]
        ln = r["lfp_thr"]["no_overlap"]["bp_0.1_200__peak_exc__3.0__4ms"]
        print(f"  m={mt['m_target']:.2f} | pop_a={sp.get('alpha',np.nan):.3f}(n={sp['n_aval']}) s64_a={s64.get('alpha',np.nan):.3f}(n={s64['n_aval']}) | thr_no_a={ln.get('alpha',np.nan):.3f}(n={ln['n_aval']}) thr_1r_a={l1.get('alpha',np.nan):.3f}(n={l1['n_aval']},DCC={l1.get('dcc',np.nan):.3f}) | 1r_MR={r['lfp_cont']['unscreened_1r']['none']['mr_m_30']:.4f}")
    print("-- Random-position control (40k sites, about 1000 neighbors) --")
    for r in B["quenched_rg"]:
        mt = r["meta"]
        print(f"  m={mt['m_target']:.2f} m_hat={mt['m_hat_true']:.5f} | pop_MR={r['spikes']['pop_A']['mr_m_30']:.4f} s64_MR={r['spikes']['sub_64']['mr_m_30']:.4f} 1r_MR={r['lfp_cont']['unscreened_1r']['none']['mr_m_30']:.4f} syn20_MR={r['lfp_cont']['unscreened_1r']['syn_20']['mr_m_30']:.4f} | thr_1r_a={r['lfp_thr']['unscreened_1r']['bp_0.1_200__peak_exc__3.0__4ms'].get('alpha',np.nan):.3f}")
    print("-- Bi-exponential permutation degeneracy --")
    for k, v in B["biexp_degeneracy"].items():
        print(f"  {k}: m={v['m']:.5f}, a={v['a']:.5f}, LFP_MR30={v['lfp_mr_30']:.4f}, ACF={np.round(v['lfp_acf_lags'], 4)}, biexp=({v['lfp_biexp']['m_slow']:.4f},{v['lfp_biexp']['m_fast']:.4f})")
        print(f"    spike-LFP xcorr[-10,-5,0,+5,+10]: {[round(v['spike_lfp_xcorr'][str(l)],4) for l in [-10,-5,0,5,10]]}")

    if D is not None:
        print("\n=== TABLE 7: 2D SPATIAL E/I LIF CROSS-MODEL CHECK ===")
        for r in D:
            mt = r["meta"]
            print(f"  {r['tag']:15s} r={mt['mean_rate_hz']:5.2f}Hz CV={r['spikes']['cv_isi_mean']:.2f} | MR: pop={r['spikes']['pop_A']['mr_m_30']:.3f} s64={r['spikes']['sub_64']['mr_m_30']:.3f} spk1r={r['lfp_cont']['spike_lfp']['unscreened_1r']['none']['mr_m_30']:.3f} abs1r={r['lfp_cont']['abs_curr']['unscreened_1r']['none']['mr_m_30']:.3f} net1r={r['lfp_cont']['net_curr']['unscreened_1r']['none']['mr_m_30']:.3f} bp4_abs={r['lfp_cont']['abs_curr']['unscreened_1r']['bp_4_40']['mr_m_30']:.3f}")
            sp_a = r["spikes"]["raster64"]["aval_4ms"]
            la = r["lfp_thr"]["abs_curr"]["unscreened_1r"]["bp01_200_3SD"]
            ln = r["lfp_thr"]["net_curr"]["unscreened_1r"]["bp01_200_3SD"]
            print(f"    aval: spk64_a={sp_a.get('alpha',np.nan):.3f}(DCC={sp_a.get('dcc',np.nan):.3f}) abs1r_a={la.get('alpha',np.nan):.3f}(DCC={la.get('dcc',np.nan):.3f}) net1r_a={ln.get('alpha',np.nan):.3f}(DCC={ln.get('dcc',np.nan):.3f})")

    # Global theory accuracy check across ALL lattice Part A runs (none, syn, bp, AND synbp filters)!
    errs_none, errs_syn, errs_bp, errs_synbp = [], [], [], []
    for r in A:
        for kname in r["meta"]["kern_names"]:
            for fn, d in r["lfp_cont"][kname].items():
                if "th_mr_30" in d and np.isfinite(d["th_mr_30"]) and np.isfinite(d["mr_m_30"]):
                    e = abs(d["mr_m_30"] - d["th_mr_30"])
                    if fn == "none": errs_none.append(e)
                    elif fn.startswith("syn_"): errs_syn.append(e)
                    elif fn.startswith("bp_"): errs_bp.append(e)
                    elif fn.startswith("synbp_"): errs_synbp.append(e)
    print(f"\n=== THEORY vs SIMULATION MAE ON MR[1..30] (ALL {len(A)} PART A RUNS x 11 KERNELS) ===")
    print(f"  unfiltered (n={len(errs_none)}): MAE={np.mean(errs_none):.5f}, max={np.max(errs_none):.5f}")
    print(f"  synaptic   (n={len(errs_syn)}): MAE={np.mean(errs_syn):.5f}, max={np.max(errs_syn):.5f}")
    print(f"  bandpass   (n={len(errs_bp)}): MAE={np.mean(errs_bp):.5f}, max={np.max(errs_bp):.5f}")
    print(f"  synbp      (n={len(errs_synbp)}): MAE={np.mean(errs_synbp):.5f}, max={np.max(errs_synbp):.5f}")


    print_review_tables(A, B, C, D, E, F, by_m)


if __name__ == "__main__":
    main()
