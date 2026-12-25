#!/usr/bin/env python3
"""Print complete quantitative tables & verify all theoretical claims for PC-009644."""
import json
import os
import sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import theory

RES = os.path.abspath("submission/PC-009644/results")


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


def main():
    A = json.load(open(os.path.join(RES, "partA_msweep.json")))
    B = json.load(open(os.path.join(RES, "partB_controls.json")))
    C = json.load(open(os.path.join(RES, "partC_convergence.json")))
    D_path = os.path.join(RES, "partD_lif2d.json")
    D = json.load(open(D_path)) if os.path.exists(D_path) else None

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
            gf = fmt_ms([fn(r).get("gamma_fit") for r in rs], 3)
            gp = fmt_ms([fn(r).get("gamma_pred") for r in rs], 3)
            dc = fmt_ms([fn(r).get("dcc") for r in rs], 3)
            ce = fmt_ms([fn(r).get("err_col") for r in rs], 4)
            nv = ms_se([fn(r).get("n_aval") for r in rs])[0]
            xm = ms_se([fn(r).get("alpha_xmax") for r in rs])[0]
            print(f"  {lbl:20s} | n={nv:7.0f} xm={xm:4.0f} | a={al:13s}(KS={ks:13s},zE={ze:9s}) | t={ta:13s} | gf={gf:12s} gp={gp:12s} DCC={dc:12s} col={ce:14s}")

    print("\n=== TABLE 3: PAIR CORR & OVERLAP REVERSAL & BIVARIATE EXCEEDANCE ===")
    for m in [0.0, 0.95, 0.99]:
        rs = by_m[m]
        print(f"--- m = {m:.2f} ---")
        for k in ["no_overlap", "screened_0.20", "screened_0.50", "screened_1.00", "screened_2.00", "unscreened_1r", "gauss_0.50"]:
            p = rs[0]["lfp_pair"][k]
            nn_th = p["th_poisson_nn"]
            exc_3 = theory.thresholded_bivariate_exceedance_ratio(nn_th, 3.0)
            print(f"  {k:14s} | mean_c={ms_se([r['lfp_pair'][k]['none_mean'] for r in rs])[0]:.4f} (P0={p['th_poisson_mean']:.4f}) | nn_c={ms_se([r['lfp_pair'][k]['none_nn'] for r in rs])[0]:.4f} (P0={nn_th:.4f}) | BivNorm@3SD={exc_3:6.1f}x")

    print("\n=== TABLE 4: HELD-OUT PERTURBATION PREDICTION ERRORS ===")
    ref_m = 0.90
    chi_ref = {
        "pop_A": ms_se([r["perturb"]["glob_pop_A"]["chi_late"] for r in by_m[ref_m]])[0],
        "sub64": ms_se([r["perturb"]["glob_sub64"]["chi_late"] for r in by_m[ref_m]])[0],
        "lfp_no_none": ms_se([r["perturb"]["glob_lfp_none_no_overlap"]["chi_late"] for r in by_m[ref_m]])[0],
        "lfp_1r_none": ms_se([r["perturb"]["glob_lfp_none_unscreened_1r"]["chi_late"] for r in by_m[ref_m]])[0],
        "lfp_1r_syn20": ms_se([r["perturb"]["glob_lfp_syn20_unscreened_1r"]["chi_late"] for r in by_m[ref_m]])[0],
        "lfp_1r_bp01": ms_se([r["perturb"]["glob_lfp_bp01_unscreened_1r"]["chi_late"] for r in by_m[ref_m]])[0],
        "lfp_1r_bp1": ms_se([r["perturb"]["glob_lfp_bp1_unscreened_1r"]["chi_late"] for r in by_m[ref_m]])[0],
        "lfp_1r_bp4": ms_se([r["perturb"]["glob_lfp_bp4_unscreened_1r"]["chi_late"] for r in by_m[ref_m]])[0],
    }
    for m in [0.85, 0.90, 0.95, 0.98, 0.99, 0.995]:
        rs = by_m[m]
        tau_true = -2.0 / np.log(m)
        chi_ratio_true = (1.0 - ref_m) / (1.0 - m)
        t_meas = ms_se([r["perturb"]["glob_pop_A"]["tau_rel"] for r in rs])[0]
        c_A = ms_se([r["perturb"]["glob_pop_A"]["chi_late"] for r in rs])[0] / chi_ref["pop_A"]
        c_1r = ms_se([r["perturb"]["glob_lfp_none_unscreened_1r"]["chi_late"] for r in rs])[0] / chi_ref["lfp_1r_none"]
        c_syn = ms_se([r["perturb"]["glob_lfp_syn20_unscreened_1r"]["chi_late"] for r in rs])[0] / chi_ref["lfp_1r_syn20"]
        c_bp1 = ms_se([r["perturb"]["glob_lfp_bp1_unscreened_1r"]["chi_late"] for r in rs])[0] / chi_ref["lfp_1r_bp1"]
        c_bp4 = ms_se([r["perturb"]["glob_lfp_bp4_unscreened_1r"]["chi_late"] for r in rs])[0] / chi_ref["lfp_1r_bp4"]
        # Out-of-sample predicted tau_rel from spontaneous MR[1..30]
        t_p_A = ms_se([r["spikes"]["pop_A"]["mr_tau_30"] for r in rs])[0]
        t_p_s64 = ms_se([r["spikes"]["sub_64"]["mr_tau_30"] for r in rs])[0]
        t_p_1r = ms_se([r["lfp_cont"]["unscreened_1r"]["none"]["mr_tau_30"] for r in rs])[0]
        t_p_syn = ms_se([r["lfp_cont"]["unscreened_1r"]["syn_20"]["mr_tau_30"] for r in rs])[0]
        t_p_bp1 = ms_se([r["lfp_cont"]["unscreened_1r"].get("bp_1_100", {}).get("mr_tau_30", np.nan) for r in rs])[0]
        # Spatial spread
        rm_pop = ms_se([r["perturb"]["loc_pop_A"]["rms_spread_mm"] for r in rs])[0]
        rm_th = rs[0]["perturb"]["loc_pop_A"]["th_rms_spread_mm"]
        rm_no = ms_se([r["perturb"]["loc_lfp_rms_mm"]["no_overlap"] for r in rs])[0]
        rm_1r = ms_se([r["perturb"]["loc_lfp_rms_mm"]["unscreened_1r"] for r in rs])[0]
        print(f"m={m:.3f} | tau_true={tau_true:6.1f} meas={t_meas:6.1f} | pred_tau: pop={t_p_A:6.1f} s64={t_p_s64:6.1f} 1r={t_p_1r:6.1f} syn20={t_p_syn:6.1f} bp1={t_p_bp1:6.1f} | chi/c0: th={chi_ratio_true:5.2f} A={c_A:5.2f} 1r={c_1r:5.2f} syn={c_syn:5.2f} bp1={c_bp1:5.2f} bp4={c_bp4:5.2f} | loc_rms: th={rm_th:.2f} A={rm_pop:.2f} no={rm_no:.2f} 1r={rm_1r:.2f}")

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
    print("-- Quenched random-gas replica (N=40k, K=1000) --")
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


if __name__ == "__main__":
    main()
