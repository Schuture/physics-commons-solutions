#!/usr/bin/env python3
"""Generates all quantitative summary tables, dimensionless collapse statistics,
LHS uncertainty intervals, and size-distribution comparisons for PC-012748."""
import os
import math
import numpy as np
import pandas as pd

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(BASE_DIR, "data")
KB = 8.617333262e-5
A0 = 0.287e-9
OMEGA_A = 0.5 * A0**3
RHO_A = 1.0 / OMEGA_A
D0 = 1.0e-7
R_IV = A0 * (3.0 / math.pi) ** (1.0 / 3.0)


def load(name):
    p = os.path.join(DATA, name)
    return pd.read_csv(p) if os.path.exists(p) else None


def safe_ratio(a, b):
    return float(a) / float(b) if b and abs(b) > 1e-30 else float("nan")


def main():
    print("=================================================================")
    print("PC-012748 QUANTITATIVE ANALYSIS SUMMARY")
    print("=================================================================")

    # 1. EXP1: He et al. (2024) Benchmark + DFT 2.30 eV vs Xolotl 0.873 eV
    d1 = load("exp1_benchmark.csv")
    if d1 is not None:
        print(f"\n[EXP1] rows={len(d1)}, max cons_I={d1['cons_I'].max():.2e}, cons_V={d1['cons_V'].max():.2e}, cons_He={d1['cons_He'].max():.2e}")
        print("\n--- Scenario 1 (1000 s, 1 Hz, tau_p=1 us, K_avg=4.2e-8 dpa/s): DFT vs Xolotl ---")
        print(f"{'Eb':>4} {'T':>4} {'N_Icl_c':>10} {'Icl_p/c':>8} {'N_Vcl_c':>10} {'Vcl_p/c':>10} {'N_HV_c':>10} {'HV_p/c':>10} {'sw_p/c':>10}")
        for eb in ["dft", "xol"]:
            for T in [373, 573, 773]:
                rc = d1[d1["tag"] == f"s1_{eb}_T{T}_f1_1000_cont"]
                rp = d1[d1["tag"] == f"s1_{eb}_T{T}_f1_1000_puls"]
                if len(rc) and len(rp):
                    c, p = rc.iloc[0], rp.iloc[0]
                    print(f"{eb:>4} {T:>4} {c['N_Icl']:10.2e} {safe_ratio(p['N_Icl'],c['N_Icl']):8.3f} "
                          f"{c['N_Vcl']:10.2e} {safe_ratio(p['N_Vcl'],c['N_Vcl']):10.3e} "
                          f"{c['N_HV']:10.2e} {safe_ratio(p['N_HV'],c['N_HV']):10.3e} {safe_ratio(p['swelling'],c['swelling']):10.3e}")

        print("\n--- Scenario 2 (200 s, fixed K_avg=4.2e-8 dpa/s): frequency dependence (DFT vs Xolotl) ---")
        for eb in ["dft", "xol"]:
            for T in [373, 573, 773]:
                rc = d1[d1["tag"] == f"s1_{eb}_T{T}_f1_cont"]
                if not len(rc):
                    continue
                c = rc.iloc[0]
                parts = []
                for f in [0.1, 0.5, 1, 2, 5, 10]:
                    tag = f"s1_{eb}_T{T}_f1_puls" if f == 1 else f"s2_{eb}_T{T}_f{f}_puls"
                    rp = d1[d1["tag"] == tag]
                    if len(rp):
                        p = rp.iloc[0]
                        parts.append(f"f={f}:HV={safe_ratio(p['N_HV'],c['N_HV']):.2e},I={safe_ratio(p['N_Icl'],c['N_Icl']):.3f}")
                print(f"  {eb} T={T}K (cont HV={c['N_HV']:.2e}): " + " | ".join(parts))

        print("\n--- Scenario 1 (200 s, fixed shot=4.2e-8 dpa, f=1,2,5,10 Hz) ---")
        for eb in ["dft", "xol"]:
            for T in [373, 573, 773]:
                parts = []
                for f in [1, 2, 5, 10]:
                    rc = d1[d1["tag"] == f"s1_{eb}_T{T}_f{f}_cont"]
                    rp = d1[d1["tag"] == f"s1_{eb}_T{T}_f{f}_puls"]
                    if len(rc) and len(rp):
                        c, p = rc.iloc[0], rp.iloc[0]
                        parts.append(f"f={f}:I={safe_ratio(p['N_Icl'],c['N_Icl']):.3f},HV={safe_ratio(p['N_HV'],c['N_HV']):.2e}")
                print(f"  {eb} T={T}K: " + " | ".join(parts))

    # Size distributions at 1000 s, 1 Hz
    print("\n--- Size Distributions (1000 s, 1 Hz, DFT 2.30 eV) ---")
    for T in [373, 573, 773]:
        for mode in ["cont", "pulsed"]:
            df = load(f"dist_T{T}_1Hz_{mode}.csv")
            if df is None:
                continue
            Icl = df[(df["type"] == 0) & (df["i"] >= 2)]
            Vcl = df[(df["type"] == 1) & (df["v"] >= 2)]
            HV = df[df["type"].isin([3, 12])]
            def stats(sub, col):
                if not len(sub) or sub["conc_m3"].sum() <= 0:
                    return 0.0, 0.0, 0.0
                tot = sub["conc_m3"].sum()
                mu = (sub[col] * sub["conc_m3"]).sum() / tot
                mx = sub[col].max()
                return tot, mu, mx
            nI, mI, xI = stats(Icl, "i")
            nV, mV, xV = stats(Vcl, "v")
            nH, mH, xH = stats(HV, "v")
            print(f"  T={T} {mode:6s}: I_cl N={nI:.2e} mean={mI:.2f} max={xI:.0f} | V_cl N={nV:.2e} mean={mV:.2f} max={xV:.0f} | HV N={nH:.2e} mean_V={mH:.2f} max_V={xH:.0f}")

    # 2. EXP2: (tau_p, t_off) map & substantial fluence 0.01 - 1.0 dpa
    d2 = load("exp2_duration_spacing.csv")
    if d2 is not None:
        print(f"\n[EXP2] rows={len(d2)}, max cons_I={d2['cons_I'].max():.2e}, cons_V={d2['cons_V'].max():.2e}, cons_He={d2['cons_He'].max():.2e}")
        for T in [373, 573, 773]:
            rc = d2[d2["tag"] == f"demo_cont_T{T}_d0.0001"]
            if not len(rc):
                rc = d2[d2["tag"] == f"demo_cont_T{T}_d1e-04"]
            if len(rc):
                c = rc.iloc[0]
                print(f"\n--- (tau_p, t_off) DEMO K_avg=1e-6, 1e-4 dpa, T={T}K (cont HV={c['N_HV']:.2e}, Icl={c['N_Icl']:.2e}, sw={c['swelling']:.2e}) ---")
                sub = d2[d2["tag"].str.startswith(f"demo_T{T}_tp")]
                for _, r in sub.iterrows():
                    print(f"  tp={r['tau_p']:.0e} to={r['t_off']:.0e} Ki={r['K_inst']:.1e}: I_p/c={safe_ratio(r['N_Icl'],c['N_Icl']):.3f} "
                          f"HV_p/c={safe_ratio(r['N_HV'],c['N_HV']):.2e} sw_p/c={safe_ratio(r['swelling'],c['swelling']):.2e} "
                          f"mI={r['mean_Icl']:.2f} mV_HV={r['mean_V_HV']:.2f} fT_I={r['f_tail_I']:.2f}")
            print(f"  [Substantial fluence T={T}K, K_avg=1e-6 dpa/s]:")
            for dpa_s in ["0.01", "0.1", "1.0"]:
                rcd = d2[d2["tag"] == f"demo_cont_T{T}_d{dpa_s}"]
                if not len(rcd):
                    continue
                cd = rcd.iloc[0]
                print(f"    cont dpa={dpa_s}: Icl={cd['N_Icl']:.2e}(m={cd['mean_Icl']:.1f},fT={cd['f_tail_I']:.2f}) HV={cd['N_HV']:.2e}(mV={cd['mean_V_HV']:.1f},fT={cd['f_tail_HV']:.2f}) sw={cd['swelling']:.2e}")
                hs = d2[d2["tag"].str.startswith(f"hi_T{T}_") & d2["tag"].str.endswith(f"_d{dpa_s}")]
                for _, r in hs.iterrows():
                    print(f"      {r['tag']}: I_p/c={safe_ratio(r['N_Icl'],cd['N_Icl']):.3f}(fT={r['f_tail_I']:.2f}) "
                          f"HV_p/c={safe_ratio(r['N_HV'],cd['N_HV']):.3f}(mV={r['mean_V_HV']:.1f},fT={r['f_tail_HV']:.2f}) sw_p/c={safe_ratio(r['swelling'],cd['swelling']):.3f}")

    # 3. EXP3: (T, f) map
    d3 = load("exp3_T_freq.csv")
    if d3 is not None:
        print(f"\n[EXP3] rows={len(d3)}, max cons_I={d3['cons_I'].max():.2e}, cons_V={d3['cons_V'].max():.2e}, cons_He={d3['cons_He'].max():.2e}")
        for eb in ["dft", "xol"]:
            print(f"\n--- (T, f) HV_p/c map (100 s, K_avg=4.2e-8, tau_p=1 us, {eb}) ---")
            fs = [0.1, 0.5, 1.0, 5.0, 20.0]
            print(f"{'T[K]':>5} " + " ".join(f"{'f='+str(f):>11}" for f in fs) + "   | cont_HV")
            for T in sorted(d3["T0"].unique()):
                T = int(T)
                rc = d3[d3["tag"] == f"tf_{eb}_T{T}_cont"]
                if not len(rc):
                    continue
                c = rc.iloc[0]
                vals = []
                for f in fs:
                    rp = d3[d3["tag"] == f"tf_{eb}_T{T}_f{f}"]
                    vals.append(f"{safe_ratio(rp.iloc[0]['N_HV'], c['N_HV']):11.2e}" if len(rp) else f"{'N/A':>11}")
                print(f"{T:5d} " + " ".join(vals) + f"   | {c['N_HV']:.2e}")
            print(f"--- (T, f) I_cl p/c map ({eb}) ---")
            print(f"{'T[K]':>5} " + " ".join(f"{'f='+str(f):>11}" for f in fs) + "   | cont_Icl")
            for T in sorted(d3["T0"].unique()):
                T = int(T)
                rc = d3[d3["tag"] == f"tf_{eb}_T{T}_cont"]
                if not len(rc):
                    continue
                c = rc.iloc[0]
                vals = []
                for f in fs:
                    rp = d3[d3["tag"] == f"tf_{eb}_T{T}_f{f}"]
                    vals.append(f"{safe_ratio(rp.iloc[0]['N_Icl'], c['N_Icl']):11.3f}" if len(rp) else f"{'N/A':>11}")
                print(f"{T:5d} " + " ".join(vals) + f"   | {c['N_Icl']:.2e}")

    # 4. EXP4: Scaling collapse
    d4 = load("exp4_scaling_collapse.csv")
    if d4 is not None:
        print(f"\n[EXP4] rows={len(d4)}, max cons_I={d4['cons_I'].max():.2e}, cons_V={d4['cons_V'].max():.2e}")
        d4["rho_d"] = d4["tag"].str.extract(r"sc_r([0-9e+-]+)_")[0].astype(float)
        d4["tau_I"] = 1.0 / (1.15 * d4["rho_d"] * D0 * np.exp(-0.27 / (KB * d4["T0"])))
        d4["tau_V"] = 1.0 / (1.00 * d4["rho_d"] * D0 * np.exp(-0.60 / (KB * d4["T0"])))
        d4["Gamma0"] = 4.0 * math.pi * R_IV * 0.327 * RHO_A / (1.15 * d4["rho_d"])
        d4["Gamma_eff"] = d4["Gamma0"] * d4["K_inst"] * d4["tau_I"] * (1.0 - np.exp(-d4["tau_p"] / d4["tau_I"]))
        # Account for multi-shot V accumulation when t_off < tau_V: effective V pool factor
        d4["f_acc_V"] = np.minimum(5.0, 1.0 / (1.0 - np.exp(-np.maximum(1e-12, d4["t_off"] / d4["tau_V"]))))
        d4["Gamma_2p"] = d4["Gamma_eff"] * d4["f_acc_V"]
        d4["f_surv"] = d4["S_I"] / (0.327 * RHO_A * d4["dpa"])
        # Analytic ansatz: f_surv = ln(1 + c * Gamma_eff) / (c * Gamma_eff) (exact for impulse bimolecular decay!)
        # Actually verify! For dc/dt = -k_s c - k_r c^2 from c_0: c_sink/c_0 = ln(1 + G) / G where G = k_r c_0 / k_s = Gamma_shot!
        for name, col in [("1-param Gamma_eff", "Gamma_eff"), ("2-param Gamma_2p (w/ V accum)", "Gamma_2p")]:
            g = d4[col].values
            y = d4["f_surv"].values
            best_c, best_rmse = 1.0, 999.0
            for c in np.logspace(-1, 1, 201):
                pred = np.where(c * g < 1e-6, 1.0 - 0.5 * c * g, np.log1p(c * g) / (c * g))
                rmse = float(np.sqrt(np.mean((y - pred) ** 2)))
                if rmse < best_rmse:
                    best_rmse, best_c = rmse, float(c)
            pred_1 = np.where(g < 1e-6, 1.0 - 0.5 * g, np.log1p(g) / g)
            rmse_1 = float(np.sqrt(np.mean((y - pred_1) ** 2)))
            print(f"  Exact analytic log(1+G)/G vs {name}: RMSE(c=1)={rmse_1:.4f}, best c={best_c:.3f} RMSE={best_rmse:.4f}")
        # Check high-T (t_off >> tau_V) subset strictly
        ht = d4[d4["t_off"] > 5.0 * d4["tau_V"]]
        g = ht["Gamma_eff"].values
        y = ht["f_surv"].values
        pred_1 = np.where(g < 1e-6, 1.0 - 0.5 * g, np.log1p(g) / g)
        print(f"  Single-shot limit (t_off > 5 tau_V, n={len(ht)}): exact zero-parameter log(1+Gamma_eff)/Gamma_eff RMSE={np.sqrt(np.mean((y-pred_1)**2)):.4f}, max_abs={np.max(np.abs(y-pred_1)):.4f}")
        # Also compare 1/(1+G)
        pred_pad = 1.0 / (1.0 + g)
        print(f"    (compare Padé 1/(1+Gamma_eff): RMSE={np.sqrt(np.mean((y-pred_pad)**2)):.4f})")
        # Separate impulse (tau_p < 0.2*tau_I) vs long-pulse (tau_p > 5*tau_I)
        imp = ht[ht["tau_p"] < 0.2 * ht["tau_I"]]
        lng = ht[ht["tau_p"] > 5.0 * ht["tau_I"]]
        if len(imp):
            gi = imp["Gamma_eff"].values
            yi = imp["f_surv"].values
            pi = np.where(gi < 1e-6, 1 - 0.5*gi, np.log1p(gi)/gi)
            print(f"    impulse sub-regime (n={len(imp)}): zero-param log(1+G)/G RMSE={np.sqrt(np.mean((yi-pi)**2)):.4f}")
        if len(lng):
            gl = lng["Gamma_eff"].values
            yl = lng["f_surv"].values
            # Exact steady-state recombination formula: f_ss = (sqrt(1 + 4G) - 1) / (2G) !!
            pl = np.where(gl < 1e-6, 1 - gl, (np.sqrt(1 + 4*gl) - 1) / (2*gl))
            print(f"    long-pulse quasi-steady (n={len(lng)}): zero-param (sqrt(1+4G)-1)/(2G) RMSE={np.sqrt(np.mean((yl-pl)**2)):.4f}")

    # 5. EXP6: LHS UQ
    d6 = load("exp6_lhs_uq.csv")
    if d6 is not None:
        print(f"\n[EXP6 LHS UQ] rows={len(d6)}, max cons_I={d6['cons_I'].max():.2e}, cons_V={d6['cons_V'].max():.2e}, cons_He={d6['cons_He'].max():.2e}")
        ps = load("lhs_params.csv")
        for T in [373, 573, 773]:
            ratios_I, ratios_HV, ratios_sw, ebs = [], [], [], []
            for i in range(40):
                rc = d6[d6["tag"] == f"uq_{i}_T{T}_cont"]
                rp = d6[d6["tag"] == f"uq_{i}_T{T}_f1.0"]
                if len(rc) and len(rp):
                    c, p = rc.iloc[0], rp.iloc[0]
                    ratios_I.append(safe_ratio(p["N_Icl"], c["N_Icl"]))
                    ratios_HV.append(safe_ratio(p["N_HV"], c["N_HV"]))
                    ratios_sw.append(safe_ratio(p["swelling"], c["swelling"]))
                    if ps is not None:
                        ebs.append(ps.loc[ps["sample"] == i, "Eb_He1V1"].values[0])
            def qstr(arr):
                a = np.array([x for x in arr if np.isfinite(x) and x > 0])
                if not len(a): return "N/A"
                p5, p50, p95 = np.percentile(a, [5, 50, 95])
                frac_gt1 = np.mean(a > 1.0)
                return f"n={len(a)} med={p50:.3e} [5%={p5:.3e}, 95%={p95:.3e}] P(p>c)={frac_gt1:.2f}"
            print(f"  T={T}K:")
            print(f"    N_Icl p/c : {qstr(ratios_I)}")
            print(f"    N_HV  p/c : {qstr(ratios_HV)}")
            print(f"    swell p/c : {qstr(ratios_sw)}")
            if len(ebs) >= 5:
                rHV = np.array(ratios_HV); ebA = np.array(ebs)
                m = np.isfinite(rHV) & (rHV > 0)
                if np.sum(m) >= 5:
                    from scipy.stats import spearmanr
                    rho_s, pval = spearmanr(ebA[m], np.log10(rHV[m]))
                    print(f"    Spearman(Eb_He1V1, log10(HV_p/c)) = {rho_s:.3f} (p={pval:.2e})")


if __name__ == "__main__":
    main()
