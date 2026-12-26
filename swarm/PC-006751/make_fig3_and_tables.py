#!/usr/bin/env python3
"""Generate Figure 3 (seasonal-cycle collapse, phase-locking shift, AR(1) attribution,
and piControl block-distribution comparison) and summary_tables.txt from results_summary.json
and submission/PC-006751/data/.
"""
import argparse
import json
import os
import sys
import numpy as np
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analyze_enso_amoc as A


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", required=True)
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args()
    D, O = args.data_dir, args.out_dir
    r = json.load(open(os.path.join(O, "results_summary.json")))

    def load(k):
        return np.load(os.path.join(D, k.replace("/", "__") + ".npz"), allow_pickle=True)

    fig, axes = plt.subplots(2, 2, figsize=(13.5, 9.2))
    months = np.arange(1, 13)
    mcols = {"MM": "#d62728", "LL": "#1f77b4", "ECE": "#2ca02c"}
    mlabs = {"MM": "HadGEM3-GC31-MM (0.25°)", "LL": "HadGEM3-GC31-LL (1°)", "ECE": "EC-Earth3 (1°)"}

    # (a) Delta Niño-3.4 monthly climatology (u03-y51_100 - piCtrl, and MM r50-full - piCtrl)
    ax = axes[0, 0]
    for mc in ["MM", "LL", "ECE"]:
        c = np.array(r["models"][mc]["windows"]["piCtrl"]["seasonal"]["nino34"]["clim_12"])
        u = np.array(r["models"][mc]["windows"]["u03-y51_100"]["seasonal"]["nino34"]["clim_12"])
        ax.plot(months, u - c, color=mcols[mc], lw=2.2, marker="o", ms=4.5, label=f"{mlabs[mc]}: u03 y51–100 − piCtrl")
    c_mm = np.array(r["models"]["MM"]["windows"]["piCtrl"]["seasonal"]["nino34"]["clim_12"])
    r_mm = np.array(r["models"]["MM"]["windows"]["r50-full"]["seasonal"]["nino34"]["clim_12"])
    ax.plot(months, r_mm - c_mm, color=mcols["MM"], lw=2.0, ls="--", marker="s", ms=4.0, label="HadGEM3-GC31-MM: u03-r50 (sust.) − piCtrl")
    ax.axhline(0, color="k", lw=0.8, ls=":")
    ax.set_xticks(months)
    ax.set_xticklabels(["J", "F", "M", "A", "M", "J", "J", "A", "S", "O", "N", "D"])
    ax.set_ylabel("ΔSST (°C)")
    ax.set_title("(a) Niño-3.4 seasonal-cycle change (boreal spring cooling)")
    ax.legend(fontsize=8, loc="lower right")
    ax.grid(alpha=0.25)

    # (b) Normalized Niño-3 monthly std(m) / mean(std) phase locking
    ax = axes[0, 1]
    for mc, sv in [("MM", "ts"), ("LL", "tos"), ("ECE", "tos")]:
        sc = np.array(r["models"][mc]["windows"]["piCtrl"]["seasonal"]["nino3"]["monthly_std"])
        su = np.array(r["models"][mc]["windows"]["u03-y51_100"]["seasonal"]["nino3"]["monthly_std"])
        ax.plot(months, sc / sc.mean(), color=mcols[mc], lw=1.4, ls=":", alpha=0.85, label=f"{mc} piCtrl")
        ax.plot(months, su / su.mean(), color=mcols[mc], lw=2.2, ls="-", label=f"{mc} u03 y51–100")
    sr = np.array(r["models"]["MM"]["windows"]["r50-full"]["seasonal"]["nino3"]["monthly_std"])
    ax.plot(months, sr / sr.mean(), color=mcols["MM"], lw=1.8, ls="--", label="MM u03-r50 (sust.)")
    ax.set_xticks(months)
    ax.set_xticklabels(["J", "F", "M", "A", "M", "J", "J", "A", "S", "O", "N", "D"])
    ax.set_ylabel("σ(month) / mean(σ)")
    ax.set_title("(b) Niño-3 seasonal phase-locking shift (Dec → Feb–May)")
    ax.legend(fontsize=7.5, ncol=2, loc="lower center")
    ax.grid(alpha=0.25)

    # (c) Exact AR(1) log-ratio decomposition for Niño-3
    ax = axes[1, 0]
    cases = [
        ("MM\nu03 y31–100", "MM", "u03-y31_100"),
        ("MM\nu03-r50 (100y)", "MM", "r50-full"),
        ("LL\nu03 y31–100", "LL", "u03-y31_100"),
        ("LL\nu03-r50 (66y)", "LL", "r50-full"),
        ("ECE\nu03 y31–100", "ECE", "u03-y31_100"),
        ("ECE\nu03-r50 (100y)", "ECE", "r50-full"),
    ]
    xs = np.arange(len(cases))
    d_tot, d_noi, d_per = [], [], []
    for _, mc, wn in cases:
        ac = r["models"][mc]["windows"]["piCtrl"]["ar1"]["nino3"]
        aw = r["models"][mc]["windows"][wn]["ar1"]["nino3"]
        amp_c = 1.0 / np.sqrt(1.0 - ac["r1"] ** 2)
        amp_w = 1.0 / np.sqrt(1.0 - aw["r1"] ** 2)
        d_tot.append(100.0 * np.log(aw["sigma"] / ac["sigma"]))
        d_noi.append(100.0 * np.log(aw["sigma_eps"] / ac["sigma_eps"]))
        d_per.append(100.0 * np.log(amp_w / amp_c))
    w = 0.25
    ax.bar(xs - w, d_noi, width=w, color="#ff7f0e", label="Innovation noise Δln(σ_ε)")
    ax.bar(xs, d_per, width=w, color="#1f77b4", label="Persistence/damping Δln(1/√(1−r₁²))")
    ax.bar(xs + w, d_tot, width=w, color="#222222", label="Total Δln(σ_Niño3)")
    ax.axhline(0, color="k", lw=0.8)
    ax.set_xticks(xs)
    ax.set_xticklabels([c[0] for c in cases], fontsize=8.5)
    ax.set_ylabel("100 × Δln (≈ % change)")
    ax.set_title("(c) Exact AR(1) variance decomposition (Niño-3)")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.25, axis="y")

    # (d) HadGEM3-GC31-MM piCtrl non-overlapping 100y blocks vs u03-r50 & u03-hos
    ax = axes[1, 1]
    ds_mm = load("MM/piCtrl/ts")
    n3_mm = np.asarray(ds_mm["box_nino3"], float)
    a_full, _, _ = A.anomalies(n3_mm, "lin")
    s_full = float(np.nanstd(a_full, ddof=1))
    b_ratios, b_el2 = [], []
    for y0 in range(0, 500, 100):
        al, _, _ = A.anomalies(n3_mm[y0 * 12:(y0 + 100) * 12], "lin")
        b_ratios.append(float(np.nanstd(al, ddof=1) / s_full))
        b_el2.append(len(A.distinct_events(al, 2.0, True, 9)))
    ax.scatter(b_ratios, b_el2, s=90, color="#555555", edgecolor="k", zorder=4, label="MM piCtrl 100y blocks (n=5)")
    for wn, lbl, col, mk in [
        ("u03-y31_100", "MM u03-hos y31–100 (70y, 5.0 Sv)", "#d62728", "^"),
        ("u03-y51_100", "MM u03-hos y51–100 (50y, 4.2 Sv)", "#ff7f0e", "v"),
        ("r50-full", "MM u03-r50 full (100y, 5.9 Sv)", "#1f77b4", "s"),
        ("r50-y51_100", "MM u03-r50 y51–100 (50y, 5.9 Sv)", "#17becf", "D"),
    ]:
        wobj = r["models"]["MM"]["windows"][wn]
        ax.scatter([wobj["indices"]["nino3"]["ratio"]], [wobj["events"]["nino3"]["el_gt_2p0C"]["per_100yr"]],
                   s=120, color=col, marker=mk, edgecolor="k", zorder=5, label=lbl)
    ax.axvline(1.0, color="k", ls="--", lw=0.8)
    ax.axhline(r["models"]["MM"]["windows"]["piCtrl"]["events"]["nino3"]["el_gt_2p0C"]["per_100yr"], color="k", ls=":", lw=0.8)
    ax.set_xlabel("Niño-3 σ_state / σ_piCtrl")
    ax.set_ylabel("Distinct El Niño (> +2.0°C) per 100 yr")
    ax.set_title("(d) MM extreme El Niño rate vs piCtrl 100-yr blocks")
    ax.legend(fontsize=7.5, loc="upper left")
    ax.grid(alpha=0.25)

    plt.tight_layout()
    plt.savefig(os.path.join(O, "fig3_mechanisms_and_phase_locking.png"), dpi=160)
    plt.close(fig)

    # Write clean ASCII summary tables
    lines = ["=== PC-006751 SUMMARY TABLES ===", ""]
    lines.append("1. ENSO amplitude (own 12-mo climatology, linear detrend, 95% MBB L=36 mo, B=4000):")
    lines.append(f"{'Model':4s} {'Window':12s} {'ny':>3s} {'AMOC':>6s} {'N3_r':>6s} {'N3_CI95':>13s} {'p_null':>6s} {'N34_r':>6s} {'N34_CI95':>13s} {'p_null':>6s} {'N34_sc':>6s} {'El>2C/c':>7s} {'pkLon':>5s} {'E/C':>5s}")
    for mc in ["MM", "LL", "ECE"]:
        for wn, w in r["models"][mc]["windows"].items():
            am = w["mean_state"].get("amoc_26p5N", np.nan)
            am_s = f"{am:5.2f}" if np.isfinite(am) else "  n/a"
            n3, n34 = w["indices"]["nino3"], w["indices"]["nino34"]
            sc34 = w["seasonal"]["nino34"]["seas_amp"]
            el2 = w["events"]["nino3"]["el_gt_2p0C"]["per_100yr"]
            lines.append(
                f"{mc:4s} {wn:12s} {w['ny']:3d} {am_s:>6s} "
                f"{n3['ratio']:6.3f} [{n3['ratio_ci95'][0]:.2f},{n3['ratio_ci95'][1]:.2f}] {n3['p_vs_ctrl_null']:6.3f} "
                f"{n34['ratio']:6.3f} [{n34['ratio_ci95'][0]:.2f},{n34['ratio_ci95'][1]:.2f}] {n34['p_vs_ctrl_null']:6.3f} "
                f"{sc34:6.2f} {el2:7.1f} {w['eq_peak_lon']:5.0f} {w['ec_indices']['E_ratio_C']:5.2f}"
            )
    lines.append("")
    lines.append("2. Exact binomial tests for distinct El Nino > +2.0 C (min_sep=9 mo) vs piCtrl:")
    for mc in ["MM", "LL", "ECE"]:
        c = r["models"][mc]["windows"]["piCtrl"]
        kc, nc = c["events"]["nino3"]["el_gt_2p0C"]["count"], c["ny"]
        for wn in ["u03-y31_100", "u03-y51_100", "r50-full", "r50-y51_100", "r50-y34_66"]:
            if wn not in r["models"][mc]["windows"]:
                continue
            w = r["models"][mc]["windows"][wn]
            ks, ns = w["events"]["nino3"]["el_gt_2p0C"]["count"], w["ny"]
            p = stats.binomtest(ks, ks + kc, p=ns / (ns + nc)).pvalue if (ks + kc) > 0 else 1.0
            rr = (ks / ns) / (kc / nc) if kc > 0 else np.inf
            lines.append(f"  {mc:3s} {wn:12s}: {ks}/{ns}y ({ks*100/ns:.1f}/c) vs ctrl {kc}/{nc}y ({kc*100/nc:.1f}/c), RR={rr:.2f}, exact_p={p:.3f}")
    lines.append("")
    lines.append("3. Cross-check Amon/ts vs Omon/tos:")
    for k, v in r["cross_checks"].items():
        for bn in ["nino12", "nino3", "nino34", "nino4"]:
            d = v[bn]
            lines.append(f"  {k} {bn:6s}: n={d['n_mo']} r={d['r']:.5f} bias={d['bias_C']:+.3f}C rmse={d['rmse_C']:.3f}C std_ratio={d['std_ratio']:.4f}")
    lines.append("")
    lines.append("4. AR(1) decomposition (Niño-3):")
    for mc in ["MM", "LL", "ECE"]:
        ac = r["models"][mc]["windows"]["piCtrl"]["ar1"]["nino3"]
        amp_c = 1.0 / np.sqrt(1.0 - ac["r1"] ** 2)
        for wn in ["piCtrl", "u03-y31_100", "u03-y51_100", "r50-full", "r50-y51_100", "r50-y34_66"]:
            if wn not in r["models"][mc]["windows"]:
                continue
            a = r["models"][mc]["windows"][wn]["ar1"]["nino3"]
            amp_w = 1.0 / np.sqrt(1.0 - a["r1"] ** 2)
            lines.append(f"  {mc:3s} {wn:12s}: sig={a['sigma']:.3f} (r={a['sigma']/ac['sigma']:.3f}), r1={a['r1']:.3f} (tau={a['tau_mo']:.1f}m, pers_fac={amp_w/amp_c:.3f}), seps={a['sigma_eps']:.3f} (noi_fac={a['sigma_eps']/ac['sigma_eps']:.3f})")
    with open(os.path.join(O, "summary_tables.txt"), "w") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
