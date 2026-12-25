"""Aggregate PC-011566 ensemble JSONs, test Ji (2021) relation, run residual regression, and plot figures."""
from __future__ import annotations

import csv
import glob
import json
import math
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def main():
    base = os.path.dirname(os.path.abspath(__file__))
    ddir = os.path.join(base, "data")
    fdir = os.path.join(base, "figures")
    os.makedirs(fdir, exist_ok=True)

    files = sorted(glob.glob(os.path.join(ddir, "ens_*.json")))
    if not files:
        print("No ens_*.json files found in", ddir)
        return
    rows = [json.load(open(p)) for p in files]
    rows.sort(key=lambda r: (r["model"], -r["e_IS"]))

    mnames = {0: "IPL12", 1: "IPL6", 2: "TLJ"}
    lam_key = "0.0250" if any(r["lambda_sweep"].get("0.0250", {}).get("tls_harm", 0) >= 2 for r in rows) else "0.0400"
    print(f"=== PC-011566 END-TO-END JI (2021) TEST (Lambda={lam_key}, ZERO FREE PARAMS) ===")
    print(f"{'label':18s} {'mod':5s} {'N':>4s} {'nc':>2s} {'e_IS':>6s} {'wD':>5s} {'A4wD5':>6s} {'chi':>6s} {'f_kde':>5s} {'dw':>4s} {'tlsH/C':>7s} {'n0_dir':>9s} {'n0_ji':>9s} {'R_h':>6s} {'R_c':>6s}")
    table = []
    for r in rows:
        l = r["lambda_sweep"].get(lam_key) or list(r["lambda_sweep"].values())[0]
        print(f"{r['label']:18s} {mnames[r['model']]:5s} {r['N']:4d} {r['n_cfg']:2d} {r['e_IS']:6.3f} {r['w_D']:5.2f} "
              f"{r['A4_dof_wD5']:6.2f} {r['chi_med']:6.1f} {r['f_w0_kde']:5.3f} {r['n_dw_ok']:4d} "
              f"{l['tls_harm']:3d}/{l['tls_chord']:<3d} {l['n0_dir_harm']:9.2e} {l['n0_ji_kde']:9.2e} "
              f"{l['R_harm_kde']:6.2f} {l['R_chord_kde']:6.2f}")
        table.append({
            "label": r["label"], "model": mnames[r["model"]], "N": r["N"], "n_cfg": r["n_cfg"],
            "e_IS": r["e_IS"], "cs": r["cs"], "M_over_rho": r["M_over_rho"], "w_D": r["w_D"],
            "A4_dof": r["A4_dof"], "A4_dof_wD5": r["A4_dof_wD5"], "mle_alpha": r["mle_alpha"],
            "chi_med": r["chi_med"], "f_w0_kde": r["f_w0_kde"], "f_w0_band": r["f_w0_band"],
            "n_dw_ok": r["n_dw_ok"], "n_dw_raw": r["n_dw_raw"],
            "med_Vb": r["med_Vb"], "med_dE": r["med_dE"], "med_delta": r["med_delta"],
            "med_s_max": r["med_s_max"], "med_S": r["med_S"], "med_pr_hop": r["med_pr_hop"],
            "L_ref": l, "lambda_sweep": r["lambda_sweep"],
        })

    # Also print compact Lambda=0.0156 & 0.0400 summary
    for lk in ("0.0156", "0.0400", "0.0600"):
        if lk not in rows[0]["lambda_sweep"]:
            continue
        print(f"\n--- Lambda={lk} check ---")
        for r in rows:
            l = r["lambda_sweep"][lk]
            print(f"  {r['label']:16s}: w0/wD={l['w0_over_wD']:.3f} tls(h/c/1b/dm)={l['tls_harm']:2d}/{l['tls_chord']:2d}/{l['tls_harm_1b']:2d}/{l['tls_dmin_ok']:2d} "
                  f"n0_dir={l['n0_dir_harm']:.2e} n0_ji={l['n0_ji_kde']:.2e} R_h={l['R_harm_kde']:.2f} R_c={l['R_chord_kde']:.2f} R_dm={l['R_dmin_kde']:.2f}")

    # Residual correlations across ensembles with n0_dir > 0 and n0_ji > 0
    valid = [t for t in table if t["L_ref"]["n0_dir_harm"] > 0 and t["L_ref"]["n0_ji_kde"] > 0]
    corr_out = {}
    if len(valid) >= 4:
        logR = np.log10([t["L_ref"]["R_harm_kde"] for t in valid])
        log_dir = np.log10([t["L_ref"]["n0_dir_harm"] for t in valid])
        log_ji = np.log10([t["L_ref"]["n0_ji_kde"] for t in valid])
        print(f"\n=== RESIDUAL CORRELATIONS WITH log10(R = n0_dir / n0_ji) across {len(valid)} ensembles (Lambda={lam_key}) ===")
        print(f"  log10(R) span: {logR.min():+.2f} to {logR.max():+.2f} (spread = {10**(logR.max()-logR.min()):.1f}x)")
        print(f"  Pearson r(log n0_dir, log n0_ji) = {np.corrcoef(log_dir, log_ji)[0,1]:+.3f}")
        for feat_name, fn in [
            ("log_med_Vb", lambda t: math.log10(max(t["med_Vb"], 1e-9))),
            ("log_med_dE", lambda t: math.log10(max(t["med_dE"], 1e-9))),
            ("log_med_delta", lambda t: math.log10(max(t["med_delta"], 1e-9))),
            ("log_med_s_max", lambda t: math.log10(max(t["med_s_max"], 1e-9))),
            ("log_med_S", lambda t: math.log10(max(t["med_S"], 1e-9))),
            ("med_S_over_lam", lambda t: t["L_ref"]["median_S_over_lam"]),
            ("frac_fast_S_lt_3", lambda t: t["L_ref"]["frac_fast_S_lt_3"]),
            ("log_med_pr_hop", lambda t: math.log10(max(t["med_pr_hop"], 1e-9))),
            ("log_chi_med", lambda t: math.log10(max(t["chi_med"], 1e-9))),
            ("log_M_over_rho", lambda t: math.log10(max(t["M_over_rho"], 1e-9))),
        ]:
            xs = np.array([fn(t) for t in valid])
            if np.std(xs) < 1e-12:
                continue
            r_val = float(np.corrcoef(xs, logR)[0, 1])
            A = np.column_stack([xs, np.ones_like(xs)])
            coef, *_ = np.linalg.lstsq(A, logR, rcond=None)
            res_std = float(np.std(logR - A @ coef))
            corr_out[feat_name] = {"r": r_val, "slope": float(coef[0]), "resid_std_dex": res_std}
            print(f"  {feat_name:18s}: r={r_val:+.3f}, slope={coef[0]:+.3f}, resid={res_std:.3f} dex")

    with open(os.path.join(ddir, "summary_table.json"), "w") as f:
        json.dump({"lam_ref": lam_key, "table": table, "residual_corr": corr_out}, f, indent=2)

    colors = {"IPL12": "C0", "IPL6": "C1", "TLJ": "C2"}
    markers = {"IPL12": "o", "IPL6": "s", "TLJ": "^"}
    fig, axes = plt.subplots(1, 3, figsize=(15.2, 4.4))

    ax = axes[0]
    for t in valid:
        m = t["model"]
        ax.scatter(t["L_ref"]["n0_ji_kde"], t["L_ref"]["n0_dir_harm"], c=colors[m], marker=markers[m], s=75, label=m)
        ax.annotate(t["label"].replace("ens_", ""), (t["L_ref"]["n0_ji_kde"], t["L_ref"]["n0_dir_harm"]),
                    fontsize=6.5, xytext=(4, 3), textcoords="offset points")
    if valid:
        vals = [t["L_ref"]["n0_ji_kde"] for t in valid] + [t["L_ref"]["n0_dir_harm"] for t in valid]
        lo, hi = min(vals) * 0.4, max(vals) * 2.5
        ax.plot([lo, hi], [lo, hi], "k--", lw=1.2, label=r"$n_0^{\rm dir} = n_0^{\rm Ji}$")
        ax.fill_between([lo, hi], [lo * 0.3, hi * 0.3], [lo * 3.0, hi * 3.0], color="gray", alpha=0.12)
        ax.set_xlim(lo, hi)
        ax.set_ylim(lo, hi)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(r"Ji prediction $n_0^{\rm Ji}$ (per particle / energy)")
    ax.set_ylabel(r"Direct 1D Schrödinger $n_0^{\rm dir}$")
    ax.set_title(rf"Parameter-free test ($\Lambda={lam_key}$, harmonic)")
    hnd, lbl = ax.get_legend_handles_labels()
    uniq = dict(zip(lbl, hnd))
    ax.legend(uniq.values(), uniq.keys(), fontsize=7.5, frameon=False)

    ax = axes[1]
    for r in rows:
        m = mnames[r["model"]]
        lams = sorted(float(k) for k in r["lambda_sweep"].keys())
        Rs = [r["lambda_sweep"][f"{lm:.4f}"]["R_harm_kde"] for lm in lams]
        ok = [np.isfinite(v) and v > 0 for v in Rs]
        if any(ok):
            ax.plot([lams[i] for i in range(len(lams)) if ok[i]],
                    [Rs[i] for i in range(len(lams)) if ok[i]],
                    marker=markers[m], color=colors[m], lw=1.5, ms=5, label=r["label"])
    ax.axhline(1.0, color="k", ls="--", lw=1.2)
    ax.set_yscale("log")
    ax.set_xlabel(r"Quantum parameter $\Lambda = \hbar/(\sigma\sqrt{m\epsilon})$")
    ax.set_ylabel(r"Ratio $R = n_0^{\rm dir} / n_0^{\rm Ji}$")
    ax.set_title(r"$\Lambda$-dependence of ratio $R$")
    ax.legend(fontsize=6.5, frameon=False)

    ax = axes[2]
    if valid and corr_out:
        best_feat = max(corr_out.items(), key=lambda kv: abs(kv[1]["r"]))[0]
        feat_fns = {
            "log_med_Vb": lambda t: math.log10(max(t["med_Vb"], 1e-9)),
            "log_med_dE": lambda t: math.log10(max(t["med_dE"], 1e-9)),
            "log_med_delta": lambda t: math.log10(max(t["med_delta"], 1e-9)),
            "log_med_s_max": lambda t: math.log10(max(t["med_s_max"], 1e-9)),
            "log_med_S": lambda t: math.log10(max(t["med_S"], 1e-9)),
            "med_S_over_lam": lambda t: t["L_ref"]["median_S_over_lam"],
            "frac_fast_S_lt_3": lambda t: t["L_ref"]["frac_fast_S_lt_3"],
            "log_med_pr_hop": lambda t: math.log10(max(t["med_pr_hop"], 1e-9)),
            "log_chi_med": lambda t: math.log10(max(t["chi_med"], 1e-9)),
            "log_M_over_rho": lambda t: math.log10(max(t["M_over_rho"], 1e-9)),
        }
        for t in valid:
            m = t["model"]
            ax.scatter(feat_fns[best_feat](t), math.log10(t["L_ref"]["R_harm_kde"]),
                       c=colors[m], marker=markers[m], s=75)
            ax.annotate(t["label"].replace("ens_", ""), (feat_fns[best_feat](t), math.log10(t["L_ref"]["R_harm_kde"])),
                        fontsize=6.5, xytext=(4, 3), textcoords="offset points")
        ax.axhline(0.0, color="k", ls="--", lw=1.2)
        ax.set_xlabel(best_feat)
        ax.set_ylabel(r"$\log_{10}(n_0^{\rm dir} / n_0^{\rm Ji})$")
        ax.set_title(f"Strongest residual predictor ($r={corr_out[best_feat]['r']:+.2f}$)")

    plt.tight_layout()
    plt.savefig(os.path.join(fdir, "fig1_ji_relation_test.png"), dpi=160)
    plt.close()
    print("Saved summary_table.json and fig1_ji_relation_test.png")


if __name__ == "__main__":
    main()
