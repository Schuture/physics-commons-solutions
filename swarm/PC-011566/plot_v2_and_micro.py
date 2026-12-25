"""Generate final PC-011566 v2 summary JSON, per-DW bistable predictor analysis, and figures."""
from __future__ import annotations

import csv
import glob
import json
import math
import os
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analyze_tls_v2 as av2


def auc_score(y_true: np.ndarray, scores: np.ndarray) -> float:
    pos = scores[y_true == 1]
    neg = scores[y_true == 0]
    if len(pos) == 0 or len(neg) == 0:
        return float("nan")
    diff = pos[:, None] - neg[None, :]
    return float(np.mean((diff > 0) + 0.5 * (diff == 0)))


def main():
    base = os.path.dirname(os.path.abspath(__file__))
    ddir = os.path.join(base, "data")
    fdir = os.path.join(base, "figures")
    prod_root = os.path.join(base, "..", "..", ".tmp", "tls-qlm", "prod")
    os.makedirs(fdir, exist_ok=True)

    ens_files = sorted(glob.glob(os.path.join(ddir, "ens_v2_*.json")))
    rows = [json.load(open(p)) for p in ens_files]
    rows.sort(key=lambda r: (r["model"], -r["e_IS"]))
    mnames = {0: "IPL12", 1: "IPL6", 2: "TLJ"}

    # Collect all converged DWs and evaluate bistable TLS at Lambda=0.060 (richest statistics) and 0.025
    lam_micro = 0.060
    E_thr = 2.0 * math.pi * lam_micro ** 2
    E_win_k3 = 3.0 * E_thr
    E_win_k10 = 10.0 * E_thr
    recs = []
    for r in rows:
        dw_csv = os.path.join(prod_root, r["label"], "double_wells.csv")
        with open(dw_csv) as f:
            for row in csv.DictReader(f):
                ok = int(row["ok"]) == 1
                fperp = float(row["fperp_max"])
                Vb = float(row["Vb"])
                if not ok or fperp >= 0.05 or Vb >= 50.0:
                    continue
                neb_img = len([k for k in row.keys() if k.startswith("s") and k[1:].isdigit()])
                s_arr = np.array([float(row[f"s{k}"]) for k in range(neb_img)])
                V_arr = np.array([float(row[f"V{k}"]) for k in range(neb_img)])
                dV_arr = np.array([float(row[f"dV{k}"]) for k in range(neb_img)]) if "dV0" in row else None
                dE = float(row["dE"])
                s_max = float(row["s_max"])
                oh = av2.solve_1d_bistable(s_arr, V_arr, lam_micro, dV_arr, 250, "harmonic")
                oc = av2.solve_1d_bistable(s_arr, V_arr, lam_micro, dV_arr, 250, "chord")
                if oh is None:
                    continue
                S_p = s_max * math.sqrt(2.0 * max(0.0, Vb))
                recs.append({
                    "label": r["label"], "model": r["model"], "N": r["N"], "M_over_rho": r["M_over_rho"],
                    "Vb": Vb, "Vb_over_Mr": Vb / r["M_over_rho"], "dE": dE, "dE_over_Vb": dE / max(Vb, 1e-9),
                    "s_max": s_max, "delta": float(row["delta"]), "pr_hop": float(row["pr_hop"]),
                    "dmax": float(row["dmax"]), "S_over_lam": S_p / lam_micro,
                    "n_min": int(row["n_min"]), "is_rev": int(row["is_rev"]),
                    "eqs_h": oh[0], "pbi_h": oh[3], "eqs_c": oc[0] if oc else oh[0], "pbi_c": oc[3] if oc else oh[3],
                    "is_raw": 1 if oh[0] < E_win_k3 else 0,
                    "is_bi_k3": 1 if (oh[0] < E_win_k3 and oh[3] > 0.05 and dE <= E_win_k3) else 0,
                    "is_bi_k10": 1 if (oh[0] < E_win_k10 and oh[3] > 0.05 and dE <= E_win_k10) else 0,
                })

    y_k3 = np.array([d["is_bi_k3"] for d in recs])
    y_k10 = np.array([d["is_bi_k10"] for d in recs])
    y_raw = np.array([d["is_raw"] for d in recs])
    print(f"=== PER-DW MICROSCOPIC PREDICTORS (n={len(recs)} converged DWs, Lam={lam_micro}) ===")
    print(f"  raw={int(y_raw.sum())}, bistable(3*Ethr)={int(y_k3.sum())}, bistable(10*Ethr)={int(y_k10.sum())}")
    aucs = {}
    feats = [
        ("-log_dE", lambda d: -math.log10(max(d["dE"], 1e-9))),
        ("-dE/Vb", lambda d: -d["dE_over_Vb"]),
        ("-log_Vb", lambda d: -math.log10(max(d["Vb"], 1e-9))),
        ("-Vb/(M/rho)", lambda d: -d["Vb_over_Mr"]),
        ("-S/Lam", lambda d: -d["S_over_lam"]),
        ("-s_max", lambda d: -d["s_max"]),
        ("-delta", lambda d: -d["delta"]),
        ("-log_pr_hop", lambda d: -math.log10(max(d["pr_hop"], 1e-9))),
        ("-dmax", lambda d: -d["dmax"]),
        ("is_1b", lambda d: 1.0 if d["n_min"] == 0 else 0.0),
        ("is_rev", lambda d: float(d["is_rev"])),
    ]
    for name, fn in feats:
        sc = np.array([fn(d) for d in recs])
        a3 = auc_score(y_k3, sc)
        a10 = auc_score(y_k10, sc)
        ar = auc_score(y_raw, sc)
        aucs[name] = {"auc_bi_k3": a3, "auc_bi_k10": a10, "auc_raw_k3": ar}
        print(f"  {name:14s}: AUC_bi(k3)={a3:.3f} | AUC_bi(k10)={a10:.3f} | AUC_raw(k3)={ar:.3f}")

    # Residual check across ensembles with non-zero k10 bistable hits at Lam=0.060
    print("\n=== ENSEMBLE RATIO SUMMARY (Lam=0.060, cubic-mode Ji, ZERO free params) ===")
    pts = []
    for r in rows:
        l = r["lambda_sweep"]["0.0600"]
        pts.append((r, l))
        print(f"  {r['label']:14s} ({mnames[r['model']]:5s}, M/r={r['M_over_rho']:5.1f}): "
              f"A4_1wD5={r['A4_dof_wD5']:4.1f} f_h={r['f_h_kde']:.3f}->f_c={r['f_c_kde']:.3f} w0c/wD={l['w0_c_over_wD']:.3f} | "
              f"bi3={l['bi_h']}/{l['bi_c']} (raw={l['raw_h']}/{l['raw_c']}) bi10={l['bi_k10']} | "
              f"R3={l['R_bi_vs_cub_kde']:.2f} R10={l['R_bi_k10_vs_cub_kde']:.2f}")

    # Summary JSON
    summary = {
        "lam_micro": lam_micro, "n_dw_ok": len(recs),
        "n_raw_k3": int(y_raw.sum()), "n_bi_k3": int(y_k3.sum()), "n_bi_k10": int(y_k10.sum()),
        "aucs": aucs,
        "model_dw_medians": {
            mnames[m]: {
                "n_dw": sum(1 for d in recs if d["model"] == m),
                "med_Vb": float(np.median([d["Vb"] for d in recs if d["model"] == m])),
                "med_Vb_over_Mr": float(np.median([d["Vb_over_Mr"] for d in recs if d["model"] == m])),
                "med_dE": float(np.median([d["dE"] for d in recs if d["model"] == m])),
                "med_s_max": float(np.median([d["s_max"] for d in recs if d["model"] == m])),
                "med_n_eff": float(np.median([1.0 / (d["N"] * d["pr_hop"]) for d in recs if d["model"] == m])),
            } for m in (0, 1, 2)
        },
    }
    with open(os.path.join(ddir, "summary_v2.json"), "w") as f:
        json.dump(summary, f, indent=2)

    # --- Figure 1: Parity plot (cubic Ji vs harmonic Ji vs bistable direct), Lambda sweep, f_h vs f_c ---
    colors = {0: "C0", 1: "C1", 2: "C2"}
    markers = {0: "o", 1: "s", 2: "^"}
    fig, axes = plt.subplots(1, 3, figsize=(15.4, 4.4))

    ax = axes[0]
    for r, l in pts:
        m = r["model"]
        if l["bi_k10"] > 0 and l["n0_ji_cub_kde"] > 0:
            ax.scatter(l["n0_ji_cub_kde"], l["n0_bi_k10"], c=colors[m], marker=markers[m], s=85, label=f"{mnames[m]} (k=10)")
            ax.annotate(r["label"].replace("Tp", ""), (l["n0_ji_cub_kde"], l["n0_bi_k10"]), fontsize=6.5, xytext=(4, 3), textcoords="offset points")
        if l["bi_h"] > 0 and l["n0_ji_cub_kde"] > 0:
            ax.scatter(l["n0_ji_cub_kde"], l["n0_bi_h"], facecolors="none", edgecolors=colors[m], marker=markers[m], s=95, lw=1.6, label=f"{mnames[m]} (k=3)")
    lo, hi = 4e-4, 6e-2
    ax.plot([lo, hi], [lo, hi], "k--", lw=1.3, label=r"$n_0^{\rm dir}=n_0^{\rm Ji}$")
    ax.fill_between([lo, hi], [lo * 0.25, hi * 0.25], [lo * 4.0, hi * 4.0], color="gray", alpha=0.12)
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
    ax.set_xlabel(r"Cubic-mode Ji $n_0^{\rm Ji}$ (zero free params)")
    ax.set_ylabel(r"Bistable 1D Schrödinger $n_0^{\rm dir}$")
    ax.set_title(r"Parameter-free test ($\Lambda=0.060$)")
    hnd, lbl = ax.get_legend_handles_labels(); uniq = dict(zip(lbl, hnd))
    ax.legend(uniq.values(), uniq.keys(), fontsize=6.7, frameon=False, loc="lower right")

    ax = axes[1]
    for r in rows:
        lams = sorted(float(k) for k in r["lambda_sweep"].keys())
        Rs = [r["lambda_sweep"][f"{lm:.4f}"]["R_bi_k10_vs_cub_kde"] for lm in lams]
        ok = [v > 0 and np.isfinite(v) for v in Rs]
        if any(ok):
            ax.plot([lams[i] for i in range(len(lams)) if ok[i]],
                    [Rs[i] for i in range(len(lams)) if ok[i]],
                    marker=markers[r["model"]], color=colors[r["model"]], lw=1.5, ms=6, label=r["label"])
    ax.axhline(1.0, color="k", ls="--", lw=1.2)
    ax.set_yscale("log")
    ax.set_xlabel(r"Quantum parameter $\Lambda$")
    ax.set_ylabel(r"$R_{k=10} = n_0^{\rm dir}(10E_{\rm thr}) / n_0^{\rm Ji}$")
    ax.set_title(r"$\Lambda$-sweep across IPL12, IPL6, TLJ")
    ax.legend(fontsize=6.5, frameon=False)

    ax = axes[2]
    x = np.arange(len(rows))
    ax.bar(x - 0.18, [r["x_h_med"] for r in rows], width=0.36, color="C7", label="Harmonic QLM")
    ax.bar(x + 0.18, [r["x_c_med"] for r in rows], width=0.36, color="C0", label="Cubic mode $z_f$")
    ax.axhline(math.sqrt(3.0), color="C2", ls="--", lw=1.3, label=r"Symmetric $\sqrt{3}$")
    ax.axhline(math.sqrt(8.0 / 3.0), color="C3", ls=":", lw=1.3, label=r"Spinodal $\sqrt{8/3}$")
    ax.set_xticks(x)
    ax.set_xticklabels([r["label"].replace("Tp", "\n") for r in rows], fontsize=7.0)
    ax.set_ylabel(r"Median $|\kappa|/(\sqrt{\chi}\,\omega)$")
    ax.set_title("Harmonic vs. cubic-mode anharmonicity")
    ax.legend(fontsize=7.2, frameon=False)

    plt.tight_layout()
    plt.savefig(os.path.join(fdir, "fig1_ji_relation_test.png"), dpi=160)
    plt.close()

    # --- Figure 2: Bistability artifact + E_qs vs (S/Lam, dE/Vb) + AUC bar chart ---
    fig, axes = plt.subplots(1, 3, figsize=(15.4, 4.4))

    ax = axes[0]
    for m in (0, 1, 2):
        sub = [d for d in recs if d["model"] == m]
        bi = [d for d in sub if d["is_bi_k3"] == 1]
        nw = [d for d in sub if d["is_raw"] == 1 and d["is_bi_k3"] == 0]
        ot = [d for d in sub if d["is_raw"] == 0]
        ax.scatter([d["dE"] for d in ot], [d["eqs_h"] / E_thr for d in ot], c=colors[m], marker=markers[m], alpha=0.25, s=22)
        if nw:
            ax.scatter([d["dE"] for d in nw], [d["eqs_h"] / E_thr for d in nw], color="C3", marker="x", s=40, lw=1.2, label="Fake single-well")
        if bi:
            ax.scatter([d["dE"] for d in bi], [d["eqs_h"] / E_thr for d in bi], c=colors[m], marker=markers[m], s=65, edgecolors="k", lw=0.7, label=f"{mnames[m]} bistable")
    ax.axhline(3.0, color="k", ls="--", lw=1.2, label=r"$E_{\rm qs}=3E_{\rm thr}$")
    ax.axvline(E_win_k3, color="C3", ls=":", lw=1.2, label=r"$\Delta E=3E_{\rm thr}$")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel(r"Classical asymmetry $|\Delta E|$")
    ax.set_ylabel(r"$E_{\rm qs} / E_{\rm thr}$ ($\Lambda=0.060$)")
    ax.set_title("Single-well artifact vs. bistable TLS")
    hnd, lbl = ax.get_legend_handles_labels(); uniq = dict(zip(lbl, hnd))
    ax.legend(uniq.values(), uniq.keys(), fontsize=6.8, frameon=False, loc="lower right")

    ax = axes[1]
    for m in (0, 1, 2):
        sub = [d for d in recs if d["model"] == m]
        ax.scatter([d["S_over_lam"] for d in sub], [d["eqs_h"] / E_thr for d in sub],
                   c=colors[m], marker=markers[m], alpha=0.65, s=26, label=mnames[m])
    ax.axhline(3.0, color="k", ls="--", lw=1.2)
    ax.axvline(3.0, color="gray", ls=":", lw=1.2, label=r"$S/\Lambda=3$")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel(r"WKB action proxy $S/\Lambda = s_{\max}\sqrt{2V_b}/\Lambda$")
    ax.set_ylabel(r"$E_{\rm qs} / E_{\rm thr}$ ($\Lambda=0.060$)")
    ax.set_title("Splitting vs. WKB action across 3 models")
    ax.legend(fontsize=7.2, frameon=False)

    ax = axes[2]
    show = ["-log_dE", "-dE/Vb", "-log_Vb", "-Vb/(M/rho)", "-S/Lam", "-s_max", "-delta", "-log_pr_hop", "is_1b"]
    yy = np.arange(len(show))
    ax.barh(yy + 0.18, [aucs[k]["auc_bi_k3"] for k in show], height=0.35, color="C0", label=r"Bistable $3E_{\rm thr}$")
    ax.barh(yy - 0.18, [aucs[k]["auc_bi_k10"] for k in show], height=0.35, color="C2", label=r"Bistable $10E_{\rm thr}$")
    ax.axvline(0.5, color="k", ls="--", lw=1.0)
    ax.set_yticks(yy); ax.set_yticklabels(show, fontsize=8)
    ax.set_xlim(0, 1.05)
    ax.set_xlabel("ROC-AUC predicting bistable TLS")
    ax.set_title(f"Microscopic predictors ($n={len(recs)}$, TLS$_3$={int(y_k3.sum())}, TLS$_{{10}}$={int(y_k10.sum())})")
    ax.legend(fontsize=7.0, frameon=False)

    plt.tight_layout()
    plt.savefig(os.path.join(fdir, "fig2_dw_micro_predictors.png"), dpi=160)
    plt.close()
    print("Saved summary_v2.json, fig1_ji_relation_test.png, fig2_dw_micro_predictors.png")


if __name__ == "__main__":
    main()
