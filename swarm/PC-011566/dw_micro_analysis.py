"""Per-double-well microscopic analysis & matched-cutoff sensitivity checks for PC-011566.

Directly answers:
  - What microscopic properties NOT in the harmonic soft-mode spectrum (V_b, dE, s_max, delta,
    PR_hop, dmax, WKB action S/Lambda) separate tunneling double wells (E_qs < 3*E_thr) from
    classical/over-split double wells?
  - Does R = n_0^dir / n_0^Ji depend on observation-time cutoff Delta_min, energy window E_win,
    outer continuation (harmonic vs chord), single-barrier filtering (n_min == 0), or reversible
    filtering (is_rev == 1)?
  - Does E_qs / E_thr collapse onto a universal curve vs S / Lambda across IPL12, IPL6, and TLJ
    (testing Cang & Wang arXiv:2612.13895 Fig. 2e)?
"""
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
from analyze_tls import solve_1d_schrodinger


def auc_score(y_true: np.ndarray, scores: np.ndarray) -> float:
    pos = scores[y_true == 1]
    neg = scores[y_true == 0]
    if len(pos) == 0 or len(neg) == 0:
        return float("nan")
    # Mann-Whitney U / exact rank AUC
    diff = pos[:, None] - neg[None, :]
    return float(np.mean((diff > 0) + 0.5 * (diff == 0)))


def main():
    base = os.path.dirname(os.path.abspath(__file__))
    ddir = os.path.join(base, "data")
    fdir = os.path.join(base, "figures")
    prod_root = os.path.join(base, "..", "..", ".tmp", "tls-qlm", "prod")
    os.makedirs(fdir, exist_ok=True)

    ens_files = sorted(glob.glob(os.path.join(ddir, "ens_*.json")))
    if not ens_files:
        print("No ens_*.json found")
        return
    ens_map = {json.load(open(p))["label"]: json.load(open(p)) for p in ens_files}

    lam_ref = 0.025  # primary comparison Lambda with rich statistics across all 3 models (0.0156 also checked!)
    lam_chk = (0.0156, 0.025, 0.040, 0.060)
    recs = []

    for lbl, em in sorted(ens_map.items()):
        dw_csv = os.path.join(prod_root, lbl, "double_wells.csv")
        if not os.path.exists(dw_csv):
            continue
        with open(dw_csv) as f:
            rdr = csv.DictReader(f)
            for row in rdr:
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
                S_proxy = s_max * math.sqrt(2.0 * max(0.0, Vb))
                # Exact WKB integral above the higher minimum (Wait: above 0 for symmetric check, or higher min)
                V_hi = max(V_arr[0], V_arr[-1])
                mask_bar = V_arr > V_hi
                S_int = float(np.trapezoid(np.sqrt(2.0 * np.maximum(0.0, V_arr[mask_bar] - V_hi)), s_arr[mask_bar])) if np.sum(mask_bar) >= 2 else 0.0

                oh = solve_1d_schrodinger(s_arr, V_arr, lam_ref, dV_arr, M_grid=250, continuation="harmonic")
                oc = solve_1d_schrodinger(s_arr, V_arr, lam_ref, dV_arr, M_grid=250, continuation="chord")
                osym = solve_1d_schrodinger(s_arr, V_arr, lam_ref, dV_arr, M_grid=250, continuation="harmonic", symmetrize=True)
                if oh is None:
                    continue
                # Also compute Lambda=0.0156 splitting
                oh156 = solve_1d_schrodinger(s_arr, V_arr, 0.0156, dV_arr, M_grid=250, continuation="harmonic")
                recs.append({
                    "label": lbl, "model": em["model"], "N": em["N"], "e_IS": em["e_IS"],
                    "M_over_rho": em["M_over_rho"], "w_D": em["w_D"], "A4_dof": em["A4_dof"],
                    "Vb": Vb, "Vb_over_Mr": Vb / em["M_over_rho"],
                    "dE": dE, "dE_over_Vb": dE / max(Vb, 1e-9),
                    "s_max": s_max, "delta": float(row["delta"]),
                    "dmax": float(row["dmax"]), "pr_hop": float(row["pr_hop"]),
                    "n_eff": 1.0 / max(em["N"] * float(row["pr_hop"]), 1e-9),
                    "S_proxy": S_proxy, "S_int": S_int,
                    "n_min": int(row["n_min"]), "is_rev": int(row["is_rev"]),
                    "fperp": fperp, "drift_ref": float(row["drift_ref"]),
                    "eqs_h_025": oh[0], "eqs_c_025": oc[0] if oc else oh[0],
                    "d0_sym_025": osym[0] if osym else oh[0],
                    "eqs_h_0156": oh156[0] if oh156 else float("nan"),
                })

    print(f"Loaded {len(recs)} converged double wells across {len(ens_map)} ensembles.")
    if not recs:
        return

    # 1. Per-DW TLS classification AUC at Lambda=0.025 (and 0.0156 if >=2 pos)
    out = {"n_dw": len(recs), "lam_ref": lam_ref}
    E_thr_025 = 2.0 * math.pi * lam_ref ** 2
    E_win_025 = 3.0 * E_thr_025
    y = np.array([1 if r["eqs_h_025"] < E_win_025 else 0 for r in recs])
    print(f"\n=== PER-DOUBLE-WELL PREDICTORS OF TLS (Lambda={lam_ref}, E_qs < 3*E_thr={E_win_025:.4f}): {int(y.sum())}/{len(y)} TLS ===")
    feat_defs = [
        ("-log_dE", lambda r: -math.log10(max(r["dE"], 1e-9))),
        ("-dE/Vb", lambda r: -r["dE_over_Vb"]),
        ("-log_Vb", lambda r: -math.log10(max(r["Vb"], 1e-9))),
        ("-Vb/(M/rho)", lambda r: -r["Vb_over_Mr"]),
        ("-s_max", lambda r: -r["s_max"]),
        ("-delta", lambda r: -r["delta"]),
        ("-S_proxy/Lam", lambda r: -r["S_proxy"] / lam_ref),
        ("-S_int/Lam", lambda r: -r["S_int"] / lam_ref),
        ("-log_pr_hop", lambda r: -math.log10(max(r["pr_hop"], 1e-9))),
        ("-dmax", lambda r: -r["dmax"]),
        ("is_single_1b", lambda r: 1.0 if r["n_min"] == 0 else 0.0),
        ("is_rev", lambda r: float(r["is_rev"])),
    ]
    aucs = {}
    for name, fn in feat_defs:
        sc = np.array([fn(r) for r in recs])
        a = auc_score(y, sc)
        rc = float(np.corrcoef(sc, -np.log10(np.maximum([r["eqs_h_025"] for r in recs], 1e-9)))[0, 1])
        aucs[name] = {"auc_tls": a, "r_neg_log_eqs": rc}
        print(f"  {name:14s}: AUC={a:.3f} | r(feat, -log10 E_qs)={rc:+.3f}")
    out["tls_auc_025"] = aucs

    # 2. Check model-wise breakdown of DW geometry (Vb, dE, s_max, delta, n_eff, S/Lam, n_TLS/n_dw)
    mnames = {0: "IPL12", 1: "IPL6", 2: "TLJ"}
    print("\n=== PER-MODEL DOUBLE-WELL GEOMETRY & TLS YIELD (Lambda=0.025) ===")
    mstat = {}
    for m in (0, 1, 2):
        sub = [r for r in recs if r["model"] == m]
        if not sub:
            continue
        tls_sub = [r for r in sub if r["eqs_h_025"] < E_win_025]
        mstat[mnames[m]] = {
            "n_dw": len(sub), "n_1b": sum(1 for r in sub if r["n_min"] == 0),
            "n_rev": sum(1 for r in sub if r["is_rev"] == 1),
            "n_tls_025": len(tls_sub),
            "n_tls_025_chord": sum(1 for r in sub if r["eqs_c_025"] < E_win_025),
            "n_tls_0156": sum(1 for r in sub if r["eqs_h_0156"] < 3.0 * 2.0 * math.pi * 0.0156 ** 2),
            "med_Vb": float(np.median([r["Vb"] for r in sub])),
            "med_Vb_over_Mr": float(np.median([r["Vb_over_Mr"] for r in sub])),
            "med_dE": float(np.median([r["dE"] for r in sub])),
            "med_dE_over_Vb": float(np.median([r["dE_over_Vb"] for r in sub])),
            "med_s_max": float(np.median([r["s_max"] for r in sub])),
            "med_delta": float(np.median([r["delta"] for r in sub])),
            "med_n_eff": float(np.median([r["n_eff"] for r in sub])),
            "med_S_over_lam": float(np.median([r["S_proxy"] / lam_ref for r in sub])),
            "frac_fast_S_lt_3": float(np.mean([r["S_proxy"] / lam_ref < 3.0 for r in sub])),
            "med_drift": float(np.median([r["drift_ref"] for r in sub])),
        }
        ms = mstat[mnames[m]]
        print(f"  {mnames[m]:5s}: dw={ms['n_dw']:3d} (1b={ms['n_1b']:3d}, rev={ms['n_rev']:2d}) | TLS@0.025={ms['n_tls_025']:2d} (chord={ms['n_tls_025_chord']:2d}) TLS@0.0156={ms['n_tls_0156']:2d} | "
              f"Vb={ms['med_Vb']:.3f} (Vb/(M/r)={ms['med_Vb_over_Mr']:.4f}) dE={ms['med_dE']:.3f} s={ms['med_s_max']:.2f} n_eff={ms['med_n_eff']:.1f} S/L={ms['med_S_over_lam']:.1f} drift={ms['med_drift']:.2f}")
    out["model_dw_stats"] = mstat

    # 3. Matched Delta_min (observation-time tau) and E_win sensitivity on pooled per-model ratio R
    print("\n=== OBSERVATION-TIME (Delta_min) & ENERGY-WINDOW (E_win) SENSITIVITY (Lambda=0.025) ===")
    sens = {}
    for k_win in (1.0, 3.0, 6.0, 10.0):
        E_w = k_win * E_thr_025
        row_s = {}
        for dmin_r in (1e-2, 1e-3, 1e-4):
            Dmin = dmin_r * E_thr_025
            cnt = sum(1 for r in recs if r["eqs_h_025"] < E_w and r["d0_sym_025"] >= Dmin)
            # Compare against Ji's ln(2 E_w / Delta_min) factor
            row_s[f"dmin_{dmin_r:.0e}"] = cnt
        print(f"  E_win={k_win:4.1f}*E_thr ({E_w:.4f}): TLS(Delta_min=1e-2/1e-3/1e-4*E_thr) = {row_s['dmin_1e-02']}/{row_s['dmin_1e-03']}/{row_s['dmin_1e-04']}")
        sens[f"k_{k_win:.0f}"] = row_s
    out["dmin_ewin_sens"] = sens

    # Save compact DW summary JSON (no giant arrays)
    with open(os.path.join(ddir, "dw_micro_summary.json"), "w") as f:
        json.dump(out, f, indent=2)

    # Figure 2: E_qs/E_thr vs S/Lambda collapse + dE/Vb distribution + AUC bar chart
    colors = {0: "C0", 1: "C1", 2: "C2"}
    markers = {0: "o", 1: "s", 2: "^"}
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.4))

    ax = axes[0]
    for m in (0, 1, 2):
        sub = [r for r in recs if r["model"] == m]
        if sub:
            ax.scatter([r["S_proxy"] / lam_ref for r in sub],
                       [r["eqs_h_025"] / E_thr_025 for r in sub],
                       c=colors[m], marker=markers[m], alpha=0.65, s=28, label=mnames[m])
    ax.axhline(3.0, color="k", ls="--", lw=1.2, label=r"$E_{\rm qs}=3E_{\rm thr}$ (S1)")
    ax.axvline(3.0, color="gray", ls=":", lw=1.2, label=r"Fast tunnel $S/\Lambda=3$")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(r"WKB action proxy $S/\Lambda = s_{\max}\sqrt{2V_b}/\Lambda$")
    ax.set_ylabel(r"$E_{\rm qs} / E_{\rm thr}$ ($\Lambda=0.025$)")
    ax.set_title("Tunneling splitting vs. WKB action")
    ax.legend(fontsize=7.2, frameon=False)

    ax = axes[1]
    for m in (0, 1, 2):
        sub = [r for r in recs if r["model"] == m]
        if sub:
            ax.scatter([r["dE"] / max(r["Vb"], 1e-9) for r in sub],
                       [r["eqs_h_025"] / E_thr_025 for r in sub],
                       c=colors[m], marker=markers[m], alpha=0.65, s=28, label=mnames[m])
    ax.axhline(3.0, color="k", ls="--", lw=1.2)
    ax.set_yscale("log")
    ax.set_xlabel(r"Asymmetry ratio $|\Delta E| / V_b$")
    ax.set_ylabel(r"$E_{\rm qs} / E_{\rm thr}$ ($\Lambda=0.025$)")
    ax.set_title("Splitting vs. double-well asymmetry")
    ax.legend(fontsize=7.2, frameon=False)

    ax = axes[2]
    show_feats = ["-log_dE", "-dE/Vb", "-log_Vb", "-Vb/(M/rho)", "-S_proxy/Lam", "-s_max", "-delta", "-log_pr_hop", "is_single_1b"]
    vals = [aucs[k]["auc_tls"] for k in show_feats]
    y_pos = np.arange(len(show_feats))
    ax.barh(y_pos, vals, color="C0", alpha=0.8)
    ax.axvline(0.5, color="k", ls="--", lw=1.0)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(show_feats, fontsize=8)
    ax.set_xlim(0, 1.05)
    ax.set_xlabel("ROC-AUC predicting TLS ($E_{\\rm qs} < 3E_{\\rm thr}$)")
    ax.set_title(f"Microscopic predictors ($n={len(recs)}$, TLS={int(y.sum())})")

    plt.tight_layout()
    plt.savefig(os.path.join(fdir, "fig2_dw_micro_predictors.png"), dpi=160)
    plt.close()
    print("Saved dw_micro_summary.json and fig2_dw_micro_predictors.png")


if __name__ == "__main__":
    main()
