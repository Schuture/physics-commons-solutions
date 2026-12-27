#!/usr/bin/env python3
"""
summarize.py — Verifies exact algebraic identity closures across all JSON outputs in
data/ and data/ensemble/ (both in-window and prospective pre-window decompositions, plus
non-LFS active/quiescent controls), prints independent-run ensemble summaries with
cross-model Welch standard errors, and generates the revised 4-panel Figure 1.
"""
import glob
import json
import math
import os
import numpy as np

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE_DIR, "data")
ENS_DIR = os.path.join(DATA_DIR, "ensemble")
FIG_DIR = os.path.join(BASE_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)


def load_ens(prefix):
    files = sorted(glob.glob(os.path.join(ENS_DIR, f"{prefix}_s*.json")))
    return [json.load(open(f)) for f in files]


def m_se(vals):
    v = [x for x in vals if x is not None and math.isfinite(x) and x > -0.5]
    if not v:
        return (float("nan"), float("nan"), 0)
    arr = np.array(v, dtype=float)
    m = float(np.mean(arr))
    se = float(np.std(arr, ddof=1) / math.sqrt(len(arr))) if len(arr) > 1 else 0.0
    return (m, se, len(arr))


def check_identity_closure():
    max_err_time = 0.0
    max_err_act = 0.0
    max_err_pre = 0.0
    max_err_zone = 0.0
    n_base = 0
    n_ens = 0

    all_files = sorted(glob.glob(os.path.join(DATA_DIR, "*.json"))) + sorted(glob.glob(os.path.join(ENS_DIR, "*.json")))
    for fp in all_files:
        d = json.load(open(fp))
        p = d["pooled_identity"]
        fsum = p["f_P"] + p["f_Dex"] + p["f_Dsp"]
        fsum_act = p["f_P"] + p["f_Dact"] + p["f_Dqui"]
        if fsum > 0:
            max_err_time = max(max_err_time, abs(fsum - 1.0))
        if fsum_act > 0:
            max_err_act = max(max_err_act, abs(fsum_act - 1.0))
        for c in ("top5", "fix", "str"):
            max_err_time = max(max_err_time, abs(p[c]["R_tot"] - p[c]["closure"]))
            max_err_act = max(max_err_act, abs(p[c]["R_tot"] - p[c]["closure_act"]))
            n_base += 1

        if "prewindow_lfs" in d and d["prewindow_lfs"]["n_windows"] > 0:
            pw = d["prewindow_lfs"]
            fsum_pre = pw["f_P_pre"] + pw["f_Tact_pre"] + pw["f_Tqui_pre"]
            if fsum_pre > 0:
                max_err_pre = max(max_err_pre, abs(fsum_pre - 1.0))
            for c in ("top5", "fix", "str"):
                if pw[c]["R_tot"] >= 0:
                    max_err_pre = max(max_err_pre, abs(pw[c]["R_tot"] - pw[c]["closure"]))
                for zk in ("zone_nlfs", "zone_lfs"):
                    z = pw[zk]
                    if z["n_tot"] > 0 and z[c]["R_tot"] >= 0:
                        max_err_zone = max(max_err_zone, abs(z[c]["R_tot"] - z[c]["closure"]))
                n_ens += 1
        if "zone_controls_inwin" in d:
            zc = d["zone_controls_inwin"]
            for zk in ("all_ef0", "nlfs_ef0", "lfs_ef0", "dlfs_ef0"):
                z = zc[zk]
                for c in ("top5", "fix", "str"):
                    if z["n_tot"] > 0 and z[c]["R_tot"] >= 0:
                        max_err_zone = max(max_err_zone, abs(z[c]["R_tot"] - z[c]["closure"]))

    print(
        f"[CHECK] Verified identity closures across {n_base} in-window cases & {n_ens} pre-window cases: "
        f"max |err_time|={max_err_time:.2e}, max |err_act|={max_err_act:.2e}, "
        f"max |err_pre|={max_err_pre:.2e}, max |err_zone|={max_err_zone:.2e}"
    )
    assert max(max_err_time, max_err_act, max_err_pre, max_err_zone) < 2e-5


def make_figures():
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as e:
        print("Matplotlib unavailable, skipping plots:", e)
        return

    # Collect available ensembles
    key_specs = [
        ("High-T\nLJ80 1.50", "lj80_T150"),
        ("WCA\nT=0.36", "wca_T036"),
        ("LJ80\nT=0.52", "lj80_T052"),
        ("LJ21\nT=0.62", "lj21_T062"),
        ("WCA\nT=0.31", "wca_T031_tau100"),
        ("LJ80\nT=0.455", "lj80_T0455_tau100"),
    ]
    avail = [(lbl, pfx, load_ens(pfx)) for lbl, pfx in key_specs]
    avail = [(lbl, pfx, ds) for lbl, pfx, ds in avail if ds]
    if not avail:
        print("No ensemble files yet, skipping figure.")
        return

    fig, axes = plt.subplots(2, 2, figsize=(12.6, 8.8))

    # --- Panel (a): Same-window vs Strictly Prior (gapp) Avalanche-CRR Jaccard vs Nulls ---
    ax = axes[0, 0]
    x = np.arange(len(avail))
    w = 0.19
    same_j = [m_se([d["av_jaccard_top5"][0] for d in ds]) for _, _, ds in avail]
    same_m = [m_se([d["av_mob_null_jacc_top5"][0] for d in ds]) for _, _, ds in avail]
    same_mc = [m_se([d["av_mob_cl_null_jacc_top5"][0] for d in ds]) for _, _, ds in avail]
    prior_j = [m_se([d["prior_ex_to_crr"]["gapp"]["top5"]["av_jacc"][0] for d in ds]) for _, _, ds in avail]
    prior_m = [m_se([d["prior_ex_to_crr"]["gapp"]["top5"]["av_mob_jacc"][0] for d in ds]) for _, _, ds in avail]
    prior_r = [m_se([d["prior_ex_to_crr"]["gapp"]["top5"]["av_rand_jacc"][0] for d in ds]) for _, _, ds in avail]

    ax.bar(x - 1.5 * w, [v[0] for v in same_j], yerr=[v[1] for v in same_j], width=w, color="tab:blue", capsize=2.5, label="Same-win Av–CRR")
    ax.bar(x - 0.5 * w, [v[0] for v in same_m], yerr=[v[1] for v in same_m], width=w, color="lightskyblue", capsize=2.5, label="Same-win mob-null")
    ax.bar(x + 0.5 * w, [v[0] for v in same_mc], yerr=[v[1] for v in same_mc], width=w, color="steelblue", hatch="//", alpha=0.7, capsize=2.5, label="Same-win clustered mob-null")
    ax.bar(x + 1.5 * w, [v[0] for v in prior_j], yerr=[v[1] for v in prior_j], width=w, color="tab:red", capsize=2.5, label="Prior (gapped) Av–CRR")
    ax.errorbar(x + 1.5 * w, [v[0] for v in prior_m], yerr=[v[1] for v in prior_m], fmt="ko", ms=4.5, lw=0, elinewidth=1.2, label="Prior mob-null")
    ax.plot(x + 1.5 * w, [v[0] for v in prior_r], "k^", ms=4.5, mfc="white", label="Random null")
    ax.set_xticks(x)
    ax.set_xticklabels([lbl for lbl, _, _ in avail], fontsize=8.5)
    ax.set_ylabel("Jaccard overlap $J(\\mathrm{Av}, \\mathrm{CRR})$")
    ax.set_title("(a) Same-window vs strictly prior EX–CRR overlap & nulls")
    ax.set_ylim(0, 0.52)
    ax.legend(fontsize=7.3, ncol=2, frameon=False, loc="upper left")

    # --- Panel (b): In-window vs Strictly Pre-window Motif Persistence Sweep ---
    ax = axes[0, 1]
    occ_x = [0, 20, 40, 60, 80, 100]
    curves = [
        ("WCA T=0.36", "wca_T036", "tab:blue", "o"),
        ("LJ80 T=0.52", "lj80_T052", "tab:green", "s"),
        ("LJ21 T=0.62", "lj21_T062", "tab:orange", "^"),
        ("WCA T=0.31", "wca_T031_tau100", "navy", "v"),
        ("LJ80 T=0.455", "lj80_T0455_tau100", "darkgreen", "D"),
    ]
    for lbl, pfx, col, mk in curves:
        ds = load_ens(pfx)
        if not ds:
            continue
        pre_y = [m_se([d["prewindow_lfs"]["top5"]["R_occ_pre"][oi] for d in ds]) for oi in range(6)]
        in_y = [m_se([d[f"R_crr_top5_occ_{o}"][0] for d in ds]) for o in occ_x]
        ax.errorbar(occ_x, [v[0] for v in pre_y], yerr=[v[1] for v in pre_y], marker=mk, color=col, lw=1.8, ms=5.0, capsize=2.5, label=f"{lbl} (pre-win)")
        ax.plot(occ_x, [v[0] for v in in_y], marker=mk, color=col, lw=1.1, ls="--", ms=3.8, alpha=0.55)
    ax.plot([], [], "k-", lw=1.8, label="Solid: pre-window $[t_s-\\tau_W, t_s]$")
    ax.plot([], [], "k--", lw=1.1, alpha=0.6, label="Dashed: in-window $[t_s, t_s+\\tau_W]$")
    ax.axhline(1.0, color="gray", ls=":", lw=1)
    ax.set_xlabel("Min 11A LFS occupancy (%)")
    ax.set_ylabel(r"$R_{\mathrm{CRR}|\mathrm{LFS}}$")
    ax.set_title("(b) Pre-window (prospective) vs in-window motif persistence")
    ax.set_ylim(-0.04, 1.05)
    ax.legend(fontsize=7.1, frameon=False, ncol=1, loc="upper right")

    # --- Panel (c): Non-LFS vs Dissolved-LFS Active/Quiescent Split ---
    ax = axes[1, 0]
    sc_avail = [(lbl, pfx, ds) for lbl, pfx, ds in avail if pfx != "lj80_T150"]
    xs = np.arange(len(sc_avail))
    w = 0.19
    nl_a = [m_se([d["zone_controls_inwin"]["nlfs_ef0"]["top5"]["R_act"] for d in ds]) for _, _, ds in sc_avail]
    dl_a = [m_se([d["zone_controls_inwin"]["dlfs_ef0"]["top5"]["R_act"] for d in ds]) for _, _, ds in sc_avail]
    nl_q = [m_se([d["zone_controls_inwin"]["nlfs_ef0"]["top5"]["R_qui"] for d in ds]) for _, _, ds in sc_avail]
    dl_q = [m_se([d["zone_controls_inwin"]["dlfs_ef0"]["top5"]["R_qui"] for d in ds]) for _, _, ds in sc_avail]
    ax.bar(xs - 1.5 * w, [v[0] for v in nl_a], yerr=[v[1] for v in nl_a], width=w, color="dimgray", capsize=2.5, label=r"non-LFS active ($R_{\mathrm{nLFS,act}}$)")
    ax.bar(xs - 0.5 * w, [v[0] for v in dl_a], yerr=[v[1] for v in dl_a], width=w, color="tab:red", capsize=2.5, label=r"Dissolved LFS active ($R_{D,\mathrm{act}}$)")
    ax.bar(xs + 0.5 * w, [v[0] for v in nl_q], yerr=[v[1] for v in nl_q], width=w, color="lightgray", edgecolor="dimgray", capsize=2.5, label=r"non-LFS quiescent ($R_{\mathrm{nLFS,qui}}$)")
    ax.bar(xs + 1.5 * w, [v[0] for v in dl_q], yerr=[v[1] for v in dl_q], width=w, color="salmon", edgecolor="tab:red", capsize=2.5, label=r"Dissolved LFS quiescent ($R_{D,\mathrm{qui}}$)")
    ax.axhline(1.0, color="gray", ls=":", lw=1)
    ax.set_xticks(xs)
    ax.set_xticklabels([lbl for lbl, _, _ in sc_avail], fontsize=8.5)
    ax.set_ylabel("Conditional CRR ratio $R$")
    ax.set_title("(c) In-window active/quiescent split: non-LFS control vs LFS")
    ax.set_ylim(0, 2.25)
    ax.legend(fontsize=7.3, frameon=False, loc="upper left")

    # --- Panel (d): Cross-Model Paired Comparison (Pair A & Pair B, Independent-Run SEs) ---
    ax = axes[1, 1]
    pair_specs = [
        ("Pair A\nWCA 0.36", "wca_T036"),
        ("Pair A\nLJ80 0.52", "lj80_T052"),
        ("Pair B\nWCA 0.31", "wca_T031_tau100"),
        ("Pair B\nLJ80 0.455", "lj80_T0455_tau100"),
    ]
    p_avail = [(lbl, pfx, load_ens(pfx)) for lbl, pfx in pair_specs]
    p_avail = [(lbl, pfx, ds) for lbl, pfx, ds in p_avail if ds]
    xp = np.arange(len(p_avail))
    w = 0.21
    rtot = [m_se([d["pooled_identity"]["top5"]["R_tot"] for d in ds]) for _, _, ds in p_avail]
    rpre = [m_se([d["prewindow_lfs"]["top5"]["R_P_pre"] for d in ds]) for _, _, ds in p_avail]
    rat_in = [m_se([d["zone_controls_inwin"]["dlfs_ef0"]["top5"]["R_act"] / d["zone_controls_inwin"]["nlfs_ef0"]["top5"]["R_act"] for d in ds]) for _, _, ds in p_avail]
    rat_pre = [m_se([d["prewindow_lfs"]["zone_lfs"]["top5"]["R_act"] / d["prewindow_lfs"]["zone_nlfs"]["top5"]["R_act"] for d in ds]) for _, _, ds in p_avail]
    ax.bar(xp - 1.5 * w, [v[0] for v in rtot], yerr=[v[1] for v in rtot], width=w, color="tab:blue", capsize=2.5, label=r"Inst. $R_{\mathrm{CRR}|\mathrm{LFS}_0}$")
    ax.bar(xp - 0.5 * w, [v[0] for v in rpre], yerr=[v[1] for v in rpre], width=w, color="tab:green", capsize=2.5, label=r"Pre-win persistent $R_{P,\mathrm{pre}}$")
    ax.bar(xp + 0.5 * w, [v[0] for v in rat_in], yerr=[v[1] for v in rat_in], width=w, color="tab:red", capsize=2.5, label=r"In-win $R_{D,\mathrm{act}} / R_{\mathrm{nLFS,act}}$")
    ax.bar(xp + 1.5 * w, [v[0] for v in rat_pre], yerr=[v[1] for v in rat_pre], width=w, color="tab:purple", capsize=2.5, label=r"Pre-win $R_{\mathrm{LFS,act}} / R_{\mathrm{nLFS,act}}$")
    ax.axhline(1.0, color="gray", ls=":", lw=1)
    ax.set_xticks(xp)
    ax.set_xticklabels([lbl for lbl, _, _ in p_avail], fontsize=8.5)
    ax.set_ylabel("Ratio (1 = neutral vs liquid / non-LFS)")
    ax.set_title("(d) Matched-$\\tau_\\alpha$ Pair A & Pair B (independent-run SE)")
    ax.set_ylim(0, 1.28)
    ax.legend(fontsize=7.3, frameon=False, loc="upper right")

    fig.tight_layout()
    out_p = os.path.join(FIG_DIR, "lfs_crr_decomposition.png")
    fig.savefig(out_p, dpi=180)
    plt.close(fig)
    print(f"[FIG] Wrote {out_p}")


if __name__ == "__main__":
    check_identity_closure()
    make_figures()
