#!/usr/bin/env python3
"""
summarize.py — Verifies exact algebraic identity closures across all JSON outputs in
data/, data/ensemble/, and data/prior_controls/ (both in-window and prospective pre-window
decompositions, plus non-LFS active/quiescent controls), prints identically weighted
prior-excitation statistics (equal-window, pooled, species-stratified, discrete vs. avalanche,
gapped vs. adjacent), and generates Figures 1 and 2.
"""
import glob
import json
import math
import os
import numpy as np

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE_DIR, "data")
ENS_DIR = os.path.join(DATA_DIR, "ensemble")
PC_DIR = os.path.join(DATA_DIR, "prior_controls")
FIG_DIR = os.path.join(BASE_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)


def load_dir(directory, prefix):
    if not os.path.isdir(directory):
        return []
    files = sorted(glob.glob(os.path.join(directory, f"{prefix}_s*.json")))
    if "tau" not in prefix:
        files = [f for f in files if "_tau" not in os.path.basename(f)]
    return [json.load(open(f)) for f in files]


def load_ens(prefix):
    return load_dir(ENS_DIR, prefix)


def load_pc(prefix):
    return load_dir(PC_DIR, prefix)


def m_se(vals):
    v = [x for x in vals if x is not None and math.isfinite(x) and x > -0.5]
    if not v:
        return (float("nan"), float("nan"), 0)
    arr = np.array(v, dtype=float)
    m = float(np.mean(arr))
    se = float(np.std(arr, ddof=1) / math.sqrt(len(arr))) if len(arr) > 1 else 0.0
    return (m, se, len(arr))


def m_se_signed(vals):
    v = [x for x in vals if x is not None and math.isfinite(x)]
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

    all_files = (
        sorted(glob.glob(os.path.join(DATA_DIR, "*.json")))
        + sorted(glob.glob(os.path.join(ENS_DIR, "*.json")))
        + (sorted(glob.glob(os.path.join(PC_DIR, "*.json"))) if os.path.isdir(PC_DIR) else [])
    )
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


def print_prior_summary():
    specs = [
        ("LJ 80:20 T=1.50", "lj80_T150"),
        ("WCA T=0.36", "wca_T036"),
        ("LJ 80:20 T=0.52", "lj80_T052"),
        ("LJ 2:1 T=0.62", "lj21_T062"),
        ("WCA T=0.31 (tau=100)", "wca_T031_tau100"),
        ("LJ 80:20 T=0.455 (tau=100)", "lj80_T0455_tau100"),
        ("WCA T=0.285 (tau=300)", "wca_T0285_tau300"),
        ("LJ 2:1 T=0.55 (tau=300)", "lj21_T055_tau300"),
    ]
    sc_pfxs = {"wca_T036", "lj80_T052", "lj21_T062", "wca_T031_tau100", "lj80_T0455_tau100"}

    print("\n=== TABLE 1B (data/ensemble/, EQUAL WINDOW WEIGHTING ON BOTH SIDES, top5) ===")
    for pw in ("gapp", "adj"):
        print(f"  -- Window: {pw} --")
        tot_gt_ex = tot_gt_ej = tot_gt_aj = tot_gt_nb = tot_n = 0
        for lbl, pfx in specs:
            ds = load_ens(pfx)
            if not ds:
                continue
            rex = [d["prior_ex_to_crr"][pw]["top5"]["R_ex"][0] for d in ds]
            rmob = [d["prior_ex_to_crr"][pw]["top5"]["R_ex_mobnull"][0] for d in ds]
            pct = [(a / b - 1.0) * 100.0 for a, b in zip(rex, rmob) if b > 0]
            ej = [d["prior_ex_to_crr"][pw]["top5"]["ex_jacc"][0] for d in ds]
            emj = [d["prior_ex_to_crr"][pw]["top5"]["ex_mob_jacc"][0] for d in ds]
            aj = [d["prior_ex_to_crr"][pw]["top5"]["av_jacc"][0] for d in ds]
            amj = [d["prior_ex_to_crr"][pw]["top5"]["av_mob_jacc"][0] for d in ds]
            nb = [d["prior_ex_to_crr"][pw]["top5"]["R_nb13"][0] for d in ds]
            nbm = [d["prior_ex_to_crr"][pw]["top5"]["R_nb13_mobnull"][0] for d in ds]
            gt_ex = sum(a > b for a, b in zip(rex, rmob))
            gt_ej = sum(a > b for a, b in zip(ej, emj))
            gt_aj = sum(a > b for a, b in zip(aj, amj))
            gt_nb = sum(a > b for a, b in zip(nb, nbm))
            if pfx in sc_pfxs:
                tot_gt_ex += gt_ex
                tot_gt_ej += gt_ej
                tot_gt_aj += gt_aj
                tot_gt_nb += gt_nb
                tot_n += len(ds)
            m1, s1, _ = m_se(rex)
            m2, s2, _ = m_se(rmob)
            mp, sp, _ = m_se_signed(pct)
            mej, sej, _ = m_se(ej)
            memj, semj, _ = m_se(emj)
            maj, saj, _ = m_se(aj)
            mamj, samj, _ = m_se(amj)
            mnb, snb, _ = m_se(nb)
            mnbm, snbm, _ = m_se(nbm)
            print(
                f"  {lbl:27s} (M={len(ds)}): R_ex={m1:.3f}+-{s1:.3f} vs {m2:.3f}+-{s2:.3f} ({mp:+.1f}%, {gt_ex}/{len(ds)}) "
                f"| exJ={mej:.4f} vs {memj:.4f} ({gt_ej}/{len(ds)}) "
                f"| avJ={maj:.4f} vs {mamj:.4f} ({gt_aj}/{len(ds)}) "
                f"| nb13={mnb:.3f} vs {mnbm:.3f} ({gt_nb}/{len(ds)})"
            )
        if tot_n:
            print(
                f"  [22 multi-seed supercooled] R_ex>null: {tot_gt_ex}/{tot_n}, "
                f"exJ>null: {tot_gt_ej}/{tot_n}, avJ>null: {tot_gt_aj}/{tot_n}, nb13>null: {tot_gt_nb}/{tot_n}"
            )

    if os.path.isdir(PC_DIR) and glob.glob(os.path.join(PC_DIR, "*.json")):
        print("\n=== TABLE 1C (data/prior_controls/, IDENTICALLY WEIGHTED & SPECIES-STRATIFIED, gapp, top5) ===")
        for lbl, pfx in specs[:6]:
            ds = load_pc(pfx)
            if not ds:
                continue
            def g(k, idx=None):
                return [d["prior_ex_to_crr"]["gapp"]["top5"][k][idx] if idx is not None else d["prior_ex_to_crr"]["gapp"]["top5"][k] for d in ds]
            rex = g("R_ex", 0)
            rm_ex = g("R_ex_mobnull_exact", 0)
            rf_ex = g("R_ex_fine_mobnull", 0)
            rsp_ex = g("R_ex_sp_mobnull", 0)
            rspb_ex = g("R_ex_sp_box_mobnull", 0)
            prex = g("pool_R_ex")
            prm = g("pool_R_ex_mobnull")
            prsp = g("pool_R_ex_sp_mobnull")
            prspb = g("pool_R_ex_sp_box_mobnull")
            fbe = g("fB_ex")
            fbm = g("fB_mob22")
            fbi = g("fB_iso")
            p_eq22 = m_se_signed([(a / b - 1) * 100 for a, b in zip(rex, rm_ex)])
            p_po22 = m_se_signed([(a / b - 1) * 100 for a, b in zip(prex, prm)])
            p_eqf = m_se_signed([(a / b - 1) * 100 for a, b in zip(rex, rf_ex)])
            p_eqsp = m_se_signed([(a / b - 1) * 100 for a, b in zip(rex, rsp_ex)])
            p_posp = m_se_signed([(a / b - 1) * 100 for a, b in zip(prex, prsp)])
            p_pospb = m_se_signed([(a / b - 1) * 100 for a, b in zip(prex, prspb)])
            gt_eq22 = sum(a > b for a, b in zip(rex, rm_ex))
            gt_po22 = sum(a > b for a, b in zip(prex, prm))
            gt_eqsp = sum(a > b for a, b in zip(rex, rsp_ex))
            gt_posp = sum(a > b for a, b in zip(prex, prsp))
            print(
                f"  {lbl:27s} (M={len(ds)}): eq_m22={p_eq22[0]:+5.1f}%+-{p_eq22[1]:.1f}%({gt_eq22}/{len(ds)}) "
                f"| po_m22={p_po22[0]:+5.1f}%+-{p_po22[1]:.1f}%({gt_po22}/{len(ds)}) "
                f"| eq_f100={p_eqf[0]:+5.1f}%+-{p_eqf[1]:.1f}% "
                f"| eq_sp={p_eqsp[0]:+5.1f}%+-{p_eqsp[1]:.1f}%({gt_eqsp}/{len(ds)}) "
                f"| po_sp={p_posp[0]:+5.1f}%+-{p_posp[1]:.1f}%({gt_posp}/{len(ds)}) "
                f"| po_spbox={p_pospb[0]:+5.1f}%+-{p_pospb[1]:.1f}% | fB(ex/m22/iso)={np.mean(fbe):.2f}/{np.mean(fbm):.2f}/{np.mean(fbi):.2f}"
            )


def make_figures():
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as e:
        print("Matplotlib unavailable, skipping plots:", e)
        return

    # --- Figure 1: Main 4-panel overview (same-window vs prior avalanches, persistence, zone controls, paired) ---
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

    # Panel (a): Same-window vs Strictly Prior (gapp) Avalanche-CRR Jaccard vs Nulls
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
    ax.errorbar(x + 1.5 * w, [v[0] for v in prior_m], yerr=[v[1] for v in prior_m], fmt="ko", ms=4.5, lw=0, elinewidth=1.2, label="Prior Av mob-null")
    ax.plot(x + 1.5 * w, [v[0] for v in prior_r], "k^", ms=4.5, mfc="white", label="Random null")
    ax.set_xticks(x)
    ax.set_xticklabels([lbl for lbl, _, _ in avail], fontsize=8.5)
    ax.set_ylabel("Jaccard overlap $J(\\mathrm{Av}, \\mathrm{CRR})$")
    ax.set_title("(a) Same-window vs strictly prior avalanche–CRR overlap")
    ax.set_ylim(0, 0.52)
    ax.legend(fontsize=7.3, ncol=2, frameon=False, loc="upper left")

    # Panel (b): In-window vs Strictly Pre-window Motif Persistence Sweep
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

    # Panel (c): Non-LFS vs Dissolved-LFS Active/Quiescent Split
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

    # Panel (d): Cross-Model Paired Comparison (Pair A & Pair B, Independent-Run SEs)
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

    # --- Figure 2: Prior-excitation identically weighted & species-stratified controls ---
    pc_avail = [(lbl, pfx, load_pc(pfx)) for lbl, pfx in key_specs]
    pc_avail = [(lbl, pfx, ds) for lbl, pfx, ds in pc_avail if ds]
    fig, axes = plt.subplots(1, 3, figsize=(15.2, 4.6))

    # Panel (a): data/ensemble/ equal-window discrete R_ex / R_ex_mobnull in gapp vs adj
    ax = axes[0]
    x = np.arange(len(avail))
    w = 0.34
    gapp_rat = [m_se([d["prior_ex_to_crr"]["gapp"]["top5"]["R_ex"][0] / d["prior_ex_to_crr"]["gapp"]["top5"]["R_ex_mobnull"][0] for d in ds]) for _, _, ds in avail]
    adj_rat = [m_se([d["prior_ex_to_crr"]["adj"]["top5"]["R_ex"][0] / d["prior_ex_to_crr"]["adj"]["top5"]["R_ex_mobnull"][0] for d in ds]) for _, _, ds in avail]
    ax.bar(x - 0.5 * w, [v[0] for v in gapp_rat], yerr=[v[1] for v in gapp_rat], width=w, color="tab:red", capsize=2.5, label="Gapped (gapp)")
    ax.bar(x + 0.5 * w, [v[0] for v in adj_rat], yerr=[v[1] for v in adj_rat], width=w, color="tab:blue", capsize=2.5, label="Adjacent (adj)")
    ax.axhline(1.0, color="black", ls="--", lw=1)
    ax.set_xticks(x)
    ax.set_xticklabels([lbl for lbl, _, _ in avail], fontsize=8.0)
    ax.set_ylabel(r"Equal-window $R_{\mathrm{ex}} / R_{\mathrm{ex,mob}}$")
    ax.set_title("(a) Discrete prior EX vs species-blind null\n(gapped vs adjacent, saved ensembles)")
    ax.set_ylim(0.80, 1.28)
    ax.legend(fontsize=7.8, frameon=False, loc="upper left")

    # Panel (b): data/ensemble/ gapp discrete vs avalanche vs self-excluded neighbor
    ax = axes[1]
    w = 0.25
    exj_r = [m_se([d["prior_ex_to_crr"]["gapp"]["top5"]["ex_jacc"][0] / d["prior_ex_to_crr"]["gapp"]["top5"]["ex_mob_jacc"][0] for d in ds]) for _, _, ds in avail]
    avj_r = [m_se([d["prior_ex_to_crr"]["gapp"]["top5"]["av_jacc"][0] / d["prior_ex_to_crr"]["gapp"]["top5"]["av_mob_jacc"][0] for d in ds]) for _, _, ds in avail]
    nb_r = [m_se([d["prior_ex_to_crr"]["gapp"]["top5"]["R_nb13"][0] / d["prior_ex_to_crr"]["gapp"]["top5"]["R_nb13_mobnull"][0] for d in ds]) for _, _, ds in avail]
    ax.bar(x - w, [v[0] for v in exj_r], yerr=[v[1] for v in exj_r], width=w, color="tab:red", capsize=2.5, label="Discrete EX ($J_{\\mathrm{ex}}/J_{\\mathrm{mob}}$)")
    ax.bar(x, [v[0] for v in avj_r], yerr=[v[1] for v in avj_r], width=w, color="tab:purple", capsize=2.5, label="Avalanches ($J_{\\mathrm{av}}/J_{\\mathrm{mob}}$)")
    ax.bar(x + w, [v[0] for v in nb_r], yerr=[v[1] for v in nb_r], width=w, color="tab:green", capsize=2.5, label="Neighbors ($R_{\\mathrm{nb,1.3}}/R_{\\mathrm{mob}}$)")
    ax.axhline(1.0, color="black", ls="--", lw=1)
    ax.set_xticks(x)
    ax.set_xticklabels([lbl for lbl, _, _ in avail], fontsize=8.0)
    ax.set_ylabel("Observed / species-blind mob-null")
    ax.set_title("(b) Gapped discrete EX vs avalanches\n& self-excluded neighbors")
    ax.set_ylim(0.80, 1.28)
    ax.legend(fontsize=7.4, frameon=False, loc="upper left")

    # Panel (c): data/prior_controls/ identically weighted pooled/eq-win & species-stratified nulls
    ax = axes[2]
    if pc_avail:
        xp = np.arange(len(pc_avail))
        w = 0.20
        r_eq22 = [m_se([d["prior_ex_to_crr"]["gapp"]["top5"]["R_ex"][0] / d["prior_ex_to_crr"]["gapp"]["top5"]["R_ex_mobnull_exact"][0] for d in ds]) for _, _, ds in pc_avail]
        r_po22 = [m_se([d["prior_ex_to_crr"]["gapp"]["top5"]["pool_R_ex"] / d["prior_ex_to_crr"]["gapp"]["top5"]["pool_R_ex_mobnull"] for d in ds]) for _, _, ds in pc_avail]
        r_eqsp = [m_se([d["prior_ex_to_crr"]["gapp"]["top5"]["R_ex"][0] / d["prior_ex_to_crr"]["gapp"]["top5"]["R_ex_sp_mobnull"][0] for d in ds]) for _, _, ds in pc_avail]
        r_posp = [m_se([d["prior_ex_to_crr"]["gapp"]["top5"]["pool_R_ex"] / d["prior_ex_to_crr"]["gapp"]["top5"]["pool_R_ex_sp_mobnull"] for d in ds]) for _, _, ds in pc_avail]
        ax.bar(xp - 1.5 * w, [v[0] for v in r_eq22], yerr=[v[1] for v in r_eq22], width=w, color="tab:red", capsize=2.0, label="Eq-win species-blind (22)")
        ax.bar(xp - 0.5 * w, [v[0] for v in r_po22], yerr=[v[1] for v in r_po22], width=w, color="salmon", capsize=2.0, label="Pooled species-blind (22)")
        ax.bar(xp + 0.5 * w, [v[0] for v in r_eqsp], yerr=[v[1] for v in r_eqsp], width=w, color="tab:blue", capsize=2.0, label="Eq-win species-stratified")
        ax.bar(xp + 1.5 * w, [v[0] for v in r_posp], yerr=[v[1] for v in r_posp], width=w, color="lightskyblue", capsize=2.0, label="Pooled species-stratified")
        ax.axhline(1.0, color="black", ls="--", lw=1)
        ax.set_xticks(xp)
        ax.set_xticklabels([lbl for lbl, _, _ in pc_avail], fontsize=8.0)
        ax.set_ylabel("Observed / matched null ($R_{\\mathrm{ex}}/R_{\\mathrm{null}}$)")
        ax.set_title("(c) Identical weighting & species control\n(gapped discrete EX, verification ensembles)")
        ax.set_ylim(0.80, 1.32)
        ax.legend(fontsize=7.0, frameon=False, loc="upper left")
    else:
        ax.text(0.5, 0.5, "prior_controls pending", ha="center", va="center")

    fig.tight_layout()
    out_p2 = os.path.join(FIG_DIR, "prior_excitation_controls.png")
    fig.savefig(out_p2, dpi=180)
    plt.close(fig)
    print(f"[FIG] Wrote {out_p2}")


if __name__ == "__main__":
    check_identity_closure()
    print_prior_summary()
    make_figures()
