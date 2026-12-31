#!/usr/bin/env python3
"""Generate publication-quality summary figures for PC-001369."""
import glob, os, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.metrics import roc_curve, roc_auc_score

E_THR_AR = 2.0 * np.pi * (0.0156 ** 2)
E_S1_AR  = 3.0 * E_THR_AR

def _glob_csv_or_gz(data_dir, suffix):
    files = sorted(glob.glob(os.path.join(data_dir, f"N*_Tf*_{suffix}.csv")))
    if not files:
        files = sorted(glob.glob(os.path.join(data_dir, f"N*_Tf*_{suffix}.csv.gz")))
    return files

def load_all(data_dir):
    atoms = pd.concat([pd.read_csv(f) for f in _glob_csv_or_gz(data_dir, "atoms")], ignore_index=True)
    dws_list = []
    for f in _glob_csv_or_gz(data_dir, "dws"):
        df = pd.read_csv(f)
        if len(df) > 0:
            base = os.path.basename(f).replace(".gz", "").replace("_dws.csv", "")
            df["gkey"] = base + "_g" + df["glass_id"].astype(str)
            dws_list.append(df)
    dws = pd.concat(dws_list, ignore_index=True)
    dws = dws.sort_values(["gkey", "dw_id"]).reset_index(drop=True)
    dws["_ea_r"] = dws["E_A"].round(4); dws["_eb_r"] = dws["E_B"].round(4)
    dws["_vb_r"] = dws["V_b"].round(5); dws["_dab_r"] = dws["d_AB"].round(4)
    dws = dws.drop_duplicates(subset=["gkey", "_ea_r", "_eb_r", "_vb_r", "_dab_r"], keep="first").drop(
        columns=["_ea_r", "_eb_r", "_vb_r", "_dab_r"]).reset_index(drop=True)
    return atoms, dws

def make_figs(data_dir, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    atoms, dws = load_all(data_dir)
    a1000 = atoms[atoms["N"] == 1000]
    d1000 = dws[dws["N"] == 1000]
    d1000 = d1000.copy()
    d1000["is_s1"] = (d1000["E_qs_Ar_chord"] < E_S1_AR).astype(int)

    plt.rcParams.update({"font.size": 10, "axes.labelsize": 11, "axes.titlesize": 11, "legend.fontsize": 8.5})

    # Figure 1: Spatial localization ROC (Task 1) + Direction overlap comparison & finite-size scaling (Task 2)
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.3))

    # Panel A: ROC curves for DW & S1 TLS localization on r_0 (N=1000)
    ax = axes[0]
    for col, hi, lbl, ls, clr in [
        ("hm_soft_w", True, "Linear QLM weight (Khomenko)", "--", "#1f77b4"),
        ("bare_s_min", False, "Bare unrelaxed stiffness", ":", "#ff7f0e"),
        ("c3_max_w", True, "Blind cubic NQM weight", "-.", "#9467bd"),
        ("s_min", False, "Schur cage stiffness $s_{\\min}$ (DW)", "-", "#2ca02c"),
    ]:
        y = a1000["is_dw"].to_numpy()
        s = a1000[col].to_numpy() * (1 if hi else -1)
        fpr, tpr, _ = roc_curve(y, s)
        auc = roc_auc_score(y, s)
        ax.plot(fpr, tpr, ls, color=clr, lw=2.0, label=f"{lbl} (AUC={auc:.3f})")
    # Also S1 TLS ROC for s_min
    y_s1 = a1000["is_s1_tls"].to_numpy()
    if y_s1.sum() >= 2:
        s = -a1000["s_min"].to_numpy()
        fpr, tpr, _ = roc_curve(y_s1, s)
        auc = roc_auc_score(y_s1, s)
        ax.plot(fpr, tpr, "-", lw=2.2, color="crimson", label=f"Schur $s_{{\\min}}$ (S1 TLS, AUC={auc:.3f})")
    ax.plot([0, 1], [0, 1], "k:", alpha=0.4)
    ax.set_xlabel("False positive rate")
    ax.set_ylabel("True positive rate")
    ax.set_title("(a) Single-minimum region localization ($N=1000$)")
    ax.legend(loc="lower right", frameon=True)
    ax.grid(alpha=0.25)

    # Panel B: CDF of 3N direction overlap c = |r_AB . u| / |r_AB| at N=1000
    ax = axes[1]
    methods = [
        ("c_single_seed_c3", "Khomenko 1-seed cubic (uncond. 1-vec)", "#888888", ":"),
        ("c_lin_best_all", "Best of all $3N$ linear (coverage)", "#1f77b4", "--"),
        ("c_blind_c3_best", "Blind-seeded cubic $K=45$ (coverage)", "#9467bd", ":"),
        ("c_blind_c3_at_a1", "Site-cond. cubic at $a_1$ (1-vec)", "#ff7f0e", "-."),
        ("c_loc_cage_a1", "Site-cond. Schur $\\mathbf{u}_{a_1}^{\\rm loc}$ (1-vec)", "#2ca02c", "-"),
        ("c_oracle_c3", "Oracle cubic bound (Khomenko)", "#d62728", "--"),
    ]
    for col, lbl, clr, ls in methods:
        vals = np.sort(d1000[col].to_numpy())
        cdf = np.linspace(0, 1, len(vals))
        ax.plot(vals, cdf, ls, color=clr, lw=2.0, label=f"{lbl} (med={np.median(vals):.2f})")
    sel_files = _glob_csv_or_gz(data_dir, "first_min_sel")
    if sel_files:
        slist = []
        for sf in sel_files:
            sdf = pd.read_csv(sf)
            if len(sdf) > 0:
                base = os.path.basename(sf).replace(".gz", "").replace("_first_min_sel.csv", "")
                sdf["gkey"] = base + "_g" + sdf["glass_id"].astype(str)
                slist.append(sdf)
        if slist:
            sdf_all = pd.concat(slist, ignore_index=True).sort_values(["gkey", "dw_id"]).reset_index(drop=True)
            sdf_all["_ea_r"] = sdf_all["E_A"].round(4); sdf_all["_eb_r"] = sdf_all["E_B"].round(4)
            sdf_all["_vb_r"] = sdf_all["V_b"].round(5); sdf_all["_dab_r"] = sdf_all["d_AB"].round(4)
            sdf_all = sdf_all.drop_duplicates(subset=["gkey", "_ea_r", "_eb_r", "_vb_r", "_dab_r"], keep="first")
            s1000 = sdf_all[sdf_all["N"] == 1000]
            if len(s1000) > 0:
                anchor = np.where(s1000["c3_a1_main_is_a1"] == 1, s1000["c_blind_c3_at_a1"], s1000["c_loc_cage_a1"])
                vals_a = np.sort(anchor)
                ax.plot(vals_a, np.linspace(0, 1, len(vals_a)), "-", color="#111111", lw=1.8,
                        label=f"Site-cond. 1st-min anchor at $a_1$ (1-vec, med={np.median(vals_a):.2f})")
    ax.set_xlabel(r"3N direction overlap $c = |\mathbf{r}_{AB}\cdot\hat{\mathbf{u}}|/|\mathbf{r}_{AB}|$")
    ax.set_ylabel("Cumulative fraction of DWs")
    ax.set_title("(b) Direction overlap: prediction vs coverage ($N=1000$)")
    ax.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=6.9)
    ax.grid(alpha=0.25)

    # Panel C: Finite-size scaling (N = 500, 1000, 1500): phonon hybridization destroys linear modes, NOT local/NQM!
    ax = axes[2]
    Ns = sorted(dws["N"].unique())
    for col, lbl, clr, mk in [
        ("c_lin_best_all", "Best linear mode ($3N$ coverage)", "#1f77b4", "s"),
        ("c_single_seed_c3", "Khomenko 1-seed cubic (uncond. 1-vec)", "#888888", "^"),
        ("c_blind_c3_at_a1", "Site-cond. cubic at $a_1$ (1-vec)", "#ff7f0e", "D"),
        ("c_loc_cage_a1", "Site-cond. Schur $\\mathbf{u}_{a_1}^{\\rm loc}$ (1-vec)", "#2ca02c", "o"),
        ("c_oracle_c3", "Oracle cubic upper bound", "#d62728", "v"),
    ]:
        meds, lo_e, hi_e = [], [], []
        rng = np.random.default_rng(42)
        for Nv in Ns:
            arr = dws.loc[dws["N"] == Nv, col].to_numpy()
            m = np.median(arr)
            bs = [np.median(rng.choice(arr, len(arr), replace=True)) for _ in range(400)]
            meds.append(m); lo_e.append(m - np.percentile(bs, 2.5)); hi_e.append(np.percentile(bs, 97.5) - m)
        ax.errorbar(Ns, meds, yerr=[lo_e, hi_e], marker=mk, color=clr, lw=2.0, capsize=4, label=lbl)
    ax.set_xticks(Ns)
    ax.set_xlabel("System size $N$")
    ax.set_ylabel("Median overlap $c$ with $\\mathbf{r}_{AB}$")
    ax.set_title("(c) Size convergence: phonon decoupling")
    ax.legend(loc="best", frameon=True)
    ax.grid(alpha=0.25)

    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "fig1_localization_and_direction.png"), dpi=180)
    plt.close()

    # Figure 2: Valley-curvature softening q_bare -> q_eff, MEP curvature vs error, & magnitude/asymmetry limits
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.3))

    # Panel A: q_bare vs q_eff scatter (proving transverse valley relaxation removes repulsive barrier!)
    ax = axes[0]
    qb = np.clip(d1000["lin_qbare"].to_numpy(), 1e-2, 1e6)
    qe = -d1000["lin_qeff"].to_numpy()
    pos_flip = qe > 0
    ax.scatter(qb[pos_flip], qe[pos_flip], s=14, alpha=0.55, color="#1f77b4", label=f"Sign-flipped $q_{{\\rm eff}}<0$ ({100*pos_flip.mean():.1f}%)")
    ax.plot([1e-1, 1e4], [1e-1, 1e4], "k--", lw=1.2, label="$|q_{\\rm eff}| = q_{\\rm bare}$")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("Bare quartic stiffness $q_{\\rm bare}$ along straight QLM")
    ax.set_ylabel("Curvature-renormalized $-q_{\\rm eff}$ along valley floor")
    ax.set_title("(a) Transverse curvature removes straight-cut barrier")
    ax.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=8.0)
    ax.grid(alpha=0.25)

    # Panel B: MEP curvature c(r_12, r_AB) vs site-conditioned Schur & linear 3N coverage
    ax = axes[1]
    ax.scatter(d1000["c_r12_rAB"], d1000["c_loc_cage_a1"], s=14, alpha=0.5, color="#2ca02c", label="Site-cond. Schur $\\mathbf{u}_{a_1}^{\\rm loc}$")
    ax.scatter(d1000["c_r12_rAB"], d1000["c_lin_best_all"], s=12, alpha=0.35, color="#1f77b4", label="Best linear mode ($3N$ cov.)")
    s1 = d1000[d1000["is_s1"] == 1]
    if len(s1):
        ax.scatter(s1["c_r12_rAB"], s1["c_loc_cage_a1"], s=45, edgecolor="k", color="crimson", zorder=5, label="Active S1 TLS (Schur)")
    ax.plot([0, 1], [0, 1], "k:", alpha=0.5)
    ax.set_xlabel(r"MEP straightness $c(\mathbf{r}_{12}, \mathbf{r}_{AB})$")
    ax.set_ylabel(r"Direction overlap $c$ with $\mathbf{r}_{AB}$")
    ax.set_title("(b) Effect of transition-path curvature")
    ax.legend(loc="lower right", frameon=True)
    ax.grid(alpha=0.25)

    # Panel C: Quantum splitting E_qs vs classical asymmetry |E_B - E_A| (showing fundamental asymmetry floor!)
    ax = axes[2]
    ax.scatter(d1000["asym"], d1000["E_qs_Ar_chord"], s=14, alpha=0.5, color="#1f77b4", label="Non-TLS DWs")
    if len(s1):
        ax.scatter(s1["asym"], s1["E_qs_Ar_chord"], s=38, color="crimson", edgecolor="k", zorder=5, label="Active S1 TLS ($E_{\\rm qs}<3E_{\\rm thr}$)")
    xs = np.logspace(-5, -1, 100)
    ax.plot(xs, xs, "k--", lw=1.2, label="Classical diagonal $E_{\\rm qs} = |E_B-E_A|$")
    ax.axhline(E_S1_AR, color="crimson", ls=":", lw=1.3, label="$3E_{\\rm thr}^{\\rm Ar}$")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(1e-5, 0.12); ax.set_ylim(2e-4, 0.12)
    ax.set_xlabel("Classical well asymmetry $|E_B - E_A|$")
    ax.set_ylabel("Quantum splitting $E_{\\rm qs}$ (Ar units)")
    ax.set_title("(c) Asymmetry & ZPE bound single-min $E_{\\rm qs}$")
    ax.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=8.0)
    ax.grid(alpha=0.25)

    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "fig2_curvature_and_asymmetry.png"), dpi=180)
    plt.close()
    print("Saved figures to", out_dir)

if __name__ == "__main__":
    _here = os.path.dirname(os.path.abspath(__file__))
    make_figs(sys.argv[1] if len(sys.argv) > 1 else os.path.join(_here, "data"),
              sys.argv[2] if len(sys.argv) > 2 else _here)
