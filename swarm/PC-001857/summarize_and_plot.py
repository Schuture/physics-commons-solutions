#!/usr/bin/env python3
"""Summarize and plot PC-001857 cross-glass transfer results."""
import argparse, os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prefix", required=True)
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    tm = pd.read_csv(args.prefix + "_transfer_matrix.csv")
    ab = pd.read_csv(args.prefix + "_ablation.csv")
    sf = pd.read_csv(args.prefix + "_single_features.csv")
    tc = pd.read_csv(args.prefix + "_train_conv.csv")
    ori = pd.read_csv(args.prefix + "_orientation.csv")

    print("\n=== LOGREG r1-SCALED TRANSFER MATRIX (AUC, top 5%) ===")
    sub = tm[(tm["model"] == "logreg") & (tm["scaling"] == "r1")]
    piv = sub.pivot(index="src", columns="dst", values="auc")
    print(piv.to_string(float_format=lambda v: f"{v:.3f}"))

    print("\n=== LOGREG raw (UNSCALED) TRANSFER MATRIX (AUC) ===")
    sub_r = tm[(tm["model"] == "logreg") & (tm["scaling"] == "raw")]
    print(sub_r.pivot(index="src", columns="dst", values="auc").to_string(float_format=lambda v: f"{v:.3f}"))

    print("\n=== LOGREG r1_z (UNSUPERVISED Z-ADAPT) TRANSFER MATRIX (AUC) ===")
    sub_z = tm[(tm["model"] == "logreg") & (tm["scaling"] == "r1_z")]
    print(sub_z.pivot(index="src", columns="dst", values="auc").to_string(float_format=lambda v: f"{v:.3f}"))

    print("\n=== MODEL COMPARISON: MEAN OFF-DIAGONAL TRANSFER AUC (r1) ===")
    for m, g in tm[tm["scaling"] == "r1"].groupby("model"):
        off = g[~g["same"]]["auc"].mean()
        diag = g[g["same"]]["auc"].mean()
        rho_off = g[~g["same"]]["rho"].mean()
        p5_off = g[~g["same"]]["p5"].mean()
        print(f"  {m:8s}: diag_AUC={diag:.3f}  xfer_AUC={off:.3f}  xfer_rho={rho_off:.3f}  xfer_p@5%={p5_off:.3f}")

    print("\n=== FEATURE-GROUP ABLATION (mean diag vs mean off-diagonal xfer AUC) ===")
    rows = []
    for fset, g in ab.groupby("fset"):
        rows.append(dict(
            fset=fset, n_feat=int(g["n_feat"].iloc[0]),
            diag_AUC=g[g["same"]]["auc"].mean(),
            xfer_AUC=g[~g["same"]]["auc"].mean(),
            xfer_rho=g[~g["same"]]["rho"].mean(),
            xfer_p5=g[~g["same"]]["p5"].mean(),
            xfer_gap=g[g["same"]]["auc"].mean() - g[~g["same"]]["auc"].mean(),
        ))
    print(pd.DataFrame(rows).sort_values("xfer_AUC", ascending=False).to_string(index=False, float_format=lambda v: f"{v:.3f}"))

    print("\n=== TOP 15 UNIVERSALLY TRANSFERRING SINGLE FEATURES ===")
    print(sf.head(15).to_string(index=False, float_format=lambda v: f"{v:.3f}"))

    # Heatmap plot of raw vs r1 vs r1_z transfer AUC
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.5))
    for ax, (title, dfm) in zip(axes, [("Raw unscaled", sub_r), ("r1-rescaled", sub), ("r1 + z-adapt", sub_z)]):
        p = dfm.pivot(index="src", columns="dst", values="auc")
        im = ax.imshow(p.values, vmin=0.45, vmax=0.85, cmap="viridis")
        ax.set_xticks(range(len(p.columns))); ax.set_xticklabels(p.columns, rotation=30, ha="right", fontsize=8)
        ax.set_yticks(range(len(p.index))); ax.set_yticklabels(p.index, fontsize=8)
        ax.set_title(title + " (ROC-AUC)")
        ax.set_xlabel("Test glass"); ax.set_ylabel("Train glass")
        for i in range(p.shape[0]):
            for j in range(p.shape[1]):
                ax.text(j, i, f"{p.values[i,j]:.2f}", ha="center", va="center",
                        color="w" if p.values[i, j] < 0.65 else "k", fontsize=8)
    fig.colorbar(im, ax=axes, shrink=0.8)
    plt.tight_layout()
    plt.savefig(os.path.join(args.outdir, "transfer_heatmaps.png"), dpi=150)
    plt.close()

    # Orientation check summary
    print("\n=== ORIENTATION SIGN-FLIP CHECK (train on +gamma_xy drop1) ===")
    op = ori[ori["src"] == ori["dst"]]
    print(op[["src", "fset", "eval_dir", "auc", "rho", "p5"]].to_string(index=False, float_format=lambda v: f"{v:.3f}"))

    # Training convergence plot
    fig, ax = plt.subplots(figsize=(6.5, 4.2))
    for dst, g in tc.groupby("dst"):
        g = g.sort_values("n_train_cfg")
        ax.plot(g["n_train_cfg"], g["auc"], marker="o", label=f"test={dst}")
    ax.set_xlabel("Training configurations (source glass)")
    ax.set_ylabel("ROC-AUC (top 5%)")
    ax.set_title(f"Training sample-size convergence (src={tc['src'].iloc[0]})")
    ax.legend(fontsize=8)
    plt.tight_layout()
    plt.savefig(os.path.join(args.outdir, "train_convergence.png"), dpi=150)
    plt.close()


if __name__ == "__main__":
    main()
