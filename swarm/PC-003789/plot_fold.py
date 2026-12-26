#!/usr/bin/env python3
"""Optional figure for Section 3.3. Requires Matplotlib and results_1d.json."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

from fold_1d import FoldProblem


DATA = Path(__file__).resolve().parent / "data"


def local_curve(row):
    """Correct each plotted point at the specified mean, including both markers."""
    problem = FoldProblem(row["N"])
    m_star = row["mean_psi_at_fold"]
    m_sample = row["sampled_max"]["psi_mean"]
    means = np.sort(np.r_[np.linspace(0.794, 0.807, 81), m_star, m_sample])
    normal = np.r_[np.ones(problem.N), 0.]
    x = 2*np.pi*np.arange(problem.N)/problem.N
    z = np.r_[means[0] - 0.06*np.cos(x), 0.15]
    lam, mu = [], []
    for m in means:
        z, fields = problem.correct(z, normal, m)
        obs = problem.describe(z, fields)
        lam.append(obs["lam"])
        mu.append(obs["mu1_S"])
    for m, target_lam, target_mu in (
        (m_star, row["lam_crit"], 0.0),
        (m_sample, row["sampled_max"]["lam"], row["sampled_max"]["mu1_S"]),
    ):
        i = np.argmin(abs(means - m))
        if abs(lam[i] - target_lam) > 1e-10 or abs(mu[i] - target_mu) > 1e-8:
            raise RuntimeError("Plotted states did not match the saved fold and sample")
    return means, (np.array(lam) - row["lam_crit"]) * 1e6, np.array(mu)


def main():
    study = json.loads((DATA / "results_1d.json").read_text())["test_1c"]
    row = next(r for r in study["periodic_noncf_fold_convergence"] if r["N"] == 128)
    sample = row["sampled_max"]
    m_star, m_sample = row["mean_psi_at_fold"], sample["psi_mean"]
    m, offset, mu = local_curve(row)

    navy, teal, rust = "#183752", "#00796C", "#BF4B17"
    plt.rcParams.update({
        "font.size": 11, "text.color": navy, "axes.labelcolor": navy,
        "axes.edgecolor": "#8798A5", "axes.spines.top": False, "axes.spines.right": False,
        "xtick.color": "#354D61", "ytick.color": "#354D61", "axes.unicode_minus": True,
        "mathtext.fontset": "dejavusans",
    })
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.35))
    fig.subplots_adjust(left=0.074, right=0.98, top=0.77, bottom=0.18, wspace=0.23)
    sample_y = [-1e6*row["lam_crit_minus_sample"], sample["mu1_S"]]
    panel_titles = [r"Parameter offset   $10^6(\lambda-\lambda_c)$",
                    r"Schur eigenvalue   $\mu_1(\mathcal{S}_*)$"]
    for ax, y, title, value in zip(axes, [offset, mu], panel_titles, sample_y):
        ax.set_title(title, loc="left", color=navy, fontsize=13, pad=12)
        ax.set_axisbelow(True)
        ax.grid(axis="y", lw=0.65, color="#DBE3E9")
        ax.axhline(0, color="#8499A8", lw=0.9)
        for x, color in ((m_star, teal), (m_sample, rust)):
            ax.axvline(x, color=color, ls=(0, (2, 3)), lw=0.85, alpha=0.77)
        ax.plot(m, y, lw=2.2, color=navy, solid_capstyle="round")
        ax.plot(m_star, 0, "D", color=teal, ms=9, mec="white", mew=1.2)
        ax.plot(m_sample, value, "o", color=rust, ms=9, mec="white", mew=1.2)
        ax.set_xlim(m.min(), m.max())
        ax.set_xticks([0.795, 0.798, 0.801, 0.804, 0.807])
        ax.set_xlabel(r"Mean conformal factor   $m=\langle\psi\rangle$", labelpad=9)
        ax.tick_params(length=3.5, labelsize=10)
    axes[0].set_ylim(-26, 2)
    axes[1].set_ylim(-0.29, 0.31)
    for ax, value, label, xytext in zip(axes, sample_y,
                                       [f"{sample_y[0]:.4f}", f"{sample_y[1]:.6f}"],
                                       [(0.799, -10.5), (0.799, -0.185)]):
        ax.annotate(label.replace("-", "−"), (m_sample, value), xytext=xytext,
                    color=rust, ha="center", va="center", fontweight="medium",
                    bbox={"facecolor": "white", "edgecolor": "none", "pad": 1.4},
                    arrowprops={"arrowstyle": "-", "color": rust, "lw": 1, "shrinkB": 7})
    keys = [
        Line2D([], [], color=navy, lw=2.2, label="Corrected states (N = 128)"),
        Line2D([], [], color=teal, lw=0, marker="D", ms=8, label="Schur zero"),
        Line2D([], [], color=rust, lw=0, marker="o", ms=8,
               label=r"Sampled maximum ($\Delta s=0.02$)"),
    ]
    fig.legend(handles=keys, loc="upper center", ncol=3, frameon=False,
               bbox_to_anchor=(0.5, 1), handletextpad=0.65, columnspacing=2.3)
    fig.savefig(DATA / "fold.png", dpi=160, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
