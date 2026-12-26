"""Generate 3 summary figures for PC-005355 from results_pc005355.json."""

from __future__ import annotations

import json
import pathlib
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DIR = pathlib.Path(__file__).resolve().parent


def main():
    d = json.load(open(DIR / "results_pc005355.json"))

    # ---- Fig 1: 5D vs 9D eigenvalue spectrum & direct RK45 IR spiral ----
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6))
    a3 = [x for x in d["o6_lpa_fps"] if x["label"] == "A3_1*"][0]
    ev_red = np.array(a3["ev_red"])
    ev_full = np.array(a3["ev_full"])
    a3_lp = d["o6_lpap_phi0_tracks"]["A3_1*"]
    ev_lp = np.array(a3_lp["ev_full"])

    ax1.axvline(0.0, color="k", ls="--", lw=1.0, alpha=0.7)
    ax1.axvspan(-2.0, 0.0, color="#fdd", alpha=0.35, label="Relevant (Re $\\omega<0$)")
    ax1.scatter(ev_red[:, 0], ev_red[:, 1], s=75, marker="s", facecolors="none", edgecolors="#1f77b4", lw=1.8,
                label="5D Schur (2404.00554): RD=1*")
    ax1.scatter(ev_full[:, 0], ev_full[:, 1], s=60, marker="o", color="#d62728", zorder=4,
                label="9D full LPA ($\\eta=0$): RD=3*")
    ax1.scatter(ev_lp[:, 0], ev_lp[:, 1], s=55, marker="^", color="#2ca02c", zorder=4,
                label=f"9D full LPA' ($\\eta={a3_lp['eta']:.3f}$): RD=3*")
    ax1.annotate("$-0.367\\pm 4.89i$", (-0.367, 4.89), xytext=(-1.9, 5.5),
                 arrowprops=dict(arrowstyle="->", lw=0.8), fontsize=8.5, color="#d62728")
    ax1.set_xlim(-2.0, 16.5)
    ax1.set_ylim(-7.3, 7.3)
    ax1.set_xlabel("Re($\\omega$)")
    ax1.set_ylabel("Im($\\omega$)")
    ax1.set_title("$A^3_{1*}$ Stability Spectrum: 5D Schur vs Full 9D")
    ax1.legend(fontsize=8, loc="upper right")
    ax1.grid(alpha=0.25)

    st = d["spiral_rk4"]["spiral_trace"]
    ax2.plot(st["c_u"], st["c_w"], color="#d62728", lw=1.6, label="RK45 IR trajectory (2 periods)")
    ax2.scatter([st["c_u"][0]], [st["c_w"][0]], color="k", s=40, zorder=5, label="$\\tau=0$ ($\\delta g_0 = 10^{-6}\\hat u$)")
    ax2.scatter([st["c_u"][-1]], [st["c_w"][-1]], color="#d62728", s=45, marker="*", zorder=6,
                label=f"$\\tau=2T$ ($\\|\\delta g\\|/\\epsilon_0={d['spiral_rk4']['rk45_2per_amp_ratio']:.3f}$)")
    ax2.set_xlabel("Eigenplane projection $c_u / \\epsilon_0$")
    ax2.set_ylabel("Eigenplane projection $c_w / \\epsilon_0$")
    ax2.set_title("IR Outward Spiral ($\\omega = -0.367 \\pm 4.890i$)")
    ax2.legend(fontsize=8, loc="lower left")
    ax2.grid(alpha=0.25)
    ax2.set_aspect("equal", adjustable="datalim")
    fig.tight_layout()
    fig.savefig(DIR / "fig1_spectra_and_spiral.png", dpi=180)
    plt.close(fig)

    # ---- Fig 2: O(Phi^8) & O(Phi^10) saddle-node annihilation arch ----
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6))
    o8 = d["higher_order_audit"]["O8"]
    c_a3 = o8["A3_1*"]["arch_curve"]
    c_fp8 = o8["FP_8"]["arch_curve"]
    c_lp = o8["A3_1*_LPAP"]["arch_curve"]
    c_lp10 = d["higher_order_audit"]["O10"]["A3_1*_LPAP"]["arch_curve"]

    ax1.plot([p["s"] for p in c_a3], [p["m2"] for p in c_a3], color="#d62728", lw=1.8, label="$\\mathcal{O}(\\Phi^8)$ LPA ($A^3_{1*} \\leftrightarrow \\mathrm{FP}_8$)")
    ax1.plot([p["s"] for p in c_fp8], [p["m2"] for p in c_fp8], color="#1f77b4", ls="--", lw=1.4, label="$\\mathcal{O}(\\Phi^8)$ LPA from $\\mathrm{FP}_8$")
    ax1.plot([p["s"] for p in c_lp], [p["m2"] for p in c_lp], color="#2ca02c", lw=1.7, label="$\\mathcal{O}(\\Phi^8)$ LPA' ($\\Phi=0$)")
    ax1.plot([p["s"] for p in c_lp10], [p["m2"] for p in c_lp10], color="#9467bd", lw=1.7, ls="-.", label="$\\mathcal{O}(\\Phi^{10})$ LPA' ($\\Phi=0$)")
    ax1.axvline(1.0, color="k", ls=":", lw=1.0, label="Physical truncation ($s=1$)")
    ax1.scatter([0.0], [c_a3[0]["m2"]], color="#d62728", s=50, zorder=5)
    ax1.scatter([0.0], [c_fp8[0]["m2"]], color="#1f77b4", s=50, zorder=5)
    ax1.annotate("$A^3_{1*}$", (0.0, c_a3[0]["m2"]), xytext=(0.004, -0.43), fontsize=9, color="#d62728")
    ax1.annotate("$\\mathrm{FP}_8$", (0.0, c_fp8[0]["m2"]), xytext=(0.004, -0.02), fontsize=9, color="#1f77b4")
    ax1.annotate(f"$s_c={o8['A3_1*']['max_s']:.4f}$", (o8["A3_1*"]["max_s"], -0.142), xytext=(0.062, -0.18),
                 arrowprops=dict(arrowstyle="->", lw=0.8), fontsize=8.5, color="#d62728")
    ax1.set_xlim(-0.005, 0.105)
    ax1.set_ylim(-0.46, 0.03)
    ax1.set_xlabel("Homotopy parameter $s$ (degree-$>6$ loop feed-in)")
    ax1.set_ylabel("$\\bar{m}^2$")
    ax1.set_title("Saddle-Node Annihilation at $\\mathcal{O}(\\Phi^8)$ and $\\mathcal{O}(\\Phi^{10})$")
    ax1.legend(fontsize=7.5, loc="lower right")
    ax1.grid(alpha=0.25)

    # Panel 2: Anomalous dimension eta vs xi homotopy + irrep splitting at sigma_0
    curve = d["o6_lpap_phi0_tracks"]["A3_1*_curve"]
    ax2.plot([p["xi"] for p in curve], [p["eta"] for p in curve], color="#2ca02c", lw=2.0, label="$\\eta(\\Phi=0)$ along $\\xi:0\\to 1$")
    sig_info = d["lpap_sigma0"]["at_A3_1*_LPA"]
    labels = ["$s_0$", "$p_0$", "$s_8$", "$p_8$", "avg", "$\\Phi=0$"]
    vals = [sig_info["etas"]["s0"], sig_info["etas"]["p0"], sig_info["etas"]["s8"], sig_info["etas"]["p8"], sig_info["eta_avg"], a3_lp["eta"]]
    cols = ["#d62728", "#ff7f0e", "#9467bd", "#1f77b4", "#8c564b", "#2ca02c"]
    ax2.clear()
    bars = ax2.bar(labels, vals, color=cols, alpha=0.85, edgecolor="k", lw=0.7)
    ax2.axhline(0.01, color="k", ls="--", lw=1.0, label="Assumed $\\mathcal{O}(10^{-2})$ (2404.00554 fn. 1)")
    for b, v in zip(bars, vals):
        ax2.text(b.get_x() + b.get_width() / 2, v + 0.012, f"{v:.3f}", ha="center", va="bottom", fontsize=8.5)
    ax2.set_ylim(0, 0.70)
    ax2.set_ylabel("Anomalous dimension $\\eta_\\alpha$")
    ax2.set_title("Irrep-Split $\\eta_\\alpha$ at $A^3_{1*}$ Minimum ($\\sigma_0=0.780$) vs $\\Phi=0$")
    ax2.legend(fontsize=8, loc="upper right")
    ax2.grid(axis="y", alpha=0.25)
    fig.tight_layout()
    fig.savefig(DIR / "fig2_saddlenode_and_eta.png", dpi=180)
    plt.close(fig)

    # ---- Fig 3: Smooth-regulator & truncation summary map ----
    fig, ax = plt.subplots(figsize=(9.5, 4.4))
    reg_labels = [
        ("Litim LPA", d["o6_lpa_fps"], "litim_lpa"),
        ("Litim LPA' ($\\Phi=0$)", None, "litim_lpap"),
        ("exp LPA", None, "exp_lpa"),
        ("exp LPA' ($\\Phi=0$)", None, "exp_lpap"),
        ("exp2 LPA", None, "exp_pow2_lpa"),
        ("exp2 LPA' ($\\Phi=0$)", None, "exp_pow2_lpap"),
        ("alg LPA", None, "alg_lpa"),
        ("alg2 LPA", None, "alg2_lpa"),
    ]
    pts = [
        ("Litim LPA", a3["ev_full"], "#d62728", "o"),
        ("Litim LPA' ($\\Phi=0$)", a3_lp["ev_full"], "#2ca02c", "^"),
        ("exp LPA", d["smooth_regulators"]["exp"]["LPA"]["ev_full"], "#1f77b4", "s"),
        ("exp LPA' ($\\Phi=0$)", d["smooth_regulators"]["exp"]["LPA'_Phi0"]["ev_full"], "#17becf", "D"),
        ("exp2 LPA (from exp)", d["smooth_regulators"]["exp_pow2"]["LPA"]["ev_full"], "#9467bd", "v"),
        ("exp2 LPA' (from exp)", d["smooth_regulators"]["exp_pow2"]["LPA'_Phi0"]["ev_full"], "#ff7f0e", "P"),
    ]
    ax.axvline(0.0, color="k", ls="--", lw=1.0, alpha=0.7)
    ax.axvspan(-2.5, 0.0, color="#fdd", alpha=0.3)
    for lbl, evs, col, mk in pts:
        ea = np.array(evs)
        ax.scatter(ea[:, 0], ea[:, 1], s=55, color=col, marker=mk, label=lbl, alpha=0.9)
    ax.set_xlim(-2.4, 20.5)
    ax.set_ylim(-8.5, 8.5)
    ax.set_xlabel("Re($\\omega$)")
    ax.set_ylabel("Im($\\omega$)")
    ax.set_title("Regulator Dependence of Full 9D Stability Spectrum of $A^3_{1*}$ at $\\mathcal{O}(\\Phi^6)$")
    ax.legend(fontsize=8, loc="upper right", ncol=2)
    ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(DIR / "fig3_regulator_spectra.png", dpi=180)
    plt.close(fig)
    print("Saved fig1_spectra_and_spiral.png, fig2_saddlenode_and_eta.png, fig3_regulator_spectra.png")


if __name__ == "__main__":
    main()
