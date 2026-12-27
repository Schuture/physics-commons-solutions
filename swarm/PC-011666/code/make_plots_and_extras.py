#!/usr/bin/env python3
"""Fixed-ratio scan and figures for the scale and common-coupling comparisons."""
import json
import math
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).parent))
import fit_cty3 as fc



# The fixed-scale figure has no proxy x_R for dynamical scales.
BLUE, ORANGE, GREEN, PURPLE, INK = "#155a93", "#c65013", "#087a68", "#774596", "#203140"
STYLE = {
    "font.size": 11, "axes.labelsize": 12, "axes.titleweight": "bold",
    "axes.titlesize": 12, "axes.labelcolor": INK, "text.color": INK,
    "xtick.color": INK, "ytick.color": INK, "xtick.labelsize": 10,
    "ytick.labelsize": 10, "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": "#9baab3", "legend.frameon": False, "legend.fontsize": 10,
    "axes.grid": True, "grid.linewidth": 0.6, "grid.color": "#dae1e5",
    "axes.axisbelow": True, "lines.linewidth": 1.8, "lines.markersize": 5,
}


@plt.rc_context(STYLE)
def plot_scan(scan, path):
    """Explore fixed x_R only, always on the same bins."""
    fig, axes = plt.subplots(2, 2, figsize=(12.4, 8.0), sharex=True)
    fig.subplots_adjust(left=0.09, bottom=0.10, right=0.98, top=0.88, hspace=0.25, wspace=0.21)
    fig.suptitle(r"Fixed-scale fits on 853 standard-scheme bins", fontsize=16, y=0.97)
    xs = np.array([s["xR"] for s in scan])

    def vec(key):
        return np.array([s[key] for s in scan])

    # Highlight the measured bracket, without selecting or fitting a scale.
    gap = vec("a0_y3") - vec("a0_CT")
    switches = np.where(gap[:-1] * gap[1:] < 0)[0]
    for ax in axes.flat:
        ax.set_xscale("log")
        ax.set_xlim(0.135, 2.2)
        ax.set_xticks([0.15, 0.20, 0.25, 0.35, 0.5, 0.75, 1, 1.5, 2])
        ax.xaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%g"))
        ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
        ax.grid(axis="x", visible=False)
        for i in switches:
            ax.axvspan(xs[i], xs[i+1], color="#e8edf2", lw=0, zorder=-1)
    for ax in axes[1]:
        ax.set_xlabel(r"Fixed ratio $x_R=\mu_R/Q$")

    ax = axes[0, 0]
    ax.set_title("a   Separate hadronization parameters", loc="left", pad=10)
    ax.errorbar(xs, vec("a0_CT"), yerr=vec("a0_CT_err"), capsize=3,
                fmt="o-", color=BLUE, label=r"$C$ and thrust")
    ax.errorbar(xs, vec("a0_y3"), yerr=vec("a0_y3_err"), capsize=3,
                fmt="s-", color=ORANGE, label=r"Durham $y_3$")
    ax.set_ylabel(r"$\alpha_0(2\,\mathrm{GeV})$ in 2-NP")
    ax.set_ylim(0.28, 0.795)
    ax.legend(loc="lower right")

    ax = axes[0, 1]
    ax.set_title("b   Joint strong coupling", loc="left", pad=10)
    ax.plot(xs, vec("as_1NP"), "o-", color=INK, label="1-NP")
    ax.plot(xs, vec("as_2NP"), "s-", color=ORANGE, label="2-NP")
    ax.plot(xs, vec("as_3NP"), "^--", color=GREEN, label="3-NP", markerfacecolor="white")
    ax.set_ylabel(r"$\alpha_s(M_Z)$")
    ax.set_ylim(0.115, 0.128)
    ax.legend(loc="upper left")

    ax = axes[1, 0]
    ax.set_title(r"c   Shift from separating $y_3$", loc="left", pad=10)
    ds = 1000 * (vec("as_2NP") - vec("as_1NP"))
    ax.axhline(0, lw=1.1, ls="--", color=INK)
    ax.plot(xs, ds, "s-", color=ORANGE)
    ax.set_ylabel(r"$10^3\,(\alpha_s^{\mathrm{2NP}}-\alpha_s^{\mathrm{1NP}})$")
    ax.set_ylim(-1.65, 2.35)
    for x, off in [(0.25, (3, -18)), (0.5, (2, 10))]:
        i = np.argmin(abs(xs - x))
        ax.annotate(f"{ds[i]:+.2f}", (xs[i], ds[i]), textcoords="offset points",
                    xytext=off, fontsize=10, color=ORANGE, ha="center")

    ax = axes[1, 1]
    ax.set_title(r"d   Reduction in $\chi^2$", loc="left", pad=10)
    ax.set_yscale("log")
    ax.plot(xs, vec("dchi2_12"), "s-", color=ORANGE, label=r"1-NP $\to$ 2-NP")
    ax.plot(xs, vec("dchi2_23"), "^--", color=GREEN, label=r"2-NP $\to$ 3-NP")
    ax.set_ylabel(r"$\Delta\chi^2$ for one added parameter")
    ax.set_ylim(0.015, 95)
    ax.set_yticks([0.03, 0.1, 0.3, 1, 3, 10, 30])
    ax.yaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%g"))
    ax.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ax.legend(loc="lower right")
    for x, off in [(0.20, (5, 9)), (0.25, (-18, -16)), (0.35, (21, 1)), (0.50, (13, -15))]:
        i = np.argmin(abs(xs - x))
        y = scan[i]["dchi2_12"]
        ax.annotate(f"{y:.2f}", (xs[i], y), textcoords="offset points",
                    xytext=off, fontsize=10, color=ORANGE, ha="center")
    fig.savefig(path, dpi=165, facecolor="white")
    plt.close(fig)


# All contours share the same data and objective as the corresponding fits.
CASES = [
    ("dyn_mu0", "dyn", 1.0, r"Midpoint $\mu_0$"),
    ("dyn_edge_mu0", "dyn_edge", 1.0, r"Endpoint scales $\mu_0$"),
    ("fixed_Q_half", "fixed", 0.5, r"Fixed $Q/2$"),
]
SHAPES = [
    ("C", BLUE, r"$C$-parameter"),
    ("T", ORANGE, r"Thrust"),
    ("CTy3_1NP", PURPLE, "Joint 1-NP"),
    ("y3", GREEN, r"Durham $y_3$"),
]


def fit_block(res, key):
    if key == "dyn_mu0":
        return res["primary"]
    return res["scale_var"]["dyn_edge_mu0" if key == "dyn_edge_mu0" else "fixed_Q_x0.5"]


@plt.rc_context(STYLE)
def plot_contours(res, grids, path):
    """Use separate alpha0 ranges to make both families of contours legible."""
    fig, axes = plt.subplots(2, 3, figsize=(13.6, 6.6), sharex="col")
    fig.subplots_adjust(left=0.07, bottom=0.11, right=0.985, top=0.79, hspace=0.15, wspace=0.22)
    fig.suptitle(r"Individual and joint fits on the same sample", fontsize=16, y=0.975)
    handles = [plt.Line2D([], [], color=c, lw=2, label=l) for _, c, l in SHAPES]
    handles += [plt.Line2D([], [], color=INK, ls=":", label=r"Joint 2-NP $\alpha_s$"),
                plt.Line2D([], [], color=INK, lw=1.95, label=r"$\Delta\chi^2=1$"),
                plt.Line2D([], [], color=INK, lw=1.3, ls="--", label=r"$\Delta\chi^2=4$")]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0.932),
               ncol=len(handles), fontsize=11)
    for j, (key, _, _, title) in enumerate(CASES):
        fits = fit_block(res, key)
        blk = grids[key]
        xs, ys = np.array(blk["as_grid"]), np.array(blk["a0_grid"])
        axes[0, j].set_title(title, pad=10)
        axes[1, j].set_xlabel(r"$\alpha_s(M_Z)$")
        for i, entries in enumerate([SHAPES[:3], SHAPES[3:]]):
            ax = axes[i, j]
            ax.axvline(fits["CTy3_2NP_CT_y3"]["alpha_s"], color=INK, lw=1.5, ls=":")
            bounds = []
            for nm, col, _ in entries:
                r = fits[nm]
                delta = np.array(blk[nm]) - r["chi2"]
                ax.contour(xs, ys, delta.T, levels=[1., 4.], colors=[col, col],
                           linewidths=[1.95, 1.3], linestyles=["solid", "dashed"])
                ax.plot(r["alpha_s"], r["alpha0"][0], "o", color=col, ms=4)
                bounds.extend(r["alpha0"][0] + s * r["alpha0_err"][0] for s in (-3.1, 3.1))
            ax.set_ylim(min(bounds), max(bounds))
            ax.set_xlim(xs[0], xs[-1])
            # The tick positions must be exact at the displayed precision.
            steps = [1, 2, 3, 4, 5, 6, 8, 10]
            ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(nbins=5, steps=steps, prune="both"))
            ax.xaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%.3f"))
            ax.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(nbins=5, steps=steps, prune="both"))
            ax.yaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%.2f"))
            if j == 0:
                ax.set_ylabel(r"$\alpha_0(2\,\mathrm{GeV})$")
    fig.savefig(path, dpi=165, facecolor="white")
    plt.close(fig)


def main():
    out_dir = Path(__file__).resolve().parents[1]
    data_dir = out_dir / "data"
    weinz = json.loads((data_dir / "weinzierl_nnlo.json").read_text())
    zeta = json.loads((data_dir / "zeta_and_scale.json").read_text())
    hep = json.loads((data_dir / "hepdata_cty3.json").read_text())
    res = json.loads((data_dir / "fit_results.json").read_text())

    th = fc.TheoryTable(weinz, zeta)
    peaks = fc.fit_peak_powerlaws(hep)
    ds_all = fc.select_dataset(hep, th, peaks, C_ll=2.0, cov_mode="block_MO")
    ds_C = fc.select_dataset(hep, th, peaks, C_ll=2.0, obs_set=("C",), cov_mode="block_MO")
    ds_T = fc.select_dataset(hep, th, peaks, C_ll=2.0, obs_set=("T",), cov_mode="block_MO")
    ds_Y = fc.select_dataset(hep, th, peaks, C_ll=2.0, obs_set=("y3",), cov_mode="block_MO")
    ds_CT = fc.select_dataset(hep, th, peaks, C_ll=2.0, obs_set=("C", "T"), cov_mode="block_MO")

    # 1. Fixed-scale crossing scan across x_R = mu_R / Q
    if "--plots-only" in sys.argv and (data_dir / "crossing_scan.json").exists():
        cached = json.loads((data_dir / "crossing_scan.json").read_text())
        scan = cached["scan"]
    else:
        xrs = [0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.50, 0.75, 1.00, 1.50, 2.00]
        scan = []
        for xR in xrs:
            r1 = fc.run_fit(ds_all, th, {"C": 0, "T": 0, "y3": 0}, scale_mode="fixed", scale_fac=xR)
            r2 = fc.run_fit(ds_all, th, {"C": 0, "T": 0, "y3": 1}, scale_mode="fixed", scale_fac=xR,
                            init_x=[r1["alpha_s"], r1["alpha0"][0], r1["alpha0"][0]])
            r3 = fc.run_fit(ds_all, th, {"C": 0, "T": 1, "y3": 2}, scale_mode="fixed", scale_fac=xR,
                            init_x=[r2["alpha_s"], r2["alpha0"][0], r2["alpha0"][0], r2["alpha0"][1]])
            scan.append({
                "xR": xR,
                "as_1NP": r1["alpha_s"], "a0_1NP": r1["alpha0"][0], "chi2_1NP": r1["chi2"],
                "as_2NP": r2["alpha_s"], "a0_CT": r2["alpha0"][0], "a0_y3": r2["alpha0"][1],
                "a0_CT_err": r2["alpha0_err"][0], "a0_y3_err": r2["alpha0_err"][1], "chi2_2NP": r2["chi2"],
                "as_3NP": r3["alpha_s"], "a0_C": r3["alpha0"][0], "a0_T": r3["alpha0"][1],
                "a0_y3_3": r3["alpha0"][2], "chi2_3NP": r3["chi2"],
                "dchi2_12": r1["chi2"] - r2["chi2"],
                "dchi2_23": r2["chi2"] - r3["chi2"],
            })

        # Fixed Q/4, Q/2, Q singles + CT budget
        fq_budget = {}
        for nm, ds, grp in [("C", ds_C, {"C": 0}), ("T", ds_T, {"T": 0}), ("y3", ds_Y, {"y3": 0}),
                            ("CT_1NP", ds_CT, {"C": 0, "T": 0}), ("CT_2NP", ds_CT, {"C": 0, "T": 1})]:
            row = {}
            for xR in (0.25, 0.5, 1.0):
                rr = fc.run_fit(ds, th, grp, scale_mode="fixed", scale_fac=xR)
                row[str(xR)] = {"alpha_s": rr["alpha_s"], "err": rr["alpha_s_err"],
                                "alpha0": rr["alpha0"], "chi2_dof": rr["chi2_dof"]}
            c0, e = row["0.5"]["alpha_s"], row["0.5"]["err"]
            sdn, sup = row["0.25"]["alpha_s"] - c0, row["1.0"]["alpha_s"] - c0
            half = 0.5 * (max(sdn, sup, 0.0) - min(sdn, sup, 0.0))
            row["half_scale"] = half
            row["quad_exp_scale"] = math.hypot(e, half)
            fq_budget[nm] = row

        (data_dir / "crossing_scan.json").write_text(json.dumps({"scan": scan, "fixed_Q_half_singles": fq_budget}, indent=2))

    plot_scan(scan, out_dir / "fig_alpha0_scale_crossing.png")
    # The high-resolution contour grids are built by compute_audit_addenda.py.
    if "--plots-only" in sys.argv:
        grids = json.loads((data_dir / "contour_grids_fine.json").read_text())
        plot_contours(res, grids, out_dir / "fig_contours_cty3.png")
    print("Fixed-scale scan and plots ready.")


if __name__ == "__main__":
    main()
