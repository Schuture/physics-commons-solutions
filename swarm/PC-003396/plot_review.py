"""Draw the review comparison and domain-convergence figures from saved tables."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter


HERE = Path(__file__).resolve().parent
INK = "#1d3348"
MUTED = "#576b7d"
TEAL = "#008479"
RUST = "#c25622"
BLUE = "#295daa"


def _set_style():
    plt.rcParams.update({"font.size": 10, "text.color": INK, "axes.labelcolor": INK,
                         "xtick.color": MUTED, "ytick.color": MUTED, "axes.edgecolor": "#becad4",
                         "axes.spines.top": False, "axes.spines.right": False,
                         "mathtext.fontset": "dejavusans"})


def draw(scan, mixing):
    rows = scan["edm_grid_passing_higgs_jila_bfb"]
    ids = [row["pass_id"] for row in rows]
    _set_style()
    fig, (a, b) = plt.subplots(1, 2, figsize=(12.6, 4.75),
                               gridspec_kw={"width_ratios": (1.9, 1)})
    fig.subplots_adjust(left=.078, right=.985, top=.77, bottom=.21, wspace=.245)
    for ax in (a, b):
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#dee6ec", lw=.8)
        ax.tick_params(length=0, pad=6)
    a.set_title("Singlet-free scan (converged interval)", loc="left", pad=47, weight="bold", fontsize=14)
    a.set_ylim(-.155, .135)
    a.set_xlim(.3, len(rows) + .7)
    a.axhline(0, color=MUTED, lw=.9)
    a.axvline(12.5, color="#bfcbd5", lw=1, ls="--")
    for x, l2 in ((4.5, "0.5"), (16.5, "1.0")):
        a.text(x, .118, r"$\lambda_2 = $" + l2, ha="center", color=MUTED)
    offsets = {"010": -.22, "030": 0.0, "055": .22}
    colors = {"010": BLUE, "030": TEAL, "055": RUST}
    markers = {"010": "o", "030": "s", "055": "^"}
    for key, v in scan["speeds"].items():
        y = [r["YB_ov_obs_vw" + key] for r in rows]
        a.scatter([i + offsets[key] for i in ids], y, s=30, marker=markers[key],
                  facecolor=colors[key], edgecolor="white", linewidth=.55,
                  label=rf"$v_w = {v:.2f}$", zorder=3)
    p30 = scan["max_abs_YB_ov_obs_by_speed"]["030"]
    a.annotate(f"{p30['ratio']:+.4f}".replace("-", "−"),
               xy=(p30["pass_id"], p30["ratio"]), xytext=(10, -4),
               textcoords="offset points", color=TEAL, weight="bold", fontsize=9.5)
    p10 = scan["max_abs_YB_ov_obs_by_speed"]["010"]
    a.annotate(f"{p10['ratio']:+.4f}",
               xy=(p10["pass_id"] + offsets["010"], p10["ratio"]), xytext=(-50, 4),
               textcoords="offset points", color=BLUE, weight="bold", fontsize=9.5)
    a.set_xticks(ids)
    a.tick_params(axis="x", labelsize=8.5)
    a.set_xlabel("Passing point in §3.3", labelpad=9)
    a.set_ylabel(r"Signed $Y_B/Y_B^{\rm obs}$ at prescribed speed", labelpad=6)
    a.legend(loc="lower left", ncol=3, bbox_to_anchor=(-.02, 1.015), frameon=False,
             borderaxespad=0, columnspacing=1.7, handletextpad=.3)
    b.set_title(r"$B_s$ mixing", loc="left", pad=47, weight="bold", fontsize=14)
    values = [mixing[key] for key in ("reference", "BM_A", "BM_B")]
    wh = [r["WH_fraction_of_SM"] * 100 for r in values]
    hh = [r["HH_fraction_of_SM"] * 100 for r in values]
    b.bar(range(3), wh, width=.54, color=BLUE, label=r"$W^\pm H^\mp$")
    b.bar(range(3), hh, width=.54, bottom=wh, color=RUST, label=r"$H^+H^-$")
    b.axhline(wh[0] + hh[0], color=INK, lw=1, ls="--")
    b.set_ylim(0, 10)
    b.yaxis.set_major_formatter(PercentFormatter(100, decimals=0))
    b.set_ylabel(r"Increase in $\Delta M_s$ relative to the SM", labelpad=6)
    for i, (w, h) in enumerate(zip(wh, hh)):
        b.text(i, w + h + .22, f"+{w + h:.2f}%", ha="center", weight="bold")
    b.set_xticks(range(3), [f"{label}\n{row['mHp_GeV']:.0f} GeV" for label, row in
                            zip(("Fig. 5 ref.", "BM-A", "BM-B"), values)])
    b.legend(loc="lower left", ncol=2, bbox_to_anchor=(-.02, 1.015), frameon=False,
             borderaxespad=0, handletextpad=.55)
    fig.text(.078, .035,
             r"All 23 passing inputs on $-1000\leq zT_n\leq3000$ (max diff. $<3\times10^{-8}$ vs asymptotic BCs), before dilution and washout.",
             fontsize=9, color=MUTED)
    fig.text(.69, .035, r"$|\rho_{tt}|$ = 0.30 (ref.) and 0.50 (BM-A, BM-B).",
             fontsize=9, color=MUTED)
    fig.savefig(HERE / "fig_review.png", dpi=170)
    plt.close(fig)


def draw_convergence(sens):
    _set_style()
    seq = [
        ("short_fine", "[-30,\n50]"),
        ("review_50_500", "[-50,\n500]"),
        ("review_80_500", "[-80,\n500]"),
        ("ext_150_500", "[-150,\n500]"),
        ("ext_300_1000", "[-300,\n1000]"),
        ("ext_500_1500", "[-500,\n1500]"),
        ("production", "[-1000,\n3000]"),
        ("ext_1500_4000", "[-1500,\n4000]"),
    ]
    xs = list(range(len(seq)))
    labels = [lbl for _, lbl in seq]
    by_pt = {}
    for gk in ("grid_14", "grid_37"):
        by_pt[gk] = {c["change"]: c["transport"] for c in sens["points"][gk]["comparisons"]}

    fig, (a, b) = plt.subplots(1, 2, figsize=(12.6, 4.7),
                               gridspec_kw={"width_ratios": (1.15, 1.0)})
    fig.subplots_adjust(left=.075, right=.98, top=.78, bottom=.23, wspace=.24)
    for ax in (a, b):
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#dee6ec", lw=.8)
        ax.tick_params(length=0, pad=6)
        ax.axvspan(5.65, 6.35, color="#eef4f8", zorder=0)

    a.set_title("Domain convergence at grids 14 and 37", loc="left", pad=44, weight="bold", fontsize=13.5)
    a.axhline(0, color=MUTED, lw=.8)
    curves = [
        ("grid_14", "010", BLUE, "o", "-", True, r"Grid 14, $v_w=0.10$"),
        ("grid_14", "030", TEAL, "s", "-", True, r"Grid 14, $v_w=0.30$"),
        ("grid_14", "055", RUST, "^", "-", True, r"Grid 14, $v_w=0.55$"),
        ("grid_37", "010", BLUE, "o", "--", False, r"Grid 37, $v_w=0.10$"),
        ("grid_37", "030", TEAL, "s", "--", False, r"Grid 37, $v_w=0.30$"),
    ]
    for gk, sp, col, mk, ls, filled, lbl in curves:
        ys = [by_pt[gk][cname][sp]["ratio_obs"] for cname, _ in seq]
        a.plot(xs, ys, ls=ls, color=col, lw=1.6, marker=mk, ms=5.5,
               mfc=col if filled else "white", mec=col, mew=1.3, label=lbl, zorder=3)
    for gk, sp, col in (("grid_14", "010", BLUE), ("grid_14", "030", TEAL), ("grid_37", "010", BLUE)):
        yinf = by_pt[gk]["asymptotic_bc"][sp]["ratio_obs"]
        a.axhline(yinf, color=col, lw=.8, ls=":", alpha=.7, zorder=1)
    a.set_xticks(xs, labels, fontsize=8.5)
    a.set_ylim(-.29, .14)
    a.set_xlabel(r"Dirichlet transport interval $zT_n$ (shaded: production)", labelpad=8)
    a.set_ylabel(r"Signed $Y_B/Y_B^{\rm obs}$", labelpad=6)
    a.legend(loc="lower left", ncol=3, bbox_to_anchor=(-.02, 1.02), frameon=False,
             borderaxespad=0, fontsize=8.8, columnspacing=1.1, handletextpad=.4)

    b.set_title("Absolute error vs. exact asymptotic BCs", loc="left", pad=44, weight="bold", fontsize=13.5)
    err_curves = [
        ("grid_14", "010", BLUE, "o", "-", True, r"Grid 14, $0.10$"),
        ("grid_37", "010", BLUE, "o", "--", False, r"Grid 37, $0.10$"),
        ("grid_14", "030", TEAL, "s", "-", True, r"Grid 14, $0.30$"),
        ("grid_14", "055", RUST, "^", "-", True, r"Grid 14, $0.55$"),
    ]
    for gk, sp, col, mk, ls, filled, lbl in err_curves:
        yinf = by_pt[gk]["asymptotic_bc"][sp]["ratio_obs"]
        errs = [max(abs(by_pt[gk][cname][sp]["ratio_obs"] - yinf), 1e-11) for cname, _ in seq]
        b.semilogy(xs, errs, ls=ls, color=col, lw=1.6, marker=mk, ms=5.5,
                   mfc=col if filled else "white", mec=col, mew=1.3, label=lbl, zorder=3)
    b.set_xticks(xs, labels, fontsize=8.5)
    b.set_ylim(5e-12, 1.0)
    b.set_xlabel(r"Dirichlet transport interval $zT_n$ (shaded: production)", labelpad=8)
    b.set_ylabel(r"$|r(\mathrm{interval}) - r_{\rm asymp}|$", labelpad=6)
    b.legend(loc="lower left", ncol=2, bbox_to_anchor=(-.02, 1.02), frameon=False,
             borderaxespad=0, fontsize=8.8, columnspacing=1.4, handletextpad=.4)

    fig.text(.075, .032,
             r"Fixed wall mesh $\Delta(zT_n)=0.125$, $n_r=65$, BVP tolerance $10^{-6}$. Dotted lines (left) show exact infinite-domain asymptotic BCs.",
             fontsize=9, color=MUTED)
    fig.savefig(HERE / "fig_convergence.png", dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    draw(json.loads((HERE / "nogo_cc_g2hdm.json").read_text()),
         json.loads((HERE / "bs_mixing.json").read_text()))
    draw_convergence(json.loads((HERE / "scan_sensitivity.json").read_text()))
