"""Draw the two review comparisons directly from the saved numerical tables."""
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


def draw(scan, mixing):
    rows = scan["edm_grid_passing_higgs_jila_bfb"]
    ids = [row["pass_id"] for row in rows]
    plt.rcParams.update({"font.size": 10, "text.color": INK, "axes.labelcolor": INK,
                         "xtick.color": MUTED, "ytick.color": MUTED, "axes.edgecolor": "#becad4",
                         "axes.spines.top": False, "axes.spines.right": False,
                         "mathtext.fontset": "dejavusans"})
    fig, (a, b) = plt.subplots(1, 2, figsize=(12.6, 4.75),
                               gridspec_kw={"width_ratios": (1.9, 1)})
    fig.subplots_adjust(left=.078, right=.985, top=.77, bottom=.21, wspace=.245)
    for ax in (a, b):
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#dee6ec", lw=.8)
        ax.tick_params(length=0, pad=6)
    a.set_title("Singlet-free scan", loc="left", pad=47, weight="bold", fontsize=14)
    a.set_ylim(-.315, .038)
    a.set_xlim(.3, len(rows)+.7)
    a.axhline(0, color=MUTED, lw=.9)
    a.axvline(12.5, color="#bfcbd5", lw=1, ls="--")
    for x, l2 in ((6.5, "0.5"), (18, "1.0")):
        a.text(x, -.294, r"$\lambda_2 = $" + l2, ha="center", color=MUTED)
    for (key, v), dx, marker, color in zip(scan["speeds"].items(), (-.22, 0, .22),
                                          ("o", "s", "^"), (BLUE, TEAL, RUST)):
        y = [r["YB_ov_obs_vw"+key] for r in rows]
        a.scatter([i+dx for i in ids], y, s=30, marker=marker, facecolor=color,
                  edgecolor="white", linewidth=.55, label=rf"$v_w = {v:.2f}$", zorder=3)
    peak = max(scan["max_abs_YB_ov_obs_by_speed"].values(), key=lambda d: d["abs_ratio"])
    a.annotate(f"{peak['ratio']:+.4f}".replace("-", "−"),
               xy=(peak["pass_id"]-.22, peak["ratio"]), xytext=(9, 6),
               textcoords="offset points", color=BLUE, weight="bold")
    a.set_xticks(ids)
    a.tick_params(axis="x", labelsize=8.5)
    a.set_xlabel("Passing point in §3.3", labelpad=9)
    a.set_ylabel(r"Signed $Y_B/Y_B^{\rm obs}$ at prescribed speed", labelpad=6)
    a.legend(loc="lower left", ncol=3, bbox_to_anchor=(-.02, 1.015), frameon=False,
             borderaxespad=0, columnspacing=1.7, handletextpad=.3)
    b.set_title(r"$B_s$ mixing", loc="left", pad=47, weight="bold", fontsize=14)
    values = [mixing[key] for key in ("reference", "BM_A", "BM_B")]
    wh = [r["WH_fraction_of_SM"]*100 for r in values]
    hh = [r["HH_fraction_of_SM"]*100 for r in values]
    b.bar(range(3), wh, width=.54, color=BLUE, label=r"$W^\pm H^\mp$")
    b.bar(range(3), hh, width=.54, bottom=wh, color=RUST, label=r"$H^+H^-$")
    b.axhline(wh[0]+hh[0], color=INK, lw=1, ls="--")
    b.set_ylim(0, 10)
    b.yaxis.set_major_formatter(PercentFormatter(100, decimals=0))
    b.set_ylabel(r"Increase in $\Delta M_s$ relative to the SM", labelpad=6)
    for i, (w, h) in enumerate(zip(wh, hh)):
        b.text(i, w+h+.22, f"+{w+h:.2f}%", ha="center", weight="bold")
    b.set_xticks(range(3), [f"{label}\n{row['mHp_GeV']:.0f} GeV" for label, row in
                             zip(("Fig. 5 ref.", "BM-A", "BM-B"), values)])
    b.legend(loc="lower left", ncol=2, bbox_to_anchor=(-.02, 1.015), frameon=False,
             borderaxespad=0, handletextpad=.55)
    fig.text(.078, .035, r"All 23 passing inputs on $-30\leq zT_n\leq50$, before dilution and post-transition washout.",
             fontsize=9, color=MUTED)
    fig.text(.69, .035, r"$|\rho_{tt}|$ = 0.30 (ref.) and 0.50 (BM-A, BM-B).",
             fontsize=9, color=MUTED)
    fig.savefig(HERE/"fig_review.png", dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    draw(json.loads((HERE/"nogo_cc_g2hdm.json").read_text()),
         json.loads((HERE/"bs_mixing.json").read_text()))
