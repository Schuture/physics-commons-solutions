"""Plot the two review comparisons directly from the tabulated data."""
import os

for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[var] = "1"

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from audit import BASE, coord, maxima, read


def main():
    selected = maxima(read("exp1_hartree_map.json"))
    lookup = {coord(d): d for d in read("exp2_dynamic_results.json")}
    records = [lookup[coord(s)] for s in selected]
    scan = read("coulomb_grid.json")["contour_scan"]
    ink, muted = "#142b3d", "#465d6c"
    blue, ochre, purple = "#126497", "#b54c0a", "#705399"
    plt.rcParams.update({"font.size": 10, "text.color": ink, "axes.labelcolor": ink,
                         "xtick.color": muted, "ytick.color": muted, "axes.linewidth": 0.7})
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.4, 4.3), gridspec_kw={"width_ratios": (1.12, 1)})
    fig.subplots_adjust(left=.068, bottom=.16, right=.98, top=.705, wspace=.25)
    for ax, title, note in (
        (a, "a   Phonons at the static maxima",
         r"Leading $m=+1$ eigenvalue at $T=0.005\,\Omega_0$"),
        (b, "b   Coulomb channels at $n=12$",
         r"Damped Hartree, $T=0.10$ K, $\Lambda_c=25$ meV, $d_M=30$ nm")):
        ax.text(0, 1.37, title, transform=ax.transAxes, weight="bold", size=13, va="top")
        ax.text(0, 1.24, note, transform=ax.transAxes, color=muted, size=10, va="top")
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.spines["bottom"].set_color("#90a2ad")
        ax.tick_params(axis="both", length=0, pad=6)
        ax.grid(axis="y", color="#dce5e9", lw=.7, zorder=0)
        ax.axhline(1, color=ink, ls=(0, (4, 3)), lw=1.2, zorder=2)
        ax.set_axisbelow(True)
    x = np.arange(len(records))
    y_no = [r["dyn_noZ"]["m1"]["mu"] for r in records]
    y_z = [r["dyn_Z"]["m1"]["mu"] for r in records]
    a.vlines(x, y_z, y_no, lw=1.5, color="#90b9d0", zorder=1)
    a.scatter(x, y_no, s=48, edgecolors=blue, facecolors="white", linewidth=1.7,
              label=r"Without $Z$", zorder=3)
    a.scatter(x, y_z, s=48, color=blue, edgecolors="white", linewidth=.6,
              label=r"With $Z$", zorder=3)
    i = int(np.argmax(y_z))
    a.annotate(f"{y_z[i]:.3f}", (x[i], y_z[i]), xytext=(-6, 3), ha="right", textcoords="offset points",
               color=blue, weight="bold", size=9.5)
    a.set_xticks(x, labels=[r["n"] for r in records])
    a.set_yticks(np.arange(0, 2.6, .5))
    a.set(xlim=(-.6, len(x)-.4), ylim=(0, 2.8), ylabel=r"Phonon eigenvalue $\mu_{+1}$",
          xlabel=r"Sampled layer count $n$")
    xx = [r["n_wedge"] for r in scan]
    for label, key, mark, color in (("0", "m0", "o", ochre), ("+1", "m1", "s", blue),
                                    ("-1", "m-1", "^", purple)):
        b.scatter(xx, [r[key]["lambda"] for r in scan], s=43, label=f"$m={label}$",
                  marker=mark, color=color, edgecolors="white", lw=.5, zorder=3)
    b.set_xticks(xx)
    b.set_yticks([.6, .7, .8, .9, 1., 1.1, 1.2])
    b.set(xlim=(11, 85), ylim=(.59, 1.21), ylabel=r"Coulomb eigenvalue $\lambda_m$",
          xlabel=r"Contour points per $120^\circ$ sector")
    for ax in (a, b):
        ax.xaxis.labelpad = 8
        ax.legend(frameon=False, loc="lower left", bbox_to_anchor=(-.02, 1.01), ncol=3,
                  handletextpad=.2, columnspacing=1.5, borderpad=0, borderaxespad=0)
    fig.savefig(BASE / "review.png", dpi=180, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
