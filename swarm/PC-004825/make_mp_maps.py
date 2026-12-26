#!/usr/bin/env python3
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).parent))
import topo3d
from analyze_single_fte import mp_profile_2d

snaps = Path(".tmp/pc004825/snaps")
out = Path("fig_eventA_mp_maps.png")
idxs = [1052, 1055, 1056, 1058, 1062, 1068, 1076, 1078]

fig, axes = plt.subplots(2, 4, figsize=(13.5, 6.4), sharex=True, sharey=True)
for ax, idx in zip(axes.ravel(), idxs):
    d = np.load(snaps / f"fha_{idx:04d}.npz")
    g = topo3d.build_ref3_grid(d)
    mp = mp_profile_2d(g, (-3.5, 3.5), (0.0, 4.5))
    Y, Z = np.meshgrid(mp["ys"], mp["zs"], indexing="ij")
    im = ax.pcolormesh(Y, Z, mp["bx"], vmin=-4, vmax=4, cmap="RdBu_r", shading="nearest")
    ax.contour(Y, Z, mp["fr"], levels=[2.0], colors="k", linewidths=0.9)
    nulls = topo3d.find_nulls(g, sigma=0.5)
    for n in nulls:
        py, pz = n["pos_RE"][1], n["pos_RE"][2]
        if -3.5 <= py <= 3.5 and 0.0 <= pz <= 4.5:
            if n["geom"].startswith("X"):
                ax.scatter(py, pz, marker="x", s=60, c="lime", linewidths=2.0, zorder=5)
            else:
                ax.scatter(py, pz, marker="o", s=46, facecolors="none", edgecolors="gold", linewidths=1.8, zorder=5)
    ax.set_title(f"t = {idx} s", fontsize=10, fontweight="bold")
    ax.set_xlim(-3.5, 3.5)
    ax.set_ylim(0.0, 4.5)
    if ax in axes[:, 0]:
        ax.set_ylabel(r"$z_{\mathrm{GSE}}$ [$R_E$]")
    if ax in axes[1, :]:
        ax.set_xlabel(r"$y_{\mathrm{GSE}}$ [$R_E$]")

cbar = fig.colorbar(im, ax=axes.ravel().tolist(), shrink=0.82, pad=0.02)
cbar.set_label(r"$B_x$ on $B_z = 0$ magnetopause [nT]")
fig.suptitle(
    r"Event A birth on the dayside magnetopause ($B_z = 0$, $\sigma = 0.5\Delta x$): "
    r"black contour = $\mathrm{vg\_fluxrope}=2$, green $\times$ = $X_{\mathrm{real}}$, gold $\circ$ = $O_{\mathrm{spiral}}$",
    fontsize=10.5,
)
fig.savefig(out, dpi=150, bbox_inches="tight")
plt.close(fig)
print(f"Wrote {out}")
