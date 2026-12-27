#!/usr/bin/env python3
"""Plot Event A dayside magnetopause B_x maps with vg_fluxrope=2 contours, 3D nulls,
and the global 4-domain topological separator curve z_sep4(y).
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).parent))
import topo3d
from analyze_single_fte import mp_profile_2d
from analyze_flux_and_separators import locate_global_4domain_separator


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--snaps", type=Path, default=Path("snaps"))
    ap.add_argument("--out", type=Path, default=Path(__file__).parent / "fig_eventA_mp_maps.png")
    args = ap.parse_args()

    idxs = [1052, 1055, 1056, 1058, 1062, 1068, 1076, 1078]

    fig, axes = plt.subplots(2, 4, figsize=(13.5, 6.6), sharex=True, sharey=True)
    for ax, idx in zip(axes.ravel(), idxs):
        d = np.load(args.snaps / f"fha_{idx:04d}.npz")
        g = topo3d.build_ref3_grid(d)
        mp = mp_profile_2d(g, (-3.5, 3.5), (0.0, 5.2))
        Y, Z = np.meshgrid(mp["ys"], mp["zs"], indexing="ij")
        im = ax.pcolormesh(Y, Z, mp["bx"], vmin=-4, vmax=4, cmap="RdBu_r", shading="nearest")
        ax.contour(Y, Z, mp["fr"], levels=[2.0], colors="k", linewidths=0.9)

        # Global 4-domain topological separator (cn=1 / cn=2 boundary along Bz=0 MP)
        mp_full = mp_profile_2d(g, (-3.5, 3.5), (-1.0, 6.5))
        z_sep4 = locate_global_4domain_separator(g, mp_full)
        # Break line segments across large jumps (> 0.6 R_E) where a new lower cn=1 patch opens
        z_plot = z_sep4.copy()
        for k in range(len(z_plot) - 1):
            if np.isfinite(z_plot[k]) and np.isfinite(z_plot[k + 1]) and abs(z_plot[k + 1] - z_plot[k]) > 0.6:
                z_plot[k] = np.nan
        if np.any(np.isfinite(z_plot)):
            ax.plot(mp_full["ys"], z_plot, color="cyan", ls="--", lw=1.8, zorder=4)
        ok_pt = np.isfinite(z_sep4) & (z_sep4 < 3.5) & (idx >= 1074)
        if np.any(ok_pt):
            ax.scatter(mp_full["ys"][ok_pt], z_sep4[ok_pt], s=14, c="cyan", edgecolors="k", linewidths=0.4, zorder=4)

        nulls = topo3d.find_nulls(g, sigma=0.5)
        for n in nulls:
            py, pz = n["pos_RE"][1], n["pos_RE"][2]
            if -3.5 <= py <= 3.5 and 0.0 <= pz <= 5.2:
                if n["geom"].startswith("X"):
                    ax.scatter(py, pz, marker="x", s=60, c="lime", linewidths=2.0, zorder=5)
                else:
                    ax.scatter(py, pz, marker="o", s=46, facecolors="none", edgecolors="gold", linewidths=1.8, zorder=5)
        ax.set_title(f"t = {idx} s", fontsize=10, fontweight="bold")
        ax.set_xlim(-3.5, 3.5)
        ax.set_ylim(0.0, 5.2)
        if ax in axes[:, 0]:
            ax.set_ylabel(r"$z_{\mathrm{GSE}}$ [$R_E$]")
        if ax in axes[1, :]:
            ax.set_xlabel(r"$y_{\mathrm{GSE}}$ [$R_E$]")

    cbar = fig.colorbar(im, ax=axes.ravel().tolist(), shrink=0.82, pad=0.02)
    cbar.set_label(r"$B_x$ on $B_z = 0$ magnetopause [nT]")
    fig.suptitle(
        r"Event A birth on the dayside magnetopause ($B_z = 0$, $\sigma = 0.5\Delta x$): "
        r"cyan dashed = 4-domain separator $z_{\mathrm{sep},4}$, black = $\mathrm{vg\_fluxrope}=2$, "
        r"green $\times$ = $X_{\mathrm{real}}$, gold $\circ$ = $O_{\mathrm{spiral}}$",
        fontsize=10.0,
    )
    fig.savefig(args.out, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote {args.out}")


if __name__ == "__main__":
    main()
