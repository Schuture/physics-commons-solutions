#!/usr/bin/env python3
"""Generate Figure 6 (3+1D threshold resolution convergence across all 3 shapes) from results_tierb_thresh_conv.json."""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT_DIR = Path(__file__).resolve().parent
data = json.loads((OUT_DIR / "results_tierb_thresh_conv.json").read_text())
summary = data["summary"]

fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.2), sharey=False)
shapes = [("oblate", r"Oblate ($c/a = 0.5$)"), ("spherical", r"Spherical ($c/a = 1.0$)"), ("prolate", r"Prolate ($c/a = 2.0$)")]
dom_styles = [
    ("T3",   "#d62728", "^"),
    ("FLRW", "#2ca02c", "s"),
    ("AF",   "#1f77b4", "o"),
]

for ax, (sh, title) in zip(axes, shapes):
    for dom, col, mk in dom_styles:
        sub = sorted([r for r in summary if r["shape"] == sh and r["domain"] == dom], key=lambda x: x["n"])
        if not sub:
            continue
        ns = [r["n"] for r in sub]
        ax.plot(ns, [r["R60_orig"] for r in sub], marker=mk, color=col, lw=2.0, label=f"{dom} (origin extrap.)")
        ax.plot(ns, [r["R60_cell"] for r in sub], marker=mk, color=col, lw=1.2, ls="--", alpha=0.55, label=f"{dom} (cell center)")
    ax.set_title(title)
    ax.set_xlabel(r"Octant grid resolution $n$")
    ax.set_xticks([32, 48, 56, 64])
    ax.grid(alpha=0.3)
    if sh == "oblate":
        ax.set_ylabel(r"60 e-fold threshold $R_{\rm vol}^{(60)} / L_{\rm infl}$ ($t=4.0$)")
    if sh == "spherical":
        ax.legend(fontsize=7.5, ncol=2, loc="center right")

fig.suptitle(r"3+1D Threshold Resolution Study: Origin-Extrapolated vs. Cell-Center $R_{\rm vol}^{(60)}$ ($V=\frac{1}{2}m^2\phi^2$)", fontsize=11)
fig.tight_layout()
out_path = OUT_DIR / "fig6_3d_thresh_convergence.png"
fig.savefig(out_path, dpi=150)
plt.close(fig)
print(f"Saved {out_path}")
