#!/usr/bin/env python3
"""Generate Figures 4, 5, and 6 for matched Tier B 3+1D results from results_tierb.json and results_tierb_thresh_conv.json."""
import json
import math
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

OUT_DIR = Path(__file__).resolve().parent
tc = json.loads((OUT_DIR / "results_tierb_thresh_conv.json").read_text())
summary = tc["summary"]
prof_chk = tc.get("profile_check_n32_t2", [])

tb_path = OUT_DIR / "results_tierb.json"
tb = json.loads(tb_path.read_text()) if tb_path.exists() else {}

# Legacy additive n=48 FLRW R60_orig values (from unmatched additive profile, for direct contrast)
LEGACY_ADD_FLRW = {"oblate": 5.1499, "spherical": 4.5888, "prolate": 4.9575}

# --- Figure 4: Matched R_vol=3.0 (left) + Converged Matched R_vol^(60) at n=48, t=4.0 (right) ---
if "expB2_matched_Rvol3_n48" in tb:
    matched_rows = tb["expB2_matched_Rvol3_n48"]
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4))
    ratios = [0.5, 1.0, 2.0]

    ax = axes[0]
    for label, col, mk in [("T3", "#d62728", "^"), ("FLRW", "#2ca02c", "s"), ("AF", "#1f77b4", "o")]:
        sub = sorted([r for r in matched_rows if r["domain"] == label], key=lambda x: x["c_over_a"])
        ax.plot([r["c_over_a"] for r in sub], [r["N_extrap_0"] for r in sub], marker=mk, color=col, lw=1.8, label=f"{label} (matched $L_4$)")
    ax.set_xticks(ratios)
    ax.set_xticklabels(["0.5\n(oblate)", "1.0\n(sph.)", "2.0\n(prolate)"])
    ax.set_xlabel(r"Axis ratio $c/a$ (matched $R_{\rm vol}=3.0\,L_{\rm infl}$)")
    ax.set_ylabel(r"Origin-extrapolated $N_e$ ($48^3, t=1.5$)")
    ax.set_title(r"3+1D Matched $\ell=2$ Lumps at $R_{\rm vol}=3.0$")
    ax.legend(fontsize=8.2)
    ax.grid(alpha=0.3)

    ax = axes[1]
    for label, col, mk in [("T3", "#d62728", "^"), ("FLRW", "#2ca02c", "s"), ("AF", "#1f77b4", "o")]:
        sub = sorted([r for r in summary if r["domain"] == label and r["n"] == 48], key=lambda x: x["c_over_a"])
        if sub:
            ax.plot([r["c_over_a"] for r in sub], [r["R60_orig"] for r in sub], marker=mk, color=col, lw=1.8, label=f"{label} matched $L_4$ ($48^3$)")
    ax.plot(ratios, [LEGACY_ADD_FLRW["oblate"], LEGACY_ADD_FLRW["spherical"], LEGACY_ADD_FLRW["prolate"]],
            "kx--", lw=1.2, ms=7, label=r"Legacy unmatched FLRW ($p=1$)")
    ax.set_xticks(ratios)
    ax.set_xticklabels(["0.5\n(oblate)", "1.0\n(sph.)", "2.0\n(prolate)"])
    ax.set_xlabel(r"Axis ratio $c/a$")
    ax.set_ylabel(r"Critical $R_{\rm vol}^{(60)} / L_{\rm infl}$ ($t=4.0$)")
    ax.set_title(r"3+1D Matched 60 e-Fold Threshold vs. $c/a$")
    ax.legend(fontsize=7.8)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(OUT_DIR / "fig4_3d_nonspherical_bias.png", dpi=150)
    plt.close(fig)
    print(f"Saved {OUT_DIR / 'fig4_3d_nonspherical_bias.png'}")

# --- Figure 5: Box-size convergence T3 -> FLRW (left) + Constraint convergence (right) ---
if "expB4_box_t3_to_flrw" in tb and "expB5_convergence" in tb:
    box_t3_rows = tb["expB4_box_t3_to_flrw"]
    conv_rows = tb["expB5_convergence"]
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4))

    ax = axes[0]
    t3s = [r for r in box_t3_rows if r["domain"] == "T3"]
    fref = [r for r in box_t3_rows if r["domain"] == "FLRW"][0]
    ax.plot([r["L"] for r in t3s], [r["N_extrap_0"] for r in t3s], "o-", color="#d62728", label=r"3D $T^3$ matched $L_4$ ($\Delta x = 0.25$)")
    ax.axhline(fref["N_extrap_0"], color="#2ca02c", ls="--", label=r"3D FLRW matched $L_4$ ($L=\infty$)")
    ax.set_xlabel(r"$T^3$ half-box size $L / L_{\rm infl}$ (period $= 2L$)")
    ax.set_ylabel(r"Origin-extrapolated $N_e$ (prolate $R_{\rm vol}=3.0, t=1.5$)")
    ax.set_title(r"3+1D Finite-Volume Convergence: $T^3 \to$ FLRW")
    ax.legend(fontsize=8.2)
    ax.grid(alpha=0.3)

    ax = axes[1]
    for label, col, mk in [("T3", "#d62728", "^"), ("FLRW", "#2ca02c", "s"), ("AF", "#1f77b4", "o")]:
        sub = sorted([r for r in summary if r["shape"] == "spherical" and r["domain"] == label and r["n"] in (32, 48)], key=lambda x: x["n"])
        if sub:
            ax.loglog([r["n"] for r in sub], [r["H_l2_hi"] for r in sub], marker=mk, color=col, lw=2.0, label=f"sph. $R_{{60}}$ {label} ($t=4.0$)")
    sub_af = sorted([r for r in conv_rows if r["shape"] == "prolate" and r["domain"] == "AF" and not r.get("blew")], key=lambda x: x["n"])
    if sub_af:
        ax.loglog([r["n"] for r in sub_af], [r["H_l2"] for r in sub_af], marker="o", ls="--", color="#1f77b4", alpha=0.65, label=r"pro. $R=3$ AF ($t=1.5$)")
    ns = np.array([24, 48], dtype=float)
    ax.loglog(ns, 4e-2 * (ns / 24.0) ** (-2.5), "k--", alpha=0.5, label=r"$N^{-2.5}$ ref.")
    ax.set_xlabel(r"Grid points per octant axis $N$")
    ax.set_ylabel(r"$\max_t \|\mathcal{H}\|_2$ (interior)")
    ax.set_title(r"3+1D Constraint Convergence (Matched $L_4$)")
    ax.legend(fontsize=7.8)
    ax.grid(alpha=0.3, which="both")
    fig.tight_layout()
    fig.savefig(OUT_DIR / "fig5_3d_boxsize_and_conv.png", dpi=150)
    plt.close(fig)
    print(f"Saved {OUT_DIR / 'fig5_3d_boxsize_and_conv.png'}")

# --- Figure 6: Matched 3+1D Profile Audit (left) & Matched vs Legacy R_vol^(60) (right) ---
fig, axes = plt.subplots(1, 2, figsize=(12.0, 4.4))
shapes = [("oblate", "Oblate\n(c/a=0.5)"), ("spherical", "Spherical\n(c/a=1.0)"), ("prolate", "Prolate\n(c/a=2.0)")]
xs = np.arange(len(shapes))

ax = axes[0]
if prof_chk:
    w = 0.16
    bars = [
        ("FLRW_additive", "Legacy additive FLRW (p=1)", "#7f7f7f", -1.5*w),
        ("FLRW_lp_raw4",  r"Matched $(g^4+0.55^4)^{1/4}$", "#ff7f0e", -0.5*w),
        ("FLRW_lp4",      r"Matched peak-$L_4$ FLRW", "#2ca02c", +0.5*w),
        ("T3_L14_lp4",    r"Matched peak-$L_4$ $T^3$ ($L=14$)", "#d62728", +1.5*w),
    ]
    af_map = {r["shape"]: r["N_extrap_0"] for r in prof_chk if r["label"] == "AF"}
    for lbl, name, col, off in bars:
        vals = []
        for sh, _ in shapes:
            m = [r for r in prof_chk if r["shape"] == sh and r["label"] == lbl]
            vals.append(m[0]["N_extrap_0"] - af_map[sh] if m else 0.0)
        ax.bar(xs + off, vals, width=w, color=col, label=name)
    ax.axhline(0.0, color="black", lw=0.8)
    ax.set_xticks(xs)
    ax.set_xticklabels([s[1] for s in shapes])
    ax.set_ylabel(r"$N_{\rm extrap,0} - N_{\rm extrap,0}^{\rm AF}$ ($n=32, t=2.0$)")
    ax.set_title(r"Profile-Matching Audit at AF $R_{\rm vol}^{(60)}$ Radii")
    ax.legend(fontsize=7.6)
    ax.grid(alpha=0.3, axis="y")

ax = axes[1]
for dom, col, mk, off in [("AF", "#1f77b4", "o", -0.15), ("FLRW", "#2ca02c", "s", 0.0), ("T3", "#d62728", "^", +0.15)]:
    ys = []
    for sh, _ in shapes:
        m = [r for r in summary if r["shape"] == sh and r["domain"] == dom and r["n"] == 48]
        ys.append(m[0]["R60_orig"] if m else np.nan)
    ax.plot(xs + off, ys, marker=mk, ls="none", ms=8, color=col, label=f"{dom} matched $L_4$ ($n=48, t=4.0$)")
    # Also plot high-res points if present
    ys_hi = []
    for sh, _ in shapes:
        m = [r for r in summary if r["shape"] == sh and r["domain"] == dom and r["n"] in (56, 64)]
        ys_hi.append(m[0]["R60_orig"] if m else np.nan)
    if any(np.isfinite(y) for y in ys_hi):
        ax.plot(xs + off, ys_hi, marker=mk, ls="none", ms=5, mfc="none", mec=col, mew=1.5, label=f"{dom} hi-res ($n=56/64$)")
ax.plot(xs, [LEGACY_ADD_FLRW[sh] for sh, _ in shapes], "kx", ms=9, mew=2.0, label=r"Legacy unmatched FLRW ($p=1, n=48$)")
ax.set_xticks(xs)
ax.set_xticklabels([s[1] for s in shapes])
ax.set_ylabel(r"Origin-extrapolated $R_{\rm vol}^{(60)} / L_{\rm infl}$ ($t=4.0$)")
ax.set_title(r"Matched vs. Unmatched 60 e-Fold Thresholds ($48^3$)")
ax.legend(fontsize=7.3, loc="lower left")
ax.grid(alpha=0.3)

fig.tight_layout()
out_path = OUT_DIR / "fig6_3d_thresh_convergence.png"
fig.savefig(out_path, dpi=150)
plt.close(fig)
print(f"Saved {out_path}")
