#!/usr/bin/env python3
"""Generate publication-quality atlas figures and exact connected-island summary for PC-004940."""
import json, math
from pathlib import Path
import numpy as np
from scipy import ndimage
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

BASE = Path(__file__).resolve().parent
R = BASE / "results"
FIGS = BASE / "figures"
FIGS.mkdir(parents=True, exist_ok=True)
M_SUN_G = 1.98847e33

npz = np.load(R / "atlas_grids.npz")
lm_ast, sig_ast = npz["lm_ast"], npz["sig_ast"]
lm_st, sig_st = npz["lm_st"], npz["sig_st"]

# 1. Compute exact connected islands for all asteroid scenarios
islands = {}
print("=== EXACT CONNECTED ISLANDS IN (log10Mc, sigma) FOR f_PBH >= 1 ===")
for key in ["fmax_A0_pre2026", "fmax_A0", "fmax_A1", "fmax_A2"]:
    fm = npz[key]
    allowed = fm >= 1.0
    lbl, n = ndimage.label(allowed)
    entry = {"n_islands": int(n), "total_area_dex_sig": float(allowed.sum() * 0.02 * 0.025), "islands": []}
    print(f"\n{key}: {n} island(s), total area = {entry['total_area_dex_sig']:.4f} dex*sigma")
    for k in range(1, n + 1):
        si, xi = np.where(lbl == k)
        mono = allowed[0] & (lbl[0] == k)
        mlo = float(10.0 ** lm_ast[mono].min()) if np.any(mono) else None
        mhi = float(10.0 ** lm_ast[mono].max()) if np.any(mono) else None
        smax = float(sig_ast[si.max()])
        mc_peak = float(10.0 ** lm_ast[xi[si == si.max()]].mean())
        area_k = float((lbl == k).sum() * 0.02 * 0.025)
        rec = {
            "id": int(k), "mono_lo_Msun": mlo, "mono_hi_Msun": mhi,
            "mono_lo_g": mlo * M_SUN_G if mlo else None, "mono_hi_g": mhi * M_SUN_G if mhi else None,
            "max_sigma": smax, "Mc_at_max_sigma_Msun": mc_peak, "area_dex_sig": area_k,
        }
        entry["islands"].append(rec)
        print(f"  Island {k}: mono=[{mlo:.3e}, {mhi:.3e}] Msun ([{mlo*M_SUN_G:.2e}, {mhi*M_SUN_G:.2e}] g), max_sig={smax:.3f} @ Mc={mc_peak:.2e} Msun, area={area_k:.4f}")
    # check pinch/gap in sigma=0
    m0 = allowed[0]
    trans = np.where(np.diff(m0.astype(int)) != 0)[0]
    print("  mono transitions:", [(f"{10**lm_ast[t]:.3e}", "->" if m0[t] else "<-", f"{10**lm_ast[t+1]:.3e}") for t in trans])
    islands[key] = entry

# 2. Check exact f_max at Carr+2017 benchmark masses
bench = json.loads((R / "benchmark_points.json").read_text())
print("\n=== BENCHMARK POINTS (Carr+2017 windows) ===")
for b in bench:
    if b["Mc_Msun"] in (4e-17, 2e-14, 30.0, 50.0, 100.0) and b["sigma"] in (0.0, 0.5, 1.0):
        print(f"  {b['set']:24s} Mc={b['Mc_Msun']:8.1e} sig={b['sigma']:.1f}: fmax={b['fmax']:.3e} ({b['dom']})")

# 3. Also audit DynEff.dat & EROS/MACHO values at 25-100 Msun + A2 boundary points at Mc=2e-14
print("\n=== Audit DynEff, EROS, MACHO, CMB_cons at 25-100 Msun ===")
for nm, p in [("DynEff", BASE/"data/pbhconstraints/DynEff.dat"),
              ("EROS", BASE/"data/pbhconstraints/EROS.dat"),
              ("MACHO", BASE/"data/pbhconstraints/MACHO.dat"),
              ("CMB_cons", BASE/"data/digitized/agius2024_cmb_conservative_sph.dat"),
              ("OGLE_7x", BASE/"data/digitized/mroz2024_cautun20_strict.dat")]:
    d = np.loadtxt(p)
    vals = []
    for M in [25.0, 50.0, 100.0]:
        lm = math.log10(M)
        if d[0, 0] <= lm <= d[-1, 0]:
            f = 10.0**np.interp(lm, d[:, 0], d[:, 1])
            if nm == "OGLE_7x": f *= 7.0
            vals.append(f"{M:g}:{f:.3f}")
        else:
            vals.append(f"{M:g}:out")
    print(f"  {nm:10s}: " + ", ".join(vals))

# Check unique dominant boundary constraints along A1 and A2
import csv
for sname in ["A0_pre2026", "A0_no_surv", "A1_tri2_3sig", "A2_tri2_2sig", "B0_std_PRhalo", "B2_relOGLE7x_R3_consCMB"]:
    with open(R / f"boundary_{sname}.csv") as f:
        rows = list(csv.DictReader(f))
    # compress contiguous segments of dom_above_boundary (only for open or full)
    segs = []
    for r in rows:
        key = (r["dom_above_boundary"], r["second_check"])
        if not segs or segs[-1][0] != key:
            segs.append([key, float(r["log10Mc_Msun"]), float(r["log10Mc_Msun"])])
        else:
            segs[-1][2] = float(r["log10Mc_Msun"])
    print(f"\nBoundary segments for {sname}:")
    for (dom, sec), a, b in segs:
        print(f"  log10Mc [{a:6.2f}, {b:6.2f}] ({10**a:.2e}..{10**b:.2e} Msun): {dom} ({sec})")

(R / "connected_islands.json").write_text(json.dumps(islands, indent=2))

# 4. Figure 1: 2x2 Asteroid-Window Viability Atlas (Mc, sigma)
fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.2), sharex=True, sharey=True)
panels = [
    ("fmax_A0_pre2026", "Pre-2026 Baseline (Carr+2026 repo, O3b)"),
    ("fmax_A0", "Dec 2026, Axis A = OFF (incl. Leo T H$\\alpha$, O4a)"),
    ("fmax_A1", "Dec 2026, Axis A = Tri II $3\\sigma$ (2503.03352)"),
    ("fmax_A2", "Dec 2026, Axis A = Tri II $2\\sigma$ (2503.03352)"),
]
for ax, (key, title) in zip(axes.ravel(), panels):
    fm = np.clip(npz[key], 1e-4, 1.0)
    im = ax.pcolormesh(lm_ast, sig_ast, fm, shading="auto", norm=LogNorm(vmin=1e-4, vmax=1.0), cmap="viridis")
    ax.contour(lm_ast, sig_ast, npz[key], levels=[1.0], colors=["white"], linewidths=2.0)
    # Mark Carr+2017 benchmark masses
    ax.axvline(math.log10(4e-17), color="cyan", ls="--", lw=1.0, alpha=0.85, label="$4\\times10^{-17}\\,M_\\odot$" if ax is axes[0,0] else None)
    ax.axvline(math.log10(2e-14), color="orange", ls="--", lw=1.0, alpha=0.85, label="$2\\times10^{-14}\\,M_\\odot$" if ax is axes[0,0] else None)
    ax.set_title(title, fontsize=10, fontweight="bold")
    ax.set_ylim(0, 2.8)
    ax.set_xlim(-17.5, -10.0)
    # secondary top axis in grams on top row
    if ax in (axes[0, 0], axes[0, 1]):
        sec = ax.secondary_xaxis("top", functions=(lambda x: x + math.log10(M_SUN_G), lambda g: g - math.log10(M_SUN_G)))
        sec.set_xlabel("$\\log_{10}(M_c/\\mathrm{g})$", fontsize=9)
for ax in axes[1]:
    ax.set_xlabel("$\\log_{10}(M_c/M_\\odot)$", fontsize=10)
for ax in axes[:, 0]:
    ax.set_ylabel("Log-normal width $\\sigma$", fontsize=10)
axes[0, 0].legend(loc="upper right", fontsize=8, framealpha=0.85)
fig.subplots_adjust(right=0.89, hspace=0.28, wspace=0.10, top=0.89, bottom=0.09, left=0.07)
cax = fig.add_axes([0.91, 0.12, 0.02, 0.72])
cb = fig.colorbar(im, cax=cax)
cb.set_label("Maximal allowed $f_{\\rm PBH}$ (white contour: $f_{\\rm PBH}=1$)", fontsize=10)
fig.savefig(FIGS / "atlas_asteroid_windows.png", dpi=160)
plt.close(fig)

# 5. Figure 2: Stellar-Mass Window (B0 vs B1 vs B2 vs B2_noDyn) + 2D O4a Merger Validation
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.8))
for key, lbl, col, ls in [
    ("fmax_B0", "B0: Std (OGLE C20 + O4a 2D + CMB PR halo)", "#1f77b4", "-"),
    ("fmax_B1", "B1: Declining RC (Jiao+23 Einasto)", "#2ca02c", "--"),
    ("fmax_B2", "B2: Rel. OGLE 7$\\times$ + R3 floor + cons. CMB", "#ff7f0e", "-"),
    ("fmax_B2_noDyn", "B2 no-dyn (drop Eri II, Seg 1, WB, SNe, X-ray, Ly$\\alpha$)", "#d62728", "-."),
    ("fmax_B2_noGW_noDyn", "B2 no-GW no-dyn (extreme: drop early 3-body)", "#9467bd", ":"),
]:
    ax1.semilogy(10.0**lm_st, np.clip(npz[key][0], 1e-6, 2.0), color=col, ls=ls, lw=2.0, label=lbl)
ax1.axvspan(25.0, 100.0, color="grey", alpha=0.15, label="Carr+2017 window (25–100 $M_\\odot$)")
ax1.axhline(1.0, color="k", lw=1.0, ls="--", alpha=0.6)
ax1.set_xscale("log"); ax1.set_xlim(1.0, 1e3); ax1.set_ylim(5e-5, 1.5)
ax1.set_xlabel("Monochromatic mass $M_c\\;[M_\\odot]$ ($\sigma=0$)", fontsize=10)
ax1.set_ylabel("Maximal allowed $f_{\\rm PBH}$", fontsize=10)
ax1.set_title("Window 3 (25–100 $M_\\odot$): Axis B Comparison", fontsize=10, fontweight="bold")
ax1.legend(fontsize=7.3, loc="lower right", framealpha=0.9)
ax1.grid(True, which="both", alpha=0.25)

# Panel 2: 2D non-linear O4a validation vs published 2605.15749 & Carr+17 linear approx
val = json.loads((R / "merger_2d_validation.json").read_text())
for sig, col in [(0.6, "#002d81"), (1.0, "#0051ad"), (1.5, "#0777da")]:
    rows = [r for r in val if r["sigma"] == sig]
    ms = [r["m_num_mean_Msun"] for r in rows]
    ax2.loglog(ms, [r["f_O4a_pub"] for r in rows], color=col, marker="o", lw=1.8, label=f"2605.15749 O4a ($\\sigma={sig}$)")
    ax2.loglog(ms, [r["f_2D_S1S2_R3"] for r in rows], color=col, marker="s", ls="--", lw=1.4, alpha=0.85, label=f"This work 2D ($\\sigma={sig}$)")
    ax2.loglog(ms, [r["f_linear_Carr17"] for r in rows], color=col, ls=":", lw=1.2, alpha=0.7)
ax2.set_xlabel("Number-weighted mean mass $\\langle m\\rangle = M_c e^{-\\sigma^2/2}\\;[M_\\odot]$", fontsize=10)
ax2.set_ylabel("LVK O4a 95% CL $f_{\\rm PBH}$ upper bound", fontsize=10)
ax2.set_title("2D Non-Linear vs Linear (dotted) O4a Validation", fontsize=10, fontweight="bold")
ax2.legend(fontsize=7.0, ncol=2, loc="upper right", framealpha=0.9)
ax2.grid(True, which="both", alpha=0.25)
fig.tight_layout()
fig.savefig(FIGS / "atlas_stellar_and_o4a_validation.png", dpi=160)
plt.close(fig)
print("\nSaved figures to", FIGS)
