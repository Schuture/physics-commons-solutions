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

# 1. Compute exact connected islands for all asteroid scenarios (including Tri II edge variants)
islands = {}
print("=== EXACT CONNECTED ISLANDS IN (log10Mc, sigma) FOR f_PBH >= 1 ===")
island_keys = [
    "fmax_A0_pre2026", "fmax_A0_leot_only", "fmax_A0_noBG_iguaz21", "fmax_A0_spi_only", "fmax_A0",
    "fmax_A1", "fmax_A1_hold1e20g", "fmax_A1_figE1_1e20g", "fmax_A1_figE1_1e22g",
    "fmax_A1_ext1e17g", "fmax_A1_ext1e17g_figE1_1e22g",
    "fmax_A2_leot_only", "fmax_A2_noBG_iguaz21", "fmax_A2_spi_unclipped",
    "fmax_A2", "fmax_A2_hold1e20g", "fmax_A2_figE1_1e20g", "fmax_A2_figE1_1e22g",
    "fmax_A2_ext1e17g", "fmax_A2_ext1e17g_figE1_1e22g",
]
for key in island_keys:
    if key not in npz:
        continue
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
        smin = float(sig_ast[si.min()])
        mc_lo_any = float(10.0 ** lm_ast[xi.min()])
        mc_hi_any = float(10.0 ** lm_ast[xi.max()])
        mc_peak = float(10.0 ** lm_ast[xi[si == si.max()]].mean())
        area_k = float((lbl == k).sum() * 0.02 * 0.025)
        rec = {
            "id": int(k), "mono_lo_Msun": mlo, "mono_hi_Msun": mhi,
            "mono_lo_g": mlo * M_SUN_G if mlo else None, "mono_hi_g": mhi * M_SUN_G if mhi else None,
            "any_sigma_Mc_range_Msun": [mc_lo_any, mc_hi_any],
            "min_sigma": smin, "max_sigma": smax, "Mc_at_max_sigma_Msun": mc_peak, "area_dex_sig": area_k,
        }
        entry["islands"].append(rec)
        if mlo is not None:
            print(f"  Island {k}: mono=[{mlo:.3e}, {mhi:.3e}] Msun, any_Mc=[{mc_lo_any:.2e}, {mc_hi_any:.2e}], max_sig={smax:.3f} @ Mc={mc_peak:.2e} Msun, area={area_k:.4f}")
        else:
            print(f"  Island {k}: no-mono, any_Mc=[{mc_lo_any:.2e}, {mc_hi_any:.2e}], sig=[{smin:.3f}, {smax:.3f}], area={area_k:.4f}")
    # check pinch/gap in sigma=0
    m0 = allowed[0]
    trans = np.where(np.diff(m0.astype(int)) != 0)[0]
    print("  mono transitions:", [(f"{10**lm_ast[t]:.3e}", "->" if m0[t] else "<-", f"{10**lm_ast[t+1]:.3e}") for t in trans])
    islands[key] = entry

# 2. Check exact f_max at Carr+2017 benchmark masses
bench = json.loads((R / "benchmark_points.json").read_text())
print("\n=== BENCHMARK POINTS (Carr+2017 windows) ===")
for b in bench:
    if b["Mc_Msun"] in (4e-17, 1e-16, 2e-14, 30.0, 50.0, 100.0) and b["sigma"] in (0.0, 0.5, 1.0):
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
for sname in ["A0_pre2026", "A0_leot_only", "A0_noBG_iguaz21", "A0_no_surv", "A1_tri2_3sig", "A2_tri2_2sig", "B0_std_PRhalo", "B2_relOGLE7x_R3_consCMB"]:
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

# 4. Figure 1: 2x2 Asteroid-Window Viability Atlas (Mc, sigma) with Tri II edge sensitivity overlays
from matplotlib.lines import Line2D
fig, axes = plt.subplots(2, 2, figsize=(11.8, 8.4), sharex=True, sharey=True)
panels = [
    ("fmax_A0_pre2026", "Pre-2026 Baseline (Carr+2026 repo, O3b)"),
    ("fmax_A0", "Dec 2026, Axis A = OFF (SPI + CXB + Leo T, O4a)"),
    ("fmax_A1", "Dec 2026, Axis A = Tri II $3\\sigma$ (2503.03352)"),
    ("fmax_A2", "Dec 2026, Axis A = Tri II $2\\sigma$ (2503.03352)"),
]
for ax, (key, title) in zip(axes.ravel(), panels):
    fm = np.clip(npz[key], 1e-4, 1.0)
    im = ax.pcolormesh(lm_ast, sig_ast, fm, shading="auto", norm=LogNorm(vmin=1e-4, vmax=1.0), cmap="viridis")
    ax.contour(lm_ast, sig_ast, npz[key], levels=[1.0], colors=["white"], linewidths=2.0)
    if key == "fmax_A0":
        ax.contour(lm_ast, sig_ast, npz["fmax_A0_leot_only"], levels=[1.0], colors=["#ff88ff"], linewidths=1.3, linestyles=":")
        handles = [
            Line2D([0], [0], color="white", lw=2.0, label="Full photon baseline (SPI+CXB+Leo T)"),
            Line2D([0], [0], color="#ff88ff", lw=1.3, ls=":", label="Leo T H$\\alpha$ only (prior edge)"),
        ]
        ax.legend(handles=handles, loc="upper left", fontsize=7.2, framealpha=0.90, facecolor="#1a1a2e", labelcolor="white")
    elif key == "fmax_A1":
        ax.contour(lm_ast, sig_ast, npz["fmax_A1_figE1_1e22g"], levels=[1.0], colors=["#111111"], linewidths=1.5, linestyles=":")
        ax.contour(lm_ast, sig_ast, npz["fmax_A1_ext1e17g"], levels=[1.0], colors=["#ff2222"], linewidths=1.7, linestyles="--")
        handles = [
            Line2D([0], [0], color="white", lw=2.0, label="Fig. 7 ($[10^{18}, 2.4\\times10^{19}]$ g)"),
            Line2D([0], [0], color="#dddddd", lw=1.5, ls=":", label="Fig. E.1 to $10^{22}$ g (black dot)"),
            Line2D([0], [0], color="#ff4444", lw=1.7, ls="--", label="Ext. to $10^{17}$ g (no bridge)"),
        ]
        ax.legend(handles=handles, loc="upper left", fontsize=7.2, framealpha=0.90, facecolor="#1a1a2e", labelcolor="white")
    elif key == "fmax_A2":
        ax.contour(lm_ast, sig_ast, npz["fmax_A2_hold1e20g"], levels=[1.0], colors=["#006622"], linewidths=1.4, linestyles="-.")
        ax.contour(lm_ast, sig_ast, npz["fmax_A2_figE1_1e22g"], levels=[1.0], colors=["#111111"], linewidths=1.6, linestyles=":")
        ax.contour(lm_ast, sig_ast, npz["fmax_A2_ext1e17g_figE1_1e22g"], levels=[1.0], colors=["#ff2222"], linewidths=1.6, linestyles="--")
        handles = [
            Line2D([0], [0], color="white", lw=2.0, label="Fig. 7 ($\\leq 7.5\\times10^{19}$ g)"),
            Line2D([0], [0], color="#55dd77", lw=1.4, ls="-.", label="Hold $f=1$ to $10^{20}$ g (green)"),
            Line2D([0], [0], color="#dddddd", lw=1.6, ls=":", label="Fig. E.1 to $10^{22}$ g (black dot)"),
            Line2D([0], [0], color="#ff4444", lw=1.6, ls="--", label="Ext. $10^{17}$–$10^{22}$ g"),
        ]
        ax.legend(handles=handles, loc="upper left", fontsize=7.2, framealpha=0.90, facecolor="#1a1a2e", labelcolor="white")
    # Mark Carr+2017 benchmark masses + Mc = 1e-16 Msun
    ax.axvline(math.log10(4e-17), color="cyan", ls="--", lw=1.0, alpha=0.85, label="$4\\times10^{-17}\\,M_\\odot$" if ax is axes[0,0] else None)
    ax.axvline(-16.0, color="#ff88ff", ls=":", lw=1.0, alpha=0.85, label="$10^{-16}\\,M_\\odot$" if ax is axes[0,0] else None)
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

# 4b. Figure 3: Triangulum II upper- and lower-edge sensitivity diagnostic (3 panels)
import sys
sys.dont_write_bytecode = True
sys.path.insert(0, str(BASE))
import compute_atlas as ca
curves = ca.load_all_curves()
figE1 = np.loadtxt(BASE / "data/digitized/esser2025_figE1_nu_ratio.dat")
lm_E1_g = figE1[:, 2]
r_E1 = figE1[:, 1]
lm17 = math.log10(1e17 / M_SUN_G)

fig, (axA, axB, axC) = plt.subplots(1, 3, figsize=(14.6, 4.5))
# Panel A: monochromatic curves f_max(M)
x2, y2 = curves["esser2025_tri2_2sigma"]
x3, y3 = curves["esser2025_tri2_3sigma"]
x2h, y2h = curves["tri2_2sig_hold1e20g"]
x2e, y2e = curves["tri2_2sig_figE1_1e22g"]
x3e, y3e = curves["tri2_3sig_figE1_1e22g"]
xl, yl = curves["leane2026_leot_halpha_upper"]
xb, yb = curves["berteaud2022_integral_spi"]
xi, yi = curves["iguaz2021_cxb_fPs1_noBG"]
axA.loglog((10**xl)*M_SUN_G, 10**yl, color="0.55", lw=1.3, ls="-", label="Leo T H$\\alpha$")
axA.loglog((10**xi)*M_SUN_G, 10**yi, color="#17becf", lw=1.4, ls=":", label="Iguaz+21 CXB (no BG)")
axA.loglog((10**xb)*M_SUN_G, 10**yb, color="black", lw=1.9, ls="-", label="Berteaud+22 SPI (Fig. 3)")
axA.loglog((10**x2e)*M_SUN_G, 10**y2e, color="#d62728", lw=1.6, ls="--", label="Tri II $2\\sigma$ Fig. E.1 ($\\to 10^{22}$ g)")
axA.loglog((10**x2)*M_SUN_G, 10**y2, color="#d62728", lw=2.3, ls="-", label="Tri II $2\\sigma$ Fig. 7 ($f\\leq 1$)")
axA.loglog((10**x2h)*M_SUN_G, 10**y2h, color="#2ca02c", lw=1.4, ls=":", label="Tri II $2\\sigma$ hold $f=1$ ($\\to 10^{20}$ g)")
axA.loglog([1e17, (10**x2[0])*M_SUN_G], [10**y2[0], 10**y2[0]], color="#d62728", lw=1.6, ls="-.")
axA.loglog((10**x3e)*M_SUN_G, 10**y3e, color="#1f77b4", lw=1.5, ls="--", label="Tri II $3\\sigma$ Fig. E.1 ($\\to 10^{22}$ g)")
axA.loglog((10**x3)*M_SUN_G, 10**y3, color="#1f77b4", lw=2.2, ls="-", label="Tri II $3\\sigma$ Fig. 7 ($f\\leq 1$)")
axA.loglog([1e17, (10**x3[0])*M_SUN_G], [10**y3[0], 10**y3[0]], color="#1f77b4", lw=1.6, ls="-.", label="Const. $10^{17}$–$10^{18}$ g ext.")
axA.axhline(1.0, color="k", lw=0.9, ls="--", alpha=0.6)
axA.axvline(2e-14 * M_SUN_G, color="orange", lw=1.0, ls="--", alpha=0.8)
axA.axvline(2e-15 * M_SUN_G, color="purple", lw=1.0, ls=":", alpha=0.8)
axA.text(2e-15 * M_SUN_G * 1.08, 19.0, "$2\\times10^{-15}\\,M_\\odot$", color="purple", fontsize=7.2, rotation=90, va="top")
axA.text(2e-14 * M_SUN_G * 1.08, 19.0, "$2\\times10^{-14}\\,M_\\odot$", color="#cc6600", fontsize=7.2, rotation=90, va="top")
axA.set_xlim(5e16, 1e22); axA.set_ylim(0.25, 30.0)
axA.set_xlabel("PBH mass $M$ [g]", fontsize=9.5)
axA.set_ylabel("Monochromatic $f_{\\max}(M)$", fontsize=9.5)
axA.set_title("(a) Tri II Curve Continuation Beyond Fig. 7", fontsize=9.8, fontweight="bold")
axA.legend(fontsize=6.6, loc="lower right", framealpha=0.92)
axA.grid(True, which="both", alpha=0.22)

# Panel B: f_max(sigma) at exact Mc = 2e-14 Msun for Tri II 2sigma
sig_f = np.arange(0.0, 2.2 + 1e-9, 0.01)
base_sh = ["BBN", "CMB", "EGR", "Voyager", "SUB", "Kepler", "EROS", "MACHO", "OGLEhc", "LIGOlens",
           "DynEff", "LSS", "PlIso", "LyIso", "Eridanus", "Segue1", "WB", "SNe", "xray", "Lya",
           "leane2026_leot_halpha_upper", "berteaud2022_integral_spi", "iguaz2021_cxb_fPs1_noBG",
           "mroz2024_cautun20_strict", "agius2024_cmb_pr_halo", "o4a_resolvable_mono"]
lm_pts = np.array([math.log10(2e-14), math.log10(2e-15)])
I_sh_pts = np.max(np.stack([ca.linear_integral_exact_endpoints(lm_pts, sig_f, curves[nm], n_u=801, n_sig=9.0) for nm in base_sh], axis=0), axis=0)
I_sh_q2 = np.sum(np.stack([ca.linear_integral_exact_endpoints(lm_pts, sig_f, curves[nm], n_u=801, n_sig=9.0)**2 for nm in base_sh], axis=0), axis=0)

specs_B = [
    ("Fig. 7 trunc ($\\leq 7.5\\times10^{19}$ g)", curves["esser2025_tri2_2sigma"], None, "#1f77b4", "-"),
    ("Hold $f=1$ to $10^{20}$ g", curves["tri2_2sig_hold1e20g"], None, "#2ca02c", "-."),
    ("Fig. E.1 to $10^{20}$ g", curves["tri2_2sig_figE1_1e20g"], None, "#ff7f0e", "--"),
    ("Fig. E.1 to $10^{22}$ g (full)", curves["tri2_2sig_figE1_1e22g"], None, "#d62728", "-"),
    ("Ext. $10^{17}$ g + Fig. E.1 ($10^{20}$ g)", curves["tri2_2sig_figE1_1e20g"], lm17, "#9467bd", ":"),
    ("Ext. $10^{17}$ g + Fig. E.1 ($10^{22}$ g)", curves["tri2_2sig_figE1_1e22g"], lm17, "#8c564b", "--"),
]
for lbl_s, cv_s, lo_s, col_s, ls_s in specs_B:
    It = ca.linear_integral_exact_endpoints(np.array([lm_pts[0]]), sig_f, cv_s, n_u=801, n_sig=9.0, extend_left_const=lo_s)[:, 0]
    fv = 1.0 / np.maximum(I_sh_pts[:, 0], It)
    axB.plot(sig_f, fv, color=col_s, ls=ls_s, lw=1.8, label=lbl_s)
axB.axhline(1.0, color="k", lw=1.0, ls="--", alpha=0.7)
axB.fill_between(sig_f, 1.0, 1.25, color="green", alpha=0.07)
axB.set_xlim(0.0, 2.2); axB.set_ylim(0.50, 1.18)
axB.set_xlabel("Log-normal width $\\sigma$", fontsize=9.5)
axB.set_ylabel("Maximal allowed $f_{\\rm PBH}$ (max rule)", fontsize=9.5)
axB.set_title("(b) Tri II $2\\sigma$ at $M_c = 2\\times10^{-14}\\,M_\\odot$", fontsize=9.8, fontweight="bold")
axB.legend(fontsize=7.0, loc="lower left", framealpha=0.92)
axB.grid(True, alpha=0.25)

# Panel C: f_max(sigma) at exact Mc = 2e-15 Msun for Tri II 3sigma
specs_C = [
    ("Fig. 7 trunc ($\\geq 10^{18}$ g, max)", curves["esser2025_tri2_3sigma"], None, "#1f77b4", "-", "max"),
    ("Hold $f=1$ to $10^{20}$ g (max)", curves["tri2_3sig_hold1e20g"], None, "#2ca02c", "-.", "max"),
    ("Fig. E.1 to $10^{22}$ g (max)", curves["tri2_3sig_figE1_1e22g"], None, "#ff7f0e", "--", "max"),
    ("Fig. E.1 to $10^{22}$ g (quad)", curves["tri2_3sig_figE1_1e22g"], None, "#ff7f0e", ":", "quad"),
    ("Ext. $10^{17}$ g, Fig. 7 trunc (max)", curves["esser2025_tri2_3sigma"], lm17, "#d62728", "-", "max"),
    ("Ext. $10^{17}$ g + Fig. E.1 ($10^{22}$ g)", curves["tri2_3sig_figE1_1e22g"], lm17, "#8c564b", "--", "max"),
]
for lbl_s, cv_s, lo_s, col_s, ls_s, rl_s in specs_C:
    It = ca.linear_integral_exact_endpoints(np.array([lm_pts[1]]), sig_f, cv_s, n_u=801, n_sig=9.0, extend_left_const=lo_s)[:, 0]
    if rl_s == "max":
        fv = 1.0 / np.maximum(I_sh_pts[:, 1], It)
    else:
        fv = 1.0 / np.sqrt(I_sh_q2[:, 1] + It**2)
    axC.plot(sig_f, fv, color=col_s, ls=ls_s, lw=1.8, label=lbl_s)
axC.axhline(1.0, color="k", lw=1.0, ls="--", alpha=0.7)
axC.fill_between(sig_f, 1.0, 1.25, color="green", alpha=0.07)
axC.set_xlim(0.0, 2.0); axC.set_ylim(0.55, 1.20)
axC.set_xlabel("Log-normal width $\\sigma$", fontsize=9.5)
axC.set_ylabel("Maximal allowed $f_{\\rm PBH}$", fontsize=9.5)
axC.set_title("(c) Tri II $3\\sigma$ Bridge Test at $M_c = 2\\times10^{-15}\\,M_\\odot$", fontsize=9.8, fontweight="bold")
axC.legend(fontsize=7.0, loc="lower left", framealpha=0.9)
axC.grid(True, alpha=0.25)

fig.tight_layout()
fig.savefig(FIGS / "tri2_edge_sensitivity.png", dpi=160)
plt.close(fig)

# 4c. Figure 4: Evaporation-edge photon limits & low-mass region sensitivity (3 panels)
fig, (axE1, axE2, axE3) = plt.subplots(1, 3, figsize=(14.6, 4.5))
# Panel (a): Monochromatic evaporation curves across [1e16, 1e18] g
for k_cv, lbl_cv, col_cv, ls_cv, lw_cv in [
    ("EGR", "EGR (pre-2026)", "0.65", ":", 1.3),
    ("leane2026_leot_halpha_upper", "Leo T H$\\alpha$ (2612.19331)", "#7f7f7f", "-", 1.6),
    ("laha2020_integral", "Laha+20 SPI (no BG)", "#2ca02c", "-.", 1.4),
    ("iguaz2021_cxb_fPs1_noBG", "Iguaz+21 v2 CXB ($f_{\\rm Ps}=1$, no BG)", "#17becf", "--", 1.8),
    ("berteaud2022_integral_spi", "Berteaud+22 SPI Fig. 3 ($f\\leq 1$)", "black", "-", 2.3),
    ("berteaud2022_integral_spi_unclipped", "Berteaud+22 unclipped ($f\\leq 1.50$)", "black", ":", 1.5),
]:
    xc, yc = curves[k_cv]
    axE1.loglog((10**xc)*M_SUN_G, 10**yc, color=col_cv, ls=ls_cv, lw=lw_cv, label=lbl_cv)
# Overlay exact Regge-Wheeler physical Wien continuation above 5.615e17 g
lm_w, lf_w = npz["lm_b22_wien"], npz["lf_b22_wien"]
m_wext = (10**lm_w)*M_SUN_G >= 5.6e17
axE1.loglog((10**lm_w[m_wext])*M_SUN_G, 10**lf_w[m_wext], color="#9467bd", ls="-.", lw=1.6, label="SPI RW Wien cont. ($>5.6\\times10^{17}$ g)")
# Shade +/- 30% local DM density systematic band on Berteaud+22
xbu, ybu = curves["berteaud2022_integral_spi_unclipped"]
axE1.fill_between((10**xbu)*M_SUN_G, 0.70*(10**ybu), 1.30*(10**ybu), color="black", alpha=0.12, label="SPI $\\pm 30\\%$ $\\rho_{\\rm DM}$ sys.")
axE1.axhline(1.0, color="k", lw=0.9, ls="--", alpha=0.6)
axE1.axvline(4e-17 * M_SUN_G, color="tab:blue", lw=0.9, ls="--", alpha=0.75)
axE1.axvline(1e-16 * M_SUN_G, color="#d62728", lw=1.0, ls=":", alpha=0.85)
axE1.axvline(4.277e17, color="black", lw=0.9, ls="-.", alpha=0.55)
axE1.text(4e-17 * M_SUN_G * 0.94, 9.5, "$4\\times10^{-17}\\,M_\\odot$", color="tab:blue", fontsize=6.8, rotation=90, va="top", ha="right")
axE1.text(1e-16 * M_SUN_G * 0.94, 9.5, "$10^{-16}\\,M_\\odot$", color="#d62728", fontsize=6.8, rotation=90, va="top", ha="right")
axE1.text(4.277e17 * 0.94, 9.5, "$2.15\\times10^{-16}\\,M_\\odot$", color="black", fontsize=6.8, rotation=90, va="top", ha="right")
axE1.set_xlim(1.5e16, 1.3e18); axE1.set_ylim(1e-3, 12.0)
axE1.set_xlabel("PBH mass $M$ [g]", fontsize=9.5)
axE1.set_ylabel("Monochromatic $f_{\\max}(M)$", fontsize=9.5)
axE1.set_title("(a) Evaporation-Edge Photon Limits", fontsize=9.8, fontweight="bold")
axE1.legend(fontsize=6.4, loc="lower right", framealpha=0.94)
axE1.grid(True, which="both", alpha=0.22)

# Panel (b): Zoom on low-mass Island 1 of Axis A = Tri II 2sigma
fm_zoom = np.clip(npz["fmax_A2"], 1e-3, 1.0)
axE2.pcolormesh(lm_ast, sig_ast, fm_zoom, shading="auto", norm=LogNorm(vmin=1e-3, vmax=1.0), cmap="viridis")
axE2.contour(lm_ast, sig_ast, npz["fmax_A2_leot_only"], levels=[1.0], colors=["#ff88ff"], linewidths=1.5, linestyles=":")
axE2.contour(lm_ast, sig_ast, npz["fmax_A2_noBG_iguaz21"], levels=[1.0], colors=["#00e5ff"], linewidths=1.5, linestyles="-.")
axE2.contour(lm_ast, sig_ast, npz["fmax_A2"], levels=[1.0], colors=["white"], linewidths=2.1, linestyles="-")
axE2.contour(lm_ast, sig_ast, npz["fmax_A2_spi_unclipped"], levels=[1.0], colors=["#ffaa00"], linewidths=1.4, linestyles="--")
axE2.axvline(-16.0, color="#ff4444", ls=":", lw=1.1)
axE2.set_xlim(-16.6, -15.1); axE2.set_ylim(0.0, 1.35)
axE2.set_xlabel("$\\log_{10}(M_c/M_\\odot)$", fontsize=9.5)
axE2.set_ylabel("Log-normal width $\\sigma$", fontsize=9.5)
axE2.set_title("(b) Tri II $2\\sigma$ Low-Mass Island Shrinkage", fontsize=9.8, fontweight="bold")
def _lo_area(arr):
    return float(((arr >= 1.0) & (lm_ast[None, :] < -15.2)).sum() * 0.02 * 0.025)
hE2 = [
    Line2D([0], [0], color="#ff88ff", lw=1.5, ls=":", label=f"Leo T only (area {_lo_area(npz['fmax_A2_leot_only']):.3f})"),
    Line2D([0], [0], color="#00e5ff", lw=1.5, ls="-.", label=f"+Iguaz+21 no-BG ({_lo_area(npz['fmax_A2_noBG_iguaz21']):.3f})"),
    Line2D([0], [0], color="white", lw=2.1, ls="-", label=f"+Berteaud+22 Fig. 3 ({_lo_area(npz['fmax_A2']):.3f})"),
    Line2D([0], [0], color="#ffaa00", lw=1.4, ls="--", label=f"+SPI unclipped $f\\leq 1.5$ ({_lo_area(npz['fmax_A2_spi_unclipped']):.3f})"),
]
axE2.legend(handles=hE2, loc="upper left", fontsize=6.7, framealpha=0.90, facecolor="#1a1a2e", labelcolor="white")

# Panel (c): f_max(sigma) at exact Mc = 1e-16 Msun across evaporation baselines
sig_e = np.arange(0.0, 1.6 + 1e-9, 0.01)
lm_1e16 = np.array([-16.0])
sh_base_leot = ["BBN", "CMB", "EGR", "Voyager", "SUB", "Kepler", "EROS", "MACHO", "OGLEhc", "LIGOlens",
                "DynEff", "LSS", "PlIso", "LyIso", "Eridanus", "Segue1", "WB", "SNe", "xray", "Lya",
                "leane2026_leot_halpha_upper", "mroz2024_cautun20_strict", "agius2024_cmb_pr_halo", "o4a_resolvable_mono"]
I_leot_16 = np.max(np.stack([ca.linear_integral_exact_endpoints(lm_1e16, sig_e, curves[nm], n_u=801, n_sig=9.0)[:, 0] for nm in sh_base_leot], axis=0), axis=0)
for lbl_c, adds_c, col_c, ls_c in [
    ("Leo T H$\\alpha$ only (prior)", [], "#7f7f7f", ":"),
    ("+Iguaz+21 v2 CXB (no BG)", ["iguaz2021_cxb_fPs1_noBG"], "#17becf", "-."),
    ("+Berteaud+22 SPI (+30% looser $\\rho_{\\rm DM}$)", ["berteaud2022_spi_lo30pct", "iguaz2021_cxb_fPs1_noBG"], "#ff7f0e", "--"),
    ("+Berteaud+22 SPI Fig. 3 (primary)", ["berteaud2022_integral_spi", "iguaz2021_cxb_fPs1_noBG"], "black", "-"),
    ("+Berteaud+22 SPI (-30% tighter $\\rho_{\\rm DM}$)", ["berteaud2022_spi_hi30pct", "iguaz2021_cxb_fPs1_noBG"], "#d62728", ":"),
]:
    I_tot = I_leot_16.copy()
    for a_nm in adds_c:
        I_tot = np.maximum(I_tot, ca.linear_integral_exact_endpoints(lm_1e16, sig_e, curves[a_nm], n_u=801, n_sig=9.0)[:, 0])
    with np.errstate(divide="ignore"):
        fv = np.where(I_tot > 0, 1.0 / I_tot, np.inf)
    axE3.semilogy(sig_e, np.clip(fv, 1e-4, 10.0), color=col_c, ls=ls_c, lw=1.9, label=lbl_c)
axE3.semilogy(npz["sig_16_fine"], np.clip(npz["fmax_Mc1e16_22bin_fine"], 1e-4, 10.0), color="#9467bd", ls="-.", lw=1.8, label="+SPI 22-bin $\\chi^2$ (Minkowski)")
axE3.axhline(1.0, color="k", lw=1.0, ls="--", alpha=0.7)
axE3.fill_between(sig_e, 1.0, 10.0, color="green", alpha=0.07)
axE3.set_xlim(0.0, 1.6); axE3.set_ylim(2e-3, 5.0)
axE3.set_xlabel("Log-normal width $\\sigma$", fontsize=9.5)
axE3.set_ylabel("Maximal allowed $f_{\\rm PBH}$ (max rule)", fontsize=9.5)
axE3.set_title("(c) $M_c = 10^{-16}\\,M_\\odot$ Exclusion Across $\\sigma$", fontsize=9.8, fontweight="bold")
axE3.legend(fontsize=6.6, loc="lower left", framealpha=0.92)
axE3.grid(True, which="both", alpha=0.22)

fig.tight_layout()
fig.savefig(FIGS / "evaporation_edge_sensitivity.png", dpi=160)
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
ax1.set_xlabel("Monochromatic mass $M_c\\;[M_\\odot]$ ($\\sigma=0$)", fontsize=10)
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
