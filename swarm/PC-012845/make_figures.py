#!/usr/bin/env python3
"""Generate 4 publication-grade figures for PC-012845 solution.md."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "legend.fontsize": 8.5,
    "figure.dpi": 180,
    "savefig.bbox": "tight",
})

cb = json.load(open("submission/PC-012845/causal_bounds.json"))
ps = json.load(open("submission/PC-012845/phase_and_scaling.json"))
pe = json.load(open("submission/PC-012845/phase_envelope_fixed.json"))
vc = json.load(open("submission/PC-012845/verified_champions.json"))
o1 = json.load(open("submission/PC-012845/opt_1d_results.json"))
cc = json.load(open("submission/PC-012845/champions_and_cloud.json"))

# --- Figure 1: DBP vs h/lambda_0 against Tucker, Miller, 2pi, bare slab, 1D AR/GRIN ---
fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6), sharey=False)
hs = np.linspace(0.05, 1.0, 200)
for ax, n_max, title in [(axes[0], 3.5, r"Silicon ($n_{\max}=3.5$, telecom)"),
                         (axes[1], 2.4, r"$\mathrm{TiO_2}$ / GaN ($n_{\max}=2.4$, visible)")]:
    tk = 2 * np.pi * hs * (n_max - 1)
    ml = (np.pi / np.sqrt(3)) * hs * (n_max**2 - 1)
    bare = 0.7893 if n_max == 3.5 else 0.7965
    ax.plot(hs, ml, "k-", lw=2.0, label=r"Miller 1D: $\frac{\pi}{\sqrt{3}}\frac{h}{\lambda_0}(n_{\max}^2-1)$")
    ax.plot(hs, tk, "k--", lw=1.8, label=r"Tucker waveguide: $2\pi\frac{h}{\lambda_0}(n_{\max}-1)$")
    ax.axhline(2 * np.pi, color="#777777", ls=":", lw=1.4, label=r"$2\pi$ (1 ideal Huygens pair)")
    ax.axhline(1.5734, color="#aa66cc", ls="-.", lw=1.2, label=r"$C_1(0.10)=1.573$ (1 pair, $\pm 10\%$)")
    ax.axhline(bare, color="#999999", ls="--", lw=1.1, label=f"Bare uniform slab ({bare:.2f} rad)")

    # 1D AR-coated & 1D GRIN (strictly h_resc < 1.0)
    ar_pts = [r for r in vc["ar_coated_baselines"] if r["n_max"] == n_max and r["h_resc"] < 1.0]
    if ar_pts:
        ax.scatter([r["h_resc"] for r in ar_pts], [r["dbp_ex"] for r in ar_pts],
                   marker="s", s=45, color="#4daf4a", zorder=4, label=r"1D QW-AR slab ($\Delta\omega/\omega_0\sim 0.7$–$1.0$)")
    g1_pts = [r for r in o1["verified_best"] if r["n_max"] == n_max and r["h_rescaled"] < 1.0]
    if g1_pts:
        ax.scatter([r["h_rescaled"] for r in g1_pts], [r["dbp_ex_6401"] for r in g1_pts],
                   marker="^", s=55, color="#1b7837", zorder=4, label=r"1D opt. GRIN/bin ($\Delta\omega/\omega_0\sim 0.5$–$0.9$)")

    # 2D binary grating champions
    v_tm = [r for r in vc["verified"] if r["n_max"] == n_max and r["pol"] == "TM"]
    v_te = [r for r in vc["verified"] if r["n_max"] == n_max and r["pol"] == "TE"]
    if v_tm:
        ax.scatter([r["h"] for r in v_tm], [r["final_dbp_ex"] for r in v_tm],
                   marker="o", s=95, color="#d62728", edgecolor="k", lw=0.7, zorder=6, label="2D binary grating (TM, conv.)")
        for r in v_tm:
            lbl = f"{r['label'].replace('Si_','')}\n({r['final_dbp_ex']:.2f})"
            dx = 0.02; dy = -1.6 if r["h"] > 0.8 else 0.7
            if "ch" in r["label"]:
                ax.annotate(lbl, (r["h"], r["final_dbp_ex"]), xytext=(r["h"] - 0.16, r["final_dbp_ex"] + 1.0),
                            fontsize=7.3, color="#a01010", fontweight="bold")
            elif "sh0" in r["label"]:
                pass
            else:
                ax.annotate(lbl, (r["h"], r["final_dbp_ex"]), xytext=(r["h"] + 0.02, r["final_dbp_ex"] + 0.5),
                            fontsize=7.3, color="#a01010", fontweight="bold")
    if v_te:
        ax.scatter([r["h"] for r in v_te], [r["final_dbp_ex"] for r in v_te],
                   marker="D", s=75, color="#1f77b4", edgecolor="k", lw=0.7, zorder=5, label="2D binary grating (TE, conv.)")
        for r in v_te:
            lbl = f"{r['label'].replace('Si_','').replace('TiO2_','')}\n({r['final_dbp_ex']:.2f})"
            ox = -0.15 if r["h"] > 0.8 else 0.015
            oy = 0.7 if r["K"] == 1 else -1.5
            if "53" in r["label"]:
                oy = -1.5; ox = -0.02
            if "thin" in r["label"]:
                oy = -1.6; ox = 0.02
            ax.annotate(lbl, (r["h"], r["final_dbp_ex"]), xytext=(r["h"] + ox, r["final_dbp_ex"] + oy),
                        fontsize=7.0, color="#104e8b")

    ax.set_xlabel(r"Total thickness $h / \lambda_0$")
    ax.set_ylabel(r"Excess DBP $(\tau_{\mathrm{av}} - h/c)\Delta\omega$ (rad)")
    ax.set_title(title)
    ax.set_xlim(0.05, 1.02)
    ax.set_ylim(0, 21.5 if n_max == 3.5 else 10.0)
    ax.grid(True, alpha=0.25)

axes[0].legend(loc="upper left", fontsize=7.0, framealpha=0.92)
axes[1].legend(loc="upper left", fontsize=7.0, framealpha=0.92)
fig.suptitle(r"Usable Delay–Bandwidth Product ($|t|^2 \geq 0.80$, $|\tau-\tau_{\mathrm{av}}|\leq 0.10\,\tau_{\mathrm{av}}$, $h<\lambda_0$)", y=1.01)
fig.savefig("submission/PC-012845/fig1_dbp_vs_thickness.png")
plt.close(fig)

# --- Figure 2: Champion Spectra (T, group delay tau) for Si_TM_K1, Si_TM_K2_ch, Si_TE_K2, TiO2_TE_K1 ---
show_names = ["Si_TM_K1", "Si_TM_K2_ch", "Si_TE_K2_ch" if any(r["label"] == "Si_TE_K2_ch" for r in vc["verified"]) else "Si_TE_K2", "TiO2_TE_K1"]
picks = [next(r for r in vc["verified"] if r["label"] == nm) for nm in show_names if any(r["label"] == nm for r in vc["verified"])]
fig, axes = plt.subplots(2, len(picks), figsize=(3.6 * len(picks), 5.6), sharex="col")
for col, r in enumerate(picks):
    sp = r["spectrum_plot"]
    f = np.array(sp["f"]); T = np.array(sp["T"]); tau = np.array(sp["tau"])
    f1, f2 = r["f1"], r["f2"]
    tav = r["tau_av_ex"] + r["h"]
    # Top row: power transmission |t|^2
    ax = axes[0, col]
    ax.axvspan(f1, f2, color="#d9edf7", alpha=0.55)
    ax.plot(f, T, color="#1f77b4", lw=1.6)
    ax.axhline(0.80, color="#d62728", ls="--", lw=1.0, label="0.80")
    ax.set_ylim(0.25, 1.04)
    ax.set_title(f"{r['label']} ({r['pol']}, $h={r['h']:.3f}\\lambda_0$)\nDBP={r['final_dbp_ex']:.2f} rad, $T_{{\\min}}={r['final_T_min']:.3f}$", fontsize=9.0)
    if col == 0: ax.set_ylabel(r"Transmission $|t|^2$")
    ax.grid(True, alpha=0.25)

    # Bottom row: group delay tau (c=1, lam0=1)
    ax2 = axes[1, col]
    ax2.axvspan(f1, f2, color="#d9edf7", alpha=0.55)
    ax2.plot(f, tau, color="#d62728", lw=1.6, label=r"$\tau(\omega)$")
    ax2.axhline(tav, color="k", ls="-", lw=0.9, label=r"$\tau_{\mathrm{av}}$")
    ax2.axhline(0.9 * tav, color="k", ls=":", lw=0.9)
    ax2.axhline(1.1 * tav, color="k", ls=":", lw=0.9)
    ax2.set_ylim(max(0.0, 0.55 * tav), 1.45 * tav)
    ax2.set_xlabel(r"Normalized freq. $\omega / \omega_0$")
    if col == 0: ax2.set_ylabel(r"Group delay $\tau c / \lambda_0$")
    ax2.grid(True, alpha=0.25)
    # Mark in-band QNMs on top axis of bottom plot
    for q in r["qnm_poles"]:
        if q["in_band"]:
            ax2.axvline(q["f_re"], color="#2ca02c", ls="--", lw=0.7, alpha=0.7)

fig.suptitle(r"Converged Full-Wave Spectra ($M=40$) & In-Band QNM Frequencies (green dashed)", y=1.01)
fig.savefig("submission/PC-012845/fig2_champion_spectra.png")
plt.close(fig)

# --- Figure 3: Growth with Number of Overlapping Resonances (Theory + Full-Wave 2D) ---
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.5))
D_arr = np.array([r["D_poles"] for r in cb["universal_D_pole"]], dtype=float)
B_arr = np.array([r["bound_rad"] for r in cb["universal_D_pole"]], dtype=float)
ax1.plot(D_arr, np.pi * D_arr, "k--", lw=1.3, label=r"Phase budget $\pi D$ ($=2\pi N_{\mathrm{pair}}$)")
ax1.plot(D_arr, B_arr, "k-", lw=2.0, label=r"Universal $D$-pole bound $B_D(0.10)$")
stag_r = cb["staggered"]["reflection"]
stag_t = cb["staggered"]["transmission"]
ax1.plot([2 * r["N_pairs"] for r in stag_r], [r["dbp"] for r in stag_r], "s-", color="#d62728", ms=5,
         label=r"Staggered $z$-sym, refl. bg ($|t|^2\!\geq\!0.80$)")
ax1.plot([2 * r["N_pairs"] for r in stag_t], [r["dbp"] for r in stag_t], "^-", color="#ff7f0e", ms=5,
         label=r"Staggered $z$-sym, trans. bg ($|t|^2\!\geq\!0.80$)")
ap_N = cb["allpass_N"]
ax1.plot([2 * r["N"] for r in ap_N if r["N"] <= 10], [r["dbp"] for r in ap_N if r["N"] <= 10], "o-", color="#1f77b4", ms=5,
         label=r"Degenerate $N$-pair all-pass $C_N(0.10)$ ($|t|\!=\!1$)")
# Plot full-wave 2D RCWA champions at their extracted total-window QNM counts (mark in-band vs window)!
for r in vc["verified"]:
    D_in = r["qnm_in_band"]
    D_win = r["qnm_total_window"]
    if D_win > 0:
        ax1.scatter([D_in], [r["final_dbp_ex"]], marker="*", s=130, color="#2ca02c", edgecolor="k", lw=0.5, zorder=6)
ax1.scatter([], [], marker="*", s=130, color="#2ca02c", edgecolor="k", lw=0.5, label=r"2D RCWA designs (vs. in-band QNMs)")
ax1.set_xlim(0, 12.5)
ax1.set_ylim(0, 38)
ax1.set_xlabel(r"Number of QNMs / poles $D$ ($=2N_{\mathrm{pair}}$)")
ax1.set_ylabel(r"Excess DBP $(\tau_{\mathrm{av}} - h/c)\Delta\omega$ (rad)")
ax1.set_title(r"DBP vs. Resonance Count ($\rho=0.10$)")
ax1.legend(loc="upper left", fontsize=7.5)
ax1.grid(True, alpha=0.25)

# Right panel: logarithmic deficit 2*pi*N - C_N(0.10) vs Poisson-comb prediction
Ns = np.array([r["N"] for r in ps["allpass_scaling"]], dtype=float)
defs = np.array([r["deficit"] for r in ps["allpass_scaling"]], dtype=float)
pdefs = np.array([r["poisson_deficit"] for r in ps["allpass_scaling"]], dtype=float)
c1 = ps["log_fit_Nge4"]["c1"]; c0 = ps["log_fit_Nge4"]["c0"]
psl = ps["log_fit_Nge4"]["poisson_slope"]
ax2.plot(Ns, defs, "o", color="#1f77b4", ms=6, label=r"Exact opt. deficit $2\pi N - C_N(0.10)$")
n_line = np.linspace(4, 28, 100)
ax2.plot(n_line, c1 * np.log(n_line) + c0, "r-", lw=1.6, label=rf"Fit ($N\!\geq\!4$): ${c1:.2f}\ln N + {c0:.2f}$")
ax2.plot(Ns, pdefs, "k--", lw=1.4, label=rf"Uniform comb (slope ${psl:.2f}$)")
ax2.set_xscale("log")
ax2.set_xlabel(r"Number of Huygens pairs $N$ (log scale)")
ax2.set_ylabel(r"Phase-budget deficit $2\pi N - C_N(0.10)$ (rad)")
ax2.set_title(r"Logarithmic Deficit Scaling ($N=1\ldots 28$)")
ax2.legend(loc="upper left", fontsize=8.0)
ax2.grid(True, which="both", alpha=0.25)
fig.savefig("submission/PC-012845/fig3_scaling_with_N.png")
plt.close(fig)

# --- Figure 4: Transmission-Phase Availability at Fixed Delay (Analytic N=1..4 + Full-Wave 2D Cloud) ---
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.5))
colors_N = {"N1": "#9467bd", "N2": "#1f77b4", "N3": "#ff7f0e", "N4": "#d62728"}
for key, lbl in [("N1", r"$N=1$ pair (exact)"), ("N2", r"$N=2$ pairs"), ("N3", r"$N=3$ pairs"), ("N4", r"$N=4$ pairs")]:
    pts = pe[key]
    ph = np.array([q["phi_rad"] for q in pts]) / np.pi
    db = np.array([q["max_dbp"] for q in pts])
    idx = np.argsort(ph)
    ax1.plot(ph[idx], db[idx], lw=1.8, color=colors_N[key], label=lbl)
ax1.axhline(1.5734, color="#9467bd", ls=":", lw=0.9, alpha=0.7)
ax1.axhline(6.2881, color="#1f77b4", ls=":", lw=0.9, alpha=0.7)
ax1.axhline(11.7132, color="#ff7f0e", ls=":", lw=0.9, alpha=0.7)
ax1.set_xlabel(r"Center transmission phase $(\phi(\omega_0)-k_0 h)/\pi \;\mathrm{mod}\; 2$")
ax1.set_ylabel(r"Max achievable DBP (rad) at $\rho=0.10$")
ax1.set_title(r"Analytic $N$-Pair All-Pass Phase–Delay Envelope")
ax1.set_xlim(0, 2)
ax1.set_ylim(0, 18.5)
ax1.legend(loc="upper right", fontsize=8.0)
ax1.grid(True, alpha=0.25)

# Right panel: full-wave 2D Si phase cloud
fams = [("Si_TM_K1", "#d62728", "o"), ("Si_TM_K2", "#8c0000", "s"),
        ("Si_TE_K1", "#1f77b4", "^"), ("Si_TE_K2", "#0b3d91", "D")]
for fam, col, mk in fams:
    pts = [q for q in cc["phase_cloud"] if q["family"] == fam]
    if pts:
        ax2.scatter([q["phi_center_rad"] / np.pi for q in pts], [q["dbp_ex"] for q in pts],
                    c=col, marker=mk, s=28, alpha=0.8, label=f"{fam} ({len(pts)})")
ax2.set_xlabel(r"Center transmission phase $\phi(\omega_0)/\pi \;\mathrm{mod}\; 2$")
ax2.set_ylabel(r"Achieved excess DBP (rad)")
ax2.set_title(r"Full-Wave 2D Si Families ($n_{\max}=3.5$, $h<\lambda_0$)")
ax2.set_xlim(0, 2)
ax2.set_ylim(0, 8.0)
ax2.legend(loc="upper right", fontsize=8.0)
ax2.grid(True, alpha=0.25)
fig.savefig("submission/PC-012845/fig4_phase_delay_map.png")
plt.close(fig)

print("Generated all 4 figures in submission/PC-012845/.")
