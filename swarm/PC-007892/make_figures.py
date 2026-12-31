#!/usr/bin/env python3
"""Generate clean summary figures for PC-007892 from data/results.json."""
from __future__ import annotations

import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(HERE, "data", "results.json")) as _f:
    DATA = json.load(_f)
FIG_DIR = os.path.join(HERE, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({
    "font.size": 9.5, "axes.labelsize": 10, "axes.titlesize": 10.5,
    "legend.fontsize": 8, "figure.dpi": 150, "savefig.bbox": "tight",
})

# Figure 1: Benchmarks vs Arnold+21 (guide-field scan) and Da+26 (time-varying Bg hot onset)
fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.6))

a21 = DATA["benchmarks"]["arnold2021_comparison"]
bg = [r["Bg_B0"] for r in a21]

ax = axes[0, 0]
ax.plot(bg, [r["A21_delta_p"] for r in a21], "ko-", lw=1.6, label="Arnold+21 Fig. 3(a) (digitized)")
ax.plot(bg, [r["model_th_delta_p"] for r in a21], "r--", lw=1.5, label=r"Arnold+21 Eq. (3) recovered: $1 + 2.2(1+2b_g^2)$")
ax.plot(bg, [r["model_2d_nusc8_p"] for r in a21], "b-s", ms=4, lw=1.3, label=r"2D FP ($\nu_{\rm sc}\tau_{\rm esc}=8$)")
ax.set_xlabel(r"$B_g / B_0$"); ax.set_ylabel(r"Power-law index $\delta'$")
ax.set_title("(a) Spectral index vs. guide field ($\\beta=0.25$)")
ax.grid(True, alpha=0.3); ax.legend(fontsize=7.3)

ax = axes[0, 1]
ax.plot(bg, [r["A21_f_nt_gain_derived_pct"] for r in a21], "ks--", ms=4, lw=1.4, alpha=0.85, label=r"Arnold+21 derived gain $f_{\rm nt,gain}$")
ax.plot(bg, [r["model_th_f_nt_gain_pinned_pct"] for r in a21], "m-^", ms=4, lw=1.4, label=r"1D exact ($g/2.2$), pinned gain $f_{\rm nt,gain}^{\rm pin}$")
ax.plot(bg, [r["A21_E_nt_pct"] for r in a21], "ko-", lw=1.6, label=r"Arnold+21 Fig. 4(c) total $f_{\rm nt,E}$")
ax.plot(bg, [r["model_th_f_nt_E_pinned_pct"] for r in a21], "r--", lw=1.3, label=r"1D exact ($g/2.2$), pinned total $f_{\rm nt,E}^{\rm pin}$")
ax.plot(bg, [r["model_th_f_nt_E_A21_pct"] for r in a21], "g:", lw=1.3, label=r"1D exact free dual $M+\kappa$ total")
ax.plot(bg, [r["single_kappa_renorm_pct"] for r in a21], "c-.", lw=1.2, label=r"Single-$\kappa$ $3/(2\kappa)$ (Luo+26 def.)")
ax.set_xlabel(r"$B_g / B_0$"); ax.set_ylabel("Nonthermal fraction (%)")
ax.set_title(r"(b) Gain ($f_{\rm nt,gain}$) & total ($f_{\rm nt,E}$) partitions")
ax.set_ylim(-2, 98); ax.grid(True, alpha=0.3); ax.legend(loc="upper right", fontsize=6.7)

ax = axes[1, 0]
ax.plot(bg, [r["A21_W_tot"] for r in a21], "ko-", lw=1.6, label=r"Arnold+21 $\langle W\rangle_{\rm tot}$")
ax.plot(bg, [r["A21_W_th"] for r in a21], "k^--", ms=4, lw=1.0, alpha=0.7, label=r"Arnold+21 $\langle W\rangle_{\rm th}$")
ax.plot(bg, [r["model_dp_W_tot"] for r in a21], "rs-", ms=4, lw=1.3, label=r"1D exact $\langle W\rangle = W_{\rm th}/(1-\Lambda)$ ($\delta'$ fixed)")
ax.plot(bg, [r["model_th_W_tot"] for r in a21], "b--", lw=1.3, label=r"1D $g(b_g)/2.2$, flat $W_{\rm inj}=0.145$")
ax.axhline(0.09375, color="gray", ls=":", lw=1.0, label=r"Initial $\frac{3}{2}T_{e0}=0.09375$")
ax.set_xlabel(r"$B_g / B_0$"); ax.set_ylabel(r"$\langle W\rangle / (m_i C_{A0}^2)$")
ax.set_title("(c) Mean electron energy per particle")
ax.grid(True, alpha=0.3); ax.legend(fontsize=7.3)

ax = axes[1, 1]
da_dig = [r for r in DATA["benchmarks"]["da2026_comparison"]["digitized_fig4"] if r["Te"] is not None]
ax.plot([r["t"] for r in da_dig], [r["Te"] for r in da_dig], "ko", ms=5, label=r"Da+26 Fig. 4(a) $T_e$ (digitized)")
da_hom = DATA["benchmarks"]["da2026_comparison"]["runs"]["homogeneous_closed_box"]["snapshots"]
da_2z = DATA["benchmarks"]["da2026_comparison"]["runs"]["two_zone_pure_fermi"]["snapshots"]
da_tr = DATA["benchmarks"]["da2026_comparison"]["runs"]["two_zone_ambipolar_trap"]["snapshots"]
ax.plot([r["t"] for r in da_hom], [r["Te"] for r in da_hom], "g--", lw=1.3, label=r"1-zone closed box ($f_{\rm nt}\equiv 0$)")
ax.plot([r["t"] for r in da_2z], [r["Te"] for r in da_2z], "r-s", ms=4, lw=1.4, label=r"2-zone exact continuum (pure Fermi)")
ax.plot([r["t"] for r in da_tr], [r["Te"] for r in da_tr], "b-^", ms=4, lw=1.3, label=r"2-zone exact + ambipolar $E_\parallel$ trap")
ax.axvline(14.5, color="gray", ls=":", lw=1.0, label=r"$B_g/B_x: 0.70\to 0.16$")
ax.set_xlabel(r"$t / \tau_A$"); ax.set_ylabel(r"$T_e / (m_i C_{A0}^2)$")
ax.set_title("(d) Da+26 hot-onset transition (2-zone vs 1-zone)")
ax.grid(True, alpha=0.3); ax.legend(fontsize=7.2, loc="upper left")

fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, "fig1_benchmarks.png"))
plt.close(fig)

# Figure 2: (beta_e, Bg/B0) firehose-capped phase maps: headline energy-gain partition, total-energy fraction, & Fermi gain share
pm_fh = DATA["phase_maps"]["beta_bg_firehose_steady"]
betas = sorted({r["beta_e"] for r in pm_fh})
bgs = sorted({r["Bg_B0"] for r in pm_fh})
Z_gain = np.zeros((len(betas), len(bgs)))
Z_pin = np.zeros((len(betas), len(bgs)))
Z_ch = np.zeros((len(betas), len(bgs)))
lut_fh = {(r["beta_e"], r["Bg_B0"]): r for r in pm_fh}
for i, be in enumerate(betas):
    for j, b in enumerate(bgs):
        Z_gain[i, j] = lut_fh[(be, b)]["f_nt_gain_pinned_pct"]
        Z_pin[i, j] = lut_fh[(be, b)]["f_nt_E_pinned_pct"]
        Z_ch[i, j] = lut_fh[(be, b)]["fermi_share_gain_pct"]

# Exact firehose activation boundary beta_e_crit(bg) for dW_cap = 0.25*(1+bg^2), dW_dir = 0.05, tau_r/tau_esc0 = 2.2
bg_line = np.linspace(0.0, 1.05, 100)
be_crit_line = (4.0 / 3.0) * (0.25 * (1.0 + bg_line**2) * (2.2 * (1.0 + 2.0 * bg_line**2) - 1.0) - 0.05)
mask_crit = (be_crit_line >= min(betas)) & (be_crit_line <= max(betas) * 1.15)

fig, axes = plt.subplots(1, 3, figsize=(13.4, 4.1))
for ax, Z, title, cmap, vmax, thr in [
    (axes[0], Z_gain, r"(a) Exact capped gain $f_{\rm nt,gain}^{\rm pin}$ (%)", "viridis", 80, 40),
    (axes[1], Z_pin, r"(b) Exact capped total $f_{\rm nt,E}^{\rm pin}$ (%)", "plasma", 55, 28),
    (axes[2], Z_ch, r"(c) Exact capped Fermi share $\Delta E_{\rm Fermi}/\Delta E_{\rm tot}$ (%)", "magma", 100, 50),
]:
    im = ax.pcolormesh(bgs, np.log10(betas), Z, shading="nearest", cmap=cmap, vmin=0, vmax=vmax)
    ax.plot(bg_line[mask_crit], np.log10(be_crit_line[mask_crit]), "w--", lw=1.6,
            label=r"Firehose threshold $\beta_{e,\rm crit}(b_g)$ (capped above)")
    ax.set_yticks(np.log10(betas))
    ax.set_yticklabels([f"{b:g}" for b in betas])
    ax.set_xlabel(r"$B_g / B_0$")
    ax.set_ylabel(r"$\beta_e$")
    ax.set_title(title)
    fig.colorbar(im, ax=ax, shrink=0.88)
    for i in range(len(betas)):
        for j in range(len(bgs)):
            ax.text(bgs[j], np.log10(betas[i]), f"{Z[i,j]:.0f}", ha="center", va="center",
                    fontsize=6.6, color="white" if Z[i, j] < thr else "black")

handles, labels = axes[0].get_legend_handles_labels()
fig.legend(handles, labels, loc="lower center", ncol=1, fontsize=8.5,
           facecolor="#333333", edgecolor="none", labelcolor="white", bbox_to_anchor=(0.5, -0.02))
fig.tight_layout(rect=[0, 0.05, 1, 1])
fig.savefig(os.path.join(FIG_DIR, "fig2_phase_maps.png"))
plt.close(fig)

# Figure 3: Post-release Coulomb thermalization, 2D anisotropic-to-isotropic bridge, and convergence
fig, axes = plt.subplots(1, 3, figsize=(13.0, 3.7))

ax = axes[0]
pr = DATA["phase_maps"]["post_release_thermalization"]["snapshots"]
iso = DATA["phase_maps"]["isolated_self_thermalization"]["snapshots"]
tt = [r["nu_c_t_prop"] for r in pr]
ax.semilogx([max(t, 0.2) for t in tt], [r["coll_heat_share_of_src_gain_pct"] for r in pr], "r-o", ms=4, label="Bath: coll. heat (% src gain)")
ax.semilogx([max(t, 0.2) for t in tt], [r["direct_heat_share_of_src_gain_pct"] for r in pr], "k--", label="Direct bulk heat (% src gain)")
ax.semilogx([max(t, 0.2) for t in tt], [r["remaining_tail_gain_pinned_of_src_gain_pct"] for r in pr], "m-d", ms=4, label=r"Bath: pinned tail gain (% src)")
ax.semilogx([max(t, 0.2) for t in tt], [r["remaining_f_nt_E_A21_pct"] for r in pr], "g-^", ms=4, label=r"Bath: free $f_{\rm nt,E}$ (non-monot.)")
ax.semilogx([max(t, 0.2) for t in tt], [r["f_nt_E_A21_pct"] for r in iso], "c--s", ms=3.5, lw=1.3, label=r"Isolated trap: free $f_{\rm nt,E}$ (monot.)")
ax.set_xlabel(r"Propagation collisionality $\nu_c t_{\rm prop}$ (log; 0 plotted at 0.2)")
ax.set_ylabel("Energy fraction (%)")
ax.set_ylim(-3, 104)
ax.set_title(r"(a) Source vs. post-release thermalization ($b_g=0.1$)")
ax.grid(True, alpha=0.3); ax.legend(loc="upper right", fontsize=6.0, framealpha=0.92)

ax = axes[1]
br = DATA["analytical_checks"]["bridge_2d_aniso_to_iso"]
xs = [max(r["nu_sc"], 0.05) for r in br]
ax.semilogx(xs, [r["p_num"] for r in br], "bo-", lw=1.6, label=r"2D FP measured $p$")
ax.axhline(br[0]["p_aniso_exact"], color="r", ls="--", lw=1.2, label=r"Exact $1+1/(3\Lambda)=2.67$")
ax.axhline(br[0]["p_iso_exact"], color="k", ls=":", lw=1.2, label=r"Exact $1+1/\Lambda=6.00$")
ax2 = ax.twinx()
ax2.semilogx(xs, [100 * r["f_nt_E_A21"] for r in br], "g^--", ms=4, lw=1.3, label=r"$f_{\rm nt,E}^{\rm free}$ (%)")
ax2.set_ylabel(r"$f_{\rm nt,E}^{\rm free}$ (%)", color="g")
ax.set_xlabel(r"Pitch-angle scattering $\nu_{\rm sc}\tau_{\rm esc}$ ($\nu_{\rm sc}=0$ at 0.05)")
ax.set_ylabel(r"Power-law index $p$")
ax.set_title(r"(b) 2D aniso$\to$iso Fermi bridge ($\Lambda=0.20$)")
ax.grid(True, alpha=0.3)
h1, l1 = ax.get_legend_handles_labels()
h2, l2 = ax2.get_legend_handles_labels()
ax.legend(h1 + h2, l1 + l2, loc="center right", bbox_to_anchor=(0.98, 0.44), fontsize=6.6, framealpha=0.92)

ax = axes[2]
ch = DATA["convergence"]["pure_fermi_hard_Bg0p1"]
ax.loglog([r["N_E"] for r in ch], [r["L1_err_1st"] for r in ch], "r--^", lw=1.2, ms=4, label=r"1st-ord upwind $L_1$ err")
ax.loglog([r["N_E"] for r in ch], [r["L1_err"] for r in ch], "bs-", lw=1.6, ms=4.5, label=r"2nd-ord TVD $L_1$ err")
ax.loglog([r["N_E"] for r in ch], [r["W_rel_err"] for r in ch], "go-", lw=1.4, ms=4, label=r"2nd-ord TVD $|\Delta\langle W\rangle|/W_{\rm ex}$")
ref_n = np.array([400.0, 2400.0])
ax.loglog(ref_n, 16.0 / ref_n, "r:", lw=1.0, label=r"$\mathcal{O}(N_E^{-1})$ slope")
ax.loglog(ref_n, 45.0 / (ref_n ** 2), "k--", lw=1.0, label=r"$\mathcal{O}(N_E^{-2})$ slope")
ax.set_xlabel(r"Energy bins $N_E$ (hardest $b_g=0.10$)")
ax.set_ylabel("Error vs. exact analytical solution")
ax.set_ylim(2e-6, 7e-2)
ax.set_title(r"(c) Convergence ($p_{\rm ex}=3.244$, $\nu_c=0$)")
ax.grid(True, which="both", alpha=0.3); ax.legend(fontsize=6.4, loc="center left", bbox_to_anchor=(0.01, 0.56), framealpha=0.92)

fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, "fig3_thermalization_2d_conv.png"))
plt.close(fig)

# Figure 4: Cap-scaling sensitivity, dW_dir closure sensitivity, finite-time transient lag, & continuum error separation
fig, axes = plt.subplots(2, 2, figsize=(10.8, 7.6))

# (a) Firehose (1+b_g^2) cap vs B_x^2-independent cap at beta_e = 1.0, 3.0
ax = axes[0, 0]
fh_s = DATA["phase_maps"]["beta_bg_firehose_steady"]
bx_s = DATA["phase_maps"]["beta_bg_free_energy_cap_steady"]
bgs_4 = sorted({r["Bg_B0"] for r in fh_s})
for be, col, mk in [(1.0, "b", "o"), (3.0, "r", "s")]:
    y_fh = [r["f_nt_gain_pinned_pct"] for r in fh_s if r["beta_e"] == be]
    y_bx = [r["f_nt_gain_pinned_pct"] for r in bx_s if r["beta_e"] == be]
    ax.plot(bgs_4, y_fh, f"{col}-{mk}", lw=1.6, ms=4.5, label=rf"$\beta_e={be:g}$, firehose $0.25(1+b_g^2)$")
    ax.plot(bgs_4, y_bx, f"{col}--{mk}", lw=1.3, ms=4.0, alpha=0.8, label=rf"$\beta_e={be:g}$, $B_x^2$-cap $0.25$")
ax.set_xlabel(r"$B_g / B_0$")
ax.set_ylabel(r"Energy-gain partition $f_{\rm nt,gain}^{\rm pin}$ (%)")
ax.set_title(r"(a) High-$\beta_e$ cap-scaling sensitivity")
ax.set_ylim(0, 56); ax.grid(True, alpha=0.3); ax.legend(fontsize=7.3)

# (b) Direct-heating closure sensitivity at b_g = 0 (exact continuum spectrum)
ax = axes[0, 1]
dw_styles = {
    "zero_dW_dir": ("k--", "o", r"$\Delta W_{\rm dir} = 0$ (no direct heat)"),
    "const_0.025": ("b-^", "^", r"$\Delta W_{\rm dir} = 0.025$"),
    "const_0.050_baseline": ("r-s", "s", r"$\Delta W_{\rm dir} = 0.050$ (baseline)"),
    "const_0.100": ("g-v", "v", r"$\Delta W_{\rm dir} = 0.100$"),
    "sqrt_beta_Yin25_like": ("m-d", "d", r"$\Delta W_{\rm dir} = 0.05\sqrt{\beta_e/0.125}$"),
}
for blk in DATA["phase_maps"]["dW_dir_closure_sensitivity"]:
    st, _, lbl = dw_styles[blk["closure"]]
    xs_b = [p["beta_e"] for p in blk["points"]]
    ys_b = [p["f_nt_gain_pinned_pct"] for p in blk["points"]]
    ax.semilogx(xs_b, ys_b, st, lw=1.5, ms=4.5, label=lbl)
ax.set_xlabel(r"Upstream $\beta_e$ (geometry-limited, $b_g=0$)")
ax.set_ylabel(r"Continuum $f_{\rm nt,gain}^{\rm pin}$ (%)")
ax.set_title(r"(b) Sensitivity to direct-heating closure $\Delta W_{\rm dir}(\beta_e)$")
ax.set_ylim(42, 92); ax.grid(True, which="both", alpha=0.3); ax.legend(fontsize=7.1, loc="center left", bbox_to_anchor=(0.01, 0.69), framealpha=0.92)

# (c) Finite-duration open-sheet transient lag (beta_e = 0.125)
ax = axes[1, 0]
tr = DATA["phase_maps"]["transient_open_sheet"]
for key, col, lbl in [("bg_0.10", "r", r"$b_g=0.10$"), ("bg_0.50", "b", r"$b_g=0.50$")]:
    sn = tr[key]["snapshots"]
    tt_tr = [s["t_over_tau_esc0"] for s in sn]
    ax.semilogx(tt_tr, [s["fermi_gain_frac_of_ss_pct"] for s in sn], f"{col}--", lw=1.3, label=f"{lbl}: Fermi gain (% of SS)")
    ax.semilogx(tt_tr, [s["f_nt_gain_pinned_pct"] for s in sn], f"{col}-o", ms=4.5, lw=1.6, label=rf"{lbl}: $f_{{\rm nt,gain}}^{{\rm pin}}$ (%)")
ax.set_xlabel(r"Elapsed flare duration $t / \tau_{\rm esc0}$")
ax.set_ylabel("Percentage (%)")
ax.set_title(r"(c) Open-sheet transient lag ($\beta_e=0.125$)")
ax.set_ylim(0, 116); ax.grid(True, which="both", alpha=0.3); ax.legend(fontsize=7.0, loc="upper left", framealpha=0.92)

# (d) Exact continuum headline vs 1st-order upwind & 2nd-order TVD PDE (b_g = 0, firehose-capped)
ax = axes[1, 1]
es = [r for r in DATA["convergence"]["exact_continuum_error_separation"] if r["Bg_B0"] == 0.0]
bes_e = [r["beta_e"] for r in es]
ax.semilogx(bes_e, [r["zf800_gain_pct"] for r in es], "r-o", lw=1.4, ms=4.5, label=r"1st-ord upwind $N_E=800$ (zf=inflow)")
ax.semilogx(bes_e, [r["inflow1600_gain_pct"] for r in es], "g--s", lw=1.3, ms=4.0, label=r"1st-ord upwind $N_E=1600$ ($\mathcal{O}(N_E^{-1})$)")
ax.semilogx(bes_e, [r["tvd800_gain_pct"] for r in es], "b-^", lw=1.5, ms=4.5, label=r"2nd-ord TVD $N_E=800$ ($\leq 0.03$ pp err)")
ax.semilogx(bes_e, [r["exact_continuum_gain_pct"] for r in es], "k:d", lw=1.6, ms=4.5, label=r"Exact continuum $F_{\rm exact}$ (headline)")
ax.axvline(1.0 / 3.0, color="gray", ls=":", lw=1.1, label=r"Firehose $\beta_{e,\rm crit}(0)=1/3$")
ax.set_xlabel(r"Upstream $\beta_e$ ($b_g=0$, firehose-capped)")
ax.set_ylabel(r"$f_{\rm nt,gain}^{\rm pin}$ (%)")
ax.set_title(r"(d) Exact continuum vs 1st-ord & 2nd-ord TVD PDE")
ax.set_ylim(5, 85); ax.grid(True, which="both", alpha=0.3); ax.legend(fontsize=6.7, loc="lower left")

fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, "fig4_caps_and_transients.png"))
plt.close(fig)

print("Saved figures:", sorted(os.listdir(FIG_DIR)))
