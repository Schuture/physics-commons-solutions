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
DATA = json.load(open(os.path.join(HERE, "data", "results.json")))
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
ax.plot(bg, [r["model_th_delta_p"] for r in a21], "r--", lw=1.5, label=r"1D isotropic: $1 + 2.2(1+2b_g^2)$")
ax.plot(bg, [r["model_2d_nusc8_p"] for r in a21], "b-s", ms=4, lw=1.3, label=r"2D FP ($\nu_{\rm sc}\tau_{\rm esc}=8$)")
ax.set_xlabel(r"$B_g / B_0$"); ax.set_ylabel(r"Power-law index $\delta'$")
ax.set_title("(a) Spectral index vs. guide field ($\\beta=0.25$)")
ax.grid(True, alpha=0.3); ax.legend()

ax = axes[0, 1]
ax.plot(bg, [r["A21_E_nt_pct"] for r in a21], "ko-", lw=1.8, label="Arnold+21 Fig. 4(c) (digitized)")
ax.plot(bg, [r["model_dp_f_nt_E_pinned_pct"] for r in a21], "rs-", ms=4, lw=1.4, label=r"1D ($\delta'$ fixed), pinned $T_M=T_{\rm inj}$")
ax.plot(bg, [r["model_th_f_nt_E_pinned_pct"] for r in a21], "r--", lw=1.2, label=r"1D ($g(b_g)/2.2$), pinned $T_M=T_{\rm inj}$")
ax.plot(bg, [r["model_th_f_nt_E_A21_pct"] for r in a21], "g:^", ms=4, lw=1.2, label=r"1D free dual $M+\kappa$ (core-deg. bias)")
ax.plot(bg, [r["single_kappa_renorm_pct"] for r in a21], "c-.", lw=1.2, label=r"Single-$\kappa$ $3/(2\kappa)$ (Luo+26 def.)")
ax.set_xlabel(r"$B_g / B_0$"); ax.set_ylabel(r"$f_{\rm nt,E}$ (%)")
ax.set_title("(b) Nonthermal energy fraction & definition spread")
ax.set_ylim(-2, 85); ax.grid(True, alpha=0.3); ax.legend(loc="upper right", fontsize=7.2)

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
ax.plot([r["t"] for r in da_2z], [r["Te"] for r in da_2z], "r-s", ms=4, lw=1.4, label=r"2-zone open sheet (pure Fermi)")
ax.plot([r["t"] for r in da_tr], [r["Te"] for r in da_tr], "b-^", ms=4, lw=1.3, label=r"2-zone + ambipolar $E_\parallel$ trap")
ax.axvline(14.5, color="gray", ls=":", lw=1.0, label=r"$B_g/B_x: 0.70\to 0.16$")
ax.set_xlabel(r"$t / \tau_A$"); ax.set_ylabel(r"$T_e / (m_i C_{A0}^2)$")
ax.set_title("(d) Da+26 hot-onset transition (2-zone vs 1-zone)")
ax.grid(True, alpha=0.3); ax.legend(fontsize=7.2, loc="upper left")

fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, "fig1_benchmarks.png"))
plt.close(fig)

# Figure 2: (beta_e, Bg/B0) phase maps (firehose-capped open-sheet) & direct-heating vs Fermi gain share
pm_fh = DATA["phase_maps"]["beta_bg_firehose_steady"]
pm_un = DATA["phase_maps"]["beta_bg_uncapped"]
betas = sorted({r["beta_e"] for r in pm_fh})
bgs = sorted({r["Bg_B0"] for r in pm_fh})
Z_pin = np.zeros((len(betas), len(bgs)))
Z_exc = np.zeros((len(betas), len(bgs)))
Z_ch = np.zeros((len(betas), len(bgs)))
lut_fh = {(r["beta_e"], r["Bg_B0"]): r for r in pm_fh}
lut_un = {(r["beta_e"], r["Bg_B0"]): r for r in pm_un}
for i, be in enumerate(betas):
    for j, b in enumerate(bgs):
        Z_pin[i, j] = lut_fh[(be, b)]["f_nt_E_pinned_pct"]
        Z_exc[i, j] = lut_fh[(be, b)]["f_nt_E_over_Tinj_pct"]
        Z_ch[i, j] = lut_un[(be, b)]["fermi_share_gain_pct"]

fig, axes = plt.subplots(1, 3, figsize=(13.2, 3.8))
for ax, Z, title, cmap in [
    (axes[0], Z_pin, r"(a) Firehose-capped $f_{\rm nt,E}^{\rm pinned}$ (%)", "viridis"),
    (axes[1], Z_exc, r"(b) Firehose-capped $f_{\rm nt,E}^{>M(T_{\rm inj})}$ (%)", "plasma"),
    (axes[2], Z_ch, r"(c) Uncapped $\Delta E_{\rm Fermi}/\Delta E_{\rm tot}$ (%)", "magma"),
]:
    im = ax.pcolormesh(bgs, np.log10(betas), Z, shading="nearest", cmap=cmap, vmin=0, vmax=100 if Z is Z_ch else 55)
    ax.set_yticks(np.log10(betas))
    ax.set_yticklabels([f"{b:g}" for b in betas])
    ax.set_xlabel(r"$B_g / B_0$")
    ax.set_ylabel(r"$\beta_e$")
    ax.set_title(title)
    fig.colorbar(im, ax=ax, shrink=0.88)
    for i in range(len(betas)):
        for j in range(len(bgs)):
            ax.text(bgs[j], np.log10(betas[i]), f"{Z[i,j]:.0f}", ha="center", va="center",
                    fontsize=6.5, color="white" if Z[i, j] < (50 if Z is Z_ch else 28) else "black")

fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, "fig2_phase_maps.png"))
plt.close(fig)

# Figure 3: Post-release Coulomb thermalization, 2D anisotropic-to-isotropic bridge, and convergence
fig, axes = plt.subplots(1, 3, figsize=(13.0, 3.7))

ax = axes[0]
pr = DATA["phase_maps"]["post_release_thermalization"]["snapshots"]
tt = [r["nu_c_t_prop"] for r in pr]
ax.semilogx([max(t, 0.2) for t in tt], [r["coll_heat_share_of_src_gain_pct"] for r in pr], "r-o", ms=4, label="Coll. heat to bath (% gain)")
ax.semilogx([max(t, 0.2) for t in tt], [r["direct_heat_share_of_src_gain_pct"] for r in pr], "k--", label="Direct bulk heat (% gain)")
ax.semilogx([max(t, 0.2) for t in tt], [r["remaining_f_nt_E_over_Tinj_pct"] for r in pr], "b-s", ms=4, label=r"Remaining $f_{\rm nt,E}^{>M(T_{\rm inj})}$")
ax.semilogx([max(t, 0.2) for t in tt], [r["remaining_f_nt_E_A21_pct"] for r in pr], "g-^", ms=4, label=r"Remaining free dual $M+\kappa$")
ax.set_xlabel(r"Propagation collisionality $\nu_c t_{\rm prop}$ (log; 0 plotted at 0.2)")
ax.set_ylabel("Energy fraction (%)")
ax.set_title(r"(a) Source vs. post-release thermalization ($b_g=0.1$)")
ax.grid(True, alpha=0.3); ax.legend(fontsize=7.0)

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
ax.grid(True, alpha=0.3); ax.legend(loc="center left", fontsize=7.0)

ax = axes[2]
ch = DATA["convergence"]["pure_fermi_hard_Bg0p1"]
ax.loglog([r["N_E"] for r in ch], [r["W_rel_err"] for r in ch], "ro-", lw=1.5, label=r"$|\langle W\rangle - W_{\rm ex}| / W_{\rm ex}$")
ax.loglog([r["N_E"] for r in ch], [r["L1_err"] for r in ch], "bs-", lw=1.5, label=r"$L_1$ error vs exact $F(W)$")
ref_n = np.array([400.0, 2400.0])
ax.loglog(ref_n, 14.0 / ref_n, "k--", lw=1.0, label=r"$\mathcal{O}(N_E^{-1})$ slope")
ax.set_xlabel(r"Energy bins $N_E$ (hardest $b_g=0.10$)")
ax.set_ylabel("Error vs. exact analytical solution")
ax.set_title(r"(c) Convergence ($p_{\rm ex}=3.244$, $\nu_c=0$)")
ax.grid(True, which="both", alpha=0.3); ax.legend(fontsize=7.3)

fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, "fig3_thermalization_2d_conv.png"))
plt.close(fig)

print("Saved figures:", sorted(os.listdir(FIG_DIR)))
