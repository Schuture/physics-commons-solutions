"""Generates 3 publication-quality summary figures for PC-008435."""
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.0,
    "lines.linewidth": 1.6,
    "lines.markersize": 4.8,
})

with open("data/exp1_results.json") as f:
    e1 = json.load(f)
with open("data/exp2_results.json") as f:
    e2 = json.load(f)
with open("data/exp2b_results.json") as f:
    e2b = json.load(f)
with open("data/exp3_convergence.json") as f:
    e3 = json.load(f)

os.makedirs("figures", exist_ok=True)

# ------------------------------------------------------------------
# Fig 1: Haldane Phase-Diagram Counterexamples
# ------------------------------------------------------------------
fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.6), constrained_layout=True)

# (a) Vertical cut M0/t2
ax = axes[0, 0]
vc = e2["haldane_vertical_cut"]
ms = [r["M_over_t2"] for r in vc]
ax.axvline(3 * np.sqrt(3), color="k", ls="--", lw=1.0, label=r"$3\sqrt{3}$ ($C=-1\leftrightarrow 0$)")
ax.axhline(0, color="gray", lw=0.7)
ax.plot(ms, [r["CD"]["5"] for r in vc], "o-", label=r"$\mathrm{CD}_5$ (ctr)")
ax.plot(ms, [r["CD"]["7"] for r in vc], "s-", label=r"$\mathrm{CD}_7$ (co)")
ax.plot(ms, [r["agg"]["sum_ge2"] for r in vc], "^-", label=r"sum $n\geq 2$")
ax.plot(ms, [r["agg"]["w_n2_ge2"] for r in vc], "d--", label=r"$n^2$-weighted $n\geq 2$")
ax.set_xlabel(r"$M_0 / t_2$ ($\phi_0 = \pi/2$)")
ax.set_ylabel("Circular dichroism contrast")
ax.set_title(r"(a) Haldane vertical cut ($C=-1$ and trivial $C=0$)")
ax.set_ylim(-1.12, 1.12)
ax.legend(ncol=2, loc="upper left", framealpha=0.9)
ax.grid(alpha=0.25)

# (b) Horizontal cut phi0
ax = axes[0, 1]
hc = e2["haldane_horizontal_cut"]
phs = [r["phi0"] for r in hc]
ph_c = np.arcsin(2.54 / (3 * np.sqrt(3)))
ax.axvline(-ph_c, color="k", ls="--", lw=1.0, label=r"$\pm\phi_c$ ($C=\pm 1\leftrightarrow 0$)")
ax.axvline(+ph_c, color="k", ls="--", lw=1.0)
ax.axhline(0, color="gray", lw=0.7)
ax.plot(phs, [r["CD"]["1"] for r in hc], "o-", label=r"$\mathrm{CD}_1$")
ax.plot(phs, [r["CD"]["2"] for r in hc], "s-", label=r"$\mathrm{CD}_2$")
ax.plot(phs, [r["CD"]["5"] for r in hc], "^-", label=r"$\mathrm{CD}_5$")
ax.plot(phs, [r["agg"]["sum_ge2"] for r in hc], "d--", label=r"sum $n\geq 2$")
ax.set_xlabel(r"Flux phase $\phi_0$ (rad), $M_0 = 2.54\,t_2$")
ax.set_ylabel("Circular dichroism contrast")
ax.set_title(r"(b) Haldane horizontal cut ($C=+1,0,-1$)")
ax.set_ylim(-1.12, 1.12)
ax.legend(ncol=2, loc="best", framealpha=0.9)
ax.grid(alpha=0.25)

# (c) Trivial phase C=0 phi0 scan
ax = axes[1, 0]
tv = e2["haldane_trivial_phi_scan"]
tph = [r["phi0"] for r in tv]
ax.axhline(0, color="gray", lw=0.7)
ax.plot(tph, [r["CD"]["2"] for r in tv], "o-", label=r"$\mathrm{CD}_2$")
ax.plot(tph, [r["CD"]["5"] for r in tv], "s-", label=r"$\mathrm{CD}_5$")
ax.plot(tph, [r["agg"]["sum_ge2"] for r in tv], "^-", label=r"sum $n\geq 2$")
ax.plot(tph, [r["agg"]["sum_ge5"] for r in tv], "d--", label=r"sum $n\geq 5$")
ax.set_xlabel(r"Flux phase $\phi_0$ (rad), $M_0 = 6\,t_2$ ($C=0$)")
ax.set_ylabel("Circular dichroism contrast")
ax.set_title(r"(c) Trivial phase $C=0$ (gap $\geq 0.0414$ a.u.)")
ax.set_ylim(-0.15, 1.05)
ax.legend(loc="lower right", framealpha=0.9)
ax.grid(alpha=0.25)

# (d) Higher Chern number C=+2 via t3
ax = axes[1, 1]
t3r = e2["haldane_t3_higher_C"]
labels = [f"$t_3/t_1={r['t3_over_t1']:.2f}$\n($C={r['C']:+d}$)" for r in t3r]
x = np.arange(len(t3r))
w = 0.2
ax.bar(x - 1.5*w, [r["CD"]["5"] for r in t3r], w, label=r"$\mathrm{CD}_5$")
ax.bar(x - 0.5*w, [r["CD"]["7"] for r in t3r], w, label=r"$\mathrm{CD}_7$")
ax.bar(x + 0.5*w, [r["CD"]["11"] for r in t3r], w, label=r"$\mathrm{CD}_{11}$")
ax.bar(x + 1.5*w, [r["agg"]["sum_ge2"] for r in t3r], w, label=r"sum $n\geq 2$")
ax.axhline(0, color="gray", lw=0.7)
ax.set_xticks(x)
ax.set_xticklabels(labels, fontsize=8.5)
ax.set_ylabel("Circular dichroism contrast")
ax.set_title(r"(d) Haldane+$t_3$ ($C=-1$ vs $C=+2$, $M_0=0$)")
ax.set_ylim(-1.05, 1.05)
ax.legend(ncol=2, loc="lower left", framealpha=0.9)
ax.grid(axis="y", alpha=0.25)

fig.savefig("figures/fig1_haldane_counterexamples.png", dpi=180)
plt.close(fig)

# ------------------------------------------------------------------
# Fig 2: Eigenstate-Preserving Warp & Weak-Drive vs Nonlinear Boundary
# ------------------------------------------------------------------
fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.6), constrained_layout=True)

# (a) Haldane warp (T2=220 and T2=inf)
ax = axes[0, 0]
wt = e2["haldane_warp_T2_220"]["rows"]
wu = e2["haldane_warp_unitary"]["rows"]
et_t = [r["eta"] for r in wt]
et_u = [r["eta"] for r in wu]
ax.axvspan(0, 0.25, color="gold", alpha=0.18, label="exact gap & bw")
ax.axhline(0, color="gray", lw=0.7)
ax.plot(et_t, [r["CD"]["5"] for r in wt], "o-", label=r"$\mathrm{CD}_5$ ($T_2=220$)")
ax.plot(et_t, [r["CD"]["7"] for r in wt], "s-", label=r"$\mathrm{CD}_7$ ($T_2=220$)")
ax.plot(et_t, [r["CD"]["11"] for r in wt], "^-", label=r"$\mathrm{CD}_{11}$ ($T_2=220$)")
ax.plot(et_u, [r["CD"]["5"] for r in wu], "o--", mfc="none", label=r"$\mathrm{CD}_5$ ($T_2=\infty$)")
ax.plot(et_u, [r["agg"]["sum_ge2"] for r in wu], "d--", mfc="none", label=r"sum $n\geq 2$ ($T_2=\infty$)")
ax.set_xlabel(r"Warp amplitude $\eta$ ($C=-1$, $\Omega$, $g$, $|u_\pm\rangle$, gap fixed)")
ax.set_ylabel("Circular dichroism contrast")
ax.set_title(r"(a) Haldane eigenstate-preserving warp ($M_0=0$)")
ax.set_ylim(-1.12, 1.02)
ax.legend(ncol=2, loc="upper right", fontsize=7.3, framealpha=0.9)
ax.grid(alpha=0.25)

# (b) QWZ warp
ax = axes[0, 1]
qw = e2b["qwz_warp_strang"]
et_q = [r["eta"] for r in qw]
ax.axvspan(0, 0.20, color="gold", alpha=0.18, label="exact gap & bw")
ax.axhline(0, color="gray", lw=0.7)
ax.plot(et_q, [r["CD3"] for r in qw], "o-", label=r"$\mathrm{CD}_3$")
ax.plot(et_q, [r["CD5"] for r in qw], "s-", label=r"$\mathrm{CD}_5$")
ax.plot(et_q, [r["CD7"] for r in qw], "^-", label=r"$\mathrm{CD}_7$")
ax.plot(et_q, [r["CD_sum_ge3"] for r in qw], "d--", label=r"sum $n\geq 3$")
ax.set_xlabel(r"Warp amplitude $\eta$ ($C=-1$, $C_4$, $\Omega$, $g$, gap fixed)")
ax.set_ylabel("Circular dichroism contrast")
ax.set_title(r"(b) QWZ eigenstate-preserving warp ($m=1$)")
ax.set_ylim(-1.12, 1.12)
ax.legend(ncol=2, loc="upper right", framealpha=0.9)
ax.grid(alpha=0.25)

# (c) Weak-drive TDG absorption vs n=1 Rayleigh emission under warp
ax = axes[1, 0]
wl = e1["warp_linear_vs_rayleigh"]
et_l = [r["eta"] for r in wl]
ax.axhline(-0.5, color="k", ls=":", lw=1.1, label=r"exact $C/2 = -0.5$")
ax.plot(et_l, [r["tdg_abs"] for r in wl], "o-", label=r"TDG abs. $\int \Delta P_{\rm abs}/(\omega E^2)\,d\omega$")
ax.plot(et_l, [r["ray_int"] for r in wl], "s-", label=r"Rayleigh $\int (Y_1^+-Y_1^-)/\omega\,d\omega$")
ax.set_xlabel(r"Warp amplitude $\eta$ ($C=-1$, $M_0=0$)")
ax.set_ylabel("Frequency-integrated response (a.u.)")
ax.set_title(r"(c) Linear absorption sum rule vs $n=1$ emission")
ax.legend(loc="best", framealpha=0.9)
ax.grid(alpha=0.25)

# (d) O(E^4) nonlinear saturation breakdown of TDG
ax = axes[1, 1]
sr = e1["tdg_saturation_rwa"]
Es = np.array([r["E0"] for r in sr])
dir_v = np.array([r["dir_over_E2"] for r in sr])
pred_v = np.array([r["pred_O_E2"] for r in sr])
ax.axhline(-0.5, color="k", ls=":", lw=1.1, label=r"weak-drive $C/2 = -0.5$")
ax.semilogx(Es, dir_v, "o-", label=r"RWA saturated $\mathrm{DIR}/E_0^2$")
mask = Es <= 3.5e-4
ax.semilogx(Es[mask], pred_v[mask], "s--", label=r"$\frac{C}{2}-\pi E_0^2 T_1 T_2 \int \frac{d^2k}{(2\pi)^2}\Omega_v\,\mathrm{Tr}\,g$")
ax.set_xlabel(r"Drive amplitude $E_0$ (a.u., $T_1=T_2=1000$ a.u.)")
ax.set_ylabel(r"$\mathrm{DIR}/E_0^2$ (a.u.)")
ax.set_title(r"(d) $\mathcal{O}(E_0^2)$ relative breakdown of TDG sum rule")
ax.set_ylim(-0.55, -0.05)
ax.legend(loc="upper left", fontsize=7.6, framealpha=0.9)
ax.grid(alpha=0.25, which="both")

fig.savefig("figures/fig2_warp_and_sumrule.png", dpi=180)
plt.close(fig)

# ------------------------------------------------------------------
# Fig 3: Double Integral, Direct Sum, Dirac Vanishing, & Convergence
# ------------------------------------------------------------------
fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.6), constrained_layout=True)

# (a) Double integral I_3/D_3 vs warp & grid
ax = axes[0, 0]
dc = e2b["double_integral"]["convergence"]
grid_lbls = [f"{r['nw']}x{r['nE']}\nNk={r['Nk']}\n[{r['w_range'][0]},{int(r['w_range'][1])}]" for r in dc]
x = np.arange(len(dc))
bw = 0.34
ax.bar(x - bw/2, [r["R3_eta0"] for r in dc], bw, label=r"$\eta = 0$ ($C=-1$)")
ax.bar(x + bw/2, [r["R3_eta2"] for r in dc], bw, label=r"$\eta = 2$ ($C=-1$)")
ax.axhline(0, color="gray", lw=0.7)
ax.set_xticks(x)
ax.set_xticklabels(grid_lbls, fontsize=8.0)
ax.set_ylabel(r"Scale-invariant ratio $\mathcal{I}_3 / \mathcal{D}_3$")
ax.set_title(r"(a) $(\omega,E)$-integrated $\mathcal{I}_3/\mathcal{D}_3$ flips sign")
ax.legend(loc="lower left", framealpha=0.9)
ax.grid(axis="y", alpha=0.25)

# (b) Direct-sum H_C (+) mu H_C
ax = axes[0, 1]
ds = e2b["double_integral"]["direct_sum"]
mus = [r["mu"] for r in ds]
ax.axhline(2.0, color="k", ls=":", lw=1.0, label="incoherent limit $2$")
ax.axhline(0.0, color="gray", lw=0.7)
ax.semilogx(mus, [r["ratio_tot_to_single"] for r in ds], "o-", label=r"$\mathcal{I}_3[H_C\oplus \mu H_C] / \mathcal{I}_3[H_C]$")
ax.semilogx(mus, [r["ratio_cross_to_single"] for r in ds], "s--", label=r"cross term $/ \mathcal{I}_3[H_C]$")
ax.set_xlabel(r"Energy scale ratio $\mu$ ($C_{\rm tot} = -2$ fixed)")
ax.set_ylabel(r"Normalized double integral")
ax.set_title(r"(b) Direct-sum $H_C \oplus \mu H_C$ ($4 \to 2$ collapse)")
ax.set_ylim(-0.3, 4.35)
ax.legend(loc="upper right", framealpha=0.9)
ax.grid(alpha=0.25, which="both")

# (c) QWZ near-critical Dirac SO(2) vanishing
ax = axes[1, 0]
dr = [r for r in e2b["qwz_dirac_vanishing"] if r["m"] >= 0.12]
ms_d = np.array([r["m"] for r in dr])
r31 = np.array([r["Y3_over_Y1"] for r in dr])
c_ref = np.mean(r31 / ms_d**4)
m_line = np.geomspace(0.10, 0.60, 50)
ax.loglog(ms_d, r31, "o-", label=r"QWZ $Y_3 / Y_1$ (resolved $N_k\leq 320$)")
ax.loglog(m_line, c_ref * m_line**4, "k--", lw=1.1, label=r"$\propto (m/t)^4$ ($SO(2)$ law)")
ax.set_xlabel(r"Dirac mass $m/t$ ($\omega_0=0.8m$, $E_0=0.5m^2$)")
ax.set_ylabel(r"High-harmonic yield ratio $Y_3 / Y_1$")
ax.set_title(r"(c) Near-critical $SO(2)$ Dirac vanishing")
ax.legend(loc="upper left", framealpha=0.9)
ax.grid(alpha=0.25, which="both")

# (d) Haldane Nk convergence
ax = axes[1, 1]
nkr = e3["haldane_Nk_M0_eta0"]
nks = [r["Nk"] for r in nkr]
ax.plot(nks, [r["CD5"] for r in nkr], "o-", label=r"$\mathrm{CD}_5$")
ax.plot(nks, [r["CD7"] for r in nkr], "s-", label=r"$\mathrm{CD}_7$")
ax.plot(nks, [r["CD11"] for r in nkr], "^-", label=r"$\mathrm{CD}_{11}$")
ax.plot(nks, [r["sum_ge2"] for r in nkr], "d--", label=r"sum $n\geq 2$")
ax.set_xlabel(r"BZ grid size $N_k$ ($N_k \times N_k$)")
ax.set_ylabel("Circular dichroism contrast")
ax.set_title(r"(d) Haldane $N_k$ convergence ($M_0=0$, $\Delta t=0.5$ a.u.)")
ax.legend(loc="center right", framealpha=0.9)
ax.grid(alpha=0.25)

fig.savefig("figures/fig3_double_int_and_convergence.png", dpi=180)
plt.close(fig)

print("Saved fig1, fig2, fig3 under figures/")
