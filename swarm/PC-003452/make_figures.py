"""Generate publication-quality summary figures for PC-003452."""
import os, json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = json.load(open(os.path.join(HERE, "data", "phase_diagrams.json")))
FIG_DIR = os.path.join(HERE, "figs")
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({"font.size": 10, "axes.labelsize": 11, "legend.fontsize": 9, "lines.linewidth": 1.8})

# Fig 1: Purely benign buffering minimum (cL/Cenv vs Eb at multiple t/tau_D) + time-to-threshold gain
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.4))
snap = DATA["exp1_benign_buffering"]["curves_snapshot"]
Eb_buf = DATA["exp1_benign_buffering"]["Eb_buf_exact_kJ"]
for key, lbl in [("t_5.0", r"$t/\tau_D = 5$"), ("t_14.0", r"$t/\tau_D = 14$"),
                 ("t_20.5", r"$t/\tau_D = 20.5$"), ("t_22.0", r"$t/\tau_D = 22$"),
                 ("t_30.0", r"$t/\tau_D = 30$")]:
    d = snap[key]
    ax1.plot(d["Eb_kJ"], d["cL_mid"], label=lbl)
ax1.axvline(Eb_buf, color="k", ls="--", lw=1.2, label=rf"$E_b^{{\mathrm{{buf}}}} = {Eb_buf:.1f}$ kJ/mol")
ax1.set_xlabel(r"Trap binding energy $E_b$ (kJ/mol)")
ax1.set_ylabel(r"Mid-plane lattice hydrogen $C_L(L/2, t) / C_{\mathrm{env}}$")
ax1.set_title(r"(a) Benign traps ($w_T = 0, \alpha_t = 0, \mathcal{R}=37.6$)")
ax1.legend(loc="lower left", frameon=True)
ax1.grid(alpha=0.3)

tfr = DATA["exp1_benign_buffering"]["time_to_threshold"]
fths = [r["f_th"] for r in tfr]
gains = [r["mid_gain_vs_inf"] for r in tfr]
eb_tf = [r["mid_Eb_opt_kJ"] for r in tfr]
ax2.plot(fths, gains, "o-", color="#1f77b4", label=r"$t_f(E_b^*) / t_f(\infty)$")
ax2.axhline(1.0, color="gray", ls=":", lw=1.0)
ax2.set_xlabel(r"Critical lattice threshold $f_{\mathrm{th}} = C_{\mathrm{th}} / C_{\mathrm{env}}$")
ax2.set_ylabel(r"Lifetime gain over irreversible trap $t_f(E_b^*)/t_f(\infty)$", color="#1f77b4")
ax2.tick_params(axis="y", labelcolor="#1f77b4")
ax2.set_title(r"(b) Time-to-threshold optimum ($x_p = L/2$)")
ax2.grid(alpha=0.3)
ax2r = ax2.twinx()
ax2r.plot(fths, eb_tf, "s--", color="#d62728", label=r"$E_b^*$ (kJ/mol)")
ax2r.axhline(Eb_buf, color="#d62728", ls=":", lw=1.0, alpha=0.6)
ax2r.set_ylabel(r"Optimal binding energy $E_b^*$ (kJ/mol)", color="#d62728")
ax2r.tick_params(axis="y", labelcolor="#d62728")
fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, "fig1_benign_buffering.png"), dpi=180)
plt.close(fig)

# Fig 2: Phase diagram in (t/tau_D, wT) for linear trap-site damage C_dmg = C_L + wT*C_T
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.4))
e2 = DATA["exp2_trap_damage"]
tfs = np.array(e2["t_facs"])
wts = np.array(e2["wTs"])
pmap = {"Eb_inf": 0, "interior": 1, "Eb0": 2}
Z = np.zeros((len(wts), len(tfs)))
Emat = np.zeros((len(wts), len(tfs)))
t_idx = {v: i for i, v in enumerate(e2["t_facs"])}
w_idx = {v: i for i, v in enumerate(e2["wTs"])}
for g in e2["grid"]:
    r, c = w_idx[g["wT"]], t_idx[g["t_over_tauD"]]
    Z[r, c] = pmap[g["phase"]]
    Emat[r, c] = g["Eb_opt_kJ"]
from matplotlib.colors import ListedColormap
cmap = ListedColormap(["#4c78a8", "#54a24b", "#e45756"])
ax1.pcolormesh(np.arange(len(tfs)+1)-0.5, np.arange(len(wts)+1)-0.5, Z, cmap=cmap, vmin=-0.5, vmax=2.5, shading="flat")
ax1.set_xticks(np.arange(0, len(tfs), 2))
ax1.set_xticklabels([f"{tfs[i]:g}" for i in range(0, len(tfs), 2)], rotation=45)
ax1.set_yticks(np.arange(0, len(wts), 2))
ax1.set_yticklabels([f"{wts[i]:g}" for i in range(0, len(wts), 2)])
ax1.set_xlabel(r"Dimensionless loading time $t / \tau_D$")
ax1.set_ylabel(r"Trap damage weight $w_T$")
ax1.set_title(r"(a) Phases: blue $E_b^*=\infty$, green interior, red $E_b^*=0$")

# Panel b: capture-barrier kinetic ceiling alpha_t = 0.3, t = 5 tau_D
for row in DATA["exp4_capture_barrier"]:
    if row["Eb_kJ_curve"] is not None:
        ax2.semilogy(row["Eb_kJ_curve"], np.maximum(row["cL_curve"], 1e-8), color="#1f77b4", label=r"Full MF ($\alpha_t = 0.3, t=5\tau_D$)")
        ax2.axvline(row["Eb_cap_analytical_kJ"], color="#d62728", ls="--", label=rf"Anal. cap {row['Eb_cap_analytical_kJ']:.1f} kJ/mol")
        ax2.axvline(row["Eb_opt_kJ"], color="#2ca02c", ls=":", label=rf"Num. min {row['Eb_opt_kJ']:.1f} kJ/mol")
ax2.set_xlabel(r"Trap binding energy $E_b$ (kJ/mol)")
ax2.set_ylabel(r"$C_L(L/2, 5\tau_D) / C_{\mathrm{env}}$")
ax2.set_title(r"(b) Capture-barrier kinetic minimum ($E_t = E_D + 0.3 E_b$)")
ax2.set_ylim(1e-4, 2.0)
ax2.legend(frameon=True)
ax2.grid(alpha=0.3)
fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, "fig2_phase_and_capture.png"), dpi=180)
plt.close(fig)

print("Saved figs/fig1_benign_buffering.png and figs/fig2_phase_and_capture.png")
