#!/usr/bin/env python3
"""Generate publication-quality figures for PC-003876."""
import os, re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"font.size": 10, "axes.titlesize": 11, "figure.dpi": 150})
OUT = "submission/PC-003876/figures"
os.makedirs(OUT, exist_ok=True)
SRC = "./.tmp/dynamo/p3876"

ctrl = pd.read_csv(f"{SRC}/ctrl_Ra150_A0.csv")

# Build pulse table
pnames = ['p_A3_tp0p5','p_A3_tp1p0','p_A6_tp0p5','p_A6_tp1p0','p_A6_tp2p0','p_A6_tp4p0',
          'p_A12_tp0p5','p_A12_tp1p0','p_A12_tp2p0','p_A12_tp4p0','p_A12_tp8p0',
          'p_A24_tp0p5','p_A24_tp1p0','p_A24_tp2p0','p_A48_tp0p5','p_A48_tp1p0']
rows = []
for nm in pnames:
    df = pd.read_csv(f"{SRC}/{nm}.csv")
    m = re.match(r'p_A(\d+)_tp(\d)p(\d)', nm)
    A = float(m.group(1))
    tp = float(m.group(2)) + 0.1 * float(m.group(3))
    dur = tp * 0.085
    g10_c = np.interp(df.t, ctrl.t, np.abs(ctrl.g10_cmb))
    em_c = np.interp(df.t, ctrl.t, ctrl.Emag)
    dr = np.abs(df.g10_cmb) / g10_c
    er = df.Emag / em_c
    wp = (df.t >= 0.05) & (df.t <= 0.05 + dur + 0.10)
    ws = (df.t >= 0.05) & (df.t <= min(df.t.max(), 0.05 + dur + 0.45))
    post = df[df.t >= 0.05]
    dt_arr = np.diff(df.t.values, prepend=df.t.values[0])
    t_multi = float(np.sum(dt_arr[(df.t >= 0.05) & (df.fdip_l12 < 0.5)]))
    rows.append({
        "name": nm, "A": A, "tp": tp, "I": A * tp,
        "Ek_amp": post.Ekin.max() / df[df.t <= 0.05].Ekin.iloc[0],
        "Em_pk": er[wp].max(),
        "g10_pk": dr[wp].max(),
        "g10_sag": dr[ws].min(),
        "Rol_max": post.Rol.max(),
        "M_min": post.M_ratio.min(),
        "fdip_min": post.fdip_l12.min(),
        "fdip_surf_min": post.fdip_surf_e.min(),
        "t_multi": t_multi,
    })
ptab = pd.DataFrame(rows)
ptab.to_csv("submission/PC-003876/data/pulse_grid_summary.csv", index=False)

# --- Figure 1: Time series showing brief pulse amplification vs delayed dipole sag ---
fig, axes = plt.subplots(2, 2, figsize=(11.5, 7.6), sharex=True)
curves = [
    ("ctrl_Ra150_A0",       "Control (A=0)",             "k--", 1.5),
    ("p_A6_tp1p0",          "A=6, τp=1 τadv (I=6)",      "#2ca02c", 1.8),
    ("p_A12_tp1p0",         "A=12, τp=1 τadv (I=12)",    "#1f77b4", 1.8),
    ("p_A24_tp1p0",         "A=24, τp=1 τadv (I=24)",    "#ff7f0e", 1.8),
    ("p_A48_tp1p0",         "A=48, τp=1 τadv (I=48)",    "#d62728", 1.8),
    ("p_A12_tp4p0",         "A=12, τp=4 τadv (I=48)",    "#9467bd", 1.8),
]
for nm, lab, sty, lw in curves:
    df = pd.read_csv(f"{SRC}/{nm}.csv")
    t_adv = (df.t - 0.05) / 0.085
    g10_c = np.interp(df.t, ctrl.t, np.abs(ctrl.g10_cmb))
    em_c = np.interp(df.t, ctrl.t, ctrl.Emag)
    axes[0,0].plot(t_adv, df.Emag / em_c, sty, label=lab, lw=lw)
    axes[0,1].plot(t_adv, np.abs(df.g10_cmb) / g10_c, sty, label=lab, lw=lw)
    axes[1,0].plot(t_adv, df.fdip_l12, sty, label=lab, lw=lw)
    axes[1,1].plot(t_adv, df.Rol, sty, label=lab, lw=lw)

for ax in axes.flat:
    ax.axvspan(0, 1.0, color="gray", alpha=0.14, label="τp=1 τadv pulse" if ax is axes[0,0] else None)
    ax.set_xlim(-0.5, 10.5)
    ax.grid(alpha=0.3)
axes[0,0].set_ylabel("Core Magnetic Energy  Emag / Emag,ctrl")
axes[0,0].set_title("(a) Internal core magnetic energy surge (up to 6.5×)")
axes[0,0].legend(fontsize=7.5, loc="upper right")
axes[0,1].set_ylabel("CMB Axial Dipole  |g₁⁰| / |g₁⁰|ctrl")
axes[0,1].axhline(1.0, color="k", ls=":", lw=0.8)
axes[0,1].set_title("(b) Mild burst boost (+7–16%), large delayed dipole sag")
axes[1,0].set_ylabel("CMB Dipolarity  fdip (ℓ ≤ 12)")
axes[1,0].axhline(0.5, color="crimson", ls=":", lw=1.1, label="fdip = 0.50")
axes[1,0].legend(fontsize=8)
axes[1,0].set_xlabel("Time since pulse onset  (t − t₀) / τadv")
axes[1,0].set_title("(c) Transient dipole–multipole dip & recovery")
axes[1,1].set_ylabel("Local Rossby Number  Roℓ")
axes[1,1].axhline(0.12, color="crimson", ls=":", lw=1.1, label="Steady Roℓ ≈ 0.12")
axes[1,1].legend(fontsize=8)
axes[1,1].set_xlabel("Time since pulse onset  (t − t₀) / τadv")
axes[1,1].set_title("(d) Instantaneous Roℓ exceeds 0.12 even without collapse")
plt.tight_layout()
plt.savefig(f"{OUT}/fig1_pulse_timeseries.png")
plt.close()

# --- Figure 2: 2D Phase diagram (A vs tau_p/tau_adv) + impulse collapse! ---
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.9))
sc = ax1.scatter(ptab.tp, ptab.A, c=ptab.fdip_min, cmap="RdYlBu", vmin=0.32, vmax=0.72,
                 s=420 + 200 * (ptab.fdip_min < 0.5), edgecolors="k", linewidths=1.0, zorder=3)
for _, r in ptab.iterrows():
    ax1.annotate(f"{r.fdip_min:.2f}", (r.tp, r.A), fontsize=7.5, ha="center", va="center",
                 color="k", fontweight="bold" if r.fdip_min < 0.5 else "normal")
# Iso-impulse lines I = 12, 18, 24, 48
tp_line = np.logspace(np.log10(0.4), np.log10(9.5), 100)
for Iv, ls, col in [(6, ":", "navy"), (13.3, "--", "crimson"), (48, "-.", "purple")]:
    ax1.plot(tp_line, Iv / tp_line, ls=ls, color=col, lw=1.3, label=f"I = {Iv:g}")
ax1.set_xscale("log"); ax1.set_yscale("log")
ax1.set_xlim(0.38, 10.5); ax1.set_ylim(2.2, 65)
ax1.set_xlabel("Pulse duration  τp / τadv")
ax1.set_ylabel("Pulse amplitude  A = ΔQ / Q₀")
ax1.set_title("(a) 2D phase diagram: min CMB dipolarity fdip(ℓ≤12)")
ax1.legend(fontsize=8, loc="upper right")
ax1.grid(True, which="both", alpha=0.25)
cb = plt.colorbar(sc, ax=ax1, label="min fdip(ℓ≤12)")

# Panel b: Collapse onto impulse I = A * tau_p/tau_adv vs steady-state markers
ax2.scatter(ptab.I, ptab.fdip_min, c=np.log10(ptab.tp), cmap="viridis", s=75, edgecolors="k",
            label="3D pulse runs (color: log₁₀ τp/τadv)", zorder=3)
I_fit = np.logspace(0.1, 2.05, 100)
p_fit = np.polyfit(np.log(ptab.I), np.log(ptab.fdip_min), 1)
ax2.plot(I_fit, np.exp(p_fit[1]) * I_fit ** p_fit[0], "k--", lw=1.5,
         label=f"Power fit: {np.exp(p_fit[1]):.2f}·I^({p_fit[0]:.3f}) (log-lin R²={np.corrcoef(np.log(ptab.I), ptab.fdip_min)[0,1]**2:.3f})")
ax2.axhline(0.5, color="crimson", ls=":", lw=1.2, label="CMB dipole–multipole (fdip=0.50)")
# Also plot steady-state reference horizontal lines on right edge
for Ra_s, col in [(350, "gray"), (550, "brown"), (800, "darkred")]:
    ds = pd.read_csv(f"{SRC}/steady_E3_Ra{Ra_s}.csv")
    fv = ds.fdip_l12[ds.t >= 0.6].mean()
    ax2.annotate(f"Steady Ra={Ra_s}", xy=(96, fv), xytext=(36, fv + 0.018),
                 fontsize=7, color=col, arrowprops=dict(arrowstyle="-", color=col, lw=0.7))
ax2.set_xscale("log")
ax2.set_xlabel("Total buoyancy impulse  I = A · (τp / τadv)")
ax2.set_ylabel("min CMB Dipolarity  fdip(ℓ ≤ 12)")
ax2.set_title("(b) Master-curve collapse onto buoyancy impulse I")
ax2.legend(fontsize=7.8, loc="lower left")
ax2.grid(True, which="both", alpha=0.25)
plt.tight_layout()
plt.savefig(f"{OUT}/fig2_phase_diagram_impulse.png")
plt.close()

# --- Figure 3: Compositional (PrC=4) vs Thermal (PrT=1) & BC T-jump + Steady Ro_l failure ---
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.7))
comp_items = [
    ("p_A12_tp1p0",         "Vol thermal (Pr=1, τp=1)",    "#1f77b4", "-"),
    ("comp_A12_tp1p0_PrC4", "Vol comp (PrC=4, τp=1)",      "#d62728", "-"),
    ("bc_A12_tp1p0_Tjump",  "BC T-jump (ΔT=5, τp=1)",      "#2ca02c", "--"),
    ("p_A12_tp2p0",         "Vol thermal (Pr=1, τp=2)",    "#1f77b4", ":"),
    ("comp_A12_tp2p0_PrC4", "Vol comp (PrC=4, τp=2)",      "#d62728", ":"),
]
for nm, lab, col, ls in comp_items:
    df = pd.read_csv(f"{SRC}/{nm}.csv")
    t_adv = (df.t - 0.05) / 0.085
    ax1.plot(t_adv, df.fdip_l12, color=col, ls=ls, lw=1.8, label=lab)
ax1.axhline(0.5, color="k", ls=":", lw=0.8)
ax1.set_xlim(-0.5, 9.0)
ax1.set_xlabel("(t − t₀) / τadv")
ax1.set_ylabel("CMB Dipolarity  fdip(ℓ ≤ 12)")
ax1.set_title("(a) Thermal vs compositional (PrC=4) vs ICB T-jump")
ax1.legend(fontsize=7.8)
ax1.grid(alpha=0.3)

# Panel b: Steady criteria fail for brief pulses! Plot fdip_min vs Rol_max
sc2 = ax2.scatter(ptab.Rol_max, ptab.fdip_min, c=np.log2(ptab.tp), cmap="plasma", s=85, edgecolors="k",
                  label="Transient pulses (color: log₂ τp/τadv)", zorder=3)
# Steady curve
s_rol, s_fdip = [], []
for Ra_s, nm in [(150,"ctrl_Ra150_A0"),(350,"steady_E3_Ra350"),(550,"steady_E3_Ra550"),(800,"steady_E3_Ra800")]:
    ds = pd.read_csv(f"{SRC}/{nm}.csv")
    tl = ds[ds.t >= 0.5 * ds.t.max()]
    s_rol.append(tl.Rol.mean()); s_fdip.append(tl.fdip_l12.mean())
ax2.plot(s_rol, s_fdip, "ks-", lw=1.8, ms=6, label="Steady-state curve (Ra=150..800)", zorder=4)
ax2.axvline(0.12, color="crimson", ls=":", lw=1.2, label="CA06 steady Roℓ = 0.12")
ax2.axhline(0.50, color="gray", ls="--", lw=1.0)
ax2.set_xlabel("Peak (or steady mean) local Rossby number  Roℓ")
ax2.set_ylabel("Min (or steady mean) CMB fdip(ℓ ≤ 12)")
ax2.set_title("(b) Transient pulses vs steady-state Roℓ criterion")
ax2.legend(fontsize=7.8, loc="lower left")
ax2.grid(alpha=0.3)
plt.colorbar(sc2, ax=ax2, label="log₂(τp / τadv)")
plt.tight_layout()
plt.savefig(f"{OUT}/fig3_comp_and_rol_failure.png")
plt.close()

# --- Figure 4: Naive steady dipole scaling (CA06) vs actual 3D peak & delayed sag ---
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.6))
A_vals = np.sort(ptab.A.unique())
A_line = np.linspace(1, 55, 200)
ax1.plot(A_line, (A_line + 1) ** (1.0 / 3.0), "k--", lw=1.6, label="Steady CA06: (A+1)^(1/3)")
for tp_v, col, mk in [(0.5, "#1f77b4", "o"), (1.0, "#ff7f0e", "s"), (2.0, "#2ca02c", "^"), (4.0, "#9467bd", "D")]:
    sub = ptab[np.isclose(ptab.tp, tp_v)].sort_values("A")
    ax1.plot(sub.A, np.sqrt(sub.Em_pk), color=col, marker=mk, ls="-", lw=1.3, label=f"Core Brms,max (τp={tp_v})")
    ax1.plot(sub.A, sub.g10_pk, color=col, marker=mk, ls=":", lw=1.3, mfc="white", label=f"CMB |g₁⁰|max (τp={tp_v})" if tp_v == 1.0 else None)
ax1.set_xlabel("Pulse amplitude  A = ΔQ / Q₀")
ax1.set_ylabel("Amplification factor (relative to control)")
ax1.set_title("(a) Core Brms follows steady scaling; CMB dipole muted")
ax1.legend(fontsize=7.3, ncol=1, loc="upper left")
ax1.grid(alpha=0.3)

sc4 = ax2.scatter(ptab.I, ptab.g10_sag, c=ptab.A, cmap="cividis", s=90, edgecolors="k", zorder=3)
plt.colorbar(sc4, ax=ax2, label="Pulse amplitude A = ΔQ / Q₀")
ax2.axhline(1.0, color="k", ls=":", lw=0.9)
ax2.set_xscale("log")
ax2.set_xlabel("Total buoyancy impulse  I = A · (τp / τadv)")
ax2.set_ylabel("Delayed dipole sag  min |g₁⁰| / |g₁⁰|ctrl")
ax2.set_title("(b) Post-pulse axial dipole sag deepens with impulse I")
ax2.grid(True, which="both", alpha=0.25)
plt.tight_layout()
plt.savefig(f"{OUT}/fig4_scaling_vs_sag.png")
plt.close()
print("Saved fig1..fig4 to", OUT)
