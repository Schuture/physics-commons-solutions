#!/usr/bin/env python3
"""
make_p3876_figs.py - Recompute 15-pulse summary (with true interior post-pulse sag
minima), regressions/bootstrap CIs, matched-grid L=24 vs L=31 convergence tables,
and all 4 figures directly from data/.
"""
import json
import os
import re
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"font.size": 10, "axes.titlesize": 11, "figure.dpi": 150})

DIR = os.path.dirname(os.path.abspath(__file__))
SRC = sys.argv[1] if len(sys.argv) > 1 else os.path.join(DIR, "data")
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.join(DIR, "figures")
os.makedirs(OUT, exist_ok=True)

TAU_ADV = 0.082  # 1 / Re_mean from spinup_E3_Ra150.csv (Re_mean = 12.23)

ctrl24 = pd.read_csv(os.path.join(SRC, "ctrl_Ra150_A0.csv"))
ctrl31 = pd.read_csv(os.path.join(SRC, "conv_L31_ctrl.csv"))

pnames = [
    "p_A3_tp0p5", "p_A3_tp1p0",
    "p_A6_tp0p5", "p_A6_tp1p0", "p_A6_tp2p0", "p_A6_tp4p0",
    "p_A12_tp0p5", "p_A12_tp1p0", "p_A12_tp2p0", "p_A12_tp4p0", "p_A12_tp8p0",
    "p_A24_tp0p5", "p_A24_tp1p0", "p_A24_tp2p0",
    "p_A48_tp0p5",
]


def eval_pulse(df, ctrl, A, tp, name):
    dur = tp * TAU_ADV
    g10_c = np.interp(df["t"], ctrl["t"], np.abs(ctrl["g10_cmb"]))
    em_c = np.interp(df["t"], ctrl["t"], ctrl["Emag"])
    dr = np.abs(df["g10_cmb"]) / g10_c
    er = df["Emag"] / em_c
    wp = (df["t"] >= 0.05) & (df["t"] <= 0.05 + dur + 0.10)
    post_mask = df["t"] >= 0.05
    post = df[post_mask]
    dt_arr = np.diff(df["t"].values, prepend=df["t"].values[0])
    t_multi = float(np.sum(dt_arr[(df["t"] >= 0.05) & (df["fdip_l12"] < 0.5)]))
    s0 = np.sign(df["g10_cmb"].iloc[0])
    rev = int(np.any(np.sign(post["g10_cmb"].values) * s0 < 0))
    idx_sag = df.index[post_mask][int(np.argmin(dr[post_mask].values))]
    g10_sag = float(dr.loc[idx_sag])
    t_sag = float(df.loc[idx_sag, "t"])
    t_end = float(df["t"].max())
    g10_end = float(dr.iloc[-1])
    sag_interior = int((t_sag < t_end - 1e-6) and (g10_end > g10_sag))
    return {
        "name": name, "A": A, "tp": tp, "I": A * tp,
        "t_end": t_end,
        "Ek_amp": float(post["Ekin"].max() / df[df["t"] <= 0.05]["Ekin"].iloc[0]),
        "Em_pk": float(er[wp].max()),
        "g10_pk": float(dr[wp].max()),
        "g10_sag": g10_sag,
        "t_sag": t_sag,
        "g10_end": g10_end,
        "sag_interior": sag_interior,
        "Rol_max": float(post["Rol"].max()),
        "M_min": float(post["M_ratio"].min()),
        "fdip_min": float(post["fdip_l12"].min()),
        "fdip_surf_min": float(post["fdip_surf_e"].min()),
        "tilt_max_deg": float(post["tilt_deg"].max()),
        "t_multi": t_multi,
        "reversed": rev,
    }


rows = []
for nm in pnames:
    fp = os.path.join(SRC, f"{nm}.csv")
    if not os.path.exists(fp):
        raise FileNotFoundError(f"Missing primary pulse CSV: {fp}")
    df = pd.read_csv(fp)
    m = re.match(r"p_A(\d+)_tp(\d)p(\d)", nm)
    A = float(m.group(1))
    tp = float(m.group(2)) + 0.1 * float(m.group(3))
    rows.append(eval_pulse(df, ctrl24, A, tp, nm))

ptab = pd.DataFrame(rows)
ptab.to_csv(os.path.join(SRC, "pulse_grid_summary.csv"), index=False)

# --- Grid convergence summary (L=24 vs L=31, matched controls, through true sag minima) ---
p24_6 = pd.read_csv(os.path.join(SRC, "p_A6_tp1p0.csv"))
p31_6 = pd.read_csv(os.path.join(SRC, "conv_L31_A6_tp1p0.csv"))
p24_12 = pd.read_csv(os.path.join(SRC, "p_A12_tp1p0.csv"))
p31_12 = pd.read_csv(os.path.join(SRC, "conv_L31_A12_tp1p0.csv"))

conv_rows = []
for label, A, tp, d24, d31 in [
    ("I=6 (A=6, tp=1.0)", 6.0, 1.0, p24_6, p31_6),
    ("I=12 (A=12, tp=1.0)", 12.0, 1.0, p24_12, p31_12),
]:
    r24 = eval_pulse(d24, ctrl24, A, tp, f"L24_A{int(A)}_tp1p0")
    r31 = eval_pulse(d31, ctrl31, A, tp, f"L31_A{int(A)}_tp1p0")
    for d, c, r in [(d24, ctrl24, r24), (d31, ctrl31, r31)]:
        rat_all = np.abs(d["g10_cmb"]) / np.interp(d["t"], c["t"], np.abs(c["g10_cmb"]))
        r["g10_at_060"] = float(np.interp(0.60, d["t"], rat_all))
        sub90 = d[(d["t"] >= 0.05) & (d["t"] <= 0.9001)]
        rat90 = np.abs(sub90["g10_cmb"]) / np.interp(sub90["t"], c["t"], np.abs(c["g10_cmb"]))
        r["g10_sag_090"] = float(rat90.min())
    for grid_lbl, r in [("L=24 (24,25,36,64)", r24), ("L=31 (31,33,48,128)", r31)]:
        r_out = dict(r)
        r_out["case"] = label
        r_out["grid"] = grid_lbl
        conv_rows.append(r_out)
conv_df = pd.DataFrame(conv_rows)
conv_df.to_csv(os.path.join(SRC, "grid_convergence_summary.csv"), index=False)

# --- Regression & 5000-sample bootstrap statistics ---
rng = np.random.default_rng(2026)
logI = np.log(ptab["I"].values)
logA = np.log(ptab["A"].values)
logtp = np.log(ptab["tp"].values)
fd = ptab["fdip_min"].values
logfd = np.log(fd)

slope, intercept = np.polyfit(logI, logfd, 1)
c0 = float(np.exp(intercept))
Ic_fit = float((0.5 / c0) ** (1.0 / slope))

# 2-var log-log regression: log fd = b0 + bA log A + btp log tp
X2 = np.column_stack([np.ones_like(logA), logA, logtp])
beta2, *_ = np.linalg.lstsq(X2, logfd, rcond=None)
pred2 = X2 @ beta2
r2_2var = float(1.0 - np.sum((logfd - pred2) ** 2) / np.sum((logfd - logfd.mean()) ** 2))
exp_ratio = float(beta2[2] / beta2[1])

B = 5000
boot_Ic = []
boot_rat = []
n = len(ptab)
for _ in range(B):
    idx = rng.integers(0, n, size=n)
    if np.std(logI[idx]) < 1e-12:
        continue
    s_b, i_b = np.polyfit(logI[idx], logfd[idx], 1)
    if s_b < -1e-4:
        boot_Ic.append(float((0.5 / np.exp(i_b)) ** (1.0 / s_b)))
    Xb = X2[idx]
    if np.linalg.matrix_rank(Xb) == 3:
        bb, *_ = np.linalg.lstsq(Xb, logfd[idx], rcond=None)
        if abs(bb[1]) > 1e-4:
            boot_rat.append(float(bb[2] / bb[1]))

# Power-law fits for Ek_amp, Rol_max, M_min
p_ek = np.polyfit(logA, np.log(ptab["Ek_amp"].values), 1)
p_rol = np.polyfit(logA, np.log(ptab["Rol_max"].values), 1)
p_m = np.polyfit(logA, np.log(ptab["M_min"].values), 1)

# Shift in I_c from L=31 fdip_min offset at I=12
dfdip_12 = float(conv_df.loc[conv_df["name"] == "L31_A12_tp1p0", "fdip_min"].iloc[0]
                 - conv_df.loc[conv_df["name"] == "L24_A12_tp1p0", "fdip_min"].iloc[0])
dfdip_6 = float(conv_df.loc[conv_df["name"] == "L31_A6_tp1p0", "fdip_min"].iloc[0]
                - conv_df.loc[conv_df["name"] == "L24_A6_tp1p0", "fdip_min"].iloc[0])
Ic_shift_12 = float(((0.5 - dfdip_12) / c0) ** (1.0 / slope))

min_sag_row = ptab.loc[ptab["g10_sag"].idxmin()]
c_l24_6 = conv_df[conv_df["name"] == "L24_A6_tp1p0"].iloc[0]
c_l31_6 = conv_df[conv_df["name"] == "L31_A6_tp1p0"].iloc[0]
c_l24_12 = conv_df[conv_df["name"] == "L24_A12_tp1p0"].iloc[0]
c_l31_12 = conv_df[conv_df["name"] == "L31_A12_tp1p0"].iloc[0]

stats = {
    "n_pulses": int(n),
    "tau_adv": TAU_ADV,
    "n_sag_interior": int(ptab["sag_interior"].sum()),
    "non_interior_runs": ptab.loc[ptab["sag_interior"] == 0, "name"].tolist(),
    "l31_I12_sag_interior": bool(c_l31_12["sag_interior"]),
    "l31_I6_sag_interior_090": bool(c_l31_6["sag_interior"]),
    "c0": round(c0, 5),
    "exponent_I": round(float(slope), 5),
    "Ic_fit": round(Ic_fit, 3),
    "Ic_boot_median": round(float(np.median(boot_Ic)), 3),
    "Ic_boot_ci95": [round(float(np.percentile(boot_Ic, 2.5)), 3),
                     round(float(np.percentile(boot_Ic, 97.5)), 3)],
    "r2_logI_lin": round(float(np.corrcoef(logI, fd)[0, 1] ** 2), 4),
    "r2_logI_log": round(float(np.corrcoef(logI, logfd)[0, 1] ** 2), 4),
    "r2_logA_lin": round(float(np.corrcoef(logA, fd)[0, 1] ** 2), 4),
    "r2_logtp_lin": round(float(np.corrcoef(logtp, fd)[0, 1] ** 2), 4),
    "r2_logRol_lin": round(float(np.corrcoef(np.log(ptab["Rol_max"]), fd)[0, 1] ** 2), 4),
    "r2_logM_lin": round(float(np.corrcoef(np.log(ptab["M_min"]), fd)[0, 1] ** 2), 4),
    "two_var_c0": round(float(np.exp(beta2[0])), 4),
    "two_var_aA": round(float(beta2[1]), 4),
    "two_var_atp": round(float(beta2[2]), 4),
    "two_var_r2_log": round(r2_2var, 4),
    "two_var_ratio": round(exp_ratio, 4),
    "two_var_ratio_ci95": [round(float(np.percentile(boot_rat, 2.5)), 4),
                           round(float(np.percentile(boot_rat, 97.5)), 4)],
    "Ek_amp_fit": [round(float(np.exp(p_ek[1])), 4), round(float(p_ek[0]), 4),
                   round(float(np.corrcoef(logA, np.log(ptab["Ek_amp"]))[0, 1] ** 2), 4)],
    "Rol_fit": [round(float(np.exp(p_rol[1])), 4), round(float(p_rol[0]), 4),
                round(float(np.corrcoef(logA, np.log(ptab["Rol_max"]))[0, 1] ** 2), 4)],
    "M_min_fit": [round(float(np.exp(p_m[1])), 4), round(float(p_m[0]), 4),
                  round(float(np.corrcoef(logA, np.log(ptab["M_min"]))[0, 1] ** 2), 4)],
    "g10_pk_range": [round(float(ptab["g10_pk"].min()), 4), round(float(ptab["g10_pk"].max()), 4)],
    "Em_pk_range": [round(float(ptab["Em_pk"].min()), 4), round(float(ptab["Em_pk"].max()), 4)],
    "g10_sag_min": round(float(min_sag_row["g10_sag"]), 4),
    "g10_sag_min_run": str(min_sag_row["name"]),
    "g10_sag_min_t": round(float(min_sag_row["t_sag"]), 4),
    "fdip_surf_min_all": round(float(ptab["fdip_surf_min"].min()), 4),
    "dfdip_L31_minus_L24_I6": round(dfdip_6, 4),
    "dfdip_L31_minus_L24_I12": round(dfdip_12, 4),
    "Ic_shifted_by_I12_offset": round(Ic_shift_12, 2),
    "I6_sag_L24": [round(float(c_l24_6["g10_sag"]), 4), round(float(c_l24_6["t_sag"]), 4)],
    "I6_sag_L31": [round(float(c_l31_6["g10_sag"]), 4), round(float(c_l31_6["t_sag"]), 4)],
    "I12_sag_L24": [round(float(c_l24_12["g10_sag"]), 4), round(float(c_l24_12["t_sag"]), 4)],
    "I12_sag_L31": [round(float(c_l31_12["g10_sag"]), 4), round(float(c_l31_12["t_sag"]), 4)],
}
with open(os.path.join(SRC, "fit_stats.json"), "w") as f:
    json.dump(stats, f, indent=2)
print("FIT STATS:", json.dumps(stats, indent=2))

# --- Figure 1: Time series of pulse surge, muted CMB dipole boost, delayed sag & recovery, and Ro_l ---
fig, axes = plt.subplots(2, 2, figsize=(11.8, 7.8), sharex=True)
curves = [
    ("ctrl_Ra150_A0", "Control (A=0)",           "k--",     1.4),
    ("p_A6_tp1p0",    "A=6, τp=1 τadv (I=6)",    "#2ca02c", 1.8),
    ("p_A12_tp1p0",   "A=12, τp=1 τadv (I=12)",  "#1f77b4", 1.8),
    ("p_A24_tp1p0",   "A=24, τp=1 τadv (I=24)",  "#ff7f0e", 1.8),
    ("p_A48_tp0p5",   "A=48, τp=0.5 τadv (I=24)","#e377c2", 1.8),
    ("p_A12_tp4p0",   "A=12, τp=4 τadv (I=48)",  "#9467bd", 1.8),
    ("p_A12_tp8p0",   "A=12, τp=8 τadv (I=96)",  "#8c564b", 1.8),
]
for nm, lab, sty, lw in curves:
    fp = os.path.join(SRC, f"{nm}.csv")
    df = pd.read_csv(fp)
    t_adv = (df["t"] - 0.05) / TAU_ADV
    g10_c = np.interp(df["t"], ctrl24["t"], np.abs(ctrl24["g10_cmb"]))
    em_c = np.interp(df["t"], ctrl24["t"], ctrl24["Emag"])
    ratio = np.abs(df["g10_cmb"]) / g10_c
    axes[0, 0].plot(t_adv, df["Emag"] / em_c, sty, label=lab, lw=lw)
    axes[0, 1].plot(t_adv, ratio, sty, label=lab, lw=lw)
    if nm != "ctrl_Ra150_A0":
        pm = df["t"] >= 0.05
        im = df.index[pm][int(np.argmin(ratio[pm].values))]
        axes[0, 1].scatter([(df.loc[im, "t"] - 0.05) / TAU_ADV], [ratio.loc[im]],
                           s=32, color=sty, edgecolors="k", zorder=5)
    axes[1, 0].plot(t_adv, df["fdip_l12"], sty, label=lab, lw=lw)
    axes[1, 1].plot(t_adv, df["Rol"], sty, label=lab, lw=lw)

max_tadv = max((pd.read_csv(os.path.join(SRC, "p_A12_tp8p0.csv"))["t"].max() - 0.05) / TAU_ADV, 14.0)
for ax in axes.flat:
    ax.axvspan(0, 1.0, color="gray", alpha=0.14, label="τp=1 τadv pulse" if ax is axes[0, 0] else None)
    ax.set_xlim(-0.5, max_tadv + 0.3)
    ax.grid(alpha=0.3)
axes[0, 0].set_ylabel("Core Magnetic Energy  Emag / Emag,ctrl")
axes[0, 0].set_title(f"(a) Internal core magnetic energy surge (up to {ptab.Em_pk.max():.2f}×)")
axes[0, 0].legend(fontsize=7.3, loc="upper right")
axes[0, 1].set_ylabel("CMB Axial Dipole  |g₁⁰| / |g₁⁰|ctrl")
axes[0, 1].axhline(1.0, color="k", ls=":", lw=0.8)
axes[0, 1].set_title(f"(b) Boost {ptab.g10_pk.min():.2f}–{ptab.g10_pk.max():.2f}×, sag minima & recovery (I=96: {ptab.g10_sag.min():.2f}× @ t=1.70)", fontsize=10)
axes[1, 0].set_ylabel("CMB Dipolarity  fdip (ℓ ≤ 12)")
axes[1, 0].axhline(0.5, color="crimson", ls=":", lw=1.1, label="fdip = 0.50")
axes[1, 0].legend(fontsize=8, loc="lower right")
axes[1, 0].set_xlabel("Time since pulse onset  (t − t₀) / τadv")
axes[1, 0].set_title("(c) Transient dipole–multipole dip & recovery")
axes[1, 1].set_ylabel("Local Rossby Number  Roℓ")
axes[1, 1].axhline(0.12, color="crimson", ls=":", lw=1.1, label="Steady Roℓ ≈ 0.12")
axes[1, 1].legend(fontsize=8, loc="upper right")
axes[1, 1].set_xlabel("Time since pulse onset  (t − t₀) / τadv")
axes[1, 1].set_title("(d) Instantaneous Roℓ exceeds 0.12 even without collapse")
plt.tight_layout()
plt.savefig(os.path.join(OUT, "fig1_pulse_timeseries.png"))
plt.close()

# --- Figure 2: 2D Phase diagram + Impulse collapse ---
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.9))
sc = ax1.scatter(ptab["tp"], ptab["A"], c=ptab["fdip_min"], cmap="RdYlBu", vmin=0.28, vmax=0.75,
                 s=420 + 200 * (ptab["fdip_min"] < 0.5), edgecolors="k", linewidths=1.0, zorder=3)
for _, r in ptab.iterrows():
    ax1.annotate(f"{r.fdip_min:.2f}", (r.tp, r.A), fontsize=7.5, ha="center", va="center",
                 color="k", fontweight="bold" if r.fdip_min < 0.5 else "normal")
tp_line = np.logspace(np.log10(0.4), np.log10(9.5), 100)
for Iv, ls, col in [(6, ":", "navy"), (Ic_fit, "--", "crimson"), (48, "-.", "purple")]:
    ax1.plot(tp_line, Iv / tp_line, ls=ls, color=col, lw=1.3, label=f"I = {Iv:.1f}" if Iv == Ic_fit else f"I = {int(Iv)}")
ax1.set_xscale("log")
ax1.set_yscale("log")
ax1.set_xlim(0.38, 10.5)
ax1.set_ylim(2.2, 65)
ax1.set_xlabel("Pulse duration  τp / τadv")
ax1.set_ylabel("Pulse amplitude  A = ΔQ / Q₀")
ax1.set_title("(a) 2D phase diagram (L=24): min CMB fdip(ℓ ≤ 12)")
ax1.legend(fontsize=8, loc="upper right")
ax1.grid(True, which="both", alpha=0.25)
plt.colorbar(sc, ax=ax1, label="min fdip(ℓ ≤ 12)")

ax2.scatter(ptab["I"], ptab["fdip_min"], c=np.log10(ptab["tp"]), cmap="viridis", s=75, edgecolors="k",
            label="L=24 pulse runs (color: log₁₀ τp/τadv)", zorder=3)
l31_sub = conv_df[conv_df["name"].str.startswith("L31_")]
ax2.scatter(l31_sub["I"], l31_sub["fdip_min"], marker="*", s=220, color="crimson", edgecolors="k",
            zorder=5, label="L=31 finer-grid checks (I=6, 12)")
I_fit = np.logspace(0.1, 2.05, 100)
ax2.plot(I_fit, c0 * I_fit ** slope, "k--", lw=1.5,
         label=f"L=24 fit: {c0:.2f}·I^({slope:.3f}) (log-lin R²={stats['r2_logI_lin']:.3f})")
ax2.axhline(0.5, color="crimson", ls=":", lw=1.2, label="CMB dipole–multipole (fdip=0.50)")
ax2.set_xscale("log")
ax2.set_xlabel("Total buoyancy impulse  I = A · (τp / τadv)")
ax2.set_ylabel("min CMB Dipolarity  fdip(ℓ ≤ 12)")
ax2.set_title("(b) Collapse onto buoyancy impulse I with L=31 checks")
ax2.legend(fontsize=7.6, loc="lower left")
ax2.grid(True, which="both", alpha=0.25)
plt.tight_layout()
plt.savefig(os.path.join(OUT, "fig2_phase_diagram_impulse.png"))
plt.close()

# --- Figure 3: Grid convergence of dipole sag through true minima & recovery (L=24 vs L=31) + Ro_l ---
fig, axes = plt.subplots(2, 2, figsize=(11.8, 7.8))

r24_12 = np.abs(p24_12["g10_cmb"]) / np.interp(p24_12["t"], ctrl24["t"], np.abs(ctrl24["g10_cmb"]))
r31_12 = np.abs(p31_12["g10_cmb"]) / np.interp(p31_12["t"], ctrl31["t"], np.abs(ctrl31["g10_cmb"]))
r24_6 = np.abs(p24_6["g10_cmb"]) / np.interp(p24_6["t"], ctrl24["t"], np.abs(ctrl24["g10_cmb"]))
r31_6 = np.abs(p31_6["g10_cmb"]) / np.interp(p31_6["t"], ctrl31["t"], np.abs(ctrl31["g10_cmb"]))
tmax_conv = min(float(p31_12["t"].max()), float(p31_6["t"].max()))

# (a) I=12 dipole sag L=24 vs L=31
ax = axes[0, 0]
ax.plot(p24_12["t"], r24_12, "#1f77b4", lw=2.0,
        label=f"L=24 / L=24 ctrl (min {c_l24_12['g10_sag']:.3f} @ t={c_l24_12['t_sag']:.2f})")
ax.plot(p31_12["t"], r31_12, "#d62728", lw=2.0, ls="--",
        label=f"L=31 / L=31 ctrl (min {c_l31_12['g10_sag']:.3f} @ t={c_l31_12['t_sag']:.2f})")
ax.scatter([c_l24_12["t_sag"]], [c_l24_12["g10_sag"]], s=70, color="#1f77b4", edgecolors="k", zorder=5)
ax.scatter([c_l31_12["t_sag"]], [c_l31_12["g10_sag"]], s=140, marker="*", color="#d62728", edgecolors="k", zorder=6)
ax.axvspan(0.05, 0.05 + TAU_ADV, color="gray", alpha=0.15, label="Pulse window")
ax.axhline(1.0, color="k", ls=":", lw=0.8)
ax.set_xlim(0, max(tmax_conv, 0.90))
ax.set_ylabel("|g₁⁰| / |g₁⁰|ctrl (matched grid)")
ax.set_xlabel("Time  t (τν)")
ax.set_title("(a) I=12 (A=12, τp=τadv): true sag minima & recovery (L=24 vs L=31)")
ax.legend(fontsize=7.7, loc="upper right")
ax.grid(alpha=0.3)

# (b) I=6 dipole sag L=24 vs L=31
ax = axes[0, 1]
ax.plot(p24_6["t"], r24_6, "#2ca02c", lw=2.0,
        label=f"L=24 / L=24 ctrl (min {c_l24_6['g10_sag']:.3f} @ t={c_l24_6['t_sag']:.2f})")
ax.plot(p31_6["t"], r31_6, "#ff7f0e", lw=2.0, ls="--",
        label=f"L=31 / L=31 ctrl (min {c_l31_6['g10_sag']:.3f} @ t={c_l31_6['t_sag']:.2f})")
ax.scatter([c_l24_6["t_sag"]], [c_l24_6["g10_sag"]], s=70, color="#2ca02c", edgecolors="k", zorder=5)
ax.scatter([c_l31_6["t_sag"]], [c_l31_6["g10_sag"]], s=140, marker="*", color="#ff7f0e", edgecolors="k", zorder=6)
ax.axvspan(0.05, 0.05 + TAU_ADV, color="gray", alpha=0.15, label="Pulse window")
ax.axhline(1.0, color="k", ls=":", lw=0.8)
ax.set_xlim(0, max(tmax_conv, 0.90))
ax.set_ylabel("|g₁⁰| / |g₁⁰|ctrl (matched grid)")
ax.set_xlabel("Time  t (τν)")
ax.set_title("(b) I=6 (A=6, τp=τadv): L=24 & L=31 trough ~0.715 (t=0.56–0.76)")
ax.legend(fontsize=7.7, loc="upper right")
ax.grid(alpha=0.3)

# (c) fdip_l12 L=24 vs L=31 (I=6, I=12, and matched controls)
ax = axes[1, 0]
ax.plot(ctrl24["t"], ctrl24["fdip_l12"], "k-", lw=1.3, label="Control L=24")
ax.plot(ctrl31["t"], ctrl31["fdip_l12"], "k:", lw=1.6, label="Control L=31")
ax.plot(p24_6["t"], p24_6["fdip_l12"], "#2ca02c", lw=1.7, label="I=6 L=24")
ax.plot(p31_6["t"], p31_6["fdip_l12"], "#ff7f0e", lw=1.7, ls="--", label="I=6 L=31")
ax.plot(p24_12["t"], p24_12["fdip_l12"], "#1f77b4", lw=1.7, label="I=12 L=24")
ax.plot(p31_12["t"], p31_12["fdip_l12"], "#d62728", lw=1.7, ls="--", label="I=12 L=31")
ax.axhline(0.50, color="crimson", ls=":", lw=1.0)
ax.set_xlim(0, max(tmax_conv, 0.90))
ax.set_xlabel("Time  t (τν)")
ax.set_ylabel("CMB Dipolarity  fdip(ℓ ≤ 12)")
ax.set_title("(c) Matched-control & pulse dipolarity (L=24 vs L=31)")
ax.legend(fontsize=7.3, ncol=2, loc="lower right")
ax.grid(alpha=0.3)

# (d) Failure of steady Ro_l criterion for brief pulses
ax = axes[1, 1]
sc2 = ax.scatter(ptab["Rol_max"], ptab["fdip_min"], c=np.log2(ptab["tp"]), cmap="plasma",
                 s=85, edgecolors="k", label="Transient L=24 pulses (color: log₂ τp/τadv)", zorder=3)
ax.scatter(l31_sub["Rol_max"], l31_sub["fdip_min"], marker="*", s=200, color="cyan",
           edgecolors="k", zorder=5, label="L=31 checks (I=6, 12)")
ax.axvline(0.12, color="crimson", ls=":", lw=1.3, label="Steady CA06 Roℓ ≈ 0.12")
ax.axhline(0.50, color="gray", ls="--", lw=1.0)
ax.set_xlabel("Peak local Rossby number  Roℓ,max")
ax.set_ylabel("Min CMB dipolarity  fdip(ℓ ≤ 12)")
ax.set_title("(d) Brief pulses violate steady Roℓ ≈ 0.12 breakdown threshold")
ax.legend(fontsize=7.6, loc="lower left")
ax.grid(alpha=0.3)
plt.colorbar(sc2, ax=ax, label="log₂(τp / τadv)")

plt.tight_layout()
plt.savefig(os.path.join(OUT, "fig3_grid_convergence_sag.png"))
plt.close()

# --- Figure 4: Naive steady dipole scaling (CA06) vs actual 3D peak & true delayed sag minima ---
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.7))
A_line = np.linspace(1, 55, 200)
ax1.plot(A_line, (A_line + 1) ** (1.0 / 3.0), "k--", lw=1.6, label="Steady CA06: (A+1)^(1/3)")
for tp_v, col, mk in [(0.5, "#1f77b4", "o"), (1.0, "#ff7f0e", "s"), (2.0, "#2ca02c", "^"), (4.0, "#9467bd", "D")]:
    sub = ptab[np.isclose(ptab["tp"], tp_v)].sort_values("A")
    if len(sub) == 0:
        continue
    ax1.plot(sub["A"], np.sqrt(sub["Em_pk"]), color=col, marker=mk, ls="-", lw=1.3, label=f"Core Brms,max (τp={tp_v})")
    ax1.plot(sub["A"], sub["g10_pk"], color=col, marker=mk, ls=":", lw=1.3, mfc="white",
             label="CMB |g₁⁰|max (τp=1.0)" if tp_v == 1.0 else None)
ax1.set_xlabel("Pulse amplitude  A = ΔQ / Q₀")
ax1.set_ylabel("Amplification factor (relative to control)")
ax1.set_title("(a) Core Brms surges; CMB axial dipole stays muted")
ax1.legend(fontsize=7.5, loc="upper left")
ax1.grid(alpha=0.3)

sc4 = ax2.scatter(ptab["I"], ptab["g10_sag"], c=ptab["A"], cmap="cividis", s=90, edgecolors="k",
                  zorder=3, label=f"L=24 sweep ({len(ptab)} pulses; I=96 still declining @ t=1.70)")
ax2.scatter(l31_sub["I"], l31_sub["g10_sag"], marker="*", s=240, color="crimson", edgecolors="k",
            zorder=5, label="L=31 matched-control checks (I=6, 12)")
plt.colorbar(sc4, ax=ax2, label="Pulse amplitude A = ΔQ / Q₀")
ax2.axhline(1.0, color="k", ls=":", lw=0.9)
ax2.set_xscale("log")
ax2.set_xlabel("Total buoyancy impulse  I = A · (τp / τadv)")
ax2.set_ylabel("Delayed sag minimum  min |g₁⁰| / |g₁⁰|ctrl")
ax2.set_title("(b) Post-pulse axial dipole sag minima vs I (L=24 & L=31)")
ax2.legend(fontsize=7.8, loc="lower left")
ax2.grid(True, which="both", alpha=0.25)
plt.tight_layout()
plt.savefig(os.path.join(OUT, "fig4_scaling_vs_sag.png"))
plt.close()

print("Saved fig1..fig4 to", OUT)
