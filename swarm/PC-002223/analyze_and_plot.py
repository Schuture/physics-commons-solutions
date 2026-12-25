#!/usr/bin/env python3
"""
Post-analysis & figure generation for PC-002223:
  - Matched-c0 and regression-controlled committor partial derivative dq/da|_c
  - Exact WHAM c=0 free-energy profile inspection (amorphous basin check)
  - Supersaturation slope d ln J / d mu (with error bars) for R0 vs R1
  - Clean matplotlib figures in submission/PC-002223/figures/
"""
import csv, json, math, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(OUT_DIR, "data")
FIG_DIR = os.path.join(OUT_DIR, "figures")
WORK_DIR = os.path.abspath(".tmp/nucl-2step")
os.makedirs(FIG_DIR, exist_ok=True)

with open(os.path.join(DATA_DIR, "master_eq_results.json")) as f:
    me = json.load(f)
with open(os.path.join(DATA_DIR, "lattice_results.json")) as f:
    lat = json.load(f)
fields = np.load(os.path.join(DATA_DIR, "master_eq_fields.npz"))

# 1. Exact c0-controlled committor regression (OLS + HC1 SE) and matched c0 in [7, 10]
print("=== c0-CONTROLLED COMMITTOR ANALYSIS ===")
comm_ctrl = {}
for name in ["R0_nonwetting", "R1_wet_fast_rot", "R2_wet_slow_rot", "R3_ripening"]:
    src = os.path.join(WORK_DIR, f"shoot_{name}_committor.csv")
    rows = []
    with open(src) as f:
        for r in csv.DictReader(f):
            rows.append({k: float(v) for k, v in r.items()})
    # Copy compact CSV into submission data/
    dst = os.path.join(DATA_DIR, f"committor_{name}.csv")
    with open(src) as fs, open(dst, "w") as fd:
        fd.write(fs.read())
    c0 = np.array([r["c0"] for r in rows])
    a0 = np.array([r["a0"] for r in rows])
    q = np.array([r["q_hat"] for r in rows])
    X = np.column_stack([np.ones_like(c0), c0, a0])
    beta, *_ = np.linalg.lstsq(X, q, rcond=None)
    resid = q - X @ beta
    n, k = X.shape
    XtX_inv = np.linalg.inv(X.T @ X)
    # HC1 robust covariance
    S = (n / (n - k)) * (X.T * (resid ** 2)) @ X
    cov = XtX_inv @ S @ XtX_inv
    se = np.sqrt(np.diag(cov))
    # Matched c0 slice [7, 10]
    m_lo = (c0 >= 7) & (c0 <= 10)
    a_med = float(np.median(a0[m_lo])) if np.any(m_lo) else 0.0
    low_a = m_lo & (a0 <= a_med)
    hi_a = m_lo & (a0 > a_med)
    q_low = float(np.mean(q[low_a])) if np.any(low_a) else float("nan")
    q_hi = float(np.mean(q[hi_a])) if np.any(hi_a) else float("nan")
    c_low = float(np.mean(c0[low_a])) if np.any(low_a) else float("nan")
    c_hi = float(np.mean(c0[hi_a])) if np.any(hi_a) else float("nan")
    al_m = float(np.mean(a0[low_a])) if np.any(low_a) else float("nan")
    ah_m = float(np.mean(a0[hi_a])) if np.any(hi_a) else float("nan")
    # Logistic-like check: Spearman rank correlation of q with a0 inside c0 in [7,10]
    comm_ctrl[name] = {
        "n_cfg": int(n),
        "ols_intercept": float(beta[0]),
        "ols_dq_dc": float(beta[1]), "ols_dq_dc_se": float(se[1]),
        "ols_dq_da": float(beta[2]), "ols_dq_da_se": float(se[2]),
        "t_dq_da": float(beta[2] / se[2]) if se[2] > 0 else 0.0,
        "matched_c7_10": {
            "n_low": int(np.sum(low_a)), "n_hi": int(np.sum(hi_a)),
            "c_low": c_low, "a_low": al_m, "q_low": q_low,
            "c_hi": c_hi, "a_hi": ah_m, "q_hi": q_hi,
            "delta_q": q_hi - q_low,
        },
    }
    print(f"  {name:18s}: dq/dc={beta[1]:+.4f}+-{se[1]:.4f}, dq/da={beta[2]:+.5f}+-{se[2]:.5f} (t={beta[2]/se[2]:+.2f}) | c0 in [7,10]: (<c>={c_low:.1f},<a>={al_m:.1f},q={q_low:.3f}) -> (<c>={c_hi:.1f},<a>={ah_m:.1f},q={q_hi:.3f}), dq={q_hi-q_low:+.3f}")

# 2. WHAM c=0 profile inspection
print("\n=== WHAM F(c=0, a) PROFILES ===")
for name in ["R0_nonwetting", "R1_wet_fast_rot", "R3_ripening"]:
    prof = lat["us_wham_c0"][name]["F_c0_profile"]
    # sample every ~6th point
    step = max(1, len(prof) // 10)
    pts = [(a, round(F, 2)) for a, F in prof[::step]] + [(prof[-1][0], round(prof[-1][1], 2))]
    # Check any drop > 0.5 kBT after a peak
    vals = [F for _, F in prof]
    as_ = [a for a, _ in prof]
    pk_i = int(np.argmax(vals))
    drop = vals[pk_i] - min(vals[pk_i:]) if pk_i < len(vals) - 1 else 0.0
    print(f"  {name:18s}: max={vals[pk_i]:.2f} at a={as_[pk_i]}, drop_after_max={drop:.2f} | pts={pts}")

# 3. Supersaturation slope d ln J / d mu in 3D lattice-gas (with Poisson SE = 1/sqrt(n_done))
print("\n=== 3D LATTICE-GAS SUPERSATURATION SLOPE d ln J / d mu ===")
ss_slopes = {}
for name in ["R0", "R1"]:
    rows = lat["supersaturation_sweep"][name]
    # Keep well-sampled points (n_done >= 10) for reliable slope, report all!
    mus = np.array([r["mu"] for r in rows if r["n_done"] >= 10])
    lnJ = np.array([math.log(r["J_rate"]) for r in rows if r["n_done"] >= 10])
    se_lnJ = np.array([1.0 / math.sqrt(r["n_done"]) for r in rows if r["n_done"] >= 10])
    w = 1.0 / (se_lnJ ** 2)
    # Weighted linear regression
    xb = np.sum(w * mus) / np.sum(w)
    yb = np.sum(w * lnJ) / np.sum(w)
    slope = float(np.sum(w * (mus - xb) * (lnJ - yb)) / np.sum(w * (mus - xb) ** 2))
    slope_se = float(1.0 / math.sqrt(np.sum(w * (mus - xb) ** 2)))
    # Also all-points including n_done=1 for R1
    mus_all = np.array([r["mu"] for r in rows])
    lnJ_all = np.array([math.log(r["J_rate"]) for r in rows])
    slope_all = float(np.polyfit(mus_all, lnJ_all, 1)[0])
    ss_slopes[name] = {"slope_n10": slope, "slope_n10_se": slope_se, "slope_all": slope_all, "n_pts_used": int(len(mus))}
    print(f"  {name}: d(ln J)/dmu (n_done>=10) = {slope:.2f} +- {slope_se:.2f} ({len(mus)} pts) | all-pts = {slope_all:.2f}")

# Save analysis summary JSON
with open(os.path.join(DATA_DIR, "lattice_analysis.json"), "w") as f:
    json.dump({"committor_controlled": comm_ctrl, "ss_slopes": ss_slopes}, f, indent=2)

# ---------------------------------------------------------------------------
# FIGURE 1: Disguised 1-step (R0a) vs Adiabatic Wetting (R1) vs Dynamic 2-step (R2a)
#           in (n, c) vs orthogonal (c, a) with exact committor q(c, a) contours!
# ---------------------------------------------------------------------------
fig, axes = plt.subplots(2, 3, figsize=(13.5, 7.8))
panels = [
    ("R0a_fake_2step_separable", "R0a: Separable 'fake 2-step'\n(E_th=1.00, A=1.000, η_q=0.000)"),
    ("R1_thermo_adiabatic_2step", "R1: (D_a,D_ord,D_dir)=(60, 0.5, 0.2)\n(E_th=24.1, A=0.991, η_q=0.010)"),
    ("R2a_dynamic_slow_shell", "R2a: same FES, (0.2, 2.0, 0.01)\n(E_th=1358, A=0.092, η_q=0.671)"),
]
for col, (key, title) in enumerate(panels):
    F = fields[key + "_F"]
    q = fields[key + "_q"]
    nc, na = F.shape
    c_arr, a_arr = np.meshgrid(np.arange(nc), np.arange(na), indexing="ij")
    # Row 0: orthogonal (c, a) with exact committor contours
    ax = axes[0, col]
    im = ax.contourf(c_arr, a_arr, np.clip(F, 0, 28), levels=15, cmap="viridis_r")
    cs = ax.contour(c_arr, a_arr, q, levels=[0.1, 0.3, 0.5, 0.7, 0.9], colors="white", linewidths=[0.9, 1.0, 2.0, 1.0, 0.9])
    ax.clabel(cs, fmt="q=%.1f", fontsize=7)
    ax.set_xlim(0, 52); ax.set_ylim(0, 40)
    ax.set_xlabel("Crystal core size c"); ax.set_ylabel("Amorphous shell a = n − c")
    ax.set_title(title, fontsize=9.5)
    # Overlay mean eq vs TPE curve
    crv = me["regime_curves"][key]
    ax.plot(crv["c"], crv["a_eq"], "k--", lw=1.5, label="⟨a⟩_eq(c)")
    ax.plot(crv["c"], crv["a_tpe"], "r-", lw=1.8, label="⟨a⟩_TPE(c)")
    if col == 0:
        ax.legend(loc="upper right", fontsize=7.5, framealpha=0.85)
    # Row 1: projected (n_o = c, n = c + a) showing why naive projection misleads!
    ax2 = axes[1, col]
    ax2.plot(crv["c"], np.array(crv["c"]) + np.array(crv["a_eq"]), "k--", lw=1.6, label="⟨n⟩_eq = c + ⟨a⟩_eq")
    ax2.plot(crv["c"], np.array(crv["c"]) + np.array(crv["a_tpe"]), "r-", lw=1.9, label="⟨n⟩_TPE = c + ⟨a⟩_TPE")
    ax2.plot([0, 52], [0, 52], "gray", ls=":", lw=1.2, label="Bare CNT (n = c)")
    ax2.set_xlim(0, 52); ax2.set_ylim(0, 68)
    ax2.set_xlabel("Crystal-like molecules c (= n_o)")
    ax2.set_ylabel("Largest cluster size n (= c + a)")
    ax2.set_title(f"Projection onto (n_o, n) [Salvalaglio axes]", fontsize=9)
    ax2.grid(alpha=0.25)
    if col == 0:
        ax2.legend(loc="upper left", fontsize=7.5)
plt.tight_layout()
plt.savefig(os.path.join(FIG_DIR, "fig1_master_eq_regimes.png"), dpi=140)
plt.close()

# ---------------------------------------------------------------------------
# FIGURE 2: Supersaturation sweep & Polymorph inversion (exact master eq!)
# ---------------------------------------------------------------------------
fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(13.5, 4.1))
for key, lbl, col in [
    ("R0b_nonwetting", "R0b non-wetting", "C0"),
    ("R1_wetting_adiabatic", "R1 wetting (D_a=60)", "C1"),
    ("R2a_wetting_slow_shell", "R2a wetting (D_a=0.2)", "C3"),
]:
    rows = me["supersaturation_sweep"][key]["rows"]
    ax1.plot([r["inv_lnS2"] for r in rows], [r["ln_kAB"] for r in rows], "o-", color=col, label=lbl, ms=4)
ax1.set_xlabel(r"$1 / (\ln S)^2$"); ax1.set_ylabel(r"$\ln k_{AB}$")
ax1.set_title(r"Rate vs $1/(\ln S)^2$ ($S < S_A = 3.39$)")
ax1.legend(fontsize=8); ax1.grid(alpha=0.25)

for key, lbl, col in [
    ("R0b_nonwetting", "R0b non-wetting", "C0"),
    ("R1_wetting_adiabatic", "R1 wetting (D_a=60)", "C1"),
    ("R2a_wetting_slow_shell", "R2a wetting (D_a=0.2)", "C3"),
]:
    rows = me["supersaturation_sweep"][key]["rows"]
    ax2.plot([r["S"] for r in rows], [r["a_TS"] for r in rows], "s-", color=col, label=lbl, ms=4)
ax2.set_xlabel(r"Supersaturation $S$ ($S_A = 3.39$)"); ax2.set_ylabel(r"$\langle a \rangle_{\mathrm{TS}}$")
ax2.set_title("TS amorphous shell vs S (< S_A)")
ax2.legend(fontsize=8); ax2.grid(alpha=0.25)

pr = me["polymorph_inversion"]
ax3.plot([r["S"] for r in pr], [r["bare_II_minus_I"] for r in pr], "k--o", ms=4, label="Bare CNT (a = 0)")
ax3.plot([r["S"] for r in pr], [r["dF_II_minus_I"] for r in pr], "r-s", ms=4, label="Wetting shell (S < S_A)")
ax3.axhline(0, color="gray", ls=":", lw=1)
ax3.set_xlabel(r"Supersaturation $S$"); ax3.set_ylabel(r"$\beta(\Delta F^*_{II} - \Delta F^*_I)$")
ax3.set_title("Polymorph gap via unstable wetting")
ax3.legend(fontsize=8); ax3.grid(alpha=0.25)
plt.tight_layout()
plt.savefig(os.path.join(FIG_DIR, "fig2_observables_and_polymorph.png"), dpi=140)
plt.close()

# ---------------------------------------------------------------------------
# FIGURE 3: Explicit-particle 3D Potts Lattice-Gas verification
# ---------------------------------------------------------------------------
fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(13.5, 4.1))
for key, lbl, col in [
    ("R0_nonwetting", "R0 (J_iso=0.00)", "C0"),
    ("R1_wet_fast_rot", "R1 (J_iso=0.55, p_rot=0.8)", "C1"),
    ("R2_wet_slow_rot", "R2 (J_iso=0.55, p_rot=0.1)", "C2"),
    ("R3_ripening", "R3 (J_iso=0.95, bistable)", "C3"),
]:
    prof = lat["production_4regimes"][key]["profile"]
    cs = [r["c"] for r in prof if r["tpe_n"] >= 20 and r["c"] <= 20]
    das = [r["da_tpe"] for r in prof if r["tpe_n"] >= 20 and r["c"] <= 20]
    ax1.plot(cs, das, "o-", color=col, ms=3.5, label=lbl)
ax1.axhline(0, color="gray", ls=":", lw=1)
ax1.set_xlabel("Crystal-like core c"); ax1.set_ylabel(r"$\Delta a_{\mathrm{TPE}}(c) = \langle a\rangle_{\mathrm{TPE}} - \langle a\rangle_{\mathrm{eq}}$")
ax1.set_title("3D lattice-gas: reactive shell excess")
ax1.legend(fontsize=7.5); ax1.grid(alpha=0.25)

for key, lbl, col in [
    ("R0_nonwetting", "R0 (J_iso=0.00)", "C0"),
    ("R1_wet_fast_rot", "R1 (J_iso=0.55, p_rot=0.8)", "C1"),
    ("R3_ripening", "R3 (J_iso=0.95, bistable)", "C3"),
]:
    pr_c0 = lat["us_wham_c0"][key]["F_c0_profile"]
    ax2.plot([x[0] for x in pr_c0], [x[1] for x in pr_c0], "-", color=col, lw=1.8, label=lbl)
ax2.set_xlabel("Amorphous cluster size a (at c = 0)"); ax2.set_ylabel(r"$\beta \Delta F(0, a)$")
ax2.set_title("2D US+WHAM: c=0 amorphous profile")
ax2.legend(fontsize=7.5); ax2.grid(alpha=0.25)

# FSS panel: R0 vs R1 L_dyn & da_TPE vs L
for key, lbl, col in [("R0_nonwetting", "R0 (non-wetting)", "C0"), ("R1_wet_fast_rot", "R1 (unstable wetting)", "C1")]:
    rows = lat["finite_size_scaling"][key]
    Ls = [int(r["L"]) for r in rows]
    ax3.plot(Ls, [r["mean_da_tpe"] for r in rows], "o-", color=col, label=lbl + " Δa_TPE")
    ax3.plot(Ls, [r["L_dyn"] for r in rows], "s--", color=col, alpha=0.65, label=lbl + " L_dyn")
ax3.set_xlabel("Box size L (N = L³)"); ax3.set_ylabel("Kinetic two-step signature")
ax3.set_title("Finite-size invariance (L=12..24)")
ax3.legend(fontsize=7.2); ax3.grid(alpha=0.25)
plt.tight_layout()
plt.savefig(os.path.join(FIG_DIR, "fig3_3d_lattice_gas.png"), dpi=140)
plt.close()
print("\nGenerated 3 figures in", FIG_DIR)
