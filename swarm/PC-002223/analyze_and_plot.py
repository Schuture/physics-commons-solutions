#!/usr/bin/env python3
"""Refit the archived shooting data, check lattice proxies and plot PC-002223."""
import csv
import json
import math
import os
from pathlib import Path

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
os.environ.setdefault("MPLCONFIGDIR", str(Path(".tmp/matplotlib").resolve()))

import numpy as np
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt, ticker
from matplotlib.lines import Line2D
from lattice_diagnostics import fit_hc1, fit_binomial_logit_hc1, cutoff_audit

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
FIG = ROOT / "figures"
SETTINGS = ("R0_nonwetting", "R1_wet_fast_rot", "R2_wet_slow_rot", "R3_ripening")
BLUE, ORANGE, GREEN, PURPLE = "#145D89", "#C34E12", "#007D70", "#80529E"
COLORS = (BLUE, ORANGE, GREEN, PURPLE)
INK = "#162C3E"


def shooting_fit(path):
    """Original linear adjustment plus a separate intercept for each c0."""
    with path.open() as f:
        rows = list(csv.DictReader(f))
    def column(key):
        return np.array([float(r[key]) for r in rows])

    c0, a0 = column("c0"), column("a0")
    a_tgt = column("a_tgt").astype(int)
    to_b = column("toB")
    total = column("toA") + to_b
    if np.any(total == 0):
        raise ValueError("configuration has no decided shots")
    q = to_b / total
    np.testing.assert_allclose(column("q_hat"), q, atol=1e-6)
    X_lin = np.column_stack([np.ones_like(c0), c0, a0])
    beta, se = fit_hc1(X_lin, q)
    resid = q - X_lin @ beta
    ac1 = {}
    for tgt in np.unique(a_tgt):
        rw = resid[a_tgt == tgt]
        if len(rw) > 2 and np.std(rw[:-1]) > 0 and np.std(rw[1:]) > 0:
            ac1[str(int(tgt))] = float(np.corrcoef(rw[:-1], rw[1:])[0, 1])
    b_logit, se_logit, disp_logit = fit_binomial_logit_hc1(X_lin, to_b, total)
    ov = a0 <= 25.0
    if int(ov.sum()) > 5 and np.linalg.matrix_rank(X_lin[ov]) == 3:
        b_ov, se_ov = fit_hc1(X_lin[ov], q[ov])
        ov_da, ov_se = float(b_ov[2]), float(se_ov[2])
    else:
        ov_da, ov_se = float("nan"), float("nan")
    # Controls exactly for discrete core size, still imposes a common shell slope.
    design = np.column_stack([c0[:, None] == np.unique(c0), a0])
    b_cat, se_cat = fit_hc1(design, q)

    # Keep the original descriptive split. The core means need not agree.
    selected = (c0 >= 7) & (c0 <= 10)
    med = np.median(a0[selected])
    lo, hi = selected & (a0 <= med), selected & (a0 > med)
    pairs = set(zip(c0.astype(int).tolist(), a0.astype(int).tolist()))
    out = {
        "n_cfg": len(rows), "n_shots": int(np.sum(total + column("undec"))),
        "undecided": int(np.sum(column("undec"))),
        "distinct_c0_a0_pairs": len(pairs),
        "c0_range": [int(c0.min()), int(c0.max())],
        "a0_range": [int(a0.min()), int(a0.max())],
        "ols_intercept": float(beta[0]),
        "ols_dq_dc": float(beta[1]), "ols_dq_dc_se": float(se[1]),
        "ols_dq_da": float(beta[2]), "ols_dq_da_se": float(se[2]),
        "t_dq_da": float(beta[2] / se[2]),
        "categorical_c_dq_da": float(b_cat[-1]),
        "categorical_c_dq_da_se": float(se_cat[-1]),
        "logit_dq_da": float(b_logit[2]),
        "logit_dq_da_se": float(se_logit[2]),
        "logit_pearson_dispersion": disp_logit,
        "window_lag1_residual_autocorr": ac1,
        "overlap_a_le_25_n": int(ov.sum()),
        "matched_c7_10": {
            "n_low": int(lo.sum()), "n_hi": int(hi.sum()),
            "c_low": float(c0[lo].mean()), "a_low": float(a0[lo].mean()),
            "q_low": float(q[lo].mean()), "c_hi": float(c0[hi].mean()),
            "a_hi": float(a0[hi].mean()), "q_hi": float(q[hi].mean()),
            "delta_q": float(q[hi].mean() - q[lo].mean()),
        },
    }
    if not math.isnan(ov_da):
        out["overlap_a_le_25_dq_da"] = ov_da
        out["overlap_a_le_25_dq_da_se"] = ov_se
    return out, pairs


def log_rate_slope(rows):
    """Descriptive legacy fit with weights equal to the number of completions."""
    mu = np.array([r["mu"] for r in rows])
    logs = np.log([r["J_rate"] for r in rows])
    counts = np.array([r["n_done"] for r in rows])
    use = counts >= 10
    x, y, w = mu[use], logs[use], counts[use]
    dx, dy = x - np.average(x, weights=w), y - np.average(y, weights=w)
    den = np.sum(w * dx**2)
    return {"slope_n10": float(np.sum(w * dx * dy) / den),
            "slope_n10_se": float(1.0 / math.sqrt(den)),
            "slope_all": float(np.polyfit(mu, logs, 1)[0]),
            "n_pts_used": int(use.sum()), "used_mu": x.tolist()}


def analyze(lat):
    fits, pairs = {}, {}
    for name in SETTINGS:
        fits[name], pairs[name] = shooting_fit(DATA / f"committor_{name}.csv")
    slopes = {name: log_rate_slope(rows) for name, rows in lat["supersaturation_sweep"].items()}
    checks = cutoff_audit(lat, fits, DATA / "lattice_paths.npz")
    shared = sorted(pairs[SETTINGS[0]] & pairs[SETTINGS[1]])
    checks["R0_R1_shared_c0_a0_pairs"] = shared
    print("Observed (c0, a0) pairs shared by R0 and R1:", shared)
    for name in SETTINGS:
        m = checks["production"][name]
        c = fits[name]
        print(f"{name:18s} shell={m['mean_da_tpe']['estimate']:.4f} "
              f"loop={m['L_dyn']['estimate']:.4f} (n={m['n_loop']}) "
              f"all-path loop={m['L_dyn_all_successes']['estimate']:.4f} "
              f"shell slope={c['ols_dq_da']:.6f} +/- {c['ols_dq_da_se']:.6f}")
    print("R1 minus R0, independent-fit approximation:", checks["slope_contrast"])
    print("Categorical c0 check:", checks["slope_contrast_categorical_c"])
    result = {"committor_controlled": fits, "ss_slopes": slopes, "cutoff_audit": checks}
    (DATA / "lattice_analysis.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    return result


def polish(ax):
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#DBE2E7", linewidth=0.7)
    ax.tick_params(length=3, color="#94A7B5")


def save(fig, name):
    fig.savefig(FIG / name, dpi=160, bbox_inches="tight", pad_inches=0.10)
    plt.close(fig)


def plot_fields(me):
    panels = [
        ("R0a_fake_2step_separable", "A   Separable control"),
        ("R1_thermo_adiabatic_2step", "B   Fast shell"),
        ("R2a_dynamic_slow_shell", "C   Same energy as B, new rates"),
    ]
    fig, axes = plt.subplots(2, 3, figsize=(12.8, 7.0), layout="constrained",
                             gridspec_kw={"height_ratios": [1.15, 1]})
    with np.load(DATA / "master_eq_fields.npz") as fields:
        for col, (key, title) in enumerate(panels):
            F, q = fields[key + "_F"], fields[key + "_q"]
            c, a = np.indices(F.shape)
            ax = axes[0, col]
            im = ax.contourf(c, a, np.clip(F, 0, 28), levels=np.arange(0, 29, 2),
                             cmap="viridis_r")
            cs = ax.contour(c, a, q, levels=[0.1, 0.3, 0.5, 0.7, 0.9], colors="white",
                            linewidths=[0.7, 0.9, 2.0, 0.9, 0.7])
            # Place all levels in the visible region even when the grid
            # extends well above it.
            labels = [(int(np.argmin(np.abs(q[:53, ia] - level))), ia)
                      for level, ia in zip(cs.levels, (8, 24, 13, 27, 16))]
            ax.clabel(cs, manual=labels, fmt="%.1f", fontsize=8)
            ax.set(xlim=(0, 52), ylim=(0, 40), xlabel="Crystal count c")
            if col == 0:
                ax.set_ylabel("Disordered count a")
            r = me["regimes"][key]
            a_lbl = r"$A=\{c=0\}$" if r["A_set"] == "slice" else r"$A=\{(0,0)\}$"
            subtitle = (a_lbl + "    " + rf"$\mathcal{{A}}={r['adiabaticity_A']:.3f}$"
                        + "    " + rf"$\eta_q={r['eta_q']:.3f}$")
            ax.set_title(title + "\n" + subtitle, loc="left", pad=9)
            curve = me["regime_curves"][key]
            cx = np.array(curve["c"])
            ax2 = axes[1, col]
            polish(ax2)
            ax2.plot([0, 52], [0, 52], ":", color="#687C8A", lw=1.2, label="n = c")
            ax2.plot(cx, cx + curve["a_eq"], "--", lw=1.9, color=BLUE,
                     label="Equilibrium mean", zorder=3)
            # Draw only slices with positive reactive occupation.
            sel = (cx < r["c_B"]) & ((cx > 0) | (r["A_set"] == "origin"))
            ax2.plot(cx[sel], (cx + curve["a_tpe"])[sel], lw=2.0, color=ORANGE,
                     label="Reactive mean")
            ax2.set(xlim=(0, 52), ylim=(0, 68), xlabel="Crystal count c")
            if col == 0:
                ax2.set_ylabel("Cluster size n = c + a")
                ax2.legend(loc="upper left", fontsize=8.5)
    bar = fig.colorbar(im, ax=axes[0, :], pad=0.015, shrink=0.86, ticks=[0, 7, 14, 21, 28])
    bar.set_label(r"$\beta\Delta F$ (clipped to 0–28)")
    save(fig, "fig1_master_eq_regimes.png")


def plot_sweeps(me):
    fig, axes = plt.subplots(1, 3, figsize=(13.1, 3.85), layout="constrained")
    for ax in axes:
        polish(ax)
    for key, lbl, col in [
        ("R0b_nonwetting", "R0b", BLUE),
        ("R1_wetting_adiabatic", "R1", ORANGE),
        ("R2a_wetting_slow_shell", "R2a", PURPLE),
    ]:
        rows = me["supersaturation_sweep"][key]["rows"]
        for ax, x, y in [(axes[0], "inv_lnS2", "ln_kAB"), (axes[1], "S", "a_TS")]:
            ax.plot([r[x] for r in rows], [r[y] for r in rows], "o-", color=col,
                    label=lbl, ms=4.6, lw=1.7)
            edge = [r for r in rows if r["at_last_slice"]]
            if edge:
                ax.scatter([r[x] for r in edge], [r[y] for r in edge], s=25,
                           facecolor="white", edgecolor=col, linewidth=1.2, zorder=4)
    axes[0].set(xlabel=r"$1/(\ln S)^2$", ylabel=r"$\ln k_{AB}$")
    axes[0].set_title("A   Rate to the fixed product set", loc="left")
    axes[0].legend(loc="lower left", fontsize=9)
    axes[1].set(xlabel="Supersaturation S", ylabel=r"Mean disordered count $\langle a\rangle_R$")
    axes[1].set_title("B   Reactive occupation", loc="left")
    axes[1].legend(handles=[Line2D([], [], marker="o", ls="none", color=INK, mfc="white",
                                  label=r"Maximum at $c_B-1$")], loc="upper left", fontsize=8.5)
    rows = [r for r in me["polymorph_inversion"] if r["unstable_interior"]]
    for key, label, col, marker in [("bare_II_minus_I", "Bare core", INK, "o"),
                                   ("dF_II_minus_I", "Shell summed out", GREEN, "s")]:
        axes[2].plot([r["S"] for r in rows], [r[key] for r in rows],
                     color=col, marker=marker, label=label, ms=5)
    axes[2].set_xticks([round(r["S"], 2) for r in rows])
    axes[2].set(xlabel="Supersaturation S", ylabel=r"$\beta(\Delta F^*_{\rm II}-\Delta F^*_{\rm I})$",
                ylim=(0, None))
    axes[2].set_title("C   Polymorph barrier gap", loc="left")
    axes[2].legend(fontsize=8.5)
    save(fig, "fig2_observables_and_polymorph.png")


def plot_lattice(lat, analysis):
    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.0), layout="constrained")
    a, b, c = axes
    for ax in axes:
        polish(ax)
    x = np.arange(len(SETTINGS))
    ticks = [s[:2] for s in SETTINGS]
    prod = analysis["cutoff_audit"]["production"]
    for metric, label, shift, color, marker in [
        ("mean_da_tpe", "Shell excess", -0.12, BLUE, "o"),
        ("L_dyn", "Loop area", 0.12, ORANGE, "s")
    ]:
        vals = [prod[s][metric] for s in SETTINGS]
        y = np.array([v["estimate"] for v in vals])
        low, high = np.array([v["bootstrap_percentile_95"] for v in vals]).T
        a.errorbar(x + shift, y, yerr=[y - low, high - y], fmt=marker, ms=5.5,
                   lw=1.5, color=color, capsize=3.0, label=label)
    a.axhline(0.5, ls="--", color="#9D3642", lw=1.4)
    a.set(yscale="log", ylim=(0.35, 130), xlim=(-0.45, 3.5),
          xlabel="Lattice setting", ylabel="Proxy value (log scale)")
    a.set_xticks(x, ticks)
    a.set_yticks([0.5, 1, 2, 5, 10, 20, 50, 100])
    a.yaxis.set_major_formatter(ticker.FuncFormatter(lambda val, pos: f"{val:g}"))
    a.yaxis.set_minor_locator(ticker.NullLocator())
    a.legend(loc="upper left", fontsize=8.5)
    a.set_title("A   Both proxies exceed 0.5", loc="left")
    fits = analysis["committor_controlled"]
    b.axhline(0, ls="--", color="#8194A4", lw=1)
    for i, (name, col) in enumerate(zip(SETTINGS, COLORS)):
        r = fits[name]
        b.errorbar(i, 1000 * r["ols_dq_da"], 1000 * r["ols_dq_da_se"],
                   fmt="o", color=col, capsize=4, lw=1.8, ms=6)
    b.set_xticks(x, ticks)
    b.set(xlim=(-0.45, 3.5), ylim=(-0.7, 7.5), xlabel="Lattice setting",
          ylabel=r"Adjusted slope per site ($\times10^{-3}$)")
    b.set_title("B   Committor slope ± 1 HC1 SE", loc="left")
    for name, col in zip(SETTINGS, COLORS):
        if name not in lat["us_wham_c0"]:
            continue
        prof = lat["us_wham_c0"][name]["F_c0_profile"]
        c.plot(*zip(*prof), lw=1.4, color=col, label=name[:2])
    c.set(xlabel="Disordered count a at c = 0",
          ylabel=r"$\beta\Delta F$ from first sampled bin")
    c.set_title("C   Finite cluster profiles", loc="left")
    c.legend(ncol=3, fontsize=8.5, loc="lower right")
    save(fig, "fig3_3d_lattice_gas.png")


def plot_nacl(me):
    """Show why the raw label persists at 15 and changes with the wall at 18."""
    cases = me["nacl_mapping"]
    fig, (ax, prof) = plt.subplots(1, 2, figsize=(12.2, 3.85), layout="constrained",
                                   gridspec_kw={"width_ratios": [1, 1.08]})
    tests = ["A < 0.85", "eta_q > 0.20", "abs(L_dyn) > 0.5", "mean_kl_tpe > 0.15"]
    metrics = ["A", "eta_q", "L_dyn", "mean_kl_tpe"]
    headers = [r"$\mathcal{A}<0.85$", r"$\eta_q>0.20$",
               r"$|\mathcal{L}|>0.5$", r"$D_{\rm KL}>0.15$"]
    ax.set_title("A   15 mol/kg   ·   R2 triggers at the original cutoff", loc="left")
    ax.set(xlim=(-1.0, 4.05), ylim=(-0.55, 3.4))
    ax.axis("off")
    for j, label in enumerate(headers):
        ax.text(j + 0.5, 2.92, label, ha="center", va="bottom", fontsize=10)
    for i, tag in enumerate(("fast_shell", "matched", "slow_shell")):
        row = cases["m15_molkg"]["mobility_sensitivity"][tag]
        y = 2.02 - 0.92*i
        ax.text(-0.10, y + 0.41, ["Fast", "Matched", "Slow"][i], ha="right", va="center")
        for j, metric in enumerate(metrics):
            triggered = tests[j] in row["R2_conditions_met"]
            fill = GREEN if triggered else "#E9EFF2"
            ax.add_patch(plt.Rectangle((j + 0.02, y), 0.96, 0.82, facecolor=fill, edgecolor="none"))
            text = f"{row[metric]:.2f}" if metric == "L_dyn" else f"{row[metric]:.3f}"
            ax.text(j + 0.5, y + 0.41, text, ha="center", va="center",
                    color="white" if triggered else INK,
                    weight="bold" if triggered else "normal")
    ax.text(-0.94, -0.25, "Green cells satisfy a trigger. One is sufficient for R2.",
            ha="left", va="center", color=GREEN, fontsize=9.5)
    d = cases["m18_molkg"]
    x = np.arange(75, 164)
    y = d["c0_coefficient_b"] * x**(2/3) - d["mu_AS"] * x
    j = np.argmax(y)
    y -= y[j]
    polish(prof)
    prof.plot(x, y, lw=2.0, color=INK)
    prof.hlines(-0.5, x[j], 164, linestyles="--", color="#9D3642", lw=1.3)
    prof.text(162, -0.38, "0.5 below peak", color="#9D3642", fontsize=8, ha="right")
    prof.annotate("Peak at 107", (x[j], 0), xytext=(0, 9), textcoords="offset points",
                  ha="center", fontsize=9, color=INK)
    for row in d["matched_cutoff_scan"]:
        amax = row["a_max"]
        name = row["class"][:2]
        col = ORANGE if name == "R3" else BLUE
        h = y[x == amax][0]
        marker = "s" if name == "R3" else "o"
        prof.scatter(amax, h, s=58, marker=marker, edgecolor="white", zorder=4, c=col)
        off = {80: (8, -15), 120: (5, 10), 140: (8, 7), 160: (-8, -11)}[amax]
        prof.annotate(f"{amax} · {name}", (amax, h), xytext=off,
                      color=col, weight="bold", fontsize=9, textcoords="offset points",
                      ha="left" if amax < 150 else "right")
    prof.set(xlim=(75, 164), ylim=(-5.7, 0.85),
             xlabel="Disordered count a   ·   markers show tested walls",
             ylabel=r"$\Delta F(0,a)-\Delta F(0,107)$  ($k_BT$ units)")
    prof.set_title("B   18 mol/kg   ·   the endpoint changes the label", loc="left")
    save(fig, "fig4_nacl_rule.png")


def main():
    me = json.loads((DATA / "master_eq_results.json").read_text())
    lat = json.loads((DATA / "lattice_results.json").read_text())
    analysis = analyze(lat)
    plt.rcParams.update({
        "font.size": 10, "axes.titlesize": 11.5, "axes.titleweight": "bold",
        "axes.titlepad": 12, "axes.titlecolor": INK, "axes.labelcolor": INK,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.edgecolor": "#A0AFB9", "text.color": INK, "axes.labelpad": 6,
        "legend.frameon": False, "xtick.color": INK, "ytick.color": INK,
    })
    FIG.mkdir(exist_ok=True)
    plot_fields(me)
    plot_sweeps(me)
    plot_lattice(lat, analysis)
    plot_nacl(me)


if __name__ == "__main__":
    main()
