"""Generate publication-grade figures for PC-001172 from data/*.csv and *.json."""

from __future__ import annotations

import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"

plt.rcParams.update({
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.0,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "figure.dpi": 150,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "axes.spines.top": False,
    "axes.spines.right": False,
})


def load_csv(name: str) -> list[dict]:
    with open(DATA / name) as f:
        return list(csv.DictReader(f))


def flt(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return np.nan


def fig1_hysteresis_and_benchmarks():
    bench = json.loads((DATA / "benchmarks.json").read_text())
    hyst = load_csv("hysteresis.csv")
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.1))

    # (a) GrIS hysteresis
    ax = axes[0]
    ax.axvspan(1.7, 2.3, color="#f3d8c7", alpha=0.6, label="Bochow (2023) $T_c$ (1.7–2.3 °C)")
    for model, col, lbl in [("G1_asym_pdd", "#1f4e79", "G1 asym-WE PDD-albedo"), ("G2_radial_debm", "#c0392b", "G2 radial dEBM-simple")]:
        rows = sorted([r for r in hyst if r["model"] == model], key=lambda r: flt(r["T_PI"]))
        T = [flt(r["T_PI"]) for r in rows]
        ax.plot(T, [100 * flt(r["frac_warm"]) for r in rows], "-o", ms=4, lw=1.8, color=col, label=f"{lbl} (warm)")
        ax.plot(T, [100 * flt(r["frac_cool"]) for r in rows], "--s", ms=3.5, lw=1.3, color=col, alpha=0.75, label=f"{lbl} (cool)")
    ax.set_xlabel("Sustained GMT above PI (°C)")
    ax.set_ylabel("Equilibrium volume (% of initial)")
    ax.set_title("(a) Greenland (GrIS) hysteresis")
    ax.set_ylim(-4, 108)
    ax.legend(loc="lower left", fontsize=7.2)

    # (b) WAIS hysteresis
    ax = axes[1]
    ax.axvspan(1.0, 2.0, color="#d4e6f1", alpha=0.6, label="Winkelmann (2026) Thwaites/PIG")
    tc_w1 = bench["tc_exact"]["W1_lowTc"]
    tc_w2 = bench["tc_exact"]["W2_modTc"]
    tc_wc = bench["tc_exact"]["W2_cav"]
    for model, col, lbl in [("W1_lowTc", "#117864", f"W1 low-$T_c$ ({tc_w1:.2f} °C)"), ("W2_modTc", "#6c3483", f"W2 mod-$T_c$ ({tc_w2:.2f} °C)"), ("W2_cav", "#d35400", f"W2 + Mode-2 ({tc_wc:.2f} °C)")]:
        rows = sorted([r for r in hyst if r["model"] == model], key=lambda r: flt(r["T_PI"]))
        T = [flt(r["T_PI"]) for r in rows]
        ax.plot(T, [100 * flt(r["frac_warm"]) for r in rows], "-o", ms=4, lw=1.8, color=col, label=f"{lbl} (warm)")
        if model != "W2_cav":
            ax.plot(T, [100 * flt(r["frac_cool"]) for r in rows], "--s", ms=3.5, lw=1.3, color=col, alpha=0.75, label=f"{lbl} (cool)")
    ax.set_xlabel("Sustained GMT above PI (°C)")
    ax.set_ylabel("Equilibrium VAF (% of initial)")
    ax.set_title("(b) West Antarctica (Amundsen/Thwaites)")
    ax.set_ylim(-4, 108)
    ax.legend(loc="lower left", fontsize=7.2)

    # (c) Exact analytical benchmark convergence
    ax = axes[2]
    v_nx = [r["nx"] for r in bench["vialov"]]
    v_err = [abs(r["hmax_err_pct"]) for r in bench["vialov"]]
    v_l2 = [100.0 * r["L2_rel"] for r in bench["vialov"]]
    m_nx = [r["nx"] for r in bench["mismip"]]
    m_err = [max(1e-3, abs(r["err_pct"])) for r in bench["mismip"]]
    ax.loglog(v_nx, v_err, "-o", lw=1.8, color="#1f4e79", label="GrIS Vialov (1958) $|\\Delta H_{\\max}|$ (%)")
    ax.loglog(v_nx, v_l2, "--^", lw=1.4, color="#2e86c1", label="GrIS Vialov (1958) $L_2$ (%)")
    ax.loglog(m_nx, m_err, "-s", lw=1.8, color="#117864", label="WAIS MISMIP EXP1 $|\\Delta x_g|$ (%)")
    ax.axvline(80, color="gray", ls=":", lw=1.2, label="Relied grid ($n_x=80$)")
    ax.set_xlabel("Grid cells $n_x$")
    ax.set_ylabel("Relative error (%)")
    ax.set_title("(c) Exact benchmark convergence")
    ax.set_xticks([40, 80, 160, 320])
    ax.set_xticklabels(["40", "80", "160", "320"])
    ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ax.legend(loc="lower left", fontsize=7.0)

    plt.tight_layout()
    fig.savefig(HERE / "fig1_hysteresis_and_benchmarks.png", bbox_inches="tight")
    plt.close(fig)


def fig2_overshoot_boundaries():
    g_rows = load_csv("boundaries_gris.csv")
    w_rows = load_csv("boundaries_wais.csv")
    fits = json.loads((DATA / "scaling_fits.json").read_text())

    fig, axes = plt.subplots(2, 2, figsize=(11.2, 8.4))
    cmap_g = plt.cm.viridis(np.linspace(0.08, 0.90, 5))
    cmap_w = plt.cm.plasma(np.linspace(0.08, 0.85, 5))

    def plot_panel(ax, rows, model, title, cmap, extra_model=None, extra_label=None):
        sub = [r for r in rows if r["model"] == model and r["status"] == "bracketed" and flt(r["D_crit_Tc"]) > 0]
        tps = sorted(set(flt(r["T_post"]) for r in sub))
        for i, tp in enumerate(tps):
            ss = sorted([r for r in sub if abs(flt(r["T_post"]) - tp) < 1e-6], key=lambda r: flt(r["P"]))
            dP = np.array([flt(r["P"]) - flt(r["T_c"]) for r in ss])
            D = np.array([flt(r["D_crit_Tc"]) for r in ss])
            ax.loglog(dP, D, "-o", ms=4.5, lw=1.8, color=cmap[i % len(cmap)], label=f"$T_{{\\rm post}}={tp:.3g}$ °C")
        if extra_model:
            sub2 = [r for r in rows if r["model"] == extra_model and r["status"] == "bracketed" and flt(r["D_crit_Tc"]) > 0]
            for i, tp in enumerate(sorted(set(flt(r["T_post"]) for r in sub2))):
                ss = sorted([r for r in sub2 if abs(flt(r["T_post"]) - tp) < 1e-6], key=lambda r: flt(r["P"]))
                dP = np.array([flt(r["P"]) - flt(r["T_c"]) for r in ss])
                D = np.array([flt(r["D_crit_Tc"]) for r in ss])
                ax.loglog(dP, D, "--^", ms=4.2, lw=1.4, color=cmap[min(i, len(cmap)-1)], alpha=0.85,
                          label=f"{extra_label} $T_{{\\rm post}}={tp:.3g}$ °C")
        # Reference slopes anchored to median point of lowest T_post
        tp0 = tps[0]
        ss0 = sorted([r for r in sub if abs(flt(r["T_post"]) - tp0) < 1e-6], key=lambda r: flt(r["P"]))
        if len(ss0) >= 3:
            dP0 = np.array([flt(r["P"]) - flt(r["T_c"]) for r in ss0])
            D0 = np.array([flt(r["D_crit_Tc"]) for r in ss0])
            xm = np.sqrt(dP0.min() * dP0.max())
            ym = np.exp(np.interp(np.log(xm), np.log(dP0), np.log(D0)))
            xs = np.logspace(np.log10(dP0.min()), np.log10(dP0.max()), 30)
            ax.loglog(xs, ym * (xs / xm) ** (-0.5), ":", lw=1.3, color="black", label="Fold law ($\\Delta P^{-1/2}$)")
            ax.loglog(xs, ym * (xs / xm) ** (-1.0), "-.", lw=1.2, color="#666666", label="Equal deg-yr ($\\Delta P^{-1}$)")
            binfo = fits.get(model, {}).get(f"T_post_{tp0}", None)
            if binfo:
                bf_tc = binfo.get("beta_far_dP_ge_1.5")
                bf_ref = binfo.get("beta_far_ref_dP_ge_1.5")
                bn_tc = binfo.get("beta_near_dP_le_1.2")
                bn_ref = binfo.get("beta_near_ref_dP_le_1.2")
                lines = [f"$T_{{\\rm post}}={tp0:.2g}$ °C ($D_{{T_c}}$ / $D_{{\\rm ref}}$):"]
                if bn_tc is not None and bn_ref is not None:
                    lines.append(f"$\\beta_{{\\rm near}}={bn_tc:.2f}$ / ${bn_ref:.2f}$")
                if bf_tc is not None and bf_ref is not None:
                    lines.append(f"$\\beta_{{\\rm far}}={bf_tc:.2f}$ / ${bf_ref:.2f}$")
                ax.text(0.97, 0.95, "\n".join(lines),
                        transform=ax.transAxes, ha="right", va="top", fontsize=7.2,
                        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#cccccc", alpha=0.9))
        ax.set_xlabel("Peak excess warming $P - T_c$ (°C)")
        ax.set_ylabel("Critical duration $D_{\\rm crit}$ above $T_c$ (yr)")
        ax.set_title(title)
        if extra_model:
            ax.set_ylim(140, 2600)
            ax.legend(loc="lower left", fontsize=6.4, ncol=2)
        else:
            ax.legend(loc="lower left", fontsize=7.0, ncol=1)

    plot_panel(axes[0, 0], g_rows, "G1_asym_pdd", "(a) GrIS G1 (asym-WE, PDD-albedo)", cmap_g)
    plot_panel(axes[0, 1], g_rows, "G2_radial_debm", "(b) GrIS G2 (radial, dEBM-simple)", cmap_g)
    plot_panel(axes[1, 0], w_rows, "W1_lowTc", "(c) WAIS W1 (low-$T_c$, Amundsen)", cmap_w)
    plot_panel(axes[1, 1], w_rows, "W2_modTc", "(d) WAIS W2 vs warm-cavity Mode-2", cmap_w, extra_model="W2_cav", extra_label="Mode-2")

    plt.tight_layout()
    fig.savefig(HERE / "fig2_overshoot_boundaries.png", bbox_inches="tight")
    plt.close(fig)


def fig3_shapes_and_transient_slr():
    shapes = load_csv("shapes.csv")
    g_rows = load_csv("boundaries_gris.csv")
    w_rows = load_csv("boundaries_wais.csv")
    boch = load_csv("bochow_comparison.csv")

    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.3))

    # (a) Trajectory-shape comparison (normalized to symmetric triangle)
    ax = axes[0]
    order = ["triangle_sym", "raised_cosine", "asym_fast_up", "asym_slow_up", "plateau", "exp_tail"]
    slabels = ["Tri\nsym", "Raised\ncos", "Fast up\n20/80", "Slow up\n80/20", "Plateau\n80%", "Exp\ntail"]
    x = np.arange(len(order))
    cases = [
        ("G1_asym_pdd", 4.0, 0.5, "#1f4e79", "G1 (4.0, 0.5)"),
        ("G2_radial_debm", 4.0, 0.5, "#c0392b", "G2 (4.0, 0.5)"),
        ("W2_modTc", 2.5, 0.5, "#6c3483", "W2 (2.5, 0.5)"),
    ]
    w = 0.25
    for k, (mod, P, tp, col, lbl) in enumerate(cases):
        sub = {r["shape"]: r for r in shapes if r["model"] == mod and abs(flt(r["P"]) - P) < 1e-6 and abs(flt(r["T_post"]) - tp) < 1e-6}
        if "triangle_sym" not in sub:
            continue
        d0 = flt(sub["triangle_sym"]["D_crit_Tc"])
        vals = [flt(sub[s]["D_crit_Tc"]) / d0 if s in sub else np.nan for s in order]
        ax.bar(x + (k - 1) * w, vals, width=w, color=col, alpha=0.88, label=lbl)
    ax.axhline(1.0, color="k", ls=":", lw=1.0)
    ax.set_xticks(x)
    ax.set_xticklabels(slabels, fontsize=7.5)
    ax.set_ylabel("$D_{\\rm crit}(T_c)$ / $D_{\\rm crit,tri}(T_c)$")
    ax.set_ylim(0.0, 1.28)
    ax.set_title("(a) Trajectory-shape sensitivity")
    ax.legend(loc="upper center", ncol=3, fontsize=6.6)

    # (b) Transient peak SLR inside the "safe" recovery region (0.9 * D_crit)
    ax = axes[1]
    for rows, mod, tp, col, lbl in [
        (g_rows, "G1_asym_pdd", 0.5, "#1f4e79", "GrIS G1 ($T_{\\rm post}=0.5$)"),
        (g_rows, "G1_asym_pdd", 1.5, "#5dade2", "GrIS G1 ($T_{\\rm post}=1.5$)"),
        (g_rows, "G2_radial_debm", 0.5, "#c0392b", "GrIS G2 ($T_{\\rm post}=0.5$)"),
        (w_rows, "W2_modTc", 0.5, "#6c3483", "WAIS W2 ($T_{\\rm post}=0.5$)"),
    ]:
        ss = sorted([r for r in rows if r["model"] == mod and abs(flt(r["T_post"]) - tp) < 1e-6 and r["status"] == "bracketed"], key=lambda r: flt(r["P"]))
        if not ss:
            continue
        P = [flt(r["P"]) for r in ss]
        ax.plot(P, [flt(r["slr_peak_90"]) for r in ss], "-o", ms=4, lw=1.7, color=col, label=lbl)
        ax.plot(P, [flt(r["slr_peak_50"]) for r in ss], "--", lw=1.0, color=col, alpha=0.6)
    ax.set_xlabel("Peak warming $P$ above PI (°C)")
    ax.set_ylabel("Peak transient SLR (m SLE)")
    ax.set_title("(b) Transient SLR on recovering paths\n(solid: $0.9 D_{\\rm crit}$, dashed: $0.5 D_{\\rm crit}$)")
    ax.legend(loc="upper left", fontsize=7.0)

    # (c) Bochow (2023) protocol: G1 peak transient SLR at dt_conv = 1000 yr & 10000 yr
    ax = axes[2]
    for dt_c, ls, col in [(100.0, "-", "#117864"), (1000.0, "--", "#2e86c1"), (10000.0, "-.", "#c0392b")]:
        ss = sorted([r for r in boch if r["model"] == "G1_asym_pdd" and abs(flt(r["dt_conv"]) - dt_c) < 1.0 and abs(flt(r["T_post"]) - 0.5) < 1e-6], key=lambda r: flt(r["P"]))
        if not ss:
            continue
        ax.plot([flt(r["P"]) for r in ss], [flt(r["slr_peak"]) for r in ss], ls=ls, marker="o", ms=4, lw=1.7, color=col, label=f"$\\Delta t_{{\\rm conv}}={int(dt_c)}$ yr")
    ax.set_xlabel("Peak warming $P$ above PI (°C)")
    ax.set_ylabel("Maximum SLR contribution (m SLE)")
    ax.set_title("(c) Bochow (2023) protocol, G1 ($T_{\\rm post}=0.5$ °C)")
    ax.legend(loc="upper left", fontsize=7.8)

    plt.tight_layout()
    fig.savefig(HERE / "fig3_shapes_and_transient_slr.png", bbox_inches="tight")
    plt.close(fig)


def fig4_sensitivities_and_convergence():
    sg = load_csv("sensitivities_gris.csv")
    sw = load_csv("sensitivities_wais.csv")
    conv = load_csv("convergence.csv")

    fig, axes = plt.subplots(1, 3, figsize=(14.0, 4.8))

    def plot_sens(ax, rows, dcol, title, col, omit=(), note=None):
        base = next(flt(r[dcol]) for r in rows if r["variant"] == "baseline")
        valid = [r for r in rows if r["variant"] != "baseline" and r["variant"] not in omit and np.isfinite(flt(r[dcol]))]
        valid = sorted(valid, key=lambda r: flt(r[dcol]) / base)
        y = np.arange(len(valid))
        ratios = [flt(r[dcol]) / base for r in valid]
        for yi, rt, r in zip(y, ratios, valid):
            capped = r["status"] != "bracketed"
            ax.barh(yi, rt - 1.0, left=1.0, height=0.65, color=col, alpha=0.45 if capped else 0.85,
                    hatch="///" if capped else None, edgecolor=col if capped else "none")
            if capped:
                ax.text(rt + 0.12, yi, f">{rt:.1f}×", va="center", fontsize=6.5, color="#333333")
        ax.axvline(1.0, color="black", lw=1.1, ls="--")
        ax.set_yticks(y)
        ax.set_yticklabels([r["variant"] for r in valid], fontsize=7.5)
        ax.set_xlabel("$D_{\\rm crit}$ / baseline")
        if any(r["status"] != "bracketed" for r in valid):
            ax.set_xlim(0, max(ratios) * 1.18)
        if note:
            ax.text(0.97, 0.04, note, transform=ax.transAxes, ha="right", va="bottom", fontsize=6.5,
                    color="#333333", bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#cccccc", alpha=0.9))
        ax.set_title(f"{title}\n(baseline = {base:.0f} yr)")

    plot_sens(axes[0], sg, "D_crit_P4_Tp05", "(a) GrIS G1 physical sensitivities", "#1f4e79",
              omit=("lapse_5.0",), note="lapse_5.0 omitted:\ncollapsed at spinup\n($V_0=0.37$ m SLE)")
    plot_sens(axes[1], sw, "D_crit_P25_Tp05", "(b) WAIS W2 physical sensitivities", "#6c3483")

    # (c) Convergence table plot (relative to refined_2_beyond!)
    ax = axes[2]
    for model, col, lbl in [("G1_asym_pdd", "#1f4e79", "GrIS G1 (4.0, 0.5)"), ("W2_modTc", "#6c3483", "WAIS W2 (2.5, 0.5, joint $n_{\\rm bed}$)")]:
        sub = [r for r in conv if r["model"] == model and r["tag"] in ("coarse", "relied", "refined_1", "refined_2_beyond")]
        order = ["coarse", "relied", "refined_1", "refined_2_beyond"]
        sub = sorted(sub, key=lambda r: order.index(r["tag"]))
        d_ref = flt(sub[-1]["D_crit"])
        nx = [int(r["nx"]) for r in sub]
        rel = [100.0 * (flt(r["D_crit"]) - d_ref) / d_ref for r in sub]
        ax.plot(nx, rel, "-o", ms=5, lw=1.8, color=col, label=lbl)
    ax.axhline(0.0, color="k", lw=0.9)
    ax.axvline(80, color="gray", ls=":", lw=1.2, label="Relied ($n_x=80$)")
    ax.set_xticks([40, 80, 160, 240])
    ax.set_xlabel("Grid cells $n_x$ (joint $\\Delta t$, and $n_{\\rm bed}=150..900$ for WAIS)")
    ax.set_ylabel("$(D_{\\rm crit} - D_{\\rm crit,240}) / D_{\\rm crit,240}$ (%)")
    ax.set_title("(c) Numerical convergence of $D_{\\rm crit}$")
    ax.legend(loc="best", fontsize=7.2)

    plt.tight_layout()
    fig.savefig(HERE / "fig4_sensitivities_and_convergence.png", bbox_inches="tight")
    plt.close(fig)


def main():
    fig1_hysteresis_and_benchmarks()
    fig2_overshoot_boundaries()
    fig3_shapes_and_transient_slr()
    fig4_sensitivities_and_convergence()
    print("Generated 4 figures in", HERE)


if __name__ == "__main__":
    main()
