#!/usr/bin/env python3
"""Generate summary diagnostic figures for PC-002132 from saved JSON/NPZ data."""
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DIR = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(DIR, "data")
FIGS = os.path.join(DIR, "figures")
os.makedirs(FIGS, exist_ok=True)


def fig1_phase_map():
    with open(os.path.join(DATA, "theory_hopf.json")) as f:
        th = json.load(f)
    with open(os.path.join(DATA, "phase_map.json")) as f:
        pm = json.load(f)

    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.3))
    # Panel A: Hopf stability grid (CE=1000, J=0.1, D=1.5)
    grid = th["hopf_c1000_D15"]
    gs = sorted(set(x["g"] for x in grid))
    etas = sorted(set(x["eta"] for x in grid))
    Z = np.full((len(etas), len(gs)), np.nan)
    for x in grid:
        if x["max_re"] is not None and np.isfinite(x["max_re"]):
            Z[etas.index(x["eta"]), gs.index(x["g"])] = x["max_re"]
    im = axes[0].pcolormesh(gs, etas, Z, shading="nearest", cmap="RdBu_r", vmin=0.5, vmax=1.35)
    axes[0].contour(gs, etas, np.nan_to_num(Z, nan=0.0), levels=[1.0], colors="k", linewidths=1.8)
    axes[0].set_yscale("log")
    axes[0].set_xlabel("Inhibitory strength g")
    axes[0].set_ylabel(r"$\eta = \nu_{\mathrm{ext}} / \nu_{\mathrm{thr}}$")
    axes[0].set_title(r"Brunel MF $\max\,\mathrm{Re}\,L(\omega)$ ($C_E=1000, J=0.1, D=1.5$)")
    plt.colorbar(im, ax=axes[0], shrink=0.85)
    # Mark canon sim points
    for r in pm:
        if r.get("group") == "canon" and not r.get("skipped"):
            m = r["meta"]
            ws = r["S"]["win_x2_ks03"]["decades_strict"]
            col = "lime" if ws >= 1.2 else "white"
            mk = "o" if ws >= 1.2 else "x"
            if mk == "x":
                axes[0].scatter(m["g"], m["eta"], c=col, marker=mk, s=55, linewidths=2.0, zorder=5)
            else:
                axes[0].scatter(m["g"], m["eta"], c=col, marker=mk, s=55, edgecolors="k", zorder=5)

    # Panel B: fixed-eps Hopf drift
    fe = th["fixed_eps_drift"]
    axes[1].plot([x["N"] for x in fe], [x["max_re"] for x in fe], "o-", color="crimson", lw=2)
    axes[1].axhline(1.0, color="k", ls="--", lw=1.2, label="Hopf boundary")
    axes[1].set_xscale("log")
    axes[1].set_xlabel("Network size N (fixed $\\varepsilon=0.1$)")
    axes[1].set_ylabel(r"$\max\,\mathrm{Re}\,L(\omega)$")
    axes[1].set_title("TD17 fixed-$\\varepsilon$ crosses Hopf\n($g=5, \\eta=0.9, J=0.2, D=1.8$)")
    axes[1].legend(frameon=False)
    axes[1].grid(alpha=0.3)

    # Panel C: Strict PL window width (S) vs population Fano factor (1 ms)
    f1s, w_st, w_ks, cs = [], [], [], []
    for r in pm:
        if r.get("skipped"):
            continue
        f1s.append(r["meta"]["fano1_all"])
        w_st.append(r["S"]["win_x2_ks03"]["decades_strict"])
        w_ks.append(r["S"]["win_x2_ks03"]["decades_ks"])
        cs.append(r["meta"]["chi"])
    sc = axes[2].scatter(f1s, w_st, c=cs, cmap="viridis", s=65, edgecolors="k", vmin=0.1, vmax=0.6)
    axes[2].set_xscale("log")
    axes[2].set_xlabel("Population Fano factor (1 ms bins)")
    axes[2].set_ylabel("Strict PL window width for S (decades)")
    axes[2].set_title("Strict PL window requires high burstiness")
    axes[2].grid(alpha=0.3)
    plt.colorbar(sc, ax=axes[2], label=r"Synchrony $\chi$", shrink=0.85)

    plt.tight_layout()
    plt.savefig(os.path.join(FIGS, "fig1_phase_map.png"), dpi=140)
    plt.close()


def fig2_fss_pdfs():
    with open(os.path.join(DATA, "fss_results.json")) as f:
        fss = json.load(f)
    hdir = os.path.join(DATA, "fss_histograms")
    fams = ["SI_slow_c400_g45_e080", "SI_slow_c400_g5_e080_J04", "SI_fast_canon_g6_e40", "AI_canon_g5_e15"]
    titles = [
        r"Deep SI$_{\mathrm{slow}}$ ($C_E=400, g=4.5, \eta=0.80, J=0.2$)",
        r"Strong-$J$ SI$_{\mathrm{slow}}$ ($C_E=400, g=5.0, \eta=0.80, J=0.4$)",
        r"Deep SI$_{\mathrm{fast}}$ ($C_E=1000, g=6.0, \eta=4.0, J=0.1$)",
        r"AI control ($C_E=1000, g=5.0, \eta=1.5, J=0.1$)",
    ]
    fig, axes = plt.subplots(2, 4, figsize=(16.5, 7.6))
    for col, (fn, tit) in enumerate(zip(fams, titles)):
        if fn not in fss:
            continue
        Ns = sorted(set(r["meta"]["N"] for r in fss[fn] if r["meta"]["seed"] == 1))
        cmap = plt.cm.plasma(np.linspace(0.1, 0.85, len(Ns)))
        for ci, N in enumerate(Ns):
            hp = os.path.join(hdir, f"{fn}_N{N}.npz")
            if not os.path.exists(hp):
                continue
            d = np.load(hp)
            for row, key in enumerate(["S", "T"]):
                vals = d[f"{key}_vals"].astype(float)
                cnts = d[f"{key}_cnts"].astype(float)
                n_tot = cnts.sum()
                # Log-bin cleanly
                edges = np.unique(np.round(np.geomspace(1, vals.max() + 1, 28)).astype(int))
                xs, ys = [], []
                for a, b in zip(edges[:-1], edges[1:]):
                    if b <= a:
                        continue
                    m = (vals >= a) & (vals < b)
                    if cnts[m].sum() >= 3:
                        xs.append(np.sqrt(a * max(a, b - 1)))
                        ys.append(cnts[m].sum() / (n_tot * (b - a)))
                axes[row, col].loglog(xs, ys, "o-", ms=3.2, lw=1.3, color=cmap[ci], label=f"N={N}")
        axes[0, col].set_title(tit, fontsize=9.5)
        axes[0, col].set_xlabel("Avalanche size S (spikes)")
        axes[1, col].set_xlabel("Avalanche duration T (bins)")
        if col == 0:
            axes[0, col].set_ylabel("P(S)")
            axes[1, col].set_ylabel("P(T)")
        for row in (0, 1):
            axes[row, col].grid(alpha=0.25, which="both")
            axes[row, col].legend(fontsize=7.5, frameon=False)
    plt.tight_layout()
    plt.savefig(os.path.join(FIGS, "fig2_fss_pdfs.png"), dpi=140)
    plt.close()


def fig3_fss_cutoffs_and_slopes():
    with open(os.path.join(DATA, "fss_results.json")) as f:
        fss = json.load(f)
    dd_path = os.path.join(DATA, "deep_dive.json")
    dd = json.load(open(dd_path)) if os.path.exists(dd_path) else {}
    if "N128000_J04" in dd and "SI_slow_c400_g5_e080_J04" in fss:
        fss["SI_slow_c400_g5_e080_J04"] = list(fss["SI_slow_c400_g5_e080_J04"]) + [dd["N128000_J04"]["compact"]]
    fig, axes = plt.subplots(2, 3, figsize=(14.5, 8.2))
    styles = {
        "SI_slow_c400_g45_e080": ("Deep SI_slow (g=4.5,J=0.2)", "o-", "C0"),
        "SI_slow_c400_g5_e080_J04": ("Strong-J SI_slow (g=5,J=0.4)", "s-", "C1"),
        "SI_slow_canon_g45_e085": ("Canon SI_slow (g=4.5,e=0.85)", "^-", "C2"),
        "SI_slow_canon_g45_e090": ("Canon Fig8D (g=4.5,e=0.90)", "v-", "C3"),
        "TD17_fixed_eps_g5_e090": ("TD17 fixed-eps (g=5,e=0.90)", "D--", "crimson"),
        "SI_fast_canon_g6_e40": ("SI_fast (g=6,e=4.0)", "P-", "purple"),
        "AI_canon_g5_e15": ("AI control (g=5,e=1.5)", "x:", "gray"),
    }
    for fn, (lab, ls, col) in styles.items():
        if fn not in fss:
            continue
        by_N = {}
        for r in fss[fn]:
            if r.get("skipped"):
                continue
            by_N.setdefault(r["meta"]["N"], []).append(r)
        Ns = sorted(by_N.keys())
        Sq = [np.mean([x["S"]["matched_q"]["q999"] for x in by_N[N]]) for N in Ns]
        Tq = [np.mean([x["T"]["matched_q"]["q999"] for x in by_N[N]]) for N in Ns]
        S_w = [np.mean([x["S"]["win_x2_ks03"]["decades_strict"] for x in by_N[N]]) for N in Ns]
        gam = [np.mean([x["crackling_main"].get("gamma_wls", np.nan) for x in by_N[N]]) for N in Ns]
        diff = [np.mean([x["crackling_main"].get("diff", np.nan) for x in by_N[N]]) for N in Ns]
        axes[0, 0].loglog(Ns, Sq, ls, color=col, label=lab, lw=1.6, ms=5)
        axes[0, 1].loglog(Ns, Tq, ls, color=col, label=lab, lw=1.6, ms=5)
        axes[0, 2].semilogx(Ns, S_w, ls, color=col, label=lab, lw=1.6, ms=5)
        axes[1, 0].semilogx(Ns, gam, ls, color=col, label=lab, lw=1.6, ms=5)
        axes[1, 1].semilogx(Ns, diff, ls, color=col, label=lab, lw=1.6, ms=5)

    # Reference linear slope N^1
    nref = np.array([2000.0, 128000.0])
    axes[0, 0].loglog(nref, 40.0 * (nref / 2000.0), "k:", lw=1.2, label=r"$\propto N^1$")
    axes[0, 1].loglog(nref, 10.0 * (nref / 2000.0), "k:", lw=1.2, label=r"$\propto N^1$")
    axes[1, 1].axhline(0.0, color="k", ls="--", lw=1.2)

    axes[0, 0].set_ylabel(r"Matched $q_{99.9}(S)$ ($M=\min(n_{\mathrm{av}}, 8000)$)")
    axes[0, 1].set_ylabel(r"Matched $q_{99.9}(T)$ ($M=\min(n_{\mathrm{av}}, 8000)$)")
    axes[0, 2].set_ylabel("Strict PL window for S (decades)")
    axes[1, 0].set_ylabel(r"Measured $\gamma$ ($\langle S \rangle \sim T^\gamma$)")
    axes[1, 1].set_ylabel(r"$\gamma - (\alpha-1)/(\tau-1)$")
    for ax in axes.flat[:5]:
        ax.set_xlabel("Network size N")
        ax.grid(alpha=0.25, which="both")
    axes[0, 0].set_title("Size cutoff vs N")
    axes[0, 1].set_title("Duration cutoff vs N")
    axes[0, 2].set_title("Strict PL window width vs N")
    axes[1, 0].set_title(r"Crackling exponent $\gamma$ vs N")
    axes[1, 1].set_title("Crackling relation residual vs N")

    # Panel 6: local slope of S at largest N for deep SI_slow vs AI vs SI_fast
    for fn in ["SI_slow_c400_g45_e080", "SI_slow_c400_g5_e080_J04", "SI_fast_canon_g6_e40", "AI_canon_g5_e15"]:
        if fn not in fss:
            continue
        runs = [r for r in fss[fn] if r["meta"]["seed"] == 1 and not r.get("skipped")]
        if not runs:
            continue
        r = max(runs, key=lambda x: x["meta"]["N"])
        ls_d = r["S"]["local_slope"]
        lab, _, col = styles[fn]
        axes[1, 2].semilogx(ls_d["mid_c"], ls_d["slopes"], "o-", color=col, ms=3.5, lw=1.4,
                            label=f"{lab} (N={r['meta']['N']})")
    axes[1, 2].axhline(0.0, color="k", ls=":", lw=1.0)
    axes[1, 2].axhline(1.5, color="gray", ls="--", lw=1.0, label="MFDP 1.5")
    axes[1, 2].axhline(2.0, color="brown", ls="--", lw=1.0, label="Flank 2.0")
    axes[1, 2].set_ylim(-2.5, 5.0)
    axes[1, 2].set_xlabel("Avalanche size S")
    axes[1, 2].set_ylabel(r"Local slope $-d\ln P/d\ln S$")
    axes[1, 2].set_title("Local slope at largest N (negative = bump!)")
    axes[1, 2].grid(alpha=0.25)
    axes[1, 2].legend(fontsize=7.0, frameon=False)
    axes[0, 0].legend(fontsize=6.5, frameon=False)

    plt.tight_layout()
    plt.savefig(os.path.join(FIGS, "fig3_fss_cutoffs_and_slopes.png"), dpi=140)
    plt.close()


if __name__ == "__main__":
    fig1_phase_map()
    if os.path.exists(os.path.join(DATA, "fss_results.json")):
        fig2_fss_pdfs()
        fig3_fss_cutoffs_and_slopes()
    print("Figures saved to", FIGS)
