#!/usr/bin/env python3
"""Generate publication-grade summary figures and tables for PC-004967."""
import glob
import json
import math
import os
from collections import defaultdict
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DATA_DIR = "submission/PC-004967/data"
FIG_DIR = "submission/PC-004967/figures"
os.makedirs(FIG_DIR, exist_ok=True)


def load_all():
    rows = []
    for p in sorted(glob.glob(os.path.join(DATA_DIR, "prod_batch*.jsonl"))):
        with open(p) as f:
            for ln in f:
                ln = ln.strip()
                if ln.startswith("{"):
                    rows.append(json.loads(ln))
    return rows


def agg(rows, series_name, L=None):
    by_T = defaultdict(list)
    for r in rows:
        if r["series"] == series_name and (L is None or r["L"] == L):
            by_T[r["T"]].append(r)
    out = []
    for T in sorted(by_T.keys(), reverse=True):
        rs = by_T[T]
        rec = {"T": T, "n": len(rs)}
        for k in ["tau_alpha", "beta_10_90", "rmse_10_90", "chi4_peak", "alpha2_peak",
                  "D_hop_tau", "D_onsite_tau", "D_el_tau", "D_tot_tau",
                  "slope_hop", "slope_el", "slope_tot", "ev_per_site_tau",
                  "std_sig", "max_dP_halves", "mean_E_eq"]:
            vals = [x[k] for x in rs if k in x and x[k] is not None and math.isfinite(x[k])
                    and not (k.startswith(("tau_", "D_")) and x[k] <= 0)]
            if vals:
                a = np.array(vals, float)
                rec[k] = float(a.mean())
                rec[k + "_se"] = float(a.std(ddof=1) / math.sqrt(len(a))) if len(a) > 1 else 0.0
            else:
                rec[k] = float("nan")
                rec[k + "_se"] = 0.0
        out.append(rec)
    return out


def plot_fig1_persistence(rows):
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.0))
    specs = [
        ("S1_unif_esh", "Baseline uniform\n($\\sigma_Y=1, K=1$)", axes[0]),
        ("S2_wsig05_z1_esh", "Pure-Eshelby Weibull\n($\\sigma_Y \\sim \\mathrm{Exp}(0.5), z_0=1$)", axes[1]),
        ("S4_expE0c_esh", "Hybrid core barrier + ceiling\n($E_0 \\sim \\mathrm{Exp}(0.3), \\sigma_{\\rm mec}=2$)", axes[2]),
    ]
    for ser, title, ax in specs:
        files = sorted(glob.glob(os.path.join(DATA_DIR, "curves", f"{ser}_L64_T*_P.csv")))
        # Sort by descending T
        def get_T(fp):
            base = os.path.basename(fp)
            return float(base.split("_T")[1].split("_P.csv")[0])
        files.sort(key=get_T, reverse=True)
        cmap = plt.cm.viridis(np.linspace(0.1, 0.9, max(len(files), 1)))
        for fp, c in zip(files, cmap):
            T = get_T(fp)
            arr = np.loadtxt(fp, delimiter=",", skiprows=1)
            t, P = arr[:, 0], arr[:, 1]
            # Interpolate tau_alpha
            idx = np.where((P[:-1] >= np.e**-1) & (P[1:] <= np.e**-1))[0]
            if len(idx) == 0:
                continue
            i = idx[0]
            f = (P[i] - np.e**-1) / (P[i] - P[i + 1])
            tau = math.exp(math.log(t[i]) * (1 - f) + math.log(t[i + 1]) * f)
            recs = [x for x in agg(rows, ser, 64) if abs(x["T"] - T) < 1e-6]
            b = recs[0]["beta_10_90"] if recs else float("nan")
            ax.semilogx(t / tau, P, lw=1.8, color=c, label=f"T={T:.3g} ($\\beta$={b:.2f})")
        # Reference exponential
        x = np.geomspace(1e-3, 10, 200)
        ax.semilogx(x, np.exp(-x), "k--", lw=1.1, alpha=0.6, label="$\\beta=1$ exp.")
        ax.semilogx(x, np.exp(-x**0.6), "r:", lw=1.2, alpha=0.7, label="$\\beta=0.6$ KWW")
        ax.axhline(np.e**-1, color="gray", ls="-", lw=0.6, alpha=0.5)
        ax.set_xlim(1e-3, 8)
        ax.set_ylim(0, 1.02)
        ax.set_xlabel("$t / \\tau_\\alpha$")
        ax.set_ylabel("$P(t)$")
        ax.set_title(title, fontsize=10.5)
        ax.legend(fontsize=7.3, frameon=False, loc="lower left")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig1_persistence_collapse.png"), dpi=160, bbox_inches="tight")
    plt.close(fig)


def plot_fig2_beta_and_SE(rows):
    fig, axes = plt.subplots(2, 2, figsize=(11.4, 8.8))
    palette = {
        "S1_unif_esh": ("#444444", "o", "Uniform baseline (scalar)"),
        "S7_tens_unif": ("#888888", "s", "Uniform baseline (tensor)"),
        "S2_wsig05_z1_esh": ("#d62728", "^", "Weibull $\\sigma_Y$ ($p_1=0.5, z_0=1$)"),
        "S3_wsig05_z05_esh": ("#ff7f0e", "v", "Weibull $\\sigma_Y$ ($p_1=0.5, z_0=0.5$)"),
        "S4_expE0c_esh": ("#1f77b4", "D", "Exp $E_0$ + ceil ($\\sigma_{\\rm mec}=2$)"),
        "S5_gE0c_esh": ("#2ca02c", "P", "Gauss $E_0$ + ceil ($\\sigma_{\\rm mec}=2.5$)"),
        "S7_tens_gE0c": ("#17becf", "X", "Tensor Gauss $E_0$ + ceil"),
        "S6_gsig07_esh": ("#9467bd", "*", "Gauss $\\sigma_Y$ ($s=0.7$, soft)"),
        "S6_lnK10_esh": ("#8c564b", "h", "Lognorm $K$ ($s=1.0$, soft)"),
    }
    legend_handles = []
    legend_labels = []
    for ser, (col, mk, lab) in palette.items():
        s = agg(rows, ser, 64)
        s = [x for x in s if math.isfinite(x["tau_alpha"]) and x["tau_alpha"] > 0]
        if not s:
            continue
        tau = np.array([x["tau_alpha"] for x in s])
        b = np.array([x["beta_10_90"] for x in s])
        bse = np.array([x["beta_10_90_se"] for x in s])
        dh = np.array([x["D_hop_tau"] for x in s])
        dhse = np.array([x["D_hop_tau_se"] for x in s])
        do = np.array([x["D_onsite_tau"] for x in s])
        dose = np.array([x["D_onsite_tau_se"] for x in s])
        chi = np.array([x["chi4_peak"] for x in s])

        h = axes[0, 0].errorbar(tau, b, yerr=bse, color=col, marker=mk, ms=5.5, lw=1.5, label=lab)
        legend_handles.append(h)
        legend_labels.append(lab)
        axes[0, 1].errorbar(tau, dh / dh[0], yerr=dhse / dh[0], color=col, marker=mk, ms=5.5, lw=1.5)
        axes[1, 0].errorbar(tau, do / do[0], yerr=dose / do[0], color=col, marker=mk, ms=5.5, lw=1.5)
        axes[1, 1].loglog(tau, chi, color=col, marker=mk, ms=5.5, lw=1.5)

    # Mark L=128 check at T=0.032 for S2 Weibull to contrast with L=64 finite-size burst
    s2_128 = agg(rows, "FSS_wsig05_T0032_check", 128)
    if s2_128 and math.isfinite(s2_128[0]["tau_alpha"]):
        h128 = axes[0, 0].plot(s2_128[0]["tau_alpha"], s2_128[0]["beta_10_90"],
                               marker="*", ms=11, color="#d62728", mec="k", mew=0.6, ls="none",
                               label="Weibull $L=128, T=0.032$")
        legend_handles.append(h128[0])
        legend_labels.append("Weibull $L=128, T=0.032$")

    # Benchmark bands for beta (Sengupta et al. 2013 & Scalliet et al. 2022)
    band = axes[0, 0].axhspan(0.56, 0.72, color="gold", alpha=0.18, label="Fragile MD band (0.56–0.72)")
    axes[0, 0].annotate("$T=0.022$ ($L=64$):\n$1.02\\pm0.27$", xy=(3.595e6, 1.02),
                        xytext=(1.8e7, 0.99), fontsize=6.6, color="#d62728",
                        arrowprops=dict(arrowstyle="->", color="#d62728", lw=0.7))
    axes[0, 0].set_xscale("log")
    axes[0, 0].set_ylim(0.45, 1.08)
    axes[0, 0].set_xlabel("$\\tau_\\alpha$")
    axes[0, 0].set_ylabel("Stretching exponent $\\beta$ (fit [0.1, 0.9])")
    axes[0, 0].set_title("(a) KWW persistence stretching")

    # Fractional SE guide lines (xi = 0.75 => slope 0.25, xi = 0.83 => slope 0.17)
    xg = np.geomspace(1e1, 1e8, 50)
    axes[0, 1].plot(xg, (xg / xg[0]) ** 0.17, "k--", lw=1.1, alpha=0.6, label="3D KA $\\xi=0.83$ (slope $0.17$)")
    axes[0, 1].set_xscale("log")
    axes[0, 1].set_yscale("log")
    axes[0, 1].set_xlabel("$\\tau_\\alpha$")
    axes[0, 1].set_ylabel("$D_{\\rm hop}\\tau_\\alpha / (D_{\\rm hop}\\tau_\\alpha)_{\\rm hi}$")
    axes[0, 1].set_title("(b) Rule 1a: mobile hopping tracer ($D_{\\rm hop}\\tau_\\alpha$)")

    axes[1, 0].plot(xg, (xg / xg[0]) ** 0.25, "k--", lw=1.1, alpha=0.6, label="2D/3D R10 $\\xi=0.75$ (slope $0.25$)")
    axes[1, 0].set_xscale("log")
    axes[1, 0].set_yscale("log")
    axes[1, 0].set_xlabel("$\\tau_\\alpha$")
    axes[1, 0].set_ylabel("$D_{\\rm onsite}\\tau_\\alpha / (D_{\\rm onsite}\\tau_\\alpha)_{\\rm hi}$")
    axes[1, 0].set_title("(c) Rule 1b: on-site rate proxy ($D_{\\rm onsite}\\tau_\\alpha$)")

    axes[1, 1].set_xlabel("$\\tau_\\alpha$")
    axes[1, 1].set_ylabel("$\\chi_4^*$")
    axes[1, 1].set_title("(d) Dynamic susceptibility peak $\\chi_4^*$")

    for ax in axes.ravel():
        ax.grid(alpha=0.22, which="both")
    axes[0, 0].legend(handles=[band], labels=["Fragile MD band (0.56–0.72)"], fontsize=7.3, frameon=False, loc="lower left")
    axes[0, 1].legend(fontsize=7.3, frameon=False, loc="upper left")
    axes[1, 0].legend(fontsize=7.3, frameon=False, loc="upper left")
    fig.legend(legend_handles, legend_labels, loc="upper center", bbox_to_anchor=(0.5, 0.995),
               ncol=5, fontsize=7.5, frameon=False)
    fig.tight_layout(rect=[0, 0, 1, 0.925])
    fig.savefig(os.path.join(FIG_DIR, "fig2_beta_SE_chi4.png"), dpi=160, bbox_inches="tight")
    plt.close(fig)


def plot_fig3_controls(rows):
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.1))
    # Panel (a): Pure-Eshelby Weibull vs mf_shuffled
    for ser, col, ls, lab in [
        ("S2_wsig05_z1_esh", "#d62728", "-", "Eshelby"),
        ("S2_wsig05_z1_mf", "#1f77b4", "--", "MF shuffled"),
    ]:
        s = [x for x in agg(rows, ser, 64) if math.isfinite(x["tau_alpha"]) and x["tau_alpha"] > 0]
        if not s: continue
        axes[0].errorbar([1/x["T"] for x in s], [x["D_hop_tau"] for x in s],
                         yerr=[x["D_hop_tau_se"] for x in s], color=col, ls=ls, marker="o", label=lab)
    axes[0].set_xlabel("$1/T$")
    axes[0].set_ylabel("$D_{\\rm hop} \\tau_\\alpha$")
    axes[0].set_title("(a) Weibull $\\sigma_Y$: Eshelby drives $D_{\\rm hop}\\tau_\\alpha$")
    axes[0].legend(frameon=False)
    axes[0].grid(alpha=0.25)

    # Panel (b): Hybrid exp_E0_cap vs mf_shuffled vs none
    for ser, col, ls, lab in [
        ("S4_expE0c_esh", "#1f77b4", "-", "Eshelby ($\\sigma_{\\rm mec}=2$)"),
        ("S4_expE0c_mf", "#ff7f0e", "--", "MF shuffled"),
        ("S4_expE0c_none", "#2ca02c", ":", "No interaction ($T>0.3$)"),
    ]:
        s = [x for x in agg(rows, ser, 64) if math.isfinite(x["tau_alpha"]) and x["tau_alpha"] > 0]
        if not s: continue
        axes[1].semilogy([1/x["T"] for x in s], [x["tau_alpha"] for x in s], color=col, ls=ls, marker="s", label=lab)
    axes[1].axvline(1.0 / 0.3, color="#2ca02c", ls=":", alpha=0.5, lw=1.0, label="Trap $T_g=\\bar{E}_0=0.3$")
    axes[1].set_xlabel("$1/T$")
    axes[1].set_ylabel("$\\tau_\\alpha$")
    axes[1].set_title("(b) Exp $E_0$: stress+ceiling restores ergodicity below $T_g$")
    axes[1].legend(fontsize=7.5, frameon=False)
    axes[1].grid(alpha=0.25)

    # Panel (c): Hybrid gauss_E0_cap vs mf_shuffled vs none (D_onsite*tau)
    for ser, col, ls, lab in [
        ("S5_gE0c_esh", "#2ca02c", "-", "Eshelby ($\\sigma_{\\rm mec}=2.5$)"),
        ("S5_gE0c_mf", "#ff7f0e", "--", "MF shuffled"),
        ("S5_gE0c_none", "#d62728", ":", "No interaction"),
    ]:
        s = [x for x in agg(rows, ser, 64) if math.isfinite(x["tau_alpha"]) and x["tau_alpha"] > 0]
        if not s: continue
        axes[2].errorbar([1/x["T"] for x in s], [x["D_onsite_tau"] for x in s],
                         yerr=[x["D_onsite_tau_se"] for x in s], color=col, ls=ls, marker="^", label=lab)
    axes[2].set_xlabel("$1/T$")
    axes[2].set_ylabel("$D_{\\rm onsite} \\tau_\\alpha$")
    axes[2].set_title("(c) Gauss $E_0$: Eshelby vs trap")
    axes[2].legend(fontsize=7.8, frameon=False)
    axes[2].grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig3_controls_eshelby_vs_mf_none.png"), dpi=160, bbox_inches="tight")
    plt.close(fig)


def plot_fig4_fss(rows):
    fig, axes = plt.subplots(1, 3, figsize=(13.0, 3.9))
    specs = [
        ("FSS_unif_T004", "#444444", "o", "Uniform ($T=0.04$)"),
        ("FSS_wsig05_T008", "#d62728", "^", "Weibull $\\sigma_Y$ ($T=0.08$)"),
        ("FSS_expE0c_T015", "#1f77b4", "D", "Exp $E_0$+ceil ($T=0.15$)"),
        ("FSS_gE0c_T009", "#2ca02c", "P", "Gauss $E_0$+ceil ($T=0.09$)"),
    ]
    for ser, col, mk, lab in specs:
        Ls, taus, bs, dos, dhs, bse, dose, dhse = [], [], [], [], [], [], [], []
        for L in [16, 32, 64, 128]:
            s = agg(rows, ser, L)
            if not s or not math.isfinite(s[0]["tau_alpha"]):
                continue
            r = s[0]
            Ls.append(L); taus.append(r["tau_alpha"])
            bs.append(r["beta_10_90"]); bse.append(r["beta_10_90_se"])
            dos.append(r["D_onsite_tau"]); dose.append(r["D_onsite_tau_se"])
            dhs.append(r["D_hop_tau"]); dhse.append(r["D_hop_tau_se"])
        if not Ls:
            continue
        axes[0].errorbar(Ls, bs, yerr=bse, color=col, marker=mk, lw=1.5, label=lab)
        axes[1].errorbar(Ls, dos, yerr=dose, color=col, marker=mk, lw=1.5, label=lab)
        axes[2].errorbar(Ls, dhs, yerr=dhse, color=col, marker=mk, lw=1.5, label=lab)
    for ax, yl, tt in zip(axes, ["$\\beta$ (fit [0.1, 0.9])", "$D_{\\rm onsite}\\tau_\\alpha$", "$D_{\\rm hop}\\tau_\\alpha$"],
                          ["(a) $\\beta$ vs $L$", "(b) $D_{\\rm onsite}\\tau_\\alpha$ vs $L$", "(c) $D_{\\rm hop}\\tau_\\alpha$ vs $L$"]):
        ax.set_xscale("log", base=2)
        ax.set_xticks([16, 32, 64, 128])
        ax.set_xticklabels(["16", "32", "64", "128"])
        ax.set_xlabel("System size $L$")
        ax.set_ylabel(yl)
        ax.set_title(tt)
        ax.grid(alpha=0.25)
    axes[0].set_ylim(0.52, 0.96)
    axes[0].legend(fontsize=6.9, frameon=False, ncol=1, loc="center right", bbox_to_anchor=(0.99, 0.67))
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig4_finite_size_scaling.png"), dpi=160, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    rows = load_all()
    print(f"Loaded {len(rows)} rows.")
    plot_fig1_persistence(rows)
    plot_fig2_beta_and_SE(rows)
    plot_fig3_controls(rows)
    plot_fig4_fss(rows)
    print("Saved 4 figures to", FIG_DIR)
