#!/usr/bin/env python3
"""Generate publication-quality summary figures for PC-015119 from saved JSON results."""
import json
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
RES_DIR = os.path.join(SCRIPT_DIR, "results")
FIG_DIR = os.path.join(SCRIPT_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

sys.path.insert(0, SCRIPT_DIR)
import cosmology as co

plt.rcParams.update({
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "legend.fontsize": 7.8,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "figure.dpi": 150,
    "savefig.bbox": "tight",
})

SN_ORDER = ["none", "pantheonplus", "dovekie", "union3", "desy5"]
SN_LABEL = {
    "none": "DESI+CMB\n(no SN)",
    "pantheonplus": "+Pantheon+",
    "dovekie": "+DES-\nDovekie",
    "union3": "+Union3",
    "desy5": "+DESY5",
}
SN_COLORS = {
    "none": "#555555",
    "pantheonplus": "#1f77b4",
    "dovekie": "#2ca02c",
    "union3": "#ff7f0e",
    "desy5": "#d62728",
}


def fig1_prior_vs_form(b2):
    models_8 = ["CPL", "BA", "JBP", "EXP", "LOG", "LOGb", "Pade1", "SIN"]
    m_col = {
        "CPL": "#1f77b4", "BA": "#d62728", "JBP": "#e377c2", "EXP": "#2ca02c",
        "LOG": "#9467bd", "LOGb": "#ff7f0e", "Pade1": "#8c564b", "SIN": "#17becf",
    }
    m_mk = {m: ("D" if m == "JBP" else "o") for m in models_8}

    fig, axes = plt.subplots(1, 3, figsize=(14.4, 4.4), sharey=True)
    x = np.arange(len(SN_ORDER))
    offsets = np.linspace(-0.29, 0.29, len(models_8))

    # Panel A: Li26 raw box prior [-3,2] x [-8,3] (all 8 affine forms)
    ax = axes[0]
    for j, m in enumerate(models_8):
        ys = [b2[sn][f"{m}__Li26_box"]["lnB"] for sn in SN_ORDER]
        ax.scatter(x + offsets[j], ys, color=m_col[m], marker=m_mk[m],
                   s=36 if m == "JBP" else 32, label=m, zorder=4 if m == "JBP" else 3,
                   edgecolors="k", linewidths=0.35)
    ax.set_title("(a) Raw box prior $w_a\\in[-8,3]$ (all 8 affine)\n(2.07–2.24 nat SN spread; 1.94–1.98 Occam)")
    ax.set_ylabel(r"$\ln B_{M/\Lambda\mathrm{CDM}}$")

    # Panel B: Matched z=1 evolution prior Mz1(1.0) (all 8 affine forms + Eq. 15 Thawing_alg)
    ax = axes[1]
    for j, m in enumerate(models_8):
        ys = [b2[sn][f"{m}__Mz1_s1.0"]["lnB"] for sn in SN_ORDER]
        ax.scatter(x + offsets[j], ys, color=m_col[m], marker=m_mk[m],
                   s=36 if m == "JBP" else 32, label=m, zorder=4 if m == "JBP" else 3,
                   edgecolors="k", linewidths=0.35)
    # Overlay DESI DR2 Eq. (15) Thawing_alg (b=0.5, w >= -1, p <= 30)
    y_thaw = [b2[sn]["Thawing_alg"]["lnB"] for sn in SN_ORDER]
    ax.scatter(x, y_thaw, marker="*", s=115, color="gold", edgecolors="k", linewidths=0.7,
               label="Thawing_alg (Eq. 15)", zorder=5)
    ax.set_title("(b) Matched-$\\Delta w(z{=}1)$ ($\\sigma=1.0$; all 8 affine)\n(all 8: 0.96–1.92; 7 non-JBP: 0.23–0.28 on 3 SN)")
    ax.legend(loc="upper left", ncol=2, frameon=True, framealpha=0.9, fontsize=7.2)

    # Panel C: Prior-width flexibility sweep for CPL (sigma = 0.25, 0.5, 1.0, 2.0) vs DESI box
    ax = axes[2]
    widths = [("Mz1_s0.25", r"$\sigma=0.25$", "#d62728", "o"),
              ("Mz1_s0.5",  r"$\sigma=0.50$", "#ff7f0e", "s"),
              ("Mz1_s1.0",  r"$\sigma=1.00$", "#1f77b4", "^"),
              ("Mz1_s2.0",  r"$\sigma=2.00$", "#444444", "v"),
              ("DESI_box",  "DESI box", "#2ca02c", "D")]
    for k, lbl, col, mk in widths:
        ys = [b2[sn][f"CPL__{k}"]["lnB"] for sn in SN_ORDER]
        ax.plot(x, ys, marker=mk, color=col, lw=1.4, ms=5.5, label=lbl, zorder=3)
    ax.set_title("(c) CPL flexibility-width sweep\n(1.35–3.43 nat swing; 1.0–3.3× all-8 spread)")
    ax.legend(loc="upper left", frameon=True, framealpha=0.9)

    for ax in axes:
        ax.axhline(0, color="k", lw=0.8, ls="--", alpha=0.6)
        ax.axhspan(-1, 1, color="gray", alpha=0.08)
        ax.axhline(2.5, color="#888888", lw=0.6, ls=":")
        ax.axhline(-2.5, color="#888888", lw=0.6, ls=":")
        ax.set_xticks(x)
        ax.set_xticklabels([SN_LABEL[s] for s in SN_ORDER], fontsize=7.6)
        ax.grid(axis="y", alpha=0.25)
        ax.set_ylim(-4.8, 5.8)

    axes[2].text(0.05, 2.62, "mod.", fontsize=6.8, color="#666666", ha="left")
    axes[2].text(0.05, -2.62, "mod. Λ", fontsize=6.8, color="#666666", ha="left", va="top")
    fig.suptitle("PC-015119: Raw Box Prior Distortion vs. Matched Functional Priors vs. Flexibility Width", y=1.02, fontsize=11.5)
    fig.savefig(os.path.join(FIG_DIR, "fig1_prior_vs_form_lnB.png"))
    plt.close(fig)


def fig2_wz_and_zc(b2, b4):
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.3))
    z_pts = np.array([0.0, 0.2, 0.5, 0.7, 1.0, 1.5])
    z_keys = [f"z={z:.1f}" for z in z_pts]

    # Panel A: w(z) medians across smooth models + Spl6_iid on DES-Dovekie
    # Panel B: w(z) medians on DESY5
    models_plot = [
        ("CPL", "CPL", "#1f77b4", "-", 1.8),
        ("BA", "BA", "#d62728", "-", 1.4),
        ("JBP", "JBP", "#ff7f0e", "--", 1.5),
        ("EXP", "EXP", "#2ca02c", "-", 1.3),
        ("LOGb", "LOGb", "#9467bd", "-.", 1.3),
        ("Pade1", "Padé-1", "#8c564b", "--", 1.3),
        ("SIN", "SIN", "#17becf", ":", 1.6),
        ("Cheb3", "Cheb N=3", "k", "-", 1.6),
        ("GP_RBF_0.4", "GP RBF l=0.4", "#e377c2", "-.", 1.5),
        ("Spl6_iid", "Spline K=6 (iid)", "#7f7f7f", ":", 1.4),
    ]

    for ax, sn, title in [(axes[0], "dovekie", "(a) $w(z)$ median: DESI DR2+CMB+DES-Dovekie"),
                          (axes[1], "desy5", "(b) $w(z)$ median: DESI DR2+CMB+DESY5")]:
        # Shade CPL 68% CI
        ws_cpl = b2[sn]["CPL__Mz1_s1.0"]["diag"]["w_stats"]
        lo = [ws_cpl[k]["lo68"] for k in z_keys]
        hi = [ws_cpl[k]["hi68"] for k in z_keys]
        ax.fill_between(z_pts, lo, hi, color="#1f77b4", alpha=0.14, label="CPL 68% CI")
        for key, lbl, col, ls, lw in models_plot:
            if key in ("CPL", "BA", "JBP", "EXP", "LOGb", "Pade1", "SIN"):
                ws = b2[sn][f"{key}__Mz1_s1.0"]["diag"]["w_stats"]
            elif key == "Cheb3":
                ws = b4["chebyshev"][sn]["N3_s1.0_a0"]["diag"]["w_stats"]
            elif key == "GP_RBF_0.4":
                ws = b4["gp"][sn]["rbf"]["sf1.0_l0.4"]["w_stats"]
            else:
                ws = b4["splines"][sn]["K6_iid_s1.0"]["diag"]["w_stats"]
            med = [ws[k]["median"] for k in z_keys]
            ax.plot(z_pts, med, color=col, ls=ls, lw=lw, label=lbl, marker="o", ms=3)
        ax.axhline(-1.0, color="k", lw=0.9, ls="--", alpha=0.7)
        ax.axvspan(0.16, 0.24, color="gold", alpha=0.12)
        ax.axvspan(0.66, 0.74, color="cyan", alpha=0.12)
        ax.set_xlabel("Redshift $z$")
        ax.set_ylabel("$w(z)$")
        ax.set_title(title)
        ax.set_ylim(-1.45, -0.10)
        ax.set_xlim(-0.04, 1.54)
        ax.grid(alpha=0.25)
    axes[0].legend(loc="lower left", ncol=2, fontsize=6.8, frameon=True, framealpha=0.9)

    # Panel C: Crossing redshift z_c across models and SN samples
    ax = axes[2]
    m_zc = ["JBP", "Pade1", "CPL", "BA", "EXP", "LOGb", "Pade01", "SIN", "Cheb3"]
    y_pos = np.arange(len(m_zc))
    for i_sn, sn in enumerate(["pantheonplus", "dovekie", "union3", "desy5"]):
        dy = (i_sn - 1.5) * 0.17
        for j, m in enumerate(m_zc):
            if m == "Cheb3":
                zc = b4["chebyshev"][sn]["N3_s1.0_a0"]["diag"]["zc"]
            else:
                zc = b2[sn][f"{m}__Mz1_s1.0"]["diag"]["zc"]
            if zc["median"] is None:
                continue
            ax.errorbar(zc["median"], j + dy,
                        xerr=[[zc["median"] - zc["lo68"]], [zc["hi68"] - zc["median"]]],
                        fmt="o", color=SN_COLORS[sn], ms=3.8, lw=1.1,
                        label=SN_LABEL[sn].replace("\n", " ") if j == 0 else None)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(["Padé-1" if m == "Pade1" else ("Padé[0/1]" if m == "Pade01" else m) for m in m_zc])
    ax.set_xlabel("Crossing redshift $z_c$ (median & 68% CI)")
    ax.set_title("(c) $z_c$ shifts by $\\Delta z_c \\approx 0.17\\text{–}0.19$")
    ax.set_xlim(0.15, 0.72)
    ax.grid(axis="x", alpha=0.25)
    ax.legend(loc="upper left", fontsize=7.5, frameon=True, framealpha=0.9)

    fig.suptitle("PC-015119: Parameterization-Invariant Pivots ($z\\approx 0.2, 0.7$) vs. Shifting $w(0)$ and $z_c$", y=1.02, fontsize=11.5)
    fig.savefig(os.path.join(FIG_DIR, "fig2_wz_and_zc_robustness.png"))
    plt.close(fig)


def fig3_flexible_and_gp(b4):
    fig = plt.figure(figsize=(13.6, 4.4))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.05, 1.0, 1.15], wspace=0.30)

    # Panel A: Chebyshev N=1..5 lnB & P(w0>-1)
    ax = fig.add_subplot(gs[0, 0])
    Ns = [1, 2, 3, 4, 5]
    for sn in SN_ORDER:
        ys = [b4["chebyshev"][sn][f"N{n}_s1.0_a0"]["lnB"] for n in Ns]
        ax.plot(Ns, ys, marker="o", color=SN_COLORS[sn], lw=1.6, label=SN_LABEL[sn].replace("\n", " "))
    ax.axhline(0, color="k", lw=0.8, ls="--", alpha=0.6)
    ax.set_xticks(Ns)
    ax.set_xlabel("Chebyshev order $N$ ($d_{\\rm DE}=N+1$)")
    ax.set_ylabel(r"$\ln B_{M/\Lambda\mathrm{CDM}}$ ($\sigma_w=1, \alpha=0$)")
    ax.set_title("(a) Chebyshev order sweep\n($\\Delta\\chi^2$ plateaus by $N=1$)")
    ax.grid(alpha=0.25)
    ax.legend(loc="lower left", fontsize=7.2, frameon=True, framealpha=0.9)

    # Panel B: GP RBF (sigma_f, ell_a) heatmap of lnB on DES-Dovekie
    ax = fig.add_subplot(gs[0, 1])
    sfs = [0.25, 0.5, 1.0, 1.5, 2.0]
    ells = [0.15, 0.25, 0.40, 0.65, 1.0, 2.0]
    mat = np.zeros((len(sfs), len(ells)))
    for i, sf in enumerate(sfs):
        for j, el in enumerate(ells):
            mat[i, j] = b4["gp"]["dovekie"]["rbf"][f"sf{sf}_l{el}"]["lnB"]
    norm = TwoSlopeNorm(vmin=np.min(mat), vcenter=0.0, vmax=max(np.max(mat), 0.5))
    im = ax.imshow(mat, aspect="auto", origin="lower", cmap="RdBu_r", norm=norm)
    for i in range(len(sfs)):
        for j in range(len(ells)):
            ax.text(j, i, f"{mat[i, j]:+.1f}", ha="center", va="center", fontsize=6.8,
                    color="white" if abs(mat[i, j]) > 1.8 else "black")
    ax.set_xticks(range(len(ells))); ax.set_xticklabels([str(e) for e in ells])
    ax.set_yticks(range(len(sfs))); ax.set_yticklabels([str(s) for s in sfs])
    ax.set_xlabel("Correlation length $\\ell_a$ (in scale factor)")
    ax.set_ylabel("Amplitude $\\sigma_f$")
    ax.set_title("(b) GP RBF $\\ln B$ grid\n(DESI DR2+CMB+DES-Dovekie)")
    plt.colorbar(im, ax=ax, shrink=0.82, label=r"$\ln B$")

    # Panel C: Hierarchical GP marginalized lnB across 3 kernels x 4 hyperpriors
    ax = fig.add_subplot(gs[0, 2])
    hps = [("U_sf__LogU_ell", "U×LogU"), ("U_sf__U_ell", "U×U"),
           ("sf1__LogU_ell", "sf1×LogU"), ("sf1__GIG_DESI", "sf1×GIG")]
    k_cols = {"rbf": "#1f77b4", "matern52": "#2ca02c", "matern32": "#d62728"}
    k_mks = {"rbf": "o", "matern52": "s", "matern32": "^"}
    x_sn = np.arange(len(SN_ORDER))
    for ik, kern in enumerate(["rbf", "matern52", "matern32"]):
        for ih, (hp, hlbl) in enumerate(hps):
            ys = [b4["gp_hierarchical"][sn][kern][hp]["lnB_marg"] for sn in SN_ORDER]
            dx = (ik - 1) * 0.22 + (ih - 1.5) * 0.04
            lbl = f"{kern}" if ih == 0 else None
            ax.scatter(x_sn + dx, ys, color=k_cols[kern], marker=k_mks[kern], s=26, alpha=0.85,
                       edgecolors="k", linewidths=0.25, label=lbl)
    ax.axhline(0, color="k", lw=0.8, ls="--", alpha=0.6)
    ax.set_xticks(x_sn); ax.set_xticklabels([SN_LABEL[s] for s in SN_ORDER], fontsize=7.5)
    ax.set_ylabel(r"Marginalized $\ln B_{\rm GP/\Lambda CDM}$")
    ax.set_title("(c) Hierarchical GP: 3 kernels × 4 hyperpriors\n(tightly clustered within ~0.5 nats)")
    ax.grid(axis="y", alpha=0.25)
    ax.legend(loc="upper left", fontsize=7.5, frameon=True, framealpha=0.9)

    fig.suptitle("PC-015119: Flexible Non-Parametric Reconstructions (Chebyshev & Exact KL Gaussian Processes)", y=1.02, fontsize=11.5)
    fig.savefig(os.path.join(FIG_DIR, "fig3_flexible_and_gp_hyperpriors.png"))
    plt.close(fig)


def fig4_crossing_and_conv(b1, b2, b3, b5):
    fig, axes = plt.subplots(1, 3, figsize=(14.0, 4.35))
    fig.subplots_adjust(wspace=0.28)

    # Panel A: ln B(free / non-crossing w >= -1) across 9 smooth models & 5 datasets
    ax = axes[0]
    m_nc = ["CPL", "BA", "JBP", "EXP", "LOGb", "Pade1", "Cheb2", "Cheb3", "GP_RBF_0.5"]
    x_m = np.arange(len(m_nc))
    for i_sn, sn in enumerate(SN_ORDER):
        ys = [b3[sn][m]["lnB_free_vs_nc"] for m in m_nc]
        ax.plot(x_m, ys, marker="o", ms=4.2, color=SN_COLORS[sn], lw=1.3, label=SN_LABEL[sn].replace("\n", " "))
    ax.axhline(2.5, color="#666666", lw=0.7, ls=":", label="moderate (2.5)")
    ax.axhline(5.0, color="#666666", lw=0.7, ls="--", label="strong (5.0)")
    ax.set_xticks(x_m)
    ax.set_xticklabels(["CPL", "BA", "JBP", "EXP", "LOGb", "Padé-1", "Cheb2", "Cheb3", "GP0.5"], rotation=32, ha="right", fontsize=7.8)
    ax.set_ylabel(r"$\ln B_{\mathrm{free} / (w\geq -1)}$")
    ax.set_title("(a) Smooth-family crossing evidence\n(all positive: +1.6 to +9.6 nats)")
    ax.grid(axis="y", alpha=0.25)
    ax.legend(loc="upper left", fontsize=6.4, ncol=2, frameon=True, framealpha=0.9)

    # Panel B: dchi2 decomposition of CPL vs Thawing_alg (computed directly)
    import likelihood as lk
    ax = axes[1]
    sn4 = ["pantheonplus", "dovekie", "union3", "desy5"]
    x4 = np.arange(len(sn4))
    w_bar = 0.34
    for offset, mkey, mspec, lbl in [
        (-w_bar / 2, "CPL__Mz1_s1.0", {"type": "2param", "name": "CPL"}, "CPL"),
        (+w_bar / 2, "Thawing_alg", {"type": "Thawing", "b": 0.5}, "Thaw_alg (Eq. 15)"),
    ]:
        dB, dC, dS = [], [], []
        for sn in sn4:
            lik = lk.JointLikelihood(os.path.join(SCRIPT_DIR, "data"), sn_name=sn, cmb_mode="desi25")
            lik.set_model({"type": "LCDM"})
            _, pL = lik.chi2_batch(np.array([b2[sn]["LCDM"]["x_map"]]), return_parts=True)
            lik.set_model(mspec)
            _, pM = lik.chi2_batch(np.array([b2[sn][mkey]["x_map"]]), return_parts=True)
            dB.append(float(pM["chi2_bao"][0] - pL["chi2_bao"][0]))
            dC.append(float(pM["chi2_cmb"][0] - pL["chi2_cmb"][0]))
            dS.append(float(pM["chi2_sn"][0] - pL["chi2_sn"][0]))
        dB, dC, dS = np.array(dB), np.array(dC), np.array(dS)
        # Plot negative (gain over LCDM) stacked for SN and BAO+CMB, positive below 0
        ax.bar(x4 + offset, -dS, width=w_bar, color="#1f77b4" if lbl == "CPL" else "#ff7f0e",
               edgecolor="k", lw=0.5, label=f"{lbl}: SN gain")
        ax.bar(x4 + offset, -(dB + dC), bottom=np.where(-(dB + dC) > 0, -dS, 0),
               width=w_bar, color="#2ca02c" if lbl == "CPL" else "#d62728",
               edgecolor="k", lw=0.5, hatch="//", label=f"{lbl}: BAO+CMB gain")
    ax.axhline(0, color="k", lw=0.8)
    ax.set_xticks(x4); ax.set_xticklabels(["Pantheon+", "DES-\nDovekie", "Union3", "DESY5"], fontsize=8)
    ax.set_ylabel(r"$-\Delta\chi^2$ contribution (vs $\Lambda$CDM)")
    ax.set_title("(b) Eq. 15 Thawing_alg beats CPL on SN\nbut loses 4.5–6.5 on BAO+CMB")
    ax.legend(loc="upper left", fontsize=6.6, frameon=True, framealpha=0.9)
    ax.grid(axis="y", alpha=0.25)

    # Panel C: Convergence (AIS N-sweep + GP KL truncation)
    ax = axes[2]
    for kern, col, mk in [("rbf", "#1f77b4", "o"), ("matern52", "#2ca02c", "s"), ("matern32", "#d62728", "^")]:
        rows = [r for r in b1["gp_kl_convergence"] if r["kernel"] == kern]
        rs = [r["rank"] for r in rows]
        dz = [r["lnZ"] - rows[-1]["lnZ"] for r in rows]
        es = [r["lnZ_err"] for r in rows]
        ax.errorbar(rs, dz, yerr=es, marker=mk, color=col, lw=1.4, ms=5, label=f"GP {kern} ($\\ell_a=0.25$)")
    ax.axhline(0, color="k", lw=0.8, ls="--", alpha=0.6)
    ax.axhspan(-0.02, 0.02, color="gray", alpha=0.14, label="$\\pm 0.02$ nats")
    ax.set_xlabel("KL rank $r$ ($n_{\\rm grid}=60,80,100$; tol=$10^{-2..{-4}}$)")
    ax.set_ylabel(r"$\ln Z(r) - \ln Z(r_{\max})$")
    ax.set_title("(c) GP KL truncation convergence\n(DESI DR2+CMB+DESY5)")
    ax.set_ylim(-0.22, 0.12)
    ax.grid(alpha=0.25)
    ax.legend(loc="lower right", fontsize=7.2, frameon=True, framealpha=0.9)

    fig.suptitle("PC-015119: Smooth-Family Crossing Evidence, Thawing_alg Probe Split, and KL Convergence", y=1.02, fontsize=11.5)
    fig.savefig(os.path.join(FIG_DIR, "fig4_crossing_vs_thawing_and_conv.png"))
    plt.close(fig)


def fig5_prior_norm_and_eq15_pmax(b2, b5):
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 4.4))
    fig.subplots_adjust(wspace=0.26)

    # Panel A: Spread invariance across prior-matching norms (Li26_box vs Mz1 vs ML2 vs M_02_07)
    ax = axes[0]
    x = np.arange(len(SN_ORDER))
    m8 = ["CPL", "BA", "JBP", "EXP", "LOG", "LOGb", "Pade1", "SIN"]
    m7 = ["CPL", "BA", "EXP", "LOG", "LOGb", "Pade1", "SIN"]

    def _sp(grp, pr):
        return [max(b2[sn][f"{m}__{pr}"]["lnB"] for m in grp) - min(b2[sn][f"{m}__{pr}"]["lnB"] for m in grp) for sn in SN_ORDER]

    sp_li8 = _sp(m8, "Li26_box")
    sp_mz8 = _sp(m8, "Mz1_s1.0")
    sp_ml8 = _sp(m8, "ML2_s1.0")
    sp_p028 = [b5["pivot_matched_M0207"][sn]["spread_all8"] for sn in SN_ORDER]
    sp_mz7 = _sp(m7, "Mz1_s1.0")
    sp_p027 = [b5["pivot_matched_M0207"][sn]["spread_7nonJBP"] for sn in SN_ORDER]
    kl_mz8 = [max(b2[sn][f"{m}__Mz1_s1.0"]["occam_kl"] for m in m8) - min(b2[sn][f"{m}__Mz1_s1.0"]["occam_kl"] for m in m8) for sn in SN_ORDER]

    ax.plot(x, sp_li8, "k--s", lw=1.4, ms=5.5, label="Li26 box (all 8 affine)")
    ax.plot(x, sp_mz8, "-o", color="#1f77b4", lw=1.6, ms=5.5, label=r"Mz1($\sigma=1$) (all 8 = all 9)")
    ax.plot(x, sp_ml8, "-^", color="#ff7f0e", lw=1.3, ms=5.0, label=r"ML2($\sigma=1$) (all 8 = all 9)")
    ax.plot(x, sp_p028, "-D", color="#9467bd", lw=1.3, ms=4.8, label=r"M$_{0.2,0.7}$ pivot (all 8)")
    ax.plot(x, sp_mz7, ":o", color="#2ca02c", lw=1.6, ms=5.0, label=r"Mz1($\sigma=1$) (7 non-JBP)")
    ax.plot(x, sp_p027, ":D", color="#17becf", lw=1.3, ms=4.6, label=r"M$_{0.2,0.7}$ (7 non-JBP)")
    ax.plot(x, kl_mz8, "-v", color="#d62728", lw=1.3, ms=5.0, label="Mz1 Occam KL spread (all 8)")

    ax.set_xticks(x)
    ax.set_xticklabels([SN_LABEL[s] for s in SN_ORDER], fontsize=8)
    ax.set_ylabel(r"Spread across 2-param forms (nats)")
    ax.set_title("(a) Spread invariance across 3 matched-prior norms\n(Mz1 Occam KL $\\leq 0.09$ on SN; JBP drives ~1 nat gap)")
    ax.set_ylim(-0.05, 3.15)
    ax.grid(axis="y", alpha=0.25)
    ax.legend(loc="upper center", fontsize=6.7, ncol=2, frameon=True, framealpha=0.95)

    # Panel B: Exact DESI DR2 Eq. (15) p_max transition sweep vs CPL(Mz1, s=1)
    ax = axes[1]
    p_vals = [1, 3, 5, 10, 15, 20, 30, 50, 100]
    for sn in SN_ORDER:
        ys = [b5["eq15_pmax_sweep"][sn][str(p)] for p in p_vals]
        cpl_y = b2[sn]["CPL__Mz1_s1.0"]["lnB"]
        col = SN_COLORS[sn]
        lbl = SN_LABEL[sn].replace("\n", " ")
        ax.plot(p_vals, ys, "-o", color=col, lw=1.6, ms=4.5, label=lbl)
        ax.axhline(cpl_y, color=col, ls="--", lw=1.0, alpha=0.65)
    ax.axvline(5.0, color="#666666", ls=":", lw=1.0, label="smooth $p_{\\max}=5$")
    ax.axvline(30.0, color="k", ls="-.", lw=1.0, label="DESI Table 1 $p_{\\max}=30$")
    ax.axhline(0.0, color="k", lw=0.7, alpha=0.4)
    ax.set_xscale("log")
    ax.set_xticks([1, 3, 5, 10, 20, 30, 50, 100])
    ax.set_xticklabels(["1", "3", "5", "10", "20", "30", "50", "100"])
    ax.set_xlabel("Upper prior cutoff $p_{\\max}$ in DESI DR2 Eq. (15) ($b=0.5$)")
    ax.set_ylabel(r"$\ln B_{M/\Lambda\mathrm{CDM}}$ (solid: Eq. 15; dashed: CPL $\sigma=1$)")
    ax.set_title("(b) Eq. (15) smooth ($p_{\\max}\\leq 5$) loses to CPL on 4/5 sets;\nsharp $p>5$ (95–99.8% posterior) overtakes CPL")
    ax.set_ylim(-3.6, 7.1)
    ax.grid(alpha=0.25)
    ax.legend(loc="upper left", fontsize=6.8, ncol=2, frameon=True, framealpha=0.95)

    fig.suptitle("PC-015119: Prior-Norm Invariance of Two-Parameter Spreads & Sharp-Thawing Transition in Eq. (15)", y=1.02, fontsize=11.2)
    fig.savefig(os.path.join(FIG_DIR, "fig5_prior_norm_and_eq15_pmax.png"))
    plt.close(fig)


def main():
    b1 = json.load(open(os.path.join(RES_DIR, "block1_validation.json")))
    b2 = json.load(open(os.path.join(RES_DIR, "block2_parametric.json")))
    b3 = json.load(open(os.path.join(RES_DIR, "block3_noncrossing.json")))
    b4 = json.load(open(os.path.join(RES_DIR, "block4_flexible.json")))
    b5 = json.load(open(os.path.join(RES_DIR, "block5_robustness.json")))

    fig1_prior_vs_form(b2)
    fig2_wz_and_zc(b2, b4)
    fig3_flexible_and_gp(b4)
    fig4_crossing_and_conv(b1, b2, b3, b5)
    fig5_prior_norm_and_eq15_pmax(b2, b5)
    print("Generated all 5 figures in", FIG_DIR)


if __name__ == "__main__":
    main()
