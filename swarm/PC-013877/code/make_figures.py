"""Generate publication-quality figures for PC-013877 in figures/."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"
FIG = ROOT / "figures"
FIG.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "legend.fontsize": 8.5,
    "figure.dpi": 150,
    "axes.grid": True,
    "grid.alpha": 0.25,
})


def fig1_domoto_vs_gsi27():
    sp = np.load(RES / "identifiability_spectra.npz")
    wl_um = sp["wl_A"] / 1e4
    fig, axes = plt.subplots(3, 1, figsize=(10.5, 9.0), sharex=True)

    ax = axes[0]
    ax.axvspan(1.34, 1.45, color="gray", alpha=0.16, label="Telluric H$_2$O")
    ax.axvspan(1.79, 1.96, color="gray", alpha=0.16)
    ax.plot(wl_um, sp["f_lace_6000"], color="#7f7f7f", lw=1.1, ls="--", label="La III + Ce III only (no Th)")
    ax.plot(wl_um, sp["f_g27_6000"], color="#1f77b4", lw=1.3, label="All 27 GSI lanth. (no Th)")
    ax.plot(wl_um, sp["f_g27_th_6000"], color="#d62728", lw=1.3, label=r"27 GSI + Th III ($X_{\rm Th}=10^{-5}$)")
    ax.plot(wl_um, sp["f_g27_th3_6000"], color="#9467bd", lw=1.1, alpha=0.9, label=r"27 GSI + Th III ($3\times10^{-5}$, boost)")
    ax.set_ylabel(r"$F_\lambda / F_c$")
    ax.set_ylim(0.15, 1.25)
    ax.set_title(r"(a) $T=6000\,$K, $v_{\rm ph}=0.13c$, $t=1.5\,$d, $X_{\rm lan}\approx5.1\times10^{-4}$: La+Ce vs 27 GSI Calibrated Ions")
    ax.legend(ncol=3, loc="lower right")

    ax = axes[1]
    ax.axvspan(1.34, 1.45, color="gray", alpha=0.16)
    ax.axvspan(1.79, 1.96, color="gray", alpha=0.16)
    ax.plot(wl_um, sp["f_g27_4000"], color="#1f77b4", lw=1.3, label="All 27 GSI lanth. (no Th, Nd II/Ce II active)")
    ax.plot(wl_um, sp["f_g27_th_4000"], color="#d62728", lw=1.3, ls="--", label=r"27 GSI + Th III ($X_{\rm Th}=10^{-5}$)")
    ax.set_ylabel(r"$F_\lambda / F_c$")
    ax.set_ylim(0.15, 1.25)
    ax.set_title(r"(b) $T=4000\,$K, $v_{\rm ph}=0.11c$: Recombination Activates GSI Ce II & Nd II; Th III Collapses")
    ax.legend(loc="lower right")

    ax = axes[2]
    ax.axvspan(1.34, 1.45, color="gray", alpha=0.16)
    ax.axvspan(1.79, 1.96, color="gray", alpha=0.16)
    ax.axvspan(2.50, 2.90, color="orange", alpha=0.10, label="Ground opaque / JWST only")
    ax.axvspan(2.90, 5.00, color="orange", alpha=0.10)
    ax.plot(wl_um, sp["f_th_only_6000"], color="#d62728", lw=1.4, label=r"Isolated Th III ($T=6000\,$K, $X_{\rm Th}=10^{-5}$)")
    ax.axhline(1.0, color="k", lw=0.7, alpha=0.4)
    ax.set_ylabel(r"$F_\lambda / F_c$")
    ax.set_xlabel(r"Rest Wavelength ($\mu$m)")
    ax.set_xlim(1.0, 5.0)
    ax.set_ylim(0.60, 1.20)
    ax.set_title("(c) Isolated Th III Multi-Line Pattern (Domoto+2024 Table 2, 88 Lines)")
    ax.legend(loc="lower right")

    fig.tight_layout()
    fig.savefig(FIG / "fig1_domoto_vs_gsi27.png")
    plt.close(fig)


def fig2_confusion_and_glrt():
    with open(RES / "stage2_identifiability.json") as f:
        s2 = json.load(f)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 5.2), gridspec_kw={"width_ratios": [1.15, 1.0]})

    rows = s2["confusion_matrix"][:14]
    wns = ["1.5-2.2um", "1.0-2.45um_ground_tellmask", "1.0-5.0um_JWST", "JWST_excl_1.5-2.2um"]
    wlabels = ["1.5–2.2 µm\n(1.8 µm)", "JHK\n(no telluric)", "JWST\n1.0–5.0 µm", "JWST excl.\n1.5–2.2 µm"]
    mat = np.array([[r["best"][w]["cos"] for w in wns] for r in rows])
    ylabels = [r["ion"] for r in rows]
    im = ax1.imshow(mat, cmap="RdBu_r", vmin=-0.5, vmax=0.85, aspect="auto")
    ax1.set_xticks(range(len(wns)))
    ax1.set_xticklabels(wlabels, fontsize=8.5)
    ax1.set_yticks(range(len(ylabels)))
    ax1.set_yticklabels(ylabels, fontsize=8.5)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            ax1.text(j, i, f"{mat[i,j]:+.2f}", ha="center", va="center", fontsize=7.5,
                     color="white" if abs(mat[i, j]) > 0.55 else "black")
    fig.colorbar(im, ax=ax1, shrink=0.82, label="Max cosine similarity (floating T, v)")
    ax1.set_title("(a) Single-Ion Confusion Matrix vs Th III")

    g0 = [g for g in s2["glrt_adversarial"] if g["T_true_K"] == 6000.0 and abs(g["X_Th"] - 1e-5) < 1e-7 and abs(g["X_lan"] - 5.8e-4) < 1e-5][0]
    cats = ["1.5–2.2 µm", "JHK\n(no tell.)", "JWST\n1.0–5.0 µm", "JWST excl.\n1.5–2.2 µm"]
    s_fix = [g0["windows"][w]["sigma_solar_float"] for w in wns]
    s_free = [g0["windows"][w]["sigma_free_elems_nt"] for w in wns]
    x = np.arange(len(cats))
    bw = 0.36
    b1 = ax2.bar(x - bw / 2, s_fix, bw, color="#1f77b4", label="H$_0$: solar lanth. (multi-start float $T,v,X_{\\rm lan}$)")
    b2 = ax2.bar(x + bw / 2, s_free, bw, color="#d62728", label="H$_0$: FREE 8-elem + non-thermal (multi-start)")
    for bars in (b1, b2):
        for bar in bars:
            h = bar.get_height()
            ax2.text(bar.get_x() + bar.get_width() / 2.0, h + 1.2, f"{h:.1f}", ha="center", va="bottom", fontsize=7.5)
    ax2.axhline(5.0, color="k", ls="--", lw=1.0, label=r"$5\sigma$ threshold")
    ax2.axhline(3.0, color="gray", ls=":", lw=1.0, label=r"$3\sigma$ threshold")
    ax2.set_xticks(x)
    ax2.set_xticklabels(cats, fontsize=8.5)
    ax2.set_ylim(0, max(s_fix) * 1.15)
    ax2.set_ylabel(r"Asimov GLRT Significance $\sqrt{\Delta\chi^2}$ ($\sigma$)")
    ax2.set_title(r"(b) Multi-Start Adversarial GLRT ($T=6000\,$K, $X_{\rm Th}=10^{-5}$, S/N=50)")
    ax2.legend(fontsize=7.8)

    fig.tight_layout()
    fig.savefig(FIG / "fig2_confusion_and_glrt.png")
    plt.close(fig)


def fig3_nonthermal_and_loggf():
    with open(RES / "stage2_identifiability.json") as f:
        s2 = json.load(f)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6))

    nt = s2["non_thermal_ionization"]
    for eta, col, ls in [(0.0, "black", "-"), (0.2, "#1f77b4", "--"), (1.0, "#ff7f0e", "-."), (3.0, "#d62728", ":")]:
        sub = sorted([r for r in nt if abs(r["eta_nt"] - eta) < 1e-6], key=lambda x: x["T_K"])
        ax1.plot([r["T_K"] for r in sub], [r["max_dF_Th_1.8um"] for r in sub], marker="o", ms=4, color=col, ls=ls, label=rf"$\eta_{{\rm nt}}={eta}$")
    ax1.set_xlabel("Gas Temperature $T$ (K)")
    ax1.set_ylabel(r"Max $|\Delta F_{\rm Th}| / F_c$ (1.5–2.2 $\mu$m)")
    ax1.set_title(r"(a) Non-Thermal Over-Ionization Shift ($\rho=10^{-14}$)")
    ax1.legend()

    gs = s2["mc_loggf_summary_N1000"]
    keys = ["1.5-2.2um", "JHK_ground_tellmask", "JWST_1-5um", "JWST_excl_1.8um"]
    lbls = ["1.5–2.2 µm", "JHK\n(no tell.)", "JWST\n1.0–5.0 µm", "JWST excl.\n1.8 µm"]
    med = [gs[k]["p50"] for k in keys]
    lo16 = [gs[k]["p50"] - gs[k]["p16"] for k in keys]
    hi84 = [gs[k]["p84"] - gs[k]["p50"] for k in keys]
    lo5 = [gs[k]["p50"] - gs[k]["p5"] for k in keys]
    hi95 = [gs[k]["p95"] - gs[k]["p50"] for k in keys]
    x = np.arange(len(keys))
    ax2.errorbar(x, med, yerr=[lo5, hi95], fmt="none", ecolor="#a6cee3", elinewidth=6, capsize=0, label="5–95% (3× log gf)")
    ax2.errorbar(x, med, yerr=[lo16, hi84], fmt="o", color="#1f78b4", ecolor="#1f78b4", elinewidth=2.5, capsize=5, label="16–84% (median)")
    ax2.axhline(5.0, color="k", ls="--", lw=1.0)
    ax2.set_xticks(x)
    ax2.set_xticklabels(lbls, fontsize=8.5)
    ax2.set_ylabel(r"Fixed-Baseline $\sqrt{\Delta\chi^2}$ ($\sigma$)")
    ax2.set_title(r"(b) $3\times$ $\log gf$ Scatter ($N_{\rm MC}=1000$, S/N=50/bin)")
    ax2.legend(fontsize=8)

    fig.tight_layout()
    fig.savefig(FIG / "fig3_nonthermal_and_loggf.png")
    plt.close(fig)


def fig4_at2017gfo():
    with open(RES / "stage3_at2017gfo.json") as f:
        s3 = json.load(f)
    fc = np.load(RES / "at2017gfo_fit_curves.npz")

    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.2))

    # (a) X-Shooter +3.41 d showing both H0 and best-Th multi-start fits (illustrating misspecification)
    ax = axes[0, 0]
    ax.axvspan(1.34, 1.45, color="gray", alpha=0.22, label="Telluric masked")
    ax.axvspan(1.79, 1.96, color="gray", alpha=0.22)
    ep341 = [e for e in s3["primary_epochs"] if abs(e["t_d"] - 3.41) < 0.05][0]
    ax.errorbar(fc["xs_341d_wl"] / 1e4, fc["xs_341d_y"] * 1e17, yerr=fc["xs_341d_e_raw"] * 1e17, fmt=".", ms=3, color="#333333", alpha=0.65, label="X-Shooter +3.41 d")
    ax.plot(fc["xs_341d_wl"] / 1e4, fc["xs_341d_m0"] * 1e17, color="#1f77b4", lw=1.3, label=rf"Multi-start H$_0$ ($\chi^2_\nu={ep341['chi2_nu_H0']:.1f}$)")
    ax.plot(fc["xs_341d_wl"] / 1e4, fc["xs_341d_mbest"] * 1e17, color="#d62728", lw=1.3, ls="--", label=rf"Best $X_{{\rm Th}}={ep341['X_Th_best']:.0e}$ ($\chi^2_\nu={ep341['chi2_nu_min']:.1f}$)")
    ax.set_ylabel(r"$F_\lambda$ ($10^{-17}$ erg s$^{-1}$ cm$^{-2}$ Å$^{-1}$)")
    ax.set_title("(a) AT2017gfo VLT/X-Shooter +3.41 d (Converged Multi-Start Fits)")
    ax.legend(fontsize=7.8)

    # (b) HST +4.9 d (note coverage ends at 1.63 um!)
    ax = axes[0, 1]
    ep_hst = [e for e in s3["primary_epochs"] if abs(e["t_d"] - 4.9) < 0.05][0]
    ax.axvspan(1.63, 2.25, color="#fdae6b", alpha=0.20, label="No HST coverage (>1.63 µm)")
    ax.errorbar(fc["hst_49d_wl"] / 1e4, fc["hst_49d_y"] * 1e17, yerr=fc["hst_49d_e_raw"] * 1e17, fmt=".", ms=4, color="#2b83ba", label="HST WFC3 +4.9 d")
    ax.plot(fc["hst_49d_wl"] / 1e4, fc["hst_49d_m0"] * 1e17, color="#1f77b4", lw=1.3, label=rf"Multi-start H$_0$ ($\chi^2_\nu={ep_hst['chi2_nu_H0']:.1f}$)")
    ax.plot(fc["hst_49d_wl"] / 1e4, fc["hst_49d_mbest"] * 1e17, color="#d62728", lw=1.3, ls="--", label=rf"Best $X_{{\rm Th}}={ep_hst['X_Th_best']:.0e}$ ($\chi^2_\nu={ep_hst['chi2_nu_min']:.1f}$)")
    ax.set_xlim(0.98, 2.25)
    ax.set_title("(b) AT2017gfo HST G102/G141 +4.9 d (stops at 1.63 µm)")
    ax.legend(fontsize=7.8)

    # (c) Reduced chi^2_nu profile vs X_Th across primary epochs (raw, un-inflated)
    ax = axes[1, 0]
    for ep, col in zip(s3["primary_epochs"], ["#1f77b4", "#ff7f0e", "#2ca02c", "#9467bd", "#d62728"]):
        xt = np.array(ep["profile_X_Th"])
        c2nu = np.array(ep["profile_chi2_raw"]) / float(ep["dof"])
        m = xt > 0
        ax.plot(xt[m], c2nu[m], marker="o", ms=3.5, color=col, label=f"{ep['label']} (H$_0$:{ep['chi2_H0_raw'] / ep['dof']:.1f})")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.axhline(1.0, color="k", ls="--", lw=1.0, label=r"Well-specified fit ($\chi^2_\nu = 1$)")
    ax.set_xlabel(r"$X_{\rm Th}$ (mass fraction)")
    ax.set_ylabel(r"Reduced $\chi^2_\nu$ (empirical errors)")
    ax.set_title(r"(c) Multi-Start $\chi^2_\nu(X_{\rm Th})$ Profiles: Severe Misspecification ($\chi^2_\nu \gg 1$)")
    ax.legend(fontsize=7.3, loc="upper left")

    # (d) Sensitivity summary bar chart at +1.43 d: chi2_nu_H0 vs chi2_nu_min across bands/variants
    ax = axes[1, 1]
    sens = s3["sensitivity_1.43d"]
    keep_idx = [0, 1, 2, 3, 4, 5, 7, 8, 9, 10, 12, 14, 15, 18, 19, 20, 21]
    names = [sens[i]["label"].replace("Nominal (T_tell>=0.7, deg=2, free4, T=5500K)", "Nominal (T=5500K)").replace("Band: ", "")[:31] for i in keep_idx]
    v_h0 = [sens[i]["chi2_nu_H0"] for i in keep_idx]
    v_min = [sens[i]["chi2_nu_min"] for i in keep_idx]
    y = np.arange(len(names))
    ax.barh(y - 0.18, v_h0, height=0.35, color="#1f77b4", alpha=0.85, label=r"H$_0$ ($X_{\rm Th}=0$)")
    ax.barh(y + 0.18, v_min, height=0.35, color="#d62728", alpha=0.85, label=r"Min over $X_{\rm Th}$")
    ax.axvline(1.0, color="k", ls="--", lw=0.9)
    ax.set_xscale("log")
    ax.set_yticks(y)
    ax.set_yticklabels(names, fontsize=7.5)
    ax.invert_yaxis()
    ax.set_xlabel(r"Reduced $\chi^2_\nu$ (empirical errors)")
    ax.set_title(r"(d) +1.43 d Sensitivity Suite: Converged $\chi^2_\nu$ (H$_0$ vs Best $X_{\rm Th}$)")
    ax.legend(fontsize=7.5, loc="lower right")

    fig.tight_layout()
    fig.savefig(FIG / "fig4_at2017gfo_fit.png")
    plt.close(fig)


if __name__ == "__main__":
    fig1_domoto_vs_gsi27()
    fig2_confusion_and_glrt()
    fig3_nonthermal_and_loggf()
    fig4_at2017gfo()
    print("Saved 4 figures to", FIG)
