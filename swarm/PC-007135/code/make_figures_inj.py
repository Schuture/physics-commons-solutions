"""Generate publication-quality figures for PC-007135 directly from submission/data/.

Usage:
    python3 code/make_figures_inj.py [--data-dir data] [--out-dir .]

All figures are reproduced purely from the compact CSV/JSON tables in data/,
with no dependency on raw multi-GB tracer files.
"""
import argparse
import json
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({
    "font.size": 9.3, "axes.titlesize": 10.2, "axes.labelsize": 9.3,
    "legend.fontsize": 7.7, "figure.dpi": 160, "savefig.bbox": "tight",
})

SWEEP = [("ff_bg00", 0.0), ("ff_bg02", 0.2), ("ff_bg05", 0.5), ("ff_bg10", 1.0), ("ff_bg20", 2.0)]
COLS_BG = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd"]


def interp_at_E(tdf_run, col, E_target):
    """Linearly interpolate a threshold-scan quantity at energy E_target."""
    s = tdf_run.sort_values("thr_Te")
    return float(np.interp(E_target, s["thr_Te"].values, s[col].values))


def main():
    script_dir = os.path.dirname(os.path.abspath(__file__))
    default_root = os.path.dirname(script_dir)
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default=os.path.join(default_root, "data"))
    ap.add_argument("--out-dir", default=default_root)
    args = ap.parse_args()

    ddir = args.data_dir
    odir = args.out_dir

    mdf = pd.read_csv(os.path.join(ddir, "master_summary.csv"))
    tdf = pd.read_csv(os.path.join(ddir, "threshold_scan.csv"))
    sp_fits = json.load(open(os.path.join(ddir, "spectral_fits.json")))
    fits = json.load(open(os.path.join(ddir, "fits_summary.json")))

    t_mat = tdf[tdf["window"] == "mat"].copy()
    bgs = np.array([b for _, b in SWEEP])

    # Helper to pull mature array across 5 bgs at a fixed threshold
    def mat_arr(thr, col):
        vals = []
        for tag, _ in SWEEP:
            sub = t_mat[(t_mat["run"] == tag) & (t_mat["thr_Te"] == thr)]
            vals.append(float(sub[col].iloc[0]))
        return np.array(vals)

    # ---- Figure 1: Work fractions vs guide field across plausible [10, 20] Te0 range ----
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.7))
    bg_sm = np.linspace(0, 2.25, 200)

    fni_10, fni_14, fni_16, fni_20 = [mat_arr(th, "f_ni") for th in (10, 14, 16, 20)]
    fid_10, fid_14, fid_16, fid_20 = [mat_arr(th, "f_id") for th in (10, 14, 16, 20)]
    fni_14_se = mat_arr(14, "f_ni_se")
    fid_14_se = mat_arr(14, "f_id_se")
    fnie_14, fnie_14_se = mat_arr(14, "f_nie"), mat_arr(14, "f_nie_se")
    fhall_14, fhall_14_se = mat_arr(14, "f_hall"), mat_arr(14, "f_hall_se")

    ax1.fill_between(bgs, np.minimum(fni_10, fni_20), np.maximum(fni_10, fni_20),
                     color="#d62728", alpha=0.18, label=r"$W_{\rm ni}/W_{\rm tot}$ range ($10\text{–}20\,T_{e0}$)")
    ax1.fill_between(bgs, np.minimum(fid_10, fid_20), np.maximum(fid_10, fid_20),
                     color="#1f77b4", alpha=0.18, label=r"$W_{\rm id}/W_{\rm tot}$ range ($10\text{–}20\,T_{e0}$)")
    ax1.errorbar(bgs, fni_14, yerr=fni_14_se, fmt="o-", lw=2.0, ms=5.5, color="#d62728",
                 label=r"$W_{\rm ni}/W_{\rm tot}$ at $14\,T_{e0}$ (near $E_b$)")
    ax1.errorbar(bgs, fid_14, yerr=fid_14_se, fmt="s-", lw=2.0, ms=5.5, color="#1f77b4",
                 label=r"$W_{\rm id}/W_{\rm tot}$ at $14\,T_{e0}$ (near $E_b$)")
    ax1.plot(bgs, fni_10, "o:", lw=1.1, ms=3.8, mfc="white", color="#d62728", alpha=0.85, label=r"$W_{\rm ni}$ at $10\,T_{e0}$ (lower) / $20\,T_{e0}$ (upper)")
    ax1.plot(bgs, fni_20, "^--", lw=1.1, ms=4.0, mfc="white", color="#d62728", alpha=0.85)
    ax1.plot(bgs, fid_10, "s:", lw=1.1, ms=3.8, mfc="white", color="#1f77b4", alpha=0.75)
    ax1.plot(bgs, fid_20, "v--", lw=1.1, ms=4.0, mfc="white", color="#1f77b4", alpha=0.75)

    A14 = fits["mat_by_thr"]["14"]["fid_1param_A"]
    ax1.plot(bg_sm, A14 / (1.0 + bg_sm ** 2), "-.", color="#1f77b4", alpha=0.75, lw=1.4,
             label=rf"Dahlin+16 ($14\,T_{{e0}}$): ${A14:.3f}/(1+b_g^2)$")
    ax1.errorbar(bgs, fnie_14, yerr=fnie_14_se, fmt="^-", lw=1.4, ms=4.5, color="#2ca02c", alpha=0.85,
                 label=r"$W_{\rm ni,e}/W_{\rm tot}$ ($14\,T_{e0}$, raw)")
    ax1.errorbar(bgs, fhall_14, yerr=fhall_14_se, fmt="v-", lw=1.4, ms=4.5, color="#9467bd", alpha=0.85,
                 label=r"$W_{\rm Hall}/W_{\rm tot}$ ($14\,T_{e0}$, raw)")

    ax1.axhline(0.5, color="gray", lw=0.8, ls="--")
    ax1.axhline(0.0, color="k", lw=0.6, ls=":")
    ax1.axhline(1.0, color="k", lw=0.6, ls=":")
    ax1.set_xlabel(r"Guide field $b_g = B_g / B_0$")
    ax1.set_ylabel(r"Mean work fraction (mature $t\Omega_{ci} \geq 25$)")
    ax1.set_title(r"Ohm's-law partition across $b_g$ and $\varepsilon_{\rm thr}\in[10,20]\,T_{e0}$")
    ax1.set_xlim(-0.08, 2.20)
    ax1.set_ylim(-0.92, 1.65)
    ax1.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2, frameon=True, fontsize=7.0)
    ax1.grid(alpha=0.25)

    fpar_10, fpar_14, fpar_20 = [mat_arr(th, "f_par") for th in (10, 14, 20)]
    fperp_10, fperp_14, fperp_20 = [mat_arr(th, "f_perp") for th in (10, 14, 20)]
    p90_10, p90_14, p90_20 = [mat_arr(th, "p_ni_ge_09") for th in (10, 14, 20)]
    fE14 = np.array([sp_fits[tag]["nonthermal_fracs"]["fE_ge_14"] for tag, _ in SWEEP])
    fE10 = np.array([sp_fits[tag]["nonthermal_fracs"]["fE_ge_10"] for tag, _ in SWEEP])

    ax2.fill_between(bgs, np.minimum(fpar_10, fpar_20), np.maximum(fpar_10, fpar_20), color="#ff7f0e", alpha=0.18)
    ax2.plot(bgs, fpar_14, "o-", lw=2.0, color="#ff7f0e", label=r"$W_\parallel / W_{\rm tot}$ ($14\,T_{e0}$; band $10\text{–}20\,T_{e0}$)")
    ax2.fill_between(bgs, np.minimum(fperp_10, fperp_20), np.maximum(fperp_10, fperp_20), color="#17becf", alpha=0.18)
    ax2.plot(bgs, fperp_14, "s-", lw=2.0, color="#17becf", label=r"$W_\perp / W_{\rm tot}$ ($14\,T_{e0}$; band $10\text{–}20\,T_{e0}$)")
    ax2.fill_between(bgs, np.minimum(p90_10, p90_20), np.maximum(p90_10, p90_20), color="#d62728", alpha=0.16)
    ax2.plot(bgs, p90_14, "D--", lw=1.8, color="#d62728", label=r"$P(W_{\rm ni}/W_{\rm tot}\geq 0.9)$ ($14\,T_{e0}$; band $10\text{–}20$)")
    ax2.plot(bgs, fE14, "^:", lw=1.8, color="#333333", label=r"Electron energy frac. $\varepsilon \geq 14\,T_{e0}$")
    ax2.plot(bgs, fE10, "v:", lw=1.3, color="#888888", label=r"Electron energy frac. $\varepsilon \geq 10\,T_{e0}$")
    ax2.axhline(0.5, color="gray", lw=0.8, ls="--")
    ax2.set_xlabel(r"Guide field $b_g = B_g / B_0$")
    ax2.set_ylabel("Fraction")
    ax2.set_title(r"$E_\parallel$/$E_\perp$ partition, solo-$E_{\rm ni}$ fraction & tail efficiency")
    ax2.set_xlim(-0.08, 2.20)
    ax2.set_ylim(-0.02, 1.02)
    ax2.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2, frameon=True, fontsize=7.0)
    ax2.grid(alpha=0.25)

    fig.subplots_adjust(bottom=0.29, wspace=0.23)
    fig.suptitle(r"PC-007135: Non-ideal vs. ideal electron injection across guide field ($\beta_e=0.04, m_i/m_e=25, L_x=25.6\,d_i$)",
                 y=0.99, fontweight="bold")
    fig.savefig(os.path.join(odir, "fig1_work_vs_bg.png"))
    plt.close(fig)

    # ---- Figure 2 (2x2): Spectra with BPL fits, local slopes, full 5-bg threshold scan, & Hall saturation ----
    fig, ((ax1, ax2), (ax3, ax4)) = plt.subplots(2, 2, figsize=(11.8, 8.2))

    # Panel (a): Final electron spectra + fitted BPL breaks
    f0_norm = None
    for (tag, b), col in zip(SWEEP, COLS_BG):
        sp = pd.read_csv(os.path.join(ddir, f"{tag}_spectra.csv"))
        eb = np.array([float(c) for c in sp.columns[1:]])
        dl = np.log(eb[1] / eb[0])
        if f0_norm is None:
            f0 = sp.iloc[0, 1:].values.astype(float) / (eb * dl)
            f0_norm = f0.max()
            ax1.loglog(eb, f0 / f0_norm, "k--", lw=1.3, label=r"Initial Maxwellian ($t=0$)")
        ff = sp.iloc[-1, 1:].values.astype(float) / (eb * dl)
        m = ff > 0
        sinfo = sp_fits[tag]["bpl_4_45"]["ols"]
        eb_fit = sinfo["Eb"]
        # Annotate clear breaks (bg=0, 0.2, 1.0) in legend
        if b in (0.0, 0.2, 1.0):
            lab = rf"$b_g={b:.1f}$ ($E_b={eb_fit:.1f}\,T_{{e0}}$, $p_2={sinfo['p2']:.2f}$)"
        else:
            lab = rf"$b_g={b:.1f}$ (gradual rollover)"
        ax1.loglog(eb[m], ff[m] / f0_norm, "-", lw=1.8, color=col, label=lab)
        if b in (0.0, 0.2, 1.0):
            # Mark break point on curve
            y_eb = np.exp(sinfo["lnA"]) / f0_norm
            ax1.plot(eb_fit, y_eb, "*", ms=8.5, color=col, mec="k", mew=0.6, zorder=6)

    ax1.axvspan(10.0, 20.0, color="gray", alpha=0.12, label=r"Plausible onset band $[10,20]\,T_{e0}$")
    eb_ref = np.linspace(14, 44, 30)
    ax1.loglog(eb_ref, 0.22 * (eb_ref / 14.0) ** (-3.0), "k:", lw=1.4, label=r"$\propto \varepsilon^{-3}$ guide")
    ax1.set_xlim(0.5, 160); ax1.set_ylim(1e-6, 2.0)
    ax1.set_xlabel(r"Electron kinetic energy $\varepsilon / T_{e0}$")
    ax1.set_ylabel(r"Normalized $dN/d\varepsilon$")
    ax1.set_title(r"(a) Final spectra ($t\Omega_{ci}=35$) & fitted BPL breaks ($\star$)")
    ax1.legend(loc="lower left", fontsize=6.9, frameon=True, framealpha=0.92)
    ax1.grid(alpha=0.25, which="both")

    # Panel (b): Local 5-bin spectral slope p_loc(E)
    for (tag, b), col in zip(SWEEP, COLS_BG):
        prof = sp_fits[tag]["local_slope_profile"]
        Es = np.array(prof["E_Te"])
        ps = np.array(prof["p_loc"])
        m = (Es >= 2.5) & (Es <= 48.0)
        ax2.semilogx(Es[m], ps[m], "-", lw=1.8, color=col, label=rf"$b_g={b:.1f}$")
        if b in (0.0, 0.2, 1.0):
            eb_fit = sp_fits[tag]["bpl_4_45"]["ols"]["Eb"]
            p_at = np.interp(eb_fit, Es[m], ps[m])
            ax2.plot(eb_fit, p_at, "*", ms=8.5, color=col, mec="k", mew=0.6, zorder=6)
    ax2.axvspan(10.0, 20.0, color="gray", alpha=0.12)
    ax2.axhline(1.6, color="#777777", ls=":", lw=1.0)
    ax2.axhline(3.0, color="#333333", ls="--", lw=1.0)
    ax2.text(3.6, 1.24, r"heated shoulder ($p\approx 1.5\text{–}1.7$)", fontsize=7.2, color="#444444")
    ax2.text(2.7, 3.08, r"steep tail ($p\approx 3$)", fontsize=7.2, color="#333333")
    ax2.set_xlim(2.5, 50); ax2.set_ylim(1.0, 4.3)
    ax2.set_xlabel(r"Electron kinetic energy $\varepsilon / T_{e0}$")
    ax2.set_ylabel(r"Local 5-bin slope $p_{\rm loc} = -d\ln(dN/d\varepsilon)/d\ln\varepsilon$")
    ax2.set_title(r"(b) Local spectral index: shoulder $\to$ steep tail transition")
    ax2.legend(loc="upper left", fontsize=7.3, frameon=True, ncol=2)
    ax2.grid(alpha=0.25, which="both")

    # Panel (c): Full 5-bg threshold scan of mature W_ni / W_tot
    for (tag, b), col in zip(SWEEP, COLS_BG):
        sub = t_mat[(t_mat["run"] == tag) & (t_mat["thr_Te"] <= 25.0)].sort_values("thr_Te")
        ax3.errorbar(sub["thr_Te"], sub["f_ni"], yerr=sub["f_ni_se"], fmt="o-", lw=1.8, ms=4.2,
                     color=col, label=rf"$b_g={b:.1f}$")
        if b in (0.0, 0.2, 1.0):
            eb_fit = sp_fits[tag]["bpl_4_45"]["ols"]["Eb"]
            fni_eb = interp_at_E(sub, "f_ni", eb_fit)
            ax3.plot(eb_fit, fni_eb, "*", ms=9.5, color=col, mec="k", mew=0.7, zorder=7)
    ax3.axvspan(10.0, 20.0, color="gray", alpha=0.12)
    ax3.axhline(0.5, color="k", ls="--", lw=1.0, alpha=0.8)
    ax3.text(20.6, 0.515, r"$W_{\rm ni}=W_{\rm id}$", fontsize=7.5, color="#222222")
    ax3.set_xlim(2.5, 26.0); ax3.set_ylim(0.0, 1.0)
    ax3.set_xlabel(r"Injection threshold $\varepsilon_{\rm thr} / T_{e0}$")
    ax3.set_ylabel(r"Mature $W_{\rm ni} / W_{\rm tot}$ ($t\Omega_{ci} \geq 25$)")
    ax3.set_title(r"(c) Non-ideal share vs. threshold for all five guide fields ($\star$ at $E_b$)")
    ax3.legend(loc="lower right", fontsize=7.3, frameon=True, ncol=2)
    ax3.grid(alpha=0.25)

    # Panel (d): Physical mechanism — W_par flat while W_ni,perp -> 0 (Hall work saturates!)
    for tag, lab, ls in [("ff_bg02", r"$b_g=0.2$", "-"), ("ff_bg05", r"$b_g=0.5$", "--")]:
        sub = t_mat[(t_mat["run"] == tag) & (t_mat["thr_Te"] <= 25.0)].sort_values("thr_Te")
        ax4.plot(sub["thr_Te"], sub["f_ni"], ls + "o", lw=1.8, ms=4.0, color="#d62728",
                 label=rf"$W_{{\rm ni}}/W_{{\rm tot}}$ ({lab})")
        ax4.plot(sub["thr_Te"], sub["f_par"], ls + "^", lw=1.6, ms=4.0, color="#ff7f0e",
                 label=rf"$W_\parallel/W_{{\rm tot}}$ ({lab})")
        ax4.plot(sub["thr_Te"], sub["f_niperp"], ls + "v", lw=1.6, ms=4.0, color="#9467bd",
                 label=rf"$W_{{\rm ni,\perp}}/W_{{\rm tot}}$ ({lab})")
    ax4.axvspan(10.0, 20.0, color="gray", alpha=0.12)
    ax4.axhline(0.5, color="gray", ls="--", lw=0.8)
    ax4.axhline(0.0, color="k", ls=":", lw=0.7)
    ax4.set_xlim(2.5, 26.0); ax4.set_ylim(-0.78, 0.92)
    ax4.set_xlabel(r"Injection threshold $\varepsilon_{\rm thr} / T_{e0}$")
    ax4.set_ylabel(r"Mature work fraction ($t\Omega_{ci} \geq 25$)")
    ax4.set_title(r"(d) Mechanism: $W_\parallel/W_{\rm tot}$ flat while $W_{\rm ni,\perp}/W_{\rm tot} \to 0$")
    ax4.legend(loc="lower right", fontsize=6.7, frameon=True, ncol=2)
    ax4.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(odir, "fig2_spectra_and_thresh.png"))
    plt.close(fig)

    # ---- Figure 3: Time reversal (14 vs 10 Te), histograms at 14 Te, and 2D exhaust structure ----
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(14.6, 4.2))
    tb = pd.read_csv(os.path.join(ddir, "time_bins_bg02.csv"))
    tb14 = tb[tb["thr_Te"] == 14.0]
    tb10 = tb[tb["thr_Te"] == 10.0]
    ax1.plot(tb14["t_mid"], tb14["f_ni"], "o-", color="#d62728", lw=2.0, label=r"$W_{\rm ni}$ ($14\,T_{e0}$)")
    ax1.plot(tb14["t_mid"], tb14["f_id"], "s-", color="#1f77b4", lw=2.0, label=r"$W_{\rm id}$ ($14\,T_{e0}$)")
    ax1.plot(tb10["t_mid"], tb10["f_ni"], "o:", color="#d62728", lw=1.2, alpha=0.65, mfc="white", label=r"$W_{\rm ni}$ ($10\,T_{e0}$)")
    ax1.plot(tb10["t_mid"], tb10["f_id"], "s:", color="#1f77b4", lw=1.2, alpha=0.65, mfc="white", label=r"$W_{\rm id}$ ($10\,T_{e0}$)")
    ax1.plot(tb14["t_mid"], tb14["f_par"], "d--", color="#ff7f0e", lw=1.5, label=r"$W_\parallel$ ($14\,T_{e0}$)")
    ax1.plot(tb14["t_mid"], tb14["f_perp"], "P--", color="#17becf", lw=1.5, label=r"$W_\perp$ ($14\,T_{e0}$)")
    ax1.plot(tb14["t_mid"], tb14["f_hall"], "v-", color="#9467bd", lw=1.4, label=r"$W_{\rm Hall}$ ($14\,T_{e0}$)")
    ax1.axhline(0.5, color="gray", lw=0.7, ls="--")
    ax1.axhline(0.0, color="k", lw=0.6, ls=":")
    ax1.set_xlabel(r"Crossing time $t\Omega_{ci}$")
    ax1.set_ylabel("Mean work fraction")
    ax1.set_title(r"$b_g=0.2$: onset$\to$mature reversal ($14\,T_{e0}$ & $10\,T_{e0}$)")
    ax1.legend(loc="lower left", fontsize=6.7, ncol=2, frameon=True)
    ax1.grid(alpha=0.25)

    hdf = pd.read_csv(os.path.join(ddir, "hist_fni_mature.csv"))
    h14 = hdf[hdf["thr_Te"] == 14.0]
    for (tag, b), col in zip(SWEEP, COLS_BG):
        sub = h14[h14["run"] == tag]
        ax2.plot(sub["f_ni_bin"], sub["density"], lw=1.8, color=col, label=rf"$b_g={b:.1f}$")
    ax2.axvline(0.9, color="k", ls=":", lw=1.0)
    ax2.axvline(0.5, color="gray", ls="--", lw=0.8)
    ax2.set_xlabel(r"Per-electron $W_{\rm ni} / W_{\rm tot}$")
    ax2.set_ylabel("Probability density")
    ax2.set_title(r"Distribution at $14\,T_{e0}$ (near $E_b$, $t\Omega_{ci}\geq 25$)")
    ax2.legend(loc="upper left", fontsize=7.5, frameon=True)
    ax2.grid(alpha=0.25)

    fd = pd.read_csv(os.path.join(ddir, "ff_bg02_fields_end.csv"))
    xs = np.sort(fd["x_di"].unique())
    zs = np.sort(fd["z_di"].unique())
    piv_id = fd.pivot(index="z_di", columns="x_di", values="Eid_y").values
    piv_bx = fd.pivot(index="z_di", columns="x_di", values="Bx").values
    psi = np.cumsum(piv_bx, axis=0) * (zs[1] - zs[0])
    im = ax3.pcolormesh(xs, zs, piv_id, cmap="RdBu_r", vmin=-0.35, vmax=0.35, shading="auto")
    ax3.contour(xs, zs, psi, levels=12, colors="k", linewidths=0.5, alpha=0.65)
    plt.colorbar(im, ax=ax3, label=r"$E_{{\rm id},y} / (B_0 v_{A0})$", fraction=0.046, pad=0.03)
    ax3.set_xlabel(r"$x / d_i$"); ax3.set_ylabel(r"$z / d_i$")
    ax3.set_title(r"$b_g=0.2$: $E_{{\rm id},y}=(-\mathbf{u}\times\mathbf{B})_y$ at $t\Omega_{ci}=35$")
    fig.tight_layout()
    fig.savefig(os.path.join(odir, "fig3_time_and_hist.png"))
    plt.close(fig)

    # ---- Figure 4: Convergence & sensitivity checks (10 Te vs break E_b) & reconnected flux ----
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.3))
    # Build bars comparing key b_g=0.2 sensitivity cases at both 10 Te (or 5 Te) and spectral break E_b
    bar_specs = [
        ("base\n$10\\,T_{e0}$", "ff_bg02", 10.0),
        ("base\n$E_b\\approx 14\\,T_{e0}$", "ff_bg02", 14.0),
        ("ms=0\n$10\\,T_{e0}$", "conv_bg02_ms0", 10.0),
        ("ms=0\n$E_b\\approx 14\\,T_{e0}$", "conv_bg02_ms0", 14.0),
        ("1.5× box\n$10\\,T_{e0}$", "conv_bg02_Lx38", 10.0),
        ("$\\beta_e=0.08$\n$5\\,T_{e0}$", "conv_bg02_beta08", 5.0),
        ("$\\beta_e=0.08$\n$E_b\\approx 10\\,T_{e0}$", "conv_bg02_beta08", 10.0),
        ("early gate\n$\\psi=0.45$", "gate_bg02", 10.0),
    ]
    labels, vals_ni, vals_id, vals_par = [], [], [], []
    for lab, tag, thr in bar_specs:
        sub_t = t_mat[(t_mat["run"] == tag) & (t_mat["thr_Te"] == thr)]
        if len(sub_t) > 0:
            r0 = sub_t.iloc[0]
            vals_ni.append(r0["f_ni"]); vals_id.append(r0["f_id"]); vals_par.append(r0["f_par"])
        else:
            r0 = mdf[mdf["run"] == tag].iloc[0]
            vals_ni.append(r0["mat_f_ni"]); vals_id.append(r0["mat_f_id"]); vals_par.append(r0["mat_f_par"])
        labels.append(lab)

    x = np.arange(len(labels)); w = 0.25
    ax1.bar(x - w, vals_ni, width=w, color="#d62728", label=r"$W_{\rm ni}/W_{\rm tot}$")
    ax1.bar(x,     vals_id, width=w, color="#1f77b4", label=r"$W_{\rm id}/W_{\rm tot}$")
    ax1.bar(x + w, vals_par, width=w, color="#ff7f0e", label=r"$W_\parallel/W_{\rm tot}$")
    ax1.axhline(0.5, color="gray", ls="--", lw=0.8)
    ax1.set_xticks(x); ax1.set_xticklabels(labels, fontsize=7.4)
    ax1.set_ylabel(r"Mature work fraction ($t\Omega_{ci} \geq 25$)")
    ax1.set_title(r"Convergence & sensitivity checks at $b_g=0.2$")
    ax1.set_ylim(0, 1.12); ax1.legend(loc="upper left", fontsize=7.3, ncol=3)
    ax1.grid(axis="y", alpha=0.25)

    for (tag, b), col in zip(SWEEP, COLS_BG):
        ts = pd.read_csv(os.path.join(ddir, f"{tag}_ts.csv"))
        ax2.plot(ts["t_ci"], ts["psi_rec"], "-", lw=1.8, color=col,
                 label=rf"$b_g={b:.1f}$ ($\max|\Delta E|/E_0={ts['rel_dE'].abs().max()*100:.2f}\%$)")
    ts_lx = pd.read_csv(os.path.join(ddir, "conv_bg02_Lx38_ts.csv"))
    ax2.plot(ts_lx["t_ci"], ts_lx["psi_rec"], "k--", lw=1.4,
             label=rf"$b_g=0.2, L_x=38.4$ ($\Delta E={ts_lx['rel_dE'].abs().max()*100:.2f}\%$)")
    ax2.set_xlabel(r"$t\Omega_{ci}$"); ax2.set_ylabel(r"Reconnected flux $\psi / (B_0 d_i)$")
    ax2.set_title("Reconnected flux & total energy conservation")
    ax2.legend(loc="upper left", fontsize=7.2, frameon=True)
    ax2.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(odir, "fig4_convergence_and_gate.png"))
    plt.close(fig)
    print("Generated fig1..fig4 cleanly in", odir)


if __name__ == "__main__":
    main()
