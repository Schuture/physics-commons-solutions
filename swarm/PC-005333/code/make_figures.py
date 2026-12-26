"""Generate 4 publication-quality figures for PC-005333 from the JSON data files."""
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data")
FIG_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "figures")
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({
    "font.size": 10,
    "axes.labelsize": 11,
    "axes.titlesize": 11,
    "legend.fontsize": 8.5,
    "figure.dpi": 160,
    "savefig.bbox": "tight",
})


def main():
    mf = json.load(open(os.path.join(DATA_DIR, "matched_families_results.json")))
    nr = json.load(open(os.path.join(DATA_DIR, "nr_literature_benchmarks.json")))
    br = json.load(open(os.path.join(DATA_DIR, "bayesian_roc_results.json")))
    sup_path = os.path.join(DATA_DIR, "supplement_checks.json")
    sup = json.load(open(sup_path)) if os.path.exists(sup_path) else None

    # --- Figure 1: EOS microstructure (cs2, trace anomaly Delta) & M-R / Lambda(M) ---
    fig, axes = plt.subplots(1, 3, figsize=(14.2, 4.1))
    fig.subplots_adjust(wspace=0.30)
    profs = mf["eos_profiles"]
    colors = {"Togashi": "black", "QHC19B": "#1f77b4", "QHC19D": "#d62728", "QHC21AT": "#2ca02c", "QHC21DT": "#9467bd"}
    labels = {"Togashi": "Togashi (baseline)", "QHC19B": "QHC19-soft (B)", "QHC19D": "QHC19-stiff (D)",
              "QHC21AT": "QHC21T-soft (AT)", "QHC21DT": "QHC21T-stiff (DT)"}
    for k, col in colors.items():
        p = profs[k]
        ls = "--" if k == "Togashi" else "-"
        axes[0].plot(p["n_n0"], p["cs2"], ls=ls, color=col, lw=1.8, label=labels[k])
        axes[1].plot(p["n_n0"], p["Delta"], ls=ls, color=col, lw=1.8, label=labels[k])
    axes[0].axhline(1.0 / 3.0, color="gray", ls=":", lw=1.0, label=r"$c_s^2 = 1/3$")
    axes[0].axhline(1.0, color="crimson", ls=":", lw=0.9)
    axes[0].set_xlim(1.0, 6.0); axes[0].set_ylim(0, 1.15)
    axes[0].set_xlabel(r"$n_B / n_0$"); axes[0].set_ylabel(r"$c_s^2 / c^2$")
    axes[0].set_title("(a) Sound speed squared")
    axes[0].legend(loc="upper left", frameon=False, fontsize=7.5)

    axes[1].axhline(0.0, color="gray", ls=":", lw=1.0)
    axes[1].set_xlim(1.0, 6.0); axes[1].set_ylim(-0.22, 0.36)
    axes[1].set_xlabel(r"$n_B / n_0$"); axes[1].set_ylabel(r"$\Delta = 1/3 - P/\varepsilon$")
    axes[1].set_title("(b) Normalized trace anomaly")

    short_labels = {"Togashi": "Togashi", "QHC19B": "QHC19-soft (B)", "QHC19D": "QHC19-stiff (D)",
                    "QHC21AT": "QHC21T-soft", "QHC21DT": "QHC21T-stiff"}
    for k, col in colors.items():
        rows = mf["curves"][k]["rows"]
        ms = [r["M"] for r in rows]
        rs = [r["R"] for r in rows]
        ls = "--" if k == "Togashi" else "-"
        axes[2].plot(rs, ms, ls=ls, color=col, lw=1.8, label=f"{short_labels[k]} ({mf['curves'][k]['M_max']:.2f})")
    axes[2].set_xlabel(r"$R$ [km]"); axes[2].set_ylabel(r"$M$ [$M_\odot$]")
    axes[2].set_title("(c) TOV mass–radius curves")
    axes[2].legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=7.0)
    axes[2].set_xlim(10.85, 12.06)
    axes[2].set_ylim(1.18, 2.15)
    for ax in axes:
        ax.grid(alpha=0.25)
    fig.savefig(os.path.join(FIG_DIR, "fig1_eos_tov.png"))
    plt.close(fig)

    # --- Figure 2: Mass scaling df2(M_tot) — QHC19-soft vs matched weak 1PTs + NR points ---
    fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.4))
    fig.subplots_adjust(wspace=0.25)
    m_grid = np.array([2.50, 2.60, 2.70, 2.75])
    # All matched weak 1PTs
    sharp = mf["matched_sharp"]
    smooth = mf["matched_smooth"]
    n_tot_1pt = len(sharp) + len(smooth)
    for h in smooth:
        y = [h["df2_lo_Hz"], 0.5 * (h["df2_lo_Hz"] + h["df2_eff_Hz"]), h["df2_eff_Hz"], h["df2_hi_Hz"]]
        axes[0].plot(m_grid, y, color="#ff7f0e", alpha=0.14, lw=0.9)
    for h in sharp:
        y = [h["df2_lo_Hz"], 0.5 * (h["df2_lo_Hz"] + h["df2_eff_Hz"]), h["df2_eff_Hz"], h["df2_hi_Hz"]]
        col = "#d62728" if h["cs2_q"] <= 0.56 else "#ff7f0e"
        alp = 0.55 if h["cs2_q"] <= 0.56 else 0.25
        axes[0].plot(m_grid, y, color=col, alpha=alp, lw=1.2)
    # Dummy legend entries
    axes[0].plot([], [], color="#ff7f0e", lw=1.6, alpha=0.7, label=rf"Matched weak 1PT (all {n_tot_1pt}, $c_s^2\geq 0.55$)")
    axes[0].plot([], [], color="#d62728", lw=1.8, label=r"Doubly-degenerate ($c_s^2=0.55$)")

    # Huang+22 exact NR QHC19-soft and QHC19-stiff
    q_nr = np.array([-57.0, 35.0, 55.0, 30.0])
    q_err = np.array([12.0, 13.0, 6.0, 8.0])
    axes[0].errorbar(m_grid, q_nr, yerr=q_err, fmt="o-", color="#1f77b4", lw=2.3, ms=6, capsize=3,
                     label="QHC19-soft NR (Huang+22 $F_2$)")
    axes[0].plot(m_grid, [-17, -3, 14, 19], "s--", color="#17becf", lw=1.6, ms=5,
                 label=r"QHC19-soft NR ($f_{2,\rm mean}$)")
    # Raw proxy QHC19B
    sl = mf["proxy_fit"]["slope_Hz_per_km"]
    qr, tr = mf["refs"]["QHC19B"], mf["refs"]["Togashi"]
    q_pr = [sl * (qr["R_lo"] - tr["R_lo"]),
            sl * 0.5 * ((qr["R_lo"] - tr["R_lo"]) + (qr["R_eff"] - tr["R_eff"])),
            sl * (qr["R_eff"] - tr["R_eff"]),
            sl * (qr["R_hi"] - tr["R_hi"])]
    axes[0].plot(m_grid, q_pr, "^:", color="navy", lw=1.7, ms=5, label="QHC19-soft cold proxy (unshifted)")
    axes[0].axhline(0.0, color="k", ls=":", lw=1.0)
    axes[0].set_xlabel(r"$M_{\rm tot}$ [$M_\odot$]")
    axes[0].set_ylabel(r"$\Delta f_2 = f_2 - f_2^{\rm Togashi}$ [Hz]")
    axes[0].set_title(r"(a) Mass scaling & low-mass sign reversal")
    axes[0].legend(loc="lower right", frameon=True, framealpha=0.9, fontsize=7.5)
    axes[0].grid(alpha=0.25)

    # Panel (b): Cold GR radial mode f0 vs M_max at matched M_eff = 1.971 M_sun
    mmax_sr = [h["M_max"] for h in sharp]
    f0_sr = [h["f0_eff_rapid_Hz"] for h in sharp]
    f0_ss = [h["f0_eff_slow_Hz"] for h in sharp]
    mmax_sm = [h["M_max"] for h in smooth]
    f0_sm = [h["f0_eff_rapid_Hz"] for h in smooth]
    axes[1].scatter(mmax_sm, f0_sm, c="#2ca02c", s=26, alpha=0.55, marker="^", label=f"Smooth Gibbs-like 1PT ({len(smooth)})")
    axes[1].scatter(mmax_sr, f0_sr, c="#d62728", s=34, alpha=0.85, marker="o", label=f"Sharp Maxwell 1PT, rapid ({len(sharp)})")
    axes[1].scatter(mmax_sr, f0_ss, c="#9467bd", s=30, alpha=0.75, marker="s", label=f"Sharp Maxwell 1PT, slow ({len(sharp)})")
    axes[1].scatter([qr["M_max"]], [qr["f0_eff_Hz"]], c="#1f77b4", s=140, marker="*", zorder=6,
                    edgecolor="k", lw=0.7, label=f"QHC19-soft ($M_{{\\max}}={qr['M_max']:.3f}$)")
    axes[1].scatter([tr["M_max"]], [tr["f0_eff_Hz"]], c="k", s=90, marker="D", zorder=6,
                    label=f"Togashi ($M_{{\\max}}={tr['M_max']:.3f}$)")
    axes[1].set_xlabel(r"$M_{\max}$ [$M_\odot$]")
    axes[1].set_ylabel(r"Cold GR radial mode $f_0(M_{\rm eff}=1.971\,M_\odot)$ [Hz]")
    axes[1].set_title(r"(b) $f_0$–$M_{\max}$ degeneracy & kinetics splitting")
    axes[1].legend(loc="upper left", frameon=True, framealpha=0.9, fontsize=7.3)
    axes[1].grid(alpha=0.25)
    fig.savefig(os.path.join(FIG_DIR, "fig2_df2_scaling_and_f0.png"))
    plt.close(fig)

    # --- Figure 3: Thermal shock-heating suppression of f0 + Detector ASD curves ---
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.1))
    if sup and sup.get("thermal_n335"):
        tn = sup["thermal_n335"]
        groups = {}
        for row in tn:
            groups.setdefault(round(row["cs2_q"], 2), []).append(row)
        x_labels = ["Cold\n(0)", "G1.6\n(20)", "G1.75\n(20)", "G2.0\n(20)", "G1.75\n(35)"]
        xs = np.arange(len(x_labels))
        cmap_cs = {0.55: "#d62728", 0.70: "#ff7f0e", 0.85: "#2ca02c", 1.00: "#9467bd"}
        for cs, rows in sorted(groups.items()):
            ys = [r["df0_1PT_minus_QHC"] for r in rows]
            axes[0].plot(xs[:len(ys)], ys, "o-", color=cmap_cs.get(cs, "gray"), lw=2.0, ms=6,
                         label=rf"Matched 1PT ($n_{{\rm on}}=3.35n_0$, $c_s^2={cs:.2f}$)")
        axes[0].axhline(0.0, color="#1f77b4", ls="--", lw=1.4, label="QHC19-soft reference")
        axes[0].set_xticks(xs); axes[0].set_xticklabels(x_labels)
        axes[0].set_ylabel(r"$f_0^{\rm 1PT} - f_0^{\rm QHC19\text{-}soft}$ [Hz]")
        axes[0].set_xlabel(r"Thermal state $\Gamma_{\rm th}$ ($e_{\rm th}$ [MeV/baryon])")
        axes[0].set_title(r"(a) Thermal suppression of radial-mode contrast")
        axes[0].set_ylim(-160, 1130)
        axes[0].legend(loc="upper center", ncol=2, frameon=True, framealpha=0.9, fontsize=6.7)
        axes[0].grid(alpha=0.25)

    # Panel (b): ROC AUC vs N_events across systematic floors & hypotheses
    n_evs = [1, 2, 5, 10, 20, 50]
    d4 = br["D4_mass_curve"]
    configs = [
        ("NR_f2_rel270_vs_all1pt", "sys20_SNR10", "#1f77b4", "-", r"NR $F_2$, $\sigma_{\rm sys}=20$ Hz"),
        ("NR_f2_rel270_vs_all1pt", "sys40_SNR10", "#2ca02c", "-", r"NR $F_2$, $\sigma_{\rm sys}=40$ Hz"),
        ("NR_f2_rel270_vs_all1pt", "sys102_SNR10", "#ff7f0e", "-", r"NR $F_2$, $\sigma_{\rm sys}=102$ Hz (HB26)"),
        ("NR_f2mean_rel270_scaled1pt", "sys20_SNR10", "#d62728", "--", r"NR $f_{2,\rm mean}$, $\sigma_{\rm sys}=20$ Hz"),
        ("NR_f2mean_rel270_scaled1pt", "sys40_SNR10", "#9467bd", "--", r"NR $f_{2,\rm mean}$, $\sigma_{\rm sys}=40$ Hz"),
        ("proxy_rel270_vs_all1pt", "sys20_SNR10", "black", ":", r"Cold proxy only, $\sigma_{\rm sys}=20$ Hz"),
    ]
    for sc, pref, col, ls, lab in configs:
        aucs = [d4[sc][f"{pref}_N{n}"]["auc"] for n in n_evs]
        axes[1].plot(n_evs, aucs, marker="o", ms=4.5, color=col, ls=ls, lw=1.9, label=lab)
    axes[1].axhline(0.5, color="gray", ls=":", lw=1.0)
    axes[1].axhline(0.95, color="gray", ls="--", lw=0.8, alpha=0.6)
    axes[1].set_xscale("log")
    axes[1].set_xticks(n_evs); axes[1].set_xticklabels([str(x) for x in n_evs])
    axes[1].set_ylim(0.47, 1.02)
    axes[1].set_xlabel(r"Number of stacked BNS events $N$ ($\rho_{\rm pm}=10$)")
    axes[1].set_ylabel(r"Bayesian ROC AUC ($\mathcal{H}_{\rm QHC}$ vs $\mathcal{H}_{\rm 1PT}$)")
    axes[1].set_title(r"(b) Multi-event stacking (matched at $M_{\rm tot}=2.70\,M_\odot$)")
    axes[1].legend(loc="lower right", frameon=True, framealpha=0.9, fontsize=7.2)
    axes[1].grid(alpha=0.25)
    fig.savefig(os.path.join(FIG_DIR, "fig3_thermal_and_stacking_roc.png"))
    plt.close(fig)

    # --- Figure 4: Detector post-merger ASD curves + single-event D2 AUC summary ---
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.1))
    psd_dir = os.path.join(DATA_DIR, "psd")
    det_files = [
        ("A+", "AplusDesign.txt", "asd", "black"),
        ("NEMO", "NEMO_psd.txt", "psd", "#9467bd"),
        ("CE-40", "CE_psd.txt", "psd", "#ff7f0e"),
        ("CE-wb", "CE_wb_psd.txt", "psd", "#2ca02c"),
        ("ET-D (3-arm)", "ET_D_asd.txt", "et_tri", "#1f77b4"),
    ]
    for lab, fn, kind, col in det_files:
        arr = np.loadtxt(os.path.join(psd_dir, fn))
        f = arr[:, 0]
        if kind == "asd":
            asd = arr[:, 1]
        elif kind == "psd":
            asd = np.sqrt(arr[:, 1])
        else:
            asd = arr[:, 1] / 1.5
        mask = (f >= 500) & (f <= 5000)
        axes[0].loglog(f[mask], asd[mask], lw=1.9, color=col, label=lab)
    axes[0].axvspan(2700, 3100, color="steelblue", alpha=0.14, label=r"$f_2$ band (QHC19-soft)")
    axes[0].set_xlabel(r"Frequency [Hz]"); axes[0].set_ylabel(r"Effective strain ASD [Hz$^{-1/2}$]")
    axes[0].set_title(r"(a) Detector high-frequency sensitivity curves")
    axes[0].set_ylim(2.0e-25, 2.5e-22)
    axes[0].legend(loc="upper center", bbox_to_anchor=(0.48, 0.99), ncol=2, frameon=True, framealpha=0.92, fontsize=6.9)
    axes[0].grid(alpha=0.25, which="both")

    # Panel (b): Single-event AUC bar comparison (D1 f2-only vs D2 f0 subsets)
    d2 = br["D2_single_f0"]
    cats = [
        ("D1: $f_2$ only", br["D1_single_f2"]["SNR20"]["auc"], br["D1_single_f2"]["SNR20"]["auc"]),
        ("D2: All 1PT\n(rapid)", d2["all_1pt_rapid"]["cold_scale1.0_sys40_SNR20"]["auc"], d2["all_1pt_rapid"]["hmns_scale0.55_sys166_SNR20"]["auc"]),
        ("D2: Low $c_s^2$\n(0.55, rapid)", d2["low_cs2_055_rapid"]["cold_scale1.0_sys40_SNR20"]["auc"], d2["low_cs2_055_rapid"]["hmns_scale0.55_sys166_SNR20"]["auc"]),
        ("D2: High $c_s^2$\n($\\geq$0.85, rapid)", d2["high_cs2_ge085_rapid"]["cold_scale1.0_sys40_SNR20"]["auc"], d2["high_cs2_ge085_rapid"]["hmns_scale0.55_sys166_SNR20"]["auc"]),
        ("D2: High $c_s^2$\n($\\geq$0.85, slow)", d2["high_cs2_ge085_slow"]["cold_scale1.0_sys40_SNR20"]["auc"], d2["high_cs2_ge085_slow"]["hmns_scale0.55_sys166_SNR20"]["auc"]),
    ]
    x = np.arange(len(cats))
    w = 0.36
    axes[1].bar(x - w/2, [c[1] for c in cats], w, color="#1f77b4", label=r"Ideal cold ($s=1$, $\sigma_{\rm sys}=40$ Hz)")
    axes[1].bar(x + w/2, [c[2] for c in cats], w, color="#ff7f0e", label=r"Realistic HMNS ($s=0.55$, $\sigma_{\rm sys}=166$ Hz)")
    axes[1].axhline(0.5, color="k", ls=":", lw=1.0)
    axes[1].set_xticks(x); axes[1].set_xticklabels([c[0] for c in cats], fontsize=6.8)
    axes[1].set_ylim(0.4, 1.05)
    axes[1].set_ylabel(r"Single-event ROC AUC ($\rho_{\rm pm}=20$)")
    axes[1].set_title(r"(b) Single-event $f_2$ vs $f_0$-sideband discrimination")
    axes[1].legend(loc="upper left", frameon=False, fontsize=7.4)
    axes[1].grid(alpha=0.25, axis="y")
    fig.savefig(os.path.join(FIG_DIR, "fig4_detectors_and_single_event_auc.png"))
    plt.close(fig)
    print("Generated 4 figures in", FIG_DIR)


if __name__ == "__main__":
    main()
