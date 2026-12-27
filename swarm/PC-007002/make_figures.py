"""Generate 4 publication-quality figures for PC-007002 from saved JSONs in data/."""
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(__file__)
DATA = os.path.join(HERE, "data")
FIGS = os.path.join(HERE, "figures")
os.makedirs(FIGS, exist_ok=True)

plt.rcParams.update({
    "font.size": 9.5,
    "axes.labelsize": 10.5,
    "axes.titlesize": 11,
    "legend.fontsize": 8.0,
    "figure.dpi": 180,
    "axes.grid": True,
    "grid.alpha": 0.25,
})


def fig1_vsf():
    v24 = json.load(open(os.path.join(DATA, "verza2024_fig4.json")))
    tm = json.load(open(os.path.join(DATA, "theory_main.json")))
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(7.6, 6.2), sharex=True,
                                   gridspec_kw={"height_ratios": [1.4, 1.0], "hspace": 0.08})
    # Top panel: dn/dR_E
    for key, lbl, col, mk in [("hr", "HR-DEMNUni ($L=500$)", "#c0392b", "o"),
                              ("standard", "DEMNUni ($L=2000$)", "#1f1f1f", "s")]:
        e = np.array(v24[key]["edges"], float)
        xc = 0.5 * (e[:-1] + e[1:])
        dn = np.array(v24[key]["dn_dR"], float)
        err = dn / np.sqrt(np.array(v24[key]["N"], float))
        ax1.errorbar(xc, dn, yerr=err, fmt=mk, color=col, ms=4.5, lw=1.1, capsize=2, label=lbl, zorder=5)

    # Plot M0 curve + binned theory models
    rc_m0 = np.array(v24["curve_M0_num"]["R_E"])
    dn_m0 = 10.0**np.array(v24["curve_M0_num"]["log10_dn_dRE"])
    ax1.plot(rc_m0, dn_m0, color="#2980b9", lw=1.8, ls="-", label=r"$M_0$ Spherical (Verza+24)")

    series = [
        ("T1_prof", r"$T_1$ FC profile only", "#7f8c8d", ":", "none"),
        ("T2_full5", r"$T_2$ Full-5 tidal (no $R_{\rm env}$)", "#e67e22", "--", "^"),
        ("T3_full5+ext", r"$T_3$ Full-5 + ext. $2R_{\rm L}$ BM96", "#16a085", "-", "D"),
    ]
    for name, lbl, col, ls, mk in series:
        eh = np.array(v24["hr"]["edges"], float); xh = 0.5 * (eh[:-1] + eh[1:])
        es = np.array(v24["standard"]["edges"], float); xs = 0.5 * (es[:-1] + es[1:])
        dh = np.array(tm[name]["hr"]["dn"]); ds = np.array(tm[name]["standard"]["dn"])
        # Stitch HR (<28) and Standard (>=28) smoothly
        x_all = np.concatenate([xh[:4], xs])
        d_all = np.concatenate([dh[:4], ds])
        ax1.plot(x_all, d_all, color=col, ls=ls, lw=1.8, label=lbl)

    ax1.set_yscale("log")
    ax1.set_xlim(13.5, 76.0)
    ax1.set_ylim(3e-12, 5e-6)
    ax1.set_ylabel(r"${\rm d}n / {\rm d}R_{\rm E}\;[(h^{-1}{\rm Mpc})^{-4}]$")
    ax1.set_title(r"Zero-free-parameter tidal excursion-peak VSF vs. Verza et al. (2024) Fig. 4 ($z=0,\ \delta_{\rm v}^{\rm E}=-0.409$)")
    ax1.legend(loc="upper right", frameon=True, framealpha=0.92)

    # Bottom panel: relative residuals (model / sim - 1)
    ax2.axhline(0.0, color="k", lw=1.0)
    ax2.axhspan(-0.05, 0.05, color="0.85", alpha=0.5, label=r"$\pm 5\%$ band")
    for key, col_e in [("hr", "#c0392b"), ("standard", "#1f1f1f")]:
        e = np.array(v24[key]["edges"], float); xc = 0.5 * (e[:-1] + e[1:])
        err = 1.0 / np.sqrt(np.array(v24[key]["N"], float))
        alpha_pt = 0.45 if key == "hr" else 0.90
        m0_r = np.array(v24[key]["res_num"])
        t2_r = np.array(tm["T2_full5"][key]["res"])
        t3_r = np.array(tm["T3_full5+ext"][key]["res"])
        ax2.errorbar(xc, m0_r, yerr=err, fmt="o", color="#2980b9", alpha=alpha_pt, ms=4, capsize=2,
                     label=r"$M_0$ (tot $\chi^2=%.1f$)" % tm["M0_published"]["total_chi2"] if key == "standard" else None)
        ax2.errorbar(xc + 0.35, t2_r, yerr=err, fmt="^", color="#e67e22", alpha=alpha_pt, ms=4, capsize=2,
                     label=r"$T_2$ full-5 (tot $\chi^2=%.1f$)" % tm["T2_full5"]["total_chi2"] if key == "standard" else None)
        ax2.errorbar(xc - 0.35, t3_r, yerr=err, fmt="D", color="#16a085", alpha=alpha_pt, ms=4, capsize=2,
                     label=r"$T_3$ full-5+$2R_{\rm L}$ (tot $\chi^2=%.1f$)" % tm["T3_full5+ext"]["total_chi2"] if key == "standard" else None)

    ax2.axvline(40.0, color="0.4", ls="--", lw=0.9)
    ax2.text(40.6, 0.57, r"$R_{\rm E}=40$", fontsize=8, color="0.35")
    ax2.set_ylim(-0.82, 0.72)
    ax2.set_xlabel(r"$R_{\rm E}\;[h^{-1}{\rm Mpc}]$")
    ax2.set_ylabel(r"$(n_{\rm th}/n_{\rm sim}) - 1$")
    ax2.legend(loc="lower left", ncol=2, frameon=True, framealpha=0.92, fontsize=7.6)
    fig.savefig(os.path.join(FIGS, "fig1_vsf_verza2024.png"), bbox_inches="tight")
    plt.close(fig)


def fig2_mapping_and_grazing():
    tm = json.load(open(os.path.join(DATA, "theory_main.json")))
    tr = json.load(open(os.path.join(DATA, "pm_trace_192.json")))
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(13.6, 4.1), gridspec_kw={"wspace": 0.27})

    tbl = tm["rl_table"]
    rl = np.array([r["RL"] for r in tbl])
    ax1.axhline(1.0, color="#2980b9", lw=1.2, ls="-", label=r"$M_0$ spherical ($=1$)")
    ax1.plot(rl, [r["T1_mean"] for r in tbl], color="#7f8c8d", ls=":", lw=1.6, label=r"$T_1$ FC profile only")
    ax1.plot(rl, [r["T2b_mean"] for r in tbl], color="#8e44ad", ls="-.", lw=1.5, label=r"$T_{2,\rm bulk}$ (no grazing)")
    ax1.plot(rl, [r["T2f_mean"] for r in tbl], color="#e67e22", ls="--", lw=1.7, label=r"$T_2$ full-5 mean")
    ax1.plot(rl, [r["T3f_mean"] for r in tbl], color="#16a085", ls="-", lw=2.0, label=r"$T_3$ full-5+$2R_{\rm L}$ mean")
    ax1.plot(rl, [r["T3f_med"] for r in tbl], color="#16a085", ls="--", lw=1.2, alpha=0.85, label=r"$T_3$ median")
    # Overlay 192^3 PM forward-traced voids
    fb = tr["fwd_bins"]
    ax1.plot([b["RL_mean"] for b in fb], [b["mean"] for b in fb], "ko", ms=4.8, label=r"$192^3$ PM mean $R_{\rm E,c}/R_{\rm E,s}$")
    ax1.plot([b["RL_mean"] for b in fb], [b["med"] for b in fb], "ks", ms=4.2, mfc="none", label=r"$192^3$ PM median")
    ax1.set_xlim(10.0, 56.0)
    ax1.set_ylim(0.68, 1.04)
    ax1.set_xlabel(r"$R_{\rm L}\;[h^{-1}{\rm Mpc}]$")
    ax1.set_ylabel(r"$R_{\rm E} / (\eta_{\rm sph} R_{\rm L})$")
    ax1.set_title(r"Mean & median mapping shift vs. $192^3$ PM")
    ax1.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=6.9)

    # Middle panel: conditional PDF of R_E / R_sph near R_L = 14.5 (T3 at 14.5 vs 192^3 PM [14,17))
    h_th = tm["cond_hists"]["14.5"]
    eb = np.array(h_th["edges"]); ec = 0.5 * (eb[:-1] + eb[1:])
    ax2.step(
        ec, h_th["pdf"], where="mid", color="#16a085", lw=2.0,
        label=(r"$T_3$ ($R_{\rm L}=14.5$)" + "\n"
               + r"med $%.3f$, $f_0=%.3f$, $f_{<0.6}=%.3f$"
               % (h_th["med"], h_th["f0"], h_th["f_lt06"])),
    )
    h_pm = tr["hist_RL14_17"]
    ax2.bar(
        ec, h_pm["pdf"], width=(eb[1] - eb[0]) * 0.85, color="#34495e", alpha=0.35, edgecolor="#2c3e50",
        label=(r"$192^3$ PM ($[14,17)$, $N=%d$)" % h_pm["N"] + "\n"
               + r"med $%.3f$, $f_0=%.3f$, $f_{<0.6}=%.3f$"
               % (h_pm["med"], h_pm["f0"], h_pm["f_lt06"])),
    )
    ax2.axvline(0.6, color="0.45", ls=":", lw=0.9)
    ax2.axvline(1.0, color="0.45", ls="--", lw=0.8, alpha=0.7)
    ax2.set_xlim(0.0, 1.25)
    ax2.set_ylim(0.0, 10.6)
    ax2.set_xlabel(r"$R_{\rm E} / (\eta_{\rm sph} R_{\rm L})$")
    ax2.set_ylabel("Probability density")
    ax2.set_title(r"Conditional PDF near $R_{\rm L}\approx 14.5$: model vs. PM")
    ax2.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=6.9)

    # Right panel: conditional CDF comparison near R_L = 14.5 + exact KS / W1 table printout
    x_cdf = np.array(tm["cdf_grid"])
    dx_c = x_cdf[1] - x_cdf[0]
    F_th14 = np.array(tm["cond_cdfs"]["14.5"])
    F_pm14 = np.array(tr["fwd_bins"][1]["cdf"])
    F_ex14 = np.array(tr["dist_sensitivity_14_17"]["exact_RL"]["cdf"])
    ks14 = float(np.max(np.abs(F_th14 - F_pm14)))
    w1_14 = float(np.sum(np.abs(F_th14 - F_pm14)[:-1]) * dx_c)
    ks_ex = float(np.max(np.abs(F_th14 - F_ex14)))
    w1_ex = float(np.sum(np.abs(F_th14 - F_ex14)[:-1]) * dx_c)

    ax3.plot(x_cdf, F_th14, color="#16a085", lw=2.0, label=r"$T_3$ ($R_{\rm L}=14.5$)")
    ax3.plot(x_cdf, F_pm14, color="#1f1f1f", lw=1.8, label=r"$192^3$ PM ($[14,17)$, int. $R_{\rm L}$)")
    ax3.plot(x_cdf, F_ex14, color="#2980b9", lw=1.4, ls="--", label=r"$192^3$ PM ($[14,17)$, cont. $R_{\rm L,\rm ex}$)")
    ax3.axhline(0.5, color="0.5", ls=":", lw=0.9)
    ax3.axvline(0.6, color="0.5", ls=":", lw=0.9)
    ax3.set_xlim(0.0, 1.25)
    ax3.set_ylim(0.0, 1.03)
    ax3.set_xlabel(r"$R_{\rm E} / (\eta_{\rm sph} R_{\rm L})$")
    ax3.set_ylabel("Cumulative probability (CDF)")
    ax3.set_title(r"CDF near $R_{\rm L}\approx 14.5$ ($D_{\rm KS}=%.3f,\ W_1=%.3f$)" % (ks14, w1_14))
    ax3.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=7.0)

    # Print reproducible 7-bin CDF distance table
    pairs = [("12.5", 0), ("14.5", 1), ("17.5", 2), ("20.5", 3), ("25.5", 4), ("30.5", 5), ("35.5", 6)]
    print("  CDF distances (T3 vs 192^3 PM):")
    for k_rl, idx_b in pairs:
        Ft = np.array(tm["cond_cdfs"][k_rl])
        Fp = np.array(tr["fwd_bins"][idx_b]["cdf"])
        diff = np.abs(Ft - Fp)
        ks_i = float(np.max(diff))
        x_ks = float(x_cdf[np.argmax(diff)])
        w1_i = float(np.sum(diff[:-1]) * dx_c)
        print(f"    RL={k_rl} vs PM RL_mean={tr['fwd_bins'][idx_b]['RL_mean']:5.2f}: D_KS={ks_i:.3f} (at x={x_ks:.2f}), W1={w1_i:.3f}")
    print(f"    RL=14.5 vs PM [14,17) exact_RL: D_KS={ks_ex:.3f}, W1={w1_ex:.3f}")

    fig.savefig(os.path.join(FIGS, "fig2_mapping_and_grazing.png"), bbox_inches="tight")
    plt.close(fig)


def fig3_tide_physics():
    pt = json.load(open(os.path.join(DATA, "pm_tests.json")))
    tr = json.load(open(os.path.join(DATA, "pm_trace_192.json")))
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(13.2, 3.9), gridspec_kw={"wspace": 0.42})

    # Panel 1: Deterministic TEST 1 vs TEST 2
    t1 = pt["det_tide"]["test1_correlated_quad"]
    t2 = pt["det_tide"]["test2_external_tide"]
    ax1.plot([r["t"] for r in t1], [r["RE_pm"] for r in t1], "o-", color="#c0392b", lw=1.9,
             label=r"TEST 1: corr. $\ell=2$ quad (PM)")
    ax1.plot([r["t"] for r in t2], [r["RE_pm"] for r in t2], "s-", color="#16a085", lw=1.9,
             label=r"TEST 2: uncorr. ext. tide (PM)")
    ax1.plot([r["t"] for r in t2], [r["bm96_a1"] for r in t2], "^--", color="#2980b9", lw=1.4,
             label=r"BM96 shortest axis $a_1$")
    ax1.axhline(15.0 * (1.0 - 0.409)**(-1.0 / 3.0), color="0.5", ls=":", lw=1.0, label=r"$\eta_{\rm sph} R_{\rm L}=17.88$")
    ax1.set_xlabel(r"Shear amplitude $t$ ($T=\mathrm{diag}(t,0,-t)$)")
    ax1.set_ylabel(r"$R_{\rm E}\;[h^{-1}{\rm Mpc}]$")
    ax1.set_title("Internal vs. external tide (3D PM)")
    ax1.legend(loc="best", fontsize=7.0, frameon=True, framealpha=0.92)

    # Panel 2: Stacked directional Lagrangian & Eulerian profiles along e1, e2, e3
    dp = tr["dir_profiles"]
    u = np.array(dp["u"])
    cols = ["#c0392b", "#7f8c8d", "#2980b9"]
    lbls = [r"$\hat{e}_1$ ($t_1>0$)", r"$\hat{e}_2$", r"$\hat{e}_3$ ($t_3<0$)"]
    for ax_i in range(3):
        ax2.plot(u, dp["dL_e123"][ax_i], "o-", color=cols[ax_i], lw=1.7, label=r"$\delta_{\rm L}$ " + lbls[ax_i])
        ax2.plot(u, dp["dE_e123"][ax_i], "s--", color=cols[ax_i], lw=1.2, alpha=0.65, label=r"$\delta_{\rm E}$ " + lbls[ax_i])
    ax2.axhline(0.0, color="k", lw=0.8, alpha=0.5)
    ax2.set_xlabel(r"$r / R_{\rm L}$")
    ax2.set_ylabel(r"Stacked $\delta(r)$ along $T_{ij}(R_{\rm L})$ axes")
    ax2.set_title(r"$192^3$ PM quadrupole ($R_{\rm L}\in[12,20)$)")
    ax2.legend(loc="lower right", ncol=2, fontsize=6.5, frameon=True, framealpha=0.92)

    # Panel 3: Causal ablation (PM vs 2LPT vs 1LPT vs z=1 vs R_cut=5,9)
    ab = pt["ablations"]
    edges = np.array([14, 17, 22, 29, 36, 43, 50], float)
    xc = 0.5 * (edges[:-1] + edges[1:])
    for key, lbl, col, ls, mk in [
        ("PM_z0", "Full PM $z=0$", "#1f1f1f", "-", "o"),
        ("2LPT_z0", "2LPT $z=0$", "#e67e22", "--", "s"),
        ("1LPT_z0", "1LPT $z=0$", "#9b59b6", ":", "^"),
        ("2LPT_z1", "2LPT $z=1$", "#2980b9", "-.", "v"),
        ("2LPT_Rcut9", r"2LPT $R_c=9$", "#16a085", "--", "D"),
    ]:
        ys = [b["res"] if b["res"] is not None else np.nan for b in ab[key]]
        ax3.plot(xc[:5], ys[:5], ls=ls, marker=mk, color=col, lw=1.6, ms=4.5, label=lbl)
    ax3.axhline(0.0, color="k", lw=0.8)
    ax3.set_xlabel(r"$R_{\rm E}\;[h^{-1}{\rm Mpc}]$")
    ax3.set_ylabel(r"$N_{\rm L,sph}/N_{\rm E} - 1$")
    ax3.set_title(r"Causal ablation ($128^3,\ L=500$)")
    ax3.legend(loc="upper right", fontsize=7.0, frameon=True, framealpha=0.92)
    fig.savefig(os.path.join(FIGS, "fig3_tide_physics_and_pm.png"), bbox_inches="tight")
    plt.close(fig)


def fig4_conv_and_scaling():
    tc = json.load(open(os.path.join(DATA, "theory_conv.json")))
    pc = json.load(open(os.path.join(DATA, "pm_conv.json")))
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(13.0, 3.9), gridspec_kw={"wspace": 0.36})

    # Panel 1: Theory grid convergence (+1 step beyond baseline)
    gc = tc["grid_conv"]
    xs = np.arange(len(gc))
    ax1.plot(xs, [r["T3f_tot"] for r in gc], "o-", color="#16a085", lw=1.9, label=r"$T_3$ total $\chi^2$")
    ax1.plot(xs, [r["T2f_tot"] for r in gc], "s--", color="#e67e22", lw=1.6, label=r"$T_2$ total $\chi^2$")
    ax1.plot(xs, [r["T3f_hr"] for r in gc], "^:", color="#c0392b", lw=1.5, label=r"$T_3$ HR $\chi^2$ (dof=8)")
    ax1.set_xticks(xs)
    ax1.set_xticklabels([r["label"] for r in gc])
    ax1.set_ylabel(r"$\chi^2$ vs. Verza+24 Fig. 4")
    ax1.set_title("Theory resolution convergence")
    ax1.legend(loc="best", fontsize=7.4, frameon=True, framealpha=0.92)

    # Panel 2: Redshift convergence to exact spherical limit (fixed d_E = -0.409 vs fixed nu)
    zf = tc["z_fixed_dE"]
    zs = [r["z"] for r in zf]
    for rt, col, mk in [("14.5", "#c0392b", "o"), ("25.5", "#e67e22", "s"), ("35.5", "#16a085", "^")]:
        ax2.plot(zs, [r["mean_ratio"][rt] for r in zf], marker=mk, color=col, lw=1.8,
                 label=r"Fixed $\delta_{\rm E}=-0.409$, $R_{\rm L}=%s$" % rt)
    ax2.axhline(1.0, color="#2980b9", ls=":", lw=1.2, label="Spherical limit (=1)")
    ax2.set_xlabel("Redshift $z$")
    ax2.set_ylabel(r"Mean $R_{\rm E} / (\eta_{\rm sph} R_{\rm L})$")
    ax2.set_ylim(0.76, 1.03)
    ax2.set_title("High-$z$ recovery of spherical limit")
    ax2.legend(loc="lower right", fontsize=7.0, frameon=True, framealpha=0.92)

    # Panel 3: PM resolution & box-size convergence
    edges = np.array([14, 17, 22, 29, 36, 43, 50], float); xc = 0.5 * (edges[:-1] + edges[1:])
    for lbl, name, col, ls, mk in [
        ("N128_L500_40st_s42", r"$128^3,\ L=500$", "#7f8c8d", ":", "o"),
        ("N192_L500_40st_s42", r"$192^3,\ L=500$", "#e67e22", "--", "s"),
        ("N256_L500_40st_s42", r"$256^3,\ L=500$", "#1f1f1f", "-", "D"),
    ]:
        row = next(r for r in pc if r["label"] == lbl)
        ys = [b["res"] if b["res"] is not None else np.nan for b in row["bins"][:5]]
        ax3.plot(xc[:5], ys, ls=ls, marker=mk, color=col, lw=1.7, ms=4.5, label=name)
    r1000 = next(r for r in pc if r["label"] == "N192_L1000_40st_s42")
    # Pair [28,31)+[31,34) -> [28,34) and [34,37)+[37,40) -> [34,40) to suppress 1 h^-1 Mpc finder-step aliasing
    b1k = r1000["bins"]
    x1k = np.array([31.0, 37.0, 42.5, 47.5])
    y1k = np.array([
        (b1k[0]["N_Lsph"] + b1k[1]["N_Lsph"]) / (b1k[0]["N_E"] + b1k[1]["N_E"]) - 1.0,
        (b1k[2]["N_Lsph"] + b1k[3]["N_Lsph"]) / (b1k[2]["N_E"] + b1k[3]["N_E"]) - 1.0,
        b1k[4]["res"],
        b1k[5]["res"],
    ])
    ax3.plot(x1k, y1k, ls="-.", marker="^", color="#16a085", lw=1.7, ms=4.5, label=r"$192^3,\ L=1000$ (6-Mpc bins)")
    ax3.axhline(0.0, color="k", lw=0.8)
    ax3.set_xlabel(r"$R_{\rm E}\;[h^{-1}{\rm Mpc}]$")
    ax3.set_ylabel(r"$N_{\rm L,sph}/N_{\rm E} - 1$")
    ax3.set_title("PM resolution & box convergence")
    ax3.legend(loc="upper right", fontsize=7.2, frameon=True, framealpha=0.92)
    fig.savefig(os.path.join(FIGS, "fig4_convergence_and_scaling.png"), bbox_inches="tight")
    plt.close(fig)


def main():
    fig1_vsf()
    fig2_mapping_and_grazing()
    fig3_tide_physics()
    fig4_conv_and_scaling()
    print("Wrote 4 figures to", FIGS)


if __name__ == "__main__":
    main()
