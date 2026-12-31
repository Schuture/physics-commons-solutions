"""Generate publication-grade summary figures from exp1..exp4 JSON outputs."""
import json, math, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 10.5,
    "axes.labelsize": 10,
    "legend.fontsize": 7.8,
    "figure.dpi": 150,
    "axes.grid": True,
    "grid.alpha": 0.25,
})

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE_DIR, "data")
FIG_DIR = os.path.join(BASE_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)


def fig1_model0():
    p = os.path.join(DATA_DIR, "exp1_exact_model0.json")
    if not os.path.exists(p):
        return
    d = json.load(open(p))
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.3))

    ax = axes[0]
    colors = {"5": "#d62728", "6": "#ff7f0e", "8": "#2ca02c", "10": "#1f77b4", "12": "#9467bd", "14": "#17becf"}
    for snr, ls in [(5.0, "-"), (20.0, "--")]:
        rows = sorted([r for r in d["runs"] if r["snr"] == snr], key=lambda x: x["eta"])
        etas = [r["eta"] for r in rows]
        for M in ["5", "6", "8", "10", "12", "14"]:
            ys = [r["R_all"][M] for r in rows]
            lbl = f"$M={M}$ (SNR={int(snr)})" if snr == 5.0 else ("SNR=20 (dashed)" if M == "5" else None)
            ax.plot(etas, ys, ls=ls, marker="o" if snr == 5.0 else "s", ms=4, color=colors[M], label=lbl, lw=1.6)
    ax.axvline(1.0, color="k", ls=":", lw=1.1, label=r"$\eta=1$ (quad = lin var)")
    ax.axhline(1.0, color="gray", ls="-", lw=0.8)
    ax.set_xlabel(r"Nonlinearity $\eta = \sqrt{2}\,b_2 \sigma_\delta / b_1$")
    ax.set_ylabel(r"$R_M = \sigma(f_{\rm NL}; c_2..c_M) / \sigma(f_{\rm NL}; {\rm full\ map})$")
    ax.set_title(r"Exact Model 0 (marg. $b_1, b_2, \sigma_\varepsilon$)")
    ax.set_ylim(0.9, 6.8)
    ax.legend(ncol=2, loc="upper right", frameon=True)

    ax = axes[1]
    rows = d["caustic_scaling"]
    snrs = np.array([r["snr"] for r in rows], dtype=float)
    ax.loglog(snrs, [r["F_ff"] for r in rows], "o-", color="#1f77b4", lw=2, label=r"$F_{ff}$ (saturates)")
    ax.loglog(snrs, [r["F_11"] for r in rows], "s-", color="#ff7f0e", lw=1.8, label=r"$F_{b_1 b_1}$")
    ax.loglog(snrs, [r["F_22"] for r in rows], "^-", color="#2ca02c", lw=1.8, label=r"$F_{b_2 b_2}$")
    ax.loglog(snrs, [r["F_ee"] for r in rows], "d-", color="#d62728", lw=1.8, label=r"$F_{\sigma_\varepsilon \sigma_\varepsilon}$")
    ref = rows[-1]["F_11"] * (snrs / snrs[-1]) ** 1.5
    ax.loglog(snrs, ref, "k--", lw=1.2, label=r"$\propto \sigma_\varepsilon^{-3/2}$ caustic law")
    ax.set_xlabel(r"$\mathrm{SNR} = \sigma_g / \sigma_\varepsilon$")
    ax.set_ylabel("Per-cell Fisher diagonal entry")
    ax.set_title(r"Fold-Caustic Scaling ($\eta=1.0$, exact quadrature)")
    ax.legend(loc="upper left", frameon=True)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig1_model0_exact.png"), bbox_inches="tight")
    plt.close(fig)


def fig2_methods():
    p = os.path.join(DATA_DIR, "exp2_method_benchmark.json")
    if not os.path.exists(p):
        return
    d = json.load(open(p))
    fig, axes = plt.subplots(1, 2, figsize=(11.6, 4.4))

    ax = axes[0]
    rows = d["scaling_N"]
    Ns = [r["N"] for r in rows]
    ax.loglog(Ns, [abs(r["diagnostics"]["prior_is_logZ_bias"]) for r in rows], "o-", color="#d62728", lw=1.8, label=r"Prior IS ($|\Delta\ln Z|$, ESS$\to 1$)")
    ax.loglog(Ns, [abs(r["diagnostics"]["lap_map_logZ_bias"]) for r in rows], "s--", color="#ff7f0e", lw=1.6, label=r"Laplace MAP ($|\Delta\ln Z|$)")
    ax.loglog(Ns, [abs(r["diagnostics"]["lap_is_logZ_bias"]) for r in rows], "^-", color="#9467bd", lw=1.8, label=r"Laplace-IS ($t_5$, $|\Delta\ln Z|$)")
    ax.loglog(Ns, [r["diagnostics"]["smc_logZ_split_rmse"] for r in rows], "D-", color="#2ca02c", lw=2.0, label=r"BF-SMC (split $\ln Z$ RMSE)")
    ax.set_xticks(Ns)
    ax.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_xlabel(r"Grid size $N$ (1D colored $\Lambda$CDM)")
    ax.set_ylabel(r"Log-evidence error $|\Delta \ln Z|$ [nats]")
    ax.set_title(r"Evidence Error Scaling ($\eta=1.0$, SNR$=5$)")
    ax.legend(loc="upper left", frameon=True)

    ax = axes[1]
    cases = d["colored_benchmarks"]
    labels = [
        f"N={c['N']}\n$\\eta$={c['eta']:.1f}, SNR={int(c['snr'])}\n(ref: {'MM-IS' if c['primary_ref']=='mm_is' else 'PT-HMC'})"
        for c in cases
    ]
    x = np.arange(len(cases))
    m_meta = [
        ("prior_is", "Prior IS", "#d62728", "o"),
        ("laplace_map", "Laplace MAP", "#ff7f0e", "s"),
        ("laplace_is", "Laplace-IS ($t_5$)", "#9467bd", "^"),
        ("std_hmc", "Std HMC (no flips)", "#8c564b", "v"),
        ("bf_mcmc", "BF-HMC (with $T_S$)", "#1f77b4", "P"),
        ("bf_smc", "BF-SMC ($M=512$)", "#2ca02c", "D"),
        ("bf_smc_ref", "BF-SMC ($M=1536$)", "#17becf", "*"),
    ]
    for k, lbl, col, mk in m_meta:
        ys = [c["methods"][k]["shapes"]["equilateral"]["rel_F_fro_err"] for c in cases]
        ax.semilogy(x, ys, marker=mk, ms=6.5 if mk != "*" else 8.5, lw=1.6, color=col, label=lbl)
    # Also plot flip-free PT-HMC vs MM-IS on the two N=8 cases
    pt_x, pt_y = [], []
    for i, c in enumerate(cases):
        if c["primary_ref"] == "mm_is" and "pt_hmc" in c["methods"]:
            pt_x.append(i)
            pt_y.append(c["methods"]["pt_hmc"]["shapes"]["equilateral"]["rel_F_fro_err"])
    if pt_x:
        ax.semilogy(pt_x, pt_y, marker="X", ms=7, lw=1.4, ls="--", color="#e377c2", label="PT-HMC (flip-free, vs MM-IS)")

    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=8.5)
    ax.set_ylim(3e-2, 4e5)
    ax.set_ylabel(r"Normalized Fisher error $\|F - F_{\rm indep}\|_F$ (equil.)")
    ax.set_title("Fisher Accuracy vs Independent Ground Truth")
    ax.legend(loc="upper center", frameon=True, ncol=2, fontsize=7.0)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig2_method_benchmark.png"), bbox_inches="tight")
    plt.close(fig)


def _plot_series_err(ax, xs, rows, sh, k, lbl, col, mk, ls):
    x_s, y_s, e_s, x_u, y_u, e_u = [], [], [], [], [], []
    for xv, r in zip(xs, rows):
        sm = r["shapes"][sh]["summaries"]
        if k not in sm:
            continue
        v = sm[k]
        rv = v["R"]
        ec = v.get("R_se_corr", 0.0)
        if not math.isfinite(rv):
            continue
        ec = ec if math.isfinite(ec) else 0.0
        if v.get("corr_unstable", v.get("unstable", False)):
            x_u.append(xv); y_u.append(rv); e_u.append(ec)
        else:
            x_s.append(xv); y_s.append(rv); e_s.append(ec)
    all_x = [xv for xv, r in zip(xs, rows) if k in r["shapes"][sh]["summaries"] and math.isfinite(r["shapes"][sh]["summaries"][k]["R"])]
    all_y = [r["shapes"][sh]["summaries"][k]["R"] for r in rows if k in r["shapes"][sh]["summaries"] and math.isfinite(r["shapes"][sh]["summaries"][k]["R"])]
    if all_x:
        ax.plot(all_x, all_y, ls=ls, color=col, lw=1.5, alpha=0.85)
    if x_s:
        ax.errorbar(x_s, y_s, yerr=e_s, fmt=mk, color=col, ms=4.8, capsize=2.5, elinewidth=1.1, label=lbl)
    if x_u:
        ax.errorbar(x_u, y_u, yerr=e_u, fmt=mk, color=col, mfc="white", mew=1.2, ms=5.0, capsize=2.5, elinewidth=1.0,
                    label=(lbl + " (open: MC SE>10% / high cond)") if not x_s else None)


def fig3_1d():
    p = os.path.join(DATA_DIR, "exp3_1d_colored.json")
    if not os.path.exists(p):
        return
    d = json.load(open(p))
    fig, axes = plt.subplots(1, 3, figsize=(16.0, 4.4))
    keys = [
        ("P+B", "P+B", "#d62728", "o", "-"),
        ("P+B+T", "P+B+T", "#ff7f0e", "s", "-"),
        ("P+B+T+5", "P+B+T+5pt", "#bcbd22", "^", "-"),
        ("OC_3rd_full", "OC 3rd full (~6pt)", "#1f77b4", "D", "--"),
        ("OC_4th_full", "OC 4th full (~8pt)", "#9467bd", "P", "--"),
    ]

    ax = axes[0]
    rows = d.get("kmax_scan", [])
    if rows:
        xs = [r["k_max"] for r in rows]
        for k, lbl, col, mk, ls in keys:
            _plot_series_err(ax, xs, rows, "equilateral", k, lbl, col, mk, ls)
        ax.axhline(1.0, color="k", ls=":", lw=1.0)
        ax.set_xlabel(r"$k_{\max}\,[h\,\mathrm{Mpc}^{-1}]$ ($b_1=b_2=1, \sigma_\varepsilon=0.5$)")
        ax.set_ylabel(r"$R(k_{\max}) = \sigma_S(f_{\rm NL}^{\rm eq}) / \sigma_{\rm FL}(f_{\rm NL}^{\rm eq})$")
        ax.set_title(r"1D $N=16$ (exact 8 shells): $R(k_{\max})$ (equil.)")
        ax.legend(loc="upper left", frameon=True, fontsize=7.0)

    ax = axes[1]
    rows = d.get("eta_scan", [])
    if rows:
        xs = [r["eta"] for r in rows]
        for k, lbl, col, mk, ls in keys:
            _plot_series_err(ax, xs, rows, "equilateral", k, lbl, col, mk, ls)
        ax.axvline(1.0, color="k", ls=":", lw=1.0, label=r"$\eta=1$")
        ax.axhline(1.0, color="gray", ls="-", lw=0.8)
        ax.set_xlabel(r"Nonlinearity $\eta = \sqrt{2}\,b_2 \sigma_\delta / b_1$ (SNR$=5$)")
        ax.set_ylabel(r"$R = \sigma_S(f_{\rm NL}^{\rm eq}) / \sigma_{\rm FL}(f_{\rm NL}^{\rm eq})$")
        ax.set_title(r"1D $N=16$ (exact 8 shells): $R(\eta)$ (equil.)")
        ax.legend(loc="upper left", frameon=True, fontsize=7.0)

    ax = axes[2]
    brows = d.get("bin_conv_1d", {}).get("N64_eta1_SNR5", [])
    if brows:
        for sh, ls in [("local", "-"), ("equilateral", "--")]:
            for k, col, mk, lbl_b in [
                ("P+B", "#d62728", "o", "P+B"),
                ("P+B+T", "#ff7f0e", "s", "P+B+T"),
                ("P+B+T+5", "#bcbd22", "^", "P+B+T+5pt"),
                ("OC_3rd_full", "#1f77b4", "D", "OC 3rd full"),
            ]:
                xs_b, ys_b, es_b = [], [], []
                for br in brows:
                    sm = br["shapes"][sh]
                    if k in sm and math.isfinite(sm[k]["R"]):
                        xs_b.append(br["n_bins_actual"])
                        ys_b.append(sm[k]["R"])
                        ec = sm[k].get("R_se_corr", 0.0)
                        es_b.append(ec if math.isfinite(ec) else 0.0)
                if xs_b:
                    lbl = f"{lbl_b} ({'loc' if sh=='local' else 'eq'})"
                    ax.errorbar(xs_b, ys_b, yerr=es_b, ls=ls, marker=mk, ms=4.8, lw=1.5, capsize=2.5, color=col, label=lbl)
        ax.axhline(1.0, color="gray", ls="-", lw=0.8)
        ax.set_xscale("log", base=2)
        ax.set_xticks([4, 6, 8, 12, 16, 32])
        ax.set_xticklabels(["4", "6", "8", "12", "16", "32\n(exact)"])
        ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
        ax.set_xlabel(r"Number of $k$-bins $N_{\rm bin}$ (1D $N=64$, $\eta=1$, SNR$=5$)")
        ax.set_ylabel(r"$R = \sigma_S / \sigma_{\rm FL}$ (corr. MC SE)")
        ax.set_title(r"1D $N=64$ $k$-Bin Convergence to Exact 32 Shells")
        ax.legend(loc="upper right", frameon=True, ncol=2, fontsize=6.6)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig3_1d_colored_correlators.png"), bbox_inches="tight")
    plt.close(fig)


def fig4_3d():
    p = os.path.join(DATA_DIR, "exp4_3d_colored.json")
    if not os.path.exists(p):
        return
    d = json.load(open(p))
    fig, axes = plt.subplots(2, 2, figsize=(11.8, 8.2))
    keys = [
        ("P+B", "P+B", "#d62728", "o", "-"),
        ("P+B+T", "P+B+T", "#ff7f0e", "s", "-"),
        ("OC_2nd_full", "OC 2nd full", "#bcbd22", "^", "--"),
        ("OC_3rd_LO", "OC 3rd LO", "#2ca02c", "v", "--"),
        ("OC_3rd_full", "OC 3rd full", "#1f77b4", "D", "-"),
        ("OC_4th_full", "OC 4th full", "#9467bd", "P", "-"),
    ]
    rows = d.get("baseline_3d", [])
    if rows:
        xs = [r["eta_eff"] for r in rows]
        for idx, sh in enumerate(("local", "equilateral")):
            ax = axes[0, idx]
            for k, lbl, col, mk, ls in keys:
                _plot_series_err(ax, xs, rows, sh, k, lbl, col, mk, ls)
            ax.axvline(1.0, color="k", ls=":", lw=1.0)
            ax.axhline(1.0, color="gray", ls="-", lw=0.8)
            ax.set_xlabel(r"Nonlinearity $\eta = \sqrt{2}\,b_2\sigma_\delta/b_1$ (SNR$=5$)")
            ax.set_ylabel(r"$R = \sigma_S(f_{\rm NL}) / \sigma_{\rm FL}(f_{\rm NL})$")
            ax.set_title(f"3D $4^3$ $\\Lambda$CDM (exact 9 shells, {sh} PNG)")
            ax.legend(loc="upper left", frameon=True, fontsize=7.2)

    ax = axes[1, 0]
    brows = d.get("bin_conv_3d", [])
    if brows:
        for sh, ls in [("local", "-"), ("equilateral", "--")]:
            for k, col, mk, lbl_b in [
                ("P+B", "#d62728", "o", "P+B"),
                ("P+B+T", "#ff7f0e", "s", "P+B+T"),
                ("P+B+T_exch", "#2ca02c", "v", "P+B+T_exch"),
                ("OC_3rd_full", "#1f77b4", "D", "OC 3rd full"),
            ]:
                xs_b, ys_b, es_b = [], [], []
                for br in brows:
                    sm = br["shapes"][sh]
                    if k in sm and math.isfinite(sm[k]["R"]):
                        xs_b.append(br["n_bins_actual"])
                        ys_b.append(sm[k]["R"])
                        ec = sm[k].get("R_se_corr", 0.0)
                        es_b.append(ec if math.isfinite(ec) else 0.0)
                if xs_b:
                    lbl = f"{lbl_b} ({'loc' if sh=='local' else 'eq'})"
                    ax.errorbar(xs_b, ys_b, yerr=es_b, ls=ls, marker=mk, ms=4.8, lw=1.5, capsize=2.5, color=col, label=lbl)
        ax.axhline(1.0, color="gray", ls="-", lw=0.8)
        ax.set_xticks([3, 4, 5, 6, 8, 9])
        ax.set_xticklabels(["3", "4", "5", "6", "8", "9\n(exact)"])
        ax.set_xlabel(r"Number of $k$-bins $N_{\rm bin}$ (3D $4^3$, $\eta=0.99$, SNR$=5$)")
        ax.set_ylabel(r"$R = \sigma_S / \sigma_{\rm FL}$ (corr. MC SE)")
        ax.set_title(r"3D $4^3$ $k$-Bin Convergence to Exact 9 Shells")
        ax.legend(loc="upper right", frameon=True, ncol=2, fontsize=6.6)

    ax = axes[1, 1]
    grows = d.get("grid_conv_3d", [])
    if grows:
        ns = [r["N"] for r in grows]
        for sh, ls in [("local", "-"), ("equilateral", "--")]:
            for k, col, mk, lbl_b in [("P+B", "#d62728", "o", "P+B"), ("P+B+T", "#ff7f0e", "s", "P+B+T"), ("OC_3rd_full", "#1f77b4", "D", "OC 3rd full")]:
                ys = [r["shapes"][sh]["summaries"][k]["R"] for r in grows]
                es = [r["shapes"][sh]["summaries"][k].get("R_se_corr", 0.0) for r in grows]
                lbl = f"{lbl_b} ({'loc' if sh=='local' else 'eq'})"
                ax.errorbar(ns, ys, yerr=es, ls=ls, marker=mk, ms=5, lw=1.5, capsize=2.5, color=col, label=lbl)
        ax.set_xticks(ns)
        ax.set_xticklabels([f"$3^3$ (27)\n3 shells", f"$4^3$ (64)\n9 shells", f"$5^3$ (125)\n9 shells"][:len(ns)])
        ax.axhline(1.0, color="gray", ls="-", lw=0.8)
        ax.set_xlabel(r"3D Grid Size $N = N_{\rm side}^3$ ($\eta=0.99$, SNR$=5$, exact shells)")
        ax.set_ylabel(r"$R = \sigma_S / \sigma_{\rm FL}$ (corr. MC SE)")
        ax.set_title(r"3D Grid-Size Convergence (exact spherical $k$-shells)")
        ax.legend(loc="upper right", frameon=True, ncol=2, fontsize=7.0)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig4_3d_colored_extensions.png"), bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    fig1_model0()
    fig2_methods()
    fig3_1d()
    fig4_3d()
    print("Generated figures in", FIG_DIR)
