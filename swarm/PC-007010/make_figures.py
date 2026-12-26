"""Generate publication-grade summary figures from exp1..exp4 JSON outputs."""
import json, math, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "legend.fontsize": 8,
    "figure.dpi": 150,
    "axes.grid": True,
    "grid.alpha": 0.25,
})

DATA_DIR = "submission/PC-007010/data"
FIG_DIR = "submission/PC-007010/figures"
os.makedirs(FIG_DIR, exist_ok=True)


def fig1_model0():
    p = os.path.join(DATA_DIR, "exp1_exact_model0.json")
    if not os.path.exists(p):
        return
    d = json.load(open(p))
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.3))

    # Left: R_M vs eta at SNR = 5 and SNR = 20 (dashed)
    ax = axes[0]
    colors = {"5": "#d62728", "6": "#ff7f0e", "8": "#2ca02c", "10": "#1f77b4", "12": "#9467bd", "14": "#17becf"}
    for snr, ls in [(5.0, "-"), (20.0, "--")]:
        rows = sorted([r for r in d["runs"] if r["snr"] == snr], key=lambda x: x["eta"])
        etas = [r["eta"] for r in rows]
        for M in ["5", "6", "8", "10", "12", "14"]:
            ys = [r["R_all"][M] for r in rows]
            lbl = f"$M={M}$ (SNR={int(snr)})" if snr == 5.0 else (f"SNR=20 (dashed)" if M == "5" else None)
            ax.plot(etas, ys, ls=ls, marker="o" if snr == 5.0 else "s", ms=4, color=colors[M], label=lbl, lw=1.6)
    ax.axvline(1.0, color="k", ls=":", lw=1.1, label=r"$\eta=1$ (quad = lin var)")
    ax.axhline(1.0, color="gray", ls="-", lw=0.8)
    ax.set_xlabel(r"Nonlinearity $\eta = \sqrt{2}\,b_2 \sigma_\delta / b_1$")
    ax.set_ylabel(r"$R_M = \sigma(f_{\rm NL}; c_2..c_M) / \sigma(f_{\rm NL}; {\rm full\ map})$")
    ax.set_title("Exact Model 0 (marg. $b_1, b_2, \\sigma_\\varepsilon$)")
    ax.set_ylim(0.9, 6.8)
    ax.legend(ncol=2, loc="upper right", frameon=True)

    # Right: Caustic scaling as SNR -> infinity (eta = 1.0)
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
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.3))

    # Left: |logZ bias| vs N
    ax = axes[0]
    rows = d["scaling_N"]
    Ns = [r["N"] for r in rows]
    ax.loglog(Ns, [abs(r["diagnostics"]["prior_is_logZ_bias"]) for r in rows], "o-", color="#d62728", lw=1.8, label=r"Prior IS ($|\Delta\ln Z|$, ESS$\to 1$)")
    ax.loglog(Ns, [abs(r["diagnostics"]["lap_map_logZ_bias"]) for r in rows], "s--", color="#ff7f0e", lw=1.6, label=r"Laplace MAP ($|\Delta\ln Z|$)")
    ax.loglog(Ns, [abs(r["diagnostics"]["lap_is_logZ_bias"]) for r in rows], "^-", color="#9467bd", lw=1.8, label=r"Laplace-IS ($t_5$, $|\Delta\ln Z|$)")
    ax.loglog(Ns, [r["diagnostics"]["smc_logZ_split_rmse"] for r in rows], "D-", color="#2ca02c", lw=2.0, label=r"BF-SMC (split $\ln Z$ RMSE)")
    ax.set_xticks(Ns); ax.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_xlabel(r"Grid size $N$ (1D colored $\Lambda$CDM)")
    ax.set_ylabel(r"Log-evidence error $|\Delta \ln Z|$ [nats]")
    ax.set_title(r"Evidence Error Scaling ($\eta=1.0$, SNR$=5$)")
    ax.legend(loc="upper left", frameon=True)

    # Right: Normalized Fisher Frobenius error across 4 colored benchmark cases
    ax = axes[1]
    cases = d["colored_benchmarks"]
    labels = [f"N={c['N']}\n$\\eta$={c['eta']:.1f}, SNR={int(c['snr'])}" for c in cases]
    x = np.arange(len(cases))
    m_meta = [
        ("prior_is", "Prior IS", "#d62728", "o"),
        ("laplace_map", "Laplace MAP", "#ff7f0e", "s"),
        ("laplace_is", "Laplace-IS ($t_5$)", "#9467bd", "^"),
        ("std_hmc", "Std HMC (no flips)", "#8c564b", "v"),
        ("bf_mcmc", "BF-HMC (with $T_S$)", "#1f77b4", "P"),
        ("bf_smc", "BF-SMC (with $T_S$)", "#2ca02c", "D"),
    ]
    for k, lbl, col, mk in m_meta:
        ys = [c["methods"][k]["shapes"]["equilateral"]["rel_F_fro_err"] for c in cases]
        ax.semilogy(x, ys, marker=mk, ms=6, lw=1.6, color=col, label=lbl)
    ax.set_xticks(x); ax.set_xticklabels(labels)
    ax.set_ylabel(r"Normalized Fisher error $\|F - F_{\rm ref}\|_F$ (equil.)")
    ax.set_title("Field-Level Fisher Accuracy vs BF-SMC Reference")
    ax.legend(loc="best", frameon=True, ncol=2, fontsize=7.5)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig2_method_benchmark.png"), bbox_inches="tight")
    plt.close(fig)


def fig3_1d():
    p = os.path.join(DATA_DIR, "exp3_1d_colored.json")
    if not os.path.exists(p):
        return
    d = json.load(open(p))
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.3))
    keys = [
        ("P+B", "P+B", "#d62728", "o-"),
        ("P+B+T", "P+B+T", "#ff7f0e", "s-"),
        ("P+B+T+5", "P+B+T+5pt", "#bcbd22", "^-"),
        ("P+B+T+5+6", "P+B+T+5+6pt", "#2ca02c", "v-"),
        ("OC_3rd_full", "OC 3rd full (~6pt)", "#1f77b4", "D--"),
        ("OC_4th_full", "OC 4th full (~8pt)", "#9467bd", "P--"),
    ]
    # Left: R(k_max) equilateral
    ax = axes[0]
    rows = d.get("kmax_scan", [])
    if rows:
        xs = [r["k_max"] for r in rows]
        for k, lbl, col, fmt in keys:
            ys = [r["shapes"]["equilateral"]["summaries"][k]["R"] for r in rows if k in r["shapes"]["equilateral"]["summaries"]]
            if len(ys) == len(xs):
                ax.plot(xs, ys, fmt, color=col, lw=1.6, ms=4.5, label=lbl)
        ax.axhline(1.0, color="k", ls=":", lw=1.0)
        ax.set_xlabel(r"$k_{\max}\,[h\,\mathrm{Mpc}^{-1}]$ ($b_1=b_2=1, \sigma_\varepsilon=0.5$)")
        ax.set_ylabel(r"$R(k_{\max}) = \sigma_S(f_{\rm NL}^{\rm eq}) / \sigma_{\rm FL}(f_{\rm NL}^{\rm eq})$")
        ax.set_title("1D Colored $\\Lambda$CDM: $R(k_{\\max})$ (equilateral)")
        ax.legend(loc="best", frameon=True)

    # Right: R(eta) equilateral
    ax = axes[1]
    rows = d.get("eta_scan", [])
    if rows:
        xs = [r["eta"] for r in rows]
        for k, lbl, col, fmt in keys:
            ys = [r["shapes"]["equilateral"]["summaries"][k]["R"] for r in rows if k in r["shapes"]["equilateral"]["summaries"]]
            if len(ys) == len(xs):
                ax.plot(xs, ys, fmt, color=col, lw=1.6, ms=4.5, label=lbl)
        ax.axvline(1.0, color="k", ls=":", lw=1.0, label=r"$\eta=1$")
        ax.axhline(1.0, color="gray", ls="-", lw=0.8)
        ax.set_xlabel(r"Nonlinearity $\eta = \sqrt{2}\,b_2 \sigma_\delta / b_1$ (SNR$=5$)")
        ax.set_ylabel(r"$R = \sigma_S(f_{\rm NL}^{\rm eq}) / \sigma_{\rm FL}(f_{\rm NL}^{\rm eq})$")
        ax.set_title("1D Colored $\\Lambda$CDM: $R(\\eta)$ (equilateral)")
        ax.legend(loc="best", frameon=True)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig3_1d_colored_correlators.png"), bbox_inches="tight")
    plt.close(fig)


def fig4_3d():
    p = os.path.join(DATA_DIR, "exp4_3d_colored.json")
    if not os.path.exists(p):
        return
    d = json.load(open(p))
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.2))
    keys = [
        ("P+B", "P+B", "#d62728", "o-"),
        ("P+B+T", "P+B+T", "#ff7f0e", "s-"),
        ("OC_2nd_full", "OC 2nd full", "#bcbd22", "^--"),
        ("OC_3rd_LO", "OC 3rd LO", "#2ca02c", "v--"),
        ("OC_3rd_full", "OC 3rd full", "#1f77b4", "D-"),
        ("OC_4th_full", "OC 4th full", "#9467bd", "P-"),
    ]
    rows = d.get("baseline_3d", [])
    if rows:
        xs = [r["eta_eff"] for r in rows]
        for idx, sh in enumerate(("local", "equilateral")):
            ax = axes[idx]
            for k, lbl, col, fmt in keys:
                ys = [r["shapes"][sh]["summaries"][k]["R"] for r in rows if k in r["shapes"][sh]["summaries"]]
                if len(ys) == len(xs):
                    ax.plot(xs, ys, fmt, color=col, lw=1.6, ms=5, label=lbl)
            ax.axvline(1.0, color="k", ls=":", lw=1.0)
            ax.axhline(1.0, color="gray", ls="-", lw=0.8)
            ax.set_xlabel(r"Nonlinearity $\eta = \sqrt{2}\,b_2\sigma_\delta/b_1$ (SNR$=5$)")
            ax.set_ylabel(r"$R = \sigma_S(f_{\rm NL}) / \sigma_{\rm FL}(f_{\rm NL})$")
            ax.set_title(f"3D $4^3$ $\\Lambda$CDM ({sh} PNG)")
            ax.legend(loc="best", frameon=True)
    # Panel 3: 3D Grid Convergence (3^3, 4^3, 5^3) at eta=0.99, SNR=5 (equilateral & local)
    ax = axes[2]
    grows = d.get("grid_conv_3d", [])
    if grows:
        ns = [r["N"] for r in grows]
        for sh, ls in [("local", "-"), ("equilateral", "--")]:
            for k, col, mk, lbl_b in [("P+B", "#d62728", "o", "P+B"), ("P+B+T", "#ff7f0e", "s", "P+B+T"), ("OC_3rd_full", "#1f77b4", "D", "OC 3rd full")]:
                ys = [r["shapes"][sh]["summaries"][k]["R"] for r in grows]
                lbl = f"{lbl_b} ({'loc' if sh=='local' else 'eq'})"
                ax.plot(ns, ys, ls=ls, marker=mk, ms=5, lw=1.6, color=col, label=lbl)
        ax.set_xticks(ns); ax.set_xticklabels([f"$3^3$\n(27)", f"$4^3$\n(64)", f"$5^3$\n(125)"][:len(ns)])
        ax.axhline(1.0, color="gray", ls="-", lw=0.8)
        ax.set_xlabel(r"3D Grid Size $N = N_{\rm side}^3$ ($\eta=0.99$, SNR$=5$)")
        ax.set_ylabel(r"$R = \sigma_S / \sigma_{\rm FL}$")
        ax.set_title(r"3D Grid-Size Convergence")
        ax.legend(loc="best", frameon=True, ncol=2, fontsize=7.2)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig4_3d_colored_extensions.png"), bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    fig1_model0()
    fig2_methods()
    fig3_1d()
    fig4_3d()
    print("Generated figures in", FIG_DIR)
