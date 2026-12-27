"""Generate 4 publication-grade figures for PC-003918 from saved JSON results
and avalanche distributions (compact, reproducible, 1 CPU core).
"""
import json
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import special

plt.rcParams.update({
    "font.size": 10,
    "axes.labelsize": 11,
    "axes.titlesize": 11,
    "legend.fontsize": 8.5,
    "figure.dpi": 150,
    "savefig.bbox": "tight",
})

RES_DIR = sys.argv[1] if len(sys.argv) > 1 else "results"
OUT_DIR = sys.argv[2] if len(sys.argv) > 2 else "figures"
PROD_DIR = sys.argv[3] if len(sys.argv) > 3 else "prod"
os.makedirs(OUT_DIR, exist_ok=True)


def fig1_avalanches():
    pl = json.load(open(os.path.join(RES_DIR, "fss_avalanche_pl.json")))
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.0))
    colors = {16: "#4e79a7", 24: "#59a14f", 32: "#f28e2b", 48: "#e15759", 64: "#76b7b2"}

    # Panel (a): CCDF P(S >= s) from saved histograms or raw binary files
    ax = axes[0]
    hist_path = os.path.join(RES_DIR, "fss_aval_ccdf.json")
    ccdf_data = json.load(open(hist_path)) if os.path.exists(hist_path) else None
    for L in [16, 24, 32, 48, 64]:
        if ccdf_data is not None and str(L) in ccdf_data:
            s_vals = np.array(ccdf_data[str(L)]["s"], dtype=float)
            ccdf = np.array(ccdf_data[str(L)]["ccdf"], dtype=float)
        else:
            import analyze_v2 as av
            meta, evs, _, _, _, _ = av.load_dataset(os.path.join(PROD_DIR, f"fss_L{L}_w1_T0.05_f0.85"), has_bonds=False)
            sa = np.concatenate([evs[int(r.ev_offset):int(r.ev_offset)+int(r.ev_count)-1]["s"]
                                 for r in meta.itertuples(index=False) if r.imm_fail == 0 and r.ev_count > 1])
            s_vals, counts = np.unique(sa, return_counts=True)
            ccdf = np.cumsum(counts[::-1])[::-1] / len(sa)
        ax.loglog(s_vals, ccdf, marker="o", ms=2.5, lw=1.2, color=colors[L], label=f"L={L} (n={pl[str(L)]['n_aval']//1000}k)")

    # Reference power-law slope tau = 2.76 => CCDF ~ s^{-(tau-1)} = s^{-1.76}
    sx = np.logspace(np.log10(3), np.log10(110), 50)
    ax.loglog(sx, 0.35 * sx ** (-1.76), "k--", lw=1.5, label=r"$\tau = 2.76$ ($P(S\geq s)\propto s^{-1.76}$)")
    ax.set_xlabel("Avalanche size $s$ (excl. final failure)")
    ax.set_ylabel(r"CCDF $P(S \geq s)$")
    ax.set_title("(a) 2D diamond RFN avalanche CCDFs")
    ax.legend(frameon=False, loc="lower left")
    ax.grid(alpha=0.25, which="both")

    # Panel (b): Cutoff scaling tpl_cutoff(L) and s_max(L)
    ax = axes[1]
    Ls = np.array([16, 24, 32, 48, 64], dtype=float)
    cuts = np.array([pl[str(int(L))]["best"]["tpl_cutoff"] for L in Ls])
    smax = np.array([pl[str(int(L))]["smax"] for L in Ls])
    # Only plot reasonable tpl_cutoff (<1e4)
    mask = cuts < 1e4
    ax.loglog(Ls[mask], cuts[mask], "s-", color="#e15759", lw=1.8, ms=6, label=r"Truncated-PL cutoff $s_c(L)$")
    ax.loglog(Ls, smax, "o--", color="#4e79a7", lw=1.5, ms=6, label=r"Observed $s_{\max}(L)$")
    # Power-law guide for s_c
    if mask.sum() >= 3:
        sl, ic = np.polyfit(np.log(Ls[mask]), np.log(cuts[mask]), 1)
        ax.loglog(Ls, np.exp(ic) * Ls ** sl, "k:", lw=1.3, label=rf"fit $s_c \propto L^{{{sl:.2f}}}$")
    ax.set_xticks([16, 24, 32, 48, 64])
    ax.xaxis.set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_xlabel("System size $L$")
    ax.set_ylabel("Cutoff / max avalanche size")
    ax.set_title("(b) Upper cutoff growth with $L$")
    ax.legend(frameon=False)
    ax.grid(alpha=0.25, which="both")

    # Panel (c): Integrated, early, and late tau(L)
    ax = axes[2]
    tau_all = [pl[str(int(L))]["best"]["tau"] for L in Ls]
    se_all = [pl[str(int(L))]["best"]["se"] for L in Ls]
    tau_e = [pl[str(int(L))]["early"]["tau"] for L in Ls]
    se_e = [pl[str(int(L))]["early"]["se"] for L in Ls]
    tau_l = [pl[str(int(L))]["late"]["tau"] for L in Ls]
    se_l = [pl[str(int(L))]["late"]["se"] for L in Ls]
    ax.errorbar(Ls, tau_all, yerr=se_all, fmt="o-", color="#222222", lw=1.8, capsize=3, label="Integrated (all non-final)")
    ax.errorbar(Ls, tau_e, yerr=se_e, fmt="^--", color="#4e79a7", lw=1.3, capsize=3, label=r"Early ($t/t_f < 0.5$)")
    ax.errorbar(Ls, tau_l, yerr=se_l, fmt="s--", color="#e15759", lw=1.3, capsize=3, label=r"Late ($t/t_f \geq 0.9$)")
    ax.axhline(2.75, color="gray", ls=":", lw=1.0, label=r"Classic 2D RFN $\tau\approx 2.75$")
    ax.set_xlabel("System size $L$")
    ax.set_ylabel(r"MLE exponent $\hat{\tau}$")
    ax.set_title("(c) Avalanche exponent by creep stage")
    ax.set_ylim(2.1, 3.15)
    ax.legend(frameon=False, loc="lower left")
    ax.grid(alpha=0.25)

    plt.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig1_avalanches_fss.png"))
    plt.close(fig)


def fig2_fss_predictability():
    Ls = [16, 24, 32, 48, 64]
    ds = {L: json.load(open(os.path.join(RES_DIR, f"fss_L{L}_hgb.json"))) for L in Ls}
    diag = json.load(open(os.path.join(RES_DIR, "diag_fss.json")))

    fig, axes = plt.subplots(1, 3, figsize=(13.8, 4.1))

    # Panel (a): dR2_log over BASE_LT vs L
    ax = axes[0]
    series = [
        ("MACRO_V_STAT", "MACRO_V_STAT (G, V)", "o-", "#111111"),
        ("HIST_NO_V", "HIST_NO_V (all bond hist.)", "s-", "#e15759"),
        ("AVAL_ONLY", "AVAL_ONLY (no n_broken/G)", "^-", "#f28e2b"),
        ("SPACE_ONLY", "SPACE_ONLY (no n_broken/G)", "D-", "#4e79a7"),
        ("COUNT", "COUNT (n_broken, n_ev)", "v--", "#59a14f"),
        ("TIMING", "TIMING (eta=0)", "x:", "#9c755f"),
    ]
    for key, label, fmt, col in series:
        y = [ds[L]["all_events"][key]["dR2_B"] for L in Ls]
        se = [ds[L]["all_events"][key]["dR2_B_se"] for L in Ls]
        ax.errorbar(Ls, y, yerr=se, fmt=fmt, color=col, lw=1.6, ms=5, capsize=2.5, label=label)
    ax.axhline(0.0, color="gray", lw=0.9, ls="--")
    ax.set_xlabel("System size $L$")
    ax.set_ylabel(r"Predictive gain $\Delta R^2_{\log}$ over BASE_LT")
    ax.set_title("(a) Gain over (load, $t$) baseline vs $L$")
    ax.set_xticks(Ls)
    ax.legend(frameon=False, loc="upper left", fontsize=7.6)
    ax.grid(alpha=0.25)

    # Panel (b): Paired incremental gain beyond COUNT and coordinate-shuffle control
    ax = axes[1]
    for key, label, fmt, col in [
        ("HIST_NO_V", "HIST_NO_V − COUNT", "s-", "#e15759"),
        ("AVAL", "AVAL − COUNT", "^-", "#f28e2b"),
        ("SPACE_ONLY", "SPACE_ONLY − COUNT", "D-", "#4e79a7"),
        ("COUNT+SPACE_NORM", "COUNT+SPACE_NORM − COUNT", "v--", "#59a14f"),
    ]:
        y = [ds[L]["all_events"][key]["dR2_C"] for L in Ls]
        se = [ds[L]["all_events"][key]["dR2_C_se"] for L in Ls]
        ax.errorbar(Ls, y, yerr=se, fmt=fmt, color=col, lw=1.6, ms=5, capsize=2.5, label=label)
    y_sh = [ds[L]["shuffle"]["SPACE_ONLY"].get("unshuf_minus_shuf",
            ds[L]["all_events"]["SPACE_ONLY"]["r2_log"] - ds[L]["shuffle"]["SPACE_ONLY"]["r2_log"]) for L in Ls]
    se_sh = [ds[L]["shuffle"]["SPACE_ONLY"].get("unshuf_minus_shuf_se", 0.0) for L in Ls]
    ax.errorbar(Ls, y_sh, yerr=se_sh, fmt="o:", color="#79706e", lw=1.4, ms=4.5, capsize=2.5, label="SPACE_ONLY − shuffled")
    ax.axhline(0.0, color="gray", lw=0.9, ls="--")
    ax.set_xlabel("System size $L$")
    ax.set_ylabel(r"Paired $\Delta R^2_{\log}$")
    ax.set_title("(b) Gain beyond COUNT & shuffle control")
    ax.set_xticks(Ls)
    ax.legend(frameon=False, loc="upper left", fontsize=7.4)
    ax.grid(alpha=0.25)

    # Panel (c): Single-feature scaling + Oracle ceiling at L=32,48,64
    ax = axes[2]
    L3 = [32, 48, 64]
    def get_single(L, fname):
        for fn, dr, _ in diag[str(L)]["top_single"]:
            if fn == fname:
                return dr
        return np.nan
    for fn, label, fmt, col in [
        ("G", "G (or log V/V0)", "o-", "#111111"),
        ("s_mean", "s_mean (running mean s)", "^-", "#e15759"),
        ("s_kg_gap", "s_kg_gap (Gini-Kolkata)", "s--", "#f28e2b"),
        ("cl_suscept", "cl_suscept (cluster susc.)", "D-", "#4e79a7"),
        ("n_broken", "n_broken (total count)", "v--", "#59a14f"),
    ]:
        ax.plot(L3, [get_single(L, fn) for L in L3], fmt, color=col, lw=1.7, ms=6, label=label)
    ax.set_xlabel("System size $L$")
    ax.set_ylabel(r"Single-feature $\Delta R^2_{\log}$ over BASE_LT")
    ax.set_title("(c) Single-feature scaling (L=32, 48, 64)")
    ax.set_xticks(L3)
    ax.legend(frameon=False, loc="center right", fontsize=7.8)
    ax.grid(alpha=0.25)

    plt.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig2_fss_predictability.png"))
    plt.close(fig)


def fig3_sweeps_controls():
    sw = json.load(open(os.path.join(RES_DIR, "sweeps_controls.json")))
    fig, axes = plt.subplots(2, 2, figsize=(11.2, 8.0))

    def plot_sweep(ax, keys, xvals, xlabel, title, logx=False):
        for fkey, label, fmt, col in [
            ("MACRO_V_STAT", "MACRO_V_STAT", "o-", "#111111"),
            ("HIST_NO_V", "HIST_NO_V", "s-", "#e15759"),
            ("AVAL_ONLY", "AVAL_ONLY", "^-", "#f28e2b"),
            ("SPACE_ONLY", "SPACE_ONLY", "D-", "#4e79a7"),
            ("COUNT", "COUNT", "v--", "#59a14f"),
            ("TIMING", "TIMING", "x:", "#9c755f"),
        ]:
            xs, ys = [], []
            for k, x in zip(keys, xvals):
                if k in sw and fkey in sw[k]["results"]:
                    xs.append(x)
                    ys.append(sw[k]["results"][fkey]["dR2_B"])
            if xs:
                ax.plot(xs, ys, fmt, color=col, lw=1.5, ms=5, label=label)
        if logx:
            ax.set_xscale("log")
        ax.axhline(0.0, color="gray", lw=0.8, ls="--")
        ax.set_xlabel(xlabel)
        ax.set_ylabel(r"$\Delta R^2_{\log}$ over BASE_LT")
        ax.set_title(title)
        ax.grid(alpha=0.25)

    plot_sweep(axes[0, 0],
               ["load_f0.60", "load_f0.70", "load_f0.80", "load_f0.85"],
               [0.60, 0.70, 0.80, 0.85],
               r"Load ratio $I / \langle I_p \rangle$",
               "(a) Load sweep (L=32, Weibull k=1, T=0.05)")
    axes[0, 0].legend(frameon=False, fontsize=7.6, ncol=2)

    plot_sweep(axes[0, 1],
               ["temp_T0.01", "temp_T0.02", "temp_T0.05", "temp_T0.10", "temp_T0.20"],
               [0.01, 0.02, 0.05, 0.10, 0.20],
               "Temperature $T$",
               "(b) Temperature sweep (L=32, Weibull k=1, f=0.85)", logx=True)

    plot_sweep(axes[1, 0],
               ["dis_wk0.5", "dis_wk1.0", "dis_wk2.0", "dis_wk4.0"],
               [0.5, 1.0, 2.0, 4.0],
               "Weibull shape $k$ (smaller = broader disorder)",
               "(c) Disorder sweep (L=32, T=0.05, f=0.85)", logx=True)

    # Panel (d): Mechanism controls bar chart (dR2_B for TIMING, AVAL_ONLY, HIST_NO_V, MACRO_V_STAT + rank persistence j=1)
    ax = axes[1, 1]
    ctrls = [
        ("load_f0.85", "RFN\nη=0"),
        ("ctrl_eta0.05", "RFN\nη=0.05"),
        ("ctrl_sampleIp", "RFN\nI/Ip=0.85"),
        ("dfbm_eta0", "DFBM\nη=0"),
        ("dfbm_eta0.05", "DFBM\nη=0.05"),
        ("ln1.5_L48", "LN(1.5)\nL=48"),
    ]
    ctrls = [(k, lbl) for k, lbl in ctrls if k in sw]
    x = np.arange(len(ctrls))
    w = 0.20
    for j, (fk, lbl, col) in enumerate([
        ("TIMING", "TIMING", "#9c755f"),
        ("AVAL_ONLY", "AVAL_ONLY", "#f28e2b"),
        ("HIST_NO_V", "HIST_NO_V", "#e15759"),
        ("MACRO_V_STAT", "MACRO_V_STAT", "#111111"),
    ]):
        vals = [sw[k]["results"][fk]["dR2_B"] for k, _ in ctrls]
        ax.bar(x + (j - 1.5) * w, vals, w, color=col, label=lbl)
    # Annotate rank persistence rho(t_1, t_f)
    for i, (k, _) in enumerate(ctrls):
        rp1 = sw[k]["rank_persistence"].get("1", {}).get("spearman_tf", 0.0)
        ymax = max(sw[k]["results"][fk]["dR2_B"] for fk in ["TIMING", "AVAL_ONLY", "HIST_NO_V", "MACRO_V_STAT"])
        ax.text(i, ymax + 0.025, rf"$\rho_1$={rp1:+.2f}", ha="center", va="bottom", fontsize=7.2)
    ax.axhline(0.0, color="gray", lw=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels([lbl for _, lbl in ctrls], fontsize=8.5)
    ax.set_ylabel(r"$\Delta R^2_{\log}$ over BASE_LT")
    ax.set_title(r"(d) Mechanism & literature controls (annotated $\rho(t_1, t_f)$)")
    ax.legend(frameon=False, fontsize=7.5, loc="upper left", ncol=2)
    ax.set_ylim(-0.06, 0.90)
    ax.grid(axis="y", alpha=0.25)

    plt.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig3_mechanisms_sweeps.png"))
    plt.close(fig)


def fig4_checkpoints_and_spring():
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.0))

    # Panel (a): Calendar-time checkpoint R2_log at L=64 (surviving samples t_f > t_q)
    d64 = json.load(open(os.path.join(RES_DIR, "fss_L64_hgb.json")))
    d32 = json.load(open(os.path.join(RES_DIR, "fss_L32_hgb.json")))
    ax = axes[0]
    qs = [float(q) for q in sorted(d64["checkpoints"].keys(), key=float)]
    for key, label, fmt, col in [
        ("MACRO_V", "MACRO_V (L=64)", "o-", "#111111"),
        ("HIST_NO_V", "HIST_NO_V (L=64)", "s-", "#e15759"),
        ("AVAL_ONLY", "AVAL_ONLY (L=64)", "^-", "#f28e2b"),
        ("COUNT", "COUNT (L=64)", "v--", "#59a14f"),
        ("TIMING", "TIMING (L=64)", "x:", "#9c755f"),
        ("BASE_LT", "BASE_LT (L=64)", ":", "#888888"),
    ]:
        ys = [d64["checkpoints"][str(q)]["metrics"][key]["r2_log"] for q in qs]
        ax.plot(qs, ys, fmt, color=col, lw=1.5, ms=5, label=label)
    ax.axhline(0.0, color="gray", lw=0.8, ls="--")
    ax.set_xlabel(r"Survival-time quantile $q$ (checkpoint $t_q$)")
    ax.set_ylabel(r"Out-of-sample $R^2_{\log}$")
    ax.set_title("(a) Surviving-sample checkpoints (L=64)")
    ax.legend(frameon=False, fontsize=7.1, loc="lower left", bbox_to_anchor=(0.0, 0.14), ncol=2)
    ax.grid(alpha=0.25)

    # Panel (b): Oracle ceiling decomposition with STRICTLY MATCHED hyperparameters (oracle_matched.json)
    om_path = os.path.join(RES_DIR, "oracle_matched.json")
    om = json.load(open(om_path)) if os.path.exists(om_path) else json.load(open(os.path.join(RES_DIR, "diag_fss.json")))
    ax = axes[1]
    L3 = np.array([32, 48, 64])
    x = np.arange(3); w = 0.19
    for j, (k, lbl, col) in enumerate([
        ("BASE_LT", "BASE_LT", "#bbbbbb"),
        ("HIST_NO_V", "HIST_NO_V", "#e15759"),
        ("MACRO_V", "MACRO_V", "#111111"),
        ("ORACLE_Ip_V_d", r"Oracle $(I_p,G,t)$", "#4e79a7"),
    ]):
        if os.path.exists(om_path):
            vals = [om[str(L)][k] for L in L3]
        else:
            vals = [om[str(L)]["oracle"].get(k, np.nan) for L in L3]
        ax.bar(x + (j - 1.5) * w, vals, w, color=col, label=lbl)
    ax.set_xticks(x); ax.set_xticklabels([f"L={L}" for L in L3])
    ax.set_ylabel(r"Out-of-sample $R^2_{\log}$")
    ax.set_title(r"(b) Predictability vs oracle $I_p$ ceiling (matched)")
    ax.legend(frameon=False, fontsize=7.8)
    ax.grid(axis="y", alpha=0.25)

    # Panel (c): Spring network comparison (if available) or Multi-load pooled benchmark
    ax = axes[2]
    sp_path = os.path.join(RES_DIR, "spring_summary.json")
    ml_path = os.path.join(RES_DIR, "multiload_L32.json")
    if os.path.exists(sp_path):
        sp = json.load(open(sp_path))
        items = [(k, sp[k]["results"]) for k in sp]
        keys = ["COUNT", "TIMING", "AVAL_ONLY", "SPACE_ONLY", "HIST_NO_V", "MACRO_V_STAT"]
        x = np.arange(len(keys))
        w = 0.8 / max(len(items), 1)
        cols = ["#4e79a7", "#e15759", "#59a14f"]
        for i, (nm, r) in enumerate(items):
            ax.bar(x + (i - (len(items)-1)/2)*w, [r[k]["dR2_B"] for k in keys], w, color=cols[i % 3], label=nm)
        ax.set_xticks(x); ax.set_xticklabels(["COUNT", "TIMING", "AVAL", "SPACE", "HIST", "K_eff"], fontsize=8.0, rotation=20)
        ax.set_ylabel(r"$\Delta R^2_{\log}$ over BASE_LT")
        ax.set_title("(c) 2D triangular spring network")
        ax.legend(frameon=False, fontsize=7.8)
        ax.grid(axis="y", alpha=0.25)
    elif os.path.exists(ml_path):
        ml = json.load(open(ml_path))["results"]
        keys = ["COUNT", "TIMING", "AVAL_ONLY", "SPACE_ONLY", "HIST_NO_V", "MACRO_V_STAT"]
        ax.bar(range(len(keys)), [ml[k]["dR2_B"] for k in keys], color="#4e79a7")
        ax.set_xticks(range(len(keys))); ax.set_xticklabels(["COUNT", "TIMING", "AVAL", "SPACE", "HIST", "G,V"], fontsize=8.5, rotation=20)
        ax.set_ylabel(r"$\Delta R^2_{\log}$ over BASE_LT")
        ax.set_title("(c) Multi-load pooled L=32 RFN")
        ax.grid(axis="y", alpha=0.25)

    plt.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig4_checkpoints_oracle_spring.png"))
    plt.close(fig)


if __name__ == "__main__":
    fig1_avalanches()
    fig2_fss_predictability()
    fig3_sweeps_controls()
    fig4_checkpoints_and_spring()
    print("Generated 4 figures in", OUT_DIR)
