#!/usr/bin/env python3
"""Generate publication-quality summary figures for PC-002273 from saved CSV tables."""
import csv, math, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
FIG = os.path.join(HERE, "figures")
os.makedirs(FIG, exist_ok=True)

plt.rcParams.update({
    "font.size": 10,
    "axes.labelsize": 11,
    "axes.titlesize": 11,
    "legend.fontsize": 8.5,
    "figure.dpi": 150,
    "savefig.bbox": "tight",
})

def read_csv(name):
    p = os.path.join(DATA, name)
    with open(p) as f:
        lines = [l for l in f if l.strip() and not l.startswith("#")]
    return list(csv.DictReader(lines))

def make_fig1():
    conv = read_csv("gr_conv.csv")
    bench = read_csv("gr_2601_bench.csv")
    sc = read_csv("gr_supercooled.csv")

    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.2))

    # (a) 4th-order fixed-grid convergence
    ax = axes[0]
    cr = [r for r in conv if r["tag"].startswith("c2601_N")]
    Ns = np.array([int(r["N"]) for r in cr], dtype=float)
    H2 = np.array([float(r["H2_end"]) for r in cr])
    ax.loglog(Ns, H2, "o-", color="#1f77b4", lw=2, ms=6, label=r"$\|\mathcal{H}\|_2$ at $t_{\rm end}$ (Eq. 51b)")
    H2r = np.array([float(r["H2_rel"]) for r in cr])
    ax.loglog(Ns, H2r, "s--", color="#2ca02c", lw=1.6, ms=5, label=r"$\|\mathcal{H}\|_2 / \|M'\|_2$")
    ref = H2[0] * (Ns / Ns[0])**(-4.0)
    ax.loglog(Ns, ref, ":", color="0.4", lw=1.5, label=r"$\propto N^{-4}$ (4th order)")
    ax.set_xlabel("Base grid points $N$")
    ax.set_ylabel("Hamiltonian constraint norm")
    ax.set_title("(a) 4th-order GR convergence")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(frameon=False)

    # (b) AMR refinement + slicing check
    ax = axes[1]
    for pref, lbl, col in [("amr_p05_r", r"AMR $\phi_T=0.05,\lambda=4$", "#d62728"),
                           ("amr_p10_r", r"AMR $\phi_T=0.10,\lambda=20$", "#1f77b4")]:
        ar = [r for r in conv if r["tag"].startswith(pref)]
        rr = [int(r["max_ref"]) for r in ar]
        ma = [float(r["M_AH"]) for r in ar]
        ax.plot(rr, ma, "o-", color=col, lw=2, ms=6, label=lbl)
    # Show 1+log slicing mass for p10
    sl = [r for r in conv if r["tag"].startswith("sl_sc_")]
    if sl:
        m_g0 = float([r for r in sl if r["tag"]=="sl_sc_g0"][0]["M_AH"])
        m_s05 = float([r for r in sl if r["tag"]=="sl_sc_s05"][0]["M_AH"])
        m_s10 = float([r for r in sl if r["tag"]=="sl_sc_s10"][0]["M_AH"])
        ax.axhline(m_s05, color="#9467bd", ls="--", lw=1.2, label=rf"$1+\log$ ($n=0.5$): $M_{{\rm AH}}={m_s05:.3f}$")
        ax.axhline(m_s10, color="#8c564b", ls=":", lw=1.4, label=rf"$1+\log$ ($n=1.0$): $M_{{\rm AH}}={m_s10:.3f}$")
    ax.set_xscale("log", base=2)
    ax.set_xticks([1, 2, 4, 8, 16, 32])
    ax.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax.set_xlabel("AMR max refinement factor")
    ax.set_ylabel(r"Apparent-horizon mass $M_{\rm AH}$ ($H_i^{-1}$)")
    ax.set_title("(b) AMR & slicing invariance")
    ax.grid(True, alpha=0.3)
    ax.legend(frameon=False, fontsize=7.8)

    # (c) Covariant Gamma_phi friction -> Type A -> Type B flip
    ax = axes[2]
    for pref, lbl, col in [("bg_v1e-05_g", r"2601.21878 $V_F=10^{-5}$ ($t_H/t_V=0.92$)", "#d62728"),
                           ("bg_v5e-05_g", r"2601.21878 $V_F=5\times10^{-5}$ ($2.05$)", "#1f77b4")]:
        rr = [r for r in bench if r["tag"].startswith(pref)]
        gp = np.array([float(r["Gamma_phi"]) for r in rr])
        mm = np.array([float(r["M_AH_MH"]) for r in rr])
        ot = [r["outcome"] for r in rr]
        ax.plot(gp, mm, "-", color=col, lw=1.6, alpha=0.7)
        for x, y, o in zip(gp, mm, ot):
            mk = "o" if o == "TypeB" else "^"
            ax.plot(x, y, mk, color=col, ms=7, mfc=(col if o=="TypeB" else "white"), mew=1.5)
        ax.plot([], [], "o-", color=col, label=lbl)
    # Supercooled alpha=10 r=0.80, 1.20
    for ri, col in [(0.80, "#2ca02c"), (1.20, "#ff7f0e")]:
        rr = [r for r in sc if r["tag"].startswith(f"scg_r{ri:.2f}_g") and r["outcome"] in ("TypeA","TypeB")]
        gp = np.array([float(r["Gamma_phi"]) for r in rr])
        mm = np.array([float(r["M_AH_MH"]) for r in rr])
        # plot on inset/scaled x? Use normalized x = Gamma_phi directly (supercooled goes 0..30)
        if ri == 1.20:
            ax.plot(gp/60.0, mm, "s--", color=col, lw=1.2, ms=4, alpha=0.85,
                    label=r"SC $\alpha=10,r_i=1.2$ ($\Gamma_\phi/60$)")
    ax.plot([], [], "^", color="0.3", mfc="white", mew=1.3, label="Type A (open) / Type B (filled)")
    ax.set_xlabel(r"Scalar-radiation damping $\Gamma_\phi / H_i$")
    ax.set_ylabel(r"$M_{\rm AH} / M_H(t_H)$")
    ax.set_title(r"(c) $\Gamma_\phi$-induced Type A $\to$ B flip")
    ax.grid(True, alpha=0.3)
    ax.legend(frameon=False, fontsize=7.5, loc="lower right")

    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig1_gr_convergence_and_gphi.png"))
    plt.close(fig)

def make_fig2():
    # parse blocks using raw lines and header names (robust against added columns)
    blocks = []
    cur_meta, cur_hdr, cur_rows = None, None, []
    with open(os.path.join(DATA, "mc_is_conv.csv")) as f:
        for line in f:
            line = line.strip()
            if not line: continue
            if line.startswith("# IS_SUMMARY"):
                if cur_meta: blocks.append((cur_meta, cur_hdr, cur_rows))
                kv = dict(tok.split("=") for tok in line.split()[2:] if "=" in tok)
                cur_meta = kv; cur_hdr = None; cur_rows = []
            elif line.startswith("beta_H"):
                cur_hdr = line.split(",")
            else:
                cur_rows.append(dict(zip(cur_hdr, line.split(","))))
    if cur_meta: blocks.append((cur_meta, cur_hdr, cur_rows))

    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.2))

    # (a) Octree IS convergence across M_loc and n_samp (normalized to st=0,1,2)
    ax = axes[0]
    labels = ["n=300\nM=41", "n=800\nM=41", "n=2400\nM=41", "n=800\nM=31", "n=800\nM=51", "n=800\nRpad=7"]
    x = np.arange(len(blocks))
    colors = ["#1f77b4", "#d62728", "#2ca02c"]
    for st in range(3):
        vals = np.array([float(b[2][st]["n_density"]) for b in blocks])
        errs = np.array([float(b[2][st]["n_se"]) for b in blocks])
        fiso = np.array([float(b[2][st]["f_isol"]) for b in blocks])
        ref = vals[2] / fiso[2]  # normalized to n=2400 isolated
        ax.errorbar(x + (st-1)*0.12, (vals/fiso)/ref, yerr=(errs/fiso)/ref,
                    fmt="o", color=colors[st], capsize=3, label=f"Stratum {st} ($n/f_{{\\rm isol}}$)")
    ax.axhline(1.0, color="0.4", ls="--", lw=1)
    ax.set_xticks(x); ax.set_xticklabels(labels, fontsize=7.5)
    ax.set_ylabel("Density / ($n=2400$ baseline)")
    ax.set_title(r"(a) Octree Palm MC convergence ($\beta/H_V=3$)")
    ax.set_ylim(0.65, 1.35)
    ax.grid(True, axis="y", alpha=0.3)
    ax.legend(frameon=False, fontsize=8)

    # (b) R_eq_pH vs R_in_pH
    ax = axes[1]
    for tag, col, lbl in [("b2.5_a100_Is4.6", "#1f77b4", r"$\beta/H_V=2.5$"),
                          ("b3.0_a100_Is4.6", "#d62728", r"$\beta/H_V=3.0$"),
                          ("b5.0_a100_Is4.6", "#2ca02c", r"$\beta/H_V=5.0$")]:
        p = os.path.join(DATA, f"mc_islands_{tag}.csv")
        if not os.path.exists(p): continue
        rs = read_csv(f"mc_islands_{tag}.csv")
        step = max(1, len(rs)//300)
        rin = np.array([float(r["R_in_pH"]) for r in rs[::step]])
        req = np.array([float(r["R_eq_pH"]) for r in rs[::step]])
        ax.scatter(rin, req, s=9, alpha=0.45, color=col, label=lbl, edgecolors="none")
    xx = np.linspace(0, 1.15, 50)
    ax.plot(xx, xx, "k:", lw=1.2, label=r"$R_{\rm eq}=R_{\rm in}$ (sphere)")
    ax.plot(xx, 2.0*xx, "k--", lw=1.0, alpha=0.6, label=r"$R_{\rm eq}=2 R_{\rm in}$")
    ax.set_xlabel(r"Inscribed radius $H_s R_{\rm in}$")
    ax.set_ylabel(r"Volume-equivalent radius $H_s R_{\rm eq}$")
    ax.set_title("(b) Multi-bubble cavity elongation (with conversion)")
    ax.grid(True, alpha=0.3)
    ax.legend(frameon=False, fontsize=8, loc="upper left")

    # (c) Axis ratio c/a vs R_in_pH
    ax = axes[2]
    for tag, col, lbl in [("b2.5_a100_Is4.6", "#1f77b4", r"$\beta/H_V=2.5$"),
                          ("b3.0_a100_Is4.6", "#d62728", r"$\beta/H_V=3.0$"),
                          ("b5.0_a100_Is4.6", "#2ca02c", r"$\beta/H_V=5.0$")]:
        p = os.path.join(DATA, f"mc_scan_{tag}.csv")
        if not os.path.exists(p): continue
        rs = read_csv(f"mc_scan_{tag}.csv")
        valid = [r for r in rs if float(r.get("log10_n_density", -9999)) > -9000 or float(r["n_density"]) > 0]
        rmid = [0.5*(float(r["R_in_lo"])+float(r["R_in_hi"]))*float(r["a_s"])*float(r["H_s"]) for r in valid]
        ca = [float(r["mean_ca"]) for r in valid]
        ax.plot(rmid, ca, "o-", color=col, lw=1.8, ms=5, label=lbl)
    ax.axhline(0.5, color="0.4", ls="--", lw=1.2, label=r"$c/a=0.5$ filter")
    ax.axhline(0.7, color="0.4", ls=":", lw=1.2, label=r"$c/a=0.7$ filter")
    ax.set_xlabel(r"Stratum-center $H_s R_{\rm in}$")
    ax.set_ylabel(r"Weighted mean axis ratio $\langle c/a\rangle$")
    ax.set_title("(c) Non-sphericity vs patch size")
    ax.set_ylim(0.25, 0.85)
    ax.grid(True, alpha=0.3)
    ax.legend(frameon=False, fontsize=8, loc="lower right")

    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig2_mc_geometry_and_conv.png"))
    plt.close(fig)

def make_fig3():
    summ = read_csv("fpbh_summary.csv")
    spec = read_csv("fpbh_spectra.csv")

    fig, axes = plt.subplots(1, 2, figsize=(13.6, 4.6))

    # (a) Differential mass function d beta_ref / d ln M (optimistic R_eq prescription)
    ax = axes[0]
    tags = ["b2.0_a100_Is4.6", "b2.5_a100_Is4.6", "b3.0_a100_Is4.6", "b4.0_a100_Is4.6", "b5.0_a100_Is4.6"]
    # Include only voxel-resolved runs in fig3
    valid_tags = [r["mc_tag"] for r in summ if r["variant"]=="alpha_base" and r["mc_tag"] in tags and r["valid_grid"]=="yes"]
    valid_tags = sorted(set(valid_tags), key=lambda t: float(t.split("_")[0][1:]))
    cmap = plt.cm.viridis(np.linspace(0.08, 0.88, max(1, len(valid_tags))))
    for tag, col in zip(valid_tags, cmap):
        rr = [r for r in spec if r["mc_tag"] == tag]
        if not rr: continue
        lm = np.array([float(r["log10_M_over_MHs"]) for r in rr])
        lb = np.array([float(r["log10_beta_ref_dlnM"]) for r in rr])
        bh = float(rr[0]["beta_H"])
        ok = np.isfinite(lb) & (lb > -30)
        if np.any(ok):
            lbl = rf"$\beta/H_V={bh:.1f}$" + (" ($R_{{\\rm pad}}=8, M=51$)" if bh==5.0 else "")
            ax.plot(lm[ok], lb[ok], "o-", color=col, lw=2.0, ms=4.5, label=lbl)
    ax.axhline(math.log10(5.8315e-10 / 1e6 * math.sqrt(10)), color="k", ls="--", lw=1.1,
               label=r"$f_{\rm PBH}=1$ ($T_{\rm reh}=10^6$ GeV)")
    ax.set_xlabel(r"$\log_{10}(M_{\rm PBH} / M_{H,s})$")
    ax.set_ylabel(r"$\log_{10}\!\left(d\beta_{\rm ref}/d\ln M\right)$ at $t_{\rm ref}=10\,t_s$")
    ax.set_title(r"(a) PBH mass spectra (optimistic $R_{\rm eq}$ prescription)")
    ax.set_ylim(-26, 0.5)
    ax.grid(True, alpha=0.3)
    ax.legend(frameon=True, facecolor="white", framealpha=0.9, edgecolor="0.85", fontsize=8)

    # (b) Total beta_s vs beta/H_V: spherical-mapping range & literature
    ax = axes[1]
    base = [r for r in summ if r["variant"]=="alpha_base" and r["mc_tag"] in valid_tags]
    base.sort(key=lambda r: float(r["beta_H"]))
    bh = np.array([float(r["beta_H"]) for r in base])
    def plot_col(key, lbl, fmt, col, lw=1.7):
        y = np.array([float(r[key]) for r in base])
        ok = np.isfinite(y) & (y > -900)
        if np.any(ok):
            ax.plot(bh[ok], y[ok], fmt, color=col, lw=lw, ms=5.5, label=lbl)
    plot_col("log10_beta_s_all", r"Optimistic $R_{\rm eq}$ + $P_{\rm surv}$", "o-", "#1f77b4", 2.2)
    plot_col("log10_beta_s_noPsurv", r"$R_{\rm eq}$, no $P_{\rm surv}$", "s--", "#17becf", 1.3)
    plot_col("log10_beta_s_ca05", r"$c/a \geq 0.5$ filter", "d--", "#2ca02c", 1.6)
    plot_col("log10_beta_s_ca07", r"$c/a \geq 0.7$ filter (rare tail)", "x--", "#8c564b", 1.4)
    plot_col("log10_beta_s_Rin", r"Conservative $R_{\rm in}$ + $P_{\rm surv}$", "P-.", "#9467bd", 1.9)
    plot_col("log10_hashino_Ip", "Hashino 2501.11040 ($I_p=0.34$)", "--", "0.2", 1.3)
    y_lo = np.array([float(r["log10_FGJ_040"]) for r in base])
    y_hi = np.array([float(r["log10_FGJ_067"]) for r in base])
    ax.fill_between(bh, y_hi, y_lo, color="0.6", alpha=0.25, label="FGJ-inspired heuristic proxy")
    h_is_vals = [float(r["log10_hashino_Is"]) for r in base]
    ax.text(0.03, 0.04,
            rf"Note: Hashino ($I_s=4.6$) lies below frame ({h_is_vals[0]:.0f} to {h_is_vals[-1]:.0f})",
            transform=ax.transAxes, fontsize=7.6, color="0.3",
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="0.8", alpha=0.9))
    ax.set_xlabel(r"$\beta / H_V$")
    ax.set_ylabel(r"$\log_{10}\,\beta_s$ (at $t_s$, $I_s=4.6$)")
    ax.set_title(r"(b) $R_{\rm eq}$–$R_{\rm in}$ spherical-mapping range vs literature")
    ax.set_xlim(min(bh)-0.15, max(bh)+0.15)
    ax.set_ylim(-95, 2)
    ax.grid(True, alpha=0.3)
    ax.legend(frameon=True, facecolor="white", framealpha=0.95, edgecolor="0.85", fontsize=7.6,
              loc="center left", bbox_to_anchor=(1.02, 0.5))

    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig3_fpbh_mass_function.png"))
    plt.close(fig)

def make_fig4():
    """Origin constraint audit (original vs upgraded solver) and stopping-time-independent dispersal."""
    tr_path = os.path.join(DATA, "gr_dispersal_trace.csv")
    if not os.path.exists(tr_path):
        return
    rows = read_csv("gr_dispersal_trace.csv")
    by_tag = {}
    for r in rows:
        by_tag.setdefault(r["tag"], []).append(r)

    def get_xy(tag, ycol):
        rr = by_tag.get(tag, [])
        t = np.array([float(x["t"]) for x in rr])
        y = np.array([float(x[ycol]) for x in rr])
        return t, y

    fig, axes = plt.subplots(1, 2, figsize=(13.2, 4.4))

    # (a) Origin metric-constraint residual |R' - B*Gamma|/B (r < 0.04)
    ax = axes[0]
    for tag, lbl, col, ls, lw, star in [
        ("orig_r25_3k",   r"Original FV ($r_i=0.25, N=3000$; spurious AH $t=4.32$)", "#d62728", "-",  2.0, True),
        ("orig_r20_3k",   r"Original FV ($r_i=0.20, N=3000$; spurious AH $t=5.81$)", "#ff7f0e", "-",  1.8, True),
        ("sc_a100_r0.25", r"Upgraded FD+$\mathcal{C}_2$ ($r_i=0.25, N=3000$)",       "#1f77b4", "-",  1.9, False),
        ("c6k_a100_r0.25",r"Upgraded FD+$\mathcal{C}_2$ ($r_i=0.25, N=6000$)",       "#17becf", "--", 1.7, False),
        ("amr2_a100_r0.25",r"Upgraded FD+$\mathcal{C}_2$ ($r_i=0.25$, AMR $2\times$)", "#9467bd", ":", 1.8, False),
        ("d_a100g05_r0.25",r"Upgraded + $\Gamma_\phi=0.5$ ($r_i=0.25$, auto-exit)",  "#2ca02c", "-.", 1.8, False),
    ]:
        t, y = get_xy(tag, "max_C1_orig")
        if len(t) == 0: continue
        ax.semilogy(t, np.maximum(y, 1e-8), ls=ls, color=col, lw=lw, label=lbl)
        if star:
            ax.plot(t[-1], max(y[-1], 1e-8), "*", color=col, ms=11, mec="k", mew=0.6, zorder=6)
        elif tag == "d_a100g05_r0.25":
            ax.plot(t[-1], max(y[-1], 1e-8), "s", color=col, ms=6.5, mec="k", mew=0.6, zorder=6)
    ax.axhline(1.0, color="0.35", ls="--", lw=1.0, label=r"$|R'-B\Gamma|/B = 1$ (shell-crossing)")
    ax.set_xlabel(r"Coordinate time $t$ ($H_i^{-1}$)")
    ax.set_ylabel(r"$\max_{r<0.04}\,|R' - B\Gamma|/B$")
    ax.set_title(r"(a) Origin constraint audit ($\alpha_{\rm sc}=100$)")
    ax.set_xlim(0.4, 15.5)
    ax.set_ylim(1e-7, 1e2)
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(frameon=True, facecolor="white", framealpha=0.92, edgecolor="0.85", fontsize=7.6, loc="lower right")

    # (b) Monotonic decay of local excess compactness max_{r<2} (2 delta M / R)
    ax = axes[1]
    for tag, lbl, col, ls, lw, end_mk in [
        ("sc_a100_r0.30",   r"$r_i=0.30$ ($N=3000$, $t=20$)",          "#d62728", "-",  2.0, None),
        ("c6k_a100_r0.30",  r"$r_i=0.30$ ($N=6000$, $t=8$)",           "#ff9896", "--", 1.7, None),
        ("sc_a100_r0.25",   r"$r_i=0.25$ ($N=3000$, $t=20$)",          "#1f77b4", "-",  2.0, None),
        ("c6k_a100_r0.25",  r"$r_i=0.25$ ($N=6000$, $t=8$)",           "#17becf", "--", 1.6, None),
        ("amr2_a100_r0.25", r"$r_i=0.25$ (AMR $2\times$, $t=12$)",     "#9467bd", ":",  1.8, None),
        ("sc_a100_r0.20",   r"$r_i=0.20$ ($N=3000$, $t=20$)",          "#2ca02c", "-",  1.8, None),
        ("sc_a100_r0.15",   r"$r_i=0.15$ ($N=3000$, $t=15$)",          "#8c564b", "-",  1.5, None),
        ("d_a100g05_r0.30", r"$r_i=0.30$, $\Gamma_\phi=0.5$ (exit $t=4.10$)", "#e377c2", "-.", 1.7, "s"),
        ("d_a100g05_r0.25", r"$r_i=0.25$, $\Gamma_\phi=0.5$ (exit $t=5.13$)", "#bcbd22", "-.", 1.7, "s"),
    ]:
        t, y = get_xy(tag, "max_Cexc")
        if len(t) == 0: continue
        ax.semilogy(t, np.maximum(y, 1e-4), ls=ls, color=col, lw=lw, label=lbl)
        if end_mk:
            ax.plot(t[-1], max(y[-1], 1e-4), end_mk, color=col, ms=6.5, mec="k", mew=0.6, zorder=6)
    ax.axhline(1.0, color="k", ls="--", lw=1.1, label=r"$2\delta M/R = 1$ (AH threshold)")
    ax.set_xlabel(r"Coordinate time $t$ ($H_i^{-1}$)")
    ax.set_ylabel(r"Peak local excess compactness $\max_{r<2}\,(2\delta M/R)$")
    ax.set_title(r"(b) Stopping-time-independent dispersal ($\alpha_{\rm sc}=100, r_i\leq 0.30$)")
    ax.set_xlim(0.4, 20.5)
    ax.set_ylim(5e-3, 1.5)
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(frameon=True, facecolor="white", framealpha=0.92, edgecolor="0.85", fontsize=7.3,
              loc="upper right", ncol=1)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig4_origin_audit_and_dispersal.png"))
    plt.close(fig)

if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    print("Generated figures in", FIG)
