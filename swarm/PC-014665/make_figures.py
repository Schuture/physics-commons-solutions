"""
Generate 4 publication-grade figures for PC-014665 directly from saved results JSON/NPZ files.
"""
import json, math, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import brentq
import delineate as D

BASE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(BASE, "results")
DATA = os.path.join(BASE, "data")

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "legend.fontsize": 8.5,
    "figure.dpi": 150,
    "axes.spines.top": False,
    "axes.spines.right": False,
})

# -------- FIG 1: Exact analytical resolution limits + empirical disjoint-union collapse --------
def make_fig1():
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.3))

    # Panel A: Critical leakage ell*(K) on K-city ring
    Ks = np.logspace(1, 6, 80)
    def dL_sym(K, e):
        return D._xlog2x(0.5*e) - K*D._xlog2x(e/K) + 0.5*K*D._xlog2x((2+e)/K) - (D._xlog2x(e) - 2*K*D._xlog2x(e/K) + K*D._xlog2x((1+e)/K))
    def dL_ret(K, e):
        rt, rc = 2*e - 1.5*e*e, e - 0.5*e*e
        return (D._xlog2x(rc) - K*D._xlog2x(2*rc/K) + 0.5*K*D._xlog2x((2+2*rc)/K)) - (D._xlog2x(rt) - 2*K*D._xlog2x(rt/K) + K*D._xlog2x((1+rt)/K))
    def kl(x, y):
        return (0 if x<=0 else x*math.log(x/y)) + (0 if x>=1 else (1-x)*math.log((1-x)/(1-y)))
    def dS(K, e):
        return kl(1-0.5*e, 2/K) - kl(1-e, 1/K)
    eQ = 2.0 / Ks
    eL = [brentq(lambda x: dL_sym(K, x), 1e-7, 0.6) for K in Ks]
    eR = [brentq(lambda x: dL_ret(K, x), 1e-7, 0.5) for K in Ks]
    eS = [brentq(lambda x: dS(K, x), 1e-7, 0.6) for K in Ks]
    ax = axes[0]
    ax.plot(Ks, eS, label=r"$S_a$ (Asympt. Surprise)", lw=2.0, ls="--", color="#9467bd")
    ax.plot(Ks, eL, label=r"$L_{\mathrm{sym}}$ (1-step Map Eq.)", lw=2.2, color="#1f77b4")
    ax.plot(Ks, eR, label=r"$L_{\mathrm{ret}}$ (2-step Return-Trip)", lw=2.2, color="#d62728")
    ax.plot(Ks, eQ, label=r"$Q_{\mathrm{dir}}$ ($2/K$)", lw=2.2, color="#2ca02c")
    ax.axhspan(0.05, 0.15, color="#bbbbbb", alpha=0.22, label="Real city leakage (5–15%)")
    ax.set_xscale("log"); ax.set_ylim(0, 0.36)
    ax.set_xlabel(r"Number of cities $K$ on ring")
    ax.set_ylabel(r"Critical inter-city leakage $\ell^*(K)$")
    ax.set_title("A. Analytical Resolution Limits (merge above curve)")
    ax.legend(loc="upper right", frameon=False)
    ax.grid(alpha=0.25)

    # Panel B: Empirical K x Sweden 2019 (zero bridge) B_in_K / B_base
    ic = json.load(open(os.path.join(RES, "invariance_convergence.json")))
    du = ic["disjoint_union"]["copies_zero_bridge"]
    ax = axes[1]
    copy_ks = [1, 2, 4, 8]
    styles = [("Q_dir", "#2ca02c", "o", r"$Q_{\mathrm{dir}}$"),
              ("S_ao", "#9467bd", "s", r"$S_{a,\mathrm{off}}$"),
              ("L_sym", "#1f77b4", "^", r"$L_{\mathrm{sym}}$"),
              ("L_ret", "#d62728", "D", r"$L_{\mathrm{ret}}$"),
              ("CS_primary", "#ff7f0e", "v", r"$\mathrm{CS}_{\mathrm{prim}}$"),
              ("EU15_prim", "#7f7f7f", "P", r"EU-15%")]
    for mk, col, mrk, lbl in styles:
        ys = [1.0] + [du[str(k)][mk]["B_in_K"] / du[str(k)][mk]["B_base"] for k in [2, 4, 8]]
        ax.plot(copy_ks, ys, marker=mrk, lw=2.0, ms=6.5, color=col, label=lbl)
    ax.set_xticks(copy_ks); ax.set_ylim(0.18, 1.08)
    ax.set_xlabel(r"Number of disjoint Sweden 2019 copies $K$")
    ax.set_ylabel(r"Cluster count ratio $B_{\mathrm{in}\,K} / B_{1}$")
    ax.set_title(r"B. Disjoint-Copy Collapse ($K \times \mathrm{SE}_{2019}$, $\ell_{\mathrm{cross}}=0$)")
    ax.legend(loc="lower left", frameon=False, ncol=2)
    ax.grid(alpha=0.25)

    # Panel C: Heterogeneous SE + UK_INP + US concatenation AMI
    u3 = ic["disjoint_union"]["se_plus_uk_plus_us"]
    ax = axes[2]
    ms = ["Q_dir", "L_sym", "L_ret", "S_ao", "CS_primary", "EU15_prim"]
    lbls = [r"$Q_{\mathrm{dir}}$", r"$L_{\mathrm{sym}}$", r"$L_{\mathrm{ret}}$", r"$S_{a,\mathrm{off}}$", r"$\mathrm{CS}_{\mathrm{prim}}$", "EU-15%"]
    x = np.arange(len(ms)); w = 0.26
    ax.bar(x - w, [u3[m]["SE_AMI"] for m in ms], w, label="SE 2019 (5.1M)", color="#1f77b4")
    ax.bar(x,     [u3[m]["UK_AMI"] for m in ms], w, label="UK INP (15.1M)", color="#d62728")
    ax.bar(x + w, [u3[m]["US_AMI"] for m in ms], w, label="US 2020 (153.6M)", color="#2ca02c")
    ax.set_xticks(x); ax.set_xticklabels(lbls)
    ax.set_ylim(0, 1.08)
    ax.set_ylabel("AMI vs single-country partition")
    ax.set_title(r"C. Pooled Union ($\mathrm{SE} \sqcup \mathrm{UK}_{\mathrm{inp}} \sqcup \mathrm{US}$)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=3, frameon=False, fontsize=8)
    ax.grid(axis="y", alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(BASE, "fig1_resolution_limits.png"), bbox_inches="tight")
    plt.close(fig)

# -------- FIG 2: Cross-country cohesion-leakage & commensurability --------
def make_fig2():
    se = json.load(open(os.path.join(RES, "se_2019_metrics.json")))["metrics"]
    uk = json.load(open(os.path.join(RES, "uk_ltla_inp_metrics.json")))["metrics"]
    us = json.load(open(os.path.join(RES, "us_2020_metrics.json")))["metrics"]

    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.4))
    countries = [("SE 2019", se, "o"), ("UK LTLA (inp)", uk, "s"), ("US 2020", us, "^")]
    m_colors = {
        "Q_dir": ("#2ca02c", r"$Q_{\mathrm{dir}}$"),
        "L_ret": ("#d62728", r"$L_{\mathrm{ret}}$"),
        "L_sym": ("#1f77b4", r"$L_{\mathrm{sym}}$"),
        "S_ao": ("#9467bd", r"$S_{a,\mathrm{off}}$"),
        "S_a": ("#8c564b", r"$S_a$ (self)"),
        "CS_primary": ("#ff7f0e", r"$\mathrm{CS}_{\mathrm{prim}}$"),
        "EU15_prim": ("#7f7f7f", "EU-15%"),
        "Admin": ("#000000", "Admin"),
    }

    # Panel A: SC_off vs OECD CS (cohesion vs interaction)
    ax = axes[0]
    for cname, md, mrk in countries:
        for mk, (col, lbl) in m_colors.items():
            if mk not in md: continue
            ax.scatter(md[mk]["SC_off"], md[mk]["CS"], c=col, marker=mrk, s=75, edgecolors="white", lw=0.6, alpha=0.9)
    # Custom legends
    h_m = [plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=c, ms=8, label=l) for _, (c, l) in m_colors.items()]
    h_c = [plt.Line2D([0], [0], marker=mrk, color="k", ls="", ms=7, label=cn) for cn, _, mrk in countries]
    leg1 = ax.legend(handles=h_m, loc="upper left", frameon=False, ncol=2, fontsize=7.5)
    ax.add_artist(leg1)
    ax.legend(handles=h_c, loc="lower left", frameon=False, fontsize=7.5)
    ax.set_xlabel(r"Inter-unit self-containment $\mathrm{SC}_{\mathrm{off}}$")
    ax.set_ylabel(r"OECD Global Interaction Index $\mathrm{CS}$")
    ax.set_title("A. Cohesion vs. Inter-Unit Integration")
    ax.grid(alpha=0.25)

    # Panel B: Cross-country SC_p10 & Balance comparability across selected methods
    ax = axes[1]
    sel = ["Q_dir", "L_ret", "L_sym", "S_ao", "CS_primary", "EU15_prim"]
    slbl = [r"$Q_{\mathrm{dir}}$", r"$L_{\mathrm{ret}}$", r"$L_{\mathrm{sym}}$", r"$S_{a,\mathrm{off}}$", r"$\mathrm{CS}_{\mathrm{prim}}$", "EU-15%"]
    x = np.arange(len(sel)); w = 0.26
    ax.bar(x - w, [se[m]["SC_p10"] for m in sel], w, label="SE 2019", color="#1f77b4")
    ax.bar(x,     [uk[m]["SC_p10"] for m in sel], w, label="UK LTLA (inp)", color="#d62728")
    ax.bar(x + w, [us[m]["SC_p10"] for m in sel], w, label="US 2020", color="#2ca02c")
    ax.axhline(0.75, color="k", ls=":", lw=1.0, label="0.75 benchmark")
    ax.set_xticks(x); ax.set_xticklabels(slbl)
    ax.set_ylim(0.25, 1.05)
    ax.set_ylabel(r"10th-percentile unit self-containment $\mathrm{SC}_{p10}$")
    ax.set_title("B. Tail Self-Containment Across Countries")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=2, frameon=False, fontsize=7.8)
    ax.grid(axis="y", alpha=0.25)

    # Panel C: SC_unit across worker-size quartiles Q1 (towns) -> Q4 (metros) for L_ret
    ax = axes[2]
    q_cols = [("se_muni_2019.npz", False, "se_2019_parts.npz", "SE 2019 (B=90)", "#1f77b4", "o"),
              ("uk_ltla_2021.npz", True,  "uk_ltla_inp_parts.npz", "UK INP (B=55)", "#d62728", "s"),
              ("us_county_2020.npz", False, "us_2020_parts.npz", "US 2020 (B=747)", "#2ca02c", "^")]
    for dfn, inp, pfn, lbl, col, mrk in q_cols:
        dd = np.load(os.path.join(DATA, dfn), allow_pickle=True)
        ss, tt, ww = (dd["src_inp"], dd["dst_inp"], dd["w_inp"].astype(float)) if inp else (dd["src"], dd["dst"], dd["w"].astype(float))
        lab = np.load(os.path.join(RES, pfn))["L_ret"]
        Nk = len(dd["codes"]); B = int(lab.max()) + 1
        oc = np.bincount(lab, weights=np.bincount(ss, weights=ww, minlength=Nk), minlength=B)
        dc = np.bincount(lab, weights=np.bincount(tt, weights=ww, minlength=Nk), minlength=B)
        same = lab[ss] == lab[tt]
        wc = np.bincount(lab[ss[same]], weights=ww[same], minlength=B)
        scu = 2.0 * wc / (oc + dc)
        qs = np.quantile(oc, [0.25, 0.5, 0.75])
        masks = [oc <= qs[0], (oc > qs[0]) & (oc <= qs[1]), (oc > qs[1]) & (oc <= qs[2]), oc > qs[2]]
        xs = [np.median(oc[m]) for m in masks]
        meds = [np.median(scu[m]) for m in masks]
        p25 = [np.percentile(scu[m], 25) for m in masks]
        p75 = [np.percentile(scu[m], 75) for m in masks]
        ax.errorbar(xs, meds, yerr=[np.array(meds)-np.array(p25), np.array(p75)-np.array(meds)],
                    marker=mrk, lw=2.0, ms=7, capsize=3.5, color=col, label=lbl)
    ax.set_xscale("log"); ax.set_ylim(0.75, 1.0)
    ax.set_xlabel("Median cluster workforce (size quartiles Q1–Q4)")
    ax.set_ylabel(r"Unit self-containment $\mathrm{SC}_r$ (median & IQR)")
    ax.set_title(r"C. $L_{\mathrm{ret}}$ Town-to-Metro Commensurability")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=3, frameon=False, fontsize=8)
    ax.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(BASE, "fig2_cross_country_tradeoff.png"), bbox_inches="tight")
    plt.close(fig)

# -------- FIG 3: Urban scaling exponents, WFH impact, and SBM non-assortative collapse --------
def make_fig3():
    dd_diag = json.load(open(os.path.join(RES, "deep_diagnostics.json")))
    sbm = json.load(open(os.path.join(RES, "sbm_mdl_summary.json")))

    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.3))

    # Panel A: UK 2021 LTLA (in-person) GDP scaling beta (res vs wrk) + Bettencourt 7/6
    ax = axes[0]
    ms = ["Admin", "EU15_prim", "S_a", "CS_primary", "S_ao", "L_sym", "L_ret", "Q_dir"]
    lbls = ["Admin", "EU-15%", r"$S_a$", r"$\mathrm{CS}_{\mathrm{prim}}$", r"$S_{a,\mathrm{off}}$", r"$L_{\mathrm{sym}}$", r"$L_{\mathrm{ret}}$", r"$Q_{\mathrm{dir}}$"]
    uk_s = dd_diag["scaling_deep"]["uk_scaling_inp"]
    y = np.arange(len(ms))
    b_res = [uk_s[m]["res"]["beta"] for m in ms]
    lo = [uk_s[m]["res"]["beta"] - uk_s[m]["res"]["ci95_lo"] for m in ms]
    hi = [uk_s[m]["res"]["ci95_hi"] - uk_s[m]["res"]["beta"] for m in ms]
    b_wrk = [uk_s[m]["wrk"]["beta"] for m in ms]
    ax.errorbar(b_res, y - 0.14, xerr=[lo, hi], fmt="o", color="#d62728", capsize=3, ms=6.5, label=r"GDP ~ $o_c$ (res., 95% boot CI)")
    ax.scatter(b_wrk, y + 0.14, marker="s", color="#1f77b4", s=42, label=r"GDP ~ $d_c$ (workplace)")
    ax.axvline(1.0, color="#666666", ls=":", lw=1.0, label="Linear (1.0)")
    ax.axvline(7.0/6.0, color="#2ca02c", ls="--", lw=1.2, label="Bettencourt 7/6")
    ax.set_yticks(y); ax.set_yticklabels(lbls)
    ax.set_xlim(0.38, 1.52)
    ax.set_xlabel(r"Scaling exponent $\beta$ (UK 2021 GDP, in-person)")
    ax.set_title("A. UK Boundary Bias & Residence/Workplace Split")
    ax.legend(loc="upper left", frameon=False, fontsize=7.5)
    ax.grid(axis="x", alpha=0.25)

    # Panel B: US 2020 annual payroll & employment scaling beta (vs CZ2020)
    ax = axes[1]
    ms_u = ["Admin", "EU15_prim", "S_ao", "L_sym", "CS_primary", "L_ret", "CZ2020", "Q_dir"]
    lbls_u = ["Admin", "EU-15%", r"$S_{a,\mathrm{off}}$", r"$L_{\mathrm{sym}}$", r"$\mathrm{CS}_{\mathrm{prim}}$", r"$L_{\mathrm{ret}}$", "CZ2020", r"$Q_{\mathrm{dir}}$"]
    us_s = dd_diag["scaling_deep"]["us_scaling"]
    yu = np.arange(len(ms_u))
    ap_b = [us_s[m]["ap"]["res"]["beta"] for m in ms_u]
    ap_lo = [us_s[m]["ap"]["res"]["beta"] - us_s[m]["ap"]["res"]["ci95_lo"] for m in ms_u]
    ap_hi = [us_s[m]["ap"]["res"]["ci95_hi"] - us_s[m]["ap"]["res"]["beta"] for m in ms_u]
    em_b = [us_s[m]["emp"]["res"]["beta"] for m in ms_u]
    em_lo = [us_s[m]["emp"]["res"]["beta"] - us_s[m]["emp"]["res"]["ci95_lo"] for m in ms_u]
    em_hi = [us_s[m]["emp"]["res"]["ci95_hi"] - us_s[m]["emp"]["res"]["beta"] for m in ms_u]
    ax.errorbar(ap_b, yu - 0.14, xerr=[ap_lo, ap_hi], fmt="o", color="#d62728", capsize=3, ms=6.0, label="Payroll ~ $o_c$")
    ax.errorbar(em_b, yu + 0.14, xerr=[em_lo, em_hi], fmt="s", color="#1f77b4", capsize=3, ms=5.5, label="Jobs ~ $o_c$")
    ax.axvline(us_s["CZ2020"]["ap"]["res"]["beta"], color="#d62728", ls=":", lw=1.0, alpha=0.6)
    ax.axvline(us_s["CZ2020"]["emp"]["res"]["beta"], color="#1f77b4", ls=":", lw=1.0, alpha=0.6)
    ax.axvline(7.0/6.0, color="#2ca02c", ls="--", lw=1.1, label="7/6 = 1.167")
    ax.set_yticks(yu); ax.set_yticklabels(lbls_u)
    ax.set_xlabel(r"Scaling exponent $\beta$ (US 2020 CBP, 95% boot CI)")
    ax.set_title(r"B. US Scaling: $L_{\mathrm{ret}}$ Matches Official CZ2020")
    ax.legend(loc="upper right", frameon=False, fontsize=7.5)
    ax.grid(axis="x", alpha=0.25)

    # Panel C: WFH diagonal inflation (UK LTLA ALL vs IN-PERSON) & SBM MDL collapse
    ax = axes[2]
    wm_list = ["S_ao", "CS_primary", "Q_dir", "L_ret", "EU15_prim", "L_sym"]
    wlbls = [r"$S_{a,\mathrm{off}}$", r"$\mathrm{CS}_{\mathrm{prim}}$", r"$Q_{\mathrm{dir}}$", r"$L_{\mathrm{ret}}$", "EU-15%", r"$L_{\mathrm{sym}}$"]
    wfh = dd_diag["lret_off_wfh"]["wfh_ami_all_vs_inp"]
    ax.bar(np.arange(len(wm_list)), [wfh[m] for m in wm_list], color=["#9467bd","#ff7f0e","#2ca02c","#d62728","#7f7f7f","#1f77b4"])
    ax.set_xticks(np.arange(len(wm_list))); ax.set_xticklabels(wlbls)
    ax.set_ylim(0, 1.08)
    ax.set_ylabel("AMI (UK ALL incl. WFH vs IN-PERSON)")
    ax.set_title(r"C. Robustness to 45% WFH ($\sigma: 0.55 \to 0.76$)")
    for i, m in enumerate(wm_list):
        ax.text(i, wfh[m] + 0.025, f"{wfh[m]:.2f}", ha="center", va="bottom", fontsize=8.5)
    ax.grid(axis="y", alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(BASE, "fig3_scaling_and_wfh.png"), bbox_inches="tight")
    plt.close(fig)

# -------- FIG 4: SBM MDL non-assortative collapse, lambda-scaling, & convergence --------
def make_fig4():
    sbm = json.load(open(os.path.join(RES, "sbm_mdl_summary.json")))
    dd = json.load(open(os.path.join(RES, "deep_diagnostics.json")))
    ic = json.load(open(os.path.join(RES, "invariance_convergence.json")))

    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.3))

    # Panel A: Refined SBM MDL vs cohesive partitions on Sweden 2019 & UK LTLA INP
    ax = axes[0]
    cats = ["SE19\nQ_dir", "SE19\nRef W", "SE19\nRef MG", "UK\nS_ao", "UK\nRef W", "UK\nRef MG"]
    se_m = json.load(open(os.path.join(RES, "se_2019_metrics.json")))["metrics"]
    uk_m = json.load(open(os.path.join(RES, "uk_ltla_inp_metrics.json")))["metrics"]
    sc_offs = [se_m["Q_dir"]["SC_off"], sbm["se_2019"]["refined"]["weighted"]["eval"]["SC_off"],
               sbm["se_2019"]["refined"]["multigraph"]["eval"]["SC_off"],
               uk_m["S_ao"]["SC_off"], sbm["uk_ltla_inp"]["refined"]["weighted"]["eval"]["SC_off"],
               sbm["uk_ltla_inp"]["refined"]["multigraph"]["eval"]["SC_off"]]
    colors = ["#2ca02c", "#1f77b4", "#9467bd", "#2ca02c", "#1f77b4", "#9467bd"]
    ax.bar(np.arange(len(cats)), sc_offs, color=colors)
    for i, v in enumerate(sc_offs):
        ax.text(i, v + 0.02, f"{v:.2f}", ha="center", va="bottom", fontsize=8.5)
    ax.set_xticks(np.arange(len(cats))); ax.set_xticklabels(cats, fontsize=8.5)
    ax.set_ylim(0, 0.96)
    ax.set_ylabel(r"Inter-unit self-containment $\mathrm{SC}_{\mathrm{off}}$")
    ax.set_title("A. Unconstrained SBM MDL Lowers Cohesion")
    ax.grid(axis="y", alpha=0.25)

    # Panel B: Real-data SBM lambda-scaling (Sweden 2019: Q_dir - L_ret MDL)
    ax = axes[1]
    rows = dd["sbm_real_lambda"]
    lams = [r["lambda"] for r in rows]
    d_mg = [r["MG_Q_minus_Lret"] / 1e3 for r in rows]
    d_w = [r["W_Q_minus_Lret"] / 1e3 for r in rows]
    ax.plot(lams, d_mg, "o-", lw=2.2, color="#9467bd", label=r"$\Sigma^{\mathrm{MG}}(Q_{\mathrm{dir}})-\Sigma^{\mathrm{MG}}(L_{\mathrm{ret}})$")
    ax.plot(lams, d_w, "s-", lw=2.2, color="#1f77b4", label=r"$\Sigma^{\mathrm{W}}(Q_{\mathrm{dir}})-\Sigma^{\mathrm{W}}(L_{\mathrm{ret}})$")
    ax.axhline(0.0, color="k", ls="--", lw=1.0)
    ax.set_xscale("log")
    ax.set_xlabel(r"Flow multiplier $\lambda$ ($w_{ij} \mapsto \lambda w_{ij}$, SE 2019)")
    ax.set_ylabel(r"$\Delta \mathrm{MDL}$ (kbits; $<0$ favors $Q_{\mathrm{dir}}$)")
    ax.set_title(r"B. Non-Invariance of SBM MDL to $\lambda$")
    ax.legend(loc="lower left", frameon=False, fontsize=8)
    ax.grid(alpha=0.25)

    # Panel C: Subsampling stability (1%..50% of Sweden 2019 workers)
    ax = axes[2]
    sn = ic["seed_grid_temp_samp"]["sample_noise"]
    fr = [1, 5, 10, 50]
    for mk, col, mrk, lbl in [("Q_dir", "#2ca02c", "o", r"$Q_{\mathrm{dir}}$"),
                              ("L_ret", "#d62728", "D", r"$L_{\mathrm{ret}}$"),
                              ("L_sym", "#1f77b4", "^", r"$L_{\mathrm{sym}}$"),
                              ("S_ao", "#9467bd", "s", r"$S_{a,\mathrm{off}}$"),
                              ("CS_primary", "#ff7f0e", "v", r"$\mathrm{CS}_{\mathrm{prim}}$")]:
        ys = [sn[str(f/100.0)][mk]["AMI_mean"] for f in fr]
        ax.plot(fr, ys, marker=mrk, lw=2.0, ms=6.5, color=col, label=lbl)
    ax.set_xscale("log"); ax.set_xticks(fr); ax.set_xticklabels(["1%", "5%", "10%", "50%"])
    ax.set_ylim(0.80, 1.01)
    ax.set_xlabel("Binomial worker subsample fraction (Sweden 2019)")
    ax.set_ylabel("AMI vs full 100% census partition")
    ax.set_title("C. Finite-Sample Stability Convergence")
    ax.legend(loc="lower right", frameon=False, fontsize=8)
    ax.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(BASE, "fig4_sbm_lambda_and_stability.png"), bbox_inches="tight")
    plt.close(fig)

if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    print("Saved 4 figures to", BASE)
