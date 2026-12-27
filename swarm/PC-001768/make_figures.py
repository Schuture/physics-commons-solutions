#!/usr/bin/env python3
"""
Generate 4 publication-quality figures for PC-001768 from saved JSON outputs:
  figures/fig1_benchmarks.png   : XK16 Fig. 6 MTI->eMTI->FLR benchmark + oblique WHFI & QL check
  figures/fig2_overlap_map.png  : (beta_e, L_T/rho_e) overlap map + analytic beta^{1/4} scaling
  figures/fig3_coupling_2d.png  : 2D (k_par, k_y) maps (eMTI, WHFI, coupled) across +-k_par & k_par slice (ky=0.25)
  figures/fig4_ablation_ql.png  : 4-way ablations vs eps_q*beta_e, QL dq_par/dt, & core-strahl EM beta_e scaling
"""
from __future__ import annotations
import json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
FIGS = os.path.join(HERE, "figures")
os.makedirs(FIGS, exist_ok=True)


def fig1_benchmarks():
    e1 = json.load(open(os.path.join(DATA, "exp1_benchmarks.json")))
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.4))

    # Panel (a): Xu & Kunz Fig. 6 slice (k_par H = 5, beta_i = 1e4)
    ax = axes[0]
    xk = e1["xk16_fig6_slice"]
    ky_i = [r["ky_rho_i"] for r in xk]
    ax.plot(ky_i, [r["GK_wi"] for r in xk], "k-", lw=2.0, label="XK16 GK Eq. (103) Im")
    ax.plot(ky_i, [r["Full_wi"] for r in xk], "ro", ms=5, mfc="none", label="Full Vlasov Im")
    ax.plot(ky_i, [r["GK_wr"] for r in xk], "b--", lw=1.5, label="XK16 GK Re")
    ax.plot(ky_i, [r["Full_wr"] for r in xk], "c^", ms=4, mfc="none", label="Full Vlasov Re")
    sub = [r for r in xk if "UK_wi" in r]
    ax.plot([r["ky_rho_i"] for r in sub], [r["UK_wi"] for r in sub], "gs", ms=3.5, alpha=0.8, label="UK+closure Im")
    e112 = [r for r in xk if r["ky_rho_e"] >= 0.08 and r["ky_rho_e"] <= 0.7]
    ax.plot([r["ky_rho_i"] for r in e112], [r["Eq112_wi"] for r in e112], "m:", lw=1.8, label="XK16 Eq. (112)")
    ax.axhline(0, color="gray", lw=0.7)
    ax.set_xscale("log")
    ax.set_xlabel(r"$k_y \rho_i$  ($\rho_i/\rho_e = 42.85$)")
    ax.set_ylabel(r"$\omega / \sqrt{-g\,{\rm d}\ln T/{\rm d}z}$")
    ax.set_title(r"(a) XK16 Fig. 6 Benchmark ($\beta_i=10^4,\,k_\parallel H=5$)")
    ax.set_ylim(-3.2, 5.5)
    ax.legend(fontsize=7.2, loc="upper left", ncol=1)
    ax.grid(alpha=0.3)

    # Panel (b): Unstratified Krook WHFI marginal & growth scaling
    ax = axes[1]
    wh = e1["whfi_krook_scan"]
    for beta, col, mk in [(20.0, "tab:blue", "o"), (100.0, "tab:orange", "s"), (1000.0, "tab:green", "^")]:
        sub = [r for r in wh if r["beta_e"] == beta]
        ax.plot([r["eps_q_beta"] for r in sub], [r["wi_beta"] for r in sub],
                marker=mk, color=col, lw=1.8, label=r"$\beta_e=" + f"{int(beta)}" + r"$ ($v_{{\rm ph},\parallel}>0$)")
        ax.plot([r["eps_q_beta"] for r in sub], [r["wi_neg_kp"] * beta for r in sub],
                marker=mk, color=col, ls="--", mfc="none", alpha=0.6)
    ax.axhline(0, color="gray", lw=0.8)
    ax.set_xlabel(r"$\epsilon_q \beta_e$  ($q_\parallel/q_{\rm fs} = \frac{5}{4}\epsilon_q$)")
    ax.set_ylabel(r"$\beta_e \gamma_{\rm max} / \Omega_e$")
    ax.set_title(r"(b) WHFI Benchmark ($v_{{\rm ph},\parallel}>0$ solid, $<0$ dashed)")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)

    # Panel (c): Oblique WHFI spectrum (beta_e=100, eps_q=0.04)
    ax = axes[2]
    ob = e1["whfi_oblique_beta100"]
    th = [r["theta_deg"] for r in ob]
    ax.plot(th, [r["wi"] * 100 for r in ob], "bo-", lw=1.8, label=r"$\beta_e \gamma / \Omega_e$")
    ax2 = ax.twinx()
    ax2.plot(th, [r["P_RH_B"] for r in ob], "rs--", lw=1.4, label=r"$P_{\rm RH}(B)$")
    ax2.plot(th, [r["B_par_frac"] for r in ob], "g^:", lw=1.4, label=r"$|\delta B_\parallel|/|\delta B|$")
    ax.set_xlabel(r"Propagation angle $\theta$ (deg)")
    ax.set_ylabel(r"$\beta_e \gamma / \Omega_e$", color="b")
    ax2.set_ylabel("Polarization", color="r")
    ax.set_title(r"(c) Oblique WHFI ($\beta_e=100,\,\epsilon_q\beta_e=4$)")
    ax2.set_ylim(-0.1, 1.15)
    ax.grid(alpha=0.3)
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, fontsize=7.5, loc="center left")

    plt.tight_layout()
    plt.savefig(os.path.join(FIGS, "fig1_benchmarks.png"), dpi=150)
    plt.close(fig)


def fig2_overlap_map():
    e2 = json.load(open(os.path.join(DATA, "exp2_overlap_map.json")))
    betas = np.array(e2["betas"])
    LTs = np.array(e2["LTs"])
    nb, nl = len(betas), len(LTs)
    k_rat = np.full((nb, nl), np.nan)
    gw_rat = np.full((nb, nl), np.nan)
    enh = np.full((nb, nl), np.nan)
    for r in e2["grid"]:
        i = int(np.where(betas == r["beta_e"])[0][0])
        j = int(np.where(LTs == r["L_T"])[0][0])
        k_rat[i, j] = r["kp_emti_max_over_kp_whfi"]
        gw_rat[i, j] = r["gamma_emti_over_wr_whfi"]
        enh[i, j] = r["enh_ratio_same_k"]

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.5))
    X, Y = np.meshgrid(np.log10(LTs), np.log10(betas))

    def overlay_lines(ax):
        lt_line = np.geomspace(LTs[0], LTs[-1], 100)
        # sqrt(beta)/LT = 0.45 => beta = (0.45 LT)^2
        ax.plot(np.log10(lt_line), np.log10((0.45 * lt_line) ** 2), "w-", lw=1.8, label=r"$\sqrt{\beta_e}\rho_e/L_T=0.45$")
        # eta_HWI = beta/LT = 1 => beta = LT (Davies+26)
        ax.plot(np.log10(lt_line), np.log10(lt_line), "c--", lw=1.6, label=r"$\eta_{\rm HWI}=\beta_e\rho_e/L_T=1$")
        # Mark C1, C2, C3, U0
        for lbl, b, lt in [("C1", 40, 15), ("C2", 100, 25), ("C3", 1000, 80), ("U0", 100, 300)]:
            ax.plot(np.log10(lt), np.log10(b), "k*", ms=10, mec="y", mew=0.8)
            ax.text(np.log10(lt) + 0.04, np.log10(b) + 0.05, lbl, color="y", fontsize=8.5, weight="bold")
        ax.set_xlim(np.log10(LTs[0]), np.log10(LTs[-1]))
        ax.set_ylim(np.log10(betas[0]), np.log10(betas[-1]))
        ax.set_xlabel(r"$\log_{10}(L_T / \rho_e)$")
        ax.set_ylabel(r"$\log_{10}(\beta_e)$")

    # (a) log10(gamma_eMTI / omega_r_WHFI)
    ax = axes[0]
    im = ax.pcolormesh(X, Y, np.log10(np.clip(gw_rat, 1e-3, 1e3)), shading="auto", cmap="RdBu_r", vmin=-2, vmax=2)
    overlay_lines(ax)
    ax.contour(X, Y, gw_rat, levels=[1.0], colors=["lime"], linewidths=1.5)
    plt.colorbar(im, ax=ax, label=r"$\log_{10}(\gamma_{\rm eMTI}^* / \omega_{r,\rm WHFI}^*)$")
    ax.set_title(r"(a) Frequency Overlap ($\gamma_{\rm eMTI}^* / \omega_{r,\rm WHFI}^*$)")
    ax.legend(fontsize=7.2, loc="lower right")

    # (b) log10(gamma_coupled / max(gamma_eMTI, gamma_WHFI) globally)
    ax = axes[1]
    enh_g = np.full((nb, nl), np.nan)
    for r in e2["grid"]:
        i = int(np.where(betas == r["beta_e"])[0][0])
        j = int(np.where(LTs == r["L_T"])[0][0])
        enh_g[i, j] = r["enh_ratio_global"]
    im = ax.pcolormesh(X, Y, np.log10(np.clip(enh_g, 0.3, 10.0)), shading="auto", cmap="magma", vmin=-0.3, vmax=0.95)
    overlay_lines(ax)
    plt.colorbar(im, ax=ax, label=r"$\log_{10}[\gamma_{\rm coupled} / \max(\gamma_{\rm eMTI}^*,\gamma_{\rm WHFI}^*)]$")
    ax.set_title(r"(b) Global Enhancement Ratio ($\epsilon_q\beta_e = 2$)")

    # (c) Analytic scaling along sqrt(beta_e)/L_T = 0.5
    ax = axes[2]
    sc = e2["overlap_line_scaling"]
    bs = np.array([r["beta_e"] for r in sc])
    rat = np.array([r["gamma_emti_over_wr_whfi"] for r in sc])
    slope, intercept = np.polyfit(np.log(bs[1:]), np.log(rat[1:]), 1)
    ax.loglog(bs, rat, "bo-", lw=2.0, ms=6, label=r"Exact Vlasov $\gamma_{\rm eMTI}^*/\omega_{r,\rm WHFI}^*$")
    ax.loglog(bs, np.exp(intercept) * bs ** slope, "r--", lw=1.6, label=rf"Fit $\propto \beta_e^{{{slope:.2f}}}$")
    ax.loglog(bs, (rat[1] / bs[1]**0.25) * bs**0.25, "k:", lw=1.3, label=r"Ref $\propto \beta_e^{0.25}$")
    ax.set_xlabel(r"$\beta_e$  (along $\sqrt{\beta_e}\rho_e/L_T = 0.5$)")
    ax.set_ylabel(r"$\gamma_{\rm eMTI}^* / \omega_{r,\rm WHFI}^*$")
    ax.set_title(r"(c) Overlap-Line $\beta_e$ Scaling Test")
    ax.legend(fontsize=8)
    ax.grid(True, which="both", alpha=0.3)

    plt.tight_layout()
    plt.savefig(os.path.join(FIGS, "fig2_overlap_map.png"), dpi=150)
    plt.close(fig)


def fig3_coupling_2d():
    e3 = json.load(open(os.path.join(DATA, "exp3_coupling.json")))
    m = e3["maps_C2_eb2"]
    kp = np.array(m["kp"])
    ky = np.array(m["ky"])
    K_Y, K_P = np.meshgrid(ky, kp)

    def to_arr(x):
        return np.array([[np.nan if v is None else float(v) for v in row] for row in x])

    wi_e = to_arr(m["emti"]["wi"]) * 100
    wi_w = to_arr(m["whfi"]["wi"]) * 100
    wi_c = to_arr(m["coupled"]["wi"]) * 100

    vmax = np.nanpercentile(np.maximum(wi_c, 0), 99.5)
    cmap_v = plt.get_cmap("viridis").copy()
    cmap_v.set_bad(color="#e6e6e6")

    fig, axes = plt.subplots(2, 2, figsize=(11.5, 9.0))

    im = axes[0, 0].pcolormesh(K_Y, K_P, np.where(wi_e > 0, wi_e, np.nan), shading="auto", cmap=cmap_v, vmin=0, vmax=max(np.nanmax(wi_e), 0.1))
    axes[0, 0].axvline(0.8, color="w", ls=":", lw=1.2)
    plt.colorbar(im, ax=axes[0, 0], label=r"$\beta_e \gamma / \Omega_e$")
    axes[0, 0].set_title(r"(a) eMTI-only ($\beta_e=100,\,L_T=25,\,\epsilon_q=0$; own scale)")
    axes[0, 0].set_ylabel(r"$k_\parallel \rho_e$")

    im = axes[0, 1].pcolormesh(K_Y, K_P, np.where(wi_w > 0, wi_w, np.nan), shading="auto", cmap=cmap_v, vmin=0, vmax=max(np.nanmax(wi_w), 0.1))
    axes[0, 1].axvline(0.8, color="k", ls=":", lw=1.0, alpha=0.6)
    plt.colorbar(im, ax=axes[0, 1], label=r"$\beta_e \gamma / \Omega_e$")
    axes[0, 1].set_title(r"(b) WHFI-only ($\beta_e=100,\,L_T=\infty,\,\epsilon_q\beta_e=2$; own scale)")

    # (c) Coupled full map across k_par in [-0.95, +0.95], k_y in [0, 1.20]
    im = axes[1, 0].pcolormesh(K_Y, K_P, np.where(wi_c > 0, wi_c, np.nan), shading="auto", cmap=cmap_v, vmin=0, vmax=vmax)
    diff = wi_c - np.maximum(np.nan_to_num(wi_e, nan=0.0), np.nan_to_num(wi_w, nan=0.0))
    axes[1, 0].contour(K_Y, K_P, np.nan_to_num(diff, nan=0.0), levels=[0.08, 0.16], colors=["w"], linewidths=1.0, linestyles="--")
    axes[1, 0].axvline(0.8, color="cyan", ls=":", lw=1.3, label=r"$k_y\rho_e=0.8$ box edge")
    axes[1, 0].axhline(0.0, color="w", lw=0.6, alpha=0.5)
    axes[0, 0].axhline(0.0, color="k", lw=0.5, alpha=0.4)
    axes[0, 1].axhline(0.0, color="k", lw=0.5, alpha=0.4)
    plt.colorbar(im, ax=axes[1, 0], label=r"$\beta_e \gamma / \Omega_e$")
    axes[1, 0].set_title(r"(c) Coupled Full ($\beta_e=100,\,L_T=25,\,\epsilon_q\beta_e=2$)")
    axes[1, 0].set_xlabel(r"$k_y \rho_e$")
    axes[1, 0].set_ylabel(r"$k_\parallel \rho_e$")
    axes[1, 0].legend(fontsize=7.5, loc="upper right")

    # (d) k_par slice in [-0.85, +0.85] at C2 (k_y = 0.25)
    ax = axes[1, 1]
    sl = e3["slice_C2_ky025"]
    for key, col, lbl in [("eb_0.0", "k", r"eMTI-only ($\epsilon_q\beta_e=0$)"),
                          ("eb_1.0", "tab:blue", r"Coupled $\epsilon_q\beta_e=1$"),
                          ("eb_2.0", "tab:orange", r"Coupled $\epsilon_q\beta_e=2$"),
                          ("eb_4.0", "tab:red", r"Coupled $\epsilon_q\beta_e=4$")]:
        pts = sorted(sl[key], key=lambda x: x["kp"])
        if pts:
            ax.plot([x["kp"] for x in pts], [x["wi"] * 100 for x in pts], marker="o", ms=3.5, color=col, lw=1.7, label=lbl)
    for key, col, lbl in [("whfi_only_eb_2.0", "tab:orange", r"WHFI-only $\epsilon_q\beta_e=2$"),
                          ("whfi_only_eb_4.0", "tab:red", r"WHFI-only $\epsilon_q\beta_e=4$")]:
        pts_n = sorted([x for x in sl[key] if x["kp"] < 0], key=lambda x: x["kp"])
        pts_p = sorted([x for x in sl[key] if x["kp"] > 0], key=lambda x: x["kp"])
        if pts_n:
            ax.plot([x["kp"] for x in pts_n], [x["wi"] * 100 for x in pts_n], ls="--", color=col, lw=1.3, alpha=0.8, label=lbl)
        if pts_p:
            ax.plot([x["kp"] for x in pts_p], [x["wi"] * 100 for x in pts_p], ls="--", color=col, lw=1.3, alpha=0.8)
    ax.axvline(0, color="gray", lw=0.7)
    ax.axhline(0, color="gray", lw=0.7)
    ax.set_xlabel(r"$k_\parallel \rho_e$  (at fixed $k_y\rho_e = +0.25$)")
    ax.set_ylabel(r"$\beta_e \gamma / \Omega_e$")
    ax.set_title(r"(d) Fixed-$k_y$ Asymmetry ($k_\parallel<0 \Rightarrow v_{{\rm ph},x}>0,\,v_{{\rm ph},y}<0$)")
    ax.legend(fontsize=6.8, loc="upper center")
    ax.grid(alpha=0.3)

    plt.tight_layout()
    plt.savefig(os.path.join(FIGS, "fig3_coupling_2d.png"), dpi=150)
    plt.close(fig)


def fig4_ablation_ql():
    e3 = json.load(open(os.path.join(DATA, "exp3_coupling.json")))
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.4))

    # (a) 4-way ablation peak growth rate vs eps_q * beta_e at C2
    ax = axes[0]
    rows = e3["ablations"]["C2_b100_LT25"]
    eb = [r["eps_q_beta"] for r in rows]
    ax.plot(eb, [r["eMTI_only"]["wi"] * 100 for r in rows], "k:", lw=1.8, label="eMTI-only")
    ax.plot(eb, [r["WHFI_only"]["wi"] * 100 for r in rows], "b--", lw=1.8, label="WHFI-only")
    ax.plot(eb, [r["coupled_no_qgrad"]["wi"] * 100 for r in rows], "g^-", ms=5, lw=1.4, label="Coupled (no q-grad)")
    ax.plot(eb, [r["coupled_full"]["wi"] * 100 for r in rows], "ro-", ms=5, lw=1.8, label="Coupled (full Vlasov)")
    ax.set_xlabel(r"$\epsilon_q \beta_e$")
    ax.set_ylabel(r"$\beta_e \gamma_{\rm max} / \Omega_e$")
    ax.set_title(r"(a) C2 Fine-Grid Ablations ($|k_\parallel|,k_y\leq 0.8$; $k_y=0.8$ edge)")
    ax.legend(fontsize=7.5)
    ax.grid(alpha=0.3)

    # (b) QL heat-flux rate along k_par at C2 (ky=0.25, eb=2.0 vs eb=0.0)
    ax = axes[1]
    sl = e3["slice_C2_ky025"]
    for key, col, lbl, mk in [("eb_0.0", "k", r"eMTI-only ($\epsilon_q\beta_e=0$)", "s"),
                              ("eb_2.0", "tab:orange", r"Coupled ($\epsilon_q\beta_e=2$)", "o"),
                              ("eb_4.0", "tab:red", r"Coupled ($\epsilon_q\beta_e=4$)", "^")]:
        pts = sorted([x for x in sl[key] if "dq_par_dt" in x], key=lambda x: x["kp"])
        if pts:
            ax.plot([x["kp"] for x in pts], [x["dq_par_dt"] * 1e3 for x in pts],
                    marker=mk, ms=4, color=col, lw=1.7, label=lbl)
    ax.axhline(0, color="gray", lw=0.8)
    ax.axvline(0, color="gray", lw=0.7)
    ax.set_xlabel(r"$k_\parallel \rho_e$  (at $k_y\rho_e = 0.25$)")
    ax.set_ylabel(r"$\dot{q}_\parallel^{\rm QL}\ (\times 10^{-3})$")
    ax.set_title(r"(b) QL Heat-Flux Feedback ($k_y\rho_e=0.25$)")
    ax.legend(fontsize=7.5)
    ax.grid(alpha=0.3)

    # (c) Core-strahl vs Krook coupled high-beta_e EM scaling at (0.30, 0.50)
    ax = axes[2]
    cs = e3["core_strahl_coupling"]
    b_rows = [r for r in cs if r["label"] in (
        "CS_Ts2.0_us0.25_b1", "CS_Ts2.0_us0.25_b10", "CS_Ts2.0_us0.25_b40",
        "CS_Ts2.0_us0.25_strat", "CS_Ts2.0_us0.25_b400")]
    b_rows = sorted(b_rows, key=lambda r: r["beta_e"])
    ax.semilogx([r["beta_e"] for r in b_rows], [r["wi"] * 1e3 for r in b_rows],
                "ro-", lw=1.8, ms=6, label=r"Core-strahl ($T_s/T_c=2,\,u_s=0.25$)")
    cs_u = next(r for r in cs if r["label"] == "CS_Ts2.0_us0.25_unstr")
    ax.axhline(cs_u["wi"] * 1e3, color="tab:blue", ls="--", lw=1.3, label=r"CS unstratified ($L_T=\infty$)")
    km = next(r for r in cs if r["label"] == "Krook_match_full")
    ax.plot([100.0], [km["wi"] * 1e3], "gs", ms=7, label=r"Krook matched ($q/q_{\rm fs}=0.071$)")
    ax.axhline(0, color="gray", lw=0.8)
    ax.set_xlabel(r"$\beta_e$  (at $L_T=25,\,k_\parallel=0.30,\,k_y=0.50$)")
    ax.set_ylabel(r"$\gamma / \Omega_e\ (\times 10^{-3})$")
    ax.set_title(r"(c) High-$\beta_e$ EM Nature of CS-eMTI Coupling")
    ax.legend(fontsize=7.0, loc="upper left")
    ax.grid(alpha=0.3)

    plt.tight_layout()
    plt.savefig(os.path.join(FIGS, "fig4_ablation_ql.png"), dpi=150)
    plt.close(fig)


def main():
    fig1_benchmarks()
    fig2_overlap_map()
    fig3_coupling_2d()
    fig4_ablation_ql()
    print("Generated 4 figures in", FIGS)


if __name__ == "__main__":
    main()
