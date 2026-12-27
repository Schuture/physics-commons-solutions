"""Generate 3 publication-quality diagnostic figures for PC-015697 from compact
JSON data in data/."""
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
OUT = os.path.dirname(os.path.abspath(__file__))

plt.rcParams.update({
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 10,
    "legend.fontsize": 7.8,
    "figure.dpi": 160,
    "savefig.bbox": "tight",
})


def load(name):
    with open(os.path.join(DATA, name)) as f:
        return json.load(f)


def fig1_spectra_and_damping():
    d20 = load("dns_pilot_N64_Om20_aS1.json")
    d96 = load("dns_N96_Om20_aS1.json")
    allc = load("all_dns_closure_comparison.json")
    cl = load("closed_suite_results.json")

    m20 = allc["dns_pilot_N64_Om20_aS1.json"]["models"]
    c20 = cl["cases"]["Om20_aS1"]["closures"]
    kp = np.arange(1, 22)
    eps = d20["eps_inj"]

    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.1))

    # Panel (a): T_{W->2D}(k_perp) at Om=20, aS=1
    ax = axes[0]
    ax.axhline(0, color="k", lw=0.6, alpha=0.4)
    ax.plot(kp, np.array(d20["TW2D_k"][1:22]) / eps, "ko-", ms=4, lw=1.8, label="DNS N=64³")
    ax.plot(kp, np.array(d96["TW2D_k"][1:22]) / d96["eps_inj"], "k^--", ms=3.5, lw=1.0, alpha=0.7, label="DNS N=96³")
    ax.plot(kp, np.array(m20["EROT sum"]["T_2D"]) / eps, "C0-", lw=1.7, label="Stage-1 [DNS_S] EROT sum")
    ax.plot(kp, np.array(m20["EDQ sum"]["T_2D"]) / eps, "C2--", lw=1.3, label="Stage-1 [DNS_S] EDQ sum")
    ax.plot(kp, np.array(c20["EROT sum"]["TW2D_k"][1:22]), "C3-.", lw=1.6, label="Closed EROT sum (0 DNS)")
    ax.plot(kp, np.array(m20["SWP gau sum"]["T_2D"]) / eps, "C1:", lw=1.5, label="Stage-1 [DNS_S] SWP gau")
    ax.plot(kp, np.array(m20["exact_res"]["T_2D"]) / eps, color="0.5", lw=1.2, label="Exact res (Γ=10⁻³)")
    ax.axvspan(7.5, 8.5, color="0.88", alpha=0.6, label=r"Forcing $k_f=8$")
    ax.set_xlim(1, 18)
    ax.set_xlabel(r"$k_\perp$")
    ax.set_ylabel(r"$T_{W\to 2D}(k_\perp) / \varepsilon$")
    ax.set_title(r"(a) Receiving spectrum ($\Omega=20, \mathrm{Ro}=0.10, \alpha_S=1$)")
    ax.legend(loc="upper right", frameon=True)
    ax.grid(alpha=0.25)

    # Panel (b): Homochiral vs heterochiral & negative eddy viscosity nu_2D
    ax = axes[1]
    ax.axhline(0, color="k", lw=0.6, alpha=0.4)
    ax.plot(kp, np.array(d20["TW2D_ho_k"][1:22]) / eps, "C0o-", ms=3.5, lw=1.5, label=r"$T_{W\to 2D}^{\mathrm{ho}}$ (DNS)")
    ax.plot(kp, np.array(d20["TW2D_he_k"][1:22]) / eps, "C0s--", ms=3.0, lw=1.2, label=r"$T_{W\to 2D}^{\mathrm{he}}$ (DNS)")
    ax.plot(kp, np.array(d20["TWw_ho_k"][1:22]) / eps, "C3o-", ms=3.0, lw=1.2, alpha=0.85, label=r"$T_{W\to w}^{\mathrm{ho}}$ (DNS)")
    ax.plot(kp, np.array(d20["TWw_he_k"][1:22]) / eps, "C3s--", ms=3.5, lw=1.5, label=r"$T_{W\to w}^{\mathrm{he}}$ (DNS)")
    ax2 = ax.twinx()
    ax2.plot(kp, np.array(m20["EROT sum"]["nu_2D"]), color="purple", lw=1.4, ls="-.", label=r"$\nu_{2D}^{\mathrm{EROT}}(k_\perp)$")
    ax2.axhline(0, color="purple", lw=0.5, ls=":", alpha=0.5)
    ax2.set_ylabel(r"$\nu_{2D}(k_\perp)$", color="purple")
    ax2.tick_params(axis="y", labelcolor="purple")
    ax.set_xlim(1, 18)
    ax.set_xlabel(r"$k_\perp$")
    ax.set_ylabel(r"Helical transfer $/ \varepsilon$")
    ax.set_title(r"(b) Helical split & negative $\nu_{2D}$ ($\Omega=20, \alpha_S=1$)")
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="lower right", frameon=True, fontsize=7.0)
    ax.grid(alpha=0.25)

    # Panel (c): Slow-mode damping sweep alpha_S = 0.5, 1, 2, 4 at Ro=0.10
    ax = axes[2]
    tags = ["dns_N64_Om20_aS0p5.json", "dns_pilot_N64_Om20_aS1.json", "dns_N64_Om20_aS2.json", "dns_N64_Om20_aS4.json"]
    ctags = ["Om20_aS0p5", "Om20_aS1", "Om20_aS2", "Om20_aS4"]
    aS = np.array([0.5, 1.0, 2.0, 4.0])
    d_p2 = [allc[t]["DNS"]["P2D"] for t in tags]
    d_pw = [allc[t]["DNS"]["Pw"] for t in tags]
    s1_p2 = [allc[t]["models"]["EROT sum"]["P2D_e"] for t in tags]
    s1_pw = [allc[t]["models"]["EROT sum"]["Pw_e"] for t in tags]
    c_p2 = [cl["cases"][c]["closures"]["EROT sum"]["P_W2D"] for c in ctags[1:]]
    c_pw = [cl["cases"][c]["closures"]["EROT sum"]["P_Ww"] for c in ctags[1:]]
    ax.plot(aS, d_p2, "C0o-", ms=5.5, lw=1.8, label=r"$P_{W\to 2D}/\varepsilon$ (DNS)")
    ax.plot(aS, d_pw, "C3s-", ms=5.5, lw=1.8, label=r"$P_{W\to w}/\varepsilon$ (DNS)")
    ax.plot(aS, s1_p2, "C0^--", ms=4.5, lw=1.3, label=r"Stage-1 [DNS$_S$] EROT ($2D$)")
    ax.plot(aS, s1_pw, "C3^--", ms=4.5, lw=1.3, label=r"Stage-1 [DNS$_S$] EROT ($w$)")
    ax.plot(aS[1:], c_p2, "C0D:", ms=4.5, lw=1.3, label=r"Closed EROT sum ($2D$)")
    ax.plot(aS[1:], c_pw, "C3D:", ms=4.5, lw=1.3, label=r"Closed EROT sum ($w$)")
    ax.set_xscale("log", base=2)
    ax.set_xticks(aS)
    ax.set_xticklabels(["0.5", "1", "2", "4"])
    ax.set_xlabel(r"Slow-mode damping $\alpha_S$")
    ax.set_ylabel(r"Power fraction $/ \varepsilon$")
    ax.set_title(r"(c) Broadening by $\alpha_S$ ($\mathrm{Ro}=0.10$)")
    ax.set_ylim(0, 0.165)
    ax.legend(loc="upper right", frameon=True, fontsize=7.0, ncol=2)
    ax.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "fig1_spectra_and_damping.png"))
    plt.close(fig)


def fig2_ro_and_correlations():
    allc = load("all_dns_closure_comparison.json")
    o80 = load("Om80_aS2_closures.json")
    cl = load("closed_suite_results.json")

    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.1))

    # Panel (a): P_{W->w}/eps across Ro = 0.20, 0.10, 0.05, 0.025 (discriminates kernel & broadening!)
    ax = axes[0]
    Ros = np.array([0.20, 0.10, 0.05, 0.025])
    # Use equilibrated Om80_aS2 at Ro=0.025 (and Om10/20/40 aS=1)!
    entries = [allc["dns_N64_Om10_aS1.json"], allc["dns_pilot_N64_Om20_aS1.json"],
               allc["dns_N64_Om40_aS1.json"], o80]
    lbl_x = ["0.20\n(aS=1)", "0.10\n(aS=1)", "0.05\n(aS=1)", "0.025\n(aS=2)"]
    ax.plot(range(4), [e["DNS"]["Pw"] for e in entries], "ko-", ms=6, lw=2.0, label="DNS")
    ax.plot(range(4), [e["models"]["EROT sum"]["Pw_e"] for e in entries], "C0^-", ms=5, lw=1.6, label="EROT sum")
    ax.plot(range(4), [e["models"]["EDQ sum"]["Pw_e"] for e in entries], "C2s--", ms=4.5, lw=1.3, label="EDQ sum")
    ax.plot(range(4), [e["models"]["EROT_g sum"]["Pw_e"] for e in entries], "C4v-.", ms=5, lw=1.4, label="EROT Gauss sum")
    ax.plot(range(4), [e["models"]["SWP gau sum"]["Pw_e"] for e in entries], "C1D:", ms=4.5, lw=1.5, label="SWP Gauss sum")
    ax.plot(range(4), [e["models"]["LD sum"]["Pw_e"] for e in entries], "C5d--", ms=4, lw=1.2, label="Linear damp only")
    ax.set_xticks(range(4))
    ax.set_xticklabels(lbl_x)
    ax.set_yscale("log")
    ax.set_ylim(2e-3, 0.55)
    ax.set_xlabel(r"$\mathrm{Ro}$ (damping $\alpha_S$)")
    ax.set_ylabel(r"$P_{W\to w} / \varepsilon$ (Stage 1 [DNS$_S$])")
    ax.set_title(r"(a) Kernel & broadening test on $W\to w$")
    ax.legend(loc="lower left", frameon=True, fontsize=7.0)
    ax.grid(alpha=0.25, which="both")

    # Panel (b): Slow-envelope autocorrelation |C(tau)| for forced wave mode (8,2)
    ax = axes[1]
    runs = [
        ("dns_N64_Om10_aS1.json", r"$\Omega=10$ ($\eta_e=1.17$)", "C0"),
        ("dns_pilot_N64_Om20_aS1.json", r"$\Omega=20$ ($\eta_e=0.99$)", "C1"),
        ("dns_N64_Om40_aS1.json", r"$\Omega=40$ ($\eta_e=0.43$)", "C2"),
        ("dns_N64_Om80_aS2.json", r"$\Omega=80$ ($\eta_e=0.15$)", "C3"),
    ]
    for fn, lb, col in runs:
        d = load(fn)
        v = d["corr"]["8_2"]
        ct = np.array(v["c_tau"])
        t = np.arange(len(ct)) * v["dt_diag"]
        m = (np.arange(len(ct)) > 0) & (ct >= 0.15)
        ee = -np.sum(t[m] * np.log(ct[m])) / np.sum(t[m] ** 2)
        gg = np.sqrt(-np.sum(t[m] ** 2 * np.log(ct[m])) / np.sum(t[m] ** 4))
        ax.plot(t, ct, "o", color=col, ms=3.0, alpha=0.85, label=lb)
        ax.plot(t, np.exp(-ee * t), "-", color=col, lw=1.2)
        if fn in ("dns_N64_Om10_aS1.json", "dns_N64_Om80_aS2.json"):
            ax.plot(t, np.exp(-gg ** 2 * t ** 2), ":", color=col, lw=1.1)
    ax.set_xlabel(r"Lag $\tau$")
    ax.set_ylabel(r"$|C(\tau)|$ for mode $(8,2)$")
    ax.set_title(r"(b) Exponential (solid) vs Gaussian (dot) decay")
    ax.set_ylim(0.55, 1.02)
    ax.legend(loc="lower left", frameon=True, fontsize=7.2)
    ax.grid(alpha=0.25)

    # Panel (c): Zero-DNS Closed RB-WKE P_{W->S}/eps & |kz|=1 anisotropy vs DNS
    ax = axes[2]
    cnames = ["Om10_aS1", "Om20_aS1", "Om20_aS2", "Om20_aS4", "Om20_aAll0p5", "Om40_aS1", "Om80_aS2"]
    xlbl = ["Ω10\naS1", "Ω20\naS1", "Ω20\naS2", "Ω20\naS4", "Ω20\naAll", "Ω40\naS1", "Ω80\naS2"]
    x = np.arange(len(cnames))
    dns_s = [cl["cases"][c]["dns"]["P_WS"] for c in cnames]
    erot_s = [cl["cases"][c]["closures"]["EROT sum"]["P_WS"] for c in cnames]
    edq_s = [cl["cases"][c]["closures"]["EDQ sum"]["P_WS"] for c in cnames]
    ax.bar(x - 0.24, dns_s, width=0.24, color="0.25", label="DNS")
    ax.bar(x, erot_s, width=0.24, color="C0", label="Closed EROT sum")
    ax.bar(x + 0.24, edq_s, width=0.24, color="C2", alpha=0.85, label="Closed EDQ sum")
    ax.set_xticks(x)
    ax.set_xticklabels(xlbl, fontsize=7.5)
    ax.set_ylabel(r"Total $P_{W\to S} / \varepsilon$")
    ax.set_title(r"(c) Zero-DNS-input closed RB-WKE")
    ax.set_ylim(0, 0.23)
    ax.legend(loc="upper left", frameon=True, fontsize=7.2)
    ax.grid(alpha=0.25, axis="y")

    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "fig2_ro_and_correlations.png"))
    plt.close(fig)


def fig3_continuum_and_convergence():
    cs = load("continuum_scaling.json")
    cl = load("closed_suite_results.json")
    d64 = load("dns_pilot_N64_Om20_aS1.json")
    ddt = load("dns_N64_Om20_aS1_dt0p002.json")
    d96 = load("dns_N96_Om20_aS1.json")

    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.1))

    # Panel (a): Exact Gamma -> 0+ dichotomy (gapped / ungapped / singular)
    ax = axes[0]
    gA = np.array([r["Gamma"] for r in cs["gamma_gapped"]])
    fA = np.array([r["F_2D"] for r in cs["gamma_gapped"]])
    gB = np.array([r["Gamma"] for r in cs["gamma_ungapped"]])
    fB = np.array([r["F_2D"] for r in cs["gamma_ungapped"]])
    gC = np.array([r["Gamma"] for r in cs["gamma_sing"]])
    fC = np.array([r["F_2D"] for r in cs["gamma_sing"]])
    ax.loglog(gA, fA / fA[0], "C0o-", ms=5, lw=1.6, label=r"Gapped $|p_z|\geq 1$: $\propto\Gamma^1$")
    ax.loglog(gB, fB / fB[0], "C1s-", ms=5, lw=1.6, label=r"Ungapped $E_W(0^+)>0$: $\propto\Gamma^0$")
    ax.loglog(gC, fC / fC[0], "C3^-", ms=5, lw=1.6, label=r"Singular $|p_z|^{-1/4}$: $\propto\Gamma^{-1/2}$")
    gg = np.logspace(-2.5, 0, 20)
    ax.loglog(gg, gg, "C0:", lw=1.0, alpha=0.7)
    ax.loglog(gg, np.ones_like(gg), "C1:", lw=1.0, alpha=0.7)
    ax.loglog(gg, (gg / 0.3) ** (-0.5), "C3:", lw=1.0, alpha=0.7)
    ax.set_xlabel(r"Broadening width $\Gamma$")
    ax.set_ylabel(r"$F_{W\to 2D}(\Gamma) / F_{W\to 2D}(\Gamma_0)$")
    ax.set_title(r"(a) Exact $\Gamma\to 0^+$ dichotomy ($\Omega=40$)")
    ax.legend(loc="lower left", frameon=True, fontsize=7.2)
    ax.grid(alpha=0.25, which="both")

    # Panel (b): Continuum GL quadrature convergence
    ax = axes[1]
    Ns = [r["N"] for r in cs["conv"][1:]]
    rd = [r["rel_change"] for r in cs["conv"][1:]]
    ax.semilogy(Ns, rd, "C0o-", ms=5.5, lw=1.7, label=r"Continuum GL $|\Delta\Sigma F_{2D}|/|\Sigma F_{2D}|$")
    ax.set_xlabel(r"Quadrature order $N_p = N_z = N_\phi$")
    ax.set_ylabel(r"Relative step change")
    ax.set_title(r"(b) Continuum quadrature convergence")
    ax.grid(alpha=0.25, which="both")
    ax.legend(loc="upper right", frameon=True, fontsize=7.2)
    # Inset text box with closed RB-WKE convergence
    cv = cl["conv"]
    txt = (f"Closed RB-WKE (Ω20, aS1):\n"
           f"Nφ=8→12→16: P_WS\n"
           f"{cv[1]['P_WS']:.4f}→{cv[2]['P_WS']:.4f}→{cv[3]['P_WS']:.4f}\n"
           f"dt=.04→.02: {cv[1]['P_WS']:.4f}→{cv[4]['P_WS']:.4f}")
    ax.text(0.05, 0.08, txt, transform=ax.transAxes, fontsize=7.2,
            bbox=dict(boxstyle="round", facecolor="wheat", alpha=0.5))

    # Panel (c): DNS resolution & timestep convergence of T_{W->2D}(k_perp)
    ax = axes[2]
    kp = np.arange(1, 22)
    ax.axhline(0, color="k", lw=0.6, alpha=0.4)
    ax.plot(kp, np.array(d64["TW2D_k"][1:22]) / d64["eps_inj"], "C0o-", ms=4.5, lw=1.6,
            label=r"$64^3, \Delta t=0.004$ ($P_{WS}=0.165$)")
    ax.plot(kp, np.array(ddt["TW2D_k"][1:22]) / ddt["eps_inj"], "C1s--", ms=4.0, lw=1.4,
            label=r"$64^3, \Delta t=0.002$ ($P_{WS}=0.159$)")
    ax.plot(kp, np.array(d96["TW2D_k"][1:22]) / d96["eps_inj"], "C3^:", ms=4.2, lw=1.6,
            label=r"$96^3, \Delta t=0.0025$ ($P_{WS}=0.176$)")
    ax.axvspan(7.5, 8.5, color="0.88", alpha=0.6)
    ax.set_xlim(1, 18)
    ax.set_xlabel(r"$k_\perp$")
    ax.set_ylabel(r"$T_{W\to 2D}(k_\perp) / \varepsilon$")
    ax.set_title(r"(c) DNS $\Delta t$ & grid convergence ($\Omega=20, \alpha_S=1$)")
    ax.legend(loc="upper right", frameon=True, fontsize=7.2)
    ax.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "fig3_continuum_and_convergence.png"))
    plt.close(fig)


if __name__ == "__main__":
    fig1_spectra_and_damping()
    fig2_ro_and_correlations()
    fig3_continuum_and_convergence()
    print("Generated fig1_spectra_and_damping.png, fig2_ro_and_correlations.png, fig3_continuum_and_convergence.png")
