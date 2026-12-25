#!/usr/bin/env python3
"""Generate 4 publication-grade figures for PC-005287."""
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from analyze import parse_results_file, parse_corr_file
from final_analysis import agg_extra, exact_energy_rates, MODEL_NAMES
from mf_theory import hl_reset_solve
from theory_checks import exact_turnover_D_coeffs

plt.rcParams.update({
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 10,
    "legend.fontsize": 7.5,
    "figure.dpi": 160,
    "axes.grid": True,
    "grid.alpha": 0.25,
})

COLORS = {
    "passive": "#222222",
    "rod_only": "#7f7f7f",
    "bal_dipole": "#1f77b4",
    "bal_reset_sra": "#2ca02c",
    "bal_reset_both": "#17becf",
    "bal_ext": "#d62728",
    "bal_ext_srd": "#ff7f0e",
    "ind_gauss_fb": "#9467bd",
    "mf_levy": "#8c564b",
}
LABELS = {
    "passive": "Passive (k=0)",
    "rod_only": "ROD only (div)",
    "bal_dipole": "bal_dipole (div+apop)",
    "bal_reset_sra": "bal_reset_sra",
    "bal_reset_both": "bal_reset_both",
    "bal_ext": "bal_ext (extrusion)",
    "bal_ext_srd": "bal_ext_srd",
    "ind_gauss_fb": "ind_gauss_fb (ctrl)",
    "mf_levy": "mf_levy (MF)",
}


def fig1_flow_curves(data_dir, out_dir):
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.1))
    # (a) k=1e-2 flow curves + passive
    ax = axes[0]
    p_file = os.path.join(data_dir, "suite1_passive.txt")
    if os.path.exists(p_file):
        prows = [r for r in parse_results_file(p_file) if r["L"] == 128]
        pagg = agg_extra(prows, ["gdot"])
        ax.errorbar([r["gdot"] for r in pagg], [r["sigma"] for r in pagg],
                    yerr=[r["sem_sigma"] for r in pagg], fmt="k--o", ms=3.5, lw=1.2, label="Passive (L=128)")
    f64 = os.path.join(data_dir, "suite2_flow_L64.txt")
    rows = parse_results_file(f64)
    agg = agg_extra(rows, ["k", "model", "gdot"])
    for m in (5, 1, 2, 3, 4, 12):
        mn = MODEL_NAMES[m]
        sub = [r for r in agg if abs(r["k"] - 1e-2) < 1e-12 and r["model"] == m]
        if sub:
            ax.errorbar([r["gdot"] for r in sub], [r["sigma"] for r in sub],
                        yerr=[r["sem_sigma"] for r in sub], fmt="-o", ms=3.5, lw=1.4,
                        color=COLORS[mn], label=LABELS[mn])
    # HL-ind reference (sc=1, alpha=0.45, c_sig=0.988)
    ggrid = np.logspace(-3.7, -0.7, 50)
    D0 = 0.7848 * 1e-2
    hl_s = [0.988 * hl_reset_solve(g, D0, 0.0, 0.45, G0=1.0, sigma_c=1.0, tau=1.0)["sigma"] for g in ggrid]
    ax.plot(ggrid, hl_s, ":", color="#444444", lw=1.4, label=r"HL-ind ($\alpha=0.45$)")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel(r"Shear rate $\dot\gamma \tau_0$")
    ax.set_ylabel(r"Mean stress $\Sigma_{xy} / \sigma_Y$")
    ax.set_title(r"(a) Flow curves ($k\tau_0=10^{-2}$, $L=64$)")
    ax.set_ylim(5e-4, 0.8)
    ax.legend(loc="lower right", frameon=True, framealpha=0.9)

    # (b) Departure ratio Sigma / Sigma_{ind_gauss_fb} vs gdot/k across k=1e-3..3e-2
    ax = axes[1]
    lk = {(r["k"], r["model"], r["gdot"]): r for r in agg}
    markers = {1e-3: "o", 3e-3: "s", 1e-2: "^", 3e-2: "D"}
    for m in (2, 5, 3):
        mn = MODEL_NAMES[m]
        for k in (1e-3, 3e-3, 1e-2, 3e-2):
            xs, ys, es = [], [], []
            for gd in sorted({r["gdot"] for r in agg}):
                a, b = lk.get((k, m, gd)), lk.get((k, 12, gd))
                if a and b and b["sigma"] > 0.005:
                    r = a["sigma"] / b["sigma"]
                    e = abs(r) * np.hypot(a["sem_sigma"] / a["sigma"], b["sem_sigma"] / b["sigma"])
                    xs.append(gd / k); ys.append(r); es.append(e)
            lbl = LABELS[mn] if k == 1e-2 else None
            ax.errorbar(xs, ys, yerr=es, fmt=markers[k] + "-", ms=4, lw=1.0, alpha=0.85,
                        color=COLORS[mn], label=lbl)
    # Also plot matched-D_to_xy bal_ext / ind_gauss_fb(d_iso=sqrt(2)) at k=1e-2
    ctrl_file = os.path.join(data_dir, "suite2_balext_ctrl.txt")
    if os.path.exists(ctrl_file):
        crows = agg_extra(parse_results_file(ctrl_file), ["model", "d_iso", "gdot"])
        ig_s2 = {r["gdot"]: r for r in crows if r["model"] == 12}
        xs, ys = [], []
        for gd in sorted(ig_s2):
            be = lk.get((1e-2, 5, gd))
            if be:
                xs.append(gd / 1e-2); ys.append(be["sigma"] / ig_s2[gd]["sigma"])
        if xs:
            ax.plot(xs, ys, "k*", ms=9, ls="none", label=r"bal_ext / matched $D_{\rm TO}$ ctrl")
    ax.axhline(1.0, color="#9467bd", ls="--", lw=1.0)
    ax.set_xscale("log")
    ax.set_xlabel(r"Weissenberg number $\dot\gamma / k$")
    ax.set_ylabel(r"Stress ratio $\Sigma / \Sigma_{\rm ind\_gauss\_fb}$")
    ax.set_title(r"(b) Departure vs $\dot\gamma/k$ ($k=10^{-3}\text{–}3\times 10^{-2}$)")
    ax.set_ylim(0.9, 3.5)
    ax.legend(loc="upper right", frameon=True, framealpha=0.9)

    # (c) Energy-balance collapse: D_pl_xy vs e_tot
    ax = axes[2]
    P0 = exact_turnover_D_coeffs(64, 1.0, 1.0, 1.0)["P0"]
    eb_src = [r for r in rows if abs(r["k"] - 1e-2) < 1e-12 and r["gdot"] in (1.5e-3, 4e-3, 1e-2, 2.5e-2) and r["model"] in (1, 2, 5, 12)]
    if os.path.exists(ctrl_file):
        eb_src += [r for r in parse_results_file(ctrl_file) if r["gdot"] in (1.5e-3, 4e-3, 1e-2, 2.5e-2)]
    fk = os.path.join(data_dir, "suite3_ksweep.txt")
    if os.path.exists(fk):
        eb_src += [r for r in parse_results_file(fk) if r["model"] == 5 and abs(r["d_div"]) < 1e-6]
    fdiso = os.path.join(data_dir, "suite3_diso.txt")
    if os.path.exists(fdiso):
        eb_src += [r for r in parse_results_file(fdiso) if r["model"] in (2, 12)]
    eb_agg = agg_extra(eb_src, ["model", "k", "d_div", "d_iso", "gdot"])
    seen = set()
    for r in eb_agg:
        mn = MODEL_NAMES[r["model"]]
        # Use measured dPi_over estimate 0.05 only as dashed annotation; plot exact Pi_H - Pi_c/2
        er = exact_energy_rates(r, P0, 1.0, 2.0, 0.0)
        lbl = LABELS[mn] if mn not in seen else None
        seen.add(mn)
        mk = "s" if (r["model"] == 5 and r["d_div"] == 0.0) else "o"
        ax.plot(er["e_tot"] / 1e-2, r["D_pl_xy"] / 1e-2, mk, ms=5, color=COLORS[mn], alpha=0.85, label=lbl)
    xg = np.linspace(0.5, 9.5, 20)
    ax.plot(xg, 0.305 * xg, "k--", lw=1.1, label=r"$D_{{\rm pl},xy} = 0.305\,\dot e_{\rm tot}$")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel(r"Net elastic energy injection $\dot e_{\rm tot} / k$")
    ax.set_ylabel(r"Plastic stress diffusion $D_{{\rm pl},xy} / k$")
    ax.set_title(r"(c) Energy-balance collapse ($k\tau_0=10^{-2}$)")
    ax.legend(loc="lower right", frameon=True, framealpha=0.9)

    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig1_flow_curves.png"))
    plt.close(fig)


def fig2_ddiv_scalar(data_dir, out_dir):
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.1))
    # (a) d_div sweep d_iso=0
    ax = axes[0]
    fd = os.path.join(data_dir, "suite3_ddiv.txt")
    if os.path.exists(fd):
        agg = agg_extra([r for r in parse_results_file(fd) if abs(r["d_iso"]) < 1e-9], ["model", "d_div"])
        for m in (2, 12, 3, 4):
            mn = MODEL_NAMES[m]
            sub = [r for r in agg if r["model"] == m]
            xs = [r["d_div"] for r in sub]
            ys = [r["sigma"] / 4e-4 for r in sub]
            es = [r["sem_sigma"] / 4e-4 for r in sub]
            # Clip non-positive error bar lower points visually only for d_div=3 ig
            if m == 12:
                xs, ys, es = xs[:-1], ys[:-1], es[:-1]
            ax.errorbar(xs, ys, yerr=es, fmt="-o", ms=4, lw=1.4, color=COLORS[mn], label=LABELS[mn])
        P0 = exact_turnover_D_coeffs(64, 1.0, 1.0, 0.0)
        ax.axhline(P0["P0"][1] / (2 * 1e-2), color=COLORS["bal_reset_both"], ls="--", lw=1.0,
                   label=r"Maxwell $P_{0,xy}/(2k)=15.37$")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel(r"Division dipole amplitude $d_{\rm div} / \sigma_Y$")
    ax.set_ylabel(r"Newtonian viscosity $\eta = \Sigma_{xy}/\dot\gamma$")
    ax.set_title(r"(a) $d_{\rm div}$ sweep ($d_{\rm iso}=0, k=10^{-2}, \dot\gamma=4\times 10^{-4}$)")
    ax.set_ylim(4, 1200)
    ax.legend(loc="lower left", frameon=True, framealpha=0.9)

    # (b) d_iso sweep
    ax = axes[1]
    fdi = os.path.join(data_dir, "suite3_diso.txt")
    if os.path.exists(fdi):
        agg = agg_extra(parse_results_file(fdi), ["model", "d_iso"])
        for m in (2, 12, 3, 4):
            mn = MODEL_NAMES[m]
            sub = [r for r in agg if r["model"] == m]
            xs = [r["d_iso"] for r in sub]
            ys = [r["sigma"] / 4e-4 for r in sub]
            es = [r["sem_sigma"] / 4e-4 for r in sub]
            if m == 12:
                keep = [i for i, y in enumerate(ys) if y > 0.5]
                xs, ys, es = [xs[i] for i in keep], [ys[i] for i in keep], [es[i] for i in keep]
            ax.errorbar(xs, ys, yerr=es, fmt="-o", ms=4, lw=1.4, color=COLORS[mn], label=LABELS[mn])
    ax.set_xlabel(r"Isotropic dipole amplitude $d_{\rm iso} / \sigma_Y$")
    ax.set_ylabel(r"Newtonian viscosity $\eta = \Sigma_{xy}/\dot\gamma$")
    ax.set_title(r"(b) $d_{\rm iso}$ sweep ($d_{\rm div}=1, k=10^{-2}, \dot\gamma=4\times 10^{-4}$)")
    ax.set_ylim(0, 45)
    ax.legend(loc="upper right", frameon=True, framealpha=0.9)

    # (c) Scalar 2D EPM: bal_dipole vs mf_levy vs ind_gauss_fb
    ax = axes[2]
    fs = os.path.join(data_dir, "suite5_scalar.txt")
    if os.path.exists(fs):
        rows = [r for r in parse_results_file(fs) if abs(r["d_iso"] - 1.0) < 1e-6]
        agg = agg_extra(rows, ["model", "gdot"])
        for m in (2, 13, 12, 3):
            mn = MODEL_NAMES[m]
            sub = [r for r in agg if r["model"] == m]
            if sub:
                ax.errorbar([r["gdot"] for r in sub], [r["sigma"] for r in sub],
                            yerr=[r["sem_sigma"] for r in sub], fmt="-o", ms=4, lw=1.4,
                            color=COLORS[mn], label=LABELS[mn])
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.set_xlabel(r"Shear rate $\dot\gamma \tau_0$")
        ax.set_ylabel(r"Mean stress $\Sigma_{xy} / \sigma_Y$")
        ax.set_title(r"(c) Scalar 2D EPM: spatial vs Poisson ($L=64$)")
        ax.legend(loc="lower right", frameon=True, framealpha=0.9)
    else:
        ax.text(0.5, 0.5, "suite5_scalar.txt pending", ha="center", va="center", transform=ax.transAxes)
        ax.set_title("(c) Scalar 2D EPM")

    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig2_mechanisms_ddiv_scalar.png"))
    plt.close(fig)


def fig3_fluctuations_multilag(data_dir, out_dir):
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.1))
    cf_bd = os.path.join(data_dir, "corr_bal_dipole_L128_k1e-2_g1e-3_di1.0.dat")
    cf_be = os.path.join(data_dir, "corr_bal_ext_L128_k1e-2_g1e-3_di1.0.dat")
    cf_br = os.path.join(data_dir, "corr_bal_reset_both_L128_k1e-2_g1e-3_di1.0.dat")
    cf_ig = os.path.join(data_dir, "corr_ind_gauss_fb_L128_k1e-2_g1e-3_di1.0.dat")
    cf_bd_k3 = os.path.join(data_dir, "corr_bal_dipole_L128_k1e-3_g1e-3_di1.0.dat")

    # (a) h1 kick distributions
    ax = axes[0]
    if os.path.exists(cf_bd):
        d = parse_corr_file(cf_bd)
        h = d["h1"]
        m = h[:, 1] > 0
        ax.loglog(h[m, 0], h[m, 1], "-", color=COLORS["bal_dipole"], lw=1.5, label="bal_dipole TO")
        m2 = h[:, 2] > 0
        ax.loglog(h[m2, 0], h[m2, 2], "--", color="#111111", lw=1.2, label="bal_dipole PL")
    if os.path.exists(cf_be):
        d = parse_corr_file(cf_be)
        h = d["h1"]
        m = h[:, 1] > 0
        ax.loglog(h[m, 0], h[m, 1], "-", color=COLORS["bal_ext"], lw=1.3, label="bal_ext TO")
    if os.path.exists(cf_ig):
        d = parse_corr_file(cf_ig)
        h = d["h1"]
        m = h[:, 1] > 0
        ax.loglog(h[m, 0], h[m, 1], "-", color=COLORS["ind_gauss_fb"], lw=1.4, label="ind_gauss_fb TO")
    xg = np.logspace(-1.7, -0.5, 20)
    ax.loglog(xg, 2.5e-4 * xg ** (-2.0), "k:", lw=1.1, label=r"$|\Delta\sigma|^{-2}$")
    ax.set_xlim(1e-3, 1.5); ax.set_ylim(1e-6, 5e2)
    ax.set_xlabel(r"$|\Delta\sigma_{xy}|$ ($\Delta t = 0.2$)")
    ax.set_ylabel(r"Probability density $P(|\Delta\sigma_{xy}|)$")
    ax.set_title(r"(a) Single-stride kick distributions ($L=128$)")
    ax.legend(loc="lower left", frameon=True, framealpha=0.9)

    # (b) Multi-lag D_to(w), D_tot(w) & rho(w)
    ax = axes[1]
    for path, name, col in [(cf_bd, "bal_dipole", COLORS["bal_dipole"]),
                            (cf_be, "bal_ext", COLORS["bal_ext"]),
                            (cf_br, "bal_reset_both", COLORS["bal_reset_both"]),
                            (cf_ig, "ind_gauss_fb", COLORS["ind_gauss_fb"])]:
        if os.path.exists(path):
            d = parse_corr_file(path)
            ws = [r["wdt"] for r in d["lagstat"]]
            rhos = [r["rho"] for r in d["lagstat"]]
            ax.plot(ws, rhos, "-o", ms=4, lw=1.4, color=col, label=rf"{name} $\rho(w)$")
            # normalize D_to(w)/D_to(0.1) on twin? Keep clean: plot rho only on (b), D_to/D_to(0.1) inset or separate?
    ax.set_xscale("log")
    ax.set_xlabel(r"Lag window $w / \tau_0$")
    ax.set_ylabel(r"Cross-correlation $\rho_{\rm TO,PL}(w)$")
    ax.set_title(r"(b) TO–PL anti-correlation vs lag ($L=128, \dot\gamma=10^{-3}$)")
    ax.set_ylim(-0.95, 0.02)
    ax.legend(loc="lower left", frameon=True, framealpha=0.9)

    # (c) Subdiffusive D_to(w)/D_to(0.1) + kurtosis scaling
    ax = axes[2]
    for path, name, col in [(cf_bd, "bal_dipole", COLORS["bal_dipole"]),
                            (cf_be, "bal_ext", COLORS["bal_ext"]),
                            (cf_br, "bal_reset_both", COLORS["bal_reset_both"]),
                            (cf_ig, "ind_gauss_fb", COLORS["ind_gauss_fb"])]:
        if os.path.exists(path):
            d = parse_corr_file(path)
            ws = [r["wdt"] for r in d["lagstat"]]
            d0 = d["lagstat"][0]["D_to"]
            ax.plot(ws, [r["D_to"] / d0 for r in d["lagstat"]], "-o", ms=4, lw=1.4, color=col, label=name)
    # Inset or P(x)? Show D_to(w)/D_to(0.1) cleanly!
    ax.set_xscale("log")
    ax.set_xlabel(r"Lag window $w / \tau_0$")
    ax.set_ylabel(r"Normalized $D_{\rm TO}(w) / D_{\rm TO}(0.1)$")
    ax.set_title(r"(c) Memory in turnover noise ($L=128, k=10^{-2}$)")
    ax.set_ylim(0.4, 1.08)
    ax.legend(loc="lower left", frameon=True, framealpha=0.9)
    # Small inset for kurtosis scaling 1/(k*w)
    if os.path.exists(cf_bd) and os.path.exists(cf_bd_k3):
        ins = ax.inset_axes([0.52, 0.13, 0.43, 0.35])
        for path, lbl, col in [(cf_bd, "$k=10^{-2}$", "#1f77b4"), (cf_bd_k3, "$k=10^{-3}$", "#111111")]:
            d = parse_corr_file(path)
            ws = [r["wdt"] for r in d["lagstat"]]
            ks = [r["k_to"] for r in d["lagstat"]]
            ins.loglog(ws, ks, "o-", ms=2.5, lw=1.0, color=col, label=lbl)
        ins.set_xlabel("$w$", fontsize=7, labelpad=1)
        ins.set_ylabel(r"$\kappa_{\rm TO}$", fontsize=7, labelpad=1)
        ins.tick_params(labelsize=6.5)
        ins.legend(fontsize=6, frameon=False)

    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig3_fluctuations_multilag.png"))
    plt.close(fig)


def fig4_spacetime_corr(data_dir, out_dir):
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.1))
    cf_bd = os.path.join(data_dir, "corr_bal_dipole_L128_k1e-2_g1e-3_di1.0.dat")
    cf_be = os.path.join(data_dir, "corr_bal_ext_L128_k1e-2_g1e-3_di1.0.dat")
    cf_sh = os.path.join(data_dir, "corr_bal_dipole_L128_k1e-2_g5e-2_di1.0.dat")

    # (a) Causal arrow at r=0: cto_pl vs cpl_to
    ax = axes[0]
    for path, name, col in [(cf_bd, "bal_dipole", COLORS["bal_dipole"]),
                            (cf_be, "bal_ext", COLORS["bal_ext"])]:
        if os.path.exists(path):
            d = parse_corr_file(path)
            ts, fwd, rev = [], [], []
            for tl in range(1, 16):
                if ("cto_pl", tl) in d["c0"] and ("cpl_to", tl) in d["c0"]:
                    dt, v0, _, _, _ = d["c0"][("cto_pl", tl)]
                    _, w0, _, _, _ = d["c0"][("cpl_to", tl)]
                    ts.append(dt); fwd.append(-v0); rev.append(-w0)
            ax.plot(ts, fwd, "-o", ms=3.5, lw=1.4, color=col, label=f"{name} $-C_{{\\rm TO\\to PL}}(0,\\Delta t)$")
            ax.plot(ts, rev, "--s", ms=3.2, lw=1.2, color=col, alpha=0.8, label=f"{name} $-C_{{\\rm PL\\to TO}}(0,\\Delta t)$")
    ax.set_yscale("log")
    ax.set_xlabel(r"Time lag $\Delta t / \tau_0$")
    ax.set_ylabel(r"$-C(r=0, \Delta t)$")
    ax.set_title(r"(a) Causal arrow: one-way vs two-way feedback")
    ax.set_ylim(3e-8, 3e-4)
    ax.legend(loc="upper right", frameon=True, framealpha=0.9, fontsize=7.0)

    # (b) Radial decay of c4 harmonic of cto_pl and cpl_to at tl=1 (dt=0.2)
    ax = axes[1]
    if os.path.exists(cf_bd):
        d = parse_corr_file(cf_bd)
        cr = d["cr"][("cto_pl", 1)]
        ax.loglog(cr[:16, 0], np.abs(cr[:16, 4]), "o-", ms=4, lw=1.4, color=COLORS["bal_dipole"], label=r"bal_dipole $|c_4|$ TO$\to$PL")
    if os.path.exists(cf_be):
        d = parse_corr_file(cf_be)
        cr1 = d["cr"][("cto_pl", 1)]
        cr2 = d["cr"][("cpl_to", 1)]
        ax.loglog(cr1[:16, 0], np.abs(cr1[:16, 4]), "s-", ms=3.8, lw=1.3, color=COLORS["bal_ext"], label=r"bal_ext $|c_4|$ TO$\to$PL")
        ax.loglog(cr2[:16, 0], np.abs(cr2[:16, 4]), "^--", ms=3.8, lw=1.2, color=COLORS["bal_ext"], alpha=0.8, label=r"bal_ext $|c_4|$ PL$\to$TO")
    xg = np.logspace(0.3, 1.15, 20)
    ax.loglog(xg, 1.2e-4 * xg ** (-2.0), "k:", lw=1.1, label=r"$r^{-2}$")
    ax.set_xlabel(r"Distance $r$")
    ax.set_ylabel(r"Quadrupolar harmonic $|c_4(r, \Delta t=0.2)|$")
    ax.set_title(r"(b) Spatial range of cross-correlations")
    ax.legend(loc="lower left", frameon=True, framealpha=0.9)

    # (c) Shear-induced sin(2 phi) asymmetry: ediv_pl vs eap_pl at gd=5e-2
    ax = axes[2]
    if os.path.exists(cf_sh):
        d = parse_corr_file(cf_sh)
        cd = d["cr"][("ediv_pl", 1)]
        ca = d["cr"][("eap_pl", 1)]
        ax.plot(cd[:10, 0], cd[:10, 3] * 1e5, "o-", ms=4, lw=1.4, color=COLORS["bal_dipole"], label=r"div $\to$ PL ($s_2$)")
        ax.plot(ca[:10, 0], ca[:10, 3] * 1e5, "s-", ms=4, lw=1.4, color=COLORS["bal_ext"], label=r"apop $\to$ PL ($s_2$)")
        ax.axhline(0.0, color="#666666", lw=0.8)
    ax.set_xlabel(r"Distance $r$")
    ax.set_ylabel(r"$\sin(2\phi)$ harmonic $s_2(r, 0.2)\times 10^5$")
    ax.set_title(r"(c) Opposite div/apop shear bias ($\dot\gamma=5\times 10^{-2}$)")
    ax.legend(loc="upper right", frameon=True, framealpha=0.9)

    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig4_spacetime_corr.png"))
    plt.close(fig)


if __name__ == "__main__":
    data_dir = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "data")
    out_dir = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, "figs")
    os.makedirs(out_dir, exist_ok=True)
    fig1_flow_curves(data_dir, out_dir)
    fig2_ddiv_scalar(data_dir, out_dir)
    fig3_fluctuations_multilag(data_dir, out_dir)
    fig4_spacetime_corr(data_dir, out_dir)
    print(f"Generated 4 figures in {out_dir}")
