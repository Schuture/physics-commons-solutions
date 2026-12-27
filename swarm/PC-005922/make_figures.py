#!/usr/bin/env python3
"""
Generate publication-quality figures for PC-005922 directly from submission/PC-005922/data/.
Produces 4 multi-panel PNG figures in submission/PC-005922/figures/:
  - fig1_spatial_delocalization.png
  - fig2_echo_and_mechanism.png
  - fig3_adkins_M_limit_and_beta.png
  - fig4_validation_and_convergence.png
"""
import os
import sys
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "data")
FIG_DIR = os.path.join(HERE, "figures")


def load_run(data_dir, name):
    od = os.path.join(data_dir, name)
    if not os.path.exists(os.path.join(od, "summary.json")):
        return None
    return dict(
        summary=json.load(open(os.path.join(od, "summary.json"))),
        hf=np.atleast_1d(np.genfromtxt(os.path.join(od, "hermite_flux.csv"), delimiter=",", names=True)),
        cs=np.atleast_1d(np.genfromtxt(os.path.join(od, "cs_thresholds.csv"), delimiter=",", names=True)),
        cq=np.atleast_1d(np.genfromtxt(os.path.join(od, "cs_quantiles.csv"), delimiter=",", names=True)),
        tb=np.atleast_1d(np.genfromtxt(os.path.join(od, "cs_transport_budget.csv"), delimiter=",", names=True)),
        mb=np.atleast_1d(np.genfromtxt(os.path.join(od, "mechanism_bins.csv"), delimiter=",", names=True, dtype=None, encoding="utf-8")),
        sp=np.atleast_1d(np.genfromtxt(os.path.join(od, "kperp_spectra.csv"), delimiter=",", names=True)),
        st=np.atleast_1d(np.genfromtxt(os.path.join(od, "snap_trace.csv"), delimiter=",", names=True)),
    )


def style_axes(ax):
    ax.grid(True, alpha=0.25, linestyle="--", linewidth=0.6)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def make_fig1(data_dir, fig_dir):
    """Fig 1: Two-stage spatial delocalization, Lorenz curves, and parallel-streaming transport export."""
    runs = {
        r"$\beta_e m_i/m_e = 1$ ($M=64$)": (load_run(data_dir, "C_adkins_M64") or load_run(data_dir, "Adk_b1_64_M32"), "#d62728", "s"),
        r"$\beta_e m_i/m_e = 4$ ($M=32$)": (load_run(data_dir, "P_b4_64_M32"), "#ff7f0e", "^"),
        r"$\beta_e m_i/m_e = 25$ ($M=32$)": (load_run(data_dir, "S25_96_M32") or load_run(data_dir, "S25_64_M32"), "#1f77b4", "o"),
        r"$\beta_e m_i/m_e = 400$ ($M=24$)": (load_run(data_dir, "A_zhou20"), "#2ca02c", "D"),
    }
    ref = load_run(data_dir, "S25_96_M32") or load_run(data_dir, "S25_64_M32")
    if ref is None:
        return

    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.3), dpi=160)

    # Panel (a): F_Gamma(|J_z|>J_rms; m) vs m across beta_e m_i/m_e
    ax = axes[0]
    for label, (d, col, mk) in runs.items():
        if d is None:
            continue
        cs = d["cs"]
        sel = np.isclose(cs["thresh"], 1.0)
        ms = cs["m"][sel]
        fg = cs["F_Gamma"][sel]
        vol = cs["vol_frac"][sel][0]
        ax.plot(ms, fg, color=col, marker=mk, markersize=4.5, linewidth=1.8, label=label)
        if "25" in label:
            fem = cs["F_Em"][sel]
            ax.plot(ms, fem, color=col, linestyle=":", linewidth=1.2, alpha=0.8, label=r"$F_{E_m}$ ($\beta=25$, even-odd)")
            ax.axhline(vol, color="k", linestyle="--", linewidth=1.1, alpha=0.7, label=f"Volume fraction $V(|J_z|>J_{{\\rm rms}})\\approx{vol:.2f}$")
    ax.set_xscale("log")
    ax.set_xlim(0.9, 40)
    ax.set_ylim(0.24, 0.84)
    ax.set_xlabel("Hermite order $m$", fontsize=10.5)
    ax.set_ylabel(r"Fraction inside $|J_z| > J_{\rm rms}$", fontsize=10.5)
    ax.set_title("(a) Two-Stage Relaxation to Volume-Filling", fontsize=11, fontweight="bold")
    ax.legend(fontsize=7.8, loc="upper right", frameon=True, framealpha=0.9)
    style_axes(ax)

    # Panel (b): Lorenz concentration curves F_Gamma(q) vs top volume fraction q
    ax = axes[1]
    cq = ref["cq"]
    q_grid = np.concatenate([[0.0], np.sort(np.unique(cq["top_vol_frac"])), [1.0]])
    ax.plot([0, 1], [0, 1], "k--", linewidth=1.1, alpha=0.7, label="Uniform (volume-filling)")
    colors_m = {1: "#d62728", 2: "#ff7f0e", 3: "#9467bd", 7: "#1f77b4", 15: "#2ca02c"}
    for m in [1, 2, 3, 7, 15]:
        sub = cq[cq["m"] == m]
        if len(sub) == 0:
            continue
        idx = np.argsort(sub["top_vol_frac"])
        qs = np.concatenate([[0.0], sub["top_vol_frac"][idx], [1.0]])
        vals = np.concatenate([[0.0], sub["F_Gamma_Jz"][idx], [1.0]])
        ax.plot(qs, vals, marker="o", markersize=3.5, linewidth=1.7, color=colors_m[m], label=f"$\\Gamma_{{{m}+1/2}}$ vs $|J_z|$")
        if m == 7:
            edge = np.concatenate([[0.0], sub["F_Gamma_edge"][idx], [1.0]])
            ax.plot(qs, edge, linestyle="-.", linewidth=1.4, color="#1f77b4", alpha=0.85, label=r"$\Gamma_{7.5}$ vs $|\tilde{\nabla}_\parallel J_z|$ (edge)")
    sub1 = cq[cq["m"] == 1]
    idx = np.argsort(sub1["top_vol_frac"])
    qs = np.concatenate([[0.0], sub1["top_vol_frac"][idx], [1.0]])
    fd = np.concatenate([[0.0], sub1["F_diss"][idx], [1.0]])
    ax.plot(qs, fd, "k-", linewidth=1.6, marker="x", markersize=4.5, label=r"Heating $D_\nu$ vs $|J_z|$")
    ax.set_xlabel("Top volume fraction $q$ ranked by proxy", fontsize=10.5)
    ax.set_ylabel("Cumulative fraction of flux / heating", fontsize=10.5)
    ax.set_title(r"(b) Lorenz Concentration Curves ($\beta_e m_i/m_e=25$)", fontsize=11, fontweight="bold")
    ax.legend(fontsize=7.6, loc="lower right", frameon=True, framealpha=0.9)
    style_axes(ax)

    # Panel (c): Spatial transport budget inside |J_z| > theta J_rms
    ax = axes[2]
    tb = ref["tb"]
    sel = (tb["thresh"] >= 0.5) & (tb["thresh"] <= 3.0)
    th = tb["thresh"][sel]
    g32 = tb["Gamma_3half_in"][sel]
    dc = tb["Dcoll_in"][sel]
    fpar = np.maximum(tb["divF_par_in"][sel], 1e-6)
    fexb = np.maximum(np.abs(tb["divF_exb_in"][sel]), 1e-6)
    ax.semilogy(th, g32, "o-", color="#d62728", linewidth=1.8, label=r"Injection $\int_{\Omega_\theta}\Gamma_{3/2}$")
    ax.semilogy(th, dc, "s-", color="#2ca02c", linewidth=1.8, label=r"Local heating $\int_{\Omega_\theta} d_\nu$")
    ax.semilogy(th, fpar, "^-", color="#1f77b4", linewidth=2.0, label=r"Parallel export $\int_{\Omega_\theta}\nabla\cdot(\hat{\mathbf{b}}\mathcal{S}_\parallel)$")
    ax.semilogy(th, fexb, "v--", color="#ff7f0e", linewidth=1.6, label=r"$\mathbf{E}\times\mathbf{B}$ export $|\int_{\Omega_\theta}\nabla\cdot(\mathbf{v}_E E_{\rm kin})|$")
    ax.set_xlabel(r"Current threshold $\theta = |J_z|/J_{\rm rms}$", fontsize=10.5)
    ax.set_ylabel("Integrated rate (simulation units)", fontsize=10.5)
    ax.set_title("(c) Parallel Streaming Export Dominates", fontsize=11, fontweight="bold")
    ax.legend(fontsize=7.6, loc="lower left", frameon=True, framealpha=0.9)
    style_axes(ax)

    fig.tight_layout()
    out = os.path.join(fig_dir, "fig1_spatial_delocalization.png")
    fig.savefig(out)
    plt.close(fig)
    print(f"Saved {out}")


def make_fig2(data_dir, fig_dir):
    """Fig 2: Local echo cancellation (sheets vs bulk), 3-factor mechanism, and multi-proxy high-pass check."""
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.3), dpi=160)

    # Panel (a): R_loc_in vs R_loc_out vs m across beta
    ax = axes[0]
    specs = [
        (r"$\beta=1$ ($M=64$)", load_run(data_dir, "C_adkins_M64") or load_run(data_dir, "Adk_b1_64_M32"), "#d62728"),
        (r"$\beta=25$ ($M=32$)", load_run(data_dir, "S25_96_M32") or load_run(data_dir, "S25_64_M32"), "#1f77b4"),
        (r"$\beta=400$ ($M=24$)", load_run(data_dir, "A_zhou20"), "#2ca02c"),
    ]
    for label, d, col in specs:
        if d is None:
            continue
        cs = d["cs"]
        sel = np.isclose(cs["thresh"], 1.0)
        ms = cs["m"][sel]
        ax.plot(ms, cs["R_loc_in"][sel], "-o", markersize=4, linewidth=1.8, color=col, label=f"{label} sheets")
        ax.plot(ms, cs["R_loc_out"][sel], "--s", markersize=3.5, linewidth=1.4, color=col, alpha=0.8, label=f"{label} bulk")
    ax.set_xscale("log")
    ax.set_xlim(0.9, 48)
    ax.set_ylim(0.0, 0.44)
    ax.set_xlabel("Hermite order $m$", fontsize=10.5)
    ax.set_ylabel(r"Local echo ratio $R_{\rm loc} = |\Gamma^-|/\Gamma^+$", fontsize=10.5)
    ax.set_title("(a) Weak Echo Cancellation in Bulk & Sheets", fontsize=11, fontweight="bold")
    ax.legend(fontsize=7.2, ncol=2, loc="upper right", frameon=True, framealpha=0.9)
    style_axes(ax)

    # Panel (b): Mechanism breakdown vs |J_z|/J_rms at m=7 for beta=25 and beta=400
    ax = axes[1]
    d25 = load_run(data_dir, "S25_96_M32") or load_run(data_dir, "S25_64_M32")
    d400 = load_run(data_dir, "A_zhou20")
    x_centers = np.array([0.25, 0.75, 1.25, 1.75, 2.5, 3.5, 4.3])
    if d25 is not None:
        mb = d25["mb"]
        sub = mb[mb["m"] == 7]
        n = min(len(sub), len(x_centers))
        ax.plot(x_centers[:n], sub["chi_geom"][:n], "o-", color="#1f77b4", lw=1.9, label=r"$\chi_{\rm geom}$ ($\beta=25$)")
        ax.plot(x_centers[:n], sub["ratio_means"][:n], "s--", color="#1f77b4", lw=1.4, alpha=0.8, label=r"$\langle{\rm adv}\rangle/\langle{\rm pm}\rangle$ ($\beta=25$)")
        ax.plot(x_centers[:n], sub["chi_mean"][:n] / 5.0, "^:", color="#1f77b4", lw=1.3, alpha=0.75, label=r"$\chi_{\rm mean}/5$ ($\beta=25$)")
    if d400 is not None:
        mb = d400["mb"]
        sub = mb[mb["m"] == 7]
        n = min(len(sub), len(x_centers))
        ax.plot(x_centers[:n], sub["chi_geom"][:n], "D-", color="#2ca02c", lw=1.9, label=r"$\chi_{\rm geom}$ ($\beta=400$)")
        ax.plot(x_centers[:n], sub["chi_mean"][:n] / 5.0, "v:", color="#2ca02c", lw=1.3, alpha=0.75, label=r"$\chi_{\rm mean}/5$ ($\beta=400$)")
    ax.axhline(1.0, color="k", linestyle="--", lw=1.0, alpha=0.6)
    ax.set_ylim(0.0, 3.7)
    ax.set_xlabel(r"$|J_z|/J_{\rm rms}$ bin center", fontsize=10.5)
    ax.set_ylabel(r"Advection / phase-mixing ratio ($m=7$)", fontsize=10.5)
    ax.set_title("(b) Reconciling Zhou+2023 Fig. 8", fontsize=11, fontweight="bold")
    ax.legend(fontsize=7.1, loc="center left", bbox_to_anchor=(0.01, 0.43), frameon=True, framealpha=0.92)
    style_axes(ax)

    # Panel (c): Multi-proxy / High-Pass Sub-Ion Current-Sheet Enrichment Check
    ax = axes[2]
    hp_path = os.path.join(data_dir, "highpass_cs_results.json")
    if os.path.exists(hp_path):
        hp_all = json.load(open(hp_path))
        hp = next((r for r in hp_all if "S25" in r["run_dir"]), hp_all[0])
        names = ["Jz_all", "Jz_hp6", "Jz_hp10", "omega_z", "npar_Jz", "gradp_Jz"]
        labels = [r"$|J_z|$", r"$|J_z^{k\geq 6}|$", r"$|J_z^{k\geq 10}|$", r"$|\omega_z|$", r"$|\tilde{\nabla}_\parallel J_z|$", r"$|\nabla_\perp J_z|$"]
        x = np.arange(len(names))
        w = 0.25
        e1 = [hp["proxies"][p]["by_m"]["1"]["FGam_gt1s"] / hp["proxies"][p]["vol_gt1s"] for p in names]
        e7 = [hp["proxies"][p]["by_m"]["7"]["FGam_gt1s"] / hp["proxies"][p]["vol_gt1s"] for p in names]
        ed = [hp["proxies"][p]["Fdiss_gt1s"] / hp["proxies"][p]["vol_gt1s"] for p in names]
        kurts = [hp["proxies"][p]["kurtosis"] for p in names]
        ax.bar(x - w, e1, width=w, color="#d62728", label=r"$\Gamma_{3/2}$ ($m=1$)")
        ax.bar(x, e7, width=w, color="#1f77b4", label=r"$\Gamma_{15/2}$ ($m=7$)")
        ax.bar(x + w, ed, width=w, color="#2ca02c", label=r"Heating $D_\nu$")
        ax.axhline(1.0, color="k", linestyle="--", lw=1.1)
        ax.set_xticks(x)
        ax.set_xticklabels([f"{l}\n($K={k:.1f}$)" for l, k in zip(labels, kurts)], fontsize=7.8)
        ax.set_ylabel(r"Enrichment $F(>1\sigma)\,/\,V(>1\sigma)$", fontsize=10.5)
        ax.set_title(r"(c) High-Pass & Multi-Proxy Check ($\beta=25$)", fontsize=11, fontweight="bold")
        ax.set_ylim(0.0, 2.2)
        ax.legend(fontsize=7.8, loc="upper right", frameon=True, framealpha=0.9)
        style_axes(ax)

    fig.tight_layout()
    out = os.path.join(fig_dir, "fig2_echo_and_mechanism.png")
    fig.savefig(out)
    plt.close(fig)
    print(f"Saved {out}")


def make_fig3(data_dir, fig_dir):
    """Fig 3: Resolution of Adkins+2025 M->infty caveat (beta=1 vs beta=25) & full beta/imbalance scan."""
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.3), dpi=160)

    # Panel (a): Normalized Hermite flux Gamma_m / eps at beta=1 (M=16,32,64,128) vs beta=25 (M=16,32,64,128)
    ax = axes[0]
    adk_runs = [
        ("Adk_b1_64_M16", r"$\beta=1, M=16$", "#ff9896", ":"),
        ("Adk_b1_64_M32", r"$\beta=1, M=32$", "#d62728", "--"),
        ("C_adkins_M64", r"$\beta=1, M=64$", "#a50f15", "-."),
        ("Adk_b1_64_M128", r"$\beta=1, M=128$", "#67000d", "-"),
    ]
    s25_runs = [
        ("S25_64_M32", r"$\beta=25, M=32$", "#6baed6", "--"),
        ("S25_64_M64", r"$\beta=25, M=64$", "#2171b5", "-."),
        ("S25_64_M128", r"$\beta=25, M=128$", "#08306b", "-"),
    ]
    for rname, lab, col, ls in adk_runs + s25_runs:
        d = load_run(data_dir, rname)
        if d is None:
            continue
        hf = d["hf"]
        eps = d["summary"]["avg_eps_inj"]
        Dtot = d["summary"]["avg_Dfl_perp"] + d["summary"]["avg_Dkin_perp"] + d["summary"]["avg_Dcoll"]
        denom = Dtot if Dtot > 0 else eps
        ax.loglog(hf["m"], np.maximum(hf["Gamma_m"] / denom, 1e-4), color=col, linestyle=ls, lw=1.9, label=lab)
    ax.set_xlim(1, 130)
    ax.set_ylim(2e-3, 1.2)
    ax.set_xlabel("Hermite order $m$", fontsize=10.5)
    ax.set_ylabel(r"Normalized flux $\Gamma_{m+1/2} / D_{\rm tot}$", fontsize=10.5)
    ax.set_title(r"(a) Hermite Flux Decay ($\beta=1$) vs Plateau ($\beta=25$)", fontsize=10.5, fontweight="bold")
    ax.legend(fontsize=7.3, loc="lower left", ncol=2, frameon=True, framealpha=0.9)
    style_axes(ax)

    # Panel (b): M-scaling of D_coll / D_tot and D_kin_perp / D_tot at beta=1 vs beta=25
    ax = axes[1]
    for grp_lab, items, col, mk in [
        (r"$\beta=1$: $D_{\rm coll}/D_{\rm tot}$", [("Adk_b1_64_M16", 16), ("Adk_b1_64_M32", 32), ("C_adkins_M64", 64), ("Adk_b1_64_M128", 128)], "#d62728", "o"),
        (r"$\beta=1$: $D_{\perp}^{\rm kin}/D_{\rm tot}$", [("Adk_b1_64_M16", 16), ("Adk_b1_64_M32", 32), ("C_adkins_M64", 64), ("Adk_b1_64_M128", 128)], "#ff7f0e", "s"),
        (r"$\beta=25$: $D_{\rm coll}/D_{\rm tot}$", [("S25_64_M16", 16), ("S25_64_M32", 32), ("S25_64_M64", 64), ("S25_64_M128", 128)], "#1f77b4", "^"),
        (r"$\beta=25$: $D_{\perp}^{\rm kin}/D_{\rm tot}$", [("S25_64_M16", 16), ("S25_64_M32", 32), ("S25_64_M64", 64), ("S25_64_M128", 128)], "#2ca02c", "v"),
    ]:
        ms, ys = [], []
        for rname, Mv in items:
            d = load_run(data_dir, rname)
            if d is None:
                continue
            s = d["summary"]
            Dtot = s["avg_Dfl_perp"] + s["avg_Dkin_perp"] + s["avg_Dcoll"]
            y = s["avg_Dcoll"] / Dtot if "coll" in grp_lab else s["avg_Dkin_perp"] / Dtot
            ms.append(Mv)
            ys.append(y)
        if ms:
            ls = "-" if "coll" in grp_lab else "--"
            ax.plot(ms, ys, color=col, marker=mk, linestyle=ls, lw=1.9, markersize=6, label=grp_lab)
    d96 = load_run(data_dir, "Adk_b1_96_M32")
    if d96 is not None:
        s = d96["summary"]
        Dtot = s["avg_Dfl_perp"] + s["avg_Dkin_perp"] + s["avg_Dcoll"]
        ax.scatter([32], [s["avg_Dcoll"] / Dtot], marker="*", s=130, color="k", zorder=5, label=r"$\beta=1, 96^2\times 24$ ($22.7\times$ less $\nu_\perp$)")
    ax.set_xscale("log", base=2)
    ax.set_xticks([16, 32, 64, 128])
    ax.set_xticklabels(["16", "32", "64", "128"])
    ax.set_ylim(0, 0.85)
    ax.set_xlabel("Hermite truncation $M$", fontsize=10.5)
    ax.set_ylabel("Dissipation fraction of $D_{\\rm tot}$", fontsize=10.5)
    ax.set_title(r"(b) Perpendicular Drainage Explains $D_{\rm coll}\to 0$", fontsize=10.5, fontweight="bold")
    ax.legend(fontsize=7.3, loc="center right", frameon=True, framealpha=0.9)
    style_axes(ax)

    # Panel (c): Energy partition across beta_e m_i/m_e = 0.5 -> 400 + imbalance
    ax = axes[2]
    beta_items = [
        ("P_b0p5_64_M32", 0.5),
        ("Adk_b1_64_M32", 1.0),
        ("P_b4_64_M32", 4.0),
        ("S25_64_M32", 25.0),
        ("OT_b100_64_M32", 100.0),
        ("A_zhou20", 400.0),
    ]
    bs, dc_v, dk_v, df_v, fg7_v = [], [], [], [], []
    for rname, bv in beta_items:
        d = load_run(data_dir, rname)
        if d is None:
            continue
        s = d["summary"]
        Dtot = s["avg_Dfl_perp"] + s["avg_Dkin_perp"] + s["avg_Dcoll"]
        bs.append(bv)
        dc_v.append(s["avg_Dcoll"] / Dtot)
        dk_v.append(s["avg_Dkin_perp"] / Dtot)
        df_v.append(s["avg_Dfl_perp"] / Dtot)
        fg7_v.append(float(np.mean(d["st"]["FGam_m7_j1"])))
    if bs:
        ax.semilogx(bs, dc_v, "o-", color="#1f77b4", lw=2.0, label=r"$D_{\rm coll}/D_{\rm tot}$")
        ax.semilogx(bs, dk_v, "s--", color="#ff7f0e", lw=1.7, label=r"$D_\perp^{\rm kin}/D_{\rm tot}$")
        ax.semilogx(bs, df_v, "^:", color="#2ca02c", lw=1.6, label=r"$D_\perp^{\rm fl}/D_{\rm tot}$")
        ax.semilogx(bs, fg7_v, "D-.", color="#d62728", lw=1.6, label=r"$F_\Gamma(|J_z|>1; m=7)$")
    dimb = load_run(data_dir, "S25_64_imb07")
    if dimb is not None:
        s = dimb["summary"]
        Dtot = s["avg_Dfl_perp"] + s["avg_Dkin_perp"] + s["avg_Dcoll"]
        ax.scatter([25.0], [s["avg_Dcoll"] / Dtot], marker="*", s=140, color="purple", zorder=6, label=r"Imbalanced $\sigma_\varepsilon=0.7$ ($\beta=25$)")
    ax.set_ylim(0, 1.08)
    ax.set_xlabel(r"$\beta_e (m_i/m_e) = \Lambda^2$", fontsize=10.5)
    ax.set_ylabel("Fraction", fontsize=10.5)
    ax.set_title(r"(c) Regime Scan: $\beta_e m_i/m_e \in [0.5, 400]$", fontsize=10.5, fontweight="bold")
    ax.legend(fontsize=7.0, loc="upper left", ncol=2, frameon=True, framealpha=0.9)
    style_axes(ax)

    fig.tight_layout()
    out = os.path.join(fig_dir, "fig3_adkins_M_limit_and_beta.png")
    fig.savefig(out)
    plt.close(fig)
    print(f"Saved {out}")


def make_fig4(data_dir, fig_dir):
    """Fig 4: Linear KAW Faddeeva validation, k_perp spectra across resolutions, and full convergence summary."""
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.3), dpi=160)

    # Panel (a): Linear KAW dispersion & Landau damping vs Faddeeva Z(zeta)
    ax = axes[0]
    val_path = os.path.join(data_dir, "validation_results.json")
    if os.path.exists(val_path):
        vr = json.load(open(val_path))
        lin = [r for r in vr.get("linear_kaw", []) if r["M"] == 64]
        if lin:
            kd = [r["kp_de"] for r in lin]
            ax.loglog(kd, [r["w_exact"] for r in lin], "k-", lw=1.6, label=r"Exact Faddeeva $\omega_{\rm KAW}$")
            ax.loglog(kd, [r["w_num"] for r in lin], "o", color="#1f77b4", ms=7, label=r"KREHM3D $\omega_{\rm num}$ ($M=64$)")
            ax.loglog(kd, [r["g_exact"] for r in lin], "r--", lw=1.6, label=r"Exact Faddeeva $\gamma_{\rm LD}$")
            ax.loglog(kd, [r["g_num"] for r in lin], "s", color="#d62728", ms=6.5, label=r"KREHM3D $\gamma_{\rm num}$ ($M=64$)")
            ax.set_xlabel(r"$k_\perp d_e$", fontsize=10.5)
            ax.set_ylabel(r"Frequency / damping rate ($\Lambda=20, k_z=1$)", fontsize=10.5)
            ax.set_title(r"(a) Exact Linear KAW Validation ($\leq 1.8\times 10^{-3}$)", fontsize=10.5, fontweight="bold")
            ax.legend(fontsize=7.6, loc="lower right", frameon=True, framealpha=0.9)
            style_axes(ax)

    # Panel (b): Spatial k_perp spectra across 48^2 -> 64^2 -> 96^2 -> 128^2 (S25)
    ax = axes[1]
    res_list = [
        ("S25_48_M32", r"$48^2\times 16$", "#9e9ac8", ":"),
        ("S25_64_M32", r"$64^2\times 24$", "#6baed6", "--"),
        ("S25_96_M32", r"$96^2\times 24$", "#2171b5", "-."),
        ("S25_128_M32", r"$128^2\times 32$", "#08306b", "-"),
    ]
    for rname, lab, col, ls in res_list:
        d = load_run(data_dir, rname)
        if d is None:
            continue
        sp = d["sp"]
        ok = (sp["kperp"] >= 1) & (sp["EB"] > 1e-12)
        ax.loglog(sp["kperp"][ok], sp["EB"][ok], color=col, linestyle=ls, lw=1.8, label=f"$E_B$ {lab}")
        if rname in ("S25_96_M32", "S25_64_M32"):
            okg = (sp["kperp"] >= 1) & (sp["Gam_m7"] > 1e-10)
            if rname == "S25_96_M32" or load_run(data_dir, "S25_96_M32") is None:
                ax.loglog(sp["kperp"][okg], sp["Gam_m7"][okg], color="#d62728", linestyle="-", lw=1.6, label=r"$\Gamma_{15/2}(k_\perp)$")
    kref = np.array([2.0, 12.0])
    ax.loglog(kref, 0.9 * kref**(-8.0 / 3.0), "k--", lw=1.1, alpha=0.7, label=r"$k_\perp^{-8/3}$")
    ax.set_xlim(1, 50)
    ax.set_ylim(1e-9, 1.5)
    ax.set_xlabel(r"$k_\perp$ ($k_\perp \rho_i = 1.25\,k_\perp$, $k_\perp d_e = 0.25\,k_\perp$)", fontsize=9.8)
    ax.set_ylabel("1D shell spectrum", fontsize=10.5)
    ax.set_title(r"(b) Sub-Ion Spectra & Zero UV Pileup ($\beta=25$)", fontsize=10.5, fontweight="bold")
    ax.legend(fontsize=7.3, loc="lower left", frameon=True, framealpha=0.9)
    style_axes(ax)

    # Panel (c): Full convergence bar/error-bar chart across S25 variants
    ax = axes[2]
    conv_runs = [
        ("S25_48_M32", "48²\nM32"),
        ("S25_64_M16", "64²\nM16"),
        ("S25_64_M32", "64²\nM32"),
        ("S25_64_M64", "64²\nM64"),
        ("S25_64_M128", "64²\nM128"),
        ("S25_96_M32", "96²\nM32"),
        ("S25_128_M32", "128²\nM32"),
        ("S25_64_nucoll50", "ν/2\nM32"),
        ("S25_64_LB", "LB\np=1"),
        ("S25_64_cfl1", "CFL\n1.0"),
    ]
    labs, fg1, fg1e, fg7, fg7e, fd, fde = [], [], [], [], [], [], []
    for rname, lab in conv_runs:
        d = load_run(data_dir, rname)
        if d is None:
            continue
        st = d["st"]
        n = max(len(st), 1)
        labs.append(lab)
        fg1.append(float(np.mean(st["FGam_m1_j1"])))
        fg1e.append(float(np.std(st["FGam_m1_j1"], ddof=1) / np.sqrt(n)) if n > 1 else 0.0)
        fg7.append(float(np.mean(st["FGam_m7_j1"])))
        fg7e.append(float(np.std(st["FGam_m7_j1"], ddof=1) / np.sqrt(n)) if n > 1 else 0.0)
        fd.append(float(np.mean(st["Fdiss_j1"])))
        fde.append(float(np.std(st["Fdiss_j1"], ddof=1) / np.sqrt(n)) if n > 1 else 0.0)
    if labs:
        x = np.arange(len(labs))
        ax.errorbar(x, fg1, yerr=fg1e, fmt="o-", color="#d62728", capsize=3, lw=1.6, label=r"$F_\Gamma(m=1)$")
        ax.errorbar(x, fg7, yerr=fg7e, fmt="s-", color="#1f77b4", capsize=3, lw=1.6, label=r"$F_\Gamma(m=7)$")
        ax.errorbar(x, fd, yerr=fde, fmt="^-", color="#2ca02c", capsize=3, lw=1.6, label=r"$F_{\rm diss}$")
        ax.axhline(0.32, color="k", linestyle="--", lw=1.0, alpha=0.6, label=r"Vol $V(|J_z|>1)\approx 0.32$")
        ax.set_xticks(x)
        ax.set_xticklabels(labs, fontsize=7.5)
        ax.set_ylim(0.25, 0.65)
        ax.set_ylabel(r"Fraction inside $|J_z| > J_{\rm rms}$", fontsize=10.5)
        ax.set_title(r"(c) Spatial, $M$, Operator & $\Delta t$ Convergence", fontsize=10.5, fontweight="bold")
        ax.legend(fontsize=7.3, loc="center right", frameon=True, framealpha=0.9)
        style_axes(ax)

    fig.tight_layout()
    out = os.path.join(fig_dir, "fig4_validation_and_convergence.png")
    fig.savefig(out)
    plt.close(fig)
    print(f"Saved {out}")


def main():
    data_dir = sys.argv[1] if len(sys.argv) > 1 else DATA_DIR
    fig_dir = sys.argv[2] if len(sys.argv) > 2 else FIG_DIR
    os.makedirs(fig_dir, exist_ok=True)
    make_fig1(data_dir, fig_dir)
    make_fig2(data_dir, fig_dir)
    make_fig3(data_dir, fig_dir)
    make_fig4(data_dir, fig_dir)


if __name__ == "__main__":
    main()
