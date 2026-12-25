"""Generate publication-quality figures for PC-012741 from saved JSON datasets."""

from __future__ import annotations

import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = Path(__file__).resolve().parent
DATA = BASE / "data"
FIGS = BASE / "figures"
FIGS.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.0,
    "figure.dpi": 160,
    "savefig.bbox": "tight",
})

# Colorblind-safe Okabe-Ito palette
C_BLUE = "#0072B2"
C_ORANGE = "#E69F00"
C_GREEN = "#009E73"
C_RED = "#D55E00"
C_PURPLE = "#CC79A7"
C_SKY = "#56B4E9"
C_DARK = "#222222"


def make_fig1():
    e1 = json.load(open(DATA / "exp1_validation.json"))
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 3.8))

    rows = e1["PMC8433790_conductivity_rows"]
    meas = np.array([r["meas_mScm"] for r in rows])
    for mode, lbl, col, mk in [
        ("mm_eff", f"MM-eff (MRE {100*e1['PMC8433790_MRE_noManning']['mm_eff']:.0f}%)", C_BLUE, "o"),
        ("mm_strict", f"MM-strict (MRE {100*e1['PMC8433790_MRE_noManning']['mm_strict']:.0f}%)", C_ORANGE, "s"),
        ("perc_2p5", f"Perc. phi^2.5 (MRE {100*e1['PMC8433790_MRE_noManning']['perc_2p5']:.0f}%)", C_GREEN, "^"),
    ]:
        pred = np.array([r[f"{mode}_noMan"] for r in rows])
        ax1.scatter(meas, pred, s=55, color=col, marker=mk, label=lbl, zorder=4, edgecolor="white", linewidth=0.5)
    lims = [0.25, 10.0]
    ax1.plot(lims, lims, "k--", lw=1.0, label="1:1 parity")
    ax1.fill_between(lims, [x * 0.65 for x in lims], [x * 1.35 for x in lims], color="gray", alpha=0.12, label="±35% band")
    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_xlim(lims)
    ax1.set_ylim(lims)
    ax1.set_xlabel("Measured conductivity [mS/cm] (PMC8433790)")
    ax1.set_ylabel("Zero-fit predicted conductivity [mS/cm]")
    ax1.set_title("(a) Zero-fit conductivity validation (Tables 2–3)")
    ax1.legend(loc="upper left", frameon=True)
    ax1.grid(True, which="both", alpha=0.25)

    # Panel b: PMC12811668 1 h benchmark
    b = e1["PMC12811668_1h_benchmark"]
    labels = ["Sustainion\nAEM 50 μm", "PiperION\nAEM 50 μm", "Nafion 212\nCEM 51 μm", "FB-BPM\n50+50 μm\n(δJ=10 μm)", "FB-BPM\n50+50 μm\n(δJ=50 μm)"]
    meas_mid = [85.0, 85.0, 25.0, 10.0, 10.0]
    meas_lo = [80.0, 80.0, 25.0, 0.0, 0.0]
    meas_hi = [90.0, 90.0, 25.0, 10.0, 10.0]
    etoh_pred = [
        b[1]["model_EtOH_1h_crossover_pct"],
        b[0]["model_EtOH_1h_crossover_pct"],
        b[2]["model_EtOH_1h_crossover_pct"],
        b[3]["EtOH_deltaJ10um"]["loss_pct_of_gen"],
        b[3]["EtOH_deltaJ50um"]["loss_pct_of_gen"],
    ]
    oac_pred = [
        b[1]["model_OAc_1h_crossover_pct"],
        b[0]["model_OAc_1h_crossover_pct"],
        b[2]["model_OAc_1h_crossover_pct"],
        b[3]["OAc_deltaJ10um"]["loss_pct_of_gen"],
        b[3]["OAc_deltaJ50um"]["loss_pct_of_gen"],
    ]
    x = np.arange(len(labels))
    w = 0.26
    yerr = np.array([[m - lo for m, lo in zip(meas_mid, meas_lo)], [hi - m for m, hi in zip(meas_mid, meas_hi)]])
    ax2.bar(x - w, meas_mid, w, color="#999999", label="PMC12811668 lit. (range)", yerr=yerr, capsize=3, error_kw={"lw": 1.0})
    ax2.bar(x, etoh_pred, w, color=C_BLUE, label="Model EtOH (zero-fit)")
    ax2.bar(x + w, oac_pred, w, color=C_RED, label="Model OAc⁻ (zero-fit)")
    ax2.set_xticks(x)
    ax2.set_xticklabels(labels, fontsize=7.8)
    ax2.set_ylim(0, 105)
    ax2.set_ylabel("1 h liquid crossover [% of generated]")
    ax2.set_title("(b) Zero-fit 1 h COR crossover (PMC12811668)")
    ax2.legend(loc="upper right", frameon=True)
    ax2.grid(True, axis="y", alpha=0.25)

    plt.tight_layout()
    fig.savefig(FIGS / "fig1_validation.png")
    plt.close(fig)


def make_fig2():
    e2 = json.load(open(DATA / "exp2_diurnal_regimes.json"))
    fig, axes = plt.subplots(2, 2, figsize=(10.0, 7.2))

    # (a) Jensen penalty vs Fo_cyc at D = 0.5
    ax = axes[0, 0]
    fmap = [r for r in e2["floquet_jensen_map"] if r["duty"] == 0.5]
    colors = {-6.0: C_BLUE, -3.0: C_SKY, -1.5: C_GREEN, 1.5: C_ORANGE, 3.0: C_RED, 6.0: C_PURPLE}
    for r in fmap:
        pe = r["Pe_avg"]
        if pe not in colors:
            continue
        fos = sorted([float(k) for k in r["ratios_vs_Fo"].keys()])
        vals = [r["ratios_vs_Fo"][str(f)]["J_cyc_over_J_ss"] for f in fos]
        ax.plot(fos, vals, "-o", ms=3.5, lw=1.6, color=colors[pe], label=f"Pe_avg = {pe:+.1f}")
        ax.axhline(r["Jensen_QS_limit"], ls=":", lw=0.8, color=colors[pe], alpha=0.55)
    ax.axhline(1.0, color="k", lw=0.9, ls="--")
    ax.set_xscale("log")
    ax.set_xlabel(r"Cycling Fourier number $\mathrm{Fo}_{\mathrm{cyc}} = T_{\mathrm{cyc}} D_m / L^2$")
    ax.set_ylabel(r"$J_{\mathrm{cyc}} / J_{\mathrm{ss}}(\overline{\mathrm{Pe}})$ (equal daily charge)")
    ax.set_title("(a) Exact Jensen penalty vs cycling frequency (D = 0.5)")
    ax.legend(ncol=2, loc="upper left", fontsize=7.3)
    ax.grid(True, which="both", alpha=0.25)

    # (b) Exact Reciprocal Theorem stored inventory & night loss
    ax = axes[0, 1]
    inv = e2["stored_inventory_reciprocal"]
    pes = [r["Pe"] for r in inv]
    m0 = [r["M0"] for r in inv]
    ml = [r["M_loss_night"] for r in inv]
    fl = [r["frac_lost_night"] for r in inv]
    ax.plot(pes, m0, color=C_DARK, lw=1.8, label=r"Stored inventory $M_0 / (K L c_{\mathrm{cat}})$")
    ax.plot(pes, ml, color=C_RED, lw=1.8, label=r"Nocturnal loss $M_{\mathrm{loss}}^{\mathrm{night}} / (K L c_{\mathrm{cat}})$")
    ax2 = ax.twinx()
    ax2.plot(pes, fl, "--", color=C_BLUE, lw=1.5, label=r"Fraction lost $M_{\mathrm{loss}} / M_0$")
    ax.set_xlabel(r"Daytime Péclet number $\mathrm{Pe}_{\mathrm{on}}$ (CEM < 0, AEM > 0)")
    ax.set_ylabel(r"Normalized mass per area")
    ax2.set_ylabel("Fraction of stored mass lost to anode", color=C_BLUE)
    ax2.tick_params(axis="y", labelcolor=C_BLUE)
    ax2.set_ylim(0, 0.6)
    ax.set_title("(b) Exact Reciprocal Theorem: sunset inventory drain")
    l1, lb1 = ax.get_legend_handles_labels()
    l2, lb2 = ax2.get_legend_handles_labels()
    ax.legend(l1 + l2, lb1 + lb2, loc="upper left", fontsize=7.3)
    ax.grid(True, alpha=0.25)

    # (c) 24 h transient waveforms for Nafion 117 K+ / MeOH
    ax = axes[1, 0]
    wf = e2["sample_24h_waveforms"]
    for key, lbl, col, ls in [
        ("Nafion117_K__MeOH__square", "Square (12h on / 12h off)", C_BLUE, "-"),
        ("Nafion117_K__MeOH__halfsine", "Half-sine solar (equal charge)", C_ORANGE, "-"),
        ("Nafion117_K__MeOH__rev_night", "Square + −5% rev. night I", C_RED, "--"),
    ]:
        if key in wf:
            ax.plot(wf[key]["t_hr"], wf[key]["J_an_norm_diff"], ls=ls, lw=1.7, color=col, label=lbl)
    ax.axvspan(12, 24, color="gray", alpha=0.10, label="Night (I ≤ 0)")
    ax.axhline(1.0, color="k", lw=0.8, ls=":")
    ax.set_xlim(0, 24)
    ax.set_xlabel("Time in periodic 24 h cycle [h]")
    ax.set_ylabel(r"Crossover flux $J_{\mathrm{an}}(t) / J_{\mathrm{diff}}$")
    ax.set_title("(c) Nafion 117 (K⁺) MeOH: dark surge & dawn sweep")
    ax.legend(loc="upper left", fontsize=7.3)
    ax.grid(True, alpha=0.25)

    # (d) Fixed peak 1-sun duty cycle sweep
    ax = axes[1, 1]
    for r, col, mk in zip(e2["fixed_peak_duty_sweep"], [C_BLUE, C_SKY, C_GREEN, C_RED], ["o", "s", "^", "d"]):
        ds = sorted([float(k) for k in r["by_duty"].keys()])
        xs = [r["by_duty"][str(d)]["X_loss_FE60"] for d in ds]
        ax.plot(ds, xs, f"-{mk}", ms=4.5, lw=1.6, color=col, label=f"{r['membrane']} ({r['product']})")
    ax.set_yscale("log")
    ax.set_xlabel("Daytime duty cycle $D$ (fixed 1-sun $I_{\\mathrm{peak}} = 200$ mA/cm²)")
    ax.set_ylabel(r"Fractional crossover $X_{\mathrm{loss}}$ (1 M, FE=60%)")
    ax.set_title("(d) Seasonal dark penalty at fixed peak irradiance")
    ax.legend(loc="upper right", fontsize=7.3)
    ax.grid(True, which="both", alpha=0.25)

    plt.tight_layout()
    fig.savefig(FIGS / "fig2_diurnal_regimes.png")
    plt.close(fig)


def make_fig3():
    e3 = json.load(open(DATA / "exp3_speciation_cotransport.json"))
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(12.2, 3.6))

    # (a) Speciation gate P(pH) / P(pH=9)
    styles = [
        ("Nafion117_K", "formate", C_BLUE, "-", "N117 K⁺ formate (pKa 3.75)"),
        ("Nafion117_K", "acetate", C_SKY, "--", "N117 K⁺ acetate (pKa 4.76)"),
        ("PiperION_A50", "formate", C_RED, "-", "PiperION formate"),
        ("PEGDA_A0", "formate", C_GREEN, "-.", "PEGDA A0 neutral formate"),
    ]
    for mname, prod, col, ls, lbl in styles:
        s = next(r for r in e3["pH_speciation_sweep"] if r["membrane"] == mname and r["product"] == prod)
        phs = [c["pH"] for c in s["curve"]]
        ps_vals = [c["P_m2s"] for c in s["curve"]]
        p9 = next(c["P_m2s"] for c in s["curve"] if abs(c["pH"] - 9.0) < 0.2)
        ax1.plot(phs, [v / p9 for v in ps_vals], ls=ls, lw=1.7, color=col, label=lbl)
    ax1.axvline(3.75, color="k", lw=0.7, ls=":")
    ax1.axvline(4.76, color="k", lw=0.7, ls=":")
    ax1.set_yscale("log")
    ax1.set_xlabel("External pH")
    ax1.set_ylabel(r"$P_{\mathrm{eff}}(\mathrm{pH}) / P_{\mathrm{eff}}(\mathrm{pH}=9)$")
    ax1.set_title("(a) Acid–base speciation gate")
    ax1.legend(loc="best", fontsize=7.1)
    ax1.grid(True, which="both", alpha=0.25)

    # (b) Diurnal pH swing
    for (mname, prod), col, mk in [
        (("Nafion212_K", "formate"), C_BLUE, "o"),
        (("Nafion117_K", "formate"), C_SKY, "s"),
        (("Nafion212_K", "acetate"), C_ORANGE, "^"),
        (("PiperION_A50", "acetate"), C_RED, "d"),
    ]:
        rows = sorted([r for r in e3["diurnal_pH_swing"] if r["membrane"] == mname and r["product"] == prod], key=lambda x: x["pH_night"])
        ax2.plot([r["pH_night"] for r in rows], [r["ratio_vs_buffered_pH9"] for r in rows], f"-{mk}", ms=4.5, lw=1.6, color=col, label=f"{mname} {prod}")
    ax2.axhline(1.0, color="k", ls="--", lw=0.8)
    ax2.set_xlabel(r"Nighttime relaxed $\mathrm{pH}_{\mathrm{night}}$ ($\mathrm{pH}_{\mathrm{day}} = 9$)")
    ax2.set_ylabel(r"$J_{\mathrm{cyc}} / J_{\mathrm{cyc}}(\mathrm{buffered\ pH\ 9})$")
    ax2.set_title("(b) Diurnal pH-swing amplification")
    ax2.legend(loc="upper right", fontsize=7.1)
    ax2.grid(True, alpha=0.25)

    # (c) Alcohol co-transport opposite-sign effect (dielectric only vs +swelling)
    ct = e3["alcohol_dielectric_swelling_cotransport"]
    for (mname, prod), col, mk in [
        (("Nafion117_K", "formate"), C_BLUE, "o"),
        (("Selemion_AMVN", "formate"), C_RED, "s"),
        (("PiperION_A50", "formate"), C_ORANGE, "^"),
    ]:
        rows = [r for r in ct if r["membrane"] == mname and r["product"] == prod]
        cs = [r["c_MeOH_M"] for r in rows]
        ax3.plot(cs, [r["P_ratio_dielec_only"] for r in rows], f"-{mk}", ms=4.5, lw=1.7, color=col, label=f"{mname} (diel. only)")
        ax3.plot(cs, [r["P_ratio_dielec_plus_swell"] for r in rows], f"--{mk}", ms=3.5, lw=1.1, color=col, alpha=0.65, label=f"{mname} (+swelling)")
    ax3.axhline(1.0, color="k", ls=":", lw=0.8)
    ax3.set_xlabel("Co-permeating MeOH concentration [M]")
    ax3.set_ylabel(r"Formate $P / P(\mathrm{0\ M\ MeOH})$")
    ax3.set_title("(c) Opposite-sign co-transport (cf. PMC8433790)")
    ax3.legend(loc="upper left", fontsize=6.6)
    ax3.grid(True, alpha=0.25)

    plt.tight_layout()
    fig.savefig(FIGS / "fig3_speciation_cotransport.png")
    plt.close(fig)


def make_fig4():
    e4 = json.load(open(DATA / "exp4_fb_bpm_cycling.json"))
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(12.2, 3.6))

    # (a) Model J1 w_J & X_cyc vs L_A
    j1 = e4["fb_bpm_J1_asymmetry"]
    for prod, col, mk in [("MeOH", C_BLUE, "o"), ("EtOH", C_SKY, "s"), ("formate", C_GREEN, "^"), ("acetate", C_RED, "d")]:
        rows = sorted([r for r in j1 if r["product"] == prod], key=lambda x: x["LA_um"])
        ax1.plot([r["LA_um"] for r in rows], [r["w_J_exact_anode_escape"] for r in rows], f"-{mk}", ms=4.5, lw=1.6, color=col, label=prod)
    ax1.set_xlabel(r"AEL thickness $L_A$ [μm] ($L_A + L_C = 100$ μm)")
    ax1.set_ylabel(r"Exact trap anode-escape fraction $w_J$")
    ax1.set_title("(a) FB-BPM Model J1: nocturnal trap loss")
    ax1.legend(loc="upper left")
    ax1.grid(True, alpha=0.25)

    # (b) Model J1 24h X_cyc & ASR
    ax2b = ax2.twinx()
    for prod, col, mk in [("MeOH", C_BLUE, "o"), ("EtOH", C_SKY, "s"), ("formate", C_GREEN, "^")]:
        rows = sorted([r for r in j1 if r["product"] == prod], key=lambda x: x["LA_um"])
        ax2.plot([r["LA_um"] for r in rows], [r["X_loss_cyc_FE60"] for r in rows], f"-{mk}", ms=4.5, lw=1.6, color=col, label=prod)
    r_m = sorted([r for r in j1 if r["product"] == "MeOH"], key=lambda x: x["LA_um"])
    ax2b.plot([r["LA_um"] for r in r_m], [r["ASR_ohm_cm2"] for r in r_m], "k--", lw=1.4, label="ASR [Ω·cm²]")
    ax2.set_xlabel(r"AEL thickness $L_A$ [μm] ($L_A + L_C = 100$ μm)")
    ax2.set_ylabel(r"24 h fractional loss $X_{\mathrm{loss}}$ (1 M, FE=60%)")
    ax2b.set_ylabel("ASR [Ω·cm²]")
    ax2.set_title("(b) Asymmetry cuts loss at mild ASR cost")
    l1, lb1 = ax2.get_legend_handles_labels()
    l2, lb2 = ax2b.get_legend_handles_labels()
    ax2.legend(l1 + l2, lb1 + lb2, loc="upper left", fontsize=7.2)
    ax2.grid(True, alpha=0.25)

    # (c) Model J2 hydraulic balance: Delta_P_J / sym & J/Jdiff vs L_A
    j2 = e4["fb_bpm_J2_hydraulic_balance"]
    for kr, col, ls in [(0.25, C_RED, "-"), (1.0, C_DARK, "-"), (4.0, C_GREEN, "-")]:
        rows = sorted([r for r in j2 if r["khA_over_khC"] == kr], key=lambda x: x["LA_um"])
        ax3.plot([r["LA_um"] for r in rows], [r["J_EtOH_J2_over_pure_diff"] for r in rows], f"-o", ms=4.0, lw=1.7, color=col, label=f"$J/J_{{diff}}$, $k_{{hA}}/k_{{hC}}={kr}$")
        ax3.plot([r["LA_um"] for r in rows], [r["Delta_P_J_over_sym"] for r in rows], f"--", lw=1.1, color=col, alpha=0.75, label=f"$\\Delta P_J/\\Delta P_{{sym}}$, {kr}")
    ax3.axhline(1.0, color="k", ls=":", lw=0.8)
    ax3.set_xlabel(r"AEL thickness $L_A$ [μm] ($L_A + L_C = 100$ μm)")
    ax3.set_ylabel(r"Normalized flux $J/J_{\mathrm{diff}}$ or pressure $\Delta P_J/\Delta P_{\mathrm{sym}}$")
    ax3.set_title("(c) Model J2: thin permeable AEL wins both")
    ax3.set_ylim(0, 2.35)
    ax3.legend(loc="upper right", fontsize=6.1, ncol=2, frameon=True)
    ax3.grid(True, alpha=0.25)

    plt.tight_layout()
    fig.savefig(FIGS / "fig4_fb_bpm.png")
    plt.close(fig)


def make_fig5():
    e5 = json.load(open(DATA / "exp5_pareto_aging.json"))
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(12.2, 3.6))

    pfs = {d["key"]: d["frontier"] for d in e5["pareto_frontiers"]}
    for arch, col, mk in [("CEM_H", C_GREEN, "o"), ("CEM_K", C_BLUE, "s"), ("AEM_OH", C_ORANGE, "^"), ("AEM_HCO3", C_RED, "d")]:
        pts = [p for p in pfs[f"{arch}__MeOH"] if p["R_cyc"] > -0.5]
        if pts:
            ax1.plot([p["dV_ohm_peak_V"] for p in pts], [100 * p["R_cyc"] for p in pts], f"-{mk}", ms=3.5, lw=1.6, color=col, label=arch)
    ax1.axvspan(0.0, 0.10, ymin=0.0, ymax=1.0, color="green", alpha=0.05)
    ax1.axhline(90.0, color="k", ls="--", lw=0.8)
    ax1.axvline(0.10, color="k", ls="--", lw=0.8)
    ax1.set_xlim(0, 0.6)
    ax1.set_ylim(-20, 102)
    ax1.set_xlabel(r"Peak ohmic loss $\Delta V_{\mathrm{ohm,peak}}$ [V] ($I_{\mathrm{on}}=200$ mA/cm²)")
    ax1.set_ylabel(r"24 h diurnal retention $\mathcal{R}_{\mathrm{cyc}}$ [%]")
    ax1.set_title("(a) Pareto frontier: MeOH (1 M, D=0.5, FE=60%)")
    ax1.legend(loc="lower right", fontsize=7.5)
    ax1.grid(True, alpha=0.25)

    for arch, col, mk in [("CEM_H", C_GREEN, "o"), ("CEM_K", C_BLUE, "s"), ("AEM_OH", C_ORANGE, "^"), ("AEM_HCO3", C_RED, "d")]:
        pts = [p for p in pfs[f"{arch}__formate"] if p["R_cyc"] > -0.5]
        if pts:
            ax2.plot([p["dV_ohm_peak_V"] for p in pts], [100 * p["R_cyc"] for p in pts], f"-{mk}", ms=3.5, lw=1.6, color=col, label=arch)
    ax2.axhline(90.0, color="k", ls="--", lw=0.8)
    ax2.axvline(0.10, color="k", ls="--", lw=0.8)
    ax2.set_xlim(0, 0.6)
    ax2.set_ylim(-20, 102)
    ax2.set_xlabel(r"Peak ohmic loss $\Delta V_{\mathrm{ohm,peak}}$ [V] ($I_{\mathrm{on}}=200$ mA/cm²)")
    ax2.set_ylabel(r"24 h diurnal retention $\mathcal{R}_{\mathrm{cyc}}$ [%]")
    ax2.set_title("(b) Pareto frontier: Formate (1 M, D=0.5, FE=60%)")
    ax2.legend(loc="lower right", fontsize=7.5)
    ax2.grid(True, alpha=0.25)

    # (c) Parameterized aging cycle-life envelope
    ag = e5["aging_envelope"]
    for case, lbl_prefix, col in [
        ("PiperION_A50_formate_0p05M", "PiperION (0.05 M)", C_RED),
        ("HighIEC_CEM_K_formate_1p0M", "High-IEC CEM K⁺ (1 M)", C_BLUE),
    ]:
        for dp, ls, mk in [(0.0, "-", "o"), (0.05, "--", "s")]:
            rows = sorted([r for r in ag if r["case"] == case and r["dphi_per_100d"] == dp], key=lambda x: x["k_d_per_day"])
            kds, life = [], []
            for r in rows:
                cand = [x for x in [r["cycles_to_dV_gt_0p15V"], r["cycles_to_R_lt_0p85"]] if x is not None]
                kds.append(r["k_d_per_day"])
                life.append(min(cand) if cand else 1000)
            ax3.plot(kds, life, f"{ls}{mk}", ms=4.5, lw=1.6, color=col, label=f"{lbl_prefix}, Δφ={dp}/100d")
    ax3.set_xscale("log")
    ax3.set_yscale("log")
    ax3.set_xlabel(r"IEC decay rate $k_d$ [day$^{-1}$] (phenomenological)")
    ax3.set_ylabel("Diurnal cycles to failure (ΔV>0.15 V or R<85%)")
    ax3.set_title("(c) Service-life sensitivity envelope")
    ax3.legend(loc="lower left", fontsize=6.9)
    ax3.grid(True, which="both", alpha=0.25)

    plt.tight_layout()
    fig.savefig(FIGS / "fig5_pareto_aging.png")
    plt.close(fig)


def make_fig6():
    e6 = json.load(open(DATA / "exp6_convergence.json"))
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 3.7))

    # (a) Temporal & Spatial convergence
    be = [r for r in e6["temporal_convergence_single"] if r["scheme"] == "be"]
    tr = [r for r in e6["temporal_convergence_single"] if r["scheme"] == "trbdf2"]
    ax1.loglog([r["N_t"] for r in be], [r["rel_err_vs_Floquet"] for r in be], "-s", color=C_ORANGE, lw=1.6, label="Backward Euler (obs. slope ≈ 1.02)")
    ax1.loglog([r["N_t"] for r in tr], [r["rel_err_vs_Floquet"] for r in tr], "-o", color=C_BLUE, lw=1.6, label="TR-BDF2 (obs. slope ≈ 2.00)")
    sp = e6["spatial_convergence_single"]
    ax1.loglog([r["N_x"] for r in sp], [r["rel_err_vs_N800"] for r in sp], "-^", color=C_GREEN, lw=1.6, label="Spatial SG vs N=800")
    # Slope guides
    xg = np.array([200.0, 3200.0])
    ax1.loglog(xg, 1.0e-3 * xg ** (-1.0), "k:", lw=0.9, label="O(Δt¹), O(Δt²) guides")
    ax1.loglog(xg, 1.3e-3 * xg ** (-2.0), "k:", lw=0.9)
    ax1.set_xlabel(r"Discretization count ($N_t$ per cycle or $N_x$)")
    ax1.set_ylabel("Relative error in cyclic crossover")
    ax1.set_title("(a) Spatial & temporal convergence (+1 refinement)")
    ax1.set_ylim(5e-11, 8e-5)
    ax1.legend(loc="upper right", fontsize=7.0, frameon=True)
    ax1.grid(True, which="both", alpha=0.25)

    # (b) Cycle convergence to exact Floquet PSS
    for r, col, mk in zip(e6["cycle_convergence_to_floquet"], [C_BLUE, C_ORANGE, C_GREEN], ["o", "s", "^"]):
        cs = sorted([int(k) for k in r["rel_err_by_cycle"].keys()])
        es = [r["rel_err_by_cycle"][str(c)] for c in cs]
        ax2.loglog(cs, es, f"-{mk}", ms=4.5, lw=1.6, color=col, label=f"Fo_cyc = {r['Fo_cyc']}")
    ax2.set_xlabel("Cycle number $N_{\\mathrm{cyc}}$ (from zero initial state)")
    ax2.set_ylabel("Rel. error vs exact Floquet PSS")
    ax2.set_title("(b) Cycle-to-cycle convergence to periodic steady state")
    ax2.legend(loc="upper right", fontsize=8.0)
    ax2.grid(True, which="both", alpha=0.25)

    plt.tight_layout()
    fig.savefig(FIGS / "fig6_convergence.png")
    plt.close(fig)


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    make_fig5()
    make_fig6()
    print("Generated 6 figures in", FIGS)
