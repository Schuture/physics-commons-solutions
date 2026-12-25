#!/usr/bin/env python3
"""Generate publication-quality figures for PC-004715 from saved JSON/CSV outputs."""
import json
import math
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from verify_theorems_and_bounds import eval_n, eval_k

HERE = os.path.dirname(os.path.abspath(__file__))
TB = json.load(open(os.path.join(HERE, "theorems_and_bounds_results.json")))

plt.rcParams.update({
    "font.size": 9.5,
    "axes.labelsize": 10.5,
    "axes.titlesize": 11,
    "legend.fontsize": 8.2,
    "figure.dpi": 160,
    "savefig.bbox": "tight",
})


def load_classA_csv(path):
    sections = {}
    cur = None
    hdr = None
    for ln in open(path):
        s = ln.strip()
        if not s:
            continue
        if s.startswith("## "):
            cur = s[3:].split(":")[0].strip()
            sections[cur] = []
            hdr = None
            continue
        if s.startswith("#"):
            continue
        if cur is None:
            continue
        if hdr is None:
            hdr = s.split(",")
            continue
        vals = s.split(",")
        row = {}
        for k, v in zip(hdr, vals):
            try:
                row[k] = float(v)
            except ValueError:
                row[k] = v
        sections[cur].append(row)
    return sections


def fig1_bounds():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.8), gridspec_kw={"width_ratios": [1.35, 1.0]})

    # Select clean subset of pairs for Panel (a)
    keep = [
        ("SiO2", "Si3N4"),
        ("SiO2", "Ta2O5_Cheikh"),
        ("SiO2", "Diamond"),
        ("SiO2", "a_TiO2_Jolivet"),
        ("SiO2", "anatase_TiO2_Jolivet"),
        ("MgF2_o", "a_TiO2_Jolivet"),
        ("Air", "Al2O3_o"),
        ("Air", "Si3N4"),
        ("Air", "Ta2O5_Cheikh"),
        ("Air", "Diamond"),
        ("Air", "ZnS"),
        ("Air", "a_TiO2_Jolivet"),
        ("Air", "4H_SiC_o"),
        ("Air", "anatase_TiO2_Jolivet"),
        ("Air", "4H_SiC_e"),
        ("Air", "TiO2_rutile_e"),
    ]
    rmap = {(r["mat_low"], r["mat_high"]): r for r in TB["asymptotic_table"]}
    rows = [rmap[k] for k in keep]
    labels = [
        f"{r['mat_low']}/{r['mat_high']}".replace("_Jolivet", "").replace("_Cheikh", "")
        .replace("_o", "(o)").replace("_e", "(e)").replace("TiO2_rutile", "rut-TiO2*").replace("a_TiO2", "a-TiO2")
        for r in rows
    ]
    y = np.arange(len(rows))
    rex = [r["R_max_exact_chain"] for r in rows]
    sh_l = [r["R_shastri2022_loose_vgx_c"] for r in rows]
    sh_h = [r["R_shastri2022_heuristic_vgx_csin"] for r in rows]

    colors = ["#2b6cb0" if r["mat_low"] != "Air" else "#c53030" for r in rows]
    ax1.barh(y, rex, height=0.62, color=colors, alpha=0.88, label="Theorem 4 (exact, TE & TM)")
    ax1.scatter(sh_h, y, marker="D", s=26, color="#2f855a", zorder=4, label=r"Shastri 2022 heuristic ($v_{gx}=c\,\mathrm{NA}$)")
    ax1.scatter(sh_l, y, marker="x", s=34, color="#1a202c", linewidths=1.3, zorder=4, label=r"Shastri 2022 loose ($v_{gx}\to c$)")
    ax1.axvline(10.0, color="k", ls="--", lw=1.4, label=r"Target $R=10$")
    ax1.set_yticks(y)
    ax1.set_yticklabels(labels, fontsize=8.3)
    ax1.set_xlabel(r"Upper bound on compression ratio $R_{\max}$ ($L\to\infty$)")
    ax1.set_title("(a) Class A bounds at NA = 0.3, 400–700 nm")
    ax1.set_xlim(0, 23.5)
    ax1.grid(axis="x", alpha=0.3)
    ax1.legend(loc="lower right", frameon=True)

    # Panel (b): R_max vs NA
    rv = TB["R_vs_NA"]
    nas = [r["NA"] for r in rv]
    ax2.plot(nas, [r["air_aTiO2_shastri_loose"] for r in rv], "k--", lw=1.5, label=r"Shastri 2022 loose, air/a-TiO$_2$")
    ax2.plot(nas, [r["air_aTiO2_shastri_heur"] for r in rv], color="#2f855a", ls="-.", lw=1.6, label=r"Shastri 2022 heur., air/a-TiO$_2$")
    ax2.plot(nas, [r["air_aTiO2_exact"] for r in rv], color="#c53030", lw=2.2, label=r"Theorem 4, air/a-TiO$_2$ (exact)")
    ax2.plot(nas, [r["sio2_aTiO2_exact"] for r in rv], color="#2b6cb0", lw=2.2, label=r"Theorem 4, SiO$_2$/a-TiO$_2$ (exact)")
    ax2.axhline(10.0, color="k", ls=":", lw=1.4, label=r"Target $R=10$")
    ax2.axvline(0.30, color="gray", ls=":", lw=1.0)
    ax2.set_yscale("log")
    ax2.set_ylim(1.0, 100.0)
    ax2.set_xlim(0.05, 0.80)
    ax2.set_xlabel("Numerical aperture (NA)")
    ax2.set_ylabel(r"Upper bound $R_{\max}$")
    ax2.set_title(r"(b) $R_{\max}$ vs NA (400–700 nm)")
    ax2.grid(True, which="both", alpha=0.25)
    ax2.legend(loc="upper right", frameon=True)

    fig.savefig(os.path.join(HERE, "fig1_bounds_comparison.png"))
    plt.close(fig)


def fig2_finite_L():
    sec = load_classA_csv(os.path.join(HERE, "classA_opt_results.txt"))
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.6))

    # Panel (a): Exclusion bar chart for Air/a-TiO2 and SiO2/a-TiO2 (T_min>=0.5)
    cases = [
        ("Air", "a_TiO2_Jolivet", True, "pi/5 (lam/10)", r"air/a-TiO$_2$, anch, $\lambda/10$"),
        ("Air", "a_TiO2_Jolivet", True, "pi/4", r"air/a-TiO$_2$, anch, $\pi/4$"),
        ("Air", "a_TiO2_Jolivet", True, "pi/2 (lam/4)", r"air/a-TiO$_2$, anch, $\lambda/4$"),
        ("Air", "a_TiO2_Jolivet", False, "pi/5 (lam/10)", r"air/a-TiO$_2$, free, $\lambda/10$"),
        ("Air", "a_TiO2_Jolivet", False, "pi/2 (lam/4)", r"air/a-TiO$_2$, free, $\lambda/4$"),
        ("SiO2", "a_TiO2_Jolivet", True, "pi/5 (lam/10)", r"SiO$_2$/a-TiO$_2$, anch, $\lambda/10$"),
        ("SiO2", "a_TiO2_Jolivet", True, "pi/2 (lam/4)", r"SiO$_2$/a-TiO$_2$, anch, $\lambda/4$"),
        ("SiO2", "a_TiO2_Jolivet", False, "pi/2 (lam/4)", r"SiO$_2$/a-TiO$_2$, free, $\lambda/4$"),
    ]
    fmap = {(r["low"], r["high"], r["anchored"], r["tol_name"]): r for r in TB["finite_L_table"] if r["T_min"] == 0.5}
    y = np.arange(len(cases))
    for i, (lo, hi, an, tn, lab) in enumerate(cases):
        r = fmap[(lo, hi, an, tn)]
        ax1.barh(i, r["L_air_um"], color="#718096", height=0.55, label=r"Trivial air ($L \leq L_{\mathrm{air}}$)" if i == 0 else "")
        ax1.barh(i, r["L_max_chain_um"] - r["L_air_um"], left=r["L_air_um"], color="#ecc94b", height=0.55,
                 label=r"Narrow gap $(L_{\mathrm{air}}, L_{\max}]$" if i == 0 else "")
        ax1.barh(i, 1.5 - r["L_max_chain_um"], left=r["L_max_chain_um"], color="#e53e3e", alpha=0.82, height=0.55,
                 label=r"Proven impossible ($L > L_{\max}$)" if i == 0 else "")
    ax1.set_yticks(y)
    ax1.set_yticklabels([c[4] for c in cases], fontsize=8.3)
    ax1.set_xlim(0, 1.5)
    ax1.set_xlabel(r"Total plate thickness $L$ ($\mu$m)")
    ax1.set_title(r"(a) Exact finite-$L$ exclusion ($R=10$, NA=0.3, $T\geq 0.5$)")
    ax1.legend(loc="lower right", frameon=True, fontsize=7.6)
    ax1.grid(axis="x", alpha=0.25)

    # Panel (b): C TMM optimizer worst-case phase error vs L (anchored=1, a-TiO2/air & SiO2)
    p1 = sec["Part 1"]
    p2 = sec["Part 2"]
    for pol, col, mk, ls in [("TE", "#c53030", "o", "-"), ("TM", "#2b6cb0", "s", "-"), ("BOTH", "#805ad5", "^", "--")]:
        sub = [r for r in p1 if r["pol"] == pol and int(r["anchored"]) == 1]
        ax2.plot([r["L_um"] for r in sub], [r["max_err_rad"] for r in sub], color=col, marker=mk, ls=ls, ms=4.5,
                 label=f"a-TiO$_2$/air, {pol}")
    sub_air = [r for r in p1 if r["pol"] == "TE" and int(r["anchored"]) == 1]
    ax2.plot([r["L_um"] for r in sub_air], [r["air_err_rad"] for r in sub_air], "k:", lw=1.4, label="Empty air ($n=1$)")
    sub_sio2 = [r for r in p2 if r["pol"] == "TE"]
    ax2.plot([r["L_um"] for r in sub_sio2], [r["max_err_rad"] for r in sub_sio2], color="#319795", marker="d", ms=4.2, ls="-.",
             label=r"a-TiO$_2$/SiO$_2$, TE")
    ax2.axhline(math.pi / 2, color="gray", ls="--", lw=1.0)
    ax2.text(10.2, math.pi / 2, r"$\lambda/4$", va="center", fontsize=8)
    ax2.axhline(math.pi / 5, color="gray", ls=":", lw=1.0)
    ax2.text(10.2, math.pi / 5, r"$\lambda/10$", va="center", fontsize=8)
    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_xlim(0.18, 13.0)
    ax2.set_ylim(0.4, 80.0)
    ax2.set_xlabel(r"Total plate thickness $L$ ($\mu$m)")
    ax2.set_ylabel(r"Worst-case phase error $\max|\Delta\phi - \Delta\phi_{\mathrm{target}}|$ (rad)")
    ax2.set_title(r"(b) Multilayer TMM optimization ($R=10$, NA=0.3, $T\geq 0.5$)")
    ax2.grid(True, which="both", alpha=0.25)
    ax2.legend(loc="upper left", frameon=True, fontsize=7.6)

    fig.savefig(os.path.join(HERE, "fig2_finite_L_and_opt.png"))
    plt.close(fig)


def fig3_dispersion_and_controls():
    sec = load_classA_csv(os.path.join(HERE, "classA_opt_results.txt"))
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.5))

    wls = np.linspace(0.40, 0.70, 200)
    curves = [
        ("MgF2_o", "MgF$_2$(o)", "#a0aec0", ":"),
        ("SiO2", "SiO$_2$", "#718096", "--"),
        ("Si3N4", "Si$_3$N$_4$", "#319795", "-"),
        ("Ta2O5_Cheikh", "Ta$_2$O$_5$", "#3182ce", "-"),
        ("Diamond", "Diamond", "#805ad5", "-"),
        ("a_TiO2_Jolivet", "a-TiO$_2$ (ALD)", "#c53030", "-"),
        ("anatase_TiO2_Jolivet", "anatase-TiO$_2$", "#dd6b20", "-"),
        ("4H_SiC_e", "4H-SiC(e)", "#2f855a", "-."),
        ("TiO2_rutile_e", "rut-TiO$_2$(e)*", "#744210", "--"),
        ("GaP_Aspnes", "GaP (lossy <550 nm)", "#1a202c", ":"),
    ]
    for name, lab, col, ls in curves:
        ax1.plot(wls * 1000, eval_n(name, wls), color=col, ls=ls, lw=1.7, label=lab)
    ax1.axhline(4.857, color="#c53030", ls="--", lw=1.3)
    ax1.text(405, 4.95, r"Thm. 4 air-gap threshold $n_H(400)=4.86$", fontsize=7.6, color="#c53030")
    ax1.axhline(4.17, color="#4a5568", ls=":", lw=1.2)
    ax1.text(405, 4.25, r"Shim et al. (2021) TiO$_2$ KK bound $4.17$", fontsize=7.4, color="#4a5568")
    ax1.set_xlim(400, 700)
    ax1.set_ylim(1.2, 5.4)
    ax1.set_xlabel("Vacuum wavelength $\\lambda$ (nm)")
    ax1.set_ylabel("Refractive index $n(\\lambda)$")
    ax1.set_title("(a) Verified visible dispersion curves (RefractiveIndex.INFO)")
    ax1.grid(True, alpha=0.25)
    ax1.legend(loc="upper center", bbox_to_anchor=(0.5, -0.16), fontsize=7.5, ncol=3, frameon=True)

    # Panel (b): Positive control nH sweep (Part 3)
    p3 = sec["Part 3"]
    for pol, col, mk in [("TE", "#c53030", "o"), ("TM", "#2b6cb0", "s")]:
        sub = [r for r in p3 if r["pol"] == pol]
        ax2.plot([r["nH"] for r in sub], [r["R_eff_fit"] for r in sub], color=col, marker=mk, ms=5.5, lw=1.8,
                 label=f"Best optimized {pol} ($L=1\\,\\mu$m, $T\\geq 0.5$)")
    nH_line = np.linspace(2.0, 16.5, 100)
    ax2.plot(nH_line, (nH_line * 0.7 - 0.4) / 0.3, "k--", lw=1.3, label=r"Thm. 4 bound $(0.7 n_H - 0.4)/0.3$")
    ax2.axhline(10.0, color="gray", ls=":", lw=1.3, label="Target $R=10$")
    ax2.axvline(4.857, color="#c53030", ls=":", lw=1.0)
    ax2.set_xlim(2.0, 16.5)
    ax2.set_ylim(0, 15.0)
    ax2.set_xlabel(r"High-index material $n_H$ (paired with air, $n_L=1$)")
    ax2.set_ylabel(r"Fitted broadband compression $R_{\mathrm{eff}}$")
    ax2.set_title(r"(b) Hypothetical $n_H$/air sweep ($L=1\,\mu$m, 15 layers)")
    ax2.grid(True, alpha=0.25)
    ax2.legend(loc="upper left", frameon=True, fontsize=7.8)

    fig.savefig(os.path.join(HERE, "fig3_dispersion_and_controls.png"))
    plt.close(fig)


if __name__ == "__main__":
    fig1_bounds()
    fig2_finite_L()
    fig3_dispersion_and_controls()
    print("Generated fig1_bounds_comparison.png, fig2_finite_L_and_opt.png, fig3_dispersion_and_controls.png")
