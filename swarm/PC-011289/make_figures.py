#!/usr/bin/env python3
"""Generate publication-quality figures for PC-011289 (two-fluid flux pumping vs sawteeth)."""
import csv
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(ROOT, "results")
FIGS = os.path.join(ROOT, "figures")
os.makedirs(FIGS, exist_ok=True)


def load_csv(path):
    with open(path) as f:
        rows = list(csv.DictReader(f))
    str_cols = {"model", "state", "drive"}
    out = {}
    for k in rows[0]:
        if k in str_cols:
            out[k] = [r[k] for r in rows]
        else:
            out[k] = np.array([float(r[k]) for r in rows], dtype=np.float64)
    return out


def main():
    # ------------------------------------------------------------------
    # Fig 1: Linear matched-asymptotic two-fluid m/n=1/1 results (AUG #36663)
    # ------------------------------------------------------------------
    zp = load_csv(os.path.join(RES, "linear_zhang_pts.csv"))
    bh = load_csv(os.path.join(RES, "linear_bpc_vs_H.csv"))
    cb = load_csv(os.path.join(RES, "linear_cbus_sens.csv"))
    ps = load_csv(os.path.join(RES, "linear_param_sens.csv"))
    lsum = json.load(open(os.path.join(RES, "linear_summary.json")))

    fig, axs = plt.subplots(1, 3, figsize=(15.5, 4.6))

    # Panel (a): Growth rates at Zhang 2026 Fig. 9 points
    ax = axs[0]
    bps = [1.12, 2.20, 3.81]
    x = np.arange(len(bps))
    m_order = [
        ("single_fluid",     "SF (Zhang 2026)",   "C0"),
        ("electron_2F_Yu24", "e-2F ($T_i$=0, Yu24)", "C1"),
        ("ion_diamag_GVon",  "i-$\\omega_{*i}$ (GV on)", "C2"),
        ("full_2F_FLR_GVon", "Full 2F+FLR (GV on)", "C3"),
        ("full_2F_GVoff_ub", "2F GV-off UB ($889\\nu$)", "C4"),
    ]
    w = 0.16
    for i, (mk, lbl, col) in enumerate(m_order):
        vals = [zp["gam_tauA"][j] for j in range(len(zp["model"])) if zp["model"][j] == mk]
        # Floor tiny stabilized roots at 1e-5 for visual clarity on linear/symlog? Use linear!
        ax.bar(x + (i - 2) * w, np.array(vals) * 1e3, width=w, color=col, alpha=0.88, edgecolor="k", lw=0.4, label=lbl)
    ax.axhline(lsum["zhang_anchor"]["gam_ref"] * 1e3, color="k", ls="--", lw=1.0, label="Case 26 anchor")
    ax.set_xticks(x)
    ax.set_xticklabels(["$\\beta_p=1.12$\n($\\beta_N\\!\\simeq\\!1$, c.26)", "$\\beta_p=2.20$\n($\\beta_N\\!\\simeq\\!2$, c.25)", "$\\beta_p=3.81$\n($\\beta_N\\!\\simeq\\!3$, c.1)"], fontsize=8.0)
    ax.set_ylabel("Growth rate $\\gamma \\tau_{A,R}$ ($\\times 10^{-3}$)")
    ax.set_title("(a) $m/n=1/1$ linear rates ($H=7.9\\times 10^7, P_m=1400$)")
    ax.legend(fontsize=6.5, loc="upper left")
    ax.grid(True, alpha=0.25, axis="y")

    # Panel (b): beta_{p,c}(H) from H=1e3 to 1.6e8
    ax = axs[1]
    H_arr = bh["H_L"]
    ax.semilogx(H_arr, bh["bpc_single_fluid"], "C0-", lw=2.0, label="Single-fluid (Zhang 2026)")
    ax.semilogx(H_arr, bh["bpc_electron_2F_Yu24"], "C1--", lw=1.8, label="e-2F ($T_i=0$, Yu 2024)")
    ax.semilogx(H_arr, bh["bpc_ion_diamag_GVon"], "C2-.", lw=1.8, label="i-$\\omega_{*i}$ (GV on)")
    ax.semilogx(H_arr, bh["bpc_full_2F_FLR_GVon"], "C3-", lw=2.2, label="Full 2F+FLR (GV on)")
    ax.semilogx(H_arr, bh["bpc_full_2F_GVoff_ub"], "C4:", lw=1.9, label="2F GV-off UB ($P_{m,\\rm eff}=889 P_m$)")
    ax.plot(7.9e7, 1.12, "o", color="gold", mec="k", ms=9, zorder=6, label="Zhang case 26 ($\\beta_p\\!\\simeq\\!1.1$)")
    ax.axhspan(2.0, 2.2, color="green", alpha=0.14, label="AUG #36663 expt ($\\beta_{p,c}\\!\\simeq\\!2.0\\text{–}2.2$)")
    ax.axvline(3e7, color="gray", ls=":", lw=1.2)
    ax.text(2.5e7, 1.81, "$H_c\\!\\simeq\\!3\\times10^7$", rotation=90, fontsize=6.8, color="gray", ha="right", va="center")
    ax.set_xlim(1e3, 2e8)
    ax.set_ylim(0.25, 2.45)
    ax.set_xlabel("Hartmann number $H_L$ ($P_m = 1400$)")
    ax.set_ylabel("Threshold $\\beta_{p,c}$ at $\\gamma = \\gamma_{\\rm ref}$")
    ax.set_title("(b) Linear $\\beta_{p,c}(H)$ ($c_{\\rm eff}=0.246$) vs. AUG #36663")
    ax.legend(fontsize=6.2, loc="lower right")
    ax.grid(True, alpha=0.25, which="both")

    # Panel (c): Sensitivity of Delta beta_{p,c} to c_eff, unreduced Bussac (2.721), drive mode, L_p, T_0
    ax = axs[2]
    labels_s = [
        "$c_{\\rm eff}=0.15$",
        "$c_{\\rm eff}=0.246$ (red.)",
        "$c_{\\rm eff}=0.50$",
        "Bussac $c_{\\rm bus}=2.721$",
        "Quasi-interchange",
        "$L_p=0.15$ m, 6 keV",
        "$L_p=0.40$ m, 6 keV",
        "$L_p=0.25$ m, 4.5 keV",
        "$L_p=0.25$ m, 7.5 keV",
    ]
    vals_s = [
        cb["bpc_full_2F_FLR_GVon"][0],
        cb["bpc_full_2F_FLR_GVon"][1],
        cb["bpc_full_2F_FLR_GVon"][2],
        cb["bpc_full_2F_FLR_GVon"][3],
        cb["bpc_full_2F_FLR_GVon"][4],
        ps["bpc_full_2F"][0],
        ps["bpc_full_2F"][2],
        ps["bpc_full_2F"][3],
        ps["bpc_full_2F"][4],
    ]
    y_pos = np.arange(len(labels_s))
    colors_s = ["C0", "C3", "C0", "C5", "C2", "C1", "C1", "C4", "C4"]
    ax.barh(y_pos, vals_s, color=colors_s, alpha=0.85, edgecolor="k", lw=0.5)
    ax.axvline(1.12, color="k", ls="--", lw=1.4, label="SF anchor (1.12)")
    ax.axvspan(2.0, 2.2, color="green", alpha=0.16, label="AUG expt (2.0–2.2)")
    for i, v in enumerate(vals_s):
        ax.text(v + 0.03, i, f"{v:.2f} ({v-1.12:+.2f})", va="center", fontsize=6.8)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels_s, fontsize=7.6)
    ax.set_ylim(-1.15, len(labels_s) - 0.35)
    ax.set_xlim(0.0, 2.75)
    ax.set_xlabel("Full 2F+FLR threshold $\\beta_{p,c}$ ($H=7.9\\times10^7$)")
    ax.set_title("(c) Drive & profile sensitivity")
    ax.legend(fontsize=6.5, loc="lower right", ncol=2)
    ax.grid(True, alpha=0.25, axis="x")

    plt.tight_layout()
    plt.savefig(os.path.join(FIGS, "fig1_linear_twofluid_bpc.png"), dpi=160)
    plt.close()

    # ------------------------------------------------------------------
    # Fig 2: 2D single-helicity reduced two-fluid MHD time traces (H=1500, beta_c=0.016)
    # ------------------------------------------------------------------
    tr = np.load(os.path.join(RES, "helical2d_traces.npz"))
    fig, axs = plt.subplots(1, 3, figsize=(15.2, 4.4))
    bc_plot = 0.016
    m_tr = [
        ("single_fluid",     "Single-fluid",         "C0", "-"),
        ("electron_2F_Yu24", "e-2F ($T_i$=0, Yu24)", "C1", "--"),
        ("ion_diamag_GVon",  "i-$\\omega_{*i}$ (GV on)", "C2", "-."),
        ("full_2F_FLR_GVon", "Full 2F+FLR (GV on)",  "C3", "-"),
        ("full_2F_GVoff",    "Full 2F (GV off)",     "C4", ":"),
    ]
    for mk, lbl, col, ls in m_tr:
        pfx = f"{mk}_bc{bc_plot:.3f}"
        if f"{pfx}_t" not in tr:
            continue
        t = tr[f"{pfx}_t"]
        axs[0].plot(t, tr[f"{pfx}_q0"], color=col, ls=ls, lw=1.8, label=lbl)
        axs[1].semilogy(t, np.maximum(tr[f"{pfx}_E1"], 1e-12), color=col, ls=ls, lw=1.8, label=lbl)
        axs[2].plot(t, tr[f"{pfx}_emf"] * 1e4, color=col, ls=ls, lw=1.7, label=lbl)

    axs[0].axhline(1.0, color="gray", ls=":", lw=0.9)
    axs[0].axhline(0.76, color="k", ls="--", lw=0.8, alpha=0.5)
    axs[0].text(10, 0.77, "$q_{0,\\rm eq}=0.76$", fontsize=7, color="k", alpha=0.7)
    axs[0].set_xlabel("Time $t / \\tau_A$")
    axs[0].set_ylabel("Central safety factor $q_0(t)$")
    axs[0].set_title(f"(a) $q_0(t)$ ($H=1500, P_m=10, \\beta_c={bc_plot}$)")
    axs[0].legend(fontsize=6.8, loc="lower right")
    axs[0].grid(True, alpha=0.25)

    axs[1].set_xlabel("Time $t / \\tau_A$")
    axs[1].set_ylabel("$m=1$ energy $E_{11}(t)$")
    axs[1].set_title("(b) $m=1$ helical mode energy")
    axs[1].grid(True, alpha=0.25, which="both")

    axs[2].axhline(0.0, color="gray", ls=":", lw=0.8)
    axs[2].set_xlabel("Time $t / \\tau_A$")
    axs[2].set_ylabel("Core dynamo $\\mathcal{E}_{\\rm core}$ ($\\times 10^{-4}$)")
    axs[2].set_title("(c) Helical dynamo EMF ($r/a \\in [0.17, 0.33]$)")
    axs[2].grid(True, alpha=0.25)

    plt.tight_layout()
    plt.savefig(os.path.join(FIGS, "fig2_helical2d_traces.png"), dpi=160)
    plt.close()

    # ------------------------------------------------------------------
    # Fig 3: 2D phase diagram F_fp(beta_c, H), GV ablation, and P_m scaling
    # ------------------------------------------------------------------
    sc = load_csv(os.path.join(RES, "helical2d_scan.csv"))
    pm = load_csv(os.path.join(RES, "helical2d_Pm.csv"))

    fig, axs = plt.subplots(1, 3, figsize=(15.2, 4.5))

    # Panel (a): F_fp vs beta_c for SF vs full_2F across H=500, 1500, 3000
    ax = axs[0]
    for Hv, mk_sym in [(500.0, "s"), (1500.0, "o"), (3000.0, "^")]:
        for mname, col, ls, lbl_m in [
            ("single_fluid",     "C0", "--", "SF"),
            ("full_2F_FLR_GVon", "C3", "-",  "2F"),
        ]:
            idx = [i for i in range(len(sc["H"])) if sc["H"][i] == Hv and sc["model"][i] == mname]
            if not idx:
                continue
            b_arr = np.array([sc["beta_c"][i] for i in idx])
            f_arr = np.array([sc["F_fp"][i] for i in idx])
            ord_i = np.argsort(b_arr)
            ax.plot(b_arr[ord_i], f_arr[ord_i], color=col, ls=ls, marker=mk_sym, ms=5.5, lw=1.6,
                    alpha=0.55 + 0.15 * (Hv >= 1500) + 0.15 * (Hv >= 3000),
                    label=f"{lbl_m} $H={int(Hv)}$")
    ax.axhline(0.0, color="gray", lw=0.7)
    ax.axhline(1.0, color="gray", ls=":", lw=0.8)
    ax.set_xlabel("Curvature drive $\\beta_c$")
    ax.set_ylabel("Flux-pumping efficiency $F_{\\rm FP}$")
    ax.set_title("(a) $F_{\\rm FP}(\\beta_c, H)$ at $P_m = 10$")
    ax.legend(fontsize=6.5, ncol=2, loc="lower right")
    ax.grid(True, alpha=0.25)

    # Panel (b): All 5 models at H=1500
    ax = axs[1]
    for mk, lbl, col, ls in m_tr:
        idx = [i for i in range(len(sc["H"])) if sc["H"][i] == 1500.0 and sc["model"][i] == mk]
        b_arr = np.array([sc["beta_c"][i] for i in idx])
        q_arr = np.array([sc["q0_mean"][i] for i in idx])
        qe_arr = np.array([sc["q0_std"][i] for i in idx])
        ord_i = np.argsort(b_arr)
        ax.errorbar(b_arr[ord_i], q_arr[ord_i], yerr=qe_arr[ord_i], color=col, ls=ls, marker="o",
                    ms=4.8, lw=1.8, capsize=2.5, label=lbl)
    ax.axhline(1.0, color="gray", ls=":", lw=0.8)
    ax.axhline(0.76, color="k", ls="--", lw=0.7, alpha=0.5)
    ax.set_xlabel("Curvature drive $\\beta_c$")
    ax.set_ylabel("Late-time $\\langle q_0 \\rangle \\pm \\sigma(q_0)$")
    ax.set_title("(b) Two-fluid & GV ablation ($H=1500, P_m=10$)")
    ax.legend(fontsize=6.6, loc="lower right")
    ax.grid(True, alpha=0.25)

    # Panel (c): P_m sensitivity at H=1500, beta_c=0.016
    ax = axs[2]
    for mname, lbl, col, ls in [
        ("single_fluid",     "Single-fluid",        "C0", "--"),
        ("full_2F_FLR_GVon", "Full 2F+FLR (GV on)", "C3", "-"),
    ]:
        idx = [i for i in range(len(pm["P_m"])) if pm["model"][i] == mname]
        p_arr = np.array([pm["P_m"][i] for i in idx])
        q_arr = np.array([pm["q0_mean"][i] for i in idx])
        qe_arr = np.array([pm["q0_std"][i] for i in idx])
        ord_i = np.argsort(p_arr)
        ax.errorbar(p_arr[ord_i], q_arr[ord_i], yerr=qe_arr[ord_i], color=col, ls=ls, marker="s",
                    ms=6.0, lw=2.0, capsize=3.0, label=lbl)
    ax.set_xscale("log")
    ax.axhline(1.0, color="gray", ls=":", lw=0.8)
    ax.axhline(0.76, color="k", ls="--", lw=0.7, alpha=0.5)
    ax.set_xlabel("Magnetic Prandtl number $P_m = \\nu / \\eta$")
    ax.set_ylabel("Late-time $\\langle q_0 \\rangle \\pm \\sigma(q_0)$")
    ax.set_title("(c) $P_m$ scan ($H=1500, \\beta_c=0.016$)")
    ax.legend(fontsize=7.2, loc="lower left")
    ax.grid(True, alpha=0.25, which="both")

    plt.tight_layout()
    plt.savefig(os.path.join(FIGS, "fig3_helical2d_phase.png"), dpi=160)
    plt.close()

    # ------------------------------------------------------------------
    # Fig 4: Convergence & energy conservation + linear P_m insensitivity
    # ------------------------------------------------------------------
    cv = load_csv(os.path.join(RES, "helical2d_conv.csv"))
    lpm = load_csv(os.path.join(RES, "linear_bpc_vs_Pm.csv"))
    hsum = json.load(open(os.path.join(RES, "helical2d_summary.json")))

    fig, axs = plt.subplots(1, 2, figsize=(11.4, 4.3))

    ax = axs[0]
    labels_c = []
    q_c, qe_c, col_c = [], [], []
    for i in range(len(cv["model"])):
        tag = "2F" if "full" in cv["model"][i] else "SF"
        labels_c.append(f"{tag}\n$N_r$={int(cv['N_r'][i])},M={int(cv['M'][i])}\n$dt$={cv['dt'][i]:.3f}")
        q_c.append(cv["q0_mean"][i])
        qe_c.append(cv["q0_std"][i])
        col_c.append("C3" if tag == "2F" else "C0")
    xc = np.arange(len(labels_c))
    ax.bar(xc, q_c, yerr=qe_c, color=col_c, alpha=0.84, edgecolor="k", lw=0.5, capsize=3.5)
    for i, v in enumerate(q_c):
        ax.text(i, v + qe_c[i] + 0.008, f"{v:.3f}", ha="center", fontsize=6.8)
    ax.set_xticks(xc)
    ax.set_xticklabels(labels_c, fontsize=7.0)
    ax.set_ylim(0.76, 1.05)
    ax.set_ylabel("Late-time $\\langle q_0 \\rangle \\pm \\sigma(q_0)$")
    d_sf = hsum["ideal_energy_drift"].get("Ideal single-fluid (bc=0)", np.nan)
    d_2f = hsum["ideal_energy_drift"].get("Ideal 2F+GV+rho_s (bc=0)", np.nan)
    ax.set_title(f"(a) Grid/$dt$ convergence (ideal $|\\Delta E/E_0|$: SF {d_sf:.1e}, 2F {d_2f:.1e})")
    ax.grid(True, alpha=0.25, axis="y")

    ax = axs[1]
    ax.semilogx(lpm["P_m"], lpm["bpc_single_fluid"], "C0-o", lw=1.9, label="Single-fluid")
    ax.semilogx(lpm["P_m"], lpm["bpc_electron_2F_Yu24"], "C1--s", lw=1.8, label="e-2F ($T_i=0$, Yu 2024)")
    ax.semilogx(lpm["P_m"], lpm["bpc_full_2F_FLR_GVon"], "C3-^", lw=2.0, label="Full 2F+FLR (GV on)")
    ax.axvline(1400.0, color="gray", ls=":", lw=1.2)
    ax.text(1300.0, 1.25, "AUG $P_m\\!\\simeq\\!1400$", rotation=90, fontsize=7.2, color="gray", ha="right")
    ax.set_ylim(0.95, 1.80)
    ax.set_xlabel("Magnetic Prandtl number $P_m$")
    ax.set_ylabel("Linear threshold $\\beta_{p,c}$")
    ax.set_title("(b) Linear $P_m$ plateau ($H=7.9\\times 10^7$, $c_{\\rm eff}=0.246$)")
    ax.legend(fontsize=7.2, loc="center left")
    ax.grid(True, alpha=0.25, which="both")

    plt.tight_layout()
    plt.savefig(os.path.join(FIGS, "fig4_convergence_energy.png"), dpi=160)
    plt.close()
    print("Generated 4 figures in", FIGS)


if __name__ == "__main__":
    main()
