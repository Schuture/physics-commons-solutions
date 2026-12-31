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

    fig, axs = plt.subplots(1, 3, figsize=(15.8, 4.7))

    ax = axs[0]
    bps = [1.12, 2.20, 3.81]
    x = np.arange(len(bps))
    m_order = [
        ("single_fluid",     "SF (Zhang 2026)",         "C0"),
        ("electron_2F_Yu24", "e-2F ($T_i=0$, Yu24)",    "C1"),
        ("ion_diamag_GVon",  "i-$\\omega_{*i}$ (GV on)", "C2"),
        ("full_2F_FLR_GVon", "Full 2F+FLR (GV on)",     "C3"),
        ("full_2F_GVoff_ub", "2F GV-off UB ($889\\nu$)", "C4"),
    ]
    w = 0.16
    for i, (mk, lbl, col) in enumerate(m_order):
        vals = [zp["gam_tauA"][j] for j in range(len(zp["model"])) if zp["model"][j] == mk]
        ax.bar(x + (i - 2) * w, np.array(vals), width=w, color=col, alpha=0.88, edgecolor="k", lw=0.4, label=lbl)
    ax.axhline(lsum["zhang_anchor"]["gam_ref"], color="k", ls="--", lw=1.0, label="Case 26 anchor")
    ax.set_xticks(x)
    ax.set_xticklabels([
        "$\\beta_p=1.12$\n($\\beta_N\\!\\simeq\\!1$, c.26)",
        "$\\beta_p=2.20$\n($\\beta_N\\!\\simeq\\!2$, c.25)",
        "$\\beta_p=3.81$\n($\\beta_N\\!\\simeq\\!3$, c.1)",
    ], fontsize=8.0)
    ax.set_ylabel("Growth rate $\\gamma \\tau_{A,R}$")
    ax.set_title("(a) Unreduced circular Bussac ($H=7.9\\times 10^7, P_m=1400$)")
    ax.legend(fontsize=6.5, loc="upper left")
    ax.grid(True, alpha=0.25, axis="y")

    ax = axs[1]
    H_arr = bh["H_L"]
    ax.semilogx(H_arr, bh["bpc_single_fluid"], "C0-", lw=2.0, label="Single-fluid (Zhang 2026)")
    ax.semilogx(H_arr, bh["bpc_electron_2F_Yu24"], "C1--", lw=1.8, label="e-2F ($T_i=0$, Yu 2024)")
    ax.semilogx(H_arr, bh["bpc_ion_diamag_GVon"], "C2-.", lw=1.8, label="i-$\\omega_{*i}$ (GV on)")
    ax.semilogx(H_arr, bh["bpc_full_2F_FLR_GVon"], "C3-", lw=2.2, label="Full 2F+FLR (GV on): 1.128")
    ax.semilogx(H_arr, bh["bpc_full_2F_GVoff_ub"], "C4:", lw=1.9, label="2F GV-off UB ($889\\nu$)")
    ax.plot(7.9e7, 1.12, "o", color="gold", mec="k", ms=8, zorder=6, label="Zhang case 26 (1.12)")
    ax.axvline(3e7, color="gray", ls=":", lw=1.2)
    ax.text(2.4e7, 1.108, "$H_c\\!\\simeq\\!3\\times10^7$", rotation=90, fontsize=6.8, color="gray", ha="right", va="bottom")
    ax.set_xlim(1e2, 2e8)
    ax.set_ylim(1.095, 1.138)
    ax.set_xlabel("Hartmann number $H_L$ ($P_m = 1400$)")
    ax.set_ylabel("Threshold $\\beta_{p,c}$ at $\\gamma = \\gamma_{\\rm ref}$")
    ax.set_title("(b) Baseline Bussac $\\beta_{p,c}(H)$ ($c_{\\rm bus}=2.721$)")
    ax.legend(fontsize=6.3, loc="lower right")
    ax.grid(True, alpha=0.25, which="both")

    ax = axs[2]
    cb_map = {cb["drive"][i]: cb["bpc_full_2F_FLR_GVon"][i] for i in range(len(cb["drive"]))}
    labels_s = [
        "Bussac baseline ($\\kappa=1.00$)",
        "Bussac $L_p=0.15$ m (6 keV)",
        "Bussac $T_0=7.5$ keV ($0.25$ m)",
        "Assumed $\\kappa=0.70$ ($\\beta_{p1}/\\beta_p$)",
        "Assumed $\\kappa=0.50$ ($\\beta_{p1}/\\beta_p$)",
        "Assumed $\\kappa=0.35$ ($\\beta_{p1}/\\beta_p$)",
        "Assumed $\\kappa=0.30$ ($\\beta_{p1}/\\beta_p$)",
        "Assumed $0.20\\times\\lambda_{H,\\rm Bus}$",
        "Assumed $0.10\\times\\lambda_{H,\\rm Bus}$",
        "Assumed quasi-interchange",
    ]
    vals_s = [
        cb_map["bussac_k1.00_base"],
        ps["bpc_full_2F"][0],
        ps["bpc_full_2F"][4],
        cb_map["bussac_k0.70"],
        cb_map["bussac_k0.50"],
        cb_map["bussac_k0.35"],
        cb_map["bussac_k0.30"],
        cb_map["assumed_f0.20"],
        cb_map["assumed_f0.10"],
        cb_map["assumed_quasi_int"],
    ]
    y_pos = np.arange(len(labels_s))
    colors_s = ["C3", "C1", "C1", "C0", "C0", "C0", "C0", "C4", "C4", "C2"]
    ax.barh(y_pos, vals_s, color=colors_s, alpha=0.85, edgecolor="k", lw=0.5)
    ax.axvline(1.12, color="k", ls="--", lw=1.3, label="SF anchor (1.12)")
    ax.axvspan(2.0, 2.2, color="green", alpha=0.16, label="AUG expt (2.0–2.2)")
    for i, v in enumerate(vals_s):
        ax.text(v + 0.03, i, f"{v:.3f} ({v-1.12:+.3f})", va="center", fontsize=6.5)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels_s, fontsize=7.3)
    ax.set_ylim(-1.15, len(labels_s) - 0.35)
    ax.set_xlim(0.0, 2.55)
    ax.set_xlabel("Full 2F+FLR threshold $\\beta_{p,c}$ ($H=7.9\\times10^7$)")
    ax.set_title("(c) Baseline & assumed drive sensitivity cases")
    ax.legend(fontsize=6.3, loc="lower right", ncol=2)
    ax.grid(True, alpha=0.25, axis="x")

    plt.tight_layout()
    plt.savefig(os.path.join(FIGS, "fig1_linear_twofluid_bpc.png"), dpi=160)
    plt.close()

    # ------------------------------------------------------------------
    # Fig 2: Long-time post-transient 2D MHD traces at baseline chi_perp/nu = 0.40
    # ------------------------------------------------------------------
    tr = np.load(os.path.join(RES, "helical2d_traces.npz"))
    fig, axs = plt.subplots(1, 3, figsize=(15.8, 4.5))

    ax = axs[0]
    m_tr = [
        ("single_fluid",     "Single-fluid (steady 0.884)",   "C0", "-"),
        ("ion_diamag_GVon",  "i-$\\omega_{*i}$ GV-on (0.903)", "C2", "-."),
        ("electron_2F_Yu24", "e-2F $T_i=0$ (0.979)",          "C1", "--"),
        ("full_2F_GVoff",    "Full 2F GV-off (0.981)",        "C4", ":"),
        ("full_2F_FLR_GVon", "Full 2F+FLR GV-on (0.989)",     "C3", "-"),
    ]
    for mk, lbl, col, ls in m_tr:
        pfx = f"{mk}_bc0.016"
        ax.plot(tr[f"{pfx}_t"], tr[f"{pfx}_q0"], color=col, ls=ls, lw=1.7, label=lbl)
    ax.axhline(1.0, color="gray", ls=":", lw=0.9)
    ax.axhline(0.76, color="k", ls="--", lw=0.8, alpha=0.5)
    ax.set_xlabel("Time $t / \\tau_A$")
    ax.set_ylabel("Central safety factor $q_0(t)$")
    ax.set_title("(a) Steady saturation ($H=1500, P_m=10, \\chi_\\perp/\\nu=0.40, \\beta_c=0.016$)")
    ax.set_ylim(0.74, 1.05)
    ax.legend(fontsize=6.3, loc="lower right")
    ax.grid(True, alpha=0.25)

    ax = axs[1]
    ax.plot(tr["single_fluid_bc0.003_t"], tr["single_fluid_bc0.003_q0"], "C0-", lw=1.6,
            label="SF $P_m=10, \\beta_c=0.003$ (steady FP 0.965)")
    ax.plot(tr["full_2F_FLR_GVon_bc0.003_t"], tr["full_2F_FLR_GVon_bc0.003_q0"], "C3-", lw=1.5,
            label="2F $P_m=10, \\beta_c=0.003$ (ST window)")
    ax.plot(tr["Pm1_cpf0.40_single_fluid_t"], tr["Pm1_cpf0.40_single_fluid_q0"], "C0--", lw=1.3, alpha=0.85,
            label="SF $P_m=1, \\beta_c=0.016$ (ST limit cycle)")
    ax.plot(tr["Pm1_cpf0.40_full_2F_FLR_GVon_t"], tr["Pm1_cpf0.40_full_2F_FLR_GVon_q0"], "C3--", lw=1.6, alpha=0.85,
            label="2F $P_m=1, \\beta_c=0.016$ (steady FP 0.959)")
    ax.axhline(1.0, color="gray", ls=":", lw=0.9)
    ax.set_xlabel("Time $t / \\tau_A$")
    ax.set_ylabel("Central safety factor $q_0(t)$")
    ax.set_title("(b) Sustained sawtooth cycles vs. steady FP ($\\chi_\\perp/\\nu=0.40$)")
    ax.set_ylim(0.75, 1.05)
    ax.legend(fontsize=6.2, loc="lower right")
    ax.grid(True, alpha=0.25)

    ax = axs[2]
    ax.plot(tr["Pm1400_cpf0.40_full_2F_FLR_GVon_t"], tr["Pm1400_cpf0.40_full_2F_FLR_GVon_q0"],
            "C3-", lw=1.8, label="2F $\\chi_\\perp/\\nu=0.40$ (decays $\\to 0.812$)")
    ax.plot(tr["Pm1400_cpf0.40_single_fluid_t"], tr["Pm1400_cpf0.40_single_fluid_q0"],
            "C0-", lw=1.6, label="SF $\\chi_\\perp/\\nu=0.40$ ($\\to 0.765$)")
    ax.plot(tr["Pm1400_cpf0.02_full_2F_FLR_GVon_t"], tr["Pm1400_cpf0.02_full_2F_FLR_GVon_q0"],
            "C3--", lw=1.8, label="2F $\\chi_\\perp/\\nu=0.02$ (FP $\\to 0.978$)")
    ax.plot(tr["Pm1400_cpf0.02_single_fluid_t"], tr["Pm1400_cpf0.02_single_fluid_q0"],
            "C0--", lw=1.6, label="SF $\\chi_\\perp/\\nu=0.02$ ($\\to 0.817$)")
    ax.axhline(1.0, color="gray", ls=":", lw=0.9)
    ax.axhline(0.76, color="k", ls="--", lw=0.8, alpha=0.5)
    ax.set_xlabel("Time $t / \\tau_A$")
    ax.set_ylabel("Central safety factor $q_0(t)$")
    ax.set_title("(c) $P_m=1400$ saturation ($H=1500, \\beta_c=0.016$)")
    ax.set_ylim(0.65, 1.06)
    ax.legend(fontsize=6.4, loc="lower right")
    ax.grid(True, alpha=0.25)

    plt.tight_layout()
    plt.savefig(os.path.join(FIGS, "fig2_helical2d_traces.png"), dpi=160)
    plt.close()

    # ------------------------------------------------------------------
    # Fig 3: Post-transient 2D phase diagram (chi_perp/nu=0.40), 5-model ablation, P_m scan
    # ------------------------------------------------------------------
    sc = load_csv(os.path.join(RES, "helical2d_scan.csv"))
    pm = load_csv(os.path.join(RES, "helical2d_Pm.csv"))

    fig, axs = plt.subplots(1, 3, figsize=(15.8, 4.6))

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
            s_arr = [sc["state"][i] for i in idx]
            ord_i = np.argsort(b_arr)
            b_s, f_s = b_arr[ord_i], f_arr[ord_i]
            st_s = [s_arr[j] for j in ord_i]
            ax.plot(b_s, f_s, color=col, ls=ls, marker=mk_sym, ms=5.5, lw=1.6,
                    alpha=0.55 + 0.15 * (Hv >= 1500) + 0.15 * (Hv >= 3000),
                    label=f"{lbl_m} $H={int(Hv)}$")
            for bv, fv, sv in zip(b_s, f_s, st_s):
                if sv == "ST":
                    ax.plot(bv, fv, marker=mk_sym, ms=8.5, mfc="white", mec=col, mew=1.8, zorder=7)
    ax.plot([], [], "ko", mfc="white", ms=7.5, mew=1.5, label="Hollow = sustained ST")
    ax.axhline(0.0, color="gray", lw=0.7)
    ax.axhline(1.0, color="gray", ls=":", lw=0.8)
    ax.set_xlabel("Curvature drive $\\beta_c$")
    ax.set_ylabel("Saturated $F_{\\rm FP}$ ($Q_4$)")
    ax.set_title("(a) Post-transient $F_{\\rm FP}(\\beta_c, H)$ ($P_m=10, \\chi_\\perp/\\nu=0.40$)")
    ax.legend(fontsize=6.2, ncol=2, loc="lower right")
    ax.grid(True, alpha=0.25)

    ax = axs[1]
    m_ab = [
        ("single_fluid",     "Single-fluid",         "C0", "-"),
        ("ion_diamag_GVon",  "i-$\\omega_{*i}$ (GV on)", "C2", "-."),
        ("electron_2F_Yu24", "e-2F ($T_i=0$, Yu24)", "C1", "--"),
        ("full_2F_GVoff",    "Full 2F (GV off)",     "C4", ":"),
        ("full_2F_FLR_GVon", "Full 2F+FLR (GV on)",  "C3", "-"),
    ]
    for mk, lbl, col, ls in m_ab:
        idx = [i for i in range(len(sc["H"])) if sc["H"][i] == 1500.0 and sc["model"][i] == mk]
        b_arr = np.array([sc["beta_c"][i] for i in idx])
        q_arr = np.array([sc["q0_mean"][i] for i in idx])
        qe_arr = np.array([sc["q0_std"][i] for i in idx])
        st_arr = [sc["state"][i] for i in idx]
        ord_i = np.argsort(b_arr)
        ax.errorbar(b_arr[ord_i], q_arr[ord_i], yerr=qe_arr[ord_i], color=col, ls=ls, marker="o",
                    ms=4.8, lw=1.7, capsize=2.5, label=lbl)
        for j in ord_i:
            if st_arr[j] == "ST":
                ax.plot(b_arr[j], q_arr[j], "o", ms=8.0, mfc="white", mec=col, mew=1.7, zorder=7)
    ax.axhline(1.0, color="gray", ls=":", lw=0.8)
    ax.axhline(0.76, color="k", ls="--", lw=0.7, alpha=0.5)
    ax.set_xlabel("Curvature drive $\\beta_c$")
    ax.set_ylabel("Saturated $\\langle q_0 \\rangle_{Q_4} \\pm \\sigma(q_0)$")
    ax.set_title("(b) 5-model ablation ($H=1500, P_m=10, \\chi_\\perp/\\nu=0.40$)")
    ax.set_ylim(0.80, 1.02)
    ax.legend(fontsize=6.4, loc="lower left")
    ax.grid(True, alpha=0.25)

    ax = axs[2]
    for mname, lbl, col, ls in [
        ("single_fluid",     "SF ($\\chi_\\perp/\\nu=0.40$)", "C0", "--"),
        ("full_2F_FLR_GVon", "2F ($\\chi_\\perp/\\nu=0.40$)", "C3", "-"),
    ]:
        idx = [i for i in range(len(pm["P_m"])) if pm["model"][i] == mname and abs(pm["chi_perp_fac"][i] - 0.40) < 1e-6]
        p_arr = np.array([pm["P_m"][i] for i in idx])
        q_arr = np.array([pm["q0_mean"][i] for i in idx])
        qe_arr = np.array([pm["q0_std"][i] for i in idx])
        st_arr = [pm["state"][i] for i in idx]
        ord_i = np.argsort(p_arr)
        ax.errorbar(p_arr[ord_i], q_arr[ord_i], yerr=qe_arr[ord_i], color=col, ls=ls, marker="s",
                    ms=6.0, lw=2.0, capsize=3.0, label=lbl)
        for j in ord_i:
            if st_arr[j] == "ST":
                ax.plot(p_arr[j], q_arr[j], "s", ms=8.5, mfc="white", mec=col, mew=1.8, zorder=7)
    for mname, lbl, col in [
        ("single_fluid",     "SF ($\\chi_\\perp/\\nu=0.02, P_m=1400$)", "C0"),
        ("full_2F_FLR_GVon", "2F ($\\chi_\\perp/\\nu=0.02, P_m=1400$)", "C3"),
    ]:
        idx = [i for i in range(len(pm["P_m"])) if pm["model"][i] == mname and abs(pm["chi_perp_fac"][i] - 0.02) < 1e-6]
        if idx:
            i = idx[0]
            ax.plot(pm["P_m"][i], pm["q0_mean"][i], "D", color=col, mec="k", ms=7.5, zorder=8, label=lbl)
    ax.set_xscale("log")
    ax.axhline(1.0, color="gray", ls=":", lw=0.8)
    ax.axhline(0.76, color="k", ls="--", lw=0.7, alpha=0.5)
    ax.set_xlabel("Magnetic Prandtl number $P_m = \\nu / \\eta$")
    ax.set_ylabel("Saturated $\\langle q_0 \\rangle_{Q_4} \\pm \\sigma(q_0)$")
    ax.set_title("(c) Saturated $P_m$ scan ($H=1500, \\beta_c=0.016$)")
    ax.set_ylim(0.74, 1.03)
    ax.legend(fontsize=6.2, loc="lower left")
    ax.grid(True, alpha=0.25, which="both")

    plt.tight_layout()
    plt.savefig(os.path.join(FIGS, "fig3_helical2d_phase.png"), dpi=160)
    plt.close()

    # ------------------------------------------------------------------
    # Fig 4: Long-time convergence & energy conservation + linear P_m plateau
    # ------------------------------------------------------------------
    cv = load_csv(os.path.join(RES, "helical2d_conv.csv"))
    lpm = load_csv(os.path.join(RES, "linear_bpc_vs_Pm.csv"))
    hsum = json.load(open(os.path.join(RES, "helical2d_summary.json")))

    fig, axs = plt.subplots(1, 2, figsize=(13.2, 4.4))

    ax = axs[0]
    labels_c, q_c, qe_c, col_c = [], [], [], []
    for i in range(len(cv["model"])):
        tag = "2F" if "full" in cv["model"][i] else "SF"
        sub = ""
        if cv["beta_c"][i] < 0.01:
            sub = "\n$b_c$=0.003"
        elif cv["P_m"][i] < 5.0:
            sub = "\n$P_m$=1"
        labels_c.append(f"{tag}{sub}\n$N_r$={int(cv['N_r'][i])},M={int(cv['M'][i])}\n$dt$={cv['dt'][i]:.3f}")
        q_c.append(cv["q0_mean"][i])
        qe_c.append(cv["q0_std"][i])
        col_c.append("C3" if tag == "2F" else "C0")
    xc = np.arange(len(labels_c))
    ax.bar(xc, q_c, yerr=qe_c, color=col_c, alpha=0.84, edgecolor="k", lw=0.5, capsize=3.0)
    for i, v in enumerate(q_c):
        ax.text(i, v + qe_c[i] + 0.007, f"{v:.3f}", ha="center", fontsize=6.2)
    ax.set_xticks(xc)
    ax.set_xticklabels(labels_c, fontsize=5.8)
    ax.set_ylim(0.76, 1.05)
    ax.set_ylabel("Saturated $\\langle q_0 \\rangle_{Q_4} \\pm \\sigma(q_0)$ ($t=2400$)")
    d_sf = hsum["ideal_energy_drift"].get("Ideal single-fluid (bc=0)", np.nan)
    d_2f = hsum["ideal_energy_drift"].get("Ideal 2F+GV+rho_s (bc=0)", np.nan)
    ax.set_title(f"(a) Long-time convergence (ideal $|\\Delta E/E_0|$: SF {d_sf:.1e}, 2F {d_2f:.1e})")
    ax.grid(True, alpha=0.25, axis="y")

    ax = axs[1]
    ax.semilogx(lpm["P_m"], lpm["bpc_single_fluid"], "C0-o", lw=1.9, label="Single-fluid (1.120)")
    ax.semilogx(lpm["P_m"], lpm["bpc_electron_2F_Yu24"], "C1--s", lw=1.8, label="e-2F ($T_i=0$, Yu 2024)")
    ax.semilogx(lpm["P_m"], lpm["bpc_full_2F_FLR_GVon"], "C3-^", lw=2.0, label="Full 2F+FLR (1.128)")
    ax.axvline(1400.0, color="gray", ls=":", lw=1.2)
    ax.text(1250.0, 1.112, "AUG $P_m\\!\\simeq\\!1400$", rotation=90, fontsize=7.2, color="gray", ha="right")
    ax.set_ylim(1.105, 1.140)
    ax.set_xlabel("Magnetic Prandtl number $P_m$")
    ax.set_ylabel("Linear threshold $\\beta_{p,c}$")
    ax.set_title("(b) Linear $P_m$ plateau (unreduced Bussac, $H=7.9\\times 10^7$)")
    ax.legend(fontsize=7.2, loc="upper left")
    ax.grid(True, alpha=0.25, which="both")

    plt.tight_layout()
    plt.savefig(os.path.join(FIGS, "fig4_convergence_energy.png"), dpi=160)
    plt.close()

    # ------------------------------------------------------------------
    # Fig 5: Perpendicular diffusivity (chi_perp/nu) sensitivity at P_m = 10
    # ------------------------------------------------------------------
    chi_csv = os.path.join(RES, "helical2d_chi_scan.csv")
    mh_csv = os.path.join(RES, "helical2d_chi_multiH.csv")
    chi_npz = os.path.join(RES, "helical2d_chi_traces.npz")
    if os.path.isfile(chi_csv) and os.path.isfile(mh_csv) and os.path.isfile(chi_npz):
        cs = load_csv(chi_csv)
        mh = load_csv(mh_csv)
        ctr = np.load(chi_npz)

        fig, axs = plt.subplots(1, 3, figsize=(16.0, 4.6))

        # Panel (a): Long-time traces to t=4800 at H=1500, P_m=10 showing cpf=0.10 inversion vs cpf=0.20, 1.00
        ax = axs[0]
        ax.plot(ctr["single_fluid_cpf0.10_bc0.016_t"], ctr["single_fluid_cpf0.10_bc0.016_q0"],
                "C0-", lw=1.4, label="SF $\\chi_\\perp/\\nu=0.10, \\beta_c=0.016$ (ST $\\Delta q_0=0.049$)")
        ax.plot(ctr["full_2F_FLR_GVon_cpf0.10_bc0.016_t"], ctr["full_2F_FLR_GVon_cpf0.10_bc0.016_q0"],
                "C3-", lw=1.8, label="2F $\\chi_\\perp/\\nu=0.10, \\beta_c=0.016$ (steady FP 0.971)")
        ax.plot(ctr["full_2F_FLR_GVon_cpf0.10_bc0.003_t"], ctr["full_2F_FLR_GVon_cpf0.10_bc0.003_q0"],
                "C2-", lw=1.6, label="2F $\\chi_\\perp/\\nu=0.10, \\beta_c=0.003$ (damps $\\to 0.929$)")
        ax.plot(ctr["full_2F_FLR_GVon_cpf0.20_bc0.003_t"], ctr["full_2F_FLR_GVon_cpf0.20_bc0.003_q0"],
                "C1--", lw=1.0, alpha=0.85, label="2F $\\chi_\\perp/\\nu=0.20, \\beta_c=0.003$ (ST $\\Delta q_0=0.152$)")
        ax.axhline(1.0, color="gray", ls=":", lw=0.8)
        ax.set_xlabel("Time $t / \\tau_A$")
        ax.set_ylabel("Central safety factor $q_0(t)$")
        ax.set_title("(a) $P_m=10, H=1500$ traces at $\\chi_\\perp/\\nu = 0.10$ vs $0.20$")
        ax.set_xlim(0, 4800)
        ax.set_ylim(0.80, 1.05)
        ax.legend(fontsize=6.0, loc="lower right")
        ax.grid(True, alpha=0.25)

        # Panel (b): H=1500, P_m=10 saturated <q0> vs chi_perp/nu for bc=0.003 and bc=0.016 (longest t_end per point)
        ax = axs[1]
        def pick_longest(table, H_t, mname, bc_t):
            best = {}
            for i in range(len(table["model"])):
                if table["H"][i] == H_t and table["model"][i] == mname and abs(table["beta_c"][i] - bc_t) < 1e-9:
                    cpf = float(table["chi_perp_fac"][i])
                    if cpf not in best or table["t_end"][i] > table["t_end"][best[cpf]]:
                        best[cpf] = i
            cpfs = sorted(best.keys())
            idxs = [best[c] for c in cpfs]
            return (np.array(cpfs),
                    np.array([table["q0_mean"][i] for i in idxs]),
                    np.array([table["q0_std"][i] for i in idxs]),
                    [table["state"][i] for i in idxs])

        curves = [
            ("single_fluid",     0.016, "C0", "--", "s", "SF $\\beta_c=0.016$"),
            ("full_2F_FLR_GVon", 0.016, "C3", "-",  "o", "2F $\\beta_c=0.016$"),
            ("single_fluid",     0.003, "C0", ":",  "^", "SF $\\beta_c=0.003$"),
            ("full_2F_FLR_GVon", 0.003, "C1", "-.", "D", "2F $\\beta_c=0.003$"),
        ]
        for mname, bc_t, col, ls, mk, lbl in curves:
            cpfs, qm, qs, sts = pick_longest(cs, 1500.0, mname, bc_t)
            ax.errorbar(cpfs, qm, yerr=qs, color=col, ls=ls, marker=mk, ms=5.5, lw=1.7, capsize=2.5, label=lbl)
            for c, qv, st in zip(cpfs, qm, sts):
                if st == "ST":
                    ax.plot(c, qv, marker=mk, ms=8.5, mfc="white", mec=col, mew=1.8, zorder=7)
        ax.plot([], [], "ko", mfc="white", ms=7.0, mew=1.5, label="Hollow = sustained ST")
        ax.set_xscale("log")
        ax.axhline(1.0, color="gray", ls=":", lw=0.8)
        ax.set_xlabel("Diffusivity ratio $\\chi_\\perp / \\nu$ ($P_m = 10, H = 1500$)")
        ax.set_ylabel("Saturated $\\langle q_0 \\rangle_{Q_4} \\pm \\sigma(q_0)$")
        ax.set_title("(b) Regime dependence on $\\chi_\\perp / \\nu$ ($H=1500$)")
        ax.set_ylim(0.80, 1.05)
        ax.legend(fontsize=6.1, loc="lower left", ncol=2)
        ax.grid(True, alpha=0.25, which="both")

        # Panel (c): Cross-Hartmann collapse with absolute chi_perp = (chi_perp/nu)*sqrt(P_m)/H
        ax = axs[2]
        # Plot SF bc=0.016 and 2F bc=0.003 sawtooth amplitude (q0_std) vs absolute chi_perp across H=500, 1500, 3000
        for Hv, mk in [(500.0, "s"), (1500.0, "o"), (3000.0, "^")]:
            for mname, bc_t, col, ls, tag in [
                ("single_fluid",     0.016, "C0", "--", "SF $b_c=0.016$"),
                ("full_2F_FLR_GVon", 0.003, "C3", "-",  "2F $b_c=0.003$"),
            ]:
                best = {}
                for i in range(len(mh["model"])):
                    if mh["H"][i] == Hv and mh["model"][i] == mname and abs(mh["beta_c"][i] - bc_t) < 1e-9:
                        cpf = float(mh["chi_perp_fac"][i])
                        if cpf not in best or mh["t_end"][i] > mh["t_end"][best[cpf]]:
                            best[cpf] = i
                if not best:
                    continue
                idxs = [best[c] for c in sorted(best.keys())]
                xp = np.array([mh["chi_perp"][i] for i in idxs])
                sig = np.array([mh["q0_std"][i] for i in idxs])
                sts = [mh["state"][i] for i in idxs]
                ord_i = np.argsort(xp)
                ax.plot(xp[ord_i], sig[ord_i], color=col, ls=ls, marker=mk, ms=5.5, lw=1.4,
                        alpha=0.65 + 0.15 * (Hv >= 1500) + 0.15 * (Hv >= 3000),
                        label=f"{tag} $H={int(Hv)}$")
                for j in ord_i:
                    if sts[j] == "ST":
                        ax.plot(xp[j], sig[j], marker=mk, ms=8.5, mfc="white", mec=col, mew=1.8, zorder=7)
        ax.axvspan(2.11e-4, 4.22e-4, color="gold", alpha=0.18, label="$\\chi_\\perp$ crossover")
        ax.set_xscale("log")
        ax.set_xlabel("Absolute diffusivity $\\chi_\\perp = (\\chi_\\perp/\\nu)\\sqrt{P_m}/H$")
        ax.set_ylabel("Late-time fluctuation $\\sigma(q_0)$ ($Q_4$)")
        ax.set_title("(c) Multi-$H$ collapse vs. absolute $\\chi_\\perp$ ($P_m=10$)")
        ax.set_ylim(-0.004, 0.092)
        ax.legend(fontsize=5.8, ncol=2, loc="upper right")
        ax.grid(True, alpha=0.25, which="both")

        plt.tight_layout()
        plt.savefig(os.path.join(FIGS, "fig5_chi_perp_sensitivity.png"), dpi=160)
        plt.close()
        print("Generated 5 figures in", FIGS)
    else:
        print("Generated 4 figures in", FIGS, "(fig5 skipped: chi_perp CSV/NPZ not found)")


if __name__ == "__main__":
    main()
