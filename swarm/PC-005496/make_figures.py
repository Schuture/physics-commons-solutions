"""Generate clean publication-grade summary figures for submission/PC-005496/."""
import csv
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from rheology_analysis import (
    load_csv, fene_cr_shear, fene_p_shear, fene_cr_uniaxial_ext,
    fene_p_uniaxial_ext, maxwell_saos, zimm_d1_saos,
)

DIR = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(DIR, "data")


def load_err(name):
    with open(os.path.join(DATA, name)) as f:
        rows = list(csv.DictReader(f))
    return (
        np.array([float(r["x"]) for r in rows]),
        np.array([float(r["y"]) for r in rows]),
        np.array([float(r.get("y_err", 0.0)) for r in rows]),
    )


def zimm_m(ep, lz, M, L):
    k = np.arange(1, M + 1, dtype=float)
    lk = lz * k ** (-1.5)
    return (ep * lk / lk.sum()).tolist(), lk.tolist()


def main():
    rf = json.load(open(os.path.join(DATA, "rheology_fits.json")))
    sm = json.load(open(os.path.join(DATA, "smooth_results.json")))
    ab = json.load(open(os.path.join(DATA, "abrupt_results.json")))
    un = json.load(open(os.path.join(DATA, "unified_results.json")))

    f1 = rf["fluid1"]["params"]
    p3_1 = rf["fluid1"]["saos_models"]["prony_3"]
    f2 = rf["fluid2"]["params"]
    p3_2 = rf["fluid2"]["saos_models"]["prony_3"]

    plt.rcParams.update({"font.size": 9, "axes.labelsize": 9.5, "legend.fontsize": 7.5, "lines.linewidth": 1.6})

    # ------------------------------------------------------------------
    # Figure 1: Rheology comparison (SAOS, Psi1, CaBER eta_ext) for Fluid 1
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(12.6, 3.7))
    w_gp, gp1, _ = load_err("f1_Gp.csv")
    w_gpp, gpp1, _ = load_err("f1_Gpp.csv")
    gppp1 = gpp1 - rf["fluid1"]["eta_s_meas"] * w_gpp
    mg = w_gp < 300; mgb = (w_gpp < 300) & (gppp1 > 0.05)
    wg = np.geomspace(0.4, 300, 200)

    ax = axes[0]
    ax.loglog(w_gp[mg], gp1[mg], "ko", ms=4.5, label=r"$G'$ exp.")
    ax.loglog(w_gpp[mgb], gppp1[mgb], "s", mfc="none", mec="k", ms=4.5, label=r"$G'' - \eta_s\omega$ exp.")
    gp_z, gpp_z = zimm_d1_saos(wg, f1["eta_p"], f1["lam_z"], f1["chi"])
    ax.loglog(wg, gp_z, "C0--", lw=1.2, alpha=0.8, label=r"Zimm D1 ($\lambda_z=0.227$ s)")
    ax.loglog(wg, gpp_z, "C0--", lw=1.2, alpha=0.8)
    gp_p3, gpp_p3 = maxwell_saos(wg, p3_1["ep"], p3_1["lam"])
    ax.loglog(wg, gp_p3, "C3-", label=r"Prony-3 ($\lambda_1=0.216,\lambda_{2,3}=0.023$)")
    ax.loglog(wg, gpp_p3, "C3-")
    gp_z8, gpp_z8 = maxwell_saos(wg, *zimm_m(f1["eta_p"], f1["lam_z"], 8, f1["L"])[:2])
    ax.loglog(wg, gp_z8, "C2-.", label=r"$\theta$-Zimm $M=8$ (0 free)")
    ax.loglog(wg, gpp_z8, "C2-.")
    ax.set_ylim(5e-3, 120); ax.set_xlabel(r"$\omega$ [rad/s]"); ax.set_ylabel(r"$G',\, G'' - \eta_s\omega$ [Pa]")
    ax.set_title("(A) Fluid 1 SAOS"); ax.legend(loc="lower right", frameon=False, fontsize=6.5); ax.grid(alpha=0.25)

    ax = axes[1]
    g_p, psi, pe = load_err("f1_Psi1.csv")
    mp = psi < 0.20
    gg = np.geomspace(10, 1100, 200)
    ax.errorbar(g_p[mp], psi[mp], yerr=pe[mp], fmt="ko", ms=4, capsize=2, label=r"Exp. $\Psi_1$")
    ax.axhline(2 * f1["eta_p"] * f1["lam_z"], color="gray", ls=":", label=r"Oldroyd-B($\lambda_z$)=0.365")
    ax.semilogx(gg, fene_cr_shear(gg, f1["eta_p"], f1["lam_z"], f1["L"])[2], "C0-", label=r"mFENE-CR($\lambda_z$)")
    ax.semilogx(gg, fene_cr_shear(gg, f1["eta_p"], f1["lam_N1"], f1["L"])[2], "C1--", label=r"mFENE-CR($\lambda_{N_1}$)")
    ep_p3, lk_p3 = p3_1["ep"], p3_1["lam"]
    ax.semilogx(gg, sum(fene_cr_shear(gg, e, l, f1["L"])[2] for e, l in zip(ep_p3, lk_p3)), "C3-", label="Prony-3 mFENE-CR")
    ep_z8, lk_z8 = zimm_m(f1["eta_p"], f1["lam_z"], 8, f1["L"])
    ax.semilogx(gg, sum(fene_cr_shear(gg, e, l, f1["L"])[2] for e, l in zip(ep_z8, lk_z8)), "C2-.", label=r"$\theta$-Zimm $M=8$ mFENE-CR")
    ax.semilogx(gg, sum(fene_cr_shear(gg, e, l, f1["L"])[2] for e, l in zip(f1["ep_2m"], f1["lam_2m"])), "C4:", label="Hu 2-mode FENE-CR")
    ax.set_xlabel(r"$\dot\gamma$ [s$^{-1}$]"); ax.set_ylabel(r"$\Psi_1$ [Pa s$^2$]")
    ax.set_ylim(0, 0.42); ax.set_title(r"(B) Fluid 1 $\Psi_1(\dot\gamma)$"); ax.legend(loc="upper right", frameon=False); ax.grid(alpha=0.25)

    ax = axes[2]
    edx, etx, _ = load_err("f1_eta_ext_exp.csv")
    edg = np.geomspace(0.3, 40, 220)
    ax.loglog(edx, etx, "ko", ms=3.5, label="CaBER exp.")
    ax.loglog(edg, 3 * f1["eta_s"] + fene_cr_uniaxial_ext(edg, f1["eta_p"], f1["lam_z"], f1["L"]), "C0-", label=r"mFENE-CR($\lambda_z$)")
    ax.loglog(edg, 3 * f1["eta_s"] + fene_cr_uniaxial_ext(edg, f1["eta_p"], f1["lam_N1"], f1["L"]), "C1--", label=r"mFENE-CR($\lambda_{N_1}$)")
    ax.loglog(edg, 3 * f1["eta_s"] + sum(fene_cr_uniaxial_ext(edg, e, l, f1["L"]) for e, l in zip(ep_p3, lk_p3)), "C3-", label="Prony-3 mFENE-CR")
    ax.loglog(edg, 3 * f1["eta_s"] + sum(fene_cr_uniaxial_ext(edg, e, l, f1["L"]) for e, l in zip(ep_z8, lk_z8)), "C2-.", label=r"$\theta$-Zimm $M=8$ mFENE-CR")
    ax.loglog(edg, 3 * f1["eta_s"] + sum(fene_cr_uniaxial_ext(edg, e, l, f1["L"]) for e, l in zip(f1["ep_2m"], f1["lam_2m"])), "C4:", label="Hu 2-mode FENE-CR")
    ax.axvline(2.80, color="gray", ls=":", lw=0.9)
    ax.set_xlabel(r"$\dot\epsilon$ [s$^{-1}$]"); ax.set_ylabel(r"$\eta_{\rm ext}$ [Pa s]")
    ax.set_ylim(3, 5000); ax.set_title(r"(C) Fluid 1 CaBER $\eta_{\rm ext}(\dot\epsilon)$"); ax.legend(loc="lower right", frameon=False); ax.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(DIR, "fig1_rheology.png"), dpi=160)
    plt.close(fig)

    # ------------------------------------------------------------------
    # Figure 2: Cross-geometry pressure drops (Fluid 1 & Fluid 2)
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(2, 3, figsize=(12.8, 7.2))
    c_map = [
        ("R1_mFENECR_lam_z", "mFENECR_lam_z", r"mFENE-CR($\lambda_z$)", "C0", "-"),
        ("R3_mFENECR_lam_N1", "mFENECR_lam_N1", r"mFENE-CR($\lambda_{N_1}$)", "C1", "--"),
        ("M3_Prony_mFENECR", "Prony3_mFENECR", "Prony-3 mFENE-CR", "C3", "-"),
        ("M8_Zimm_mFENECR", "Zimm8_mFENECR", r"$\theta$-Zimm $M=8$", "C2", "-."),
        ("R4_mFENECR_lam_bar1_zimm", "mFENECR_lam_bar1", r"mFENE-CR($\chi\lambda_z$)", "C5", ":"),
    ]

    # (0,0) F1 Smooth 4:1 C
    ax = axes[0, 0]
    x, y, e = load_err("f1_smoothC_norm_flush.csv")
    ax.errorbar(x, y, yerr=e, fmt="ko", ms=4.5, capsize=2, label="Exp. flush", zorder=5)
    hx, hy, _ = load_err("f1_smoothC_norm_sim_lz.csv")
    ax.plot(hx, hy, "s", mfc="none", mec="C0", ms=4, label=r"Hu COMSOL($\lambda_z$)")
    for sk, _, lbl, col, ls in c_map:
        cv = sm["f1_curves"][sk]
        ax.plot(cv["De_z"], cv["C_norm"], color=col, ls=ls, label=lbl)
    ax.axhline(1.0, color="gray", ls=":", lw=0.8)
    ax.set_xlabel(r"$De_z$"); ax.set_ylabel(r"$\Delta \mathcal{P}$")
    ax.set_ylim(0.50, 1.15); ax.set_title("(A) F1 Smooth 4:1 C (Fig. 4B)")
    ax.legend(loc="upper right", frameon=False, fontsize=6.5); ax.grid(alpha=0.25)

    # (0,1) F1 Smooth 1:4 E
    ax = axes[0, 1]
    x, y, e = load_err("f1_smoothE_norm_flush.csv")
    m = x > 0.20
    ax.errorbar(x[m], y[m], yerr=e[m], fmt="ko", ms=4, capsize=2, label="Exp. flush", zorder=5)
    for sk, _, lbl, col, ls in c_map:
        cv = sm["f1_curves"][sk]
        ax.plot(cv["De_z"], cv["E_norm"], color=col, ls=ls, label=lbl)
    ax.axhline(1.0, color="gray", ls=":", lw=0.8)
    ax.set_xlabel(r"$De_z$"); ax.set_ylabel(r"$\Delta \mathcal{P}$")
    ax.set_ylim(0.92, 1.52); ax.set_title("(B) F1 Smooth 1:4 E (Fig. 4E)"); ax.grid(alpha=0.25)

    # (0,2) F2 Smooth 4:1 C
    ax = axes[0, 2]
    x, y, e = load_err("f2_smoothC_norm_flush.csv")
    m = x > 0.12
    ax.errorbar(x[m], y[m], yerr=e[m], fmt="ko", ms=4.5, capsize=2, label="Exp. flush", zorder=5)
    hx2, hy2, _ = load_err("f2_smoothC_norm_sim.csv")
    ax.plot(hx2, hy2, "s", mfc="none", mec="C0", ms=4, label=r"Hu COMSOL($\lambda_z$)")
    for sk, _, lbl, col, ls in c_map:
        if sk in sm["f2_curves"]:
            cv = sm["f2_curves"][sk]
            ax.plot(cv["De_z"], cv["C_norm"], color=col, ls=ls, label=lbl)
        elif sk == "M8_Zimm_mFENECR":
            cv = sm["f2_curves"]["M4_Zimm_mFENECR"]
            ax.plot(cv["De_z"], cv["C_norm"], color=col, ls=ls, label=r"$\theta$-Zimm $M=4$")
    ax.axhline(1.0, color="gray", ls=":", lw=0.8)
    ax.set_xlabel(r"$De_z$"); ax.set_ylabel(r"$\Delta \mathcal{P}$")
    ax.set_ylim(0.50, 1.15); ax.set_title("(C) F2 Smooth 4:1 C (Fig. 17B)")
    ax.legend(loc="upper right", frameon=False, fontsize=6.5); ax.grid(alpha=0.25)

    def plot_ab(ax, ds_name, x_key, exp_fn, title, xlab, ylim, x_max=None, skip_zero_err=False):
        x, y, e = load_err(exp_fn)
        m = np.ones(len(x), bool)
        if x_max is not None:
            m &= (x <= x_max)
        if skip_zero_err:
            m &= (e > 0)
        ax.errorbar(x[m], y[m], yerr=e[m], fmt="ko", ms=4, capsize=2, label="Exp.", zorder=5)
        ex_key = {"f1_abruptC": "f1_abruptC", "f1_abruptCE_25p6": "f1_abruptCE", "f1_axisymCE": "f1_axisymCE"}[ds_name]
        for _, ak, lbl, col, ls in c_map:
            if ak in un["extra_abrupt"][ex_key]:
                d = un["extra_abrupt"][ex_key][ak]
                ax.plot(d["x"], d["dP_norm"], color=col, ls=ls, marker=".", ms=4, label=lbl)
            elif ak in ab[ds_name]:
                d = ab[ds_name][ak]
                ax.plot(d[x_key], d["dP_norm"], color=col, ls=ls, marker=".", ms=4, label=lbl)
        ax.axhline(1.0, color="gray", ls=":", lw=0.8)
        ax.set_xlabel(xlab); ax.set_ylabel(r"$\Delta \mathcal{P}$")
        ax.set_ylim(*ylim); ax.set_title(title); ax.grid(alpha=0.25)

    plot_ab(axes[1, 0], "f1_abruptC", "Wi_z", "f1_abruptC_norm_flush.csv", "(D) F1 Abrupt 4:1 C (Fig. 5B)", r"$Wi_z$", (0.82, 1.35))
    plot_ab(axes[1, 1], "f1_abruptCE_25p6", "De_z", "f1_abruptCE_25p6_flush.csv", "(E) F1 Abrupt 4:1:4 C-E (Fig. 6A)", r"$De_z$", (0.90, 1.25), x_max=1.30, skip_zero_err=True)
    plot_ab(axes[1, 2], "f1_axisymCE", "Wi_z", "f1_axisymCE_norm_rec.csv", "(F) F1 Axisym 4:1:4 C-E (Fig. 6G)", r"$Wi_z$", (0.85, 2.05), x_max=38.0)

    fig.tight_layout()
    fig.savefig(os.path.join(DIR, "fig2_cross_geometry.png"), dpi=160)
    plt.close(fig)

    # ------------------------------------------------------------------
    # Figure 3: Stress decomposition (Q=60 smooth 4:1 C vs 1:4 E) & model RMSE heatmap
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 3.8))
    ax = axes[0]
    models_sd = ["R1_mFENECR_lam_z", "M3_Prony_mFENECR", "M8_Zimm_mFENECR", "R3_mFENECR_lam_N1", "R1_FENEP_lam_z"]
    labels_sd = [r"mFENE-CR($\lambda_z$)", "Prony-3\nmFENE-CR", r"$\theta$-Zimm 8"+"\nmFENE-CR", r"mFENE-CR($\lambda_{N_1}$)", r"FENE-P($\lambda_z$)"]
    x_pos = np.arange(len(models_sd))
    w = 0.20
    # Show Q=100 2D decomposition normalized by 2D Carreau baseline (dP_ref_2d = dP_ref / 1.100 approx; exact 2D ref = 23.058 kPa!)
    dP_ref_2d_q100 = un.get("f1_sC_dP_ref_2d_Q100", 23057.76)
    solv = [sm["f1_curves"][m]["C_decomp_Q100"]["dP_solv"] / dP_ref_2d_q100 for m in models_sd]
    ss   = [sm["f1_curves"][m]["C_decomp_Q100"]["dP_SS"] / dP_ref_2d_q100 for m in models_sd]
    nse  = [sm["f1_curves"][m]["C_decomp_Q100"]["dP_NS_end"] / dP_ref_2d_q100 for m in models_sd]
    nsb  = [sm["f1_curves"][m]["C_decomp_Q100"]["dP_NS_bulk"] / dP_ref_2d_q100 for m in models_sd]
    ax.bar(x_pos - 1.5*w, solv, width=w, label="Solvent", color="C7")
    ax.bar(x_pos - 0.5*w, ss, width=w, label="Shear stress (SS)", color="C0")
    ax.bar(x_pos + 0.5*w, nse, width=w, label="NS end", color="C3")
    ax.bar(x_pos + 1.5*w, nsb, width=w, label="NS bulk", color="C2")
    ax.axhline(0, color="k", lw=0.7)
    ax.set_xticks(x_pos); ax.set_xticklabels(labels_sd, fontsize=7.5)
    ax.set_ylim(-0.38, 0.94)
    ax.set_ylabel(r"Component / $\Delta P_{\rm Carreau}$ (2D, $Q=100$)")
    ax.set_title("(A) Smooth 4:1 C Stress Decomposition")
    ax.legend(loc="upper left", ncol=2, frameon=False, fontsize=7); ax.grid(axis="y", alpha=0.25)

    # Heatmap of RMSE across datasets (exclude legend artifact on F1_aCE!)
    ax = axes[1]
    ds_keys = ["F1_sC", "F1_sE", "F1_sCE", "F1_aC", "F1_aCE", "F1_ax", "F2_sC", "F2_aC", "F2_aCE", "F2_ax"]
    row_keys = ["mFENECR_lam_z", "mFENECR_lam_bar1", "mFENECR_lam_N1", "Prony3_mFENECR", "Zimm4_mFENECR", "FENEP_lam_z"]
    row_lbls = [r"mFENE-CR($\lambda_z$)", r"mFENE-CR($\chi\lambda_z$)", r"mFENE-CR($\lambda_{N_1}$)", "Prony-3 mFENE-CR", r"$\theta$-Zimm 4 mFENE-CR", r"FENE-P($\lambda_z$)"]
    mat = np.full((len(row_keys), len(ds_keys)), np.nan)
    for i, rk in enumerate(row_keys):
        for j, dk in enumerate(ds_keys):
            if dk in un["grand_10dataset"][rk]["datasets"]:
                mat[i, j] = un["grand_10dataset"][rk]["datasets"][dk]["rmse"]
    cmap = plt.get_cmap("YlOrRd").copy()
    cmap.set_bad(color="#dddddd")
    im = ax.imshow(np.minimum(mat, 0.40), aspect="auto", cmap=cmap)
    ax.set_xticks(np.arange(len(ds_keys))); ax.set_xticklabels(ds_keys, rotation=30, ha="right", fontsize=8)
    ax.set_yticks(np.arange(len(row_keys))); ax.set_yticklabels(row_lbls, fontsize=8)
    for i in range(len(row_keys)):
        for j in range(len(ds_keys)):
            v = mat[i, j]
            if np.isnan(v):
                ax.text(j, i, "n/a", ha="center", va="center", fontsize=6.5, color="#555555")
            else:
                ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=6.8, color="white" if v > 0.22 else "black")
    fig.colorbar(im, ax=ax, label="RMSE (capped at 0.40)")
    ax.set_title("(B) 10-Dataset Flow RMSE (Zero $\\Delta P$ Tuning)")

    fig.tight_layout()
    fig.savefig(os.path.join(DIR, "fig3_decomp_scorecard.png"), dpi=160)
    plt.close(fig)
    print("Saved fig1_rheology.png, fig2_cross_geometry.png, fig3_decomp_scorecard.png")


if __name__ == "__main__":
    main()
