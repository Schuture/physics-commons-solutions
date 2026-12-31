"""Generate clean publication-grade summary figures for PC-005496."""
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
    ax.semilogx(gg, fene_cr_shear(gg, f1["eta_p"], f1["chi"] * f1["lam_z"], f1["L"])[2], "C5:", label=r"mFENE-CR($0.33\lambda_z$)")
    ax.semilogx(gg, fene_cr_shear(gg, f1["eta_p"], f1["lam_N1"], f1["L"])[2], "C1--", label=r"mFENE-CR($\lambda_{N_1}$)")
    ep_p3, lk_p3 = p3_1["ep"], p3_1["lam"]
    ax.semilogx(gg, sum(fene_cr_shear(gg, e, l, f1["L"])[2] for e, l in zip(ep_p3, lk_p3)), "C3-", label="Prony-3 mFENE-CR")
    ep_z8, lk_z8 = zimm_m(f1["eta_p"], f1["lam_z"], 8, f1["L"])
    ax.semilogx(gg, sum(fene_cr_shear(gg, e, l, f1["L"])[2] for e, l in zip(ep_z8, lk_z8)), "C2-.", label=r"$\theta$-Zimm $M=8$ mFENE-CR")
    ax.semilogx(gg, sum(fene_cr_shear(gg, e, l, f1["L"])[2] for e, l in zip(f1["ep_2m"], f1["lam_2m"])), "C4:", label="Hu 2-mode FENE-CR")
    ax.set_xlabel(r"$\dot\gamma$ [s$^{-1}$]"); ax.set_ylabel(r"$\Psi_1$ [Pa s$^2$]")
    ax.set_ylim(0, 0.42); ax.set_title(r"(B) Fluid 1 $\Psi_1(\dot\gamma)$"); ax.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.85, edgecolor="none", fontsize=6.8); ax.grid(alpha=0.25)

    ax = axes[2]
    edx, etx, _ = load_err("f1_eta_ext_exp.csv")
    edg = np.geomspace(0.3, 40, 220)
    ax.loglog(edx, etx, "ko", ms=3.5, label="CaBER exp.")
    ax.loglog(edg, 3 * f1["eta_s"] + fene_cr_uniaxial_ext(edg, f1["eta_p"], f1["lam_z"], f1["L"]), "C0-", label=r"mFENE-CR($\lambda_z$)")
    ax.loglog(edg, 3 * f1["eta_s"] + fene_cr_uniaxial_ext(edg, f1["eta_p"], f1["chi"] * f1["lam_z"], f1["L"]), "C5:", label=r"mFENE-CR($0.33\lambda_z$)")
    ax.loglog(edg, 3 * f1["eta_s"] + fene_cr_uniaxial_ext(edg, f1["eta_p"], f1["lam_N1"], f1["L"]), "C1--", label=r"mFENE-CR($\lambda_{N_1}$)")
    ax.loglog(edg, 3 * f1["eta_s"] + sum(fene_cr_uniaxial_ext(edg, e, l, f1["L"]) for e, l in zip(ep_p3, lk_p3)), "C3-", label="Prony-3 mFENE-CR")
    ax.loglog(edg, 3 * f1["eta_s"] + sum(fene_cr_uniaxial_ext(edg, e, l, f1["L"]) for e, l in zip(ep_z8, lk_z8)), "C2-.", label=r"$\theta$-Zimm $M=8$ mFENE-CR")
    ax.loglog(edg, 3 * f1["eta_s"] + sum(fene_cr_uniaxial_ext(edg, e, l, f1["L"]) for e, l in zip(f1["ep_2m"], f1["lam_2m"])), "C4:", label="Hu 2-mode FENE-CR")
    ax.axvline(2.80, color="gray", ls=":", lw=0.9)
    ax.set_xlabel(r"$\dot\epsilon$ [s$^{-1}$]"); ax.set_ylabel(r"$\eta_{\rm ext}$ [Pa s]")
    ax.set_ylim(3, 5000); ax.set_title(r"(C) Fluid 1 CaBER $\eta_{\rm ext}(\dot\epsilon)$"); ax.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.88, edgecolor="none", fontsize=6.6); ax.grid(alpha=0.25)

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

    # Heatmap of reduced chi^2 on identical 59 shared converged points (9 datasets) + pooled summaries
    ax = axes[1]
    sh59 = un["shared_4model_59pts"]["models"]
    sh57 = un["shared_4model_57pts_no_F2ax"]["models"]
    ds_keys = ["F1_sC", "F1_sE", "F1_sCE", "F1_aC", "F1_aCE", "F2_sC", "F2_aC", "F2_aCE", "F2_ax"]
    col_lbls = ds_keys + ["Pool(59)", "NoF2ax(57)"]
    row_keys = ["mFENECR_lam_z", "mFENECR_lam_bar1", "mFENECR_lam_N1", "Prony3_mFENECR", "Zimm4_mFENECR"]
    row_lbls = [r"mFENE-CR($\lambda_z$)", r"mFENE-CR($0.33\lambda_z$)", r"mFENE-CR($\lambda_{N_1}$)", "Prony-3 mFENE-CR", r"$\theta$-Zimm 4 mFENE-CR"]
    mat = np.zeros((len(row_keys), len(col_lbls)))
    for i, rk in enumerate(row_keys):
        for j, dk in enumerate(ds_keys):
            mat[i, j] = sh59[rk]["datasets"][dk]["chi2_red"]
        mat[i, -2] = sh59[rk]["pooled_chi2_red"]
        mat[i, -1] = sh57[rk]["pooled_chi2_red"]
    cmap = plt.get_cmap("YlOrRd")
    im = ax.imshow(np.log10(np.clip(mat, 0.2, 100.0)), aspect="auto", cmap=cmap, vmin=np.log10(0.2), vmax=np.log10(100.0))
    ax.axvline(len(ds_keys) - 0.5, color="k", lw=1.4)
    ax.set_xticks(np.arange(len(col_lbls))); ax.set_xticklabels(col_lbls, rotation=32, ha="right", fontsize=7.5)
    ax.set_yticks(np.arange(len(row_keys))); ax.set_yticklabels(row_lbls, fontsize=8)
    for i in range(len(row_keys)):
        for j in range(len(col_lbls)):
            v = mat[i, j]
            txt = f"{v:.0f}" if v >= 100.0 else (f"{v:.1f}" if v >= 10.0 else f"{v:.2f}")
            is_pool = j >= len(ds_keys)
            ax.text(j, i, txt, ha="center", va="center", fontsize=6.6,
                    fontweight="bold" if is_pool else "normal",
                    color="white" if v > 15.0 else "black")
    cbar = fig.colorbar(im, ax=ax)
    cbar.set_ticks([np.log10(x) for x in [0.2, 0.5, 1, 2, 5, 10, 30, 100]])
    cbar.set_ticklabels(["0.2", "0.5", "1", "2", "5", "10", "30", "100"])
    cbar.set_label(r"Reduced $\chi^2$ (log scale)")
    ax.set_title(r"(B) Shared Converged $\chi^2_{\rm red}$ (59 pts, 9 Datasets)")

    fig.tight_layout()
    fig.savefig(os.path.join(DIR, "fig3_decomp_scorecard.png"), dpi=160)
    plt.close(fig)

    # ------------------------------------------------------------------
    # Figure 4: Continuum single-lambda diagnostics (rheology minimax & smooth chi^2)
    # ------------------------------------------------------------------
    diag_path = os.path.join(DATA, "revision_diagnostics.json")
    if os.path.isfile(diag_path):
        dg = json.load(open(diag_path))
        fig, axes = plt.subplots(1, 2, figsize=(11.6, 3.8))

        # (A) Continuum single-mode UNFITTED rheology log10 errors vs lambda (Fluid 1, eta_p=0.804, L=36)
        #     SAOS is NOT counted here because Prony-3 is fitted to SAOS.
        ax = axes[0]
        lams = np.geomspace(0.006, 0.5, 300)
        rm = dg["rheology_minimax_continuum"]
        wi100 = rm["f1_wi100"]
        wi100_fp = rm["f1_wi100_fenep"]
        ed_exp = 2.803
        g1h = g_p[mp & (g_p >= 80.0)]; p1h = psi[mp & (g_p >= 80.0)]
        p_cr, p_fp = [], []
        for lk in lams:
            ps_k = fene_cr_shear(g1h, f1["eta_p"], lk, f1["L"])[2]
            p_cr.append(np.sqrt(np.mean(np.log10(ps_k / p1h) ** 2)))
            ps_f = fene_p_shear(g1h, f1["eta_p"], lk, f1["L"])[2]
            p_fp.append(np.sqrt(np.mean(np.log10(ps_f / p1h) ** 2)))
        p_cr = np.array(p_cr); p_fp = np.array(p_fp)
        c_cr = np.abs(np.log10((wi100 / lams) / ed_exp))
        c_fp = np.abs(np.log10((wi100_fp / lams) / ed_exp))
        mm_cr = np.maximum(p_cr, c_cr)
        mm_fp = np.maximum(p_fp, c_fp)

        ax.semilogx(lams, p_cr, "C2-.", lw=1.3, label=r"mFENE-CR F1 $\Psi_1$ $\log_{10}$-RMSE")
        ax.semilogx(lams, c_cr, "C1:", lw=1.5, label=r"mFENE-CR CaBER $|\log_{10}(\dot\epsilon_{100}/2.80)|$")
        ax.semilogx(lams, mm_cr, "k-", lw=2.0, label=r"1-mode mFENE-CR unfitted max($\Psi_1$, CaBER)")
        ax.semilogx(lams, mm_fp, "C4--", lw=1.3, label=r"1-mode FENE-P unfitted ($\eta(\dot\gamma)$ mismatched)")
        ax.axhline(0.149, color="C3", ls="-", lw=1.6, label=r"Prony-3 mFENE-CR unfitted worst (0.149)")
        ax.axhline(0.20, color="gray", ls="--", lw=0.8, alpha=0.65)
        ax.text(0.0066, 0.215, "0.20 cutoff", fontsize=6.5, color="#555555")
        for xv, tag in [(f1["lam_N1"], r"$\lambda_{N_1}$"), (0.043, "P1"), (0.0749, r"$0.33\lambda_z$"), (f1["lam_z"], r"$\lambda_z$")]:
            ax.axvline(xv, color="gray", ls=":", lw=0.8, alpha=0.7)
            ax.text(xv, 1.13, tag, ha="center", va="bottom", fontsize=7, color="#444444",
                    bbox=dict(facecolor="white", alpha=0.88, edgecolor="none", pad=0.6))
        mc1 = rm["mfene_cr_fixed_ep_unfitted"]["f1_2test_indep"]
        ax.plot([mc1["lam1"]], [mc1["worst"]], "ko", ms=4.5, zorder=6)
        ax.annotate(f"mFENE-CR min = {mc1['worst']:.3f}", xy=(mc1["lam1"], mc1["worst"]), xytext=(0.135, 0.42),
                    arrowprops=dict(arrowstyle="->", lw=0.8), fontsize=7.2,
                    bbox=dict(facecolor="white", alpha=0.8, edgecolor="none", pad=1.0))
        ax.plot([f1["lam_z"]], [un["uniform_rheology_passfail"]["FENEP_lam_z"]["f1_unfitted_worst_log2"]],
                "s", color="C4", ms=4.5, zorder=6)
        ax.annotate(r"FENE-P($\lambda_z$): 0.196 (F2: 0.208)", xy=(f1["lam_z"], 0.196), xytext=(0.056, 0.016),
                    arrowprops=dict(arrowstyle="->", color="C4", lw=0.8), fontsize=6.5, color="C4",
                    bbox=dict(facecolor="white", alpha=0.88, edgecolor="none", pad=0.8))
        ax.set_xlim(0.006, 0.5); ax.set_ylim(0.0, 1.22)
        ax.set_xlabel(r"Single constant relaxation time $\lambda$ [s] (Fluid 1, fixed $\eta_p=0.804$ Pa s)")
        ax.set_ylabel(r"$\log_{10}$ unfitted rheological error")
        ax.set_title(r"(A) Unfitted Rheology Minimax ($\Psi_1$ & CaBER) vs Prony-3")
        ax.legend(loc="upper right", bbox_to_anchor=(0.99, 0.91), frameon=True, facecolor="white", framealpha=0.92, edgecolor="none", fontsize=6.2)
        ax.grid(alpha=0.25)

        # (B) Smooth-channel chi^2_red vs lambda/lambda_z (opposing C vs E pull)
        ax = axes[1]
        sw1 = dg["smooth_f1_single_lambda_sweep"]
        sw2 = dg["smooth_f2_single_lambda_sweep"]
        x1 = np.array([r["lam"] / f1["lam_z"] for r in sw1])
        x2 = np.array([r["lam"] / f2["lam_z"] for r in sw2])
        ax.loglog(x1, [r["F1_sC_chi2"] for r in sw1], "C0-o", ms=3.5, label="F1 Smooth 4:1 C (9 pts)")
        ax.loglog(x1, [r["F1_sE_chi2"] for r in sw1], "C3-s", ms=3.5, label="F1 Smooth 1:4 E (8 pts)")
        ax.loglog(x1, [r["F1_sCE_chi2"] for r in sw1], "C2-^", ms=3.5, label="F1 Smooth 4:1:4 C-E (10 pts)")
        ax.loglog(x1, [r["pooled_27"] for r in sw1], "k-D", ms=4.0, lw=2.0, label="F1 Smooth Pooled (27 pts)")
        ax.loglog(x2, [r["F2_sC_chi2"] for r in sw2], "C1--v", ms=3.5, label="F2 Smooth 4:1 C (8 pts)")
        ax.axhline(2.39, color="k", ls=":", lw=1.2, alpha=0.8, label=r"Prony-3 F1 Smooth Pool (2.39)")
        ax.axvline(f1["lam_N1"] / f1["lam_z"], color="gray", ls=":", lw=0.8)
        ax.text(f1["lam_N1"] / f1["lam_z"], 0.115, r"$\lambda_{N_1}/\lambda_z$", ha="center", va="bottom", fontsize=7, color="#444444",
                bbox=dict(facecolor="white", alpha=0.88, edgecolor="none", pad=0.6))
        ax.set_xlim(0.04, 1.15); ax.set_ylim(0.1, 65.0)
        ax.set_xlabel(r"Normalized single relaxation time $\lambda / \lambda_z$")
        ax.set_ylabel(r"Reduced $\chi^2_{\rm red}$")
        ax.set_title(r"(B) Smooth-Channel $\chi^2_{\rm red}$: Contraction vs Expansion Pull")
        ax.legend(loc="upper left", ncol=2, frameon=True, facecolor="white", framealpha=0.92, edgecolor="none", fontsize=6.4)
        ax.grid(alpha=0.25, which="both")

        fig.tight_layout()
        fig.savefig(os.path.join(DIR, "fig4_continuum_diagnostics.png"), dpi=160)
        plt.close(fig)
        print("Saved fig1_rheology.png, fig2_cross_geometry.png, fig3_decomp_scorecard.png, fig4_continuum_diagnostics.png")
    else:
        print("Saved fig1_rheology.png, fig2_cross_geometry.png, fig3_decomp_scorecard.png")


if __name__ == "__main__":
    main()
