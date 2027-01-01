"""Generate 4 publication-grade diagnostic figures for PC-005765."""
from __future__ import annotations
import csv
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

import chemistry_nimhd as cn
import subq1b_linear_mri as lm

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "legend.fontsize": 8.5,
    "figure.dpi": 150,
})


def fig1_benchmark():
    d = json.load(open(f"{OUT_DIR}/benchmark_nakauchi19.json"))
    lg = np.array(d["log10_nH"])
    nH = 10.0 ** lg
    T = np.array(d["T"])
    ye_f = np.array(d["y_e_full"])
    ye_nt = np.array(d["y_e_no_thermal"])
    ye_nl = np.array(d["y_e_no_li"])
    yLip = np.array(d["y_Lip_full"])
    yHp = np.array(d["y_Hp_full"])
    yH3p = np.array(d["y_H3p_full"])
    yH2 = np.array(d["y_H2_full"])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.6))
    ax1.semilogy(lg, ye_f, "k-", lw=2.2, label=r"$y_e$ Full (Li + thermal photo.)")
    ax1.semilogy(lg, ye_nt, "C1--", lw=1.7, label=r"$y_e$ No thermal Li photo.")
    ax1.semilogy(lg, ye_nl, "C3:", lw=1.9, label=r"$y_e$ No Li (2602.02953-like)")
    ax1.semilogy(lg, np.maximum(yLip, 1e-18), "C0-", lw=1.3, alpha=0.85, label=r"$y(\mathrm{Li}^+)$ Full")
    ax1.semilogy(lg, np.maximum(yHp, 1e-18), "C2-.", lw=1.2, alpha=0.8, label=r"$y(\mathrm{H}^+)$ Full")
    ax1.semilogy(lg, np.maximum(yH3p, 1e-18), "C4:", lw=1.3, alpha=0.8, label=r"$y(\mathrm{H}_3^+)$ Full")
    ax1.axvspan(10, 18, color="C0", alpha=0.07, label=r"$\mathrm{Li}^+$ dominant regime")
    ax1.set_xlim(2, 20); ax1.set_ylim(1e-17, 1e-2)
    ax1.set_xlabel(r"$\log_{10}(n_{\rm H}\,/\,\mathrm{cm}^{-3})$")
    ax1.set_ylabel("Fractional abundance $y_i = n_i / n_{\\rm H}$")
    ax1.set_title("(a) One-zone collapse benchmark (Nakauchi+2019)")
    ax1.legend(loc="lower left", frameon=True, framealpha=0.9, fontsize=7.8)
    ax1.grid(True, alpha=0.25)

    B0_list = [(1e-6, "-"), (1e-8, "--"), (1e-10, ":")]
    eta_O_arr = np.zeros_like(nH)
    for j, (B0, ls) in enumerate(B0_list):
        eH = np.zeros_like(nH); eA = np.zeros_like(nH)
        for i in range(len(nH)):
            yv = np.zeros(cn.NSPEC)
            yv[cn.IDX["H2"]] = yH2[i]; yv[cn.IDX["H"]] = max(0.0, 1.0 - 2*yH2[i])
            yv[cn.IDX["He"]] = cn.Y_HE; yv[cn.IDX["e"]] = ye_f[i]
            yv[cn.IDX["Li+"]] = yLip[i]; yv[cn.IDX["H+"]] = yHp[i]; yv[cn.IDX["H3+"]] = yH3p[i]
            eta = cn.compute_nimhd_diffusivities(nH[i], T[i], B0 * nH[i]**(2.0/3.0), yv)
            if j == 0: eta_O_arr[i] = eta["eta_O"]
            eH[i] = abs(eta["eta_H"]); eA[i] = eta["eta_AD"]
        lbl_suf = rf"$B_0 = {B0*1e6:g}\,\mu\mathrm{{G}}$"
        ax2.semilogy(lg, np.maximum(eA, 1e6), color="C3", ls=ls, lw=1.6, label=(r"$\eta_{\rm AD}$ " + lbl_suf) if j==0 else None)
        ax2.semilogy(lg, np.maximum(eH, 1e6), color="C2", ls=ls, lw=1.6, label=(r"$|\eta_{\rm H}|$ " + lbl_suf) if j==0 else None)
    ax2.semilogy(lg, np.maximum(eta_O_arr, 1e6), color="C0", ls="-", lw=2.0, label=r"$\eta_{\rm O}$ ($B$-indep.)")
    ax2.plot([], [], "k-", lw=1.3, label=r"$1\,\mu\mathrm{G}$")
    ax2.plot([], [], "k--", lw=1.3, label=r"$10^{-2}\,\mu\mathrm{G}$")
    ax2.plot([], [], "k:", lw=1.3, label=r"$10^{-4}\,\mu\mathrm{G}$")
    ax2.set_xlim(4, 20); ax2.set_ylim(1e9, 1e27)
    ax2.set_xlabel(r"$\log_{10}(n_{\rm H}\,/\,\mathrm{cm}^{-3})$")
    ax2.set_ylabel(r"Magnetic diffusivity $\eta$ [$\mathrm{cm}^2\,\mathrm{s}^{-1}$]")
    ax2.set_title(r"(b) Diffusivities, $B = B_0 n_{\rm H}^{2/3}$ (Fig. 8 analog)")
    ax2.legend(loc="lower left", ncol=2, fontsize=7.5, frameon=True, framealpha=0.9)
    ax2.grid(True, alpha=0.25)

    fig.tight_layout()
    fig.savefig(f"{OUT_DIR}/fig1_nakauchi19_benchmark.png", bbox_inches="tight")
    plt.close(fig)


def fig2_disk_maps():
    maps = json.load(open(f"{OUT_DIR}/subq1a_maps.json"))
    configs = [("alpha_ZAMS_b100", r"$\alpha$-visc, ZAMS ($6\times 10^4$ K, $\beta=100$)"),
               ("coldQ1_ZAMS_b100", r"Cold $Q=1$, ZAMS ($6\times 10^4$ K, $\beta=100$)")]
    toggles = [("T1_noLi_noRad", "No Li, No Rad\n(2602.02953-like)"),
               ("T4_Li_EUV_LW", "Li + EUV + LW\n(no 5.39–13.6 eV Li photo.)"),
               ("T5_Full", "Full: Li + EUV + LW\n+ 5.39–13.6 eV Li photo.")]

    fig, axes = plt.subplots(2, 3, figsize=(13.2, 6.8), sharex=True, sharey=True)
    im = None
    for ir, (ck, clbl) in enumerate(configs):
        for ic, (tk, tlbl) in enumerate(toggles):
            ax = axes[ir, ic]
            rows = maps[f"{ck}__{tk}"]
            r_vals = np.array(sorted({x["r_au"] for x in rows}))
            z_vals = np.array(sorted({x["z_H"] for x in rows}))
            Z = np.zeros((len(z_vals), len(r_vals)))
            rmap = {v: i for i, v in enumerate(r_vals)}
            zmap = {v: i for i, v in enumerate(z_vals)}
            for x in rows:
                lm_ = min(x["Lambda_O"], abs(x["Lambda_H"]), x["Lambda_AD"])
                Z[zmap[x["z_H"]], rmap[x["r_au"]]] = np.clip(lm_, 1e-6, 1e6)
            R, ZG = np.meshgrid(r_vals, z_vals)
            im = ax.pcolormesh(R, ZG, Z, norm=LogNorm(vmin=1e-5, vmax=1e5), cmap="viridis", shading="auto")
            ax.contour(R, ZG, Z, levels=[1.0], colors=["white"], linewidths=1.7)
            ax.contour(R, ZG, Z, levels=[10.0], colors=["white"], linewidths=1.0, linestyles="--")
            ax.set_xscale("log")
            f1 = np.mean(Z < 1.0)
            m1 = np.mean(Z[0, :] < 1.0)
            ax.text(0.04, 0.92, rf"$f_{{\Lambda<1}}={f1:.2f}$, mid $={m1:.2f}$",
                    transform=ax.transAxes, color="white", fontsize=8.3, fontweight="bold",
                    bbox=dict(boxstyle="round,pad=0.2", fc="black", alpha=0.55))
            if ir == 0:
                ax.set_title(tlbl, fontsize=10)
            if ic == 0:
                ax.set_ylabel(f"{clbl}\n$z / H$")
            if ir == 1:
                ax.set_xlabel("$r$ [au]")
    cbar = fig.colorbar(im, ax=axes.ravel().tolist(), pad=0.015, aspect=28)
    cbar.set_label(r"$\min(\Lambda_{\rm O},\, |\Lambda_{\rm H}|,\, \Lambda_{\rm AD})$   (solid: $\Lambda=1$, dashed: $\Lambda=10$)")
    fig.suptitle(r"Pop III Protostellar Disk Elsasser Number Maps ($M_*=27\,M_\odot,\ \dot{M}=10^{-3}\,M_\odot\,\mathrm{yr}^{-1}$, $20\times 9$ grid)", y=1.01, fontsize=12)
    fig.savefig(f"{OUT_DIR}/fig2_disk_elsasser_maps.png", bbox_inches="tight")
    plt.close(fig)


def fig3_linear_mri():
    d = json.load(open(f"{OUT_DIR}/subq1b_results.json"))
    g = d["grid_2d"]
    lh = np.array(g["log10_Lambda_H"])
    la = np.array(g["log10_Lambda_AD"])
    sp = np.array(g["sigma_pos"])
    sn = np.array(g["sigma_neg"])
    LH, LA = np.meshgrid(lh, la)

    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.1))
    for ax, Z, ttl in [
        (axes[0], sp, r"(a) $\sigma_{\max}/\Omega_K$, $\mathbf{B}_0\!\cdot\!\boldsymbol{\Omega} > 0$ (Hall$+$)"),
        (axes[1], sn, r"(b) $\sigma_{\max}/\Omega_K$, $\mathbf{B}_0\!\cdot\!\boldsymbol{\Omega} < 0$ (Hall$-$)"),
    ]:
        im = ax.pcolormesh(LH, LA, Z, vmin=0.0, vmax=0.76, cmap="inferno", shading="auto")
        cs = ax.contour(LH, LA, Z, levels=[0.1, 0.3, 0.5, 0.7], colors="cyan", linewidths=0.9)
        ax.clabel(cs, fmt="%.1f", fontsize=7.5)
        ax.set_xlabel(r"$\log_{10}|\Lambda_{\rm H}|$")
        ax.set_ylabel(r"$\log_{10}\Lambda_{\rm AD}$")
        ax.set_title(ttl)
        fig.colorbar(im, ax=ax, pad=0.02, shrink=0.88)

    for c in d["linear_cases"]:
        if c["config"] == "alpha_ZAMS_b100" and c["toggle"] in ("T1_noLi_noRad", "T4_Li_EUV_LW", "T5_Full"):
            xp = np.clip(np.log10(max(abs(c["Lambda_H"]), 1e-30)), -1.25, 2.95)
            yp = np.clip(np.log10(max(c["Lambda_AD"], 1e-30)), -1.25, 2.95)
            lbl = {"T1_noLi_noRad": "T1*", "T4_Li_EUV_LW": "T4", "T5_Full": "T5"}[c["toggle"]]
            dy_off = 12 if lbl == "T5" else (2 if lbl == "T4" else 5)
            dx_off = 5 if lbl != "T5" else 2
            for ax in (axes[0], axes[1]):
                ax.plot(xp, yp, "ws", ms=5.5, mec="k", mew=0.8)
                ax.annotate(lbl, (xp, yp), xytext=(dx_off, dy_off), textcoords="offset points", color="white", fontsize=7.6, fontweight="bold")
    # Also mark the illustrative 2D shearing-box test bracket (|LH|=1, LAD=1.5)
    for ax in (axes[0], axes[1]):
        ax.plot(0.0, np.log10(1.5), "c^", ms=6.5, mec="k", mew=0.8)
        ax.annotate("Box", (0.0, np.log10(1.5)), xytext=(5, 4), textcoords="offset points", color="cyan", fontsize=7.5, fontweight="bold")

    K = np.geomspace(0.05, 10.0, 200)
    curves = [
        ("Ideal MRI", np.inf, np.inf, np.inf, "k-", 2.0),
        (r"Box Hall$+$ ($\Lambda_H=+1, \Lambda_{AD}=1.5, \Lambda_O=10$)", 10.0, +1.0, 1.5, "C0-", 1.9),
        (r"Box Hall$-$ ($\Lambda_H=-1, \Lambda_{AD}=1.5, \Lambda_O=10$)", 10.0, -1.0, 1.5, "C3-", 1.9),
        (r"AD only ($\Lambda_{AD}=1.5$)", np.inf, np.inf, 1.5, "C2--", 1.6),
        (r"Hall$-$ only ($\Lambda_H=-1$)", np.inf, -1.0, np.inf, "C1:", 1.6),
    ]
    for lbl, lO, lH, lA, st, lw in curves:
        sig = [lm.mri_growth_rate(float(kv), lO, lH, lA) for kv in K]
        axes[2].plot(K, sig, st, lw=lw, label=lbl)
    axes[2].set_xscale("log")
    axes[2].set_xlim(0.05, 10.0); axes[2].set_ylim(0.0, 0.90)
    axes[2].set_xlabel(r"$K = k_z v_{Az} / \Omega_K$")
    axes[2].set_ylabel(r"Growth rate $\sigma / \Omega_K$")
    axes[2].set_title("(c) Exact linear MRI dispersion curves")
    axes[2].legend(loc="upper left", fontsize=6.8, frameon=True, framealpha=0.9)
    axes[2].grid(True, alpha=0.25)

    fig.tight_layout()
    fig.savefig(f"{OUT_DIR}/fig3_linear_mri.png", bbox_inches="tight")
    plt.close(fig)


def _read_csv(path):
    with open(path) as f:
        rows = list(csv.DictReader(f))
    return {k: np.array([float(r[k]) for r in rows]) for k in rows[0].keys()}


def fig4_shearingbox():
    specs = [
        ("ideal_64", "Ideal MHD (64×192)", "k-", 2.0),
        ("highlam_ctrl_64", r"High-$\Lambda$ ctrl ($\Lambda=10^3$)", "0.5", 1.4),
        ("bracket_ad_64", r"AD only ($\Lambda_{AD}=1.5$)", "C2--", 1.7),
        ("bracket_hallp_64", r"Hall$+$ only ($\Lambda_H=+1$)", "C0:", 1.6),
        ("bracket_halln_64", r"Hall$-$ only ($\Lambda_H=-1$)", "C1:", 1.6),
        ("bracket_pos_64", r"Test bracket Hall$+$ (64×192)", "C0-", 2.0),
        ("bracket_neg_64", r"Test bracket Hall$-$ (64×192)", "C3-", 2.0),
        ("ideal_128", "Ideal MHD (128×384, to $t=22$)", "k--", 1.3),
        ("bracket_pos_128", r"Test bracket Hall$+$ (128×384)", "C4--", 1.4),
    ]
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 7.8))
    for name, lbl, st, lw in specs:
        p = f"{OUT_DIR}/sb_{name}.csv"
        if not os.path.exists(p):
            continue
        d = _read_csv(p)
        t = d["t"]
        if st == "0.5":
            kw = dict(color="0.5", ls="-.", lw=lw)
            axes[0, 0].semilogy(t, np.maximum(d["alpha_M"], 1e-8), label=lbl, **kw)
            axes[0, 1].plot(t, d["emag"], **kw)
            axes[1, 0].semilogy(t, np.maximum(d["rho_mid"], 1e-3), **kw)
        else:
            axes[0, 0].semilogy(t, np.maximum(d["alpha_M"], 1e-8), st, lw=lw, label=lbl)
            axes[0, 1].plot(t, d["emag"], st, lw=lw)
            axes[1, 0].semilogy(t, np.maximum(d["rho_mid"], 1e-3), st, lw=lw)
        if name in ("ideal_64", "bracket_pos_64", "bracket_neg_64", "bracket_ad_64"):
            axes[1, 1].plot(t, d["alpha_M"], st, lw=lw, label=lbl)

    axes[0, 0].axvline(22.0, color="gray", ls=":", lw=1.0, alpha=0.8)
    axes[0, 0].set_ylim(1e-7, 30.0); axes[0, 0].set_xlim(0, 40)
    axes[0, 0].set_ylabel(r"Maxwell stress $\alpha_M$")
    axes[0, 0].set_xlabel(r"$t\,\Omega_K$")
    axes[0, 0].set_title(r"(a) Linear growth & nonlinear breakout (log $\alpha_M$)")
    axes[0, 0].legend(loc="lower right", fontsize=7.0, frameon=True, framealpha=0.9)
    axes[0, 0].grid(True, alpha=0.25)

    axes[0, 1].axvline(22.0, color="gray", ls=":", lw=1.0, alpha=0.8)
    axes[0, 1].set_xlim(0, 40)
    axes[0, 1].set_ylabel(r"Box-averaged $E_{\rm mag}$ [$\rho_0 c_s^2$]")
    axes[0, 1].set_xlabel(r"$t\,\Omega_K$")
    axes[0, 1].set_title(r"(b) Magnetic energy spike & post-evacuation decay")
    axes[0, 1].grid(True, alpha=0.25)

    axes[1, 0].axvline(22.0, color="gray", ls=":", lw=1.0, alpha=0.8)
    axes[1, 0].axhline(1e-3, color="red", ls="--", lw=0.9, alpha=0.6, label=r"$\rho_{\rm floor}=10^{-3}$")
    axes[1, 0].set_xlim(0, 40); axes[1, 0].set_ylim(5e-4, 2.0)
    axes[1, 0].set_ylabel(r"Midplane density $\rho_{\rm mid} / \rho_0$")
    axes[1, 0].set_xlabel(r"$t\,\Omega_K$")
    axes[1, 0].set_title(r"(c) Runaway midplane evacuation to $\rho_{\rm floor}$ (all runs)")
    axes[1, 0].legend(loc="lower left", fontsize=7.5)
    axes[1, 0].grid(True, alpha=0.25)

    axes[1, 1].axvline(22.0, color="gray", ls=":", lw=1.0, alpha=0.8)
    axes[1, 1].set_xlim(12, 40); axes[1, 1].set_ylim(-1.0, 19.0)
    axes[1, 1].set_ylabel(r"Maxwell stress $\alpha_M$ (linear scale)")
    axes[1, 1].set_xlabel(r"$t\,\Omega_K$")
    axes[1, 1].set_title(r"(d) Channel-blowout $\alpha_M$ spikes (no steady saturation)")
    axes[1, 1].legend(loc="upper left", fontsize=7.4, frameon=True, framealpha=0.9)
    axes[1, 1].grid(True, alpha=0.25)

    fig.suptitle(r"2D Axisymmetric Stratified Shearing Box: Illustrative Order-Unity Bracket ($\beta_0=100,\ \Lambda_O=10,\ |\Lambda_H|=1,\ \Lambda_{AD}=1.5$)", y=1.01, fontsize=11.5)
    fig.tight_layout()
    fig.savefig(f"{OUT_DIR}/fig4_shearingbox.png", bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    fig1_benchmark()
    fig2_disk_maps()
    fig3_linear_mri()
    fig4_shearingbox()
    print("Generated fig1..fig4 in", OUT_DIR)
