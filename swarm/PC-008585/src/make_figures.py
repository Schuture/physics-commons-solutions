"""Generate 4 publication-quality diagnostic & result figures for PC-008585."""

import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

plt.rcParams.update({
    "font.size": 10, "axes.labelsize": 11, "axes.titlesize": 11,
    "legend.fontsize": 8.2, "figure.dpi": 160, "savefig.bbox": "tight",
})

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(BASE_DIR, "data")
FIGS = os.path.join(BASE_DIR, "figs")
os.makedirs(FIGS, exist_ok=True)


def fig1_gr_ablation(s1):
    fig, axes = plt.subplots(1, 3, figsize=(14.2, 4.3))

    ax = axes[0]
    rows_m6 = [r for r in s1["ft_ablation"] if r["Mbh_msun"] == 1e6]
    gs = [r["gamma"] for r in rows_m6]
    ax.plot(gs, [r["ratio_FT_ref"] for r in rows_m6], "ko", ms=6, label="Feng & Tang (2026) Table 1")
    ax.plot(gs, [r["ratio_FT"] for r in rows_m6], "r-", lw=2, label="Our reproduction (FT Eq. 27)")
    ax.plot(gs, [r["analytic_rate_ratio"] for r in rows_m6], "b--", lw=1.5,
            label=r"Analytic $2^{5(9-4\gamma)/[4(3-\gamma)]}$")
    ax.plot(gs, [r["ratio_ELlc_only"] for r in rows_m6], "g:", lw=1.8, label=r"$L_{\rm lc}(E)$ only ($r_p=8r_g$)")
    ax.set_xlabel(r"Cusp slope $\gamma$")
    ax.set_ylabel(r"Rate ratio $\Gamma_{\rm GR} / \Gamma_{\rm Newt}$")
    ax.set_title(r"(a) FT (2026) $M_\bullet = 10^6\,M_\odot$ ablation")
    ax.set_ylim(0.5, 12.5)
    ax.legend(frameon=False)
    ax.grid(alpha=0.25)

    ax = axes[1]
    gw = s1["schw_quadrupole_check"]
    Ls = [r["L_rg"] for r in gw]
    ax.plot(Ls, [r["dE_geo_over_kep"] for r in gw], "r-o", ms=4, lw=2, label="Schw. geodesic quad. / Kep.")
    ax.plot(Ls, [r["FT_peters_rp_ratio"] for r in gw], "b--", lw=1.8, label=r"$(r_{p,\rm Kep}/r_{p,\rm Schw})^{7/2}$")
    ax.plot(Ls, [r["Alush_FE_rp"] for r in gw], "g:", lw=1.8, label=r"Alush+26 $F_E(r_p)$ only")
    ax.axvline(4.0, color="k", ls=":", lw=1.0, alpha=0.6)
    ax.set_xlabel(r"Angular momentum $L / (GM_\bullet/c)$")
    ax.set_ylabel("Single-passage GW flux ratio")
    ax.set_title("(b) Zoom-whirl boost at same $L$")
    ax.set_yscale("log")
    ax.legend(frameon=False)
    ax.grid(alpha=0.25, which="both")

    ax = axes[2]
    for key, lbl, sty in [
        ("M1e6_Kep", r"$10^6 M_\odot$, 2D Kep. (Peters)", "k--"),
        ("M1e6_Schw", r"$10^6 M_\odot$, 2D Schw. (geo. Peters)", "b-"),
        ("M1e6_Kerr09", r"$10^6 M_\odot$, 3D Kerr $\chi=0.9$ (GG06)", "r-"),
        ("M1e4_Schw", r"$10^4 M_\odot$, 2D Schw. (cliffh.)", "m-."),
    ]:
        sc = s1["scurves"][key]
        # Plot interior bins strictly inside the a = r_inf/3 escape boundary (where N_cap >> 1)
        ax.plot(sc["a_pc"][:-1], sc["S"][:-1], sty, lw=1.8, label=lbl)
    ax.set_xscale("log")
    ax.set_xlabel(r"Initial semi-major axis $a_0$ [pc]")
    ax.set_ylabel(r"EMRI fraction $S(a_0)$")
    ax.set_title(r"(c) Published-flux MC $S(a_0)$ ($\gamma=7/4$)")
    ax.set_ylim(-0.03, 1.03)
    ax.legend(frameon=False, fontsize=7.5)
    ax.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(f"{FIGS}/fig1_gr_ablation.png")
    plt.close(fig)


def fig2_hills_scaling(s1, s2, ex):
    fig, axes = plt.subplots(1, 3, figsize=(14.6, 4.4))

    # Panel A: Restricted 3-body Hill separation efficiency f_sep(beta)
    ax = axes[0]
    ht = s2["hill_3body_table"]
    bs = [r["beta"] for r in ht]
    ax.plot(bs, [r["f_sep"] for r in ht], "bo-", lw=2, ms=5, label=r"$f_{\rm sep}(\beta)$ (3-body Hill)")
    ax2 = ax.twinx()
    ax2.plot(bs, [r["D_med"] for r in ht], "rs--", lw=1.5, ms=4, label=r"Median $|D(\beta)|$")
    ax2.fill_between(bs, [r["D_p16"] for r in ht], [r["D_p84"] for r in ht], color="r", alpha=0.12)
    ax.set_xlabel(r"Penetration factor $\beta = r_t / r_p$")
    ax.set_ylabel(r"Tidal separation fraction $f_{\rm sep}$", color="b")
    ax2.set_ylabel(r"Energy kick $|D|$ (16–84%)", color="r")
    ax.set_title("(a) Restricted 3-body Hill outcomes")
    ax.set_xscale("log")
    ax.set_ylim(-0.02, 1.05)
    ax.grid(alpha=0.25)

    # Panel B: Per-galaxy classical rates & anchored Hills comparison
    ax = axes[1]
    ms = [r["Mbh_msun"] for r in s1["mass_grid"]]
    anc = ex["anchored_hc_table"]
    r_schw = np.array([r["R_2D_SchwGeo_yr"] for r in s1["mass_grid"]])
    ax.loglog(ms, [r["R_3D_Kerr09_yr"] for r in s1["mass_grid"]], "k-", lw=2, label=r"Classical 3D Kerr $\chi=0.9$ ($\gamma=7/4$)")
    ax.loglog(ms, r_schw, "k--", lw=1.4, label=r"Classical 2D Schw. ($\gamma=7/4$)")
    ax.loglog(ms, [r["R_class_dehnen_matched_yr"] for r in s2["mass_grid_fixed_01AU"]], "0.55", ls=":", lw=1.4, label=r"Analytic Dehnen $\gamma=1.5$ (biased)")
    ax.loglog(ms, [r["R_class_dehnen_mc4_yr"] for r in s2["mass_grid_fixed_01AU"]], "c--", lw=1.4, label=r"Dehnen $\gamma=1.5$ MC ($\leq 4 r_{\rm inf}$)")
    ax.loglog(ms, [r["R_dehnen15_Schw_yr"] for r in s1["mass_grid"]], "b:", lw=1.5, label=r"Stage 1 $\gamma=1.5$ MC")
    ax.loglog(ms, [anc[i]["HC_s1mc15_mu1_anc"] * r_schw[i] for i in range(len(ms))], "ro-", lw=1.8, ms=4,
              label=r"Hills 0.1 AU (MC-scaled, anch.)")
    ax.loglog(ms, [anc[i]["HC_deh_mc1_depcap_mu1_anc"] * r_schw[i] for i in range(len(ms))], "m-.", lw=1.5,
              label=r"Hills (finite-reservoir cap)")
    ax.plot(4e6, 1.56e-8, "g*", ms=10, zorder=10, label="Sersante+26 Hills (1.56e-8)")
    ax.plot(4e6, 1.344e-7, "gs", ms=5.5, zorder=10, label="Sersante+26 Class. (1.34e-7)")
    ax.set_xlabel(r"$M_\bullet\,[M_\odot]$")
    ax.set_ylabel(r"Per-galaxy EMRI rate $[\mathrm{yr}^{-1}]$")
    ax.set_ylim(1.0e-10, 6.5e-7)
    ax.set_title(r"(b) Classical checks & anchored Hills ($\mu_b=1$)")
    ax.legend(frameon=True, framealpha=0.90, fontsize=5.8, loc="upper left", ncol=2, columnspacing=0.8, handlelength=1.8)
    ax.grid(alpha=0.25, which="both")

    # Panel C: Unvalidated extrapolation sensitivity of Hills / Classical away from 4e6 M_sun
    ax = axes[2]
    hc_s1 = [r["HC_s1mc15_mu1_anc"] for r in anc]
    hc_an = [r["HC_analytic_mu1_anc"] for r in anc]
    hc_dm1 = [r["HC_deh_mc1_mu1_anc"] for r in anc]
    hc_dep = [r["HC_deh_mc1_depcap_mu1_anc"] for r in anc]
    ax.fill_between(ms, hc_dep, hc_an, color="#f97316", alpha=0.14, label="Unvalidated extrapolation band")
    ax.loglog(ms, hc_s1, "ro-", lw=2.0, ms=4.5, label=r"Stage 1 $\gamma=1.5$ MC denom. (primary)")
    ax.loglog(ms, hc_an, "k--", lw=1.3, label="Analytic Dehnen denom. (orig.)")
    ax.loglog(ms, hc_dm1, "b:", lw=1.6, label=r"Dehnen $\gamma=1.5$ MC ($\leq r_{\rm inf}$)")
    ax.loglog(ms, hc_dep, "m-.", lw=1.8, label="Closed-cluster 10 Gyr depletion cap")
    ax.axvline(4e6, color="g", ls="--", lw=1.2, alpha=0.85)
    ax.plot(4e6, 0.116, "g*", ms=11, zorder=10, label=r"Sole benchmark ($4\times 10^6 M_\odot$, 0.116)")
    ax.axhline(1.0, color="0.4", ls=":", lw=1.0)
    ax.set_xlabel(r"$M_\bullet\,[M_\odot]$")
    ax.set_ylabel(r"$\Gamma_{\rm Hills} / \Gamma_{\rm Class}$ ($\mu_b=1$, anchored)")
    ax.set_ylim(0.007, 4.5)
    ax.set_title("(c) Hills extrapolation sensitivity away from $4\\times 10^6 M_\\odot$")
    ax.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=6.6)
    ax.grid(alpha=0.25, which="both")

    fig.tight_layout()
    fig.savefig(f"{FIGS}/fig2_hills_scaling.png")
    plt.close(fig)


def fig3_intrinsic_rates_phase(s3):
    npz = np.load(f"{DATA}/stage3_grids.npz")
    logM = npz["logM_grid"]
    z = npz["z_grid"]

    fig, axes = plt.subplots(1, 3, figsize=(14.8, 4.4))

    # Panel A: R_c(M_BH, z=0) by channel with conservative-optimistic envelope & sensitivity curves
    ax = axes[0]
    ax.semilogy(logM, npz["fid_class"][:, 0], "k-", lw=2, label="Classical (fiducial)")
    ax.semilogy(logM, npz["fid_hills"][:, 0], "b--", lw=1.8, label=r"Hills (MC-scaled, $\mu_b=0.2$, extrap.)")
    ax.fill_between(logM, npz["fid_hills_depcap"][:, 0], npz["fid_hills_analytic"][:, 0], color="b", alpha=0.10)
    ax.semilogy(logM, npz["fid_wet"][:, 0], "r-.", lw=2, label="Wet AGN (recoil, linear T2)")
    ax.semilogy(logM, npz["fid_wet_log10"][:, 0], "r:", lw=1.3, alpha=0.85, label="Wet AGN (recoil, log10 T2)")
    ax.semilogy(logM, npz["noint_wet"][:, 0], color="#ea580c", ls=":", lw=1.5, label=r"Wet AGN (no int., $\xi_2$)")
    tot_fid = npz["fid_class"][:, 0] + npz["fid_hills"][:, 0] + npz["fid_wet"][:, 0]
    tot_con = npz["cons_class"][:, 0] + npz["cons_hills"][:, 0] + npz["cons_wet"][:, 0]
    tot_opt = npz["opt_class"][:, 0] + npz["opt_hills"][:, 0] + npz["opt_wet"][:, 0]
    ax.fill_between(logM, tot_con, tot_opt, color="gray", alpha=0.20, label="Cons.–Opt.(20 Myr) envelope")
    ax.semilogy(logM, tot_fid, "g-", lw=1.6, alpha=0.85, label="Total (fiducial)")
    ax.axvline(5.0, color="0.4", ls="-.", lw=0.9, alpha=0.6)
    ax.set_xlabel(r"$\log_{10}(M_\bullet / M_\odot)$")
    ax.set_ylabel(r"$\mathcal{R}_c(M_\bullet, z=0)$ [$\mathrm{Gpc^{-3}\,yr^{-1}\,dex^{-1}}$]")
    ax.set_title("(a) Local intrinsic rate spectrum ($z=0$)")
    ax.set_ylim(1.5e-4, 35.0)
    ax.legend(frameon=True, framealpha=0.90, fontsize=6.0, loc="upper left", ncol=2, columnspacing=0.8, handlelength=1.8)
    ax.grid(alpha=0.25, which="both")

    # Panel B: Fiducial total R_tot(M_BH, z) contour map
    ax = axes[1]
    Rtot = npz["fid_class"] + npz["fid_hills"] + npz["fid_wet"]
    cf = ax.contourf(logM, z, np.log10(np.maximum(Rtot, 1e-3)).T, levels=16, cmap="viridis")
    cbar = fig.colorbar(cf, ax=ax)
    cbar.set_label(r"$\log_{10}\mathcal{R}_{\rm tot}$ [$\mathrm{Gpc^{-3}\,yr^{-1}\,dex^{-1}}$]")
    cs = ax.contour(logM, z, np.log10(np.maximum(Rtot, 1e-3)).T, levels=[-1.4, -1.2, -1.0, -0.8], colors="w", linewidths=0.8)
    ax.clabel(cs, fmt="%.1f", fontsize=8)
    ax.set_xlabel(r"$\log_{10}(M_\bullet / M_\odot)$")
    ax.set_ylabel("Redshift $z$")
    ax.set_title("(b) Pre-threshold total rate (fiducial)")

    # Panel C: Dominant channel phase diagram
    ax = axes[2]
    stack = np.stack([npz["fid_class"], npz["fid_hills"], npz["fid_wet"]], axis=0)
    dom = np.argmax(stack, axis=0)
    cmap_dom = ListedColormap(["#334155", "#2563eb", "#dc2626"])
    ax.pcolormesh(logM, z, dom.T, cmap=cmap_dom, vmin=-0.5, vmax=2.5, shading="nearest", alpha=0.82)
    ratio_opt100 = npz["opt100_wet"] / np.maximum(npz["opt100_class"] + npz["opt100_hills"], 1e-30)
    ratio_noint = npz["noint_wet"] / np.maximum(npz["fid_class"] + npz["fid_hills"], 1e-30)
    if np.min(ratio_noint) < 1.0 < np.max(ratio_noint):
        c1 = ax.contour(logM, z, ratio_noint.T, levels=[1.0], colors=["yellow"], linewidths=2.0, linestyles="--")
        ax.clabel(c1, fmt={1.0: "wet(noint)=dry"}, fontsize=7.5)
    if np.min(ratio_opt100) < 1.0 < np.max(ratio_opt100):
        c2 = ax.contour(logM, z, ratio_opt100.T, levels=[1.0], colors=["white"], linewidths=2.0, linestyles=":")
        ax.clabel(c2, fmt={1.0: "opt(100Myr)=dry"}, fontsize=7.5)
    handles = [
        Patch(color="#334155", alpha=0.82, label="Classical (fid.)"),
        Patch(color="#2563eb", alpha=0.82, label="Hills (fid.)"),
        Patch(color="#dc2626", alpha=0.82, label="Wet AGN (fid.)"),
    ]
    ax.legend(handles=handles, loc="upper left", frameon=True, fontsize=7.5)
    ax.set_xlabel(r"$\log_{10}(M_\bullet / M_\odot)$")
    ax.set_ylabel("Redshift $z$")
    ax.set_title(r"(c) Dominant channel in $(M_\bullet, z)$")
    ax.axvline(5.0, color="w", ls="-.", lw=1.0, alpha=0.75)
    ax.text(4.08, 2.35, "wet\nextrap.", color="w", fontsize=7.8)

    fig.tight_layout()
    fig.savefig(f"{FIGS}/fig3_intrinsic_rates_phase.png")
    plt.close(fig)


def fig4_variance_budget(s3):
    sb = s3["sobol_convergence"][-1]
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.3))

    ax = axes[0]
    order = np.argsort(sb["ST_tot"])
    y = np.arange(len(order))
    labels = [sb["factors"][i].replace("_", " ") for i in order]
    s1v = [sb["S1_tot"][i] for i in order]
    stv = [sb["ST_tot"][i] for i in order]
    ax.barh(y - 0.18, s1v, height=0.35, color="#1d4ed8", label=r"First-order $S_i$")
    ax.barh(y + 0.18, stv, height=0.35, color="#ea580c", alpha=0.85, label=r"Total-order $S_{T,i}$")
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.5)
    ax.set_xlabel(r"Fraction of variance in $\log_{10} R_{\rm tot}(z \leq 4)$")
    ax.set_title(f"(a) Sobol variance decomposition ($N={sb['n_base']}$)")
    ax.legend(frameon=False)
    ax.grid(alpha=0.25, axis="x")

    ax = axes[1]
    ns = [x["n_base"] for x in s3["sobol_convergence"]]
    top4 = np.argsort(sb["ST_tot"])[::-1][:4]
    for idx in top4:
        ax.semilogx(ns, [x["ST_tot"][idx] for x in s3["sobol_convergence"]], "o-", lw=1.8,
                    label=sb["factors"][idx].replace("_", " "))
    ax.set_xlabel("Saltelli base sample size $N$")
    ax.set_ylabel(r"Total-order index $S_{T,i}$")
    ax.set_title("(b) Sobol estimator convergence")
    ax.legend(frameon=False, fontsize=8)
    ax.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(f"{FIGS}/fig4_variance_budget.png")
    plt.close(fig)


def main():
    s1 = json.load(open(f"{DATA}/stage1_results.json"))
    s2 = json.load(open(f"{DATA}/stage2_results.json"))
    s3 = json.load(open(f"{DATA}/stage3_results.json"))
    ex = json.load(open(f"{DATA}/extra_checks.json"))
    fig1_gr_ablation(s1)
    fig2_hills_scaling(s1, s2, ex)
    fig3_intrinsic_rates_phase(s3)
    fig4_variance_budget(s3)
    print(f"Generated 4 figures in {FIGS}/")


if __name__ == "__main__":
    main()
