"""Generate 4 publication-quality figures for PC-005910 from JSON data outputs."""

from __future__ import annotations

import json
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def _style():
    plt.rcParams.update({
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.labelsize": 9.8,
        "legend.fontsize": 8.0,
        "figure.dpi": 150,
        "axes.grid": True,
        "grid.alpha": 0.28,
        "lines.linewidth": 1.7,
    })


def make_fig1(boris: dict, out_dir: pathlib.Path):
    fig, axs = plt.subplots(2, 2, figsize=(11.2, 8.2))

    # (a) Self-test: Boris vs exact linear-impulse Born formula
    ax = axs[0, 0]
    checks = boris["self_tests"]["linear_impulse_benchmark"]["checks"]
    x = np.array([c["dB_over_B0"] for c in checks])
    ys = np.array([c["sim_var_dmu"] for c in checks])
    ya = np.array([c["analytic_var_dmu"] for c in checks])
    ax.loglog(x, ya, "k--", label=r"Exact linear impulse ($\propto (\delta B_w/B_0)^2$)")
    ax.loglog(x, ys, "o-", color="#1f77b4", markersize=5.5, label="Boris test-particle")
    for xi, ysi, ci in zip(x, ys, checks):
        if xi in (1e-4, 1e-3, 1e-2, 3e-2):
            ax.annotate(f"{ci['ratio_sim_to_analytic']:.3f}", (xi, ysi), textcoords="offset points",
                        xytext=(4, -12 if xi >= 1e-2 else 7), fontsize=7.5, color="#1f77b4")
    ax.set_xlabel(r"Wave amplitude $\delta B_w / B_0$")
    ax.set_ylabel(r"$\langle (\Delta\mu)^2 \rangle$")
    ax.set_title(r"(a) Uniform-field benchmark ($\omega/\Omega_{ce}=0.10$, $E_{\rm res}$)")
    ax.legend(loc="upper left")

    # (b) eta_dip vs E for Delta_B in {0.05, 0.15, 0.30, 0.50} at dB_w/B_0 = 0.01 + WKB-off
    ax = axs[0, 1]
    bb = boris["sweeps"]["broadband_grid"]
    colors = {0.05: "#2ca02c", 0.15: "#1f77b4", 0.30: "#ff7f0e", 0.50: "#d62728"}
    for dB_d, col in colors.items():
        rows = sorted([r for r in bb if abs(r["dB_w_over_B0"] - 0.01) < 1e-9 and abs(r["delta_B_dip"] - dB_d) < 1e-9],
                      key=lambda z: z["e_ev"])
        ax.plot([r["e_ev"] for r in rows], [r["eta_dip_strahl"] for r in rows], "o-", color=col,
                label=rf"$\Delta B_{{\rm dip}}={dB_d:.2f}$ (WKB on)")
    nw = boris["sweeps"]["wkb_ablation"]
    nw30 = sorted([r for r in nw if abs(r["delta_B_dip"] - 0.30) < 1e-9], key=lambda z: z["e_ev"])
    ax.plot([r["e_ev"] for r in nw30], [r["eta_dip_strahl_nowkb"] for r in nw30], "s--", color="#ff7f0e",
            alpha=0.75, label=r"$\Delta B_{\rm dip}=0.30$ (WKB off)")
    ax.axhline(1.0, color="gray", lw=1.0, ls=":")
    ax.set_xlabel("Electron energy $E$ (eV)")
    ax.set_ylabel(r"$\eta_{\rm dip} = \langle(\Delta\mu)^2\rangle_{\rm dip} / \langle(\Delta\mu)^2\rangle_{\rm unif}$")
    ax.set_title(r"(b) Broadband dip enhancement ($\delta B_w/B_0=0.01$, $L_{\rm dip}=100\,d_e$)")
    ax.legend(ncol=2, fontsize=7.3)

    # (c) Single-dip RMS pitch-angle kick vs dB_w/B_0 (+ uniform & strahl-aligned control)
    ax = axs[1, 0]
    for e_ev, col in ((100.0, "#9467bd"), (300.0, "#1f77b4"), (700.0, "#2ca02c"), (1000.0, "#d62728")):
        rd = sorted([r for r in bb if r["e_ev"] == e_ev and abs(r["delta_B_dip"] - 0.30) < 1e-9],
                    key=lambda z: z["dB_w_over_B0"])
        ru = sorted([r for r in bb if r["e_ev"] == e_ev and r["delta_B_dip"] == 0.0],
                    key=lambda z: z["dB_w_over_B0"])
        ax.loglog([r["dB_w_over_B0"] for r in rd], [r["dalpha_rms_deg_strahl"] for r in rd],
                  "o-", color=col, label=f"{e_ev:.0f} eV (dip 0.30)")
        if e_ev == 300.0:
            ax.loglog([r["dB_w_over_B0"] for r in ru], [r["dalpha_rms_deg_strahl"] for r in ru],
                      "x--", color=col, alpha=0.7, label="300 eV (uniform)")
    al = [r for r in boris["sweeps"]["aligned_control"] if r["e_ev"] == 300.0 and abs(r["delta_B_dip"] - 0.30) < 1e-9]
    if al:
        ax.scatter([0.01], [max(al[0]["dalpha_rms_deg_strahl_aligned"], 1e-3)], marker="*", s=110, color="k",
                   zorder=6, label=r"300 eV aligned (actual $1.2\times 10^{-4\circ}$)")
    ax.set_xlabel(r"Broadband amplitude $\delta B_w / B_0$")
    ax.set_ylabel(r"Single-dip $\Delta\alpha_{\rm rms}$ (deg)")
    ax.set_title(r"(c) Single-dip scattering & counter-streaming asymmetry")
    ax.legend(fontsize=7.3, loc="lower right")

    # (d) Dip scale-length sweep & monochromatic resonance sweeping
    ax = axs[1, 1]
    sc = boris["sweeps"]["scale_sweep"]
    fx = sorted([r for r in sc if r["mode"] == "fixed_sigma80"], key=lambda z: z["L_dip"])
    pr = sorted([r for r in sc if r["mode"] == "prop_sigma0.8L"], key=lambda z: z["L_dip"])
    ax.semilogx([r["L_dip"] for r in fx], [r["eta_dip_strahl"] for r in fx], "o-", color="#1f77b4",
                label=r"Fixed packet $\sigma_z=80\,d_e$")
    ax.semilogx([r["L_dip"] for r in pr], [r["eta_dip_strahl"] for r in pr], "s--", color="#d62728",
                label=r"Proportional $\sigma_z=0.8\,L_{\rm dip}$")
    ax.axhline(1.0, color="gray", lw=1.0, ls=":")
    ax.set_xlabel(r"Dip half-width $L_{\rm dip} / d_e$")
    ax.set_ylabel(r"$\eta_{\rm dip}$ (300 eV, $\Delta B_{\rm dip}=0.30$)")
    ax.set_title(r"(d) Dip scale-length dependence ($\delta B_w/B_0=0.01$)")
    ax.legend(loc="best")

    fig.suptitle("PC-005910 Stage 1: Relativistic Boris Electron Scattering in Magnetic Dips", fontsize=12, y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    fig.savefig(out_dir / "fig1_boris_validation_and_eta.png")
    plt.close(fig)


def make_fig2(fp: dict, out_dir: pathlib.Path):
    fig, axs = plt.subplots(2, 2, figsize=(11.4, 8.2))
    ab = fp["ablations"]
    r_au = np.array(ab["B_coulomb_plus_bg_whistler"]["r_au"])

    # (a) q_e(r)/q_e(10 R_sun) log-log
    ax = axs[0, 0]
    styles = [
        ("A_coulomb_only", "A: Coulomb + ambipolar", "#7f7f7f", ":"),
        ("B_coulomb_plus_bg_whistler", "B: + bg whistlers (ref)", "k", "-"),
        ("C_bg_plus_path_len", "C: + SB path lengthening", "#1f77b4", "--"),
        ("D1_full_psp_dBw001", r"D1: + PSP dips ($\delta B_w=0.01$)", "#2ca02c", "-"),
        ("D2_full_psp_dBw003", r"D2: + PSP dips ($\delta B_w=0.03$)", "#ff7f0e", "-"),
        ("D3_full_psp_dBw010_peak", r"D3: + PSP dips ($\delta B_w=0.10$)", "#d62728", "-"),
        ("E3_ext_to_1au_dBw003", r"E3: ext. 1 au ($\delta B_w=0.03$)", "#9467bd", "-."),
    ]
    for key, lbl, col, ls in styles:
        ax.loglog(r_au, ab[key]["q_tot_norm"], ls=ls, color=col, label=lbl)
    # Reference r^-2 and r^-2.7 anchored at 0.13 au
    m = r_au >= 0.13
    q0 = np.interp(0.13, r_au, ab["B_coulomb_plus_bg_whistler"]["q_tot_norm"])
    ax.fill_between(r_au[m], q0 * (r_au[m] / 0.13) ** (-3.0), q0 * (r_au[m] / 0.13) ** (-2.4),
                    color="gold", alpha=0.18, label=r"Halekas+21 ($r^{-2.4\text{ to }-3.0}$)")
    ax.axvspan(28.0 / 215.0, 65.0 / 215.0, color="#1f77b4", alpha=0.08, label=r"PSP dip window ($28\text{–}65\,R_\odot$)")
    ax.set_xlabel("Heliocentric distance $r$ (au)")
    ax.set_ylabel(r"$q_e(r) / q_e(10\,R_\odot)$")
    ax.set_title("(a) Radial electron heat flux (conservative total-$W$ FP)")
    ax.legend(fontsize=6.9, loc="lower left")

    # (b) Relative change Delta q_e(r)/q_B(r) (%) — conservative AND Coulomb slowing-down!
    ax = axs[0, 1]
    q_ref = np.array(ab["B_coulomb_plus_bg_whistler"]["q_tot_norm"])
    q_dref = np.array(ab["B_drag_ref"]["q_tot_norm"])
    for key, ref, lbl, col, ls in [
        ("C_bg_plus_path_len", q_ref, "C: Path len (cons.)", "#1f77b4", "--"),
        ("D2_full_psp_dBw003", q_ref, r"D2: Full PSP 0.03 (cons.)", "#ff7f0e", ":"),
        ("E1_drag_dips_only_dBw003", q_dref, r"E1_drag: Dips only (0.03)", "#17becf", "-"),
        ("C_drag_path_only", q_dref, r"C_drag: Path only ($\kappa=2$)", "#1f77b4", "-"),
        ("D4_drag_full_dBw0005", q_dref, r"D4_drag: Full 0.005 ($\kappa=2$)", "#7f7f7f", "--"),
        ("D2_drag_full_dBw003", q_dref, r"D2_drag: Full 0.03 ($\kappa=2$)", "#2ca02c", "-"),
        ("C_drag_path_only_k38", q_dref, r"C_drag: Path only ($\kappa=3.8$)", "#ff7f0e", "--"),
        ("D2_drag_full_k38_dBw003", q_dref, r"D2_drag: Full 0.03 ($\kappa=3.8$)", "#d62728", "-"),
        ("E3_drag_ext_1au_dBw003", q_dref, r"E3_drag: Ext 1 au ($\kappa=2$)", "#8c564b", "-."),
    ]:
        dq = (np.array(ab[key]["q_tot_norm"]) - ref) / ref * 100.0
        ax.semilogx(r_au, dq, ls=ls, color=col, label=lbl)
    ax.axvspan(28.0 / 215.0, 65.0 / 215.0, color="#1f77b4", alpha=0.08)
    ax.set_xlabel("Heliocentric distance $r$ (au)")
    ax.set_ylabel(r"$\Delta q_e(r) / q_{\rm ref}(r)$ (%)")
    ax.set_title("(b) Conservative vs. core-thermalizing (drag) suppression")
    ax.legend(fontsize=6.2, loc="lower left")

    # (c) 300 eV strahl PAW HWHM vs r (highlighting amplitude dependence!)
    ax = axs[1, 0]
    styles_paw = [
        ("A_coulomb_only", "A: Coulomb + ambipolar", "#7f7f7f", ":"),
        ("B_coulomb_plus_bg_whistler", "B: + bg whistlers (ref)", "k", "-"),
        ("C_bg_plus_path_len", "C: + SB path lengthening", "#1f77b4", "--"),
        ("D4_full_psp_dBw0005_mean", r"D4: + PSP dips ($\delta B_w=0.005$)", "#17becf", "-."),
        ("D1_full_psp_dBw001", r"D1: + PSP dips ($\delta B_w=0.01$)", "#2ca02c", "-"),
        ("D2_full_psp_dBw003", r"D2: + PSP dips ($\delta B_w=0.03$)", "#ff7f0e", "-"),
        ("D3_full_psp_dBw010_peak", r"D3: + PSP dips ($\delta B_w=0.10$)", "#d62728", "-"),
        ("E3_ext_to_1au_dBw003", r"E3: ext. 1 au ($\delta B_w=0.03$)", "#9467bd", "-."),
    ]
    for key, lbl, col, ls in styles_paw:
        ax.plot(r_au, ab[key]["paw_hwhm_300_deg"], ls=ls, color=col, label=lbl)
    ax.axvspan(28.0 / 215.0, 65.0 / 215.0, color="#1f77b4", alpha=0.08)
    ax.set_xlabel("Heliocentric distance $r$ (au)")
    ax.set_ylabel("300 eV strahl PAW HWHM (deg)")
    ax.set_ylim(10.0, 78.0)
    ax.set_title("(c) Amplitude-dependent 300 eV strahl broadening")
    ax.legend(fontsize=6.5, loc="upper left", framealpha=0.92)

    # (d) Summary bar chart: Delta q_e(1 au) (cons vs drag) and Delta <mu>(0.3 au) (%)
    ax = axs[1, 1]
    keys_bar = [
        ("C_bg_plus_path_len", "C_drag_path_only", "C\npath"),
        ("E1_no_path_only_dips_dBw0005", "E1_drag_dips_only_dBw0005", "E1\n.005"),
        ("E1_no_path_only_dips_dBw003", "E1_drag_dips_only_dBw003", "E1\n.03"),
        ("D4_full_psp_dBw0005_mean", "D4_drag_full_dBw0005", "D4\n.005"),
        ("D1_full_psp_dBw001", "D1_drag_full_dBw001", "D1\n.01"),
        ("D2_full_psp_dBw003", "D2_drag_full_dBw003", "D2\n.03"),
        ("D3_full_psp_dBw010_peak", "D3_drag_full_dBw010", "D3\n.10"),
        ("E3_ext_to_1au_dBw003", "E3_drag_ext_1au_dBw003", "E3\next .03"),
    ]
    q_b1 = ab["B_coulomb_plus_bg_whistler"]["q_1au_norm"]
    q_db1 = ab["B_drag_ref"]["q_1au_norm"]
    mu_b03 = ab["B_coulomb_plus_bg_whistler"]["mu_mean_030au"]
    dq_c = [(ab[kc]["q_1au_norm"] - q_b1) / q_b1 * 100.0 for kc, _, _ in keys_bar]
    dq_d = [(ab[kd]["q_1au_norm"] - q_db1) / q_db1 * 100.0 for _, kd, _ in keys_bar]
    dmu_03 = [(ab[kc]["mu_mean_030au"] - mu_b03) / mu_b03 * 100.0 for kc, _, _ in keys_bar]
    xi = np.arange(len(keys_bar))
    w = 0.27
    ax.bar(xi - w, dq_c, width=w, color="#1f77b4", label=r"$\Delta q_e(1\,\mathrm{au})$ cons.")
    ax.bar(xi, dq_d, width=w, color="#d62728", label=r"$\Delta q_e(1\,\mathrm{au})$ w/ drag")
    ax.bar(xi + w, dmu_03, width=w, color="#ff7f0e", label=r"$\Delta\langle\mu\rangle(0.3\,\mathrm{au})$")
    ax.axhline(-10.0, color="gray", ls=":", lw=1.0)
    ax.set_xticks(xi)
    ax.set_xticklabels([l for _, _, l in keys_bar], fontsize=7.6)
    ax.set_ylabel("Change vs. baseline B (%)")
    ax.set_title(r"(d) Net $q_e$ (cons. vs. drag) vs. mean cosine $\langle\mu\rangle$")
    ax.legend(fontsize=7.3)

    fig.suptitle("PC-005910 Stage 2: Focused-Transport Fokker–Planck Ablations (10 $R_\\odot \\to$ 1 au)", fontsize=12, y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    fig.savefig(out_dir / "fig2_radial_heatflux_and_ablations.png")
    plt.close(fig)


def make_fig3(fp: dict, out_dir: pathlib.Path):
    fig, axs = plt.subplots(1, 3, figsize=(15.0, 4.6))
    panels = [
        ("psp_window_drag", "dq_1au_rel", r"(a) Core-thermalizing $q_e(1\,\mathrm{au})$ drop" "\n" r"(PSP $28\text{–}65\,R_\odot$, dips only)", [1, 2, 5, 10], r"$q_e(1\,\mathrm{au})$ drop (%)"),
        ("extended_drag", "dq_1au_rel", r"(b) Core-thermalizing $q_e(1\,\mathrm{au})$ drop" "\n" r"(Ext. $28\text{–}215\,R_\odot$, dips only)", [2, 5, 10], r"$q_e(1\,\mathrm{au})$ drop (%)"),
        ("psp_window_28_65Rs", "dmu_030au_rel", r"(c) Heat-flux efficiency $\langle\mu\rangle(0.3\,\mathrm{au})$ drop" "\n" r"(PSP $28\text{–}65\,R_\odot$, dips only)", [10, 20, 30, 40], r"$\langle\mu\rangle(0.3\,\mathrm{au})$ drop (%)"),
    ]
    for ax, (mkey, field, title, clevs, cblbl) in zip(axs, panels):
        mp = fp["threshold_maps"][mkey]
        fe = np.array(mp["f_eff_grid"])
        dbw = np.array(mp["dBw_grid"])
        Z = -np.array(mp[field]) * 100.0
        X, Y = np.meshgrid(fe, dbw, indexing="ij")
        vmax = max(12.0, float(np.max(Z))) if mkey != "psp_window_drag" else max(7.0, float(np.max(Z)))
        cf = ax.contourf(X, Y, Z, levels=np.linspace(0.0, vmax, 15), cmap="viridis", extend="max")
        valid_levs = [lv for lv in clevs if float(np.min(Z)) < lv < float(np.max(Z))]
        if valid_levs:
            cs = ax.contour(X, Y, Z, levels=valid_levs, colors=["white", "yellow", "red", "black"][:len(valid_levs)], linewidths=1.8)
            ax.clabel(cs, fmt="%d%%", fontsize=8.0)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.plot([0.075], [0.005], "wo", markersize=6.5, mec="k", label=r"Mean $\delta B_w/B_0\approx 0.005$")
        ax.plot([0.075], [0.03], "ws", markersize=6.5, mec="k", label=r"Strong dip $\approx 0.03$")
        ax.plot([0.075], [0.08], "w^", markersize=7.5, mec="k", label=r"Peak packet $\approx 0.08$")
        ax.axvspan(0.0375, 0.15, color="white", alpha=0.14, ls="--", lw=1.0)
        ax.set_xlabel(r"$f_{\rm eff} = f_{\rm wh|dip}\,g_{\rm cs}\,(N_{\rm dips}/2)$")
        ax.set_ylabel(r"Dip whistler amplitude $\delta B_w / B_0$")
        ax.set_title(title, fontsize=9.8)
        fig.colorbar(cf, ax=ax, label=cblbl)
        if mkey == "psp_window_drag":
            ax.legend(fontsize=7.0, loc="lower left", framealpha=0.88)

    fig.suptitle(r"PC-005910: Critical Threshold Maps for Switchback-Dip Scattering ($P_{\rm SB}\nu_{\rm SB}$, excl. path lengthening)", fontsize=11.5, y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(out_dir / "fig3_critical_threshold_contours.png")
    plt.close(fig)


def make_fig4(boris: dict, fp: dict, out_dir: pathlib.Path):
    fig, axs = plt.subplots(2, 2, figsize=(11.2, 7.8))

    # (a) Stage-1 Boris dt & N_p convergence
    ax = axs[0, 0]
    dts = boris["convergence"]["dt_sweep"]
    nps = boris["convergence"]["np_sweep"]
    ax.plot([r["dt"] for r in dts], [r["eta_dip"] for r in dts], "o-", color="#1f77b4", label=r"$\eta_{\rm dip}$ vs $\Delta t\,\Omega_{ce}$")
    ax.set_xlabel(r"Boris timestep $\Delta t\,\Omega_{ce}$")
    ax.set_ylabel(r"$\eta_{\rm dip}$ (300 eV, $\Delta B_{\rm dip}=0.30$)", color="#1f77b4")
    ax.set_title(r"(a) Stage-1 Boris convergence ($\Delta t$ and $N_p$)")
    ax2 = ax.twiny()
    ax2.set_xscale("log")
    ax2.plot([r["n_per_mu"] for r in nps], [r["eta_dip"] for r in nps], "s--", color="#d62728", label=r"$\eta_{\rm dip}$ vs $N_p/\mu$")
    ax2.set_xlabel(r"Particles per $\mu_0$ bin ($N_p/\mu$)", color="#d62728")
    ax.invert_xaxis()
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, fontsize=7.3, loc="lower left")

    # (b) Stage-1 seed and z_half invariance
    ax = axs[0, 1]
    sds = boris["convergence"]["seed_sweep"]
    zhs = boris["convergence"]["zhalf_sweep"]
    xs = np.arange(len(sds) + len(zhs))
    ys = [r["eta_dip"] for r in sds] + [r["eta_dip"] for r in zhs]
    labs = [f"sd={r['seed']}" for r in sds] + [f"zh={r['z_half']:.0f}" for r in zhs]
    cols = ["#1f77b4"] * len(sds) + ["#ff7f0e"] * len(zhs)
    ax.bar(xs, ys, color=cols, alpha=0.88)
    ax.axhline(np.mean([r["eta_dip"] for r in sds]), color="k", ls="--", lw=1.0)
    ax.set_xticks(xs)
    ax.set_xticklabels(labs, rotation=30, fontsize=7.5)
    ax.set_ylabel(r"$\eta_{\rm dip}$")
    ax.set_ylim(0, max(ys) * 1.25)
    ax.set_title(r"(b) Stage-1 seed & box-length ($z_{\rm half}$) invariance")

    # (c) Stage-2 FP convergence (+1 refinement beyond headline)
    ax = axs[1, 0]
    conv = fp["convergence"]
    labs_c = [f"{r['n_r']}×{r['n_mu']}×{r['n_W']}" for r in conv]
    xi = np.arange(len(conv))
    dq_d_vals = [r["dq_drag_1au_pct"] for r in conv]
    ax.plot(xi, dq_d_vals, "o-", color="#d62728", label=r"$\Delta q_e(1\,\mathrm{au})$ drag (%) [D2]")
    ax.set_xticks(xi)
    ax.set_xticklabels(labs_c, fontsize=7.5)
    ax.set_xlabel(r"FP grid $(N_r \times N_\mu \times N_W)$")
    ax.set_ylabel(r"$\Delta q_{e,\rm drag}(1\,\mathrm{au})$ (%)", color="#d62728")
    ax.axvline(2, color="gray", ls=":", lw=1.0)
    ylo, yhi = ax.get_ylim()
    ax.text(2.06, ylo + 0.08 * (yhi - ylo), "headline", fontsize=7.2, color="gray")
    axr = ax.twinx()
    axr.plot(xi, [r["paw_300_03au_sb"] for r in conv], "s--", color="#1f77b4", label=r"PAW$_{300}(0.3\,\mathrm{au})$ [deg]")
    axr.set_ylabel(r"PAW$_{300}(0.3\,\mathrm{au})$ (deg)", color="#1f77b4")
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = axr.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, fontsize=7.2, loc="center right")
    ax.set_title("(c) Stage-2 FP grid convergence (+1 refinement)")

    # (d) Path-length & drag sensitivity summary (data-derived + unconstrained lambda_SB)
    ax = axs[1, 1]
    sens = fp["sensitivity"]
    ab = fp["ablations"]
    pm = sens["path_model_sweep"]
    ul = {r["lambda_const"]: r for r in sens["unconstrained_lambda_sweep"]["rows"]}
    q_dref = ab["B_drag_ref"]["q_1au_norm"]
    ln05 = [r for r in sens["amplitude_dependence"]["lognormal_mean_0005"] if abs(r["sigma_dex"] - 0.5) < 1e-9][0]
    items = [
        ("Cons. D2 (no drag)", (ab["D2_full_psp_dBw003"]["q_1au_norm"] - ab["B_coulomb_plus_bg_whistler"]["q_1au_norm"]) / ab["B_coulomb_plus_bg_whistler"]["q_1au_norm"] * 100.0),
        ("Drag: dips only (E1, 0.005)", pm["no_path_len"]["dq_full_drag_dBw0005_pct"]),
        ("Drag: dips only (E1, 0.03)", pm["no_path_len"]["dq_full_drag_1au_pct"]),
        (r"Drag: Li+26 med ($\kappa=1$, D2)", pm["li2026_med_k1.0"]["dq_full_drag_1au_pct"]),
        (r"Drag: Li+26 path only ($\kappa=2$)", pm["li2026_hairpin_k2.0_nom"]["dq_path_drag_1au_pct"]),
        (r"Drag: log-norm $\langle 0.005\rangle$ ($\kappa=2$)", ln05["dq_full_k2_drag_pct"]),
        (r"Drag: Li+26 full D2 ($\kappa=2$)", pm["li2026_hairpin_k2.0_nom"]["dq_full_drag_1au_pct"]),
        (r"3D cont. slow-down D2 ($\kappa=2$)", fp["continuous_slowdown_benchmark"]["D2_full_k2_dq_pct"]),
        ("Drag: Badman+21 floor (D2)", pm["badman2021_floor"]["dq_full_drag_1au_pct"]),
        (r"Drag: Li+26 path only ($\kappa=3.8$)", pm["li2026_upper_k3.8"]["dq_path_drag_1au_pct"]),
        (r"Drag: Li+26 full D2 ($\kappa=3.8$)", pm["li2026_upper_k3.8"]["dq_full_drag_1au_pct"]),
        (r"3D cont. slow-down D2 ($\kappa=3.8$)", fp["continuous_slowdown_benchmark"]["Li26_k38_D2_003_dq_pct"]),
        (r"Stacked $\kappa=3.8$+rad+trap (D2)", sens["kappa38_extra_checks"]["radial_plus_trapped_D2_pct"]),
        (r"Unconstr. $\lambda_{\rm SB}=1.30$ (D2)", ul[1.30]["dq_full_drag_1au_pct"]),
        (r"Unconstr. $\lambda_{\rm SB}=1.50$ (D2)", ul[1.50]["dq_full_drag_1au_pct"]),
    ]
    yi = np.arange(len(items))
    vals = [v for _, v in items]
    cols_s = [
        "#1f77b4", "#ffbb78", "#ff7f0e", "#2ca02c", "#17becf", "#aec7e8", "#d62728", "#b22222",
        "#9467bd", "#ff9896", "#c44e52", "#8b0000", "#a52a2a", "#555555", "#222222",
    ]
    ax.barh(yi, vals, color=cols_s, alpha=0.88)
    ax.set_yticks(yi)
    ax.set_yticklabels([k for k, _ in items], fontsize=6.7)
    ax.invert_yaxis()
    ax.axvline(-10.0, color="gray", ls=":", lw=1.0)
    ax.set_xlabel(r"$\Delta q_e(1\,\mathrm{au})$ vs. matched baseline B (%)")
    ax.set_title(r"(d) Data-derived vs. unconstrained $\lambda_{\rm SB}$ sensitivity")

    fig.suptitle("PC-005910: Convergence & Parameter Sensitivity Summary", fontsize=12, y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    fig.savefig(out_dir / "fig4_convergence_and_sensitivity.png")
    plt.close(fig)


def main():
    _style()
    base = pathlib.Path(__file__).resolve().parent
    data_dir = base / "data"
    boris = json.loads((data_dir / "boris_dip_results.json").read_text())
    fp = json.loads((data_dir / "fp_transport_results.json").read_text())
    make_fig1(boris, base)
    make_fig2(fp, base)
    make_fig3(fp, base)
    make_fig4(boris, fp, base)
    print("Generated 4 figures in", base)


if __name__ == "__main__":
    main()
