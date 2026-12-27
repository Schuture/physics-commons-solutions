#!/usr/bin/env python3
"""Generate 4 publication-grade figures for PC-012972 (revised with consistent Ra_d(eta_a)
and explicit SSC-mapping sensitivity comparison)."""
import argparse
import csv
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({
    "font.size": 9.5, "axes.titlesize": 10.5, "axes.labelsize": 9.5,
    "legend.fontsize": 8, "xtick.labelsize": 8.5, "ytick.labelsize": 8.5,
    "savefig.dpi": 180, "figure.facecolor": "white",
})


def load_csv(p):
    with open(p, newline="") as f:
        return list(csv.DictReader(f))


def fl(x):
    try:
        return float(x)
    except Exception:
        return np.nan


def fig1_stokes_physics(dd, outdir):
    rows = load_csv(os.path.join(dd, "stokes_patch2d_suite.csv"))
    syn = json.load(open(os.path.join(dd, "synthesis_summary.json")))
    fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.6))

    # (a) Temperature snapshot of vigorous SSC
    ax = axes[0, 0]
    p_ssc = os.path.join(dd, "fields", "p_eta_1e19.npz")
    if os.path.exists(p_ssc):
        d = np.load(p_ssc)
        im = ax.pcolormesh(d["xc"] / 1e3, d["zc"] / 1e3, d["theta"].T,
                           cmap="RdBu_r", vmin=-60, vmax=140, shading="auto")
        ax.invert_yaxis()
        ax.axhline(95, color="k", ls="--", lw=0.9, label=r"$h_L = 95$ km")
        plt.colorbar(im, ax=ax, label=r"$\theta = T - T_{\mathrm{ref}}$ (K)", shrink=0.9)
        ax.set_xlabel("x (km)"); ax.set_ylabel("Depth z (km)")
        ax.set_title(r"(a) 2D Stokes SSC snapshot ($\eta_a=10^{19}$ Pa$\cdot$s, 160 Myr)")
        ax.legend(loc="lower right", framealpha=0.85)

    # (b) Survival curves f(t) across viscosity sweep
    ax = axes[0, 1]
    for fn, lbl, col in [
        ("p_eta_1e21.npz", r"$\eta_a=10^{21}$ (cond.)", "#1f4e79"),
        ("p_eta_3e19.npz", r"$\eta_a=3\times10^{19}$ (onset)", "#2e8b57"),
        ("p_eta_1e19.npz", r"$\eta_a=10^{19}$ (SSC)", "#d95f02"),
        ("p_eta_3e18.npz", r"$\eta_a=3\times10^{18}$ (vig. SSC)", "#b2182b"),
        ("p_hL_0_eta1e19.npz", r"$h_L=0$, $10^{19}$ (ridge)", "#7570b3"),
        ("p_hL_220_eta1e19.npz", r"$h_L=220$ km, $10^{19}$ (craton)", "#525252"),
        ("p_fc050_eta1e19.npz", r"$f_c=0.50$, $10^{19}$", "#e7298a"),
    ]:
        fp = os.path.join(dd, "fields", fn)
        if os.path.exists(fp):
            d = np.load(fp)
            ax.plot(d["t_arr"], d["f_arr"], lw=1.8, color=col, label=lbl)
    ax.axhline(1.0 / np.e, color="k", ls=":", lw=0.8, label="1/e")
    ax.set_xlabel("Time (Myr)"); ax.set_ylabel(r"Survival fraction $f(t) = B(t)/B_0$")
    ax.set_title("(b) 2D Stokes buoyancy survival curves (adiabatic base)")
    ax.set_ylim(0, 1.05); ax.grid(alpha=0.25)
    ax.legend(ncol=1, fontsize=7.2, loc="lower left")

    # (c) SSC enhancement factor vs ambient-viscosity Ra_d
    ax = axes[1, 0]
    pts = syn["ssc_fit_from_stokes2d"]["pts"]
    if pts:
        ras = np.array([p["Ra_d"] for p in pts])
        eo = np.array([p["enh_obs"] for p in pts])
        ra_grid = np.logspace(1.5, 4.5, 200)
        rac = syn["ssc_fit_from_stokes2d"]["Ra_c_fit"]
        a_f = syn["ssc_fit_from_stokes2d"]["a_fit_p13"]
        ef = 1.0 + a_f * np.maximum(ra_grid / rac - 1.0, 0.0)**(1.0 / 3.0)
        ax.semilogx(ras, eo, "o", ms=7, color="#d95f02", label="2D Stokes tail ratio (insul. base)")
        ax.semilogx(ra_grid, ef, "-", lw=1.8, color="#1f4e79",
                    label=rf"$1 + {a_f:.2f}\,(Ra_d/{rac:.0f}-1)_+^{{1/3}}$ ($R^2={syn['ssc_fit_from_stokes2d']['r2_enh']:.2f}$)")
        ax.axvline(rac, color="gray", ls="--", lw=0.8)
    ax.set_xlabel(r"Plume-layer Rayleigh number $Ra_d(\eta_a)$")
    ax.set_ylabel(r"SSC speedup $E_{\mathrm{ssc}} = \tau_{\mathrm{cond}} / \tau_{\mathrm{tail}}$")
    ax.set_title("(c) Insulating-base 2D Stokes SSC speedup")
    ax.grid(alpha=0.25); ax.legend(fontsize=7.5)

    # (d) Lid thickness h_L sweep: full-column vs Parsons-Daly depth-kernel vs high-pass
    ax = axes[1, 1]
    sub = [r for r in rows if r["name"] in (
        "p_hL_0_eta1e19", "p_hL_15_eta1e19", "p_hL_35_eta1e19", "p_hL_65_eta1e19",
        "p_eta_1e19", "p_hL_150_eta1e19", "p_hL_220_eta1e19"
    )]
    sub.sort(key=lambda r: fl(r["hL_km"]))
    hLs = [fl(r["hL_km"]) for r in sub]
    ax.plot(hLs, [fl(r["tau_int"]) for r in sub], "o-", color="#1f4e79", label=r"$\tau_{\mathrm{int}}(0\text{--}t_{\mathrm{end}})$ full column")
    ax.plot(hLs, [fl(r["tau_K_int"]) for r in sub], "s--", color="#d95f02", label=r"$\tau_K$ Parsons-Daly $\lambda$=1500 km")
    ax.plot(hLs, [fl(r["tau_hp_int"]) for r in sub], "^:", color="#2e8b57", label=r"$\tau_{\mathrm{hp}}$ high-pass above mean")
    ax.axhline(45.0, color="k", ls="-.", lw=1.0, label="Hoggard 45 Myr")
    ax.set_xlabel(r"Lithospheric lid thickness $h_L$ (km)")
    ax.set_ylabel(r"Integrated decay time $\tau$ (Myr)")
    ax.set_title(r"(d) Lid-thickness control ($\eta_a=10^{19}$, adiabatic base)")
    ax.grid(alpha=0.25); ax.legend(fontsize=7.3)

    plt.tight_layout()
    plt.savefig(os.path.join(outdir, "fig1_stokes_physics.png"))
    plt.close(fig)


def fig2_3d_and_analytical(dd, outdir):
    lub = load_csv(os.path.join(dd, "lubrication3d_long.csv"))
    syn = json.load(open(os.path.join(dd, "synthesis_summary.json")))
    fig, axes = plt.subplots(1, 3, figsize=(12.4, 4.1))

    # (a) 3D lubrication vs 1D analytical reduction (mult_Bi and div_tau if available)
    ax = axes[0]
    cases = syn["validation_vs_lubrication3d"]["cases"]
    x_obs = [c["tau_3d_obs"] for c in cases]
    y_pre = [c["tau_ana_dobs"] for c in cases]
    all_v = x_obs + y_pre
    vdiv = syn.get("validation_vs_lubrication3d_divtau")
    if vdiv and vdiv.get("cases"):
        xd = [c["tau_3d_obs"] for c in vdiv["cases"]]
        yd = [c["tau_ana_dobs"] for c in vdiv["cases"]]
        all_v += xd + yd
    lims = [10, max(all_v) * 1.1]
    ax.plot(lims, lims, "k--", lw=1.0, label="1:1")
    ax.scatter(x_obs, y_pre, s=42, color="#1f4e79", zorder=4,
               label=f"mult_Bi (sim d), MAPE={100*syn['validation_vs_lubrication3d']['mape_dobs']:.1f}%")
    if vdiv and vdiv.get("cases"):
        ax.scatter(xd, yd, s=34, marker="^", color="#d95f02", alpha=0.85,
                   label=f"div_tau (sim d), MAPE={100*vdiv['mape_dobs']:.1f}%")
    for c in cases:
        if any(k in c["name"] for k in ("noSSC", "iceland_3d_dT120_3e19", "capeverde_3d_3e19", "craton_220km_3d", "grow2p5x")):
            short = c["name"].replace("_3d", "").replace("_3e19", "")
            ax.annotate(short, (c["tau_3d_obs"], c["tau_ana_dobs"]), fontsize=6.5, xytext=(3, 2), textcoords="offset points")
    ax.set_xlim(lims); ax.set_ylim(lims)
    ax.set_xlabel(r"3D lubrication $\tau_{3D}$ (Myr)")
    ax.set_ylabel(r"1D analytical reduction $\tau_{\mathrm{pred}}$ (Myr)")
    ax.set_title("(a) 3D spreading vs 1D analytical reduction")
    ax.grid(alpha=0.25); ax.legend(fontsize=7.3)

    # (b) Exact Robin(hL, d, Bi) regime contour map
    ax = axes[1]
    hL_g = np.linspace(0, 230, 120)
    d_g = np.linspace(25, 130, 120)
    HL, DG = np.meshgrid(hL_g, d_g)
    Bi = 2.5
    x = HL / DG
    A = (1.0 + 0.5 * Bi) / (1.0 + Bi * (1.0 + x))
    MYR = 1e6 * 365.25 * 86400.0
    TAU = ((DG * 1e3)**2 / 1e-6) * (0.5 * A * (1.0 + x)**2 - 1.0 / 6.0) / MYR
    cs = ax.contourf(HL, DG, np.clip(TAU, 0, 250), levels=[0, 20, 30, 40, 50, 70, 100, 140, 200, 250], cmap="viridis_r")
    c45 = ax.contour(HL, DG, TAU, levels=[45.0], colors="red", linewidths=2.0)
    ax.clabel(c45, fmt="45 Myr", fontsize=8)
    plt.colorbar(cs, ax=ax, label=r"$\tau_{\mathrm{Robin}}$ (Myr), $Bi=2.5$")
    ax.set_xlabel(r"Lid thickness $h_L$ (km)"); ax.set_ylabel(r"Plume layer thickness $d$ (km)")
    ax.set_title(r"(b) Exact $\tau_{\mathrm{Robin}}(h_L, d)$ & 45 Myr contour")

    # (c) Poiseuille factor beta = u_p / U vs Pi_3d
    ax = axes[2]
    pr = [r for r in lub if not r["name"].startswith("conv3d_") and np.isfinite(fl(r["beta_u"])) and np.isfinite(fl(r["Pi_3d"])) and fl(r["Pi_3d"]) < 1e4]
    pis = [fl(r["Pi_3d"]) for r in pr]
    betas = [fl(r["beta_u"]) for r in pr]
    ax.semilogx(pis, betas, "o", ms=7, color="#2e8b57")
    ax.axhline(0.5, color="gray", ls="--", lw=0.9, label="Couette (0.5 U)")
    ax.axhline(1.0, color="k", ls=":", lw=0.9, label="Plate speed (1.0 U)")
    for r in pr:
        short = r["name"].replace("_3d", "").replace("_3e19", "")
        if any(k in r["name"] for k in ("iceland", "capeverde", "noSSC", "louisville")):
            ax.annotate(short, (fl(r["Pi_3d"]), fl(r["beta_u"])), fontsize=6.5, xytext=(3, 2), textcoords="offset points")
    ax.set_xlabel(r"Buoyancy number $\Pi = Q_B g / (\eta_a U^2)$")
    ax.set_ylabel(r"Effective plume speed ratio $\beta = \bar{u}_p / U$")
    ax.set_title("(c) Couette-to-Poiseuille transition (3D)")
    ax.grid(alpha=0.25); ax.legend(fontsize=7.5)

    plt.tight_layout()
    plt.savefig(os.path.join(outdir, "fig2_3d_lubrication_and_model.png"))
    plt.close(fig)


def fig3_classes_and_global(dd, outdir):
    syn = json.load(open(os.path.join(dd, "synthesis_summary.json")))
    cat = load_csv(os.path.join(dd, "swells_catalog.csv"))

    fig, axes = plt.subplots(1, 3, figsize=(14.2, 5.2))

    # (a) Class-by-class predicted tau comparing mult_Bi vs div_tau (both consistent Ra_d(eta_a))
    ax = axes[0]
    cr_mb = syn["class_predictions_by_mapping_myr"]["mult_Bi"]
    cr_dt = syn["class_predictions_by_mapping_myr"]["div_tau"]
    order = [
        ("on_ridge_thermal", "On-ridge (thermal)"),
        ("on_ridge_comp", "On-ridge (+comp)"),
        ("near_ridge_thermal", "Near-ridge (thermal)"),
        ("young_ocean_lt20Myr", "Young ocean (<20 Myr)"),
        ("old_ocean_gt50Myr_fast", "Old ocean (>50 Myr, fast)"),
        ("old_ocean_gt50Myr_slow", "Old ocean (>50 Myr, slow)"),
        ("old_ocean_comp50", "Old ocean (50% comp)"),
        ("old_ocean_comp_pure", "Old ocean (pure comp)"),
        ("cont_mobile_magmatic", "Cont. mobile (magmatic)"),
        ("cont_craton_amagmatic", "Craton / amagmatic"),
    ]
    ys = np.arange(len(order))
    def vcol(verdict):
        return "#2e8b57" if verdict == "holds" else ("#e6ab02" if verdict == "marginal" else "#d73027")

    for i, (k, _) in enumerate(order):
        v1 = cr_mb[k]
        c1 = vcol(v1["holds_45"])
        ax.plot([v1["p2p5"], v1["p97p5"]], [i - 0.16, i - 0.16], color=c1, lw=1.1, alpha=0.55)
        ax.plot([v1["p16"], v1["p84"]], [i - 0.16, i - 0.16], color=c1, lw=3.6)
        ax.plot(v1["p50"], i - 0.16, "o", color="k", ms=4.2, zorder=5,
                label=r"$Bi_{\mathrm{eff}}=Bi_{\mathrm{bg}}E_{\mathrm{ssc}}$" if i == 0 else "")

        v2 = cr_dt[k]
        c2 = vcol(v2["holds_45"])
        ax.plot([v2["p2p5"], v2["p97p5"]], [i + 0.16, i + 0.16], color=c2, lw=1.0, ls="--", alpha=0.55)
        ax.plot([v2["p16"], v2["p84"]], [i + 0.16, i + 0.16], color=c2, lw=2.6, alpha=0.85)
        ax.plot(v2["p50"], i + 0.16, "D", color="white", mec="k", mew=1.1, ms=4.2, zorder=5,
                label=r"$\tau_{\mathrm{Robin}}/E_{\mathrm{ssc}}$" if i == 0 else "")

    ax.axvspan(35, 55, color="gray", alpha=0.14, label="Hoggard 45 (+10/-5) Myr")
    ax.axvline(45, color="k", ls="--", lw=1.0)
    ax.set_yticks(ys); ax.set_yticklabels([o[1] for o in order], fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel(r"Predicted decay time $\tau$ (Myr)")
    ax.set_title(r"(a) Swell-class $\tau$ across SSC mappings")
    ax.set_xlim(0, 310); ax.grid(axis="x", alpha=0.25); ax.legend(loc="upper right", fontsize=6.8)

    # (b) Benchmark swells comparing mult_Bi vs div_tau against literature constraints
    ax = axes[1]
    br_mb = syn["benchmark_swells_by_mapping_myr"]["mult_Bi"]
    br_dt = syn["benchmark_swells_by_mapping_myr"]["div_tau"]
    blist = [
        ("Iceland_thermal", "Iceland (th.)", 45.0, 12.0),
        ("Iceland_th_plus_comp", "Iceland (+comp)", 45.0, 12.0),
        ("Hawaii_steady_thermal", "Hawaii (steady th.)", 43.0, 8.0),
        ("Hawaii_steady_comp25", "Hawaii (+25% comp)", 43.0, 8.0),
        ("Hawaii_grow2p5x_70Myr", "Hawaii (2-3x growth)", 43.0, 8.0),
        ("Hawaii_lowEta_SSC", "Hawaii (low-eta SSC)", 23.5, 2.0),
        ("Louisville_weak", "Louisville (weak)", np.nan, np.nan),
        ("CapeVerde_slow_old", "Cape Verde (slow old)", np.nan, np.nan),
    ]
    yb = np.arange(len(blist))
    for i, (k, _, obs, oerr) in enumerate(blist):
        v1 = br_mb[k]; v2 = br_dt[k]
        ax.plot([v1["p16"], v1["p84"]], [i - 0.14, i - 0.14], color="#1f4e79", lw=3.5,
                label="mult_Bi 68% CI" if i == 0 else "")
        ax.plot(v1["p50"], i - 0.14, "o", color="white", mec="#1f4e79", mew=1.4, ms=5.0, zorder=5)
        ax.plot([v2["p16"], v2["p84"]], [i + 0.14, i + 0.14], color="#2e8b57", lw=2.8,
                label="div_tau 68% CI" if i == 0 else "")
        ax.plot(v2["p50"], i + 0.14, "D", color="white", mec="#2e8b57", mew=1.2, ms=4.5, zorder=5)
        if np.isfinite(obs):
            ax.errorbar(obs, i + 0.34, xerr=oerr, fmt="s", color="#d95f02", ms=3.8, capsize=2,
                        label="Lit. (RC99/H20 or Ma26)" if i == 0 else "")
    ax.axvline(45, color="k", ls="--", lw=0.9)
    ax.set_yticks(yb); ax.set_yticklabels([b[1] for b in blist], fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel(r"$\tau$ (Myr)")
    ax.set_title("(b) Benchmark swells (mult_Bi vs div_tau)")
    ax.set_xlim(0, 190); ax.grid(axis="x", alpha=0.25); ax.legend(loc="upper right", fontsize=6.8)

    # (c) Observational ratio test: tau_implied_KA vs U_impl
    ax = axes[2]
    us_oc, ts_oc, us_c, ts_c = [], [], [], []
    for r in cat:
        u = fl(r["U_impl_hs3_mmyr"]); tk = fl(r["tau_vs_ka_geom_myr"])
        qb = fl(r["QB_hoggard2020_mgs"]); bg = fl(r["QB_ka2014_geom_mgs"])
        if np.isfinite(u) and np.isfinite(tk) and u > 0 and tk > 0 and qb > 0.1 and bg > 0.05:
            if int(r["is_continental"]) == 1:
                us_c.append(u); ts_c.append(tk)
            else:
                us_oc.append(u); ts_oc.append(tk)
    ax.loglog(us_oc, ts_oc, "o", color="#1f4e79", ms=5.5, label="Oceanic swells")
    ax.loglog(us_c, ts_c, "s", color="#d95f02", ms=5.5, label="Continental swells")
    ort = syn["global_53_swells"]["obs_ratio_test"]
    u_line = np.logspace(0.3, 2.2, 50)
    ax.loglog(u_line, 2500.0 / u_line, "k:", lw=1.1, label=r"$\propto U^{-1}$ ($L_{\mathrm{eff}}=2500$ km)")
    ax.axhline(45.0, color="gray", ls="--", lw=0.9)
    for r in cat:
        if r["name"] in ("Hawaii", "Iceland", "Cape Verde", "Louisville", "Easter", "Reunion", "Afar"):
            u = fl(r["U_impl_hs3_mmyr"]); tk = fl(r["tau_vs_ka_geom_myr"])
            if np.isfinite(u) and np.isfinite(tk) and tk > 0:
                ax.annotate(r["name"], (u, tk), fontsize=6.5, xytext=(3, 2), textcoords="offset points")
    ax.set_xlabel(r"Implied HS3 plate speed $U$ (mm yr$^{-1}$)")
    ax.set_ylabel(r"$45\,(Q_{B,\mathrm{H20}}/Q_{B,\mathrm{KA,geom}})$ (Myr)")
    ax.set_title(rf"(c) Catalog test (slope={ort['loglog_slope_U_ocean']:.2f}, $\rho={ort['spearman_rho_ocean']:.2f}$)", fontsize=9.5)
    ax.grid(True, which="both", alpha=0.2); ax.legend(fontsize=7)

    plt.tight_layout()
    plt.savefig(os.path.join(outdir, "fig3_class_tau_and_global.png"))
    plt.close(fig)


def fig4_convergence_and_bias(dd, outdir):
    syn = json.load(open(os.path.join(dd, "synthesis_summary.json")))
    fig, axes = plt.subplots(2, 2, figsize=(11.2, 7.6))

    # (a) 2D Stokes patch convergence
    ax = axes[0, 0]
    pconv = load_csv(os.path.join(dd, "stokes_patch2d_conv.csv"))
    grid_runs = [r for r in pconv if r["name"] in ("pconv_56x24", "pconv_84x36_prod", "pconv_112x48_fine", "pconv_140x60_xfine")]
    xs = [fl(r["nx"]) for r in grid_runs]
    ax.plot(xs, [fl(r["tau_int"]) for r in grid_runs], "o-", color="#1f4e79", label=r"$\tau_{\mathrm{int}}(0\text{--}140)$")
    ax.plot(xs, [fl(r["tau_tail"]) for r in grid_runs], "s--", color="#d95f02", label=r"$\tau_{\mathrm{tail}}$")
    ax.plot(xs, [fl(r["tau_sw_int"]) for r in grid_runs], "^:", color="#2e8b57", label=r"$\tau_{\mathrm{sw}}$ (<220 km)")
    ax.set_xticks(xs); ax.set_xticklabels([f"{int(r['nx'])}x{int(r['nz'])}" for r in grid_runs], fontsize=7.5)
    ax.set_xlabel("2D Stokes grid (nx x nz)"); ax.set_ylabel("Decay time (Myr)")
    ax.set_title("(a) 2D Stokes resolution convergence")
    ax.grid(alpha=0.25); ax.legend(fontsize=7.5)

    # (b) 3D lubrication convergence (zero-exit long domain)
    ax = axes[0, 1]
    lconv = load_csv(os.path.join(dd, "lubrication3d_conv.csv"))
    xl = np.arange(len(lconv))
    ax.plot(xl, [fl(r["tau_3d"]) for r in lconv], "o-", color="#1f4e79", label=r"$\tau_{3D}$ (Myr)")
    ax.plot(xl, [fl(r["d_eff_km"]) for r in lconv], "s--", color="#d95f02", label=r"$d_{\mathrm{eff}}$ (km)")
    ax.set_xticks(xl); ax.set_xticklabels([f"{r['nx']}x{r['ny']}x{r['nz']}" for r in lconv], fontsize=7)
    ax.set_xlabel("3D lubrication grid"); ax.set_ylabel("Myr / km")
    ax.set_title("(b) 3D lubrication convergence")
    ax.grid(alpha=0.25); ax.legend(fontsize=7.5)

    # (c) Growing-flux calibration bias
    ax = axes[1, 0]
    tau_true = np.linspace(15, 120, 100)
    for mult, lbl, col in [(1.0, "Steady flux (1x)", "k"), (2.0, "2x / 70 Myr", "#1f4e79"),
                           (3.0, "3x / 70 Myr", "#d95f02"), (0.5, "Waning 0.5x / 70 Myr", "#2e8b57")]:
        gam = np.log(mult) / 70.0
        lam = gam + 1.0 / tau_true
        tau_app = (1.0 - np.exp(-lam * 70.0)) / lam
        ax.plot(tau_true, tau_app, lw=1.8, color=col, label=lbl)
    ax.axhline(43, color="red", ls=":", lw=1.0, label="Hawaii 43 Myr")
    ax.set_xlabel(r"True steady-state $\tau_{\mathrm{true}}$ (Myr)")
    ax.set_ylabel(r"Apparent $\tau_{\mathrm{app}} = (\rho_a-\rho_i)V/Q_B(t_0)$ (Myr)")
    ax.set_title("(c) Transient flux bias ($t_{\\mathrm{age}}=70$ Myr)")
    ax.grid(alpha=0.25); ax.legend(fontsize=7.5)

    # (d) Direct test of SSC mappings vs 2D Stokes (Bi_bg = 0 and basal-BC runs)
    ax = axes[1, 1]
    bi0 = syn["ssc_mapping_test_vs_stokes2d"]["analytical_Bi0_test_hL95_d70"]
    ras_bi0 = [r["Ra_d"] for r in bi0]
    ax.semilogx(ras_bi0, [r["tau_Bi0_mult_Bi_myr"] for r in bi0], "--", lw=1.9, color="#d73027",
                label=r"Ana. $Bi_{\mathrm{bg}}=0$, mult_Bi (flat 405 Myr)")
    ax.semilogx(ras_bi0, [r["tau_Bi0_div_tau_myr"] for r in bi0], "-", lw=1.9, color="#2e8b57",
                label=r"Ana. $Bi_{\mathrm{bg}}=0$, div_tau ($\tau_{\mathrm{Neu}}/E_{\mathrm{ssc}}$)")
    pts = syn["ssc_fit_from_stokes2d"]["pts"]
    ax.semilogx([p["Ra_d"] for p in pts], [p["tau_tail_myr"] for p in pts], "o-", ms=5.5, color="#1f4e79",
                label=r"2D Stokes $H=400$, insul. ($\tau_{\mathrm{tail}}$)")
    rob = syn["ssc_mapping_test_vs_stokes2d"].get("stokes2d_basal_bc_test", [])
    for pref, lbl, mk, col in [
        ("H165_Bi0_", r"2D Stokes $H=165$, $Bi=0$ ($\tau_{\mathrm{ext}}$)", "s:", "#7570b3"),
        ("H165_Bi2_", r"2D Stokes $H=165$, $Bi=2$ ($\tau_{\mathrm{ext}}$)", "^-", "#e6ab02"),
        ("H165_BiInf_", r"2D Stokes $H=165$, $Bi=\infty$ ($\tau_{\mathrm{ext}}$)", "d-", "#d95f02"),
    ]:
        sub = sorted([r for r in rob if r["name"].startswith(pref)], key=lambda x: x["Ra_d"])
        if sub:
            ax.semilogx([r["Ra_d"] for r in sub], [r["tau_extrap"] for r in sub], mk, ms=5.5, lw=1.4, color=col, label=lbl)
    # Also show analytical Bi_bg=2 mult_Bi prediction (falling from 125 to 84 Myr vs Stokes rising 127->167 Myr)
    if "tau_Bi2_mult_Bi_myr" in bi0[0]:
        ax.semilogx(ras_bi0, [r["tau_Bi2_mult_Bi_myr"] for r in bi0], ":", lw=1.6, color="#b2182b",
                    label=r"Ana. $Bi_{\mathrm{bg}}=2$, mult_Bi (125$\to$84 Myr)")
    ax.set_xlabel(r"Rayleigh number $Ra_d(\eta_a)$")
    ax.set_ylabel(r"Decay timescale $\tau$ (Myr)")
    ax.set_title("(d) Direct 2D Stokes test of SSC mappings ($h_L=95, d=70$ km)")
    ax.set_ylim(0, 720); ax.grid(alpha=0.25); ax.legend(fontsize=6.3, loc="upper right", ncol=1, framealpha=0.92)

    plt.tight_layout()
    plt.savefig(os.path.join(outdir, "fig4_convergence_and_bias.png"))
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    base = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
    ap.add_argument("--datadir", default=os.path.join(base, "data"))
    ap.add_argument("--outdir", default=os.path.join(base, "figures"))
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    fig1_stokes_physics(args.datadir, args.outdir)
    fig2_3d_and_analytical(args.datadir, args.outdir)
    fig3_classes_and_global(args.datadir, args.outdir)
    fig4_convergence_and_bias(args.datadir, args.outdir)
    print("Generated 4 figures in", args.outdir)


if __name__ == "__main__":
    main()
