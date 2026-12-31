"""Generate summary figures for PC-007924 from saved CSV/NPZ/JSON outputs."""
import csv
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))


def fig_soliton_structure():
    d = np.load(os.path.join(HERE, "soliton_snapshot_perc.npz"))
    x, r, tw, psi, phi, f_st, gdot, ux = d["x"], d["r"], d["tw"], d["psi"], d["phi"], d["f_st"], d["gdot"], d["ux"]
    xc = x[np.argmax(tw)]
    xi = x - xc
    mk = (xi >= -6.0) & (xi <= 6.0)
    fig, axes = plt.subplots(2, 2, figsize=(10.5, 6.8), constrained_layout=True)

    im0 = axes[0, 0].pcolormesh(xi[mk], r, phi[mk, :].T, shading="auto", cmap="RdBu_r", vmin=0.380, vmax=0.425)
    axes[0, 0].set_title(r"(A) Solid volume fraction $\phi(x-x_c, r)$")
    axes[0, 0].set_ylabel("r / R")
    fig.colorbar(im0, ax=axes[0, 0], label=r"$\phi$")

    im1 = axes[0, 1].pcolormesh(xi[mk], r, f_st[mk, :].T, shading="auto", cmap="inferno", vmin=0.0, vmax=1.0)
    axes[0, 1].set_title(r"(B) Frictional contact fraction $f(x-x_c, r)$")
    fig.colorbar(im1, ax=axes[0, 1], label=r"$f$")

    im2 = axes[1, 0].pcolormesh(xi[mk], r, psi[mk, :].T, shading="auto", cmap="viridis")
    axes[1, 0].set_title(r"(C) Suction $\psi = (P_{\mathrm{lin}} - P_f)/\tau_c$ (nearly uniform in $r$)", fontsize=10)
    axes[1, 0].set_xlabel(r"$(x - x_c)/R$  (flow $\rightarrow$, soliton $\leftarrow$)")
    axes[1, 0].set_ylabel("r / R")
    fig.colorbar(im2, ax=axes[1, 0], label=r"$\psi$")

    ax = axes[1, 1]
    ax.plot(xi[mk], tw[mk], "r-", lw=2.0, label=r"$\tau_w / \tau_c$ (peak 31.1)")
    ax.set_xlabel(r"$(x - x_c)/R$")
    ax.set_ylabel(r"$\tau_w / \tau_c$", color="r")
    ax.tick_params(axis="y", labelcolor="r")
    ax.set_title("(D) Wall stress and radial velocity profiles")
    ax2 = ax.twinx()
    u_mean = float(d["u_val"])
    ax2.plot(xi[mk], ux[mk, 0] / max(u_mean, 1e-6), "b--", lw=1.6, label=r"$u_{\mathrm{axis}}/U$")
    ax2.plot(xi[mk], ux[mk, -1] / max(u_mean, 1e-6), "g-.", lw=1.6, label=r"$u(r{=}0.97)/U$")
    ax2.set_ylabel(r"$u_x / U$", color="b")
    ax2.tick_params(axis="y", labelcolor="b")
    ax2.legend(loc="upper right", fontsize=8)

    fig.suptitle(
        r"Converged 1.5D Soliton Structure (PERC, $k_m{=}100$, $L{=}0.2$ m, $\langle\tau_w\rangle/\tau_c{=}2.0$, $N_x{=}96, N_r{=}16$)",
        fontsize=11,
    )
    fig.savefig(os.path.join(HERE, "fig_soliton_structure.png"), dpi=140)
    plt.close(fig)


def fig_scaling_and_convergence():
    exp_ell_x, exp_ell_y, exp_cu_x, exp_cu_y = [], [], [], []
    with open(os.path.join(HERE, "bougouin_fig3c_digitized.csv")) as f:
        for row in csv.DictReader(f):
            if row["quantity"] == "ell_over_2R":
                exp_ell_x.append(float(row["tw_over_tc"])); exp_ell_y.append(float(row["value"]))
            else:
                exp_cu_x.append(float(row["tw_over_tc"])); exp_cu_y.append(float(row["value"]))
    sens = list(csv.DictReader(open(os.path.join(HERE, "sensitivity_table.csv"))))
    conv = list(csv.DictReader(open(os.path.join(HERE, "convergence_table.csv"))))

    fig, axes = plt.subplots(1, 3, figsize=(12.6, 4.1), constrained_layout=True)

    ax = axes[0]
    ax.scatter(exp_ell_x, exp_ell_y, s=38, c="#1f5aa6", alpha=0.85, label="Bougouin Fig. 3C (digitized)")
    for grp, ls, col, lbl in [("tw_perc", "-o", "#d62728", "Model PERC ($k_m{=}100, L{=}0.2$ m, $w_{10}/2R$)"),
                              ("tw_noperc", "--s", "#ff7f0e", "Model noPerc ($k_m{=}100, L{=}0.2$ m, $w_{10}/2R$)")]:
        sub = [r for r in sens if r["group"] == grp]
        ax.plot([float(r["tw_bar"]) for r in sub], [float(r["w10"]) / 2.0 for r in sub], ls, color=col, ms=5, label=lbl)
        ax.plot([float(r["tw_bar"]) for r in sub], [float(r["w50"]) / 2.0 for r in sub], ls, color=col, ms=4, alpha=0.5)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(0.95, 38); ax.set_ylim(0.25, 4.0)
    ax.axhline(1.5, color="k", ls=":", lw=1, alpha=0.5)
    ax.set_xlabel(r"$\langle\tau_w\rangle / \tau_c$"); ax.set_ylabel(r"$\ell / 2R$")
    ax.set_title(r"(A) Near-onset trend (solid: $w_{10}$, faint: $w_{50}$)")
    ax.legend(fontsize=6.5, loc="lower right")

    ax = axes[1]
    ax.scatter(exp_cu_x, exp_cu_y, s=38, c="#1f5aa6", alpha=0.85, label="Bougouin Fig. 3C (digitized)")
    for grp, ls, col, lbl in [("tw_perc", "-o", "#d62728", "Model PERC ($k_m{=}100$)"),
                              ("tw_noperc", "--s", "#ff7f0e", "Model noPerc ($k_m{=}100$)")]:
        sub = [r for r in sens if r["group"] == grp]
        ax.plot([float(r["tw_bar"]) for r in sub], [float(r["c_over_u"]) for r in sub], ls, color=col, ms=5, label=lbl)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(0.95, 38); ax.set_ylim(0.3, 10.0)
    ax.axhline(1.5, color="k", ls=":", lw=1, alpha=0.5)
    ax.set_xlabel(r"$\langle\tau_w\rangle / \tau_c$"); ax.set_ylabel(r"$c / U$")
    ax.set_title("(B) Backpropagation speed vs forcing")
    ax.legend(fontsize=7.5, loc="upper right")

    ax = axes[2]
    mp = [r for r in conv if r["study"] == "mesh_perc"]
    dx = [16.0 / float(r["Nx"]) for r in mp]
    w50_ref = float(mp[-1]["w50"]); tw_ref = float(mp[-1]["tw_max"]); u_ref = float(mp[-1]["u"]); c_ref = float(mp[-1]["c"])
    ax.plot(dx, [abs(float(r["w50"]) - w50_ref) / w50_ref * 100 for r in mp], "-o", label=r"$w_{50}$")
    ax.plot(dx, [abs(float(r["tw_max"]) - tw_ref) / tw_ref * 100 for r in mp], "-s", label=r"$\tau_w^{\max}$")
    ax.plot(dx, [abs(float(r["c"]) - c_ref) / c_ref * 100 for r in mp], "-^", label=r"$c$")
    ax.plot(dx, [abs(float(r["u"]) - u_ref) / u_ref * 100 for r in mp], "-d", label=r"$u$")
    ax.set_xlabel(r"Grid spacing $\Delta x / R$ (ref: $128\times 22$)")
    ax.set_ylabel("Relative diff vs finest mesh (%)")
    ax.set_title(r"(C) Mesh convergence (PERC, $\langle\tau_w\rangle/\tau_c{=}2$)")
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.3)

    fig.savefig(os.path.join(HERE, "fig_scaling_convergence.png"), dpi=140)
    plt.close(fig)


def fig_length_scaling_and_ablations():
    sens = list(csv.DictReader(open(os.path.join(HERE, "sensitivity_table.csv"))))
    abl = json.load(open(os.path.join(HERE, "ablation_summary.json")))

    fig, axes = plt.subplots(1, 3, figsize=(13.0, 4.2), constrained_layout=True)

    # Panel A: Failure of R-proportionality & L/km-invariance in PERC
    ax = axes[0]
    sub_R = [r for r in sens if r["group"] == "R_fixedL" and int(r["stopped_early"]) == 0]
    Rs = [float(r["R_mm"]) for r in sub_R]
    w50_R = [float(r["w50"]) for r in sub_R]
    w50_mm = [float(r["w50_mm"]) for r in sub_R]
    ax.plot(Rs, w50_R, "-o", color="#d62728", lw=2, label=r"$w_{50}/R$ (PERC, $L{=}0.2$ m)")
    ax.set_xlabel("Pipe radius $R$ [mm]")
    ax.set_ylabel(r"$w_{50}/R$", color="#d62728")
    ax.tick_params(axis="y", labelcolor="#d62728")
    ax.set_xlim(2.2, 8.0); ax.set_ylim(0.5, 4.0)
    ax.grid(True, alpha=0.3)
    ax2 = ax.twinx()
    ax2.plot(Rs, w50_mm, "--s", color="#1f5aa6", lw=2, label=r"$w_{50}$ [mm] (nearly const)")
    ax2.set_ylabel(r"Dimensional $w_{50}$ [mm]", color="#1f5aa6")
    ax2.tick_params(axis="y", labelcolor="#1f5aa6")
    ax2.set_ylim(0.0, 16.0)
    ax.set_title(r"(A) Radius sweep ($L{=}0.2$ m): $w_{50} \neq \mathrm{const}\cdot R$")
    lines1, labels1 = ax.get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    ax.legend(lines1 + lines2, labels1 + labels2, fontsize=7.5, loc="lower left")

    # Panel B: 1D axial dipole scaling collapse across L, km, R, tw_bar
    ax = axes[1]
    groups = [
        ("L_perc", "o", "#d62728", r"PERC $L$ ($0.06$–$0.6$ m)"),
        ("km_perc", "s", "#ff7f0e", r"PERC $k_m$ ($40$–$300$)"),
        ("R_fixedL", "^", "#2ca02c", r"PERC $R$ (fixed $L$)"),
        ("R_fixedLnd", "v", "#9467bd", r"PERC $R$ (fixed $L/R$)"),
        ("tw_perc", "D", "#1f77b4", r"PERC $\langle\tau_w\rangle/\tau_c$"),
        ("L_noperc", "x", "#8c564b", r"noPerc $L$ ($0.06$–$0.4$ m)"),
    ]
    xs_all, ys_all = [], []
    for grp, mk_s, col, lbl in groups:
        sub = [
            r for r in sens
            if r["group"] == grp and int(r["stopped_early"]) == 0
            and r["ell_1d_pred"] not in ("", "None", None)
            and abs(float(r["w50_drift"])) < 2.0
        ]
        if not sub:
            continue
        xp = [float(r["ell_1d_pred"]) for r in sub]
        yp = [float(r["w50"]) for r in sub]
        xs_all += xp; ys_all += yp
        ax.scatter(xp, yp, marker=mk_s, s=42, color=col, label=lbl, zorder=3)
    if xs_all:
        xline = np.linspace(0.7, max(xs_all) * 1.08, 50)
        ax.plot(xline, 1.65 * xline, "k--", lw=1.2, alpha=0.7, label=r"$w_{50} = 1.65\,\ell_{\mathrm{1D}}$")
    ax.set_xlabel(r"1D axial dipole scale $\ell_{\mathrm{1D}}/R = \sqrt{\phi_b \mathcal{L}/[\mu_{\mathrm{eff}}(c{+}u)\Delta\bar\phi]}$")
    ax.set_ylabel(r"Measured $w_{50}/R$")
    ax.set_title("(B) 1D axial dipole scaling collapse")
    ax.legend(fontsize=6.5, loc="upper left")
    ax.grid(True, alpha=0.3)

    # Panel C: Dynamical Mode 1-3 + 1D-axial ablation stress profiles (PERC)
    ax = axes[2]
    profs = abl["dynamic_profiles"]
    for key, ls, col, lbl in [
        ("PERC_2d", "-", "#d62728", "Mode 3: full 2D Darcy ($w_{50}{=}2.00R$)"),
        ("PERC_1d_axial", "--", "#1f5aa6", "Pure 1D axial ($k_r{\\equiv}0$, $w_{50}{=}1.99R$)"),
        ("PERC_mode1_dil", "-.", "#2ca02c", "Mode 1: dilation only ($w_{50}{=}7.16R$)"),
        ("PERC_mode2_rad", ":", "#7f7f7f", "Mode 2: radial only (dies, $\\tau_w{\\approx}2.5$)"),
    ]:
        p = profs[key]
        xi = np.array(p["x"]) - p["xc"]
        ax.plot(xi, p["tw"], ls, color=col, lw=2.0, label=lbl)
    ax.set_xlim(-6.5, 6.5)
    ax.set_ylim(-0.5, 43.5)
    ax.set_xlabel(r"$(x - x_c)/R$")
    ax.set_ylabel(r"$\tau_w / \tau_c$")
    ax.set_title("(C) Dynamical Darcy ablations (PERC)")
    ax.legend(fontsize=6.8, loc="upper left", framealpha=0.92)
    ax.grid(True, alpha=0.3)

    fig.savefig(os.path.join(HERE, "fig_length_scaling_ablations.png"), dpi=140)
    plt.close(fig)


def fig_nucleation():
    nuc_rows = list(csv.DictReader(open(os.path.join(HERE, "nucleation_table.csv"))))
    nuc_json = json.load(open(os.path.join(HERE, "nucleation_summary.json")))
    trajs = nuc_json["trajectories"]

    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.2), constrained_layout=True)

    # Panel A: Window-length artifact at km=30, <tau_w>/tau_c = 1.30 (noPerc)
    ax = axes[0]
    art_lip = [r for r in nuc_rows if r["group"] == "lw_artifact_tw130" and r["label"].startswith("np_tw130_Lw") and r["label"].endswith("lip0.8")]
    lws = [float(r["Lw_R"]) for r in art_lip]
    tw_wins = [float(r["tw_win_pre"]) for r in art_lip]
    nuc_xs = [float(r["nuc_x"]) for r in art_lip]
    sites = [r["nuc_site"] for r in art_lip]
    colors = ["#2ca02c" if s == "outlet" else "#d62728" for s in sites]
    ax.plot(lws, tw_wins, "-", color="#1f5aa6", lw=1.8, zorder=2, label=r"Pre-nuc. $\langle\tilde\tau_w\rangle_{\mathrm{win}}$")
    ax.scatter(lws, tw_wins, c=colors, s=55, zorder=4)
    ax.axhline(1.45, color="k", ls="--", lw=1.0, alpha=0.65, label=r"Full-pipe exit threshold ($\approx 1.45$)")
    ax.axhline(1.30, color="#7f7f7f", ls=":", lw=1.0, alpha=0.8, label=r"Nominal $\langle\tau_w\rangle/\tau_c = 1.30$")
    for lw, tw_w, s, nx in zip(lws, tw_wins, sites, nuc_xs):
        off_y = 0.03 if s == "outlet" else 0.035
        lbl = "outlet" if s == "outlet" else "inlet"
        ax.annotate(lbl, (lw, tw_w), xytext=(0, 7), textcoords="offset points",
                    ha="center", fontsize=7.5, color="#1a7a1a" if s == "outlet" else "#b01e1e", fontweight="bold")
    ax.set_xlabel(r"Computational window $L_w / R$ (full pipe $= 38.83$)")
    ax.set_ylabel(r"Pre-nucleation window stress $\langle\tilde\tau_w\rangle_{\mathrm{win}}$")
    ax.set_ylim(1.22, 1.84)
    ax.set_xlim(14.0, 41.5)
    ax.set_title(r"(A) Window artifact at $k_m{=}30, \langle\tau_w\rangle/\tau_c{=}1.30$")
    ax.legend(fontsize=7.0, loc="upper right")
    ax.grid(True, alpha=0.3)

    # Panel B: Full-pipe (Lw = 38.835 R) nucleation time vs driving stress (km = 30)
    ax = axes[1]
    def collect_tw(variant, amp):
        pts = []
        for r in nuc_rows:
            if abs(float(r["Lw_R"]) - 38.835) < 0.05 and float(r["km"]) == 30.0 and int(r["Nx"]) == 155 and float(r["dt_max"]) == 0.04:
                if r["variant"] == variant and abs(float(r["lip_amp"]) - amp) < 1e-6 and float(r["lip_len"]) == 0.5:
                    if r["nuc_t"] not in ("", "None", None):
                        pts.append((float(r["tw_bar"]), float(r["nuc_t"]), r["nuc_site"]))
        pts.sort(key=lambda z: z[0])
        # Deduplicate by tw_bar
        out, seen = [], set()
        for p in pts:
            if p[0] not in seen:
                seen.add(p[0]); out.append(p)
        return out

    for variant, col, mk, lbl_base in [("noPerc", "#1f5aa6", "o", "noPerc"), ("PERC", "#d62728", "s", "PERC")]:
        p_lip = collect_tw(variant, 0.8)
        p_ctl = collect_tw(variant, 0.0)
        xs = [p[0] for p in p_lip]; ys = [p[1] for p in p_lip]
        ax.plot(xs, ys, "-", color=col, lw=1.6, alpha=0.8)
        for x0, y0, s0 in p_lip:
            fc = col if s0 == "outlet" else "white"
            ax.scatter([x0], [y0], marker=mk, s=52, facecolor=fc, edgecolor=col, lw=1.6, zorder=4)
        ax.plot([p[0] for p in p_ctl], [p[1] for p in p_ctl], "--", color=col, lw=1.2, alpha=0.65)
        ax.scatter([p[0] for p in p_ctl], [p[1] for p in p_ctl], marker="x", s=45, color=col, zorder=3)
    # Custom legend proxies
    ax.scatter([], [], marker="o", s=48, facecolor="#1f5aa6", edgecolor="#1f5aa6", label="noPerc lip (filled: outlet, open: inlet)")
    ax.scatter([], [], marker="s", s=48, facecolor="#d62728", edgecolor="#d62728", label="PERC lip (filled: outlet, open: inlet)")
    ax.plot([], [], "k--x", ms=5, lw=1.1, label="No-lip control (inlet/bulk)")
    ax.axvline(1.45, color="k", ls=":", lw=1.0, alpha=0.6)
    ax.set_xlabel(r"Driving stress $\langle\tau_w\rangle / \tau_c$ (full pipe $L_w{=}38.83 R$)")
    ax.set_ylabel(r"Nucleation time $t_{\mathrm{nuc}}$ ($\tau_w^{\max} \geq 5\tau_c$)")
    ax.set_title(r"(B) Full-pipe nucleation threshold ($k_m{=}30$)")
    ax.set_xlim(1.24, 2.08); ax.set_ylim(0.0, 9.6)
    ax.legend(fontsize=6.8, loc="upper right")
    ax.grid(True, alpha=0.3)

    # Panel C: Full-pipe soliton peak trajectory x_pk(t) at km=30, <tau_w>/tau_c = 2.00
    ax = axes[2]
    for key, col, ls, lbl in [
        ("p_tw200_km30_base_t20", "#d62728", "-", "PERC lip ($t_{\\mathrm{nuc}}{=}1.26$, $x{=}-0.88R$)"),
        ("np_tw200_km30_base_t20", "#1f5aa6", "-", "noPerc lip ($t_{\\mathrm{nuc}}{=}1.12$, $x{=}-0.88R$)"),
        ("p_tw200_km30_ctrl0.0", "#d62728", "--", "PERC ctrl ($t_{\\mathrm{nuc}}{=}4.41$, $x{=}-30.9R$)"),
        ("np_tw200_km30_ctrl0.0", "#1f5aa6", "--", "noPerc ctrl ($t_{\\mathrm{nuc}}{=}4.65$, $x{=}-30.2R$)"),
    ]:
        if key not in trajs:
            continue
        tr = trajs[key]
        t_arr = np.array(tr["t"]); tw_arr = np.array(tr["tw_max"]); xpk_arr = np.array(tr["x_pk"])
        mk = tw_arr >= 5.0
        if np.any(mk):
            ax.plot(t_arr[mk], xpk_arr[mk], ls, color=col, lw=1.9, label=lbl)
            ax.scatter([t_arr[mk][0]], [xpk_arr[mk][0]], color=col, s=38, zorder=5)
    ax.axhline(0.0, color="k", lw=0.8, alpha=0.5)
    ax.axhline(-38.835, color="k", ls=":", lw=0.8, alpha=0.5)
    ax.text(14.0, -2.5, "Outlet ($x=0$)", fontsize=7.5, color="#333333")
    ax.text(13.2, -37.2, "Inlet ($x=-38.8R$)", fontsize=7.5, color="#333333")
    ax.set_xlabel(r"Dimensionless time $t$ [$R / U_c$]")
    ax.set_ylabel(r"Soliton peak position $x_{\mathrm{pk}} / R$")
    ax.set_title(r"(C) Full-pipe propagation ($k_m{=}30, \langle\tau_w\rangle/\tau_c{=}2.0$)")
    ax.set_xlim(0.0, 20.5); ax.set_ylim(-40.0, 1.5)
    ax.legend(fontsize=6.5, loc="lower right", bbox_to_anchor=(0.99, 0.12), framealpha=0.95)
    ax.grid(True, alpha=0.3)

    fig.savefig(os.path.join(HERE, "fig_nucleation.png"), dpi=140)
    plt.close(fig)


if __name__ == "__main__":
    fig_soliton_structure()
    fig_scaling_and_convergence()
    if os.path.isfile(os.path.join(HERE, "ablation_summary.json")):
        fig_length_scaling_and_ablations()
    if os.path.isfile(os.path.join(HERE, "nucleation_table.csv")) and os.path.isfile(os.path.join(HERE, "nucleation_summary.json")):
        fig_nucleation()
    print("Generated figures successfully.")
