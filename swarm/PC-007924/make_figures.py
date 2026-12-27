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


if __name__ == "__main__":
    fig_soliton_structure()
    fig_scaling_and_convergence()
    if os.path.isfile(os.path.join(HERE, "ablation_summary.json")):
        fig_length_scaling_and_ablations()
    print("Generated figures successfully.")
