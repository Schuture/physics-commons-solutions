"""Generate compact summary figures for PC-007924 from saved CSV/NPZ outputs."""
import csv, os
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

    # Panel A: phi(xi, r)
    im0 = axes[0, 0].pcolormesh(xi[mk], r, phi[mk, :].T, shading="auto", cmap="RdBu_r", vmin=0.380, vmax=0.425)
    axes[0, 0].set_title(r"(A) Solid volume fraction $\phi(x-x_c, r)$")
    axes[0, 0].set_ylabel("r / R")
    fig.colorbar(im0, ax=axes[0, 0], label=r"$\phi$")

    # Panel B: f(xi, r)
    im1 = axes[0, 1].pcolormesh(xi[mk], r, f_st[mk, :].T, shading="auto", cmap="inferno", vmin=0.0, vmax=1.0)
    axes[0, 1].set_title(r"(B) Frictional contact fraction $f(x-x_c, r)$")
    fig.colorbar(im1, ax=axes[0, 1], label=r"$f$")

    # Panel C: pore-pressure suction psi(xi, r)
    im2 = axes[1, 0].pcolormesh(xi[mk], r, psi[mk, :].T, shading="auto", cmap="viridis")
    axes[1, 0].set_title(r"(C) Pore-pressure suction $\psi = (P_{\mathrm{lin}} - P_f)/\tau_c$")
    axes[1, 0].set_xlabel(r"$(x - x_c)/R$  (flow $\rightarrow$, soliton $\leftarrow$)")
    axes[1, 0].set_ylabel("r / R")
    fig.colorbar(im2, ax=axes[1, 0], label=r"$\psi$")

    # Panel D: wall stress & velocity profiles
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

    fig.suptitle(r"Converged 1.5D Soliton Structure (PERC, $k_m{=}100$, $L{=}0.2$ m, $\langle\tau_w\rangle/\tau_c{=}2.0$, $N_x{=}96, N_r{=}16$)", fontsize=11)
    fig.savefig(os.path.join(HERE, "fig_soliton_structure.png"), dpi=140)
    plt.close(fig)

def fig_scaling_and_convergence():
    # Load digitized Bougouin Fig. 3C
    exp_ell_x, exp_ell_y, exp_cu_x, exp_cu_y = [], [], [], []
    with open(os.path.join(HERE, "bougouin_fig3c_digitized.csv")) as f:
        for row in csv.DictReader(f):
            if row["quantity"] == "ell_over_2R":
                exp_ell_x.append(float(row["tw_over_tc"])); exp_ell_y.append(float(row["value"]))
            else:
                exp_cu_x.append(float(row["tw_over_tc"])); exp_cu_y.append(float(row["value"]))
    # Load sensitivity table
    sens = list(csv.DictReader(open(os.path.join(HERE, "sensitivity_table.csv"))))
    conv = list(csv.DictReader(open(os.path.join(HERE, "convergence_table.csv"))))

    fig, axes = plt.subplots(1, 3, figsize=(12.6, 4.1), constrained_layout=True)

    # Panel A: ell/2R vs <tau_w>/tau_c
    ax = axes[0]
    ax.scatter(exp_ell_x, exp_ell_y, s=38, c="#1f5aa6", alpha=0.85, label="Bougouin Fig. 3C (digitized)")
    for grp, ls, col, lbl in [("tw_perc", "-o", "#d62728", "Model PERC (w10/2R)"),
                              ("tw_noperc", "--s", "#ff7f0e", "Model noPerc (w10/2R)")]:
        sub = [r for r in sens if r["group"] == grp]
        ax.plot([float(r["tw_bar"]) for r in sub], [float(r["w10"]) / 2.0 for r in sub], ls, color=col, ms=5, label=lbl)
        ax.plot([float(r["tw_bar"]) for r in sub], [float(r["w50"]) / 2.0 for r in sub], ls, color=col, ms=4, alpha=0.5)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(0.95, 38); ax.set_ylim(0.25, 4.0)
    ax.axhline(1.5, color="k", ls=":", lw=1, alpha=0.5)
    ax.set_xlabel(r"$\langle\tau_w\rangle / \tau_c$"); ax.set_ylabel(r"$\ell / 2R$")
    ax.set_title(r"(A) Soliton length (solid: $w_{10}$, faint: $w_{50}$)")
    ax.legend(fontsize=7, loc="lower right")

    # Panel B: c/U vs <tau_w>/tau_c
    ax = axes[1]
    ax.scatter(exp_cu_x, exp_cu_y, s=38, c="#1f5aa6", alpha=0.85, label="Bougouin Fig. 3C (digitized)")
    for grp, ls, col, lbl in [("tw_perc", "-o", "#d62728", "Model PERC (km=100)"),
                              ("tw_noperc", "--s", "#ff7f0e", "Model noPerc (km=100)")]:
        sub = [r for r in sens if r["group"] == grp]
        ax.plot([float(r["tw_bar"]) for r in sub], [float(r["c_over_u"]) for r in sub], ls, color=col, ms=5, label=lbl)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(0.95, 38); ax.set_ylim(0.3, 10.0)
    ax.axhline(1.5, color="k", ls=":", lw=1, alpha=0.5)
    ax.set_xlabel(r"$\langle\tau_w\rangle / \tau_c$"); ax.set_ylabel(r"$c / U$")
    ax.set_title("(B) Backpropagation speed vs forcing")
    ax.legend(fontsize=7.5, loc="upper right")

    # Panel C: Mesh & eps_mu convergence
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

if __name__ == "__main__":
    fig_soliton_structure()
    fig_scaling_and_convergence()
    print("Generated fig_soliton_structure.png and fig_scaling_convergence.png")
