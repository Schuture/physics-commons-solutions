"""Generate publication-quality summary figures for PC-016178."""
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
FIGS = os.path.join(HERE, "figures")
os.makedirs(FIGS, exist_ok=True)


def fig1_trajectories_and_comb():
    fig, axes = plt.subplots(3, 3, figsize=(13.5, 9.8), constrained_layout=True)
    cases = [
        ("AAH2_adiab", "AAH $q=3$ (adiabatic-persisting)\n$J_0=0.5,\\,\\Delta_\\zeta=2.0,\\,\\zeta_0=4.9,\\,f=1.7,\\,\\omega_p=0.04$", 3),
        ("AAH1_relay", "AAH $q=3$ (finite-rate relay)\n$J_0=0.5,\\,\\Delta_\\zeta=3.0,\\,\\zeta_0=6.10,\\,f=1.9,\\,\\omega_p=0.04$", 3),
        ("RM_q2", "Rice-Mele $q=2$\n$J_0=0.7,\\,\\Delta_J=0.56,\\,\\Delta_\\zeta=1.0,\\,\\zeta_0=4.6,\\,f=1.9,\\,\\omega_p=0.10$", 2),
    ]
    for row, (name, title, q) in enumerate(cases):
        d = np.load(os.path.join(DATA, f"traj_{name}.npz"))
        h = d["hist"]
        s2 = d["cyc2_snaps"]
        w = np.load(os.path.join(DATA, f"wannier_{name}.npz"))
        th_cyc = (h[:, 0] - h[0, 0]) / (2.0 * np.pi)
        dx_uc = (h[:, 2] - h[0, 2]) / q

        # Col 0: Trajectory vs Wannier center
        ax = axes[row, 0]
        ax.plot(th_cyc, dx_uc, "C0-", lw=2.0, label="DKS centroid $\\Delta x(\\theta)/q$")
        # Tile Wannier center over 5 cycles aligned at cycle 1 start
        th_w_all = []
        xw_all = []
        for c in range(5):
            th_w_all.append(w["thetas"] / (2 * np.pi) + c)
            xw_all.append(w["xw"] - w["xw"][0] - c)
        th_w_all = np.concatenate(th_w_all)
        xw_all = np.concatenate(xw_all)
        # Align offset at th_cyc = 1.0
        idx1 = int(np.argmin(np.abs(th_cyc - 1.0)))
        ax.plot(th_w_all, xw_all + (dx_uc[idx1] + 1.0), "C3--", lw=1.3, alpha=0.85, label="Linear Wannier $x_W(\\theta)$")
        for c in range(6):
            ax.axhline(-c, color="gray", lw=0.5, ls=":")
        ax.set_ylabel("Displacement (unit cells)")
        ax.set_xlabel("Pump cycles $\\theta / 2\\pi$")
        ax.set_title(title, fontsize=10)
        if row == 0:
            ax.legend(fontsize=8, loc="lower left")

        # Col 1: Fast-time pulse profile & ring-resolved spatiotemporal heatmap (cycle 2)
        ax = axes[row, 1]
        N, M = s2.shape[1], s2.shape[2]
        phi = np.linspace(-np.pi, np.pi, M, endpoint=False)
        Er = np.zeros((len(s2), N))
        for k in range(len(s2)):
            I = np.abs(s2[k]) ** 2
            bgr = np.min(I, axis=1)
            Er[k] = np.sum(np.maximum(I - bgr[:, None], 0.0), axis=1) * (2 * np.pi / M)
        im = ax.imshow(
            Er.T, origin="lower", aspect="auto",
            extent=[1.0, 2.0, -0.5, N - 0.5], cmap="magma",
        )
        fig.colorbar(im, ax=ax, label="Excess energy $E_n$")
        ax.set_xlabel("Cycle 2: $\\theta / 2\\pi$")
        ax.set_ylabel("Ring index $n$")
        ax.set_title(f"{name}: Ring energy in cycle 2", fontsize=10)

        # Col 2: Optical frequency comb spectrum & fast-time profile at cycle 2 start
        ax = axes[row, 2]
        A = s2[0]
        I = np.abs(A) ** 2
        bgr = np.min(I, axis=1)
        Er0 = np.sum(np.maximum(I - bgr[:, None], 0.0), axis=1) * (2 * np.pi / M)
        rm = int(np.argmax(Er0))
        sp = np.abs(np.fft.fftshift(np.fft.fft(A[rm] - np.mean(A[rm][:max(4, M // 8)])))) ** 2
        sp_db = 10.0 * np.log10(sp / (np.max(sp) + 1e-30) + 1e-12)
        mu = np.fft.fftshift(np.fft.fftfreq(M, d=1.0 / M))
        ax.plot(mu, sp_db, "C0-", lw=1.2)
        ax.set_xlim(-60, 60)
        ax.set_ylim(-65, 3)
        ax.set_xlabel("Relative mode index $\\mu$")
        ax.set_ylabel("Comb power (dB)")
        ax.set_title(f"Peak-ring ({rm}) comb at $\\theta=2\\pi$", fontsize=10)
        ax.grid(alpha=0.25)
        # Inset: fast-time intensity
        ins = ax.inset_axes([0.60, 0.49, 0.37, 0.38])
        ins.plot(phi, I[rm], "C1-", lw=1.2)
        ins.set_xlim(-1.0, 1.0)
        ins.set_title("$|A|^2(\\phi)$", fontsize=8)
        ins.tick_params(labelsize=7)

    fig.savefig(os.path.join(FIGS, "fig1_trajectories_and_comb.png"), dpi=160)
    plt.close(fig)


def fig2_phase_diagrams():
    cmap = ListedColormap(["#d9d9d9", "#2ca02c", "#1f77b4", "#ff7f0e", "#d62728"])
    labels = ["CW decay", "Quant. ($-1$)", "Trapped ($0$)", "Other drift", "MI/chaos"]

    fig, axes = plt.subplots(2, 2, figsize=(11.5, 9.0), constrained_layout=True)

    # (a) AAH2 (f, zeta0)
    p = np.load(os.path.join(DATA, "pd_aah2_fz.npz"))
    ax = axes[0, 0]
    im = ax.pcolormesh(p["z0s"], p["fs"], p["code"], cmap=cmap, vmin=-0.5, vmax=4.5, shading="nearest")
    ax.plot(4.9, 1.7, "k*", ms=11)
    ax.set_xlabel("Detuning $\\zeta_0$")
    ax.set_ylabel("Pump amplitude $f$")
    ax.set_title("(a) AAH $q=3$ ($J_0=0.5,\\,\\Delta_\\zeta=2.0,\\,\\omega_p=0.04$)")

    # (b) RM (f, zeta0)
    p = np.load(os.path.join(DATA, "pd_rm_fz.npz"))
    ax = axes[0, 1]
    ax.pcolormesh(p["z0s"], p["fs"], p["code"], cmap=cmap, vmin=-0.5, vmax=4.5, shading="nearest")
    ax.plot(4.6, 1.9, "k*", ms=11)
    ax.set_xlabel("Detuning $\\zeta_0$")
    ax.set_ylabel("Pump amplitude $f$")
    ax.set_title("(b) Rice-Mele $q=2$ ($J_0=0.7,\\,\\Delta_J=0.56,\\,\\Delta_\\zeta=1.0,\\,\\omega_p=0.10$)")

    # (c) AAH2 (J0, om)
    p = np.load(os.path.join(DATA, "pd_aah2_Jom.npz"))
    ax = axes[1, 0]
    ax.pcolormesh(np.arange(len(p["oms"])), p["J0s"], p["code"], cmap=cmap, vmin=-0.5, vmax=4.5, shading="nearest")
    ax.set_xticks(np.arange(len(p["oms"])))
    ax.set_xticklabels([f"{v:.3g}" for v in p["oms"]], rotation=45, fontsize=8)
    ax.set_xlabel("Modulation rate $\\omega_p$")
    ax.set_ylabel("Coupling / loss $J_0 = 2J/\\kappa$")
    ax.set_title("(c) AAH $q=3$ ($\\zeta_0=4.9,\\,\\Delta_\\zeta=2.0,\\,f=1.7$)")

    # (d) AAH (dz, om)
    p = np.load(os.path.join(DATA, "pd_aah_dzom.npz"))
    ax = axes[1, 1]
    ax.pcolormesh(np.arange(len(p["oms"])), p["dzs"], p["code"], cmap=cmap, vmin=-0.5, vmax=4.5, shading="nearest")
    ax.set_xticks(np.arange(len(p["oms"])))
    ax.set_xticklabels([f"{v:.3g}" for v in p["oms"]], rotation=45, fontsize=8)
    ax.set_xlabel("Modulation rate $\\omega_p$")
    ax.set_ylabel("Modulation depth $\\Delta_\\zeta$ ($\\zeta_{\\min}=3.1$)")
    ax.set_title("(d) AAH $q=3$ ($J_0=0.5,\\,f=1.9$): finite-$\\omega_p$ relay onset")

    cbar = fig.colorbar(im, ax=axes.ravel().tolist(), ticks=[0, 1, 2, 3, 4], shrink=0.72, pad=0.02)
    cbar.ax.set_yticklabels(labels)
    fig.savefig(os.path.join(FIGS, "fig2_phase_diagrams.png"), dpi=160)
    plt.close(fig)


def fig3_mechanism_and_ikeda():
    with open(os.path.join(DATA, "benchmarks_summary.json")) as fp:
        bs = json.load(fp)
    with open(os.path.join(DATA, "disorder_and_ikeda.json")) as fp:
        di = json.load(fp)
    ik = np.load(os.path.join(DATA, "ikeda_trajs.npz"))

    fig, axes = plt.subplots(2, 2, figsize=(11.8, 8.6), constrained_layout=True)

    # (a) Quasi-static continuation (Et vs theta/period)
    ax = axes[0, 0]
    for name, lbl, col in [("AAH2_adiab", "AAH2 (direct relay)", "C0"), ("AAH1_relay", "AAH1 (fold + CW gap)", "C1"), ("RM_q2", "RM (breathing + fold)", "C2")]:
        fwd = bs["hysteresis"][name]["fwd"]
        ax.plot([p["th_frac"] for p in fwd], [p["Et"] for p in fwd], "-", color=col, lw=1.8, label=lbl)
    ax.set_xlabel("Normalized phase $\\theta / (2\\pi/q)$ [AAH] or $\\theta/2\\pi$ [RM]")
    ax.set_ylabel("Quasi-static excess energy $E_{\\rm tot}$")
    ax.set_title("(a) Quasi-static DKS continuation across one hop/cycle")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.25)

    # (b) Ikeda vs LLE displacement trajectories at Lambda = 1e-3
    ax = axes[0, 1]
    for name, lbl, q, col in [("AAH2_adiab", "AAH2", 3, "C0"), ("AAH1_relay", "AAH1", 3, "C1"), ("RM_q2", "RM", 2, "C2")]:
        d = np.load(os.path.join(DATA, f"traj_{name}.npz"))["hist"]
        ax.plot((d[:, 0] - d[0, 0]) / (2 * np.pi), (d[:, 2] - d[0, 2]) / q, "-", color=col, lw=2.0, label=f"{lbl} LLE")
        hs = ik[name]
        ax.plot((hs[:, 0] - hs[0, 0]) / (2 * np.pi), (hs[:, 2] - hs[0, 2]) / q, "--", color="k", lw=1.1, alpha=0.8, label=f"{lbl} Ikeda ($\\Lambda=10^{{-3}}$)" if name == "AAH2_adiab" else None)
    ax.set_xlabel("Pump cycles $\\theta / 2\\pi$")
    ax.set_ylabel("Displacement (unit cells)")
    ax.set_title("(b) Coupled-LLE vs unitary 1D Ikeda map ($\\Lambda=10^{-3}$)")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.25)

    # (c) Ikeda -> LLE convergence in Lambda
    ax = axes[1, 0]
    for name, lbl, col in [("AAH2_adiab", "AAH2", "C0"), ("AAH1_relay", "AAH1", "C1"), ("RM_q2", "RM", "C2")]:
        rows = [r for r in di["ikeda"] if r["label"] == name]
        lams = [r["Lam"] for r in rows]
        errs = [r["rel_L2_vs_LLE"] for r in rows]
        ax.loglog(lams, errs, "o-", color=col, lw=1.8, label=lbl)
    ax.set_xlabel("Round-trip amplitude loss $\\Lambda$")
    ax.set_ylabel("Final complex-field rel. $L_2$ error vs LLE")
    ax.set_title("(c) Continuum-limit convergence: Ikeda $\\to$ coupled LLE")
    ax.legend(fontsize=8)
    ax.grid(True, which="both", alpha=0.25)

    # (d) Loss-rate gamma sweep (AAH2)
    ax = axes[1, 1]
    ls = bs["loss_sweep"]["AAH2"]
    gs = [r["loss_rate"] for r in ls]
    dxs = [r["mean_uc_after_cyc1"] if r["E_min"] > 0.2 else np.nan for r in ls]
    ax.plot(gs, dxs, "C0o-", lw=1.8, label="$\\Delta x / q$ (surviving DKS)")
    for r in ls:
        if r["E_min"] <= 0.2:
            ax.plot(r["loss_rate"], 0.0, "rx", ms=8, mew=2)
    ax.axhline(-1.0, color="C2", ls="--", lw=1.0, label="$C_0 = -1$")
    ax.set_xlabel("Dimensionless loss rate $\\gamma$ (nominal $\\gamma=1$)")
    ax.set_ylabel("Mean displacement per cycle (uc)")
    ax.set_title("(d) Loss tolerance at fixed AAH2 drive ($J_0=0.5$)")
    ax.set_ylim(-1.3, 0.2)
    ax.legend(fontsize=8)
    ax.grid(alpha=0.25)

    fig.savefig(os.path.join(FIGS, "fig3_mechanism_and_ikeda.png"), dpi=160)
    plt.close(fig)


def fig4_disorder_and_convergence():
    with open(os.path.join(DATA, "disorder_and_ikeda.json")) as fp:
        di = json.load(fp)
    with open(os.path.join(DATA, "benchmarks_summary.json")) as fp:
        bs = json.load(fp)

    fig, axes = plt.subplots(1, 3, figsize=(13.0, 4.1), constrained_layout=True)

    # (a) Detuning disorder robustness
    ax = axes[0]
    for key, lbl, col in [("AAH2_detuning", "AAH2", "C0"), ("AAH1_detuning", "AAH1", "C1"), ("RM_detuning", "RM", "C2")]:
        rows = di["disorder"][key]
        ax.plot([r["sigma"] for r in rows], [r["frac_quant"] for r in rows], "o-", color=col, lw=1.8, label=lbl)
    ax.set_xlabel("Detuning disorder half-width $\\sigma_\\zeta$")
    ax.set_ylabel("Quantized fraction (15 trials)")
    ax.set_ylim(-0.05, 1.05)
    ax.set_title("(a) Ring-detuning disorder robustness")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.25)

    # (b) Coupling disorder robustness (AAH2)
    ax = axes[1]
    rows = di["disorder"]["AAH2_coupling"]
    ax.plot([r["sigma"] for r in rows], [r["frac_quant"] for r in rows], "C0o-", lw=1.8, label="Quantized ($-1$)")
    ax.plot([r["sigma"] for r in rows], [r["frac_die"] for r in rows], "C3s--", lw=1.4, label="CW decay")
    ax.plot([r["sigma"] for r in rows], [r["frac_trap"] for r in rows], "C2^:", lw=1.4, label="Trapped ($0$)")
    ax.set_xlabel("Coupling disorder half-width $\\sigma_J$")
    ax.set_ylabel("Fraction (15 trials)")
    ax.set_ylim(-0.05, 1.05)
    ax.set_title("(b) AAH2 coupling disorder ($J_0=0.5$)")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.25)

    # (c) AAH2 (J0, z_eff) island
    p_jz = os.path.join(DATA, "pd_aah2_Jz.npz")
    ax = axes[2]
    if os.path.exists(p_jz):
        cmap = ListedColormap(["#d9d9d9", "#2ca02c", "#1f77b4", "#ff7f0e", "#d62728"])
        p = np.load(p_jz)
        ax.pcolormesh(p["zes"], p["J0s"], p["code"], cmap=cmap, vmin=-0.5, vmax=4.5, shading="nearest")
        ax.set_xlabel("Band-edge detuning $\\zeta_0 + E_0(J_0)$")
        ax.set_ylabel("Coupling / loss $J_0 = 2J/\\kappa$")
        ax.set_title("(c) AAH2 $(J_0, \\zeta_{\\rm eff})$ quantization island")
    else:
        rows = bs["convergence"]["AAH2_dt"]
        ax.semilogx([r["dt"] for r in rows], [r["mean_uc_after_cyc1"] for r in rows], "o-")
        ax.set_title("(c) Time-step convergence")

    fig.savefig(os.path.join(FIGS, "fig4_disorder_and_convergence.png"), dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    fig1_trajectories_and_comb()
    fig2_phase_diagrams()
    fig3_mechanism_and_ikeda()
    fig4_disorder_and_convergence()
    print("Generated all 4 figures in", FIGS)
