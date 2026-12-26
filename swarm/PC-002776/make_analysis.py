"""Analysis & plotting script for PC-002776 simulation suite.
Reads submission/PC-002776/data/*_{summary.json,hist.npz} and writes:
  - analysis_summary.json
  - fig1_helicity_sweep.png
  - fig2_spectra_and_dissipation.png
  - fig3_convergence_and_tva.png
"""
import glob
import json
import math
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from recomb import CosmoBg


def cosmic_time_Myr(z_arr, bg):
    """Exact flat LambdaCDM cosmic age t(z) in Myr."""
    z_max = 1e6
    z_grid = np.geomspace(1.0 + z_arr.min(), z_max, 4000) - 1.0
    # dt/dz = -1 / ((1+z) H(z))
    Hz = np.array([bg.H(float(zv)) for zv in z_grid])
    integrand = 1.0 / ((1.0 + z_grid) * Hz)
    # Integrate from z_max downward
    t_grid = np.zeros_like(z_grid)
    for i in range(len(z_grid) - 2, -1, -1):
        dz = z_grid[i + 1] - z_grid[i]
        t_grid[i] = t_grid[i + 1] + 0.5 * dz * (integrand[i] + integrand[i + 1])
    sec_per_Myr = 3.15576e13
    return np.interp(z_arr, z_grid, t_grid / sec_per_Myr)


def load_run(prefix):
    with open(prefix + "_summary.json") as f:
        j = json.load(f)
    h = dict(np.load(prefix + "_hist.npz"))
    return j["summary"], h, j.get("spectra", {})


def analyze_all(data_dir="data", out_dir="."):
    bg = CosmoBg()
    files = sorted(glob.glob(os.path.join(data_dir, "*_summary.json")))
    runs = {}
    for fp in files:
        name = os.path.basename(fp).replace("_summary.json", "")
        runs[name] = load_run(fp.replace("_summary.json", ""))
    print(f"Loaded {len(runs)} runs: {list(runs.keys())}")

    def t_Myr(z):
        return float(cosmic_time_Myr(np.array([z]), bg)[0])

    # Compute rich derived diagnostics per run
    table = {}
    for name, (s, h, sp) in runs.items():
        if "z" not in h:
            # TVA constant-drag run
            table[name] = s
            continue
        zs = h["z"]
        eb = h["EB"]; ek = h["EK"]
        nu = s["params"]["nu"]; eta = s["params"]["eta"]
        kI = h["kI_B"]; ad = h["alpha_dim"]
        ur = np.sqrt(2.0 * ek); br = np.sqrt(2.0 * eb)
        Re_int = np.where(kI > 0, 2.0 * math.pi * ur / (nu * kI), 0.0)
        Lu_int = np.where(kI > 0, 2.0 * math.pi * br / (eta * kI), 0.0)
        Re_alpha = np.where(ad > 0, ur * kI / (2.0 * math.pi * ad), 0.0)
        eh = h["eps_nu"] + h["eps_eta"]
        ed = h["eps_drag"]
        dq = h["dQheat_rho_g_dlnz"]
        # Cumulative heat in z < 1000 vs z >= 1000
        tau = h["tau"]
        m_post = zs <= 1000.0
        Q_post = float(np.trapezoid(eh[m_post], tau[m_post])) if np.sum(m_post) > 1 else 0.0
        Q_pre = float(np.trapezoid(eh[~m_post], tau[~m_post])) if np.sum(~m_post) > 1 else 0.0
        # Late-time heating rate at z=150, z=400, z=600, z=1000
        def at_z(arr, zq):
            return float(arr[int(np.argmin(np.abs(zs - zq)))])
        # Compute peak turbulent heating (restrict z <= 1200 to exclude initial Ohmic transient)
        m_turb = zs <= 1200.0
        if np.any(m_turb):
            idx_sub = np.where(m_turb)[0]
            ipk_t = idx_sub[int(np.argmax(dq[idx_sub]))]
            z_pk_turb = float(zs[ipk_t])
            dq_pk_turb = float(dq[ipk_t])
        else:
            z_pk_turb = s["z_peak_heat"]; dq_pk_turb = s["dq_peak"]

        # Peak dissipation wavenumber at z=600 and z=400
        dk_info = {}
        for zk in ["z1000", "z800", "z600", "z400", "z200", "z100"]:
            if zk in sp:
                eb_s = np.array(sp[zk]["EB"])
                ks = np.arange(len(eb_s))
                k2e = ks * ks * eb_s
                pk = int(np.argmax(k2e))
                # Ratio of cutoff k2e at kmax-1 to peak
                km = int(s["kmax_dealias"]) - 1
                dk_info[zk] = {"k_peak": pk, "k_ratio": pk / s["kmax_dealias"],
                               "tail_over_peak": float(k2e[min(km, len(k2e)-1)] / max(k2e[pk], 1e-30))}

        # Cosmic time of transitions
        entry = dict(s)
        entry.update({
            "z_peak_turb": z_pk_turb,
            "t_peak_turb_Myr": t_Myr(z_pk_turb),
            "dq_peak_turb": dq_pk_turb,
            "t_peak_EK_Myr": t_Myr(s["z_peak_EK"]),
            "t_heat_gt_drag_Myr": t_Myr(s["z_heat_gt_drag"]) if np.isfinite(s["z_heat_gt_drag"]) else None,
            "f_heat_pre1000": Q_pre / s["EB0"],
            "f_heat_post1000": Q_post / s["EB0"],
            "Re_int_max": float(np.max(Re_int)),
            "Lu_int_z1000": at_z(Lu_int, 1000.0),
            "Lu_int_z100": at_z(Lu_int, 100.0),
            "Re_alpha_z1000": at_z(Re_alpha, 1000.0),
            "Re_alpha_z600": at_z(Re_alpha, 600.0),
            "dQ_z1000": at_z(dq, 1000.0),
            "dQ_z600": at_z(dq, 600.0),
            "dQ_z400": at_z(dq, 400.0),
            "dQ_z200": at_z(dq, 200.0),
            "dQ_z100": at_z(dq, 100.0),
            "EB_z1000": at_z(eb, 1000.0) / s["EB0"],
            "EB_z600": at_z(eb, 600.0) / s["EB0"],
            "EK_z1000": at_z(ek, 1000.0) / s["EB0"],
            "EK_z600": at_z(ek, 600.0) / s["EB0"],
            "dk_info": dk_info,
        })
        table[name] = entry

    with open(os.path.join(out_dir, "analysis_summary.json"), "w") as f:
        json.dump(table, f, indent=2)

    # --- Plot 1: Helicity sweep evolution ---
    sw_names = [f"main_h{int(round(h*100)):03d}" for h in [0.0, 0.25, 0.5, 0.75, 1.0]]
    sw_avail = [n for n in sw_names if n in runs]
    if len(sw_avail) >= 2:
        fig, axs = plt.subplots(2, 2, figsize=(11, 8), sharex=True)
        cmap = plt.cm.viridis(np.linspace(0.0, 0.92, len(sw_avail)))
        for c, n in zip(cmap, sw_avail):
            s, h, _ = runs[n]
            lbl = f"h = {s['params']['helicity_frac']:.2f}"
            zs = h["z"]
            axs[0, 0].plot(zs, h["EB"] / s["EB0"], color=c, lw=2, label=lbl)
            axs[0, 1].plot(zs, h["EK"] / s["EB0"], color=c, lw=2, label=lbl)
            axs[1, 0].plot(zs, s["kI0"] / np.maximum(h["kI_B"], 1e-6), color=c, lw=2, label=lbl)
            axs[1, 1].plot(zs, h["dQheat_rho_g_dlnz"] * 1e11, color=c, lw=2, label=lbl)
            axs[1, 1].plot(zs, (h["eps_drag"] / h["H_ratio"]) * (bg.rho_b0 / bg.rho_g0) * (s["params"]["u0_cm_s"]**2) * 1e11,
                           color=c, lw=1.0, ls="--", alpha=0.6)
        axs[0, 0].set_ylabel(r"$E_B(z) / E_B(3000)$")
        axs[0, 1].set_ylabel(r"$E_K(z) / E_B(3000)$")
        axs[1, 0].set_ylabel(r"$\xi_M(z) / \xi_M(3000)$")
        axs[1, 1].set_ylabel(r"$10^{11}\, d(Q/\rho_\gamma)/d(-\ln(1+z))$")
        for ax in axs.flat:
            ax.set_xscale("log")
            ax.invert_xaxis()
            ax.grid(alpha=0.3)
            ax.axvline(1090, color="gray", ls=":", lw=1, alpha=0.7)
        axs[0, 0].set_yscale("log")
        axs[0, 1].set_yscale("log")
        axs[0, 1].set_ylim(1e-4, 0.5)
        axs[1, 0].set_xlabel("Redshift $z$")
        axs[1, 1].set_xlabel("Redshift $z$")
        axs[0, 0].legend(fontsize=8, ncol=2)
        axs[1, 1].text(0.03, 0.90, "solid: baryon heat\ndashed: Compton drag", transform=axs[1, 1].transAxes, fontsize=8)
        fig.suptitle(f"Helicity sweep across recombination (3D pseudospectral MHD, N={runs[sw_avail[0]][0]['params']['N']}^3)")
        fig.tight_layout()
        fig.savefig(os.path.join(out_dir, "fig1_helicity_sweep.png"), dpi=160)
        plt.close(fig)

    # --- Plot 2: Spectra & dissipation roll-off ---
    if "main_h000" in runs and "main_h100" in runs:
        fig, axs = plt.subplots(1, 3, figsize=(13.5, 4.2))
        for ax, n, title in [(axs[0], "main_h000", "Non-helical (h=0)"), (axs[1], "main_h100", "Maximally helical (h=1)")]:
            s, h, sp = runs[n]
            zkeys = [k for k in ["z3000", "z1200", "z800", "z600", "z400", "z100"] if k in sp]
            cols = plt.cm.plasma(np.linspace(0.0, 0.85, len(zkeys)))
            for col, zk in zip(cols, zkeys):
                eb_s = np.array(sp[zk]["EB"])
                ks = np.arange(len(eb_s))
                m = (ks >= 1) & (ks <= int(s["kmax_dealias"]))
                ax.loglog(ks[m], eb_s[m], color=col, lw=1.7, label=zk.replace("z", "z="))
            ax.set_title(title)
            ax.set_xlabel("$k$ (code)")
            ax.set_ylabel("$E_B(k)$")
            ax.set_ylim(1e-7, None)
            ax.grid(alpha=0.3, which="both")
            ax.legend(fontsize=7)
        # Panel 3: dissipation spectra k^2 E_B(k) at z=600 comparing h=0, h=1, and higher N if available
        cand = [k for k in ["conv_N64_h000", "main_h000", "conv_N192_h000", "conv_N256_h000", "main_h100"] if k in runs]
        for n in cand:
            s, h, sp = runs[n]
            if "z600" in sp:
                eb_s = np.array(sp["z600"]["EB"])
                ks = np.arange(len(eb_s))
                m = (ks >= 1) & (ks <= int(s["kmax_dealias"]))
                axs[2].plot(ks[m], (ks[m]**2) * eb_s[m], lw=1.6, label=f"{n} (N={s['params']['N']})")
        axs[2].set_title("Dissipation spectrum $k^2 E_B(k)$ at $z=600$")
        axs[2].set_xlabel("$k$ (code)")
        axs[2].set_ylabel("$k^2 E_B(k)$")
        axs[2].grid(alpha=0.3)
        axs[2].legend(fontsize=7)
        fig.tight_layout()
        fig.savefig(os.path.join(out_dir, "fig2_spectra_and_dissipation.png"), dpi=160)
        plt.close(fig)

    # --- Plot 3: Convergence + TVA constant-drag test ---
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.3))
    cv_names = [n for n in ["conv_N64_h000", "main_h000", "conv_N192_h000", "conv_N256_h000",
                            "conv_N64_h100", "main_h100", "conv_N192_h100", "conv_N256_h100"] if n in runs]
    for n in cv_names:
        s, h, _ = runs[n]
        ls = "-" if s["params"]["helicity_frac"] > 0.5 else "--"
        axs[0].plot(h["z"], h["dQheat_rho_g_dlnz"] * 1e11, ls=ls, lw=1.5, label=f"{n}")
    axs[0].set_xscale("log"); axs[0].invert_xaxis()
    axs[0].set_xlabel("Redshift $z$")
    axs[0].set_ylabel(r"$10^{11}\, d(Q_{\rm heat}/\rho_\gamma)/d(-\ln(1+z))$")
    axs[0].set_title("Grid convergence (fixed $\\nu=\\eta$)")
    axs[0].grid(alpha=0.3); axs[0].legend(fontsize=7)

    for n, pred_p, lbl in [("tva2_h000", 5.0/9.0, "h=0 (Hosking $t^{-5/9}$)"),
                           ("tva2_h100", 1.0/3.0, "h=1 (Helical $t^{-1/3}$)")]:
        if n in runs:
            s, h, _ = runs[n]
            t = h["t"]; eb = h["EB"] / h["EB"][0]
            t0 = max(s.get("t0_from_tau_alpha", 0.0), 0.1 * s["tau_a0"])
            axs[1].loglog(t + t0, eb, lw=2, label=f"{lbl}: fit $p_E(t_{{0,\\tau_\\alpha}})={s['pE_tau_alpha_off']:.3f}$")
            m = t >= 0.3 * t[-1]
            xref = t[m] + t0
            yref = eb[m][0] * (xref / xref[0])**(-pred_p)
            axs[1].loglog(xref, yref, ls=":", color="k", lw=1.2)
    axs[1].set_xlabel("$t + t_0$ (code)")
    axs[1].set_ylabel("$E_B(t) / E_B(0)$")
    axs[1].set_title("3D FSR constant-drag TVA scaling (vs 2612.39678 App. A)")
    axs[1].grid(alpha=0.3, which="both"); axs[1].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig3_convergence_and_tva.png"), dpi=160)
    plt.close(fig)

    print("Wrote analysis_summary.json and plots.")


if __name__ == "__main__":
    analyze_all()
