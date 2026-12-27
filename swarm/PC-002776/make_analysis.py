"""Analysis & plotting script for PC-002776 simulation suite.
Reads data/*_{summary.json,hist.npz} and writes:
  - analysis_summary.json
  - fig1_helicity_sweep.png
  - fig2_spectra_and_dissipation.png
  - fig3_convergence_and_tva.png
  - fig4_diffusivity_convergence.png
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


def find_h1_overtakes_h0(h0, h1, z_max=800.0):
    """Linearly interpolated redshift (< z_max) where h=1 heating rate overtakes h=0."""
    z0 = h0["z"]
    y0 = h0["dQheat_rho_g_dlnz"]
    y1 = np.interp(z0[::-1], h1["z"][::-1], h1["dQheat_rho_g_dlnz"][::-1])[::-1]
    diff = y1 - y0
    for i in range(len(z0) - 1):
        if z0[i] > z_max:
            continue
        if diff[i] <= 0.0 and diff[i + 1] > 0.0:
            frac = -diff[i] / (diff[i + 1] - diff[i])
            return float(z0[i] + frac * (z0[i + 1] - z0[i])), [float(z0[i + 1]), float(z0[i])]
    return None, None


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
        hyper_order = int(s["params"].get("hyper_order", 1))
        kI = h["kI_B"]; ad = h["alpha_dim"]
        ur = np.sqrt(2.0 * ek); br = np.sqrt(2.0 * eb)
        if hyper_order == 1:
            Re_int = np.where(kI > 0, 2.0 * math.pi * ur / (nu * kI), 0.0)
            Lu_int = np.where(kI > 0, 2.0 * math.pi * br / (eta * kI), 0.0)
        else:
            # Effective scale-dependent hyper-Reynolds / Lundquist at integral scale kI
            Re_int = np.where(kI > 0, ur / (nu * (kI ** (2 * hyper_order - 1))), 0.0)
            Lu_int = np.where(kI > 0, br / (eta * (kI ** (2 * hyper_order - 1))), 0.0)
        Re_alpha = np.where(ad > 0, ur * kI / (2.0 * math.pi * ad), 0.0)
        eh = h["eps_nu"] + h["eps_eta"]
        ed = h["eps_drag"]
        dq = h["dQheat_rho_g_dlnz"]
        # Split dQ into viscous and resistive components
        dq_fac = np.where(eh > 0, dq / eh, 0.0)
        dq_nu = h["eps_nu"] * dq_fac
        dq_eta = h["eps_eta"] * dq_fac

        # Cumulative heat in z < 1000 vs z >= 1000 and z >= 1500
        tau = h["tau"]
        m_post = zs <= 1000.0
        Q_post = float(np.trapezoid(eh[m_post], tau[m_post])) if np.sum(m_post) > 1 else 0.0
        Q_pre = float(np.trapezoid(eh[~m_post], tau[~m_post])) if np.sum(~m_post) > 1 else 0.0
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

        # Also detect local post-recombination heating bump (trough in [750, 1300] followed by lower-z peak)
        m_tr = (zs >= 750.0) & (zs <= 1300.0)
        has_bump = False
        z_trough = None; dq_trough = None; z_bump_pk = None; dq_bump_pk = None
        if np.any(m_tr):
            idx_tr_all = np.where(m_tr)[0]
            i_tr = idx_tr_all[int(np.argmin(dq[idx_tr_all]))]
            m_below = np.arange(len(zs)) > i_tr
            if np.any(m_below):
                idx_b = np.where(m_below)[0]
                i_bpk = idx_b[int(np.argmax(dq[idx_b]))]
                if dq[i_bpk] > dq[i_tr] * 1.005:
                    has_bump = True
                    z_trough = float(zs[i_tr]); dq_trough = float(dq[i_tr])
                    z_bump_pk = float(zs[i_bpk]); dq_bump_pk = float(dq[i_bpk])

        # Peak dissipation wavenumber at key redshifts using k^(2p) E_B(k)
        dk_info = {}
        for zk in ["z1000", "z800", "z600", "z400", "z200", "z100"]:
            if zk in sp:
                eb_s = np.array(sp[zk]["EB"])
                ks = np.arange(len(eb_s), dtype=np.float64)
                k2pe = (ks ** (2 * hyper_order)) * eb_s
                pk = int(np.argmax(k2pe))
                km = int(s["kmax_dealias"]) - 1
                dk_info[zk] = {"k_peak": pk, "k_ratio": pk / s["kmax_dealias"],
                               "tail_over_peak": float(k2pe[min(km, len(k2pe)-1)] / max(k2pe[pk], 1e-30))}

        # Cosmic time of transitions
        entry = dict(s)
        entry.update({
            "z_peak_turb": z_pk_turb,
            "t_peak_turb_Myr": t_Myr(z_pk_turb),
            "dq_peak_turb": dq_pk_turb,
            "has_post_recomb_bump": has_bump,
            "z_trough": z_trough, "dq_trough": dq_trough,
            "z_bump_peak": z_bump_pk, "dq_bump_peak": dq_bump_pk,
            "t_peak_EK_Myr": t_Myr(s["z_peak_EK"]),
            "t_heat_gt_drag_Myr": t_Myr(s["z_heat_gt_drag"]) if np.isfinite(s["z_heat_gt_drag"]) else None,
            "f_heat_pre1500": (at_z(h["Q_nu"], 1500.0) + at_z(h["Q_eta"], 1500.0)) / s["EB0"],
            "f_eta_pre1500": at_z(h["Q_eta"], 1500.0) / s["EB0"],
            "EB_z1500": at_z(eb, 1500.0) / s["EB0"],
            "f_heat_pre1000": Q_pre / s["EB0"],
            "f_heat_post1000": Q_post / s["EB0"],
            "Re_int_max": float(np.max(Re_int)),
            "Lu_int_z1000": at_z(Lu_int, 1000.0),
            "Lu_int_z100": at_z(Lu_int, 100.0),
            "Re_alpha_z1000": at_z(Re_alpha, 1000.0),
            "Re_alpha_z600": at_z(Re_alpha, 600.0),
            "dQ_z1500": at_z(dq, 1500.0),
            "dQ_z1000": at_z(dq, 1000.0),
            "dQ_z600": at_z(dq, 600.0),
            "dQ_nu_z600": at_z(dq_nu, 600.0),
            "dQ_eta_z600": at_z(dq_eta, 600.0),
            "dQ_z400": at_z(dq, 400.0),
            "dQ_z200": at_z(dq, 200.0),
            "dQ_z100": at_z(dq, 100.0),
            "dQ_nu_z100": at_z(dq_nu, 100.0),
            "dQ_eta_z100": at_z(dq_eta, 100.0),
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
        axs[1, 1].text(0.03, 0.88, "solid: baryon heat (incl. Ohmic)\ndashed: Compton drag",
                       transform=axs[1, 1].transAxes, fontsize=8)
        fig.suptitle(f"Helicity sweep across recombination (fiducial $\\nu=\\eta=2\\times 10^{{-3}}$, N={runs[sw_avail[0]][0]['params']['N']}^3)")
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
        cand = [k for k in ["conv_N64_h000", "main_h000", "conv_N192_h000", "main_h100"] if k in runs]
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

    # --- Plot 3: Grid convergence + TVA constant-drag benchmark ---
    fig, axs = plt.subplots(1, 2, figsize=(11.2, 4.4))
    cv_names = [n for n in ["conv_N64_h000", "main_h000", "conv_N192_h000",
                            "conv_N64_h100", "main_h100", "conv_N192_h100"] if n in runs]
    for n in cv_names:
        s, h, _ = runs[n]
        ls = "-" if s["params"]["helicity_frac"] > 0.5 else "--"
        axs[0].plot(h["z"], h["dQheat_rho_g_dlnz"] * 1e11, ls=ls, lw=1.5, label=f"{n}")
    axs[0].set_xscale("log"); axs[0].invert_xaxis()
    axs[0].set_xlabel("Redshift $z$")
    axs[0].set_ylabel(r"$10^{11}\, d(Q_{\rm heat}/\rho_\gamma)/d(-\ln(1+z))$")
    axs[0].set_title(r"Grid convergence (fixed $\nu=\eta=2\times 10^{-3}$)")
    axs[0].grid(alpha=0.3); axs[0].legend(fontsize=7)

    for n, pred_p, lbl in [("tva2_h000", 5.0/9.0, "h=0 (SB26 $t^{-5/9}$)"),
                           ("tva2_h100", 1.0/3.0, "h=1 (BJ04 $t^{-1/3}$)")]:
        if n in runs:
            s, h, _ = runs[n]
            t = h["t"]; eb = h["EB"] / h["EB"][0]
            t0 = max(s.get("t0_from_tau_alpha", 0.0), 0.1 * s["tau_a0"])
            axs[1].loglog(t + t0, eb, lw=2, label=f"{lbl}: $p_E(t_{{0,\\tau_\\alpha}})={s['pE_tau_alpha_off']:.3f}$")
            m = t >= 0.3 * t[-1]
            xref = t[m] + t0
            yref = eb[m][0] * (xref / xref[0])**(-pred_p)
            axs[1].loglog(xref, yref, ls=":", color="k", lw=1.2)
    axs[1].set_xlabel("$t + t_0$ (code)")
    axs[1].set_ylabel("$E_B(t) / E_B(0)$")
    axs[1].set_title("3D FSR drag-regime check (BJ04 Eqs. 18–19; SB26 App. A)")
    axs[1].grid(alpha=0.3, which="both"); axs[1].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig3_convergence_and_tva.png"), dpi=160)
    plt.close(fig)

    # --- Plot 4: Diffusivity convergence (Laplacian sweep + 6th-order hyperdiffusion) ---
    diff_series = [
        ("nu4e3", r"$\nu=\eta=4\times 10^{-3}$ ($128^3$)", "#1f77b4"),
        ("main", r"$\nu=\eta=2\times 10^{-3}$ ($128^3$)", "#ff7f0e"),
        ("nu1e3", r"$\nu=\eta=1\times 10^{-3}$ ($128^3$)", "#2ca02c"),
        ("nu1e3_N192", r"$\nu=\eta=1\times 10^{-3}$ ($192^3$)", "#17becf"),
        ("nu5e4_N192", r"$\nu=\eta=5\times 10^{-4}$ ($192^3$)", "#d62728"),
        ("hyp3_res", r"$\nu_3=\eta_3=10^{-8}\,k^6$ ($128^3$, res.)", "#8c564b"),
        ("hyp3", r"$\nu_3=\eta_3=2\times 10^{-9}\,k^6$ ($128^3$)", "#9467bd"),
    ]
    avail_diff = [(p, lbl, col) for (p, lbl, col) in diff_series
                  if f"{p}_h000" in runs and f"{p}_h100" in runs]
    if len(avail_diff) >= 2:
        fig, axs = plt.subplots(1, 2, figsize=(12.2, 4.6))
        for pfx, lbl, col in avail_diff:
            _, h0, _ = runs[f"{pfx}_h000"]
            _, h1, _ = runs[f"{pfx}_h100"]
            axs[0].plot(h0["z"], h0["dQheat_rho_g_dlnz"] * 1e11, ls="--", lw=1.6, color=col)
            axs[0].plot(h1["z"], h1["dQheat_rho_g_dlnz"] * 1e11, ls="-", lw=1.9, color=col, label=lbl)
        axs[0].set_xscale("log"); axs[0].invert_xaxis()
        axs[0].axvline(1500, color="gray", ls=":", lw=1, alpha=0.7)
        axs[0].axvline(1090, color="gray", ls=":", lw=1, alpha=0.7)
        axs[0].set_xlabel("Redshift $z$")
        axs[0].set_ylabel(r"$10^{11}\, d(Q_{\rm heat}/\rho_\gamma)/d(-\ln(1+z))$")
        axs[0].set_title(r"Heating history vs diffusivity (dashed $h=0$, solid $h=1$)")
        axs[0].grid(alpha=0.3)
        axs[0].legend(fontsize=7.5, loc="upper right")

        # Right panel: summarize fractional changes and invariant ratios vs run index / nu
        xlabels = []
        pct600, pct100, dTb_diff, fdrag_rat = [], [], [], []
        for pfx, lbl, col in avail_diff:
            e0 = table[f"{pfx}_h000"]; e1 = table[f"{pfx}_h100"]
            short = {
                "nu4e3": "4e-3\n(128)", "main": "2e-3\n(128)",
                "nu1e3": "1e-3\n(128)", "nu1e3_N192": "1e-3\n(192)",
                "nu5e4_N192": "5e-4\n(192)", "hyp3_res": "k^6 1e-8\n(128)", "hyp3": "k^6 2e-9\n(128)"
            }.get(pfx, pfx)
            xlabels.append(short)
            pct600.append(100.0 * (e1["dQ_z600"] / e0["dQ_z600"] - 1.0))
            pct100.append(100.0 * (e1["dQ_z100"] / e0["dQ_z100"] - 1.0))
            dTb_diff.append(e1["Tb_fin"] - e0["Tb_fin"])
            fdrag_rat.append(100.0 * (e1["f_drag"] / e0["f_drag"] - 1.0))
        xs = np.arange(len(xlabels))
        axs[1].axhline(0.0, color="k", lw=0.8, alpha=0.6)
        axs[1].plot(xs, pct600, "o-", lw=2, color="#d62728", label=r"$\Delta dQ_{\rm heat}(z=600)$ (%)")
        axs[1].plot(xs, pct100, "s-", lw=2, color="#1f77b4", label=r"$\Delta dQ_{\rm heat}(z=100)$ (%)")
        axs[1].plot(xs, fdrag_rat, "^--", lw=1.6, color="#2ca02c", label=r"$\Delta f_{\rm drag}$ (%) [invariant]")
        axs[1].set_xticks(xs); axs[1].set_xticklabels(xlabels, fontsize=8)
        axs[1].set_ylim(-92, 48)
        axs[1].set_ylabel(r"Helical ($h=1$) vs non-helical ($h=0$) shift (%)")
        axs[1].set_title(r"Sensitivity to $\nu=\eta$ vs invariant drag suppression")
        axs[1].grid(alpha=0.3)
        ax2 = axs[1].twinx()
        ax2.plot(xs, dTb_diff, "D:", lw=1.8, color="#9467bd", label=r"$T_b(h=1)-T_b(h=0)$ at $z=100$ (K)")
        ax2.set_ylabel(r"$\Delta T_b(h=1) - \Delta T_b(h=0)$ at $z=100$ (K)", color="#9467bd")
        ax2.tick_params(axis="y", labelcolor="#9467bd")
        # Combined legend placed cleanly above the flat drag curve
        h_a, l_a = axs[1].get_legend_handles_labels()
        h_b, l_b = ax2.get_legend_handles_labels()
        axs[1].legend(h_a + h_b, l_a + l_b, fontsize=7.2, loc="lower left", bbox_to_anchor=(0.01, 0.14), framealpha=0.92)

        fig.tight_layout()
        fig.savefig(os.path.join(out_dir, "fig4_diffusivity_convergence.png"), dpi=160)
        plt.close(fig)

    print("Wrote analysis_summary.json and plots.")


if __name__ == "__main__":
    analyze_all()
