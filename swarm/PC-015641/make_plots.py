#!/usr/bin/env python3
"""Generate publication-quality figures for PC-015641."""
import json, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from analyze_ee import load_csv, reweight_F

OUT = HERE
TMP = os.path.join(HERE, "data")

def plot_all(summary_json=os.path.join(HERE, "scaling_results.json")):
    with open(summary_json) as f:
        res = json.load(f)

    # Fig 1: Tunneling time scaling vs V (sweeps and wall seconds)
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.8))
    styles = {
        "global":  ("o-", "#c0392b", "Global MUCA ($\\bar{R}^2$)"),
        "lowk":    ("s--", "#8e44ad", "Low-$k$ Fourier MUCA ($Q_{k_1}$)"),
        "ee_raw":  ("^-", "#1f77b4", "EE-MUCA (raw $|\\Phi|^2$)"),
        "ee_sm1":  ("D-", "#27ae60", "EE-MUCA (smeared $|\\Phi_s|^2$)"),
    }
    for key, (fmt, col, lab) in styles.items():
        pts = sorted([p for p in res["runs"] if p["method"] == key and p.get("rt", 0) > 0], key=lambda d: d["L"])
        cens = sorted([p for p in res["runs"] if p["method"] == key and p.get("rt", 0) == 0], key=lambda d: d["L"])
        if pts:
            V = np.array([p["L"]**3 for p in pts], float)
            t_sw = np.array([p["tau_rt_sw"] for p in pts], float)
            e_sw = np.array([p["tau_rt_sw_err"] for p in pts], float)
            t_s  = np.array([p["tau_rt_s"] for p in pts], float)
            e_s  = np.array([p["tau_rt_s_err"] for p in pts], float)
            axes[0].errorbar(V, t_sw, yerr=e_sw, fmt=fmt, color=col, label=lab, capsize=3, lw=1.8, ms=6)
            axes[1].errorbar(V, t_s, yerr=e_s, fmt=fmt, color=col, label=lab, capsize=3, lw=1.8, ms=6)
        if cens:
            Vc = np.array([p["L"]**3 for p in cens], float)
            tc = np.array([p["sweeps"] for p in cens], float)
            ts = np.array([p["wall_s"] for p in cens], float)
            axes[0].plot(Vc, tc, "^", color=col, mfc="none", ms=8, mew=1.8)
            axes[1].plot(Vc, ts, "^", color=col, mfc="none", ms=8, mew=1.8)
    # Reference V^{3/2} guide line
    if "ee_raw" in {p["method"] for p in res["runs"]}:
        pts = sorted([p for p in res["runs"] if p["method"] == "ee_raw" and p.get("rt", 0) > 0], key=lambda d: d["L"])
        if len(pts) >= 2:
            V0 = pts[0]["L"]**3; T0 = pts[0]["tau_rt_sw"]
            Vg = np.logspace(np.log10(V0 * 0.8), np.log10(max(p["L"]**3 for p in res["runs"]) * 1.1), 50)
            axes[0].plot(Vg, T0 * (Vg / V0)**1.5, ":", color="gray", lw=1.4, label="$\\propto V^{3/2}$ guide")
    for ax, yl in zip(axes, ["Round-trip time $\\tau_{\\rm RT}$ [sweeps]", "Round-trip time $\\tau_{\\rm RT}$ [wall s, 1 core]"]):
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.set_xlabel("Lattice volume $V = L^3$")
        ax.set_ylabel(yl)
        ax.grid(True, which="both", alpha=0.3)
        ax.legend(fontsize=8.5)
    axes[0].set_title("Tunneling time in Monte Carlo sweeps")
    axes[1].set_title("Tunneling time in CPU wall seconds")
    fig.suptitle("3D SU(2)-Higgs condensation-barrier scaling ($x=0.0152473$, $ag_3^2=0.5455$, $M_{\\rm hi}=18000$)", fontsize=11)
    fig.tight_layout()
    fig.savefig(f"{OUT}/fig1_scaling.png", dpi=160)
    plt.close(fig)

    # Fig 2: Exact canonical free energy F(rbar) cross-check
    if "reweight_compare" in res:
        fig, ax = plt.subplots(figsize=(6.8, 4.6))
        for entry in res["reweight_compare"]:
            c = np.array(entry["centers"]); F = np.array(entry["F"]); Fe = np.array(entry["F_err"])
            m = np.isfinite(F)
            ax.errorbar(c[m], F[m], yerr=Fe[m], fmt=entry.get("fmt", "o-"), label=entry["label"], ms=3.5, capsize=2, lw=1.2)
        ax.set_xlabel("$\\bar{R}^2 = \\frac{1}{V}\\sum_x \\frac{1}{2}\\mathrm{Tr}(\\Phi^\\dagger\\Phi)$")
        ax.set_ylabel("$F(\\bar{R}^2) = -\\ln P_{\\rm can}(\\bar{R}^2)$ [arb. offset]")
        ax.set_title("Exact canonical reweighting cross-check (Horvitz-Thompson $1/m$)")
        ax.grid(True, alpha=0.3); ax.legend(fontsize=9)
        fig.tight_layout()
        fig.savefig(f"{OUT}/fig2_reweight_check.png", dpi=160)
        plt.close(fig)

    # Fig 3: Condensation diagnostics (lowk and maxloc vs M)
    cond_csv = res.get("condensation_csv")
    if cond_csv and os.path.exists(cond_csv):
        d = load_csv(cond_csv)
        ok = np.isfinite(d["lowk"]) & np.isfinite(d["maxloc"])
        rhoS = res.get("rho_S", 3.08)
        M = (d["rbar"][ok] - rhoS) * (res["condensation_L"]**3)
        fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.4))
        hb0 = axes[0].scatter(M, d["maxloc"][ok], c=d["ens"][ok], s=6, alpha=0.45, cmap="viridis")
        axes[0].set_xlabel("Volume-integrated excess $M = V(\\bar{R}^2 - \\rho_S)$")
        axes[0].set_ylabel("Max local sphere condensate $\\max_{x_0} \\mathcal{O}_{r=3}(x_0)$")
        axes[0].set_title(f"Localized droplet vs bulk ($L={res['condensation_L']}$)")
        axes[0].grid(True, alpha=0.3)
        fig.colorbar(hb0, ax=axes[0], label="Subensemble $i$")
        axes[1].scatter(M, d["lowk"][ok], c=d["ens"][ok], s=6, alpha=0.45, cmap="viridis")
        axes[1].set_xlabel("Volume-integrated excess $M = V(\\bar{R}^2 - \\rho_S)$")
        axes[1].set_ylabel("Global low-$k$ mode $Q_{k_1}$")
        axes[1].set_title(f"Low-$k$ Fourier amplitude vs $M$ ($L={res['condensation_L']}$)")
        axes[1].grid(True, alpha=0.3)
        fig.tight_layout()
        fig.savefig(f"{OUT}/fig3_condensation_2d.png", dpi=160)
        plt.close(fig)

    # Fig 4: Bubble snapshot slice + radial profile
    snap = res.get("bubble_snap")
    if snap and os.path.exists(snap):
        with open(snap) as f:
            lines = [l.strip() for l in f if l.strip()]
        idx_sl = lines.index("# SLICE_XY") + 1
        idx_rp = next(i for i, l in enumerate(lines) if l.startswith("# RADIAL_PROFILE"))
        sl = np.array([[float(v) for v in l.split()] for l in lines[idx_sl:idx_rp]])
        rp = np.array([[float(v) for v in l.split()] for l in lines[idx_rp + 1:]])
        fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.4))
        im = axes[0].imshow(sl, origin="lower", cmap="inferno")
        axes[0].set_title("Central $xy$ slice (smoothed $|\\Phi_s|^2$)")
        axes[0].set_xlabel("$x/a$"); axes[0].set_ylabel("$y/a$")
        fig.colorbar(im, ax=axes[0], label="$|\\Phi_s|^2$")
        axes[1].plot(rp[:, 0], rp[:, 2], "o-", color="#c0392b", lw=1.8)
        axes[1].set_xlabel("Radius $r/a$")
        axes[1].set_ylabel("Mean smoothed $|\\Phi_s(r)|^2$")
        axes[1].set_title("Spherically averaged bubble profile")
        axes[1].grid(True, alpha=0.3)
        fig.tight_layout()
        fig.savefig(f"{OUT}/fig4_bubble_profile.png", dpi=160)
        plt.close(fig)
    print("Plots written to", OUT)

if __name__ == "__main__":
    plot_all()
