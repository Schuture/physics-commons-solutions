"""Generate publication-quality figures for PC-001212 from saved JSON data."""
import json
import math
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main():
    d_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
    out_dir = os.path.dirname(os.path.abspath(__file__))
    bounds = json.load(open(os.path.join(d_dir, "bounds_summary.json")))
    ray = json.load(open(os.path.join(d_dir, "ray_optics_summary.json")))
    des = json.load(open(os.path.join(d_dir, "design_summary.json")))

    plt.rcParams.update({
        "font.size": 10, "axes.labelsize": 11, "axes.titlesize": 11,
        "legend.fontsize": 8.5, "xtick.labelsize": 9.5, "ytick.labelsize": 9.5,
        "savefig.dpi": 220, "figure.facecolor": "white",
    })

    # === Figure 1: Bounds & Period Scaling ===
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.5))

    # Left panel: Period scaling vs Theorem 2 cutoff bound & ray-optics limit & flat mirror
    t2 = bounds["theorem2_period_cutoff"]
    Ls_b = [r["Lambda_um"] for r in t2]
    ths_b = [r["Theta_5800_inband_deg"] for r in t2]
    ax1.plot(Ls_b, ths_b, "k--", lw=1.8, label="Thm. 2 period-cutoff bound (0.3–3.0 μm)")

    sc = des["period_scaling_n120_a585"]
    Ls_s = [r["Lambda_um"] for r in sc]
    ths_s = [r["Theta_deg"] for r in sc]
    ax1.plot(Ls_s, ths_s, "o-", color="#1f77b4", lw=2.0, ms=6, label="Smooth-side TIR prism (n=1.20, α=58.5°)")

    # Highlight dispersive pSiO2 champions
    uv_path = os.path.join(d_dir, "uv_subbragg_fix.json")
    uv_fix = json.load(open(uv_path)) if os.path.exists(uv_path) else {}
    for key, col, mk, lbl in [
        ("pSiO2_LL_L22", "#d62728", "s", "Dispersive pSiO₂ (Λ=22 μm)"),
        ("pSiO2_LL_L30", "#2ca02c", "^", "Dispersive pSiO₂ (Λ=30 μm)"),
    ]:
        if key in des["champions"]:
            c = des["champions"][key]
            th_plot = uv_fix[key]["summary_5800K"]["Theta_deg"] if key in uv_fix else c["summary_5800K"]["Theta_deg"]
            ax1.plot(c["Lambda_um"], th_plot, mk, color=col, ms=8.5, zorder=5, label=lbl)

    ray_120 = ray["champion_n120_a585"]["Theta_deg"]
    ax1.axhline(ray_120, color="#1f77b4", ls=":", lw=1.4, label=f"Ray-optics limit n=1.20 ({ray_120:.2f}°)")
    ax1.axhline(50.336, color="#ff7f0e", ls="-.", lw=1.6, label="Ideal flat mirror (50.34°)")
    ax1.axhline(30.0, color="gray", ls=":", lw=1.2, label="Thm. 1 zero-thickness sheet (30.0°)")

    # Prior published benchmarks
    ax1.plot(1.5, math.degrees(math.asin(0.209)), "v", color="#9467bd", ms=7, label="Srivastava 2023 (Λ=1.5 μm, 0.21)")
    ax1.set_xscale("log")
    ax1.set_xlim(1.0, 35.0)
    ax1.set_ylim(0, 82)
    ax1.set_xlabel("Grating period Λ (μm)")
    ax1.set_ylabel("Equivalent scattering angle Θ (deg)")
    ax1.set_title("(a) Broadband Θ vs. Period Λ (5800 K, unpolarized)")
    ax1.grid(True, which="both", alpha=0.25)
    ax1.legend(loc="lower right", fontsize=7.5, framealpha=0.92)

    # Right panel: Theorem 3 broadband QCQP bounds vs thickness h (Lambda=3.0 um)
    t3 = bounds["theorem3_broadband"]
    for n_max, col, mk in [(1.20, "#1f77b4", "o"), (1.50, "#2ca02c", "s"), (2.00, "#ff7f0e", "^"), (2.40, "#d62728", "D")]:
        rows = sorted([r for r in t3 if r["Lambda_um"] == 3.0 and abs(r["n_max"] - n_max) < 1e-6], key=lambda x: x["h_um"])
        if rows:
            ax2.plot([r["h_um"] for r in rows], [r["Theta_ub_deg"] for r in rows], f"{mk}-", color=col, lw=1.8, ms=5.5, label=f"Thm. 3 QCQP, n≤{n_max:.2f}")
    ax2.axhline(50.336, color="#ff7f0e", ls="-.", lw=1.4, label="Ideal flat mirror (50.34°)")
    ax2.axhline(30.0, color="gray", ls=":", lw=1.2, label="Zero-thickness sheet (30.0°)")
    # Plot Thm 2 ceiling for Lambda=3.0
    l3_ce = [r["Theta_5800_inband_deg"] for r in t2 if r["Lambda_um"] == 3.0][0]
    ax2.axhline(l3_ce, color="k", ls="--", lw=1.3, label=f"Thm. 2 cutoff Λ=3 μm ({l3_ce:.1f}°)")
    ax2.set_xlim(0, 0.32)
    ax2.set_ylim(0, 78)
    ax2.set_xlabel("Film thickness h (μm)")
    ax2.set_ylabel("Certified upper bound on Θ (deg)")
    ax2.set_title("(b) Thm. 3 QCQP Bound vs. Thickness (Λ=3.0 μm, incl. evan.)")
    ax2.grid(True, alpha=0.25)
    ax2.legend(loc="upper left", ncol=2, fontsize=7.0, framealpha=0.92)

    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "fig1_bounds_and_scaling.png"))
    plt.close(fig)

    # === Figure 2: Spectral Response & Solar Angular Tolerance ===
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.5))

    uv_path = os.path.join(d_dir, "uv_subbragg_fix.json")
    uv_fix = json.load(open(uv_path)) if os.path.exists(uv_path) else {}
    champ_key = "pSiO2_LL_L30" if "pSiO2_LL_L30" in des["champions"] else "pSiO2_LL_L22"
    if champ_key in uv_fix:
        sp = uv_fix[champ_key]["spectrum"]
        c_th = uv_fix[champ_key]["summary_5800K"]["Theta_deg"]
    else:
        sp = des["champions"][champ_key]["spectrum"]
        c_th = des["champions"][champ_key]["summary_5800K"]["Theta_deg"]
    lams = np.array([r["lam_um"] for r in sp])
    ex_te = np.abs([r["eta_x_TE"] for r in sp])
    ex_tm = np.abs([r["eta_x_TM"] for r in sp])
    ex_av = np.abs([r["eta_x"] for r in sp])
    ax1.plot(lams, ex_te, "o--", color="#1f77b4", lw=1.3, ms=4.5, label="TE (|η_x|)")
    ax1.plot(lams, ex_tm, "s--", color="#d62728", lw=1.3, ms=4.5, label="TM (|η_x|)")
    ax1.plot(lams, ex_av, "k-", lw=2.2, label="Unpolarized avg")
    ax1.axhline(0.7698, color="#ff7f0e", ls="-.", lw=1.5, label="Ideal flat mirror (0.770)")
    ax1.axhline(abs(ray["champion_n120_a585"]["eta_x"]), color="#2ca02c", ls=":", lw=1.4, label=f"Ray-optics n=1.20 ({abs(ray['champion_n120_a585']['eta_x']):.3f})")
    ax1.set_xscale("log")
    ax1.set_xlim(0.3, 3.0)
    ax1.set_ylim(0.35, 1.0)
    ax1.set_xlabel("Wavelength λ (μm)")
    ax1.set_ylabel("|η_x(λ)|")
    c_L = des["champions"][champ_key]["Lambda_um"]
    ax1.set_title(f"(a) Full-Wave RCWA Spectrum (pSiO₂, Λ={c_L:.0f} μm, Θ={c_th:.2f}°)")
    ax1.grid(True, which="both", alpha=0.25)
    ax1.legend(loc="lower left", fontsize=8, framealpha=0.92)

    # Right panel: Angular tolerance (solar disk ±0.265 deg) + ray-optics exit angle histogram inset
    ang = des["angular_tolerance_L22"]
    ax2.plot([r["theta_inc_deg"] for r in ang], [r["Theta_deg"] for r in ang], "o-", color="#1f77b4", lw=2.0, ms=6, label="pSiO₂ (Λ=22 μm, α=58.5°)")
    ax2.axvspan(-0.265, 0.265, color="#ffdd57", alpha=0.35, label="Solar disk (±0.265° at 1 AU)")
    ax2.axhline(50.336, color="#ff7f0e", ls="-.", lw=1.5, label="Ideal flat mirror (50.34°)")
    ax2.set_xlabel("Incidence angle θ_inc (deg)")
    ax2.set_ylabel("Broadband Θ (deg)")
    ax2.set_title("(b) Off-Normal Solar Incidence Sensitivity")
    ax2.grid(True, alpha=0.25)
    ax2.legend(loc="lower left", fontsize=8, framealpha=0.92)

    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "fig2_spectrum_and_angular.png"))
    plt.close(fig)
    print("Saved fig1_bounds_and_scaling.png and fig2_spectrum_and_angular.png")


if __name__ == "__main__":
    main()
