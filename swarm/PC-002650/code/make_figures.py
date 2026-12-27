#!/usr/bin/env python3
"""PC-002650: Reproduce Figures 1-3 directly from submission/data/."""
import csv
import json
import math
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def make_fig1(out_dir):
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.4), dpi=180)

    # Panel (a): Exact Global Deviation Bounds
    ax = axes[0]
    th_deg = np.linspace(0.5, 179.5, 1000)
    th_rad = np.radians(th_deg)
    sd_bnd = np.minimum(0.5 * th_deg, 90.0 - 0.5 * th_deg)
    cs_bnd = 0.5 * np.degrees(np.arcsin(0.5 * np.sin(th_rad)))
    ax.fill_between(th_deg, 0, sd_bnd, color="#1f77b4", alpha=0.15, label=r"SD feasible: $<\min(\theta/2, (\pi-\theta)/2)$")
    ax.plot(th_deg, sd_bnd, color="#0b4f8c", lw=2.0)
    ax.fill_between(th_deg, 0, cs_bnd, color="#c0392b", alpha=0.22, label=r"CS feasible: $<\frac{1}{2}\arcsin(\frac{1}{2}\sin\theta)$")
    ax.plot(th_deg, cs_bnd, color="#9b1c1c", lw=2.0)
    ax.axhline(15.0, color="#9b1c1c", ls="--", lw=1.1, alpha=0.8)
    ax.axhline(5.0, color="#333333", ls=":", lw=1.2, label=r"$5^\circ$ near-bisection band")
    ax.set_xlim(0, 180)
    ax.set_ylim(0, 48)
    ax.set_xlabel(r"Shear angle $\theta$ (deg)")
    ax.set_ylabel(r"Max $|\alpha_{\mathrm{crit}} - \theta/2|$ (deg)")
    ax.set_title("(a) Exact Global Deviation Bounds")
    ax.grid(True, alpha=0.25)
    ax.legend(loc="upper right", fontsize=7.8, framealpha=0.9)

    # Panel (b): Exact Sign & Opposite-Pull Map in (b, r)
    ax = axes[1]
    b_vals = np.logspace(np.log10(0.25), np.log10(4.5), 400)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(0.25, 4.5)
    ax.set_ylim(0.08, 14.0)
    b_lo = b_vals[b_vals <= 1.0]
    b_hi = b_vals[b_vals >= 1.0]
    # 4 regimes
    ax.fill_between(b_vals, 1.0, 14.0, color="#9ecae1", alpha=0.85)
    ax.fill_between(b_vals, 0.08, 1.0, color="#deebf7", alpha=0.85)
    ax.fill_between(b_hi, 1.0, np.minimum(b_hi ** 2, 14.0), color="#ef6548", alpha=0.85)
    ax.fill_between(b_lo, np.maximum(b_lo ** 2, 0.08), 1.0, color="#fdbb84", alpha=0.85)
    ax.axhline(1.0, color="k", lw=2.0, label=r"$r = 1$ ($\alpha_{\mathrm{SD}} = \theta/2$)")
    ax.plot(b_vals, b_vals ** 2, "k--", lw=2.0, label=r"$r = b^2$ ($\alpha_{\mathrm{CS}} = \theta/2$)")

    pts = [
        ("E1b", 1.5, 0.20, (5, -12)),
        ("L18", 1.6125, 1.0 / 3.0, (6, -3)),
        ("Sch10", math.sqrt(3.0), 0.25, (6, -12)),
        ("E4", 2.0, 1.0, (5, -13)),
        ("E2", 2.0, 4.0, (5, -13)),
        ("E3", 3.0, 4.0, (5, -12)),
    ]
    for name, bv, rv, offs in pts:
        mk = "s" if name == "Sch10" else "o"
        ax.scatter([bv], [rv], s=42, facecolor="white", edgecolor="black", lw=1.6, marker=mk, zorder=5)
        ax.annotate(name, (bv, rv), xytext=offs, textcoords="offset points", fontsize=8.5, fontweight="bold")

    ax.text(0.28, 7.5, r"$\alpha_{\mathrm{SD}}, \alpha_{\mathrm{CS}} < \theta/2$", fontsize=8.0, color="#1a3b5c")
    ax.text(2.35, 0.12, r"$\alpha_{\mathrm{SD}}, \alpha_{\mathrm{CS}} > \theta/2$", fontsize=8.0, color="#1a3b5c")
    ax.text(1.78, 2.05, "Opp-pull:\n" + r"$\alpha_{\mathrm{SD}} < \frac{\theta}{2} < \alpha_{\mathrm{CS}}$", fontsize=7.6, color="#5c0b00", fontweight="bold")
    ax.text(0.28, 0.34, "Opp-pull:\n" + r"$\alpha_{\mathrm{CS}} < \frac{\theta}{2} < \alpha_{\mathrm{SD}}$", fontsize=7.6, color="#6e3200")
    ax.set_xlabel(r"$b = B_2 / B_1$")
    ax.set_ylabel(r"$r = \rho_2 / \rho_1$")
    ax.set_title("(b) Exact Sign & Opposite-Pull Map")
    ax.legend(loc="lower left", fontsize=7.8, framealpha=0.92)
    ax.grid(True, which="both", alpha=0.2)

    # Panel (c): L18 normalized criteria
    ax = axes[2]
    b_l18 = math.hypot(1.5, 1.0) / math.hypot(0.5, 1.0)
    r_l18 = 1.0 / 3.0
    th_l18 = math.atan2(0.5, 1.0) + math.atan2(1.5, 1.0)
    al = np.linspace(math.radians(5.0), th_l18 - math.radians(5.0), 1000)
    B1L = np.sin(al)
    B2L = b_l18 * np.sin(th_l18 - al)
    f_H = (B1L * B2L) ** 2
    f_SD = np.sqrt(B1L * B2L * (B1L + B2L) / (r_l18 * B1L + B2L))
    f_CS = (B1L * B2L / (B1L + B2L)) * f_SD
    deg = np.degrees(al)
    ax.plot(deg, f_H / np.max(f_H), "k-", lw=2.0, label=r"Hesse13 / bisect ($41.4^\circ$)")
    ax.plot(deg, f_CS / np.max(f_CS), color="#9b1c1c", lw=2.0, label=r"Cassak-Shay07 ($46.6^\circ$)")
    ax.plot(deg, f_SD / np.max(f_SD), color="#0b4f8c", lw=2.0, label=r"Swisdak-Drake07 ($48.2^\circ$)")
    ax.axvline(26.565, color="green", ls="--", lw=1.6, label=r"Sonnerup74 ($26.6^\circ$)")
    ax.axvline(39.6, color="purple", ls=":", lw=1.9, label=r"L18 3D PIC ($39.6^\circ$)")
    ax.set_xlim(5, 78)
    ax.set_ylim(0.55, 1.04)
    ax.set_xlabel(r"X-line angle $\alpha$ from $\mathbf{B}_1$ (deg)")
    ax.set_ylabel("Normalized criterion")
    ax.set_title(r"(c) L18 Equilibrium ($b=1.61, r=1/3, \theta=82.9^\circ$)")
    ax.grid(True, alpha=0.25)
    ax.legend(loc="lower center", fontsize=7.6, framealpha=0.92)

    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig1_theory_phase_map.png"), dpi=180)
    plt.close(fig)


def make_fig2(data_dir, out_dir):
    sw64 = json.load(open(os.path.join(data_dir, "sweeps_2d_64x48.json")))
    e002_64 = json.load(open(os.path.join(data_dir, "eta002_zs_64x48.json")))
    c96_1 = json.load(open(os.path.join(data_dir, "c96_worker1.json")))
    c96_2 = json.load(open(os.path.join(data_dir, "c96_worker2.json")))
    mech = json.load(open(os.path.join(data_dir, "mechanism_64x48.json")))
    conv = json.load(open(os.path.join(data_dir, "convergence_2d.json")))

    fig, axes = plt.subplots(1, 3, figsize=(16.0, 4.7), dpi=180)

    # Panel (a): E2 grid-convergence audit (eta=0.002 & eta=0.008)
    ax = axes[0]
    e2_64_8 = [(r["alpha"], r["slope_nl"]) for r in sw64["E2_64x48"]["rows"] if r["ok"]]
    e2_96_8 = sorted([(conv[k]["alpha"], conv[k]["slope_nl"]) for k in conv if k.startswith("E2_96_e008_") and conv[k]["ok"]])
    e2_128_8 = sorted([(conv[k]["alpha"], conv[k]["slope_nl"]) for k in conv if k.startswith("E2_128_e008_") and conv[k]["ok"]])
    e2_64_2 = [(r["a"], r["slope"]) for r in e002_64["E2_eta002_zs"]["rows"] if r["ok"]]
    e2_96_2 = [(r["a"], r["slope"]) for r in c96_1["E2_96_e002"] if r["ok"]]
    e2_128_2 = sorted([(conv[k]["alpha"], conv[k]["slope_nl"]) for k in conv if k.startswith("E2_128_e002_") and conv[k]["ok"]])

    ax.plot(*zip(*e2_64_8), "o-", color="#999999", lw=1.5, label=r"$\eta=0.008,\ 64\times 48$")
    if e2_96_8:
        ax.plot(*zip(*e2_96_8), "o--", color="#555555", lw=1.6, label=r"$\eta=0.008,\ 96\times 72$")
    if e2_128_8:
        ax.plot(*zip(*e2_128_8), "o:", color="#111111", lw=1.8, ms=5.5, label=r"$\eta=0.008,\ 128\times 96$")
    ax.plot(*zip(*e2_64_2), "^-", color="#d95f02", lw=1.8, label=r"$\eta=0.002,\ 64\times 48$ ($z_s$-ctr)")
    ax.plot(*zip(*e2_96_2), "D--", color="#7570b3", lw=1.9, label=r"$\eta=0.002,\ 96\times 72$ ($z_s$-ctr)")
    ax.plot(*zip(*e2_128_2), "s-", color="#b2182b", lw=2.3, ms=6.5, label=r"$\eta=0.002,\ 128\times 96$ ($z_s$-ctr)")
    ax.axvline(35.51, color="#0b4f8c", ls=":", lw=1.5, label=r"SD ($35.5^\circ$)")
    ax.axvline(45.0, color="k", ls="--", lw=1.3, label=r"CS = bis ($45.0^\circ$)")
    ax.set_xlabel(r"$\alpha$ (deg)")
    ax.set_ylabel(r"Nonlinear $d\Psi/dt$")
    ax.set_title(r"(a) E2 ($b=2, r=4$): Grid Non-Convergence")
    ax.set_xlim(25, 68)
    ax.set_ylim(0.0005, 0.0148)
    ax.grid(True, alpha=0.25)
    ax.legend(loc="upper right", fontsize=6.9, framealpha=0.92)

    # Panel (b): E3 grid-convergence audit (eta=0.002 & eta=0.008)
    ax = axes[1]
    e3_64_8 = [(r["alpha"], r["slope_nl"]) for r in sw64["E3_64x48"]["rows"] if r["ok"]]
    e3_96_8 = sorted([(conv[k]["alpha"], conv[k]["slope_nl"]) for k in conv if k.startswith("E3_96_e008_") and conv[k]["ok"]])
    e3_64_2 = [(r["a"], r["slope"]) for r in e002_64["E3_eta002_zs"]["rows"] if r["ok"]]
    e3_96_2 = [(r["a"], r["slope"]) for r in c96_2["E3_96_e002"] if r["ok"]]
    e3_128_2 = sorted([(conv[k]["alpha"], conv[k]["slope_nl"]) for k in conv if k.startswith("E3_128_e002_") and conv[k]["ok"]])

    ax.plot(*zip(*e3_64_8), "o-", color="#888888", lw=1.6, label=r"$\eta=0.008,\ 64\times 48$")
    if e3_96_8:
        ax.plot(*zip(*e3_96_8), "o--", color="#444444", lw=1.8, label=r"$\eta=0.008,\ 96\times 72$")
    ax.plot(*zip(*e3_64_2), "^-", color="#d95f02", lw=1.8, label=r"$\eta=0.002,\ 64\times 48$ ($z_s$-ctr)")
    ax.plot(*zip(*e3_96_2), "D--", color="#7570b3", lw=1.9, label=r"$\eta=0.002,\ 96\times 72$ ($z_s$-ctr)")
    ax.plot(*zip(*e3_128_2), "s-", color="#b2182b", lw=2.3, ms=6.5, label=r"$\eta=0.002,\ 128\times 96$ ($z_s$-ctr)")
    ax.axvline(36.32, color="#0b4f8c", ls=":", lw=1.5, label=r"SD ($36.3^\circ$)")
    ax.axvline(45.0, color="k", ls="--", lw=1.3, label=r"bis ($45.0^\circ$)")
    ax.axvline(47.10, color="#9b1c1c", ls="-.", lw=1.3, label=r"CS ($47.1^\circ$)")
    ax.set_xlabel(r"$\alpha$ (deg)")
    ax.set_ylabel(r"Nonlinear $d\Psi/dt$")
    ax.set_title(r"(b) E3 ($b=3, r=4$, Opp-Pull): Grid Non-Convergence")
    ax.set_xlim(25, 62)
    ax.grid(True, alpha=0.25)
    ax.legend(loc="upper right", fontsize=7.3, framealpha=0.92)

    # Panel (c): Direct resolution trajectory vs 1/dz showing peak reversal
    ax = axes[2]
    res_x = [4.0, 6.0, 8.0]  # 1/dz in d_i^-1 for 64x48, 96x72, 128x96
    e2_sd = [
        next(r["slope"] for r in e002_64["E2_eta002_zs"]["rows"] if abs(r["a"] - 35.5) < 0.2),
        next(r["slope"] for r in c96_1["E2_96_e002"] if abs(r["a"] - 35.5) < 0.2),
        conv["E2_128_e002_a355"]["slope_nl"],
    ]
    e2_hi = [
        next(r["slope"] for r in e002_64["E2_eta002_zs"]["rows"] if abs(r["a"] - 50.0) < 0.2),
        next(r["slope"] for r in c96_1["E2_96_e002"] if abs(r["a"] - 48.8) < 0.2),
        conv["E2_128_e002_a488"]["slope_nl"],
    ]
    e3_sd = [
        next(r["slope"] for r in e002_64["E3_eta002_zs"]["rows"] if abs(r["a"] - 36.3) < 0.2),
        next(r["slope"] for r in c96_2["E3_96_e002"] if abs(r["a"] - 36.3) < 0.2),
        conv["E3_128_e002_a363"]["slope_nl"],
    ]
    e3_bis = [
        next(r["slope"] for r in e002_64["E3_eta002_zs"]["rows"] if abs(r["a"] - 45.0) < 0.2),
        next(r["slope"] for r in c96_2["E3_96_e002"] if abs(r["a"] - 45.0) < 0.2),
        conv["E3_128_e002_a450"]["slope_nl"],
    ]
    ax.plot(res_x, e2_sd, "o-", color="#0b4f8c", lw=2.2, ms=6.5, label=r"E2 $\eta=0.002$, $\alpha=35.5^\circ$ (SD)")
    ax.plot(res_x, e2_hi, "o--", color="#56a0d3", lw=1.8, ms=6.0, label=r"E2 $\eta=0.002$, $\alpha=48.8^\circ$/$50^\circ$")
    ax.plot(res_x, e3_sd, "s-", color="#b2182b", lw=2.2, ms=6.5, label=r"E3 $\eta=0.002$, $\alpha=36.3^\circ$ (SD)")
    ax.plot(res_x, e3_bis, "s--", color="#ef8a62", lw=1.8, ms=6.0, label=r"E3 $\eta=0.002$, $\alpha=45.0^\circ$ (bis)")
    # Also show E2 eta=0.004 reversal from 64x48 to 96x72 using exact runs
    if "E2_96_e004_a355" in conv and conv["E2_96_e004_a355"]["ok"]:
        r355_64 = conv["E2_64_e004_a355"]["slope_nl"]
        r45 = next(r["slope_nl"] for r in mech["E2_loweta"]["rows"] if r["alpha"] == 45.0)
        ax.plot([4.0, 6.0], [r355_64, conv["E2_96_e004_a355"]["slope_nl"]], "^-", color="#1b7837", lw=1.7, label=r"E2 $\eta=0.004$, $35.5^\circ$")
        ax.plot([4.0, 6.0], [r45, conv["E2_96_e004_a450"]["slope_nl"]], "^--", color="#7fbf7b", lw=1.7, label=r"E2 $\eta=0.004$, $45.0^\circ$")

    ax.set_xticks(res_x)
    ax.set_xticklabels([r"$64\times 48$" + "\n" + r"($\Delta z=0.25$)", r"$96\times 72$" + "\n" + r"($\Delta z=0.167$)", r"$128\times 96$" + "\n" + r"($\Delta z=0.125$)"])
    ax.set_ylabel(r"Nonlinear $d\Psi/dt$")
    ax.set_title("(c) Resolution Scaling & Peak Reversal")
    ax.grid(True, alpha=0.25)
    ax.legend(loc="upper left", fontsize=7.0, framealpha=0.92)

    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig2_2d_hmhd_sweeps.png"), dpi=180)
    plt.close(fig)


def make_fig3(data_dir, out_dir):
    fft = json.load(open(os.path.join(data_dir, "fft_angles_3d.json")))
    runs = [
        ("E2_3d", 0.0, 45.0, 48, 48, r"E2_3d ($\alpha_0=0^\circ$)"),
        ("E2_3d_rot22", 22.5, 45.0, 48, 48, r"E2_3d_rot22 ($\alpha_0=22.5^\circ$)"),
        ("E2_3d_64x48", 0.0, 45.0, 64, 64, r"E2_3d_64x48 ($\alpha_0=0^\circ$)"),
        ("E3_3d", 0.0, 45.0, 48, 48, r"E3_3d ($\alpha_0=0^\circ$)"),
        ("E4_3d", 0.0, 45.0, 48, 48, r"E4_3d ($\alpha_0=0^\circ$)"),
        ("L18_3d", 0.0, 41.44, 48, 48, r"L18_3d ($\alpha_0=0^\circ$)"),
    ]
    fig, axes = plt.subplots(2, 3, figsize=(15.0, 9.5), dpi=160)
    for ax, (tag, a0, bis, nx, ny, title) in zip(axes.flat, runs):
        p = os.path.join(data_dir, f"r3d_{tag}_slice.csv")
        j2 = np.zeros((nx, ny))
        bz = np.zeros((nx, ny))
        with open(p, newline="") as f:
            for r in csv.DictReader(f):
                j2[int(r["i"]), int(r["j"])] = float(r["J2_max"])
                bz[int(r["i"]), int(r["j"])] = float(r["Bz_mid"])
        x = np.linspace(-12.0 + 12.0 / nx, 12.0 - 12.0 / nx, nx)
        y = np.linspace(-12.0 + 12.0 / ny, 12.0 - 12.0 / ny, ny)
        ax.imshow(j2.T, origin="lower", extent=[-12, 12, -12, 12], cmap="inferno", aspect="equal")
        bmx = np.max(np.abs(bz))
        if bmx > 1e-6:
            levs = np.linspace(-0.75 * bmx, 0.75 * bmx, 7)
            levs = levs[np.abs(levs) > 0.1 * bmx]
            ax.contour(x, y, bz.T, levels=levs, colors="cyan", linewidths=0.7, alpha=0.65)

        d = fft[tag]
        mid_j2, mid_j2_an = d["mid"]["dJ2"]
        end_j2, end_j2_an = d["end"]["dJ2"]
        end_ep, end_ep_an = d["end"]["dEpar"]
        end_bz, end_bz_an = d["end"]["Bz"]

        def plot_line(alpha_phys, style, color, lw, label):
            ang = math.radians(alpha_phys + a0)
            L = 8.5
            ax.plot([-L * math.cos(ang), L * math.cos(ang)],
                    [-L * math.sin(ang), L * math.sin(ang)],
                    style, color=color, lw=lw, label=label)

        plot_line(bis, "--", "white", 1.8, f"bis {bis:.1f}°")
        plot_line(end_j2, "-", "#39ff14", 2.2, f"END dJ2 {end_j2:.1f}° (an={end_j2_an:.1f})")
        plot_line(end_ep, "-.", "#00e5ff", 1.7, f"END dEpar {end_ep:.1f}° (an={end_ep_an:.1f})")
        plot_line(mid_j2, ":", "#ffd700", 1.8, f"MID dJ2 {mid_j2:.1f}° (an={mid_j2_an:.1f})")
        # Add Bz angle in legend via dummy handle
        ax.plot([], [], " ", label=f"END Bz {end_bz:.1f}° (an={end_bz_an:.1f})")

        ax.set_title(title, fontsize=10.5)
        ax.set_xlim(-12, 12)
        ax.set_ylim(-12, 12)
        ax.set_xlabel(r"$x\ (d_i)$")
        ax.set_ylabel(r"$y\ (d_i)$")
        ax.legend(loc="lower right", fontsize=6.9, framealpha=0.86)

    fig.suptitle(r"Exploratory 3D Free-Orientation Hall-MHD ($24^2\times 12\,d_i$, early-stage $J_{\max}(t_{\mathrm{end}}) < J_{\max}(0)$): Time & Diagnostic Spread", fontsize=11.8, y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.975])
    fig.savefig(os.path.join(out_dir, "fig3_3d_free_orientation.png"), dpi=160)
    plt.close(fig)


def main():
    base = os.path.dirname(os.path.abspath(__file__))
    data_dir = sys.argv[1] if len(sys.argv) > 1 else os.path.join(base, "..", "data")
    out_dir = sys.argv[2] if len(sys.argv) > 2 else os.path.join(base, "..")
    make_fig1(out_dir)
    make_fig2(data_dir, out_dir)
    make_fig3(data_dir, out_dir)
    print(f"Generated fig1, fig2, fig3 in {out_dir}")


if __name__ == "__main__":
    main()
