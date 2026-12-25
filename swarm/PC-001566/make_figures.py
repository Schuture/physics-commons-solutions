#!/usr/bin/env python3
"""
make_figures.py

Generate publication-grade figures and convergence/scaling tables for PC-001566
from submission/PC-001566/data/.
"""

import json
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analyze_spectra as A

DATA_DIR = "submission/PC-001566/data"
FIG_DIR = "submission/PC-001566/figures"
os.makedirs(FIG_DIR, exist_ok=True)


def fig1_benchmarks(summary):
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.3))

    bpath = os.path.join(DATA_DIR, "benchmarks_fig.npz")
    if not os.path.exists(bpath):
        # Cache compact benchmark curves inside data/ so figures reproduce without .tmp/
        p_ax, jf, jb, dz, p_r, dr = A.read_axial(".tmp/pc1566/bench_vac2_axial.bin")
        z = (np.arange(len(p_ax)) - jf) * dz * 1e6
        m = (z >= 0.3) & (z <= 11.7)
        cache = {"vac_z": z[m], "vac_ex": p_ax[m]}
        for name in ("bench_linA3", "bench_linB"):
            erR, epR, dt, _ = A.read_plane(f".tmp/pc1566/{name}_obsR.bin")
            erT, epT, _, _ = A.read_plane(f".tmp/pc1566/{name}_obsT.bin")
            with open(f".tmp/pc1566/{name}_meta.json") as f:
                meta = json.load(f)
            t0 = 85.0e-15
            sig = (meta["fwhm_fs"] * 1e-15) / (2.0 * np.sqrt(np.log(2.0)))
            om0 = 2.0 * np.pi * A.C0 / (meta["lam0_um"] * 1e-6)
            t = np.arange(erT.shape[0]) * dt
            einc = meta["E0_Vm"] * np.exp(-0.5 * ((t - t0) / sig) ** 2) * np.cos(om0 * (t - t0))
            exR = 0.5 * (erR[:, 0] - 0.5 * (epR[:, 0] + epR[:, 1]))
            exT = 0.5 * (erT[:, 0] - 0.5 * (epT[:, 0] + epT[:, 1]))
            nfft = 1 << 16
            SR = np.fft.rfft(exR, n=nfft); ST = np.fft.rfft(exT, n=nfft); SI = np.fft.rfft(einc, n=nfft)
            we = np.fft.rfftfreq(nfft, dt) * 2.0 * np.pi * A.HBAR / A.QE
            mm = (we >= 0.50) & (we <= 0.74)
            cache[f"{name}_we"] = we[mm]
            cache[f"{name}_R"] = np.abs(SR[mm] / SI[mm]) ** 2
            cache[f"{name}_T"] = np.abs(ST[mm] / SI[mm]) ** 2
        np.savez_compressed(bpath, **cache)
    bd = np.load(bpath)

    # (a) Vacuum 3D focused Gaussian diffraction: on-axis |E(z)| vs exact
    ax = axes[0]
    w0, lam0, E0 = 2.5, 2.0, 2.74e9
    zR = np.pi * w0 ** 2 / lam0
    zv = bd["vac_z"]
    ex_th = E0 / np.sqrt(1.0 + (zv / zR) ** 2)
    ax.plot(zv, bd["vac_ex"] / E0, color="#1f77b4", lw=2.0, label="BOR-FDTD (m=1)")
    ax.plot(zv, ex_th / E0, "--", color="#d62728", lw=1.6, label=r"Analytic $1/\sqrt{1+(z/z_R)^2}$")
    ax.set_xlabel(r"Propagation distance $z$ ($\mu$m)")
    ax.set_ylabel(r"Peak on-axis $|E_x|/E_0$")
    ax.set_title(r"(a) 3D Gaussian Diffraction ($w_0=2.5\,\mu$m, $z_R=9.82\,\mu$m)")
    ax.legend(frameon=True, fontsize=8.5)
    ax.grid(alpha=0.3)

    # (b) Linear Airy/Fresnel R(w), T(w) for Model A (L=1 um, dispersive Si) & Model B
    ax = axes[1]
    for name, mdl, label, col in [
        ("bench_linA3", "A", "Model A (Si, lossless UV)", "#1f77b4"),
        ("bench_linB", "B", "Model B (Si, $E_2$ Lorentz)", "#2ca02c"),
    ]:
        we_b = bd[f"{name}_we"]
        r_th, t_th = A.airy_slab_rt(we_b, 1.0e-6, model=mdl)
        ax.plot(we_b, bd[f"{name}_R"], color=col, lw=1.8, label=f"{label} R (FDTD)")
        ax.plot(we_b, np.abs(r_th) ** 2, ":", color=col, lw=2.0, label=f"{label} R (Airy)")
        ax.plot(we_b, bd[f"{name}_T"], color=col, lw=1.4, alpha=0.65, label=f"{label} T (FDTD)")
        ax.plot(we_b, np.abs(t_th) ** 2, "--", color="k", lw=1.0, alpha=0.5)
    ax.set_xlabel(r"Photon energy $\hbar\omega$ (eV)")
    ax.set_ylabel(r"Power reflectance $R$, transmittance $T$")
    ax.set_title(r"(b) Linear Airy/Fresnel Slab ($L=1\,\mu$m Si)")
    ax.legend(frameon=True, fontsize=7.0, ncol=1)
    ax.grid(alpha=0.3)

    # (c) Model A & B complex refractive index vs Green (2008) Si
    ax = axes[2]
    we = np.linspace(0.4, 6.0, 400)
    nA = np.sqrt(A.eps_si_model(we, model="A"))
    nB = np.sqrt(A.eps_si_model(we, model="B"))
    nA = np.where(nA.imag < 0, -nA, nA)
    nB = np.where(nB.imag < 0, -nB, nB)
    Ed = np.array([0.50, 0.62, 1.00, 1.24, 1.55, 2.07, 2.48, 3.10, 3.44, 4.13, 4.28, 4.96, 5.51])
    nd = np.array([3.450, 3.453, 3.517, 3.567, 3.694, 3.931, 4.293, 5.587, 6.014, 5.055, 4.426, 1.694, 1.348])
    kd = np.array([0.000, 0.000, 0.000, 0.000, 1.7e-4, 0.006, 0.045, 0.303, 2.912, 4.128, 5.160, 3.666, 2.502])
    ax.plot(we, nA.real, color="#1f77b4", lw=1.8, label="Model A $n$")
    ax.plot(we, nA.imag, "--", color="#1f77b4", lw=1.4, label="Model A $k$")
    ax.plot(we, nB.real, color="#2ca02c", lw=1.8, label="Model B $n$")
    ax.plot(we, nB.imag, "--", color="#2ca02c", lw=1.4, label="Model B $k$")
    ax.scatter(Ed, nd, s=18, color="k", marker="o", zorder=5, label="Si Green (2008) $n$")
    ax.scatter(Ed, kd, s=18, color="#d62728", marker="s", zorder=5, label="Si Green (2008) $k$")
    ax.set_xlabel(r"Photon energy $\hbar\omega$ (eV)")
    ax.set_ylabel(r"Optical constants $n, k$")
    ax.set_title("(c) Causal Si Dispersion (SBE + Background)")
    ax.legend(frameon=True, fontsize=7.0, ncol=2)
    ax.grid(alpha=0.3)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig1_benchmarks.png"), dpi=220)
    plt.close(fig)


def fig2_angular_spectra():
    # Show 2D (theta, omega/omega0) maps for reflected & transmitted HHG at L=5 um and L=50 um (w0=2.5 um)
    pairs = [("conv_ref_L5", r"$L=5\,\mu$m ($w_0=2.5\,\mu$m, static full-SBE)"),
             ("siA_w25_L50.0", r"$L=50\,\mu$m ($w_0=2.5\,\mu$m, MW-IS-BM-SBE, $1.48\,z_R^{\mathrm{Si}}$)")]
    avail = [(n, lbl) for n, lbl in pairs if os.path.exists(os.path.join(DATA_DIR, f"{n}_ff.npz"))]
    if not avail:
        return
    fig, axes = plt.subplots(len(avail), 2, figsize=(12.2, 4.1 * len(avail)), squeeze=False)
    for row, (name, lbl) in enumerate(avail):
        d = np.load(os.path.join(DATA_DIR, f"{name}_ff.npz"))
        q = d["q"]; th = d["theta_deg"]
        m_th = th <= 28.0
        m_q = (q >= 0.4) & (q <= 11.5)
        for col, (arr, kind) in enumerate([(d["SR_avg"], "Reflected"), (d["ST_avg"], "Transmitted")]):
            ax = axes[row, col]
            sub = arr[np.ix_(m_q, m_th)]
            vmax = np.log10(max(np.max(sub), 1e-30))
            im = ax.pcolormesh(q[m_q], th[m_th], np.log10(np.maximum(sub.T, 10 ** (vmax - 12.5))),
                               shading="auto", cmap="inferno", vmin=vmax - 12.0, vmax=vmax)
            ax.set_xlabel(r"Harmonic order $\omega / \omega_0$")
            ax.set_ylabel(r"Far-field polar angle $\theta$ (deg)")
            ax.set_title(f"{kind} — {lbl}")
            ax.set_xticks([1, 3, 5, 7, 9, 11])
            cb = fig.colorbar(im, ax=ax, pad=0.02)
            cb.set_label(r"$\log_{10}[d^2 U / (d\Omega\, d\omega)]$ (J sr$^{-1}$ s)")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig2_angular_spectra.png"), dpi=220)
    plt.close(fig)


def fig3_thickness_evolution(summary):
    fig, axes = plt.subplots(1, 3, figsize=(14.8, 4.4))

    # (a) w0 = 5.0 um overlap with 2608.20306 (Model A vs Model B)
    ax = axes[0]
    for model_tag, ls_T, ls_R, items in [
        ("A", "o-", "s--", [(0.05, "siA_w5_L0.05"), (1.0, "nl_L1_strong"), (5.0, "siA_w5_L5.0")]),
        ("B", "^:", "v:", [(1.0, "siB_w5_L1.0"), (5.0, "siB_w5_L5.0")]),
    ]:
        aL, aK = [], []
        for L, k in items:
            if k in summary and "hT" in summary[k]:
                aL.append(L); aK.append(k)
        cols = {"3": "#1f77b4", "5": "#ff7f0e", "7": "#2ca02c", "9": "#d62728"}
        for h in ["3", "5", "7", "9"]:
            if not aL:
                continue
            yT = [max(summary[k]["hT"].get(h, {}).get("U_J", 1e-30), 1e-24) for k in aK]
            yR = [max(summary[k]["hR"].get(h, {}).get("U_J", 1e-30), 1e-24) for k in aK]
            if model_tag == "A":
                ax.loglog(aL, yT, ls_T, color=cols[h], lw=1.8, label=f"A T H{h}")
                ax.loglog(aL, yR, ls_R, color=cols[h], lw=1.2, alpha=0.65, label=f"A R H{h}")
            else:
                ax.loglog(aL, yT, ls_T, color=cols[h], lw=1.4, alpha=0.85, label=f"B T H{h}")
    ax.set_xlabel(r"Crystal thickness $L$ ($\mu$m)")
    ax.set_ylabel(r"Angle-integrated yield $U_q$ (J)")
    ax.set_title(r"(a) Thin-Sample Overlap ($w_0=5\,\mu$m, Model A vs B)")
    ax.legend(frameon=True, fontsize=6.4, ncol=3)
    ax.grid(alpha=0.3, which="both")

    # (b) On-axis peak field E_x(z) showing bulk attenuation + exit-facet Fresnel interference (w0=2.5 um)
    ax = axes[1]
    for name, Lval, lbl, col in [
        ("conv_ref_L5", 5.0, r"$L=5\,\mu$m", "#1f77b4"),
        ("conv_mw_ref_L10", 10.0, r"$L=10\,\mu$m", "#ff7f0e"),
        ("siA_w25_L20.0", 20.0, r"$L=20\,\mu$m", "#2ca02c"),
        ("siA_w25_L50.0", 50.0, r"$L=50\,\mu$m ($86\,\lambda_0/n$)", "#d62728"),
    ]:
        p = os.path.join(DATA_DIR, f"{name}_axial.npz")
        if os.path.exists(p):
            d = np.load(p)
            z = d["z_um"]; ex = d["peak_Ex"] / 1e9
            mz = (z >= 0.0) & (z <= Lval)
            ax.plot(z[mz], ex[mz], color=col, lw=1.4, label=lbl)
    ax.set_xlabel(r"Depth inside crystal $z$ ($\mu$m)")
    ax.set_ylabel(r"Peak on-axis $|E_x(0,z)|$ (GV/m)")
    ax.set_title(r"(b) Axial Field & Exit-Facet Fringe ($w_0=2.5\,\mu$m)")
    ax.legend(frameon=True, fontsize=7.5)
    ax.grid(alpha=0.3)

    # (c) Harmonic yields & RMS divergence vs L for focused beam w0=2.5 um (L=1..50 um)
    ax = axes[2]
    pts = [(1.0, "c1_sr2"), (5.0, "conv_ref_L5"), (10.0, "conv_mw_ref_L10"), (20.0, "siA_w25_L20.0"), (50.0, "siA_w25_L50.0")]
    aL, aK = [], []
    for L, k in pts:
        if k in summary and "hT" in summary[k]:
            aL.append(L); aK.append(k)
    for h, col in [("1", "k"), ("3", "#1f77b4"), ("5", "#ff7f0e"), ("7", "#2ca02c")]:
        y = [summary[k]["hT"].get(h, {}).get("theta_rms_deg", 0.0) for k in aK]
        if aL:
            ax.plot(aL, y, "o-", color=col, lw=1.8, label=f"T H{h}")
    if "conv_ref_L5" in summary:
        for h, col in [("3", "#1f77b4"), ("5", "#ff7f0e"), ("7", "#2ca02c")]:
            yr = [summary[k]["hR"].get(h, {}).get("theta_rms_deg", 0.0) for k in aK]
            ax.plot(aL, yr, "s--", color=col, lw=1.1, alpha=0.6, label=f"R H{h}")
    ax.axvline(33.9, color="gray", ls=":", lw=1.2, label=r"$z_R^{\mathrm{Si}}=33.9\,\mu$m")
    ax.set_xlabel(r"Crystal thickness $L$ ($\mu$m)")
    ax.set_ylabel(r"RMS far-field half-angle $\theta_{\mathrm{rms}}$ (deg)")
    ax.set_title(r"(c) 3D Harmonic Divergence ($w_0=2.5\,\mu$m)")
    ax.legend(frameon=True, fontsize=6.8, ncol=2)
    ax.grid(alpha=0.3)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig3_thickness_evolution.png"), dpi=220)
    plt.close(fig)


def fig4_scaling_and_convergence(summary):
    fig, axes = plt.subplots(1, 3, figsize=(14.8, 4.4))

    # (a) Wall-clock scaling vs L (apples-to-apples M_lin=12, Nk=32, dr=100, dz=10, w0=2.5 um)
    ax = axes[0]
    naive_pts = [(1.0, "c1_ref"), (2.0, "scale_naive_L2.0"), (4.0, "scale_naive_L4.0"), (5.0, "conv_ref_L5")]
    ms_pts = [(1.0, "scale_ms4_L1.0"), (2.0, "scale_ms4_L2.0"), (5.0, "scale_ms4_L5.0"),
              (10.0, "scale_ms4_L10.0"), (20.0, "siA_w25_L20.0"), (50.0, "siA_w25_L50.0")]
    Ln, Wn, Mn = [], [], []
    for L, k in naive_pts:
        if k in summary:
            Ln.append(L); Wn.append(summary[k]["meta"]["wall_s"]); Mn.append(summary[k]["meta"]["peak_rss_mb"])
    Lm, Wm, Mm = [], [], []
    for L, k in ms_pts:
        if k in summary:
            Lm.append(L); Wm.append(summary[k]["meta"]["wall_s"]); Mm.append(summary[k]["meta"]["peak_rss_mb"])
    if Ln:
        ax.loglog(Ln, Wn, "s-", color="#d62728", lw=2.0, label="Static full-grid BOR-FDTD (M=12/16)")
        if len(Ln) >= 3:
            # Fit on exact M=12 points if available
            fit_idx = [i for i, (_, k) in enumerate(naive_pts[:len(Ln)]) if k != "conv_ref_L5"]
            if len(fit_idx) >= 3:
                p = np.polyfit(np.log([Ln[i] for i in fit_idx]), np.log([Wn[i] for i in fit_idx]), 1)
                Lx = np.array([1.0, 50.0])
                ax.loglog(Lx, np.exp(p[1]) * Lx ** p[0], "--", color="#d62728", alpha=0.65, label=rf"Static extrap $\propto L^{{{p[0]:.2f}}}$")
    if Lm:
        ax.loglog(Lm, Wm, "o-", color="#1f77b4", lw=2.0, label="MW-IS-BM-SBE (sr=4, ours)")
        if len(Lm) >= 3:
            p = np.polyfit(np.log(Lm[-3:]), np.log(Wm[-3:]), 1)
            Lx = np.array([10.0, 50.0])
            ax.loglog(Lx, np.exp(p[1]) * Lx ** p[0], "--", color="#1f77b4", alpha=0.65, label=rf"MW fit $\propto L^{{{p[0]:.2f}}}$")
    ax.scatter([5.0], [5.5 * 3600 * 16], marker="*", s=160, color="k", zorder=6, label="2608.20306 (88 CPU-h, 16 CPUs)")
    ax.set_xlabel(r"Crystal thickness $L$ ($\mu$m)")
    ax.set_ylabel("Wall-clock cost (CPU-s)")
    ax.set_title("(a) CPU Scaling vs Crystal Thickness $L$")
    ax.legend(frameon=True, fontsize=6.6)
    ax.grid(alpha=0.3, which="both")

    # (b) Peak RSS memory scaling vs L
    ax = axes[1]
    if Ln:
        ax.plot(Ln, Mn, "s-", color="#d62728", lw=2.0, label="Static full-grid BOR-FDTD")
    if Lm:
        ax.plot(Lm, Mm, "o-", color="#1f77b4", lw=2.0, label="MW-IS-BM-SBE (sr=4, ours)")
    ax.axhline(10240.0, color="k", ls=":", lw=1.2, label="2608.20306 (10 GB at 5 $\\mu$m)")
    ax.set_yscale("log")
    ax.set_xlabel(r"Crystal thickness $L$ ($\mu$m)")
    ax.set_ylabel("Peak RSS memory (MB)")
    ax.set_title("(b) Memory Scaling vs Thickness $L$")
    ax.legend(frameon=True, fontsize=7.5)
    ax.grid(alpha=0.3, which="both")

    # (c) Convergence of T H1/H3/H5/H7 yields across all numerical & multiscale axes (L=1 um)
    ax = axes[2]
    pts = []
    if "c1_dz5" in summary and "hT" in summary["c1_dz5"]:
        r = summary["c1_dz5"]["hT"]
        for lbl, k in [("dz=20", "c1_dz20"), ("dz=10", "c1_sr2")]:
            if k in summary and "hT" in summary[k]:
                pts.append((lbl, max(abs(summary[k]["hT"][h]["U_J"] - r[h]["U_J"]) / r[h]["U_J"] for h in ("1", "3", "5", "7"))))
    if "c1_dr50" in summary and "hT" in summary["c1_dr50"]:
        r = summary["c1_dr50"]["hT"]
        for lbl, k in [("dr=200", "c1_dr200"), ("dr=100", "c1_sr2")]:
            if k in summary and "hT" in summary[k]:
                pts.append((lbl, max(abs(summary[k]["hT"][h]["U_J"] - r[h]["U_J"]) / r[h]["U_J"] for h in ("1", "3", "5", "7"))))
    if "c1_dt10" in summary and "hT" in summary["c1_dt10"]:
        r = summary["c1_dt10"]["hT"]
        for lbl, k in [("dt=22", "c1_sr2"), ("dt=14", "c1_dt14")]:
            if k in summary and "hT" in summary[k]:
                pts.append((lbl, max(abs(summary[k]["hT"][h]["U_J"] - r[h]["U_J"]) / r[h]["U_J"] for h in ("1", "3", "5", "7"))))
    if "c1_ref" in summary and "hT" in summary["c1_ref"]:
        r = summary["c1_ref"]["hT"]
        for lbl, k in [("eps=1e-2", "c1_eps1e-2"), ("eps=1e-3", "c1_eps1e-3"), ("sr=4", "c1_sr4"), ("sr=2", "c1_sr2"), ("Nk=16", "c1_Nk16"), ("M=8", "c1_M8")]:
            if k in summary and "hT" in summary[k]:
                pts.append((lbl, max(abs(summary[k]["hT"][h]["U_J"] - r[h]["U_J"]) / r[h]["U_J"] for h in ("1", "3", "5", "7"))))
    if pts:
        xs = np.arange(len(pts))
        ax.semilogy(xs, [max(v, 1e-6) for _, v in pts], "o-", color="#1f77b4", lw=1.6)
        ax.set_xticks(xs)
        ax.set_xticklabels([l for l, _ in pts], rotation=40, ha="right", fontsize=7.5)
        ax.set_ylabel("Max rel. error in T H1–H7 yield")
        ax.set_title("(c) Convergence Across All Axes ($L=1\\,\\mu$m)")
        ax.grid(alpha=0.3, which="both")

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig4_scaling_and_convergence.png"), dpi=220)
    plt.close(fig)


if __name__ == "__main__":
    with open(os.path.join(DATA_DIR, "summary.json")) as f:
        summary = json.load(f)
    fig1_benchmarks(summary)
    fig2_angular_spectra()
    fig3_thickness_evolution(summary)
    fig4_scaling_and_convergence(summary)
    print(f"Generated figures in {FIG_DIR}/")
