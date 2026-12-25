#!/usr/bin/env python3
"""Generate fixed-scale crossing scan JSON (exact, zero hardcoded values) and
two publication-grade diagnostic figures for PC-011666."""
import json
import math
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).parent))
import fit_cty3 as fc


def main():
    data_dir = Path("submission/PC-011666/data")
    out_dir = Path("submission/PC-011666")
    weinz = json.loads((data_dir / "weinzierl_nnlo.json").read_text())
    zeta = json.loads((data_dir / "zeta_and_scale.json").read_text())
    hep = json.loads((data_dir / "hepdata_cty3.json").read_text())
    res = json.loads((data_dir / "fit_results.json").read_text())

    th = fc.TheoryTable(weinz, zeta)
    peaks = fc.fit_peak_powerlaws(hep)
    ds_all = fc.select_dataset(hep, th, peaks, C_ll=2.0, cov_mode="block_MO")
    ds_C = fc.select_dataset(hep, th, peaks, C_ll=2.0, obs_set=("C",), cov_mode="block_MO")
    ds_T = fc.select_dataset(hep, th, peaks, C_ll=2.0, obs_set=("T",), cov_mode="block_MO")
    ds_Y = fc.select_dataset(hep, th, peaks, C_ll=2.0, obs_set=("y3",), cov_mode="block_MO")
    ds_CT = fc.select_dataset(hep, th, peaks, C_ll=2.0, obs_set=("C", "T"), cov_mode="block_MO")

    # 1. Fixed-scale crossing scan across x_R = mu_R / Q
    if "--plots-only" in sys.argv and (data_dir / "crossing_scan.json").exists():
        cached = json.loads((data_dir / "crossing_scan.json").read_text())
        scan = cached["scan"]
    else:
        xrs = [0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.50, 0.75, 1.00, 1.50, 2.00]
        scan = []
        for xR in xrs:
            r1 = fc.run_fit(ds_all, th, {"C": 0, "T": 0, "y3": 0}, scale_mode="fixed", scale_fac=xR)
            r2 = fc.run_fit(ds_all, th, {"C": 0, "T": 0, "y3": 1}, scale_mode="fixed", scale_fac=xR,
                            init_x=[r1["alpha_s"], r1["alpha0"][0], r1["alpha0"][0]])
            r3 = fc.run_fit(ds_all, th, {"C": 0, "T": 1, "y3": 2}, scale_mode="fixed", scale_fac=xR,
                            init_x=[r2["alpha_s"], r2["alpha0"][0], r2["alpha0"][0], r2["alpha0"][1]])
            scan.append({
                "xR": xR,
                "as_1NP": r1["alpha_s"], "a0_1NP": r1["alpha0"][0], "chi2_1NP": r1["chi2"],
                "as_2NP": r2["alpha_s"], "a0_CT": r2["alpha0"][0], "a0_y3": r2["alpha0"][1],
                "a0_CT_err": r2["alpha0_err"][0], "a0_y3_err": r2["alpha0_err"][1], "chi2_2NP": r2["chi2"],
                "as_3NP": r3["alpha_s"], "a0_C": r3["alpha0"][0], "a0_T": r3["alpha0"][1],
                "a0_y3_3": r3["alpha0"][2], "chi2_3NP": r3["chi2"],
                "dchi2_12": r1["chi2"] - r2["chi2"],
                "dchi2_23": r2["chi2"] - r3["chi2"],
            })

        # Fixed Q/4, Q/2, Q singles + CT budget
        fq_budget = {}
        for nm, ds, grp in [("C", ds_C, {"C": 0}), ("T", ds_T, {"T": 0}), ("y3", ds_Y, {"y3": 0}),
                            ("CT_1NP", ds_CT, {"C": 0, "T": 0}), ("CT_2NP", ds_CT, {"C": 0, "T": 1})]:
            row = {}
            for xR in (0.25, 0.5, 1.0):
                rr = fc.run_fit(ds, th, grp, scale_mode="fixed", scale_fac=xR)
                row[str(xR)] = {"alpha_s": rr["alpha_s"], "err": rr["alpha_s_err"],
                                "alpha0": rr["alpha0"], "chi2_dof": rr["chi2_dof"]}
            c0, e = row["0.5"]["alpha_s"], row["0.5"]["err"]
            sdn, sup = row["0.25"]["alpha_s"] - c0, row["1.0"]["alpha_s"] - c0
            half = 0.5 * (max(sdn, sup, 0.0) - min(sdn, sup, 0.0))
            row["half_scale"] = half
            row["quad_exp_scale"] = math.hypot(e, half)
            fq_budget[nm] = row

        (data_dir / "crossing_scan.json").write_text(json.dumps({"scan": scan, "fixed_Q_half_singles": fq_budget}, indent=2))

    # 2. Figure 1: Fixed-scale crossing + dynamical-scale overlay (3 panels)
    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.25})
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.4))
    xs = np.array([s["xR"] for s in scan])

    # Dynamic-scale effective x_R = mu_R(y3 ~ 0.05) / Q for visual reference only (labeled explicitly)
    dyn_pts = [
        (r"$\mu_0/2$", 0.068, res["scale_var"]["mu0_x0.5"]),
        (r"$\mu_0$",   0.136, res["primary"]),
        (r"$2\mu_0$",  0.272, res["scale_var"]["mu0_x2.0"]),
    ]

    ax = axes[0]
    ax.errorbar(xs, [s["a0_CT"] for s in scan], yerr=[s["a0_CT_err"] for s in scan],
                fmt="-o", color="#1f77b4", lw=2, ms=4.5, label=r"Fixed $\mu_R$: $\alpha_0^{CT}$ (2-NP)")
    ax.errorbar(xs, [s["a0_y3"] for s in scan], yerr=[s["a0_y3_err"] for s in scan],
                fmt="-s", color="#d62728", lw=2, ms=4.5, label=r"Fixed $\mu_R$: $\alpha_0^{y_3}$ (2-NP)")
    ax.plot(xs, [s["a0_C"] for s in scan], ":", color="#2ca02c", lw=1.4, label=r"$\alpha_0^C$ (3-NP)")
    ax.plot(xs, [s["a0_T"] for s in scan], "--", color="#9467bd", lw=1.4, label=r"$\alpha_0^T$ (3-NP)")
    for lbl, x_eff, blk in dyn_pts:
        ax.plot(x_eff, blk["CTy3_2NP_CT_y3"]["alpha0"][0], "^", color="#1f77b4", ms=8, mec="k", mew=0.6)
        ax.plot(x_eff, blk["CTy3_2NP_CT_y3"]["alpha0"][1], "v", color="#d62728", ms=8, mec="k", mew=0.6)
        ax.annotate(lbl, (x_eff, blk["CTy3_2NP_CT_y3"]["alpha0"][1] - 0.095),
                    ha="center", fontsize=7.5, color="#555555")
    ax.axvline(0.34, color="gray", ls="--", lw=1.0, alpha=0.8)
    ax.text(0.36, 0.88, r"$x_R^* \approx 0.34$", fontsize=8.5, color="#444444")
    ax.set_xscale("log")
    ax.set_xticks([0.1, 0.2, 0.35, 0.5, 1.0, 2.0])
    ax.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax.set_xlim(0.055, 2.2)
    ax.set_ylim(-0.20, 1.00)
    ax.set_xlabel(r"$x_R = \mu_R / Q$ (triangles: dyn $\mu_R$ at $\langle \mu_R/Q\rangle_{y_3}$)")
    ax.set_ylabel(r"Fitted $\alpha_0(2\;\mathrm{GeV})$")
    ax.set_title(r"(a) $\alpha_0^{CT}$ vs $\alpha_0^{y_3}$ Crossing")
    ax.legend(fontsize=7.8, loc="lower right")

    ax = axes[1]
    ax.plot(xs, [s["as_1NP"] for s in scan], "-o", color="#444444", lw=2, ms=4.5, label="Fixed: 1-NP")
    ax.plot(xs, [s["as_2NP"] for s in scan], "-s", color="#d62728", lw=2, ms=4.5, label="Fixed: 2-NP {CT,$y_3$}")
    ax.plot(xs, [s["as_3NP"] for s in scan], "--^", color="#2ca02c", lw=1.5, ms=4, label="Fixed: 3-NP {C,T,$y_3$}")
    ax.axhspan(0.1180 - 0.0009, 0.1180 + 0.0009, color="gold", alpha=0.22, label=r"PDG avg $0.1180\pm0.0009$")
    for lbl, x_eff, blk in dyn_pts:
        ax.plot(x_eff, blk["CTy3_1NP"]["alpha_s"], "o", color="#444444", ms=7, mec="k", mew=0.6)
        ax.plot(x_eff, blk["CTy3_2NP_CT_y3"]["alpha_s"], "v", color="#d62728", ms=7.5, mec="k", mew=0.6)
    ax.axvline(0.34, color="gray", ls="--", lw=1.0, alpha=0.8)
    ax.set_xscale("log")
    ax.set_xticks([0.1, 0.2, 0.35, 0.5, 1.0, 2.0])
    ax.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax.set_xlim(0.055, 2.2)
    ax.set_ylim(0.108, 0.128)
    ax.set_xlabel(r"$x_R = \mu_R / Q$")
    ax.set_ylabel(r"$\alpha_s(M_Z)$")
    ax.set_title(r"(b) $\alpha_s(M_Z)$ Shift & Scale Slope")
    ax.legend(fontsize=7.8, loc="upper left")

    ax = axes[2]
    ax.plot(xs, [s["dchi2_12"] for s in scan], "-s", color="#d62728", lw=2, ms=4.5, label=r"$\Delta\chi^2$ (1-NP $\to$ 2-NP)")
    ax.plot(xs, [s["dchi2_23"] for s in scan], "-^", color="#2ca02c", lw=2, ms=4.5, label=r"$\Delta\chi^2$ (2-NP $\to$ 3-NP)")
    for lbl, x_eff, blk in dyn_pts:
        dc12 = blk["CTy3_1NP"]["chi2"] - blk["CTy3_2NP_CT_y3"]["chi2"]
        dc23 = blk["CTy3_2NP_CT_y3"]["chi2"] - blk["CTy3_3NP"]["chi2"]
        ax.plot(x_eff, max(dc12, 0.2), "v", color="#d62728", ms=7.5, mec="k", mew=0.6)
        ax.plot(x_eff, max(dc23, 0.2), "^", color="#2ca02c", ms=7, mec="k", mew=0.6)
    ax.axhline(9.0, color="gray", ls=":", lw=1.0, label=r"$3\sigma$ ($\Delta\chi^2=9$)")
    ax.set_yscale("log")
    ax.set_xscale("log")
    ax.set_xticks([0.1, 0.2, 0.35, 0.5, 1.0, 2.0])
    ax.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax.set_xlim(0.055, 2.2)
    ax.set_ylim(0.15, 600)
    ax.set_xlabel(r"$x_R = \mu_R / Q$")
    ax.set_ylabel(r"$\Delta\chi^2$ (Wilks LR, $\Delta\mathrm{dof}=1$)")
    ax.set_title(r"(c) Universality Rejection Strength")
    ax.legend(fontsize=7.8, loc="upper right")

    fig.tight_layout()
    p1 = out_dir / "fig_alpha0_scale_crossing.png"
    fig.savefig(p1, dpi=160)
    plt.close(fig)

    # 3. Figure 2: (alpha_s, alpha_0) Delta chi2 = 1, 4 contours for dyn mu_0 vs fixed Q/2
    as_g = np.array(res["contours"]["as_grid"])
    a0_g = np.array(res["contours"]["a0_grid"])
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.7), sharey=True)
    styles = [
        ("C", "#1f77b4", "C-parameter"),
        ("T", "#2ca02c", r"Thrust $\tau=1-T$"),
        ("y3", "#d62728", r"Durham $y_3$"),
        ("CTy3_1NP", "#111111", r"CTy3 (1-NP)"),
    ]
    for ax, key, title in [
        (axes[0], "dyn_mu0", r"Dynamical scale $\mu_R = \mu_0 = \langle k_t \rangle(v)$"),
        (axes[1], "fixed_Q_half", r"Fixed scale $\mu_R = Q/2$"),
    ]:
        blk = res["contours"][key]
        handles = []
        for nm, col, lbl in styles:
            Z = np.array(blk[nm])
            Zmin = np.min(Z)
            dZ = Z - Zmin
            ax.contour(as_g, a0_g, dZ.T, levels=[1.0], colors=[col], linewidths=2.0)
            ax.contour(as_g, a0_g, dZ.T, levels=[4.0], colors=[col], linewidths=1.1, linestyles="--")
            # Mark exact fitted optimum from JSON
            fit_src = res["primary"][nm] if key == "dyn_mu0" else res["scale_var"]["fixed_Q_x0.5"][nm]
            ax.plot(fit_src["alpha_s"], fit_src["alpha0"][0], "o", color=col, ms=4.5)
            handles.append(plt.Line2D([0], [0], color=col, lw=2.0, label=lbl))
        # Also mark 2-NP and 3-NP alpha_s vertical lines
        src2 = res["primary"]["CTy3_2NP_CT_y3"] if key == "dyn_mu0" else res["scale_var"]["fixed_Q_x0.5"]["CTy3_2NP_CT_y3"]
        ax.axvline(src2["alpha_s"], color="#d62728", ls=":", lw=1.4, alpha=0.85)
        handles.append(plt.Line2D([0], [0], color="#d62728", ls=":", lw=1.4, label=rf"2-NP $\alpha_s={src2['alpha_s']:.4f}$"))
        ax.set_xlim(0.1095, 0.1248)
        ax.set_ylim(-0.02, 0.85)
        ax.set_xlabel(r"$\alpha_s(M_Z)$")
        ax.set_title(title)
        ax.legend(handles=handles, fontsize=8.3, loc="lower right" if key == "dyn_mu0" else "lower left")
    axes[0].set_ylabel(r"$\alpha_0(2\;\mathrm{GeV})$")
    axes[0].annotate(r"$y_3$ min: $(0.1112,\,0.033)$",
                     xy=(0.1112, 0.10), xytext=(0.1105, 0.24),
                     arrowprops=dict(arrowstyle="->", color="#d62728", lw=1.2),
                     fontsize=8.2, color="#d62728")
    fig.suptitle(r"Single-Observable vs Combined $\Delta\chi^2 = 1$ (solid), $4$ (dashed) Contours (853 HEPData bins, std scheme)", fontsize=11)
    fig.tight_layout()
    p2 = out_dir / "fig_contours_cty3.png"
    fig.savefig(p2, dpi=160)
    plt.close(fig)
    print(f"Wrote {data_dir / 'crossing_scan.json'}, {p1}, {p2}")


if __name__ == "__main__":
    main()
