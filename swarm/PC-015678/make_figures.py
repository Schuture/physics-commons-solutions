#!/usr/bin/env python3
"""Generate compact 4-panel summary figure for PC-015678."""
import json
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import nonlocal_sro as ns


def main():
    mixed = json.load(open(os.path.join(HERE, "mixed_nodes_results.json")))
    fol = json.load(open(os.path.join(HERE, "followup_results.json")))
    t_exp = np.array(mixed["exp_data"]["t"])
    y_exp = np.array(mixed["exp_data"]["y"])
    m5 = t_exp <= 0.505
    t_scan = np.array(fol.get("t_scan", [0.04, 0.07, 0.10, 0.14, 0.17, 0.20, 0.24, 0.27, 0.30,
                                         0.34, 0.37, 0.40, 0.44, 0.47, 0.50]))
    hl = fol["headline_gl8x8"]

    fig, axes = plt.subplots(2, 2, figsize=(11.4, 8.8), dpi=160)
    plt.subplots_adjust(wspace=0.28, hspace=0.32, left=0.07, right=0.97, top=0.93, bottom=0.08)

    # Panel (a): Delta lambda / lambda_0 vs (T/Tc)^2
    ax = axes[0, 0]
    err_b = np.sqrt(0.005 ** 2 + (0.05 * y_exp[m5]) ** 2)
    ax.errorbar(t_exp[m5] ** 2, y_exp[m5], yerr=err_b, fmt="o", color="#1f77b4", ms=4.5, lw=1.0,
                capsize=2, label="Landaeta et al. (2024)", zorder=10)
    curves = [
        ("V_Roising", "V_3b Røising (spec)", "#111111", "-", 1.6),
        ("VVH_eq_026", "VVH 0.26 meV (spec)", "#00897b", "-", 2.0),
        ("HVH_3Dbest", "HVH (0.40,0.26,0.22) (spec)", "#43a047", "--", 1.6),
        ("VHH_3Dbest", "VHH (0.26,0.40,0.20) (spec)", "#8bc34a", "-.", 1.5),
        ("VVX_B1g_070", r"$B_{1g}$ VVX (0.28,0.24,0.70)", "#1565c0", "-", 1.8),
        ("H_eq_030", "H 0.30 meV (spec)", "#9c27b0", "--", 1.5),
        ("XXX_B1g_060", r"All-sheet $B_{1g}\times H$ 0.60", "#d32f2f", ":", 2.0),
        ("DIFF_VVH_0228", "VVH 0.228 (diff)", "#00acc1", "-.", 1.5),
        ("DIFF_VHH_2D", "VHH (0.35,0.22,0.22) (diff)", "#757575", ":", 1.5),
    ]
    for key, lbl, col, ls, lw in curves:
        ax.plot(t_scan ** 2, hl[key]["dl_scan"], color=col, ls=ls, lw=lw, label=lbl)
    ax.set_xlabel(r"$(T/T_c)^2$")
    ax.set_ylabel(r"$\Delta\lambda(T)/\lambda_0$")
    ax.set_xlim(0, 0.255)
    ax.set_ylim(0, 0.265)
    ax.set_title("(a) Nonlocal penetration depth (3D warped, GL 8×8)")
    ax.legend(fontsize=6.6, loc="upper left", frameon=True, framealpha=0.9)
    ax.grid(alpha=0.25)

    # Panel (b): Compatibility map (chi2 vs R_{0.1/0.4})
    ax = axes[0, 1]
    cat = mixed["catalog"]
    pts_plot = [
        ("V_3b_Roising", "V_R", "o"),
        ("V_3b_eq_0280", "V_0.28", "o"),
        ("H_3b_sin2_0350", "H_0.35", "s"),
        ("Mix_VVH_STM", "VVH_STM", "^"),
        ("Mix_HVV_eq_028", "HVV_0.28", "v"),
        ("Eg_chiral_0450", "Eg_0.45", "P"),
        ("DIFF_V_Roising", "DIFF V_R", "*"),
        ("DIFF_V_eq_0228", "DIFF V", "*"),
        ("DIFF_H_eq_0280", "DIFF H", "*"),
    ]
    offsets = {
        "V_R": (-20, 7), "V_0.28": (-36, 3), "H_0.35": (-26, 7),
        "VVH_STM": (6, 4), "HVV_0.28": (8, -15),
        "Eg_0.45": (-38, 4),
        "DIFF V_R": (6, 2), "DIFF V": (6, -2), "DIFF H": (-36, 4),
    }
    arrow_keys = {"HVV_0.28"}
    for key, lbl, mk in pts_plot:
        r = cat[key]
        x = r["stats"]["R_010_040"]
        y = max(r["stats"]["le050"]["chi2_base"], 0.3)
        dsh = r["delta_eff_SH_meV"]
        sh_ok = 0.174 <= dsh <= 0.234
        ax.scatter([x], [y], s=65 if mk != "*" else 95, marker=mk,
                   c="#00897b" if sh_ok else "#d32f2f", edgecolor="k", lw=0.6, zorder=5)
        ap = dict(arrowstyle="-", color="#555555", lw=0.6, shrinkA=1, shrinkB=3) if lbl in arrow_keys else None
        ax.annotate(lbl, (x, y), textcoords="offset points", xytext=offsets[lbl], fontsize=6.2, arrowprops=ap)
    # Add optimal GL_8x8 headline points
    hl_pts = [
        ("VVH_3Dbest10", "VVH*", "^", (-34, -10), True),
        ("HVH_3Dbest", "HVH*", "D", (18, -5), True),
        ("VHH_3Dbest", "VHH*", "p", (7, -10), False),
        ("VVX_B1g_070", "B1g VVX*", "h", (-74, 56), True),
        ("H_eq_030", "H*_0.30", "s", (6, -3), False),
        ("XXX_B1g_3Dbest", "All-sheet B1g×H*", "X", (-58, -22), True),
        ("DIFF_VVH_0228", "DIFF VVH", "*", (-16, -13), False),
        ("DIFF_HVH_2D", "DIFF HVH", "*", (16, -10), True),
        ("DIFF_VHH_2D", "DIFF VHH", "*", (12, 7), True),
    ]
    for key, lbl, mk, off, use_arr in hl_pts:
        r = hl[key]
        sh_ok = 0.174 <= r["D_SH"] <= 0.234
        ax.scatter([r["R_010_040"]], [r["chi2_05"]], s=85 if mk != "*" else 105, marker=mk,
                   c="#00897b" if sh_ok else "#d32f2f", edgecolor="k", lw=0.8, zorder=6)
        ap = dict(arrowstyle="-", color="#555555", lw=0.6, shrinkA=1, shrinkB=4) if use_arr else None
        ax.annotate(lbl, (r["R_010_040"], r["chi2_05"]), textcoords="offset points", xytext=off, fontsize=6.2, arrowprops=ap)
    ax.axhline(1.5, color="#555555", ls="--", lw=1.0, label=r"$\chi^2/N = 1.5$ (joint-fit cut)")
    ax.axvspan(1.168 - 0.436, 1.168 + 0.436, color="#1f77b4", alpha=0.08, label=r"Exp. $R_{0.1/0.4}\pm 1\sigma$")
    ax.set_yscale("log")
    ax.set_xlim(0.55, 2.2)
    ax.set_ylim(0.35, 25)
    ax.set_xlabel(r"Shape ratio $R_{0.1/0.4} = [\Delta\lambda/T^2]_{0.10} / [\Delta\lambda/T^2]_{0.40}$")
    ax.set_ylabel(r"$\chi^2/N$ ($T/T_c \leq 0.50$, baseline indep. error)")
    ax.set_title("(b) Joint fit & SH status (green: $D_{\\rm SH}\\in[0.174,0.234]$ meV)")
    ax.legend(fontsize=7.2, loc="upper left")
    ax.grid(alpha=0.25, which="both")

    # Panel (c): 2D (dV, dH) map for VVH (specular) with SH band & HVV boundary overlay
    ax = axes[1, 0]
    g_vvh = mixed["maps_2d"]["VVH"]
    g_hvv = mixed["maps_2d"]["HVV"]
    d_vals = sorted(set(r["dV"] for r in g_vvh))
    nd = len(d_vals)
    idx_d = {v: i for i, v in enumerate(d_vals)}
    Z_c = np.zeros((nd, nd))
    Z_s = np.zeros((nd, nd))
    Z_hvv_c = np.zeros((nd, nd))
    Z_hvv_s = np.zeros((nd, nd))
    for r in g_vvh:
        i, j = idx_d[r["dH"]], idx_d[r["dV"]]
        Z_c[i, j] = r["chi2_05"]
        Z_s[i, j] = r["D_SH"]
    for r in g_hvv:
        i, j = idx_d[r["dH"]], idx_d[r["dV"]]
        Z_hvv_c[i, j] = r["chi2_05"]
        Z_hvv_s[i, j] = r["D_SH"]
    X, Y = np.meshgrid(d_vals, d_vals)
    cf = ax.contourf(X, Y, np.log10(np.maximum(Z_c, 0.3)), levels=np.linspace(-0.3, 1.8, 15), cmap="viridis_r")
    fig.colorbar(cf, ax=ax, label=r"$\log_{10}(\chi^2/N)$ (VVH)")
    ax.contour(X, Y, Z_c, levels=[1.5], colors=["white"], linewidths=2.0)
    ax.contour(X, Y, Z_s, levels=[0.174, 0.234], colors=["#00e676"], linewidths=1.8, linestyles=["--", "--"])
    ax.contour(X, Y, Z_hvv_c, levels=[1.5], colors=["#ff8a65"], linewidths=1.5, linestyles=[":"])
    ax.contour(X, Y, Z_hvv_s, levels=[0.234], colors=["#ff5252"], linewidths=1.5, linestyles=["-."])
    ax.set_xlim(0.15, 0.55)
    ax.set_ylim(0.15, 0.55)
    ax.set_xlabel(r"$\Delta_V$ [meV]")
    ax.set_ylabel(r"$\Delta_H$ [meV]")
    ax.set_title(r"(c) VVH map (white: $\chi^2/N$=1.5; green: SH band)")
    ax.text(0.30, 0.46, "HVV: orange dots ($\\chi^2$=1.5),\nred dash-dot ($D_{SH}$=0.234: disjoint)",
            fontsize=6.3, color="white", bbox=dict(facecolor="black", alpha=0.50, pad=2))

    # Panel (d): Crossing-node dichotomy -deltaK(q) / -deltaK_H(q) at T/Tc = 0.01
    ax = axes[1, 1]
    edges_th = [0.0, 0.004, 0.04, 0.25 * np.pi - 0.04, 0.25 * np.pi - 0.004,
                0.25 * np.pi, 0.25 * np.pi + 0.004, 0.25 * np.pi + 0.04,
                0.5 * np.pi - 0.04, 0.5 * np.pi - 0.004, 0.5 * np.pi]
    edges_kz = [0.0, 0.004, 0.04, 0.5 * np.pi - 0.04, 0.5 * np.pi - 0.004,
                0.5 * np.pi, 0.5 * np.pi + 0.004, 0.5 * np.pi + 0.04,
                np.pi - 0.04, np.pi - 0.004, np.pi]
    ths, wths = ns._composite_gl(edges_th, 8)
    kzs, wkz = ns._composite_gl(edges_kz, 8)
    wkz = wkz / np.pi
    D0 = 0.5 * 3.53 * ns.KB_MEV_PER_K * 1.5
    vF = np.pi * D0 * 1340.0 / 1.92
    TH, KZ = np.meshgrid(ths, kzs, indexing="ij")
    WTH, WKZ = np.meshgrid(wths, wkz, indexing="ij")
    th_f, kz_f = TH.ravel(), KZ.ravel()
    w_tot = (4.0 * WTH.ravel() / (2.0 * np.pi)) * WKZ.ravel()
    wk = w_tot * 2.0 * np.cos(th_f) ** 2; wk /= np.sum(wk)
    vy = vF * np.sin(th_f)
    qs = np.concatenate([[0.0], np.geomspace(5e-4, 5.0, 26)])
    t = 0.01
    dh = D0 * np.abs(np.sin(0.5 * kz_f))
    d1 = D0 * np.abs(np.cos(2.0 * th_f) * np.sin(0.5 * kz_f))
    d2 = D0 * np.abs(np.sin(2.0 * th_f) * np.sin(0.5 * kz_f))
    K0h = ns.eval_K0_exact(qs, dh, vy, wk, 134.0)
    K01 = ns.eval_K0_exact(qs, d1, vy, wk, 134.0)
    K02 = ns.eval_K0_exact(qs, d2, vy, wk, 134.0)
    KTh = ns.eval_K_matsubara(qs, t * 1.5, dh * ns.gap_temp_factor(t), vy, wk, 134.0, 120, 14.0)
    KT1 = ns.eval_K_matsubara(qs, t * 1.5, d1 * ns.gap_temp_factor(t), vy, wk, 134.0, 120, 14.0)
    KT2 = ns.eval_K_matsubara(qs, t * 1.5, d2 * ns.gap_temp_factor(t), vy, wk, 134.0, 120, 14.0)
    xp = np.where(qs == 0, 3e-4, qs)
    ax.plot(xp, (K01 - KT1) / (K0h - KTh), "o-", color="#00897b", lw=1.8, ms=3.5,
            label=r"$B_{1g}\times H$ (node at $\theta=\pi/4$: $v_{F,y}\neq 0$)")
    ax.plot(xp, (K02 - KT2) / (K0h - KTh), "s-", color="#d32f2f", lw=1.8, ms=3.5,
            label=r"$B_{2g}\times H$ (node at $\theta=0$: $v_{F,y}=0$)")
    ax.axhline(1.0, color="#555555", ls="--", lw=1.0)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(r"Dimensionless wavevector $\tilde{q} = q\lambda_0$ (leftmost point: $q=0$)")
    ax.set_ylabel(r"$[-\delta\tilde{K}_{V\times H}(\tilde{q})] / [-\delta\tilde{K}_{H}(\tilde{q})]$")
    ax.set_title(r"(d) Nonlocal kernel dichotomy at $T = 0.01\,T_c$")
    ax.legend(fontsize=7.2, loc="upper left")
    ax.grid(alpha=0.25, which="both")

    fig.suptitle("PC-015678: Nonlocal Penetration Depth of Clean Sr$_2$RuO$_4$ with Mixed Vertical & Horizontal Line Nodes",
                 fontsize=11.5, fontweight="bold")
    out_png = os.path.join(HERE, "summary_mixed_nodes.png")
    plt.savefig(out_png)
    print(f"Saved {out_png} ({os.path.getsize(out_png)//1024} KB)")


if __name__ == "__main__":
    main()
