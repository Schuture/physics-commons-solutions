#!/usr/bin/env python3
"""Generate publication-quality diagnostic figures (PNG) and compute the remaining
weak-power-law (Gamma = 0.05, 0.10, 0.13, 0.20, 0.348) discriminability curve
for PC-014272.
"""
import json
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import optimize
from model_discrimination import bos_pipe_finv, c_pipe

OUT_DIR = os.path.dirname(os.path.abspath(__file__))


def weak_gamma_bounds(vp, sigma_lin):
    """Exact minimum x_max = (R_b f^{1/2})_max (and Re_tau_max) to separate
    free-amplitude power law C*(x^G-1)/G + D from free log law at dchi2=9 (3s),
    10 (dBIC=10), 25 (5s), at Virk 1970 density (69.3 pts/decade, x_min=250).
    """
    x = vp.Rb_f_half.to_numpy(float)
    f = vp.f_inv_half.to_numpy(float)
    dens = len(x) / np.log10(x.max() / x.min())
    x_min = 250.0
    out = {}
    for G in [0.05, 0.10, 0.13, 0.20, 0.348]:
        # Match slope/value of Virk 19 log10(x) - 32.4 at geometric midpoint x=1000
        # C * 1000^G = 19/ln(10) -> C = (19/ln 10) / 1000^G
        C = (19.0 / np.log(10.0)) / (1000.0 ** G)
        D = (19.0 * 3.0 - 32.4) - C * (1000.0 ** G - 1.0) / G
        row = {"C_matched": float(C), "D_matched": float(D)}
        for thr_name, thr in [("3sigma_nc9", 9.0), ("dBIC_10", 10.0), ("5sigma_nc25", 25.0)]:
            found = None
            for xmax in np.geomspace(1000.0, 1e8, 400):
                n = max(int(round(dens * np.log10(xmax / x_min))), 20)
                xs = np.geomspace(x_min, xmax, n)
                y_true = C * (xs**G - 1.0) / G + D
                p = np.polyfit(np.log10(xs), y_true, 1)
                rss = float(np.sum((y_true - (p[0] * np.log10(xs) + p[1])) ** 2))
                ncp = rss / sigma_lin**2
                if ncp >= thr:
                    found = {"x_max": float(xmax), "Re_tau_max": float(xmax / np.sqrt(8.0)), "n_pts": n, "ncp": float(ncp)}
                    break
            row[thr_name] = found
        out[f"Gamma_{G}"] = row
    # Also Serafini outer-scaled Ra=11 vs Virk (19 log10 x - 32.4) at single Re_tau >= 310
    seraf_sep = {}
    for rt in [310, 400, 500, 750, 1000, 1500, 3000]:
        xv = np.sqrt(8.0) * rt
        fv_virk = 19.0 * np.log10(xv) - 32.4
        fv_ser = 0.25 * xv * float(c_pipe(11.0))
        xi_max_ser = rt / (np.sqrt(12.0) + 1.0) ** 2
        seraf_sep[str(rt)] = {"x": float(xv), "f_inv_Virk": float(fv_virk), "f_inv_Serafini_Ra11": float(fv_ser),
                              "ratio": float(fv_ser / fv_virk), "Xi_max_Serafini_Ra11": float(xi_max_ser)}
    return {"weak_power_law_vs_free_log": out, "serafini_outer_Ra11_vs_virk": seraf_sep}


def make_plots():
    pp = pd.read_csv(os.path.join(OUT_DIR, "owolabi2017_pipe_mdr_dedup.csv"))
    vp = pd.read_csv(os.path.join(OUT_DIR, "virk1970_friction_mdr_dedup.csv"))
    md = json.load(open(os.path.join(OUT_DIR, "model_discrimination.json")))
    ec = json.load(open(os.path.join(OUT_DIR, "extra_checks.json")))

    sigma_lin = md["virk_dedup"]["models_linear"]["F1_Free_log"]["s_resid"]
    wb = weak_gamma_bounds(vp, sigma_lin)
    with open(os.path.join(OUT_DIR, "weak_gamma_bounds.json"), "w") as f:
        json.dump(wb, f, indent=2)
    print("=== WEAK POWER-LAW DISCRIMINABILITY BOUNDS (free amp/offset, virk density) ===")
    print(json.dumps(wb, indent=2))

    # --- Figure 1: Virk (1970) friction-factor fits + residuals + local slopes ---
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.5), dpi=150)
    x = vp.Rb_f_half.to_numpy(float)
    y = vp.f_inv_half.to_numpy(float)
    xg = np.geomspace(180, 5000, 300)

    # Panel (a): Log-log plot matching Bos Fig 3(b)
    ax = axes[0]
    ax.scatter(x, y, s=16, facecolors="none", edgecolors="purple", linewidths=0.8, label="Virk (1970) [n=93 dedup]", zorder=3)
    ax.plot(xg, 19.0 * np.log10(xg) - 32.4, "k-", lw=1.6, label="Virk log: $19\\log_{10}x-32.4$")
    p1 = md["virk_dedup"]["models_linear"]["F1_Free_log"]["params"]
    ax.plot(xg, p1["a"] * np.log10(xg) + p1["b"], "b--", lw=1.3, label=f"Free log: {p1['a']:.1f}$\\log_{{10}}x${p1['b']:+.1f}")
    p3 = md["virk_dedup"]["models_linear"]["F3_Bos_G_free"]["params"]
    ax.plot(xg, bos_pipe_finv(xg, p3["Gamma"], p3["U0"], 0.4), "g-", lw=1.5, label=f"Bos Eq.(3.3): $\\Gamma$={p3['Gamma']:.3f}")
    ax.plot(xg, 0.25 * xg * c_pipe(11.0), "r:", lw=1.5, label="Serafini outer $R_\\alpha=11$")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(160, 5500); ax.set_ylim(8, 55)
    ax.set_xlabel("$R_b f^{1/2}$"); ax.set_ylabel("$f^{-1/2}$")
    ax.set_title("(a) Smooth-pipe MDR friction factor")
    ax.legend(fontsize=7.2, loc="upper left")
    ax.grid(True, which="both", alpha=0.25)

    # Panel (b): Residuals in linear f^{-1/2}
    ax = axes[1]
    r_log = y - (p1["a"] * np.log10(x) + p1["b"])
    r_bos = y - bos_pipe_finv(x, p3["Gamma"], p3["U0"], 0.4)
    ax.scatter(x, r_bos, s=14, alpha=0.7, color="tab:green", label=f"Bos (rmse={np.sqrt(np.mean(r_bos**2)):.2f})")
    ax.scatter(x, r_log, s=14, alpha=0.7, color="tab:blue", marker="x", label=f"Free log (rmse={np.sqrt(np.mean(r_log**2)):.2f})")
    ax.axhline(0, color="k", lw=0.8, ls="--")
    # Smooth trend of Bos residuals
    idx_s = np.argsort(x)
    win = 15
    xs_m = np.convolve(np.log10(x[idx_s]), np.ones(win) / win, mode="valid")
    rb_m = np.convolve(r_bos[idx_s], np.ones(win) / win, mode="valid")
    rl_m = np.convolve(r_log[idx_s], np.ones(win) / win, mode="valid")
    ax.plot(10 ** xs_m, rb_m, color="darkgreen", lw=2.0)
    ax.plot(10 ** xs_m, rl_m, color="navy", lw=1.8, ls="--")
    ax.set_xscale("log")
    ax.set_xlabel("$R_b f^{1/2}$"); ax.set_ylabel("Residual $f^{-1/2}_{\\rm data} - f^{-1/2}_{\\rm model}$")
    ax.set_title("(b) Residuals (systematic S-curve in Bos)")
    ax.legend(fontsize=7.5)
    ax.grid(True, which="both", alpha=0.25)

    # Panel (c): Tertile local exponent Gamma_loc vs Virk prediction
    ax = axes[2]
    sp = md["virk_dedup"]["split_range"]
    centers = [np.sqrt(sp[t]["x_range"][0] * sp[t]["x_range"][1]) for t in ["tertile_1", "tertile_2", "tertile_3"]]
    gb = [sp[t]["bos_G"] for t in ["tertile_1", "tertile_2", "tertile_3"]]
    gb_se = [sp[t]["bos_G_se"] for t in ["tertile_1", "tertile_2", "tertile_3"]]
    gp = [sp[t]["pow_exp_G_free"] for t in ["tertile_1", "tertile_2", "tertile_3"]]
    gp_se = [sp[t]["pow_exp_se"] for t in ["tertile_1", "tertile_2", "tertile_3"]]
    ax.errorbar(centers, gp, yerr=gp_se, fmt="o-", color="tab:blue", capsize=3, label="Local $\\Gamma_{\\rm pow}=d\\ln f^{-1/2}/d\\ln x$")
    ax.errorbar(centers, gb, yerr=gb_se, fmt="s-", color="tab:orange", capsize=3, label="Local Bos $\\Gamma$ (Eq. 3.3)")
    virk_loc = (19.0 / np.log(10.0)) / (19.0 * np.log10(xg) - 32.4)
    ax.plot(xg, virk_loc, "k--", lw=1.5, label="Virk log local slope $8.25/f^{-1/2}$")
    ax.axhline(0.348, color="tab:green", ls=":", lw=1.6, label="Constant Bos $\\Gamma=0.348$")
    ax.set_xscale("log"); ax.set_xlim(180, 4500); ax.set_ylim(0.15, 0.72)
    ax.set_xlabel("$R_b f^{1/2}$"); ax.set_ylabel("Effective power-law exponent")
    ax.set_title("(c) Split-range tertile exponent drift")
    ax.legend(fontsize=7.0)
    ax.grid(True, which="both", alpha=0.25)

    plt.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig1_virk1970_discrimination.png"), dpi=150)
    plt.close(fig)

    # --- Figure 2: Owolabi (2017) profile + indicator Xi(y+) + window sensitivity ---
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.5), dpi=150)
    yo = pp.y_plus.to_numpy(float)
    uo = pp.U_plus.to_numpy(float)
    yg = np.geomspace(10, 520, 300)

    ax = axes[0]
    ax.scatter(yo, uo, s=22, facecolors="none", edgecolors="purple", linewidths=0.9, label="Owolabi (2017) [n=36]")
    ax.plot(yg, 11.7 * np.log(yg) - 17.0, "k:", lw=1.4, label="Virk: $11.7\\ln y^+-17$")
    ax.plot(yg, (yg ** 0.349 - 1.0) / (0.4 * 0.349) + 10.62, "g-", lw=1.5, label="Bos Eq.(2.6): $\\Gamma=0.349, U_0^+=10.62$")
    ax.plot(yg, 14.49 * np.log(yg) - 27.80, "b--", lw=1.3, label="Log fit [100,300]: $A=14.49$")
    ax.axvspan(100, 250, color="gray", alpha=0.12, label="Bos window [100,250]")
    ax.set_xscale("log"); ax.set_xlim(9, 600); ax.set_ylim(0, 68)
    ax.set_xlabel("$y^+$"); ax.set_ylabel("$U^+$")
    ax.set_title("(a) Pipe MDR velocity ($R_\\tau\\approx 505$)")
    ax.legend(fontsize=7.0, loc="upper left")
    ax.grid(True, which="both", alpha=0.25)

    ax = axes[1]
    xi = ec["owolabi_indicator_full"]
    xy = np.array([r["y_plus"] for r in xi])
    xv = np.array([r["Xi_cd"] for r in xi])
    ax.plot(xy, xv, "o-", color="purple", ms=4, lw=1.0, label="Centered-diff $\\Xi=y^+dU^+/dy^+$")
    ax.plot(yg, 2.5 * yg ** 0.349, "g-", lw=1.5, label="Bos: $2.5\\,y^{+0.349}$")
    ax.axhline(11.7, color="k", ls=":", lw=1.3, label="Virk: $11.7$")
    ax.axhline(14.5, color="b", ls="--", lw=1.2, label="Owolabi log slope $14.5$")
    ax.plot(yg, 504.7 * (yg / 504.7) * (1 - yg / 504.7) / (1 + 11 * yg / 504.7), "r-.", lw=1.2, label="Serafini $R_\\alpha=11$ ($R_\\tau=505$)")
    ax.axvspan(100, 250, color="gray", alpha=0.12)
    ax.set_xscale("log"); ax.set_xlim(15, 520); ax.set_ylim(0, 26)
    ax.set_xlabel("$y^+$"); ax.set_ylabel("$\\Xi = y^+ dU^+/dy^+$")
    ax.set_title("(b) Diagnostic indicator function")
    ax.legend(fontsize=6.8, loc="upper left")
    ax.grid(True, which="both", alpha=0.25)

    ax = axes[2]
    ws = ["100_250", "80_250", "50_250", "100_300", "80_300", "50_350", "30_400"]
    labels = ["[100,250]\n(Bos)", "[80,250]", "[50,250]", "[100,300]", "[80,300]", "[50,350]", "[30,400]"]
    d_bos = [md["owolabi_dedup"]["windows"][w]["models"]["M3_Bos_G_free"]["dAICc"]
             - md["owolabi_dedup"]["windows"][w]["models"]["M1_Free_log"]["dAICc"] for w in ws]
    colors = ["tab:green" if v < 0 else "tab:blue" for v in d_bos]
    ax.barh(range(len(ws)), d_bos, color=colors, alpha=0.85)
    ax.axvline(0, color="k", lw=0.9)
    ax.set_yticks(range(len(ws))); ax.set_yticklabels(labels, fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel("$\\Delta\\mathrm{AICc}$ (Bos $\\Gamma$-free $-$ Free log)")
    ax.set_title("(c) Window sensitivity (negative favors Bos)")
    ax.grid(True, axis="x", alpha=0.25)

    plt.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig2_owolabi2017_window_sensitivity.png"), dpi=150)
    plt.close(fig)
    print("Saved fig1_virk1970_discrimination.png and fig2_owolabi2017_window_sensitivity.png")


if __name__ == "__main__":
    make_plots()
