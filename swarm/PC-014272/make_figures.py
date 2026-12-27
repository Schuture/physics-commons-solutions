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
    # Sensitivity to higher cutoff x_min (500, 1000) and 3x run-level clustering (1/3x effective density)
    sens = {}
    for skey, xmin_s, dfac in [
        ("xmin_250_dens_1over3", 250.0, 1.0 / 3.0),
        ("xmin_500_dens_1", 500.0, 1.0),
        ("xmin_1000_dens_1", 1000.0, 1.0),
    ]:
        sblock = {"x_min": xmin_s, "density_per_dec": float(dens * dfac)}
        for G in [0.10, 0.13, 0.20, 0.348]:
            C = (19.0 / np.log(10.0)) / (1000.0 ** G)
            D = (19.0 * 3.0 - 32.4) - C * (1000.0 ** G - 1.0) / G
            srow = {}
            for thr_name, thr in [("3sigma_nc9", 9.0), ("5sigma_nc25", 25.0)]:
                found = None
                for xmax in np.geomspace(xmin_s * 1.2, 1e9, 500):
                    n = max(int(round(dens * dfac * np.log10(xmax / xmin_s))), 15)
                    xs = np.geomspace(xmin_s, xmax, n)
                    y_true = C * (xs**G - 1.0) / G + D
                    p = np.polyfit(np.log10(xs), y_true, 1)
                    ncp = float(np.sum((y_true - (p[0] * np.log10(xs) + p[1])) ** 2)) / (sigma_lin**2)
                    if ncp >= thr:
                        found = {"x_max": float(xmax), "Re_tau_max": float(xmax / np.sqrt(8.0)), "n_pts": n, "ncp": ncp}
                        break
                srow[thr_name] = found
            sblock[f"Gamma_{G}"] = srow
        sens[skey] = sblock
    # Also Serafini outer-scaled Ra=11 vs Virk (19 log10 x - 32.4) at single Re_tau >= 310
    seraf_sep = {}
    for rt in [310, 400, 500, 750, 1000, 1500, 3000]:
        xv = np.sqrt(8.0) * rt
        fv_virk = 19.0 * np.log10(xv) - 32.4
        fv_ser = 0.25 * xv * float(c_pipe(11.0))
        xi_max_ser = rt / (np.sqrt(12.0) + 1.0) ** 2
        seraf_sep[str(rt)] = {"x": float(xv), "f_inv_Virk": float(fv_virk), "f_inv_Serafini_Ra11": float(fv_ser),
                              "ratio": float(fv_ser / fv_virk), "Xi_max_Serafini_Ra11": float(xi_max_ser)}
    return {
        "weak_power_law_vs_free_log": out,
        "sensitivity_high_Re_and_clustering": sens,
        "serafini_outer_Ra11_vs_virk": seraf_sep,
    }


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
    ax.plot(xg, bos_pipe_finv(xg, p3["Gamma"], p3["U0"], 0.4), "g-", lw=1.5, label=f"Bos Eq.(3.3) ($\\kappa=0.4$): $\\Gamma$={p3['Gamma']:.3f}")
    p4b = md["virk_dedup"]["models_linear"]["F4b_Shifted_power_law"]["params"]
    ax.plot(xg, p4b["C_boxcox"] * (xg ** p4b["Gamma"] - 1.0) / p4b["Gamma"] + p4b["D_boxcox"], "m-.", lw=1.2, label=f"Free-amp pow: $\\Gamma$={p4b['Gamma']:.3f}")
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
    ax.scatter(x, r_bos, s=14, alpha=0.7, color="tab:green", label=f"Bos $\\kappa=0.4$ (rmse={np.sqrt(np.mean(r_bos**2)):.2f})")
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
    ax.errorbar(centers, gb, yerr=gb_se, fmt="s-", color="tab:orange", capsize=3, label="Local Bos $\\Gamma$ ($\\kappa=0.4$, Eq. 3.3)")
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
    ax.plot(yg, (yg ** 0.349 - 1.0) / (0.4 * 0.349) + 10.62, "g-", lw=1.5, label="Bos Eq.(2.6) ($\\kappa=0.4$): $\\Gamma=0.349, U_0^+=10.62$")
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
    ax.plot(yg, 2.5 * yg ** 0.349, "g-", lw=1.5, label="Bos ($\\kappa=0.4$): $2.5\\,y^{+0.349}$")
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
    ax.set_xlabel("$\\Delta\\mathrm{AICc}$ (Bos $\\Gamma$-free, $\\kappa=0.4$ $-$ Free log)")
    ax.set_title("(c) Window sensitivity (negative favors Bos)")
    ax.grid(True, axis="x", alpha=0.25)

    plt.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig2_owolabi2017_window_sensitivity.png"), dpi=150)
    plt.close(fig)

    # --- Figure 3: Profile-likelihood Delta-chi^2(Gamma) & Owolabi closure-free MMB stress budget ---
    fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.4), dpi=150)

    # Panel (a): Profile likelihood Delta-chi^2(Gamma) for free-amplitude/offset F4b (equiv. free-kappa Bos Eq. 3.3)
    ax = axes[0]
    g_scan = np.linspace(-0.10, 0.40, 251)
    rss_best = float(np.sum((y - (p4b["C_boxcox"] * (x ** p4b["Gamma"] - 1.0) / p4b["Gamma"] + p4b["D_boxcox"])) ** 2))
    dchi2_free = np.empty_like(g_scan)
    k_opt_scan = np.empty_like(g_scan)
    for ii, gv in enumerate(g_scan):
        xg_ = (x**gv - 1.0) / gv if abs(gv) > 1e-7 else np.log(x)
        pv = np.polyfit(xg_, y, 1)
        rss_v = float(np.sum((y - np.polyval(pv, xg_)) ** 2))
        dchi2_free[ii] = len(x) * np.log(rss_v / rss_best)
        k_opt_scan[ii] = 2.0 / (np.sqrt(2.0) * pv[0] * (gv + 1.0) * (gv + 2.0) * (8.0 ** (gv / 2.0)))

    ci_lo, ci_hi = ec["profile_CI_Gamma_free_amp_linear"]["ci95"]
    g_mle = ec["profile_CI_Gamma_free_amp_linear"]["G_mle"]
    ax.plot(g_scan, dchi2_free, "b-", lw=2.0, label="Free amp. & offset (F4b, equiv. free $\\kappa$)")
    ax.axhline(3.841, color="gray", ls="--", lw=1.2, label="95% CI threshold ($\\Delta\\chi^2 = 3.84$)")
    ax.axvspan(ci_lo, ci_hi, color="tab:blue", alpha=0.14, label=f"95% CI: $[{ci_lo:.3f}, {ci_hi:+.3f}]$")
    ax.axvline(0.0, color="k", ls=":", lw=1.3, label="Log law ($\\Gamma=0$, $\\Delta\\chi^2=2.42$)")
    ax.axvline(0.348, color="tab:green", ls="-.", lw=1.5, label="Bos $\\Gamma=0.348$ ($\\Delta\\chi^2=47.5$)")
    ax.plot([g_mle], [0.0], "bo", ms=5)
    # Annotate equivalent kappa along the curve cleanly without curve overlap
    ann_cfg = [
        (0.0, (-0.050, 21.0)),
        (0.0577, (0.032, 13.0)),
        (0.1304, (0.118, 22.5)),
        (0.348, (0.200, 49.0)),
    ]
    for gv_a, (tx_a, ty_a) in ann_cfg:
        idx_a = int(np.argmin(np.abs(g_scan - gv_a)))
        ax.annotate(
            f"$\\kappa_{{\\rm opt}}={k_opt_scan[idx_a]:.3f}$",
            xy=(g_scan[idx_a], dchi2_free[idx_a]),
            xytext=(tx_a, ty_a),
            fontsize=7.3, color="navy",
            arrowprops=dict(arrowstyle="->", color="navy", lw=0.75),
        )
    ax.set_xlim(-0.10, 0.40); ax.set_ylim(-2, 62)
    ax.set_xlabel("Power-law exponent $\\Gamma$ in $C(x^\\Gamma - 1)/\\Gamma + D$")
    ax.set_ylabel("Profile $\\Delta\\chi^2 = n\\ln(\\mathrm{RSS}/\\mathrm{RSS}_{\\min})$")
    ax.set_title("(a) Virk (1970) profile likelihood & free-$\\kappa$ ridge")
    ax.legend(fontsize=7.0, loc="upper left")
    ax.grid(True, alpha=0.25)

    # Panel (b): Closure-free MMB stress budget on Owolabi (2017) (R_tau ~ 505)
    ax = axes[1]
    b3 = ec["owolabi_mmb_stress_budget"]["profile_3pt"]
    b5 = ec["owolabi_mmb_stress_budget"]["profile_5pt"]
    rt_ow = ec["owolabi_mmb_stress_budget"]["R_tau"]
    y3 = np.array([r["y_plus"] for r in b3])
    ns3 = np.array([r["r_plus_ps"] for r in b3])
    y5 = np.array([r["y_plus"] for r in b5])
    ns5 = np.array([r["r_plus_ps"] for r in b5])
    vs5 = np.array([r["dU_dy"] for r in b5])
    yg_b = np.geomspace(18, rt_ow, 200)
    ax.plot(yg_b, 1.0 - yg_b / rt_ow, "k-", lw=1.4, label="Total shear stress $1 - y^+/R_\\tau$")
    ax.plot(y3, ns3, "o", color="purple", ms=3.5, alpha=0.55, label="$r + p_s = 1 - Y - dU^+/dy^+$ (3-pt)")
    ax.plot(y5, ns5, "-", color="purple", lw=1.8, label="$r + p_s$ (5-pt local fit)")
    ax.plot(y5, vs5, "--", color="tab:red", lw=1.6, label="Solvent viscous stress $dU^+/dy^+$ (5-pt)")
    ax.plot(yg_b, 2.5 / yg_b, ":", color="tab:gray", lw=1.2, label="Newtonian log $dU^+/dy^+ = 2.5/y^+$")
    ax.axvspan(100, 250, color="gray", alpha=0.13, label="Bos window [100, 250] (11–17% viscous)")
    ax.axvline(101.6, color="purple", ls=":", lw=1.2, label="Observed $r+p_s$ peak ($y_m^+\\approx 102$)")
    ax.axvline(np.sqrt(2.5 * rt_ow), color="tab:blue", ls="-.", lw=1.1, label="Newtonian peak $\\sqrt{2.5 R_\\tau}\\approx 35.5$")
    ax.set_xscale("log"); ax.set_xlim(18, 520); ax.set_ylim(0, 1.26)
    ax.set_xlabel("$y^+$"); ax.set_ylabel("Normalized shear stress ($/\\tau_w$)")
    ax.set_title("(b) Owolabi (2017) closure-free MMB budget ($R_\\tau\\approx 505$)")
    ax.legend(fontsize=6.2, loc="upper center", ncol=2, framealpha=0.94, columnspacing=0.9, handlelength=1.8)
    ax.grid(True, which="both", alpha=0.25)

    plt.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig3_profile_likelihood_and_mmb_budget.png"), dpi=150)
    plt.close(fig)
    print("Saved fig1, fig2, and fig3 PNGs")


if __name__ == "__main__":
    make_plots()
