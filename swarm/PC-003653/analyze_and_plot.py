#!/usr/bin/env python3
"""
Self-contained analysis, model-comparison fits, and figure generation for PC-003653.
Reads submission/PC-003653/results_all.json (and verify_checks.json if present),
prints quantitative tables & fits, writes submission/PC-003653/fits_summary.json,
and generates fig1_domain_and_regimes.png and fig2_weak_jz_and_convergence.png.
"""
import json
from pathlib import Path
import numpy as np
from scipy.optimize import curve_fit
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DIR = Path(__file__).resolve().parent


def f_log(t, a, b):
    return a + b * np.log(t)


def f_pow(t, a, b, alpha):
    return a + b * (t ** alpha)


def f_lin(t, a, b):
    return a + b * t


def f_sat(t, a, b, tau):
    return a - b * np.exp(-t / tau)


def aic_gauss(y, yhat, k):
    n = len(y)
    rss = float(np.sum((y - yhat) ** 2))
    if rss <= 1e-30:
        return -np.inf, 0.0
    rmse = float(np.sqrt(rss / n))
    aic = float(n * np.log(rss / n) + 2 * k)
    return aic, rmse


def fit_series(ts, ys):
    t = np.asarray(ts, dtype=float)
    y = np.asarray(ys, dtype=float)
    out = {"n": len(t), "t_range": [float(t[0]), float(t[-1])]}
    # Log
    p_log, _ = curve_fit(f_log, t, y, p0=[y[0], 0.5], maxfev=20000)
    aic, rmse = aic_gauss(y, f_log(t, *p_log), 2)
    out["log"] = {"a": round(float(p_log[0]), 4), "b": round(float(p_log[1]), 4),
                  "rmse": round(rmse, 5), "aic": round(aic, 2)}
    # Linear
    p_lin, _ = curve_fit(f_lin, t, y, p0=[y[0], 0.05], maxfev=20000)
    aic, rmse = aic_gauss(y, f_lin(t, *p_lin), 2)
    out["lin"] = {"a": round(float(p_lin[0]), 4), "b": round(float(p_lin[1]), 5),
                  "rmse": round(rmse, 5), "aic": round(aic, 2)}
    # Power law (bounded alpha in [0.01, 2.5])
    try:
        p_pow, _ = curve_fit(f_pow, t, y, p0=[0.0, 0.3, 0.4],
                             bounds=([-20.0, 0.0, 0.01], [20.0, 20.0, 2.5]), maxfev=50000)
        aic, rmse = aic_gauss(y, f_pow(t, *p_pow), 3)
        out["pow"] = {"a": round(float(p_pow[0]), 4), "b": round(float(p_pow[1]), 4),
                      "alpha": round(float(p_pow[2]), 3), "rmse": round(rmse, 5), "aic": round(aic, 2)}
    except Exception:
        out["pow"] = None
    # Exponential saturation
    try:
        p_sat, _ = curve_fit(f_sat, t, y, p0=[y[-1] + 0.5, 1.5, 20.0],
                             bounds=([y[-1], 0.0, 1.0], [50.0, 50.0, 5000.0]), maxfev=50000)
        aic, rmse = aic_gauss(y, f_sat(t, *p_sat), 3)
        out["sat"] = {"a": round(float(p_sat[0]), 4), "b": round(float(p_sat[1]), 4),
                      "tau": round(float(p_sat[2]), 2), "rmse": round(rmse, 5), "aic": round(aic, 2)}
    except Exception:
        out["sat"] = None
    # Sliding dS/d(ln t)
    slopes = []
    for i in range(len(t) - 1):
        sl = (y[i + 1] - y[i]) / np.log(t[i + 1] / t[i])
        slopes.append({"t0": int(t[i]), "t1": int(t[i + 1]), "dS_dlnt": round(float(sl), 3),
                       "dS_dt": round(float((y[i + 1] - y[i]) / (t[i + 1] - t[i])), 4)})
    out["slopes"] = slopes
    return out


def main():
    data = json.loads((DIR / "results_all.json").read_text())
    conv = data["convergence_tables"]
    add = data["additional_regimes"]
    wj = data["weak_jz_eps005"]

    # 1. Model-comparison fits on strictly converged windows (te <= 1.0e-2, or noted)
    series_for_fit = {
        "Gapless_eps0.05_Jz0.20_D256_t20..60": (
            [r["t"] for r in conv["Gapless_eps0.05_Jz0.20"]["D=256"] if r["t"] >= 20],
            [r["Smax_e"] for r in conv["Gapless_eps0.05_Jz0.20"]["D=256"] if r["t"] >= 20],
        ),
        "Gapless_eps0.05_Jz0.35_D512_t20..50": (
            [r["t"] for r in conv["Gapless_eps0.05_Jz0.35"]["D=512"]],
            [r["Smax_e"] for r in conv["Gapless_eps0.05_Jz0.35"]["D=512"]],
        ),
        "DU_eps+0.05_Jz1.0_D512_t15..35_te<1e-2": (
            [r["t"] for r in conv["DU_eps0.05_Jz1.0"]["D=512"] if 15 <= r["t"] <= 35],
            [r["Smax_e"] for r in conv["DU_eps0.05_Jz1.0"]["D=512"] if 15 <= r["t"] <= 35],
        ),
        "DU_eps+0.05_Jz1.0_D512_t15..40_te<=1.5e-2": (
            [r["t"] for r in conv["DU_eps0.05_Jz1.0"]["D=512"] if 15 <= r["t"] <= 40],
            [r["Smax_e"] for r in conv["DU_eps0.05_Jz1.0"]["D=512"] if 15 <= r["t"] <= 40],
        ),
        "XXX_eps-0.05_D512_t15..35_te<=1.1e-2": (
            [r["t"] for r in conv["XXX_eps-0.05"]["D=512"] if 15 <= r["t"] <= 35],
            [r["Smax_e"] for r in conv["XXX_eps-0.05"]["D=512"] if 15 <= r["t"] <= 35],
        ),
        "K0_eps0.05_D512_t10..40_te<=7.3e-3": (
            [r["t"] for r in conv["K0_eps0.05"]["D=512"]],
            [r["Smax_e"] for r in conv["K0_eps0.05"]["D=512"]],
        ),
        "Gapped_J0.1_Jz0.5_D512_t15..35": (
            [r["t"] for r in conv["Gapped_J0.1_Jz0.5"]["D=512"]],
            [r["Smax_e"] for r in conv["Gapped_J0.1_Jz0.5"]["D=512"]],
        ),
        "Gapped_J0.05_Jz0.5_D256_t15..40": (
            [r["t"] for r in add["Gapped_J0.05_Jz0.5_D256"] if r["t"] >= 15],
            [r["Smax_e"] for r in add["Gapped_J0.05_Jz0.5_D256"] if r["t"] >= 15],
        ),
        "J0.5_Jz0.20_D512_t10..40": (
            [r["t"] for r in conv["J0.5_Jz0.20"]["D=512"]],
            [r["Smax_e"] for r in conv["J0.5_Jz0.20"]["D=512"]],
        ),
        "J0.5_Jz0.10_D512_t10..35": (
            [r["t"] for r in conv["J0.5_Jz0.10"]["D=512"]],
            [r["Smax_e"] for r in conv["J0.5_Jz0.10"]["D=512"]],
        ),
        "Special_Jpi8_Jz_pi4_D1024_t2..8_exact": (
            [r["t"] for r in conv["Special_Jpi8_Jz_pi4"]["D=1024"] if 2 <= r["t"] <= 8],
            [r["Smax_e"] for r in conv["Special_Jpi8_Jz_pi4"]["D=1024"] if 2 <= r["t"] <= 8],
        ),
    }

    fits = {}
    print("=== Model-comparison fits (RMSE / AIC; lower is better) ===")
    for name, (ts, ys) in series_for_fit.items():
        res = fit_series(ts, ys)
        fits[name] = res
        pow_s = f"a={res['pow']['alpha']:.2f},rmse={res['pow']['rmse']:.4f},AIC={res['pow']['aic']:.1f}" if res["pow"] else "fail"
        sat_s = f"A={res['sat']['a']:.2f},tau={res['sat']['tau']:.1f},rmse={res['sat']['rmse']:.4f},AIC={res['sat']['aic']:.1f}" if res["sat"] else "fail"
        print(f"  {name}:")
        print(f"    log: b={res['log']['b']:.3f}, rmse={res['log']['rmse']:.4f}, AIC={res['log']['aic']:.1f}")
        print(f"    lin: b={res['lin']['b']:.4f}, rmse={res['lin']['rmse']:.4f}, AIC={res['lin']['aic']:.1f}")
        print(f"    pow: {pow_s}")
        print(f"    sat: {sat_s}")

    # 2. Weak-Jz bulk collapse Delta S_bulk(t; Jz) / Jz^2
    p0_map = {int(k): np.array(v, dtype=float) for k, v in wj["ff_exact"].items()}
    collapse_table = []
    print("\n=== Weak-Jz bulk excess (mean over tau in [t/3, 2t/3]) / Jz^2 at J=pi/4-0.05 ===")
    for t in range(10, 41, 5):
        s0 = p0_map[t]
        lo, hi = len(s0) // 3, (2 * len(s0)) // 3
        m0 = float(s0[lo:hi].mean())
        row = {"t": t, "FF_bulk": round(m0, 5)}
        # Use exact MPS profiles where stored (0.00, 0.10, 0.20) + 0.05/0.35 via Smid if profile absent
        for jz_s in ["0.05", "0.10", "0.20", "0.35"]:
            jz = float(jz_s)
            rec = [r for r in wj["mps_D256"][jz_s] if r["t"] == t][0]
            if "profile_e" in rec:
                sj = np.array(rec["profile_e"], dtype=float)
                row[f"dS_bulk_ov_Jz2_{jz_s}"] = round(float((sj[lo:hi].mean() - m0) / (jz * jz)), 3)
            m0_mid = float(s0[len(s0) // 2])
            row[f"dS_mid_ov_Jz2_{jz_s}"] = round(float((rec["Smid_e"] - m0_mid) / (jz * jz)), 3)
        collapse_table.append(row)
        print(" ", row)

    # Also compute t=45, 50 bulk excess using Jz=0.00 D=256 baseline
    p0_mps = {r["t"]: np.array(r["profile_e"], dtype=float) for r in wj["mps_D256"]["0.00"]}
    for t in [45, 50]:
        s0 = p0_mps[t]
        lo, hi = len(s0) // 3, (2 * len(s0)) // 3
        m0 = float(s0[lo:hi].mean())
        m0_mid = float(s0[len(s0) // 2])
        row = {"t": t, "FF_bulk_mps": round(m0, 5)}
        for jz_s in ["0.05", "0.10", "0.20", "0.35"]:
            jz = float(jz_s)
            rec = [r for r in wj["mps_D256"][jz_s] if r["t"] == t][0]
            if "profile_e" in rec:
                sj = np.array(rec["profile_e"], dtype=float)
                row[f"dS_bulk_ov_Jz2_{jz_s}"] = round(float((sj[lo:hi].mean() - m0) / (jz * jz)), 3)
            row[f"dS_mid_ov_Jz2_{jz_s}"] = round(float((rec["Smid_e"] - m0_mid) / (jz * jz)), 3)
        collapse_table.append(row)
        print(" ", row)

    # 3. D-convergence diffs
    d_diffs = {}
    for name in ["DU_eps0.05_Jz1.0", "XXX_eps-0.05", "K0_eps0.05", "K0_eps0.10",
                 "Gapless_eps0.05_Jz0.20", "Gapless_eps0.05_Jz0.35",
                 "Gapped_J0.1_Jz0.5", "J0.5_Jz0.20", "J0.5_Jz0.10"]:
        d256 = {r["t"]: r for r in conv[name]["D=256"]}
        d512 = {r["t"]: r for r in conv[name]["D=512"]}
        rows = []
        for t in sorted(set(d256) & set(d512)):
            rows.append({
                "t": t,
                "S_256": d256[t]["Smax_e"],
                "S_512": d512[t]["Smax_e"],
                "diff": round(d512[t]["Smax_e"] - d256[t]["Smax_e"], 6),
                "te_256": max(d256[t]["te_e"], d256[t]["te_o"]),
                "te_512": max(d512[t]["te_e"], d512[t]["te_o"]),
            })
        d_diffs[name] = rows

    out_json = {"fits": fits, "weak_jz_collapse": collapse_table, "d_convergence_512_vs_256": d_diffs}
    (DIR / "fits_summary.json").write_text(json.dumps(out_json, indent=2))
    print(f"\nWrote {DIR / 'fits_summary.json'}")

    # ---------------- Figure 1: Fundamental domain + Regimes A-D vs dimerized controls ----------------
    plt.rcParams.update({"font.size": 9.5, "axes.grid": True, "grid.alpha": 0.25})
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 4.5), gridspec_kw={"width_ratios": [1.0, 1.25]})

    dm = data["domain_map_t7_D512"]
    Jg = np.array(dm["J"])
    Jzg = np.array(dm["Jz"])
    Z = np.array(dm["Se_t7"])
    im = ax1.pcolormesh(Jzg, Jg, Z, shading="nearest", cmap="magma")
    cb = fig.colorbar(im, ax=ax1, pad=0.03)
    cb.set_label(r"$S_{\max}^{\mathrm{even}}(t=7)$ [nats]")
    # Plot XXX line J=Jz and DU/FF/Ising boundaries
    line = np.linspace(0, np.pi / 4, 100)
    ax1.plot(line, line, "w--", lw=1.2, label=r"XXX ($\Delta=1$)")
    ax1.plot([0.5708], [0.7354], "co", ms=6, mec="k", label=r"2112.14264 Fig. 2(c)")
    ax1.plot([0.7854, 0.7854], [0.5, 0.3927], "gs", ms=5, mec="k", label=r"$K=0$ ridge")
    ax1.plot([0.20, 0.35], [0.7354, 0.7354], "y^", ms=5.5, mec="k", label=r"Weak $J_z$")
    ax1.plot([0.5], [0.1], "wD", ms=5, mec="k", label=r"Gapped Ising")
    ax1.plot([0.2], [0.5], "rP", ms=6, mec="k", label=r"$(0.5, 0.2)$")
    ax1.set_xlim(0, np.pi / 4 + 0.04)
    ax1.set_ylim(0.05, np.pi / 4)
    ax1.set_xlabel(r"$J_z$ (fundamental domain $[0, \pi/4]$)")
    ax1.set_ylabel(r"$J$ (fundamental domain $[0, \pi/4]$)")
    ax1.set_title(r"Exact $S_{\max}(t=7)$ across $[0,\pi/4]^2$ (Thm. 1)")
    ax1.legend(loc="lower left", fontsize=7.2, framealpha=0.85)
    ax1.grid(False)

    # Panel 2: Smax(t) across regimes vs non-integrable dimerized controls
    def xy(rows):
        return [r["t"] for r in rows], [r["Smax_e"] for r in rows]

    t_, y_ = xy(conv["DU_eps0.05_Jz1.0"]["D=512"])
    ax2.plot(t_, y_, "o-", color="#0099aa", lw=1.8, ms=4, label=r"DU+0.05, $J_z=1$ ($\Delta=0.91$, $D=512$)")
    t_, y_ = xy(conv["XXX_eps-0.05"]["D=512"])
    ax2.plot(t_, y_, "s-", color="#d62728", lw=1.8, ms=4, label=r"XXX $\epsilon=-0.05$ ($\Delta=1$, $D=512$)")
    t_, y_ = xy(conv["K0_eps0.05"]["D=512"])
    ax2.plot(t_, y_, "^-", color="#2ca02c", lw=1.8, ms=4, label=r"$K=0, \epsilon=0.05$ ($\Delta=1.005$, $D=512$)")
    t_, y_ = xy(conv["Gapless_eps0.05_Jz0.35"]["D=512"])
    ax2.plot(t_, y_, "v-", color="#ff7f0e", lw=1.7, ms=4, label=r"$\epsilon=-0.05, J_z=0.35$ ($D=512$)")
    t_, y_ = xy(conv["Gapless_eps0.05_Jz0.20"]["D=256"])
    ax2.plot(t_, y_, "d-", color="#e3a000", lw=1.5, ms=3.5, label=r"$\epsilon=-0.05, J_z=0.20$ ($D=256$)")
    t_, y_ = xy(conv["J0.5_Jz0.20"]["D=512"])
    ax2.plot(t_, y_, "P-", color="#9467bd", lw=1.6, ms=4.5, label=r"$J=0.5, J_z=0.20$ ($D=512$)")
    t_, y_ = xy(conv["Gapped_J0.1_Jz0.5"]["D=512"])
    ax2.plot(t_, y_, "D-", color="#1f77b4", lw=1.6, ms=3.5, label=r"Gapped $(0.1, 0.5)$ ($D=512$)")
    t_, y_ = xy(wj["mps_D256"]["0.00"])
    ax2.plot(t_, y_, ":", color="k", lw=1.5, label=r"Free fermion $\epsilon=-0.05, J_z=0$")
    # Non-integrable controls
    t_, y_ = xy(data["dimerized_controls_D256"]["dimer_J0.5_Jz0.20_0.60"])
    ax2.plot(t_, y_, "--", color="#555555", lw=1.4, label=r"Non-int. dimer $(0.5; 0.2/0.6)$, te$\approx$0.19")
    t_, y_ = xy(data["dimerized_controls_D256"]["dimer_J0.7354_Jz0.7354_0.3354"])
    ax2.plot(t_, y_, "-.", color="#8c564b", lw=1.4, label=r"Non-int. dimer $(0.735; 0.735/0.335)$, te$\approx$0.06")

    ax2.set_xlabel(r"Floquet steps $t$")
    ax2.set_ylabel(r"$S_{\max}^{\mathrm{even}}(t)$ [nats]")
    ax2.set_title(r"Temporal entanglement across XXZ regimes vs chaotic controls")
    ax2.set_xlim(4, 62)
    ax2.set_ylim(0, 4.0)
    ax2.legend(loc="upper left", bbox_to_anchor=(1.02, 1.0), fontsize=7.3, ncol=1, framealpha=0.95)

    fig.tight_layout()
    fig.savefig(DIR / "fig1_domain_and_regimes.png", dpi=170)
    plt.close(fig)

    # ---------------- Figure 2: Weak-Jz collapse + peak switch + D-convergence + Thm 2 ----------------
    fig, ((b1, b2), (b3, b4)) = plt.subplots(2, 2, figsize=(11.2, 7.6))

    # (a) Weak-Jz mid-cut excess Delta S_mid / Jz^2 collapse
    ts_c = [r["t"] for r in collapse_table]
    for jz_s, col, mk in [("0.05", "#1f77b4", "o"), ("0.10", "#2ca02c", "s"),
                          ("0.20", "#ff7f0e", "^"), ("0.35", "#d62728", "v")]:
        ys_c = [r[f"dS_mid_ov_Jz2_{jz_s}"] for r in collapse_table]
        b1.plot(ts_c, ys_c, f"{mk}-", color=col, lw=1.6, ms=4.5, label=rf"$J_z={jz_s}$")
    b1.set_xlabel(r"Floquet steps $t$")
    b1.set_ylabel(r"$[S_{\mathrm{mid}}(t; J_z) - S_{\mathrm{mid}}(t; 0)] / J_z^2$")
    b1.set_title(r"(a) Weak-$J_z$ bulk excess collapse ($J=\pi/4-0.05$)")
    b1.legend(loc="upper left", fontsize=8)

    # (b) Temporal profile switch at J=pi/4-0.05, Jz=0.20 (D=512 at t=40,45) vs FF
    for t_p, col, ls, lbl in [
        (30, "#2ca02c", "--", r"$J_z=0.20, t=30$ ($D=512$)"),
        (40, "#ff7f0e", "-", r"$J_z=0.20, t=40$ (peak 13/40)"),
        (45, "#d62728", "-", r"$J_z=0.20, t=45$ (peak 22/45)"),
    ]:
        rec = [r for r in wj["mps_D512_jz020"] if r["t"] == t_p][0]
        prof = rec["profile_e"]
        xs = np.arange(1, len(prof) + 1) / t_p
        b2.plot(xs, prof, ls=ls, color=col, lw=1.8, label=lbl)
    prof0 = np.array(wj["mps_D256"]["0.00"][-2]["profile_e"])  # t=45
    b2.plot(np.arange(1, len(prof0) + 1) / 45.0, prof0, ":", color="k", lw=1.5, label=r"$J_z=0, t=45$ (FF)")
    b2.set_xlabel(r"Normalized temporal cut $\tau / t$")
    b2.set_ylabel(r"$S_\tau(t)$ [nats]")
    b2.set_title(r"(b) Competing FF peak vs bulk peak switch ($J_z=0.20$)")
    b2.legend(loc="lower center", fontsize=7.6)

    # (c) D-convergence of |S_512 - S_256| vs max truncation error te
    for name, col, mk, lbl in [
        ("DU_eps0.05_Jz1.0", "#0099aa", "o", r"DU+0.05, $J_z=1$"),
        ("XXX_eps-0.05", "#d62728", "s", r"XXX $\epsilon=-0.05$"),
        ("K0_eps0.05", "#2ca02c", "^", r"$K=0, \epsilon=0.05$"),
        ("K0_eps0.10", "#8c564b", "X", r"$K=0, \epsilon=0.10$"),
        ("Gapless_eps0.05_Jz0.35", "#ff7f0e", "v", r"$\epsilon=-0.05, J_z=0.35$"),
        ("Gapped_J0.1_Jz0.5", "#1f77b4", "D", r"Gapped $(0.1, 0.5)$"),
        ("J0.5_Jz0.20", "#9467bd", "P", r"$(0.5, 0.20)$"),
    ]:
        rows = d_diffs[name]
        xs = [r["te_256"] for r in rows if r["te_256"] > 1e-8 and abs(r["diff"]) > 0]
        ys = [abs(r["diff"]) for r in rows if r["te_256"] > 1e-8 and abs(r["diff"]) > 0]
        if xs:
            b3.loglog(xs, ys, f"{mk}-", color=col, lw=1.4, ms=4.5, label=lbl)
    b3.axvline(1e-2, color="k", ls="--", lw=1.0, alpha=0.7, label=r"$\mathrm{te}=10^{-2}$")
    b3.set_xlabel(r"Max gate truncation error $\mathrm{te}$ at $D=256$")
    b3.set_ylabel(r"$|S_{\max}(D=512) - S_{\max}(D=256)|$ [nats]")
    b3.set_title(r"(c) Bond-dimension convergence diagnostic")
    b3.legend(loc="upper left", fontsize=7.0, ncol=2)

    # (d) Theorem 2 verification: dS/eps^4 vs ln(1/eps) & SWAP-neighborhood eps*t collapse
    vc_path = DIR / "verify_checks.json"
    if vc_path.exists():
        vc = json.loads(vc_path.read_text())
        ps = vc["theorem2"]["p_scaling_t4_K05"]
        eps_v = np.array([r["eps"] for r in ps])
        dS_v = np.array([r["dS_over_eps4"] for r in ps])
        b4.plot(np.log(1.0 / eps_v), dS_v / 1e3, "ko-", lw=1.8, ms=5,
                label=r"$(S_{\mathrm{num}} - S_{\mathrm{Thm.2}}) / (10^3 \epsilon^4)$")
        # Linear fit in ln(1/eps)
        m, c = np.polyfit(np.log(1.0 / eps_v), dS_v / 1e3, 1)
        xline = np.linspace(np.log(1.0 / eps_v).min(), np.log(1.0 / eps_v).max(), 50)
        b4.plot(xline, m * xline + c, "r--", lw=1.2,
                label=rf"Linear fit: ${m:.2f}\ln(1/\epsilon) {c:+.2f}$")
        b4.set_xlabel(r"$\ln(1/\epsilon)$")
        b4.set_ylabel(r"$(S - S_{\mathrm{Thm.2}}) / (10^3 \epsilon^4)$ [nats]")
        b4.set_title(r"(d) Theorem 2 remainder scaling ($t=4, K=0.5, \tau=2$)")
        b4.legend(loc="upper left", fontsize=8)
    else:
        b4.text(0.5, 0.5, "verify_checks.json missing", ha="center", va="center")

    fig.tight_layout()
    fig.savefig(DIR / "fig2_weak_jz_and_convergence.png", dpi=170)
    plt.close(fig)
    print(f"Wrote {DIR / 'fig1_domain_and_regimes.png'} and {DIR / 'fig2_weak_jz_and_convergence.png'}")


if __name__ == "__main__":
    main()
