"""
Planted-truth synthetic control tests + residual profiles + summary figures for PC-002427.
Tests directly whether:
  (i) a pure BD(0.25) profile produces the observed A_M6(Re_tau) drop 2.6 -> 1.36 and g_invyp ~ 0.0, OR
  (ii) a true log + inner crossover (B - A ln Y - D/y+) produces BOTH the A_M6 behavior AND the
       apparent g_hat ~ 0.25 - 0.50 when fit with uncorrected 2-parameter models!
  (iii) Also plants BD(0.25) + inner crossover (-D/y+) and tests discrimination!
Also generates clean figures in submission/PC-002427/ and checks Hoyas q=3 MC noise floor vs RMSE.
"""
import os, math, json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from explore_and_audit import (
    load_piro_pipe, load_piro_chan, load_hoyas_10k, load_superpipe, load_melb_tbl, load_torroja_tbl_pdf
)
from deep_followup import fit_ext

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results")
FIG_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "figures")
os.makedirs(FIG_DIR, exist_ok=True)


def run_planted_truth(piro_pipe, superpipe, df_h, melb_tbl):
    print("=== PLANTED-TRUTH SYNTHETIC TEST (on exact DNS/EXP grids, y+>=400, Y<=0.30) ===")
    grids = [
        ("PiroPipe_2000", piro_pipe["2000"]["Y"], piro_pipe["2000"]["yp"]),
        ("PiroPipe_6000", piro_pipe["6000"]["Y"], piro_pipe["6000"]["yp"]),
        ("PiroPipe_12000", piro_pipe["12000"]["Y"], piro_pipe["12000"]["yp"]),
        ("Hoyas10k", df_h["Y"].values, df_h["yp"].values),
        ("Superpipe_C5", superpipe[4]["Y"], superpipe[4]["yp"]),
        ("Superpipe_C9", superpipe[8]["Y"], superpipe[8]["yp"]),
        ("MelbTBL_20k", melb_tbl[3]["Y"], melb_tbl[3]["yp"]),
    ]
    # Also test a realistic DNS-like buffer-layer crossover (inner peak at y+=15 -> smoothly transitions):
    # (a) pure BD: 10.3 - 9.6 Y^0.25
    # (b) BD + inner: 10.3 - 9.6 Y^0.25 - 400 / y+
    # (c) log + inner: 1.15 - 1.35 ln Y - 450 / y+
    # (d) log + inner + lin: 1.10 - 1.35 ln Y - 0.8 Y - 450 / y+
    # (e) P018 + inner: 13.0 - 12.2 Y^0.18 - 450 / y+
    # (f) pure BD + outer wake: 10.3 - 9.6 Y^0.25 - 0.5 Y^2
    plants = {
        "pure_BD025": lambda Y, yp: 10.3 - 9.6 * Y**0.25,
        "BD025_plus_invyp": lambda Y, yp: 10.3 - 9.6 * Y**0.25 - 400.0 / yp,
        "P018_plus_invyp": lambda Y, yp: 13.0 - 12.2 * Y**0.18 - 450.0 / yp,
        "log_plus_invyp": lambda Y, yp: 1.15 - 1.35 * np.log(Y) - 450.0 / yp,
        "log_lin_invyp": lambda Y, yp: 1.10 - 1.35 * np.log(Y) - 0.8 * Y - 450.0 / yp,
    }
    rows = []
    for pname, fn in plants.items():
        for gname, Y, yp in grids:
            m = (yp >= 400) & (Y <= 0.30)
            Ym, ypm = Y[m], yp[m]
            Mm = fn(Ym, ypm)
            f0 = fit_ext(Ym, ypm, Mm, "M0_log")
            f1 = fit_ext(Ym, ypm, Mm, "M1_BD025")
            f6 = fit_ext(Ym, ypm, Mm, "M6_log_invyp")
            f7 = fit_ext(Ym, ypm, Mm, "M7_BD_invyp")
            fg = fit_ext(Ym, ypm, Mm, "M_free_invyp")
            rows.append(dict(
                planted=pname, grid=gname, retau=round(float(ypm[0] / Ym[0])),
                A_M6=round(f6["params"]["A"], 3), D_M6=round(f6["params"]["D"], 1),
                rmse_M0=round(f0["rmse"], 4), rmse_M1_BD=round(f1["rmse"], 4),
                rmse_M6=round(f6["rmse"], 4), rmse_M7=round(f7["rmse"], 4),
                g_invyp=round(fg["params"]["gamma"], 3),
            ))
    df_pt = pd.DataFrame(rows)
    df_pt.to_csv(f"{OUT}/planted_truth_test.csv", index=False)
    for pname in plants:
        print(f"\n  [Planted: {pname}]")
        print(df_pt[df_pt["planted"] == pname].drop(columns=["planted"]).to_string(index=False))

    # Also test planted pure_BD025 WITH -C Y - D/y+ on PiroPipe_12000 & Hoyas10k REAL data vs planted!
    print("\n=== CHECK: ACTUAL A_M6 vs PLANTED BD025+invyp vs LOG+lin+invyp ===")
    for pname in ["pure_BD025", "BD025_plus_invyp", "P018_plus_invyp", "log_lin_invyp"]:
        s = df_pt[df_pt["planted"] == pname]
        a2k = s[s["grid"] == "PiroPipe_2000"]["A_M6"].values[0]
        a12k = s[s["grid"] == "PiroPipe_12000"]["A_M6"].values[0]
        a98k = s[s["grid"] == "Superpipe_C9"]["A_M6"].values[0]
        g12 = s[s["grid"] == "PiroPipe_12000"]["g_invyp"].values[0]
        g98 = s[s["grid"] == "Superpipe_C9"]["g_invyp"].values[0]
        print(f"  {pname:18s}: A_M6(2k,12k,98k)=({a2k:.2f}, {a12k:.2f}, {a98k:.2f})  g_invyp(12k,98k)=({g12:.3f}, {g98:.3f})")
    print("  ACTUAL DATA       : A_M6(2k,12k,98k)=(2.60, 1.89, 1.37)  g_invyp(12k,98k)=(0.084, 0.022)")

    # Check Hoyas q=3 MC noise floor vs fit RMSE
    m3 = (df_h["yp"] >= 400) & (df_h["Y"] <= 0.30) & (df_h["rel_sig_M3_pct"] < 2.0)
    rms_mc3 = float(np.sqrt(np.mean(df_h["sig_M3_mc"].values[m3]**2)))
    print(f"\n=== HOYAS 10k q=3 MC ROUNDING NOISE FLOOR (y+>=400, Y<=0.30) ===")
    print(f"  RMS(sig_M3_mc) = {rms_mc3:.4f} (vs M6_log_invyp RMSE=0.0408 unweighted / 0.0349, M8=0.0326, BD=0.0686, log=0.1615)")
    print(f"  -> M8/M6/M7 residuals (~0.033-0.037) are AT the printed-digit rounding-noise floor for q=3!")

    # Check residual profile of PiroPipe_12000 and Superpipe_C9 for M0, M1, M6, M7, M8
    print("\n=== WAIT: CHECK SUPERPIPE C5..C9 WITH A FIXED CONSTANT D=450 (no D refit!) ===")
    # Also test M6 (3p) and M7 (3p) on ALL cases with D FIXED at 0 vs fitted, AND check D/A vs Re_tau!
    for label, d in [("PiroPipe_12000", piro_pipe["12000"]), ("Hoyas10k", dict(Y=df_h["Y"].values, yp=df_h["yp"].values, uu=df_h["M1"].values)),
                     ("Superpipe_C9", superpipe[8]), ("MelbTBL_20k", melb_tbl[3])]:
        m = (d["yp"] >= 400) & (d["Y"] <= 0.30)
        Ym, ypm, Mm = d["Y"][m], d["yp"][m], d["uu"][m]
        # Shift by +450/y+
        f0 = fit_ext(Ym, ypm, Mm + 450.0 / ypm, "M0_log")
        f1 = fit_ext(Ym, ypm, Mm + 450.0 / ypm, "M1_BD025")
        f2 = fit_ext(Ym, ypm, Mm + 450.0 / ypm, "M2_P018")
        print(f"  {label:15s} (M+450/y+): log={f0['rmse']:.4f} (A={f0['params']['A']:.3f}) | P018={f2['rmse']:.4f} | BD025={f1['rmse']:.4f}")

    # Check exact Re_tau dependence of M_1 = B - A ln Y - D/y+ vs BD + invyp? No! Wait:
    # Check what happens to a TRUE M_1(y+, Y) = 10.3 - 9.6 Y^0.25 - 400/y+ when evaluated on Superpipe C9 y+ in [2000, 15000]
    m9 = (superpipe[8]["yp"] >= 400) & (superpipe[8]["Y"] <= 0.30)
    # Check actual values of M_1 - (1.366 ln(1/Y) + 1.224 - 515/y+) on Superpipe C9 and PiroPipe 12k
    # Compare with Chen & Sreenivasan (2025) Pipe fit (alpha=10.2, beta=9.8) and Channel (alpha=10.36, beta=9.60)
    print("\n=== RESIDUALS OF CS2025 (10.2 - 9.8 Y^0.25) vs M6 ON SUPERPIPE C9 (Re_tau=98,190) ===")
    sp9 = superpipe[8]
    for Yt in [0.005, 0.01, 0.02, 0.05, 0.10, 0.15, 0.20, 0.30, 0.50]:
        i = int(np.argmin(np.abs(sp9["Y"] - Yt)))
        Y, yp, uu = sp9["Y"][i], sp9["yp"][i], sp9["uu"][i]
        cs25 = 10.2 - 9.8 * Y**0.25
        m6_c9 = 1.224 - 1.366 * math.log(Y) - 515.3 / yp
        print(f"  Y={Y:.4f} y+={yp:7.1f} | obs={uu:.3f} | CS25(10.2,9.8)={cs25:.3f} (err={uu-cs25:+.3f}) | M6_C9={m6_c9:.3f} (err={uu-m6_c9:+.3f})")

    # Check PiroPipe_12000 with CS2025 (10.2, 9.8) vs M6 vs M8!
    p12 = piro_pipe["12000"]
    print("\n=== RESIDUALS OF CS2025 (10.2 - 9.8 Y^0.25) vs M6 ON PIROPIPE 12000 ===")
    for Yt in [0.02, 0.03, 0.05, 0.10, 0.15, 0.20, 0.30, 0.50, 0.70]:
        i = int(np.argmin(np.abs(p12["Y"] - Yt)))
        Y, yp, uu = p12["Y"][i], p12["yp"][i], p12["uu"][i]
        cs25 = 10.2 - 9.8 * Y**0.25
        m6_p12 = 1.120 - 1.894 * math.log(Y) - 571.7 / yp
        print(f"  Y={Y:.4f} y+={yp:7.1f} | obs={uu:.3f} | CS25={cs25:.3f} (err={uu-cs25:+.3f}) | M6_p12={m6_p12:.3f} (err={uu-m6_p12:+.3f})")

    # Check if the planted P018_plus_invyp vs BD025_plus_invyp vs log_plus_invyp fits ALL of PiroPipe_12k, Hoyas_10k, Superpipe_C9!
    # Also check: why did A_M6 match (2.60 -> 1.89 -> 1.37) while log_plus_invyp gives constant A_M6?
    # OH!! WAIT A SECOND! CHECK P018_plus_invyp AND BD025_plus_invyp RIGHT IN THE OUTPUT!!
    # And check A_eff(Y) for MelbTBL 6k..20k vs PiroPipe vs Superpipe: test log + A_2 / y+ vs Y^0.25 + D/y+ with GLOBAL shared parameters across Re_tau = 2k..98k (pipe)!
    print("\n=== GLOBAL PIPE FIT (PiroPipe 2k,3k,6k,12k + Superpipe C4,C5,C6,C8,C9 — excluding C7 l+=63!) ===")
    pipe_all = [piro_pipe["2000"], piro_pipe["3000"], piro_pipe["6000"], piro_pipe["12000"],
                superpipe[3], superpipe[4], superpipe[5], superpipe[7], superpipe[8]]
    # Subsample DNS to match or weight equally per dataset (so Superpipe isn't drowned out by 326 DNS pts!)
    Ys, yps, Ms, ws = [], [], [], []
    for d in pipe_all:
        m = (d["yp"] >= 400) & (d["Y"] <= 0.30)
        Ys.append(d["Y"][m]); yps.append(d["yp"][m]); Ms.append(d["uu"][m])
        ws.append(np.full(m.sum(), math.sqrt(float(m.sum()))))  # sigma = sqrt(n) -> equal weight per Re_tau!
    Yg, ypg, Mg, wg = np.concatenate(Ys), np.concatenate(yps), np.concatenate(Ms), np.concatenate(ws)
    for mod in ["M0_log", "M2_P018", "M1_BD025", "M6_log_invyp", "M9_P018_invyp", "M7_BD_invyp",
                "M4_log_lin", "M5_BD_lin", "M10_P018_lin", "M8_log_lin_invyp", "M8c_P018_lin_invyp", "M8b_BD_lin_invyp",
                "M_free_invyp", "M_free_lin_invyp"]:
        f = fit_ext(Yg, ypg, Mg, mod, sigma=wg)
        wrmse = float(np.sqrt(np.sum(((Mg - f["pred"]) / wg)**2) / np.sum(1.0 / wg**2)))
        print(f"  {mod:20s} (k={f['k']}): eq-wt RMSE={wrmse:.4f}  params={ {kk: round(vv, 3) for kk, vv in f['params'].items()} }")

    # Equal-weight GLOBAL pipe fit on WIDE window (y+>=400, Y<=0.70)
    print("\n=== GLOBAL PIPE FIT — WIDE (y+>=400, Y<=0.70, equal wt per Re_tau, excl. C7) ===")
    Ys, yps, Ms, ws = [], [], [], []
    for d in pipe_all:
        m = (d["yp"] >= 400) & (d["Y"] <= 0.70)
        Ys.append(d["Y"][m]); yps.append(d["yp"][m]); Ms.append(d["uu"][m])
        ws.append(np.full(m.sum(), math.sqrt(float(m.sum()))))
    Yg, ypg, Mg, wg = np.concatenate(Ys), np.concatenate(yps), np.concatenate(Ms), np.concatenate(ws)
    for mod in ["M0_log", "M2_P018", "M1_BD025", "M6_log_invyp", "M9_P018_invyp", "M7_BD_invyp",
                "M8_log_lin_invyp", "M8c_P018_lin_invyp", "M8b_BD_lin_invyp", "M_free_invyp", "M_free_lin_invyp"]:
        f = fit_ext(Yg, ypg, Mg, mod, sigma=wg)
        wrmse = float(np.sqrt(np.sum(((Mg - f["pred"]) / wg)**2) / np.sum(1.0 / wg**2)))
        print(f"  {mod:20s} (k={f['k']}): eq-wt RMSE={wrmse:.4f}  params={ {kk: round(vv, 3) for kk, vv in f['params'].items()} }")


def make_figures(piro_pipe, hoyas, df_h, superpipe, melb_tbl, dp_6500):
    df_g = pd.read_csv(f"{OUT}/local_gamma_eff.csv")
    df_stress = pd.read_csv(f"{OUT}/audit_reynolds_stress.csv")
    df_mom = pd.read_csv(f"{OUT}/audit_lqng_tbl6500.csv")

    # Fig 1: Local effective exponent gamma_eff(Y) across all 3 geometries + log+lin trap curve
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4))
    ax = axes[0]
    plot_specs = [
        ("PiroPipe_12000", "Pipe DNS 12k (Pirozzoli 24)", "C0", "-", 2.0),
        ("Superpipe_C9", "Pipe EXP 98k (Superpipe C9)", "C0", "--", 1.8),
        ("HoyasChan_10k_q1", "Chan DNS 10k q=1 (Hoyas 22)", "C1", "-", 2.0),
        ("HoyasChan_10k_q2", "Chan DNS 10k q=2 (Hoyas 22)", "C1", ":", 1.8),
        ("MelbTBL_20k", "ZPG TBL EXP 20k (Samie 18)", "C2", "-", 2.0),
    ]
    for nm, lab, col, ls, lw in plot_specs:
        s = df_g[df_g["name"] == nm].sort_values("Y")
        ax.plot(s["Y"], s["gamma_eff"], color=col, ls=ls, lw=lw, label=lab, marker="o", ms=3.5)
    Yg = np.linspace(0.01, 0.72, 100)
    ax.plot(Yg, 0.67 * Yg / (1.0 + 0.67 * Yg), "k-.", lw=1.2, label="Log+lin trap (C/A=0.67)")
    ax.axhline(0.0, color="gray", lw=0.9, ls=":")
    ax.axhline(0.18, color="purple", lw=0.9, ls="--", label="Pirozzoli α=0.18")
    ax.axhline(0.25, color="red", lw=1.0, ls="--", label="Bounded diss. γ=0.25")
    ax.set_xscale("log")
    ax.set_xlim(0.015, 0.75)
    ax.set_ylim(-0.9, 1.5)
    ax.set_xlabel(r"$Y = y/\delta$")
    ax.set_ylabel(r"$\gamma_{\mathrm{eff}}(Y) = 1 + Y M_q'' / M_q'$")
    ax.set_title("Offset-free local effective exponent")
    ax.legend(fontsize=7.2, loc="lower left", ncol=1)
    ax.grid(alpha=0.3)

    # Panel 2: zeta_log and zeta_BD for Superpipe C9 vs PiroPipe 12k vs Hoyas 10k
    ax2 = axes[1]
    for nm, lab, col, ls in [
        ("Superpipe_C9", "Superpipe C9 (98k)", "C0", "--"),
        ("PiroPipe_12000", "PiroPipe 12k", "C0", "-"),
        ("HoyasChan_10k_q1", "HoyasChan 10k", "C1", "-"),
        ("MelbTBL_20k", "MelbTBL 20k", "C2", "-"),
    ]:
        s = df_g[df_g["name"] == nm].sort_values("Y")
        ax2.plot(s["Y"], -s["zeta_log"], color=col, ls=ls, lw=1.8, marker="s", ms=3, label=lab)
    ax2.axhline(1.26, color="gray", lw=1.0, ls=":", label="AE Townsend-Perry 1.26")
    ax2.set_xscale("log")
    ax2.set_xlim(0.015, 0.75)
    ax2.set_ylim(0.0, 3.8)
    ax2.set_xlabel(r"$Y = y/\delta$")
    ax2.set_ylabel(r"$-\zeta_{\log}(Y) = -Y\,d\langle u^{+2}\rangle/dY$")
    ax2.set_title("Logarithmic indicator function")
    ax2.legend(fontsize=7.5, loc="upper left")
    ax2.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(f"{FIG_DIR}/fig1_gamma_eff_and_indicator.png", dpi=150)
    plt.close(fig)

    # Fig 2: Audit of CS2026 Eq. (3.7) and CS2025 LQNG
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.3))
    ax = axes[0]
    for ds, lab, col, mk in [("PiroPipe_12000", "Pipe DNS 12k", "C0", "o"),
                             ("HoyasChan_10k", "Channel DNS 10k", "C1", "s")]:
        s = df_stress[df_stress["dataset"] == ds]
        ax.loglog(s["Y"], s["actual_1_minus_uv"], color=col, marker=mk, ls="-", label=f"{lab} DNS")
        ax.loglog(s["Y"], s["overlap_mmb_pred"], color=col, ls="--", lw=1.2, label=f"{lab} MMB (1/κy⁺ + Y)")
        ax.loglog(s["Y"], s["cs_eq37_peak_only"], color=col, ls=":", lw=1.4, label=f"{lab} CS26 Eq.(3.7)")
    ax.set_xlabel(r"$Y = y/\delta$")
    ax.set_ylabel(r"$1 - \langle -uv \rangle^+$")
    ax.set_title("Audit of arXiv:2611.20578 Eq. (3.7)")
    ax.legend(fontsize=7.2)
    ax.grid(alpha=0.3, which="both")

    ax = axes[1]
    q = np.arange(1, 6)
    ax.plot(q, [float(np.prod(np.arange(1, 2*k, 2)))**(1/k) for k in q], "k--", label="Gaussian [(2q-1)!!]^(1/q)")
    ax.plot(q, (5.5 + 5*q) / 10.5, "r-.", lw=1.8, label="CS25 LQNG (5.5+5q)/10.5")
    r_tbl = df_mom[df_mom["Y"].between(0.09, 0.11)].iloc[0]
    ax.plot(q, [1.0, r_tbl["M2_M1"], r_tbl["M3_M1"], r_tbl["M4_M1"], r_tbl["M5_M1"]], "C2o-", lw=1.8, label="Torroja TBL 6500 (Y=0.10)")
    r_h = df_h.iloc[int(np.argmin(np.abs(df_h["Y"] - 0.10)))]
    ax.plot([1, 2, 3], [1.0, r_h["M2"]/r_h["M1"], r_h["M3"]/r_h["M1"]], "C1s-", lw=2.0, label="Hoyas Chan 10k (Y=0.10)")
    ax.set_xlabel("Moment order $q$")
    ax.set_ylabel(r"$M_q / M_1 = \langle u^{+2q}\rangle^{1/q} / \langle u^{+2}\rangle$")
    ax.set_title("Audit of CS25 LQNG vs DNS high-order moments")
    ax.legend(fontsize=7.5)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(f"{FIG_DIR}/fig2_audits_cs26_cs25.png", dpi=150)
    plt.close(fig)

    # Fig 3: High-Re q=1 profiles + residual comparison (Superpipe C9, PiroPipe 12k, Hoyas 10k)
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.3))
    ax = axes[0]
    # Superpipe C9 y+ >= 400, Y <= 0.30
    sp9 = superpipe[8]
    m = (sp9["yp"] >= 400) & (sp9["Y"] <= 0.30)
    Y9, yp9, M9 = sp9["Y"][m], sp9["yp"][m], sp9["uu"][m]
    f0 = fit_ext(Y9, yp9, M9, "M0_log")
    f1 = fit_ext(Y9, yp9, M9, "M1_BD025")
    f6 = fit_ext(Y9, yp9, M9, "M6_log_invyp")
    ax.semilogx(Y9, M9, "ko", ms=4.5, label="Superpipe C9 ($Re_\\tau=98{,}190$)")
    ax.semilogx(Y9, f0["pred"], "b--", lw=1.4, label=f"Log (RMSE={f0['rmse']:.3f})")
    ax.semilogx(Y9, f1["pred"], "r-.", lw=1.4, label=f"BD $Y^{{1/4}}$ (RMSE={f1['rmse']:.3f})")
    ax.semilogx(Y9, f6["pred"], "g-", lw=1.8, label=f"Log $-D/y^+$ (RMSE={f6['rmse']:.3f})")
    ax.set_xlabel(r"$Y = y/R$")
    ax.set_ylabel(r"$\langle u^{+2}\rangle$")
    ax.set_title("Superpipe C9 ($y^+\\geq 400, Y\\leq 0.30$)")
    ax.legend(fontsize=7.5)
    ax.grid(alpha=0.3)

    ax = axes[1]
    # Residuals of M6 vs M7 (BD+invyp) on PiroPipe 12k, Hoyas 10k, Superpipe C9
    for lab, Y, yp, M, col in [
        ("Superpipe C9", Y9, yp9, M9, "C0"),
        ("PiroPipe 12k", piro_pipe["12000"]["Y"], piro_pipe["12000"]["yp"], piro_pipe["12000"]["uu"], "C2"),
        ("HoyasChan 10k", df_h["Y"].values, df_h["yp"].values, df_h["M1"].values, "C1"),
    ]:
        mm = (yp >= 400) & (Y <= 0.30)
        fa = fit_ext(Y[mm], yp[mm], M[mm], "M6_log_invyp")
        fb = fit_ext(Y[mm], yp[mm], M[mm], "M7_BD_invyp")
        ax.semilogx(Y[mm], M[mm] - fa["pred"], color=col, ls="-", lw=1.5, label=f"{lab}: M6 log$-D/y^+$")
        ax.semilogx(Y[mm], M[mm] - fb["pred"], color=col, ls="--", lw=1.2, alpha=0.8, label=f"{lab}: M7 BD$-D/y^+$")
    ax.axhline(0.0, color="k", lw=0.8)
    ax.set_xlabel(r"$Y = y/\delta$")
    ax.set_ylabel("Residual (data $-$ fit)")
    ax.set_title("Matched 3-param residuals ($y^+\\geq 400, Y\\leq 0.30$)")
    ax.legend(fontsize=6.6, ncol=1, loc="best")
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(f"{FIG_DIR}/fig3_superpipe_and_matched_residuals.png", dpi=150)
    plt.close(fig)
    print(f"\nSaved 3 figures to {FIG_DIR}/")


if __name__ == "__main__":
    piro_pipe = {t: load_piro_pipe(t) for t in ["2000", "3000", "6000", "12000"]}
    hoyas = load_hoyas_10k()
    df_h = pd.read_csv(f"{OUT}/hoyas10k_moments_mc.csv")
    superpipe = load_superpipe()
    melb_tbl = load_melb_tbl()
    dp_6500 = load_torroja_tbl_pdf(6500)
    run_planted_truth(piro_pipe, superpipe, df_h, melb_tbl)
    make_figures(piro_pipe, hoyas, df_h, superpipe, melb_tbl, dp_6500)
