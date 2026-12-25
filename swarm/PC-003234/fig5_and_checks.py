#!/usr/bin/env python3
"""
Generate Fig 5 and extra statistical checks (updated after verifier audit #31):
  (a) Tri-representation comparison on deduplicated Glycerol (200-202 K).
  (b) ALL 17 non-oligomer liquids (incl. DHIQ, Squalane, TPE + 5 GlyWat):
      dielectric eps'', shear G'', retardation compliance J''_ret, raw fluidity
      beta_phi, AND 1/eta0-subtracted retarded fluidity beta_phi_ret (legend
      placed cleanly outside plot so no point is occluded!).
  (c) High-pressure isochronal effect: 126HT broadens vs 5PPE low-fmax flat.
  (d) Temperature windows: DC704 TTS plateau + crossover vs Glycerol/126HT drift,
      reporting Durbin-Watson statistic and quadratic-term p-value (autocorrelation
      aware) plus Fisher exact test for apolar vdW GG(2,0.5) vs KWW(0.67).
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import argparse
import csv
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
import load_roskilde as lr
import analyze_roskilde as ar
import shear_compliance_test as sct

ROOT = Path(__file__).resolve().parent
RES = ROOT / "results"
FIG = ROOT / "figures"
FIG.mkdir(parents=True, exist_ok=True)


def durbin_watson(resid):
    r = np.asarray(resid, dtype=float)
    return float(np.sum(np.diff(r) ** 2) / max(np.sum(r ** 2), 1e-30))


def lin_and_quad_diag(xs, ys):
    xs = np.asarray(xs, dtype=float)
    ys = np.asarray(ys, dtype=float)
    n = len(xs)
    lr_res = stats.linregress(xs, ys)
    lin_resid = ys - (lr_res.slope * xs + lr_res.intercept)
    dw = durbin_watson(lin_resid)
    # Quadratic OLS t-test on centered x
    xc = xs - np.mean(xs)
    X = np.column_stack([np.ones(n), xc, xc ** 2])
    beta, _, _, _ = np.linalg.lstsq(X, ys, rcond=None)
    q_resid = ys - X @ beta
    dof = n - 3
    quad_p = None
    if dof >= 1:
        s2 = float(np.sum(q_resid ** 2) / dof)
        cov = s2 * np.linalg.inv(X.T @ X)
        se_q = float(np.sqrt(max(cov[2, 2], 1e-30)))
        t_q = float(beta[2] / se_q)
        quad_p = float(2.0 * stats.t.sf(abs(t_q), dof))
    return {
        "n": int(n),
        "fmax_range": [round(float(xs.min()), 4), round(float(xs.max()), 4)],
        "beta_range": [round(float(ys.min()), 4), round(float(ys.max()), 4)],
        "slope": round(float(lr_res.slope), 5),
        "stderr": round(float(lr_res.stderr), 5),
        "durbin_watson": round(dw, 3),
        "quad_coeff": round(float(beta[2]), 5),
        "quad_p": float(f"{quad_p:.3e}") if quad_p is not None else None,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", type=Path, default=Path(".tmp/PC-003234"))
    args = ap.parse_args()
    lib = ar.ModelLibrary(cache_path=args.data_dir / "model_lib_cache.npz")
    recs = lr.load_all(args.data_dir / "extracted")

    fig, axes = plt.subplots(2, 2, figsize=(13.4, 10.6))

    # (a) Glycerol tri-representation at matched relaxation time (T~200-202 K)
    ax = axes[0, 0]
    g_diel = [r for r in recs if r.liquid == "Glycerol" and r.modality == "diel" and abs(r.temp_K - 200.0) < 1.0][0]
    g_sh = [r for r in recs if r.liquid == "Glycerol" and r.modality == "shear_G" and abs(r.temp_K - 202.0) < 0.5][0]
    md, _ = ar.extract_peak_and_metrics(g_diel)
    ms, _ = ar.extract_peak_and_metrics(g_sh)
    jout = sct.extract_jret(g_sh)
    mj, _ = ar.extract_peak_and_metrics(jout[0])
    ax.plot(md["_dl"], md["_lyn"], "b-", lw=2.0, label=rf"Diel $\varepsilon''$ ({g_diel.temp_K:.1f} K)")
    ax.plot(ms["_dl"], ms["_lyn"], "r-", lw=2.0, label=rf"Shear $G''$ ({g_sh.temp_K:.1f} K)")
    ax.plot(mj["_dl"], mj["_lyn"], color="tab:purple", ls="-", lw=2.1, label=rf"Ret. Compliance $J''_{{\rm ret}}$ ({g_sh.temp_K:.1f} K)")
    ax.plot(lib.dl, lib.gg_050, "k--", lw=1.5, label=r"GG($\alpha=2,\beta=0.50$)")
    ax.plot(lib.dl, lib.kww_067, "g:", lw=1.6, label=r"KWW($\beta_K=0.67$)")
    ax.set_xlim(-1.4, 2.5)
    ax.set_ylim(-1.9, 0.12)
    ax.set_xlabel(r"$\log_{10}(\nu / \nu_{\max})$")
    ax.set_ylabel(r"$\log_{10}(\chi'' / \chi''_{\max})$")
    ax.set_title(r"(a) Glycerol: Cross-Corr ($\varepsilon''$) vs Modulus ($G''$) vs Compliance ($J''_{\rm ret}$)")
    ax.legend(fontsize=7.8, loc="lower left")
    ax.grid(alpha=0.25)

    # (b) ALL 17 non-oligomer liquids: diel, G'', J''_ret, raw beta_phi, and retarded beta_phi_ret
    ax = axes[0, 1]
    j_full = json.load(open(RES / "shear_G_vs_Jret_summary.json"))
    j_sum = j_full["per_liquid"]
    l_sum = {(r["liquid"], r["modality"]): r for r in csv.DictReader(open(RES / "liquid_modality_summary.csv"))}
    order = ["5PPE", "DC704", "DHIQ", "Squalane", "TPE", "DBP", "DEP", "TPG", "PG", "Glycerol", "126HT", "mTol",
             "GlyWat03", "GlyWat05", "GlyWat06", "GlyWat07", "GlyWat08"]
    liqs_b = [l for l in order if l in j_sum]
    xp = np.arange(len(liqs_b))
    d_v = [float(l_sum[(l, "diel")]["med_beta_GG2"]) if (l, "diel") in l_sum else np.nan for l in liqs_b]
    g_v = [j_sum[l]["med_G_beta_GG2"] for l in liqs_b]
    j_v = [j_sum[l]["med_Jret_beta_GG2"] for l in liqs_b]
    phi_raw = [j_sum[l]["med_beta_fluidity"] if j_sum[l]["med_beta_fluidity"] is not None else np.nan for l in liqs_b]
    phi_ret = [j_sum[l]["med_beta_fluidity_ret"] if j_sum[l]["med_beta_fluidity_ret"] is not None else np.nan for l in liqs_b]
    ax.scatter(xp, d_v, c="b", marker="o", s=46, label=r"Diel $\varepsilon''$: $\beta_{\rm GG}$", zorder=4)
    ax.scatter(xp, g_v, c="r", marker="^", s=46, label=r"Shear $G''$: $\beta_{\rm GG}$", zorder=4)
    ax.scatter(xp, j_v, c="tab:purple", marker="s", s=38, label=r"Compliance $J''_{\rm ret}$: $\beta_{\rm GG}$", zorder=4)
    ax.scatter(xp, phi_raw, facecolors="none", edgecolors="tab:green", marker="D", s=44, linewidths=1.3,
               label=r"Raw fluidity $\beta_\phi$ (incl. $1/\eta_0$)", zorder=5)
    ax.scatter(xp, phi_ret, c="darkgreen", marker="d", s=34, label=r"Ret. fluidity $\beta_{\phi,\rm ret}$ ($1/\eta_0$ subt.)", zorder=6)
    ax.axvline(11.5, color="gray", ls=":", lw=1.1, alpha=0.8)
    ax.text(5.5, 1.33, "pure liquids (n=12)", ha="center", fontsize=7.2, color="dimgray")
    ax.text(14.0, 1.33, "mixtures", ha="center", fontsize=7.2, color="dimgray")
    ax.axhline(0.50, color="k", ls="--", lw=1.1, alpha=0.7)
    ax.axhline(0.79, color="crimson", ls=":", lw=1.1, alpha=0.7)
    ax.set_xticks(xp)
    ax.set_xticklabels(liqs_b, rotation=45, ha="right", fontsize=7.8)
    ax.set_ylim(0.15, 1.40)
    ax.set_ylabel(r"Effective shape exponent $\beta$")
    ax.set_title(r"(b) All 17 Non-Oligomer Liquids: Fluidity ($1/\eta_0$ Effect) vs $G''$ & $\varepsilon''$")
    ax.legend(fontsize=6.6, ncol=2, loc="upper center", bbox_to_anchor=(0.5, -0.24), frameon=True)
    ax.grid(alpha=0.25)

    # (c) High-pressure isochronal shift: 126HT vs 5PPE
    ax = axes[1, 0]
    prows = list(csv.DictReader(open(RES / "per_spectrum_metrics.csv")))
    for liq, col, mk, f_ranges in [
        ("126HT", "tab:purple", "o", [(2.8, 3.2), (3.4, 3.7), (3.9, 4.2)]),
        ("5PPE", "tab:green", "^", [(0.1, 0.5), (2.9, 3.2), (3.8, 4.1)]),
    ]:
        sub = [r for r in prows if r["liquid"] == liq and r["modality"] == "diel_highP"]
        for i_fr, (flo, fhi) in enumerate(f_ranges):
            grp = [r for r in sub if flo <= float(r["log10_fmax"]) <= fhi]
            if len(grp) < 2:
                continue
            grp.sort(key=lambda r: float(r["pres_MPa"]))
            ps = [float(r["pres_MPa"]) for r in grp]
            bs = [float(r["beta_GG2_free"]) for r in grp]
            fm = np.mean([float(r["log10_fmax"]) for r in grp])
            ls = ["-", "--", ":"][i_fr]
            ax.plot(ps, bs, color=col, marker=mk, ls=ls, lw=1.6, ms=5.0,
                    label=rf"{liq} $\log_{{10}}\nu_{{\max}}\approx{fm:.1f}$")
    ax.axhline(0.50, color="k", ls="--", lw=1.1, alpha=0.6)
    ax.set_xlabel("Pressure $P$ [MPa]")
    ax.set_ylabel(r"Best-fit $\beta_{\rm GG}(\alpha=2)$")
    ax.set_title(r"(c) Isochronal Pressure: 126HT Broadens, 5PPE Low-$\nu_{\max}$ Flat")
    ax.legend(fontsize=7.3, loc="upper right")
    ax.grid(alpha=0.25)

    # (d) DC704 TTS plateau & high-T crossover vs Glycerol/126HT drift
    ax = axes[1, 1]
    extra = {}
    for liq, mod, col, mk, lbl in [
        ("DC704", "diel", "tab:green", "o", "DC704 diel"),
        ("5PPE", "diel", "tab:olive", "s", "5PPE diel"),
        ("TPE", "diel", "tab:blue", "D", "TPE diel"),
        ("Glycerol", "diel", "tab:purple", "o", "Glycerol diel"),
        ("126HT", "diel", "tab:red", "^", "126HT diel"),
    ]:
        sub = [r for r in prows if r["liquid"] == liq and r["modality"] == mod]
        sub.sort(key=lambda r: float(r["log10_fmax"]))
        xs = np.array([float(r["log10_fmax"]) for r in sub])
        ys = np.array([float(r["beta_GG2_free"]) for r in sub])
        ax.plot(xs, ys, color=col, marker=mk, ms=4.2, lw=1.4, label=lbl)
        if len(xs) >= 4:
            extra[f"{liq}_{mod}_all"] = lin_and_quad_diag(xs, ys)
        if liq == "DC704":
            plat = xs <= 3.9
            dplat = lin_and_quad_diag(xs[plat], ys[plat])
            dplat["mean_beta_GG2"] = round(float(np.mean(ys[plat])), 5)
            dplat["std_beta_GG2"] = round(float(np.std(ys[plat], ddof=1)), 5)
            dplat["rmse_GG2_0.5_range"] = [float(min(float(r["rmse_GG2_0.5"]) for r, ok in zip(sub, plat) if ok)),
                                           float(max(float(r["rmse_GG2_0.5"]) for r, ok in zip(sub, plat) if ok))]
            extra["DC704_diel_plateau_le_3.9"] = dplat
            hi = xs > 3.9
            if hi.sum() > 0:
                extra["DC704_diel_crossover_gt_3.9"] = {
                    "vals": [(float(sub[i]["temp_K"]), float(xs[i]), float(ys[i]), float(sub[i]["rmse_GG2_0.5"])) for i in np.where(hi)[0]]
                }
    ax.axhline(0.50, color="k", ls="--", lw=1.2, alpha=0.7, label="GG(2, 0.50)")
    ax.axvline(3.9, color="tab:green", ls=":", lw=1.2, alpha=0.6)
    ax.set_xlabel(r"$\log_{10}(\nu_{\max}\ /\ \mathrm{Hz})$   (cooler $\leftarrow$ | $\rightarrow$ warmer)")
    ax.set_ylabel(r"Best-fit $\beta_{\rm GG}(\alpha=2)$")
    ax.set_title(r"(d) Temperature Windows: Plateau vs Crossover vs Drift")
    ax.set_ylim(0.45, 1.08)
    ax.legend(fontsize=7.3, loc="upper left")
    ax.grid(alpha=0.25)

    # Fisher exact test for apolar/weakly polar vdW diel GG(2,0.5) vs KWW(0.67) compat <= 0.025
    asum = json.load(open(RES / "analysis_summary.json"))
    ap_st = asum["subset_stats"]["diel_apolar_weakly_polar_vdW"]
    _, p_fisher = stats.fisher_exact([[ap_st["n_compat_GG2_0.5_t025"], ap_st["n_liquids"] - ap_st["n_compat_GG2_0.5_t025"]],
                                      [ap_st["n_compat_KWW_0.67_t025"], ap_st["n_liquids"] - ap_st["n_compat_KWW_0.67_t025"]]])
    extra["fisher_apolar_diel_GG_vs_KWW67_p"] = round(float(p_fisher), 4)
    extra["fluidity_aggregates"] = j_full["aggregates"]

    # High-P within-isochrone Spearman rho
    hp_within = {}
    for liq in ["126HT", "Glycerol", "5PPE", "DEP"]:
        cl_list = []
        for grp in asum["high_pressure_isochronal"][liq]["isochronal_groups"]:
            flo, fhi = grp["mean_log10_fmax"] - 0.25, grp["mean_log10_fmax"] + 0.25
            pts = [r for r in prows if r["liquid"] == liq and r["modality"] == "diel_highP" and flo <= float(r["log10_fmax"]) <= fhi]
            if len(pts) >= 3:
                ps = [float(p["pres_MPa"]) for p in pts]
                bs = [float(p["beta_GG2_free"]) for p in pts]
                cl_list.append({"mean_log10_fmax": grp["mean_log10_fmax"], "n": len(pts),
                                "rho_S": round(float(stats.spearmanr(ps, bs).statistic), 4)})
        hp_within[liq] = cl_list
    extra["high_P_within_isochrone_spearman"] = hp_within

    with open(RES / "extra_checks.json", "w") as f:
        json.dump(extra, f, indent=2)

    fig.tight_layout()
    fig.subplots_adjust(hspace=0.56)
    fig.savefig(FIG / "fig5_Jret_fluidity_highP_TTS.png", dpi=180)
    plt.close(fig)
    print("Saved updated fig5_Jret_fluidity_highP_TTS.png and results/extra_checks.json")
    print(json.dumps(extra, indent=2))


if __name__ == "__main__":
    main()
