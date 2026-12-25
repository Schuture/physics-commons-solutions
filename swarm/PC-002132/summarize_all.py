#!/usr/bin/env python3
"""Aggregate all quantitative tables, FSS power-law fits, and mechanism figures for PC-002132."""
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DIR = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(DIR, "data")
FIGS = os.path.join(DIR, "figures")
os.makedirs(FIGS, exist_ok=True)


def fit_scaling(xs, ys):
    x = np.asarray(xs, dtype=float)
    y = np.asarray(ys, dtype=float)
    m = np.isfinite(x) & np.isfinite(y) & (x > 0) & (y > 0)
    if m.sum() < 3:
        return np.nan, np.nan, np.nan
    lx, ly = np.log(x[m]), np.log(y[m])
    slope, intercept = np.polyfit(lx, ly, 1)
    pred = slope * lx + intercept
    n = len(lx)
    se = np.sqrt(np.sum((ly - pred) ** 2) / max(1, n - 2) / np.sum((lx - lx.mean()) ** 2)) if n > 2 else np.nan
    r2 = 1.0 - np.sum((ly - pred) ** 2) / max(1e-30, np.sum((ly - ly.mean()) ** 2))
    return float(slope), float(se), float(r2)


def main():
    with open(os.path.join(DATA, "fss_results.json")) as f:
        fss = json.load(f)
    with open(os.path.join(DATA, "phase_map.json")) as f:
        pm = json.load(f)
    with open(os.path.join(DATA, "theory_hopf.json")) as f:
        th = json.load(f)
    dd_path = os.path.join(DATA, "deep_dive.json")
    dd = json.load(open(dd_path)) if os.path.exists(dd_path) else {}

    print("=== FSS SCALING EXPONENTS (log-log OLS on matched q999, q99, TPL xc) ===")
    summary_stats = {"fss_exponents": {}, "phase_map_summary": {}}
    for fn, runs in fss.items():
        by_N = {}
        for r in runs:
            if not r.get("skipped"):
                by_N.setdefault(r["meta"]["N"], []).append(r)
        if fn == "SI_slow_c400_g5_e080_J04" and "N128000_J04" in dd:
            by_N[128000] = [dd["N128000_J04"]["compact"]]
        Ns = sorted(by_N.keys())
        Sq999 = [np.mean([x["S"]["matched_q"]["q999"] for x in by_N[N]]) for N in Ns]
        Tq999 = [np.mean([x["T"]["matched_q"]["q999"] for x in by_N[N]]) for N in Ns]
        Sq99 = [np.mean([x["S"]["matched_q"]["q99"] for x in by_N[N]]) for N in Ns]
        Tq99 = [np.mean([x["T"]["matched_q"]["q99"] for x in by_N[N]]) for N in Ns]
        chis = [np.mean([x["meta"]["chi"] for x in by_N[N]]) for N in Ns]
        lcvs = [np.mean([x["pop_rate_quantiles"]["cv"] for x in by_N[N] if "pop_rate_quantiles" in x]) for N in Ns]
        bS999, seS, r2S = fit_scaling(Ns, Sq999)
        bT999, seT, r2T = fit_scaling(Ns, Tq999)
        bS99, _, _ = fit_scaling(Ns, Sq99)
        bT99, _, _ = fit_scaling(Ns, Tq99)
        bchi, sechi, _ = fit_scaling(Ns, chis)
        # Also fit upper half only (asymptotic trend)
        if len(Ns) >= 4:
            bS_hi, seS_hi, _ = fit_scaling(Ns[-3:], Sq999[-3:])
            bT_hi, seT_hi, _ = fit_scaling(Ns[-3:], Tq999[-3:])
        else:
            bS_hi = seS_hi = bT_hi = seT_hi = np.nan
        # TPL xc (finite only)
        N_sxc = [N for N in Ns if np.isfinite(by_N[N][0]["S"]["cmp_x2"]["tpl_xc"]) and not by_N[N][0]["S"]["cmp_x2"].get("tpl_at_bound")]
        Sxc = [np.mean([x["S"]["cmp_x2"]["tpl_xc"] for x in by_N[N]]) for N in N_sxc]
        bSxc, _, _ = fit_scaling(N_sxc, Sxc)
        summary_stats["fss_exponents"][fn] = {
            "Ns": Ns,
            "beta_S_q999": bS999, "se_S_q999": seS, "r2_S_q999": r2S,
            "beta_T_q999": bT999, "se_T_q999": seT, "r2_T_q999": r2T,
            "beta_S_q99": bS99, "beta_T_q99": bT99,
            "beta_S_q999_hi3": bS_hi, "beta_T_q999_hi3": bT_hi,
            "beta_S_xc": bSxc,
            "beta_chi": bchi, "se_chi": sechi,
            "chi_first": float(chis[0]), "chi_last": float(chis[-1]),
            "chi_sqrtN_first": float(chis[0] * np.sqrt(Ns[0])),
            "chi_sqrtN_last": float(chis[-1] * np.sqrt(Ns[-1])),
        }
        print(f"  {fn:26s}: N={Ns[0]}->{Ns[-1]} | "
              f"S_q999~N^{bS999:+.2f}±{seS:.2f}(hi3={bS_hi:+.2f}) T_q999~N^{bT999:+.2f}±{seT:.2f}(hi3={bT_hi:+.2f}) "
              f"chi~N^{bchi:+.2f}±{sechi:.2f} ({chis[0]:.3f}->{chis[-1]:.3f})")

    # Phase map summary counts
    valid = [r for r in pm if not r.get("skipped")]
    n_strict_S1 = sum(1 for r in valid if r["S"]["win_x2_ks03"]["decades_strict"] >= 1.0)
    n_strict_T1 = sum(1 for r in valid if r["T"]["win_x2_ks03"]["decades_strict"] >= 1.0)
    n_strict_both = sum(1 for r in valid if r["S"]["win_x2_ks03"]["decades_strict"] >= 1.0 and r["T"]["win_x2_ks03"]["decades_strict"] >= 1.0)
    n_crack_ok = sum(1 for r in valid if r["crackling_main"].get("consistent_95") is True)
    n_dip_among_strict = sum(1 for r in valid if r["S"]["win_x2_ks03"]["decades_strict"] >= 1.0 and min(r["S"]["local_slope"]["slopes"]) < 0.0)
    print(f"\nPhase map: {len(valid)}/{len(pm)} active runs | strict>=1d S:{n_strict_S1}, T:{n_strict_T1}, both:{n_strict_both} | "
          f"dip (minSl<0) among strict S: {n_dip_among_strict}/{n_strict_S1} | crackling ok95: {n_crack_ok}/{len(valid)}")
    summary_stats["phase_map_summary"] = {
        "n_total": len(pm), "n_active": len(valid),
        "n_strict_S_ge_1d": n_strict_S1, "n_strict_T_ge_1d": n_strict_T1,
        "n_strict_both_ge_1d": n_strict_both, "n_dip_among_strict_S": n_dip_among_strict,
        "n_crackling_ok95": n_crack_ok,
    }

    # Build Fig 4 (mechanism decomposition) and Fig 5 (checks) if deep_dive.json exists
    if dd and "decomp_J04" in dd:
        res_list = list(dd["decomp_J04"])
        if "N128000_J04" in dd:
            res_list.append(dd["N128000_J04"]["decomp"])
        r_big = res_list[-1]
        Nb = r_big["meta"]["N"]
        fig, axes = plt.subplots(2, 2, figsize=(12.2, 9.2))

        # Panel A: Burst-aligned population rate template
        bt = r_big.get("burst_template", {})
        if bt:
            axes[0, 0].plot(bt["t_ms"], bt["lam"], color="crimson", lw=2.0)
            axes[0, 0].set_yscale("log")
            axes[0, 0].axhline(1.0, color="k", ls="--", lw=1.0, label=r"$\lambda = 1$ (mean ISI)")
            axes[0, 0].set_xlabel("Time relative to burst peak (ms)")
            axes[0, 0].set_ylabel(r"Normalized rate $\lambda(t) = r(t)/\bar{r}$")
            axes[0, 0].set_title(f"Burst-aligned waveform (N={Nb}, n={bt['n_peaks']} bursts)")
            axes[0, 0].grid(alpha=0.3, which="both")
            axes[0, 0].legend(frameon=False)

        # Panel B: P(S) real vs time-varying Poisson vs constant-rate slow-rate mixture
        c, pdf, _, _ = r_big["real_hist"]["S"]
        ctv, pdftv, _, _ = r_big["surr_hist"]["S_tv"]
        csr, pdfsr, _, _ = r_big["surr_hist"]["S_sr"]
        axes[0, 1].loglog(c, pdf, "o-", color="C0", lw=1.8, ms=4, label="Brunel LIF")
        axes[0, 1].loglog(ctv, pdftv, "s--", color="C1", lw=1.6, ms=3.5, label="Time-varying inhom. Poisson")
        axes[0, 1].loglog(csr, pdfsr, "^:", color="C2", lw=1.5, ms=3.5, label=r"Const-rate slow-rate ($\rho(\lambda)$)")
        # Guide line S^-2
        xg = np.array([2.0, 60.0])
        axes[0, 1].loglog(xg, 0.7 * (xg ** -2.0), "k--", lw=1.1, label=r"$S^{-2}$")
        axes[0, 1].set_xlabel("Avalanche size S")
        axes[0, 1].set_ylabel("P(S)")
        axes[0, 1].set_title(f"LIF vs Poisson surrogates (N={Nb})")
        axes[0, 1].grid(alpha=0.3, which="both")
        axes[0, 1].legend(frameon=False, fontsize=8)

        # Panel C: <S|T> vs T real vs TV Poisson vs const-rate slow-rate
        for key, lab, col, ls in [
            ("crk_full", "Brunel LIF", "C0", "o-"),
            ("crk_time_varying_poisson", "TV inhom. Poisson", "C1", "s--"),
            ("crk_slow_rate_const", "Const-rate slow-rate", "C2", "^:"),
        ]:
            ck = r_big.get(key, {})
            if ck.get("ok") and "T_vals" in ck:
                axes[1, 0].loglog(ck["T_vals"], ck["mean_S"], ls, color=col, lw=1.5, ms=3.2,
                                  label=f"{lab} ($\\gamma={ck['gamma_wls']:.2f}$)")
        tg = np.array([2.0, 60.0])
        axes[1, 0].loglog(tg, 1.5 * (tg ** 1.0), "k:", lw=1.0, label=r"$T^1$")
        axes[1, 0].loglog(tg, 1.2 * (tg ** 1.36), "k--", lw=1.0, label=r"$T^{1.36}$")
        axes[1, 0].set_xlabel("Duration T (bins)")
        axes[1, 0].set_ylabel(r"$\langle S | T \rangle$")
        axes[1, 0].set_title(f"Crackling scaling (N={Nb})")
        axes[1, 0].grid(alpha=0.3, which="both")
        axes[1, 0].legend(frameon=False, fontsize=8)

        # Panel D: Flank dip & burst peak scaling vs N!
        Ns_d = [x["meta"]["N"] for x in res_list]
        s_dip = [x["bump_S"].get("dip_x") for x in res_list]
        s_pk = [x["bump_S"].get("peak_x") for x in res_list]
        t_dip = [x["bump_T"].get("dip_x") for x in res_list]
        t_pk = [x["bump_T"].get("peak_x") for x in res_list]
        for arr, lab, ls, col in [
            (s_dip, r"$S_{\mathrm{dip}}$", "o--", "C0"),
            (s_pk, r"$S_{\mathrm{peak}}$", "o-", "C0"),
            (t_dip, r"$T_{\mathrm{dip}}$", "s--", "C3"),
            (t_pk, r"$T_{\mathrm{peak}}$", "s-", "C3"),
        ]:
            pts = [(n, v) for n, v in zip(Ns_d, arr) if v is not None]
            if pts:
                axes[1, 1].loglog([p[0] for p in pts], [p[1] for p in pts], ls, color=col, label=lab, lw=1.6, ms=5)
        nr = np.array([min(Ns_d), max(Ns_d)], dtype=float)
        axes[1, 1].loglog(nr, 25.0 * (nr / nr[0]), "k:", lw=1.1, label=r"$\propto N^1$")
        axes[1, 1].set_xlabel("Network size N")
        axes[1, 1].set_ylabel("Scale (spikes or bins)")
        axes[1, 1].set_title("Flank dip & burst-peak migration with N")
        axes[1, 1].grid(alpha=0.3, which="both")
        axes[1, 1].legend(frameon=False, fontsize=8)

        plt.tight_layout()
        plt.savefig(os.path.join(FIGS, "fig4_mechanism.png"), dpi=140)
        plt.close()

        # Fig 5: Verification checks (dt convergence, frac sens, bin mult, relaxation)
        fig, axes = plt.subplots(2, 2, figsize=(12.0, 8.2))
        if "dt_conv_J04" in dd:
            dc = dd["dt_conv_J04"]
            dts = [x["meta"]["dt"] for x in dc]
            axes[0, 0].plot(dts, [x["S"]["matched_q"]["q999"] for x in dc], "o-", label=r"$q_{99.9}(S)$")
            axes[0, 0].plot(dts, [x["T"]["matched_q"]["q999"] * 4 for x in dc], "s--", label=r"$4 \times q_{99.9}(T)$")
            axes[0, 0].set_xscale("log")
            axes[0, 0].set_ylim(0, 150)
            axes[0, 0].set_xlabel("Simulation step dt (ms)")
            axes[0, 0].set_ylabel("Quantile")
            axes[0, 0].set_title("dt convergence (N=16000, J=0.4)")
            axes[0, 0].legend(frameon=False)
            axes[0, 0].grid(alpha=0.3)
        if "frac_sens_J04" in dd:
            fs = dd["frac_sens_J04"]
            fv = [x["meta"]["frac"] for x in fs]
            axes[0, 1].loglog(fv, [x["S"]["matched_q"]["q999"] for x in fs], "o-", label=r"$q_{99.9}(S)$")
            axes[0, 1].loglog(fv, [x["T"]["matched_q"]["q999"] for x in fs], "s--", label=r"$q_{99.9}(T)$")
            axes[0, 1].set_xlabel("Sampling fraction f")
            axes[0, 1].set_ylabel("Matched quantile")
            axes[0, 1].set_title("Sampling fraction sensitivity (N=8000, J=0.4)")
            axes[0, 1].legend(frameon=False)
            axes[0, 1].grid(alpha=0.3, which="both")
        if "bin_mult_J04" in dd:
            bm = dd["bin_mult_J04"]
            mv = [x["bin_mult"] for x in bm]
            axes[1, 0].plot(mv, [x["S"]["cmp_x2"]["tpl_alpha"] for x in bm], "o-", label=r"$\tau_S$ (TPL)")
            axes[1, 0].plot(mv, [x["T"]["cmp_x2"]["tpl_alpha"] for x in bm], "s--", label=r"$\alpha_T$ (TPL)")
            axes[1, 0].plot(mv, [x["crackling_main"].get("gamma_wls", np.nan) for x in bm], "^:", label=r"$\gamma$")
            axes[1, 0].set_xlabel(r"Bin width / $\langle \mathrm{ISI}_{\mathrm{rec}} \rangle$")
            axes[1, 0].set_ylabel("Exponent")
            axes[1, 0].set_title("Bin-width sensitivity (N=16000, J=0.4)")
            axes[1, 0].legend(frameon=False)
            axes[1, 0].grid(alpha=0.3)
        if "relaxation" in dd:
            for r in dd["relaxation"]:
                t_ms = np.arange(len(r["post_0_40ms"])) * 0.5
                y = np.array(r["post_0_40ms"]) / max(1e-6, r["pre_mean"])
                fs = r["mean_first_silence_ms"]
                lab = f"{r['name']} (1st sil {fs:.1f}ms)" if fs is not None else r["name"]
                axes[1, 1].plot(t_ms, y, lw=1.4, label=lab)
            axes[1, 1].axhline(1.0, color="k", ls=":", lw=1.0)
            axes[1, 1].set_xlabel("Time after pulse end (ms)")
            axes[1, 1].set_ylabel("Normalized pop rate")
            axes[1, 1].set_title("Fast perturbation relaxation (no critical slowing down)")
            axes[1, 1].set_ylim(0, 3.0)
            axes[1, 1].legend(fontsize=7, frameon=False)
            axes[1, 1].grid(alpha=0.3)
        plt.tight_layout()
        plt.savefig(os.path.join(FIGS, "fig5_checks.png"), dpi=140)
        plt.close()

    with open(os.path.join(DATA, "summary_stats.json"), "w") as f:
        json.dump(summary_stats, f, indent=1)
    print("Saved summary_stats.json and figures.")


if __name__ == "__main__":
    main()
