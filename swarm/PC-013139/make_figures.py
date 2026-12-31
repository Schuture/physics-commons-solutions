"""Generate publication-quality summary figures for PC-013139 in figures/."""
import json
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(_DIR, "data")
FIG_DIR = os.path.join(_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)


def make_all():
    plt.rcParams.update({
        "font.size": 10, "axes.labelsize": 11, "axes.titlesize": 10.5,
        "legend.fontsize": 8.0, "xtick.labelsize": 9, "ytick.labelsize": 9,
        "figure.dpi": 150, "savefig.bbox": "tight",
    })

    mm_path = os.path.join(DATA_DIR, "master_metrics_N500.json")
    if not os.path.exists(mm_path):
        sys.path.insert(0, _DIR)
        import stage4_analyze
        stage4_analyze.main()
    mm = json.load(open(mm_path))

    with open(os.path.join(DATA_DIR, "excitations_N500_clean.json")) as f:
        exc5 = json.load(f)
    sums5, recs5 = exc5["summaries"], exc5["records"]
    by_T5, cfg5 = {}, {}
    for s in sums5:
        cfg5[s["T"]] = cfg5.get(s["T"], 0) + 1
    for r in recs5:
        by_T5.setdefault(r["T"], []).append(r)
    Ts = sorted(by_T5.keys())
    log_nu_ref = mm["log_nu_ref"]
    log_t0_lit = mm["log_t0_lit"]
    lnM_lit = mm["lnM_nu_ref_t0_lit"]

    anh = []
    for fname in ("anh_N500_cv0_clean.json", "anh_N500_T045.json"):
        p = os.path.join(DATA_DIR, fname)
        if os.path.exists(p):
            anh.extend(json.load(open(p)))

    # --- Figure 1: Unnormalized cumulative spectrum F_T(x) & collapse (bare vs harmonic) ---
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.0))
    cmap = plt.cm.viridis

    sh_bare = {float(k): v for k, v in mm["bare_shifts"].items()}
    sh_hal = {float(k): v for k, v in mm["harm_al_shifts"].items()}

    for i, T in enumerate(Ts):
        col = cmap(i / max(1, len(Ts) - 1))
        eb = np.sort([r["dE_f"] for r in by_T5[T]])
        fb = (np.arange(1, len(eb) + 1)) / cfg5[T]
        axes[0].plot(eb, fb, color=col, lw=1.6, label=f"T={T:.2f}")
        axes[1].plot(eb - sh_bare[T], fb, color=col, lw=1.5, alpha=0.85)
        fh = np.sort([r["dE_f"] - r["T"] * (r["log_nu_eff"] - log_nu_ref) for r in by_T5[T]])
        fhc = (np.arange(1, len(fh) + 1)) / cfg5[T]
        axes[2].plot(fh - sh_hal[T], fhc, color=col, lw=1.5, alpha=0.85)

    axes[0].set_xlabel(r"Bare barrier $\Delta E$")
    axes[0].set_ylabel(r"Cumulative count $F_T$ / 150 pairs")
    axes[0].set_title(r"(a) Unshifted bare spectrum $F_T(\Delta E)$")
    axes[0].set_xlim(0, 16); axes[0].set_ylim(0, 38)
    axes[0].legend(ncol=2, frameon=False, fontsize=7.5)

    axes[1].set_xlabel(r"$\Delta E - \Delta E_g^{\rm bare}(T)$")
    axes[1].set_title(r"(b) Shifted bare collapse")
    axes[1].set_xlim(0, 14); axes[1].set_ylim(0, 38)

    axes[2].set_xlabel(r"$\Delta F_{\rm harm}(T;t_0) - \Delta E_g^{\rm harm}(T;t_0)$ ($t_0=1/\nu_{\rm ref}$)")
    axes[2].set_title(r"(c) Shifted harmonic-TST collapse ($t_0$-invariant shape)")
    axes[2].set_xlim(0, 14); axes[2].set_ylim(0, 38)
    for ax in axes:
        ax.grid(alpha=0.25)
    fig.savefig(os.path.join(FIG_DIR, "fig1_spectrum_collapse.png"))
    plt.close(fig)

    # --- Figure 2: Meyer-Neldel log(nu_eff) vs E, and Full-box vs Local-shell T-dependence ---
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.2), gridspec_kw={"wspace": 0.38})
    E_all = np.array([r["dE_f"] for r in recs5])
    ln_all = np.array([r["log_nu_eff"] for r in recs5])
    T_all = np.array([r["T"] for r in recs5])
    sc = axes[0].scatter(E_all, ln_all, c=T_all, s=12, alpha=0.45, cmap="viridis")
    edges = np.array([0, 3, 5, 7, 9, 11, 13, 16, 22])
    bc, bm, bse = [], [], []
    for a, b in zip(edges[:-1], edges[1:]):
        m = (E_all >= a) & (E_all < b)
        if m.sum() >= 8:
            bc.append(np.mean(E_all[m])); bm.append(np.mean(ln_all[m]))
            bse.append(np.std(ln_all[m], ddof=1) / np.sqrt(m.sum()))
    axes[0].errorbar(bc, bm, yerr=bse, fmt="o-", color="crimson", lw=2, ms=5, label="Binned mean ± SE")
    c_fit = np.polyfit(E_all, ln_all, 1)
    xg = np.linspace(0, 20, 50)
    axes[0].plot(xg, np.polyval(c_fit, xg), "--", color="k", lw=1.4, label=f"OLS slope={c_fit[0]:.3f}")
    axes[0].set_xlabel(r"Bare barrier $\Delta E$")
    axes[0].set_ylabel(r"Vineyard $\ln \nu_{\rm eff}$")
    axes[0].set_title(r"(a) Meyer-Neldel compensation ($N=500$, $n=1309$)")
    axes[0].set_ylim(-5, 5); axes[0].grid(alpha=0.25); axes[0].legend(frameon=False)
    plt.colorbar(sc, ax=axes[0], label=r"Parent $T$")

    full_m, full_se, loc_m, loc_se = [], [], [], []
    for T in Ts:
        sub = by_T5[T]
        vf = np.array([r["log_nu_eff"] for r in sub])
        vl = np.array([r["log_nu_loc"] for r in sub if np.isfinite(r["log_nu_loc"])])
        full_m.append(np.mean(vf)); full_se.append(np.std(vf, ddof=1) / np.sqrt(len(vf)))
        loc_m.append(np.mean(vl)); loc_se.append(np.std(vl, ddof=1) / np.sqrt(len(vl)))
    axes[1].errorbar(Ts, full_m, yerr=full_se, fmt="o-", color="navy", lw=2, label=r"Full-box $\ln \nu_{\rm eff}$ ($N=500$)")
    axes[1].errorbar(Ts, loc_m, yerr=loc_se, fmt="s--", color="darkorange", lw=2, label=r"Local shell ($R=3.5$) $\ln \nu_{\rm loc}$")

    d1k_recs = []
    for fname in ("excitations_N1000.json", "excitations_N1000_t050_t030.json", "excitations_N1000_t040.json", "excitations_N1000_t050_t040_s45.json"):
        p = os.path.join(DATA_DIR, fname)
        if os.path.exists(p):
            d1k_recs.extend(json.load(open(p))["records"])
    if d1k_recs:
        by1k = {}
        for r in d1k_recs:
            by1k.setdefault(round(r["T"], 2), []).append(r)
        T1k = sorted(by1k.keys())
        fm1 = [np.mean([r["log_nu_eff"] for r in by1k[t]]) for t in T1k]
        fs1 = [np.std([r["log_nu_eff"] for r in by1k[t]], ddof=1) / np.sqrt(len(by1k[t])) for t in T1k]
        lm1 = [np.mean([r["log_nu_loc"] for r in by1k[t] if np.isfinite(r["log_nu_loc"])]) for t in T1k]
        axes[1].errorbar(T1k, fm1, yerr=fs1, fmt="^", color="teal", ms=7, label=rf"Full-box ($N=1000$, $n={len(d1k_recs)}$)")
        axes[1].plot(T1k, lm1, "v", color="brown", ms=6, label=r"Local shell ($N=1000$)")
    axes[1].axhline(0, color="gray", lw=0.8, ls=":")
    axes[1].set_xlabel(r"Parent temperature $T$")
    axes[1].set_ylabel(r"Mean $\ln \nu_{\rm eff}$")
    axes[1].set_title(r"(b) Core stiffening vs far-field compensation")
    axes[1].set_ylim(-1.48, 0.88)
    axes[1].grid(alpha=0.25); axes[1].legend(frameon=False, fontsize=7.8, loc="upper right")
    fig.savefig(os.path.join(FIG_DIR, "fig2_vibrational_entropy.png"))
    plt.close(fig)

    # --- Figure 3: Anharmonic delta F_anh(T) and low-T / direct-MD verification ---
    fig, axes = plt.subplots(1, 2, figsize=(10.2, 4.1))
    if anh:
        seen = {}
        for r in anh:
            if (r["cv_mode"] == 0 and abs(r["T_meas"] - r["T_par"]) < 1e-4
                    and r["r_cage"] > 0 and r["ov_min"] >= 0.12 and abs(r["delta_F_anh"]) < 4.5
                    and not (r["tag"] == "N500_T0.50_s0" and r["eid"] == 17
                             and (abs(r["r_cage"] - 0.80) > 1e-4 or abs(r["R_active"] - 4.5) > 1e-4))):
                k = (r["tag"], r["eid"], round(r["T_meas"], 3))
                if k not in seen:
                    seen[k] = r
        cn = list(seen.values())
        t_u = sorted(set(round(r["T_meas"], 2) for r in cn))
        means, ses, meds = [], [], []
        for t in t_u:
            vs = np.array([r["delta_F_anh"] for r in cn if abs(r["T_meas"] - t) < 1e-3])
            axes[0].scatter([t] * len(vs) + np.random.default_rng(1).uniform(-0.008, 0.008, len(vs)),
                            vs, s=24, alpha=0.6, color="steelblue")
            means.append(np.mean(vs)); meds.append(np.median(vs))
            ses.append(np.std(vs, ddof=1) / np.sqrt(len(vs)) if len(vs) > 1 else 0.0)
        axes[0].errorbar(t_u, means, yerr=ses, fmt="o-", color="crimson", lw=2, ms=6, label="Mean ± SE")
        axes[0].plot(t_u, meds, "s--", color="k", lw=1.3, ms=4, label="Median")
        axes[0].axhline(0, color="gray", ls=":", lw=1)
        axes[0].set_xlabel(r"Temperature $T = T_{\rm par}$")
        axes[0].set_ylabel(r"$\delta F_{\rm anh} = \Delta F_{\rm TST} - \Delta F_{\rm harm}$")
    axes[0].set_title(r"(a) Anharmonic correction (US+WHAM, $|\delta F|<4.5$)")
    axes[0].grid(alpha=0.25); axes[0].legend(frameon=False)

    lowT_path = os.path.join(DATA_DIR, "anh_pilot_lowT.json")
    dr_path = os.path.join(DATA_DIR, "direct_rate_e17.json")
    if os.path.exists(lowT_path):
        lp = [r for r in json.load(open(lowT_path)) if r["eid"] == 17]
        tm = [r["T_meas"] for r in lp]; df = [r["delta_F_anh"] for r in lp]; se = [r["dF_se"] for r in lp]
        if anh:
            extra = [r for r in anh if r["tag"] == "N500_T0.50_s0" and r["eid"] == 17 and r["cv_mode"] == 0 and r["T_meas"] in (0.10, 0.30, 0.40, 0.60)]
            for r in extra:
                tm.append(r["T_meas"]); df.append(r["delta_F_anh"]); se.append(r["dF_se"])
        ord_i = np.argsort(tm)
        axes[1].errorbar(np.array(tm)[ord_i], np.array(df)[ord_i], yerr=np.array(se)[ord_i],
                         fmt="o-", color="navy", lw=2, label=r"US+WHAM ($\delta F_{\rm anh}$)")
    cv1_path = os.path.join(DATA_DIR, "anh_pilot_cv1.json")
    if os.path.exists(cv1_path):
        cp = [r for r in json.load(open(cv1_path)) if r["eid"] == 17]
        axes[1].errorbar([r["T_meas"] for r in cp], [r["delta_F_anh"] for r in cp], yerr=[r["dF_se"] for r in cp],
                         fmt="^", color="teal", ms=7, label=r"Path CV (cv=1)")
    if os.path.exists(dr_path):
        dr = [r for r in json.load(open(dr_path)) if np.isfinite(r["dF_eff_minus_harm"])]
        axes[1].errorbar([r["T_meas"] for r in dr], [r["dF_eff_minus_harm"] for r in dr],
                         yerr=[r["T_meas"] * r["se_log"] for r in dr],
                         fmt="s", color="crimson", ms=6, label=r"Direct MD ($-T\ln(\Gamma_{\rm MD}/\Gamma_{\rm harm})$)")
    axes[1].axhline(0, color="gray", ls=":", lw=1)
    axes[1].set_xlabel(r"Measurement temperature $T_{\rm meas}$")
    axes[1].set_ylabel(r"$\Delta F - \Delta F_{\rm harm}$ (e=17, $\Delta E=1.77$)")
    axes[1].set_title(r"(b) Harmonic limit ($T\to 0$) & direct MD validation")
    axes[1].grid(alpha=0.25); axes[1].legend(frameon=False, fontsize=8, loc="upper left")
    fig.savefig(os.path.join(FIG_DIR, "fig3_anharmonic_validation.png"))
    plt.close(fig)

    # --- Figure 4: T >= 0.40 conditional comparison under both prefactor regimes + t0-free test ---
    cmp = mm["comparison_T_ge_040"]
    regA = cmp["regime_A_M1_same_t0"]["at_t0_lit"]
    regB = cmp["regime_B_M_absorbed"]
    rh = cmp["at_t0_rh_internal_N500"]
    y_diag = cmp["t0_free_Y_diagnostic"]

    fig, axes = plt.subplots(2, 2, figsize=(12.6, 8.6), gridspec_kw={"wspace": 0.24, "hspace": 0.30})
    lit_T = sorted(float(k) for k in cmp["lit_Ea_panel_d"].keys())
    lit_T_direct = [t for t in lit_T if t >= 0.44]
    lit_T_tts = [t for t in lit_T if t < 0.44]
    Ts_ge = [t for t in Ts if t >= 0.40 - 1e-6]
    Ts_lt = [t for t in Ts if t <= 0.40 + 1e-6]
    anh_T_all = sorted(float(k) for k in mm["dF_anh_stats"].keys())
    anh_T_ge = [t for t in anh_T_all if t >= 0.40 - 1e-6]
    anh_T_lt = [t for t in anh_T_all if t <= 0.40 + 1e-6]

    # Helper to compute full anharmonic arrays across all anh_T_all
    m50 = mm["dF_anh_stats"]["0.50"]["trim45_mean"]
    se50 = mm["dF_anh_stats"]["0.50"]["trim45_se"]
    med50 = mm["dF_anh_stats"]["0.50"]["median"]
    anh_lit_m = {t: mm["harm_t0lit_shifts"][f"{t:.2f}"] + (mm["dF_anh_stats"][f"{t:.2f}"]["trim45_mean"] - m50) for t in anh_T_all}
    anh_lit_md = {t: mm["harm_t0lit_shifts"][f"{t:.2f}"] + (mm["dF_anh_stats"][f"{t:.2f}"]["median"] - med50) for t in anh_T_all}
    anh_ref_m = {t: mm["harm_al_shifts"][f"{t:.2f}"] + (mm["dF_anh_stats"][f"{t:.2f}"]["trim45_mean"] - m50) for t in anh_T_all}
    anh_ref_md = {t: mm["harm_al_shifts"][f"{t:.2f}"] + (mm["dF_anh_stats"][f"{t:.2f}"]["median"] - med50) for t in anh_T_all}
    anh_se = {t: (0.0 if abs(t - 0.50) < 1e-6 else float(np.hypot(mm["harm_t0lit_se"][f"{t:.2f}"], np.hypot(mm["dF_anh_stats"][f"{t:.2f}"]["trim45_se"], se50)))) for t in anh_T_all}

    # Panel (a): Regime A (M = 1, matched t0 = t0_lit)
    ax = axes[0, 0]
    ax.axvspan(0.27, 0.385, color="lightgray", alpha=0.35, label=r"No measured $\Delta E_a$ ($T<0.40$)")
    ax.plot(lit_T_direct, [cmp["lit_Ea_panel_d"][f"{t:.2f}"] for t in lit_T_direct], "k*", ms=9.5, zorder=6,
            label=r"Ji et al. Fig. 1d $\Delta E_a^{\rm lit}$ (direct)")
    ax.plot(lit_T_tts, [cmp["lit_Ea_panel_d"][f"{t:.2f}"] for t in lit_T_tts], "k*", ms=9.5, mfc="white", mew=1.3, zorder=6,
            label=r"Ji et al. Fig. 1d $\Delta E_a^{\rm lit}$ (TTS, $T=0.40$)")
    ax.errorbar(Ts_ge, [mm["bare_shifts"][f"{t:.2f}"] for t in Ts_ge], yerr=[mm["bare_se"][f"{t:.2f}"] for t in Ts_ge],
                fmt="o:", color="navy", lw=1.3, ms=4.2, alpha=0.7, label=r"Bare $\Delta E_g^{\rm bare}$ ($N=500$)")
    ax.plot(Ts_lt, [mm["bare_shifts"][f"{t:.2f}"] for t in Ts_lt], "o:", color="navy", lw=1.1, ms=4.0, alpha=0.45, mfc="white")
    ax.errorbar(Ts_ge, [mm["harm_t0lit_shifts"][f"{t:.2f}"] for t in Ts_ge], yerr=[mm["harm_t0lit_se"][f"{t:.2f}"] for t in Ts_ge],
                fmt="s-", color="teal", lw=2.0, ms=5.5, label=r"Harmonic TST ($M=1$, $t_0^{\rm lit}$)")
    ax.errorbar(Ts_lt, [mm["harm_t0lit_shifts"][f"{t:.2f}"] for t in Ts_lt], yerr=[mm["harm_t0lit_se"][f"{t:.2f}"] for t in Ts_lt],
                fmt="s--", color="teal", lw=1.3, ms=5.0, mfc="white", alpha=0.65)
    ax.errorbar(anh_T_ge, [anh_lit_m[t] for t in anh_T_ge], yerr=[anh_se[t] for t in anh_T_ge],
                fmt="D-", color="purple", lw=2.0, ms=5.5, label=r"Anharmonic TST mean ($M=1$)")
    ax.errorbar(anh_T_lt, [anh_lit_m[t] for t in anh_T_lt], yerr=[anh_se[t] for t in anh_T_lt],
                fmt="D--", color="purple", lw=1.3, ms=5.0, mfc="white", alpha=0.65)
    ax.plot(anh_T_ge, [anh_lit_md[t] for t in anh_T_ge], "^:", color="magenta", lw=1.1, ms=5.2, mfc="none", label=r"Anharmonic TST median ($M=1$)")
    ax.axhline(0, color="gray", ls=":", lw=0.8)
    ax.set_xlabel(r"Temperature $T$")
    ax.set_ylabel(r"Barrier shift relative to $T_{\rm ref}=0.50$")
    ax.set_title(r"(a) Regime A: $M=1$ (matched $t_0=t_0^{\rm lit}$, $\ln t_0=-7.58$)")
    ax.set_xlim(0.27, 0.725); ax.set_ylim(-4.2, 5.2); ax.grid(alpha=0.25); ax.legend(frameon=False, fontsize=7.1, loc="upper right")

    # Panel (b): Regime B (T-independent M = (nu_ref * t0_lit)^-1 absorbed)
    ax = axes[0, 1]
    ax.axvspan(0.27, 0.385, color="lightgray", alpha=0.35, label=r"No measured $\Delta E_a$ ($T<0.40$)")
    ax.plot(lit_T_direct, [cmp["lit_Ea_panel_d"][f"{t:.2f}"] for t in lit_T_direct], "k*", ms=9.5, zorder=6,
            label=r"Ji et al. Fig. 1d $\Delta E_a^{\rm lit}$ (direct)")
    ax.plot(lit_T_tts, [cmp["lit_Ea_panel_d"][f"{t:.2f}"] for t in lit_T_tts], "k*", ms=9.5, mfc="white", mew=1.3, zorder=6,
            label=r"Ji et al. Fig. 1d $\Delta E_a^{\rm lit}$ (TTS, $T=0.40$)")
    ax.errorbar(Ts_ge, [mm["bare_shifts"][f"{t:.2f}"] for t in Ts_ge], yerr=[mm["bare_se"][f"{t:.2f}"] for t in Ts_ge],
                fmt="o:", color="navy", lw=1.3, ms=4.2, alpha=0.7, label=r"Bare $\Delta E_g^{\rm bare}$ ($N=500$)")
    ax.plot(Ts_lt, [mm["bare_shifts"][f"{t:.2f}"] for t in Ts_lt], "o:", color="navy", lw=1.1, ms=4.0, alpha=0.45, mfc="white")
    ax.errorbar(Ts_ge, [mm["harm_al_shifts"][f"{t:.2f}"] for t in Ts_ge], yerr=[mm["harm_al_se"][f"{t:.2f}"] for t in Ts_ge],
                fmt="s-", color="teal", lw=2.0, ms=5.5, label=r"Harmonic TST ($M$-absorbed)")
    ax.errorbar(Ts_lt, [mm["harm_al_shifts"][f"{t:.2f}"] for t in Ts_lt], yerr=[mm["harm_al_se"][f"{t:.2f}"] for t in Ts_lt],
                fmt="s--", color="teal", lw=1.3, ms=5.0, mfc="white", alpha=0.65)
    ax.errorbar(anh_T_ge, [anh_ref_m[t] for t in anh_T_ge], yerr=[anh_se[t] for t in anh_T_ge],
                fmt="D-", color="purple", lw=2.0, ms=5.5, label=r"Anharmonic TST mean ($M$-absorbed)")
    ax.errorbar(anh_T_lt, [anh_ref_m[t] for t in anh_T_lt], yerr=[anh_se[t] for t in anh_T_lt],
                fmt="D--", color="purple", lw=1.3, ms=5.0, mfc="white", alpha=0.65)
    ax.plot(anh_T_ge, [anh_ref_md[t] for t in anh_T_ge], "^:", color="magenta", lw=1.1, ms=5.2, mfc="none", label=r"Anharmonic TST median ($M$-absorbed)")
    ax.axhline(0, color="gray", ls=":", lw=0.8)
    ax.set_xlabel(r"Temperature $T$")
    ax.set_ylabel(r"Barrier shift relative to $T_{\rm ref}=0.50$")
    ax.set_title(r"(b) Regime B: $T$-independent $M=(\nu_{\rm ref} t_0^{\rm lit})^{-1}$ ($\ln M=8.01$)")
    ax.set_xlim(0.27, 0.725); ax.set_ylim(-4.2, 6.2); ax.grid(alpha=0.25); ax.legend(frameon=False, fontsize=7.1, loc="upper right")

    # Panel (c): Strictly t0-free diagnostic Delta Y(T) = [T ln(tau * Gamma_g)]_{0.50}^T = -(T-0.50) ln M
    ax = axes[1, 0]
    xg = np.linspace(-0.115, 0.215, 100)
    ax.axhline(0.0, color="k", ls="--", lw=1.2, label=r"$M=1$ ($\ln M=0$)")
    ax.plot(xg, -lnM_lit * xg, "-.", color="darkorange", lw=1.6, label=rf"Constant $M=(\nu_{{\rm ref}} t_0^{{\rm lit}})^{{-1}}$ ($\ln M={lnM_lit:.2f}$)")
    fy = y_diag["harm_fit_040_060"]
    xg_s = np.linspace(-0.115, 0.115, 50)
    ax.plot(xg_s, -fy["lnM_eff"] * xg_s, ":", color="teal", lw=1.6,
            label=rf"Harm. fit $[0.40,0.60]$: $\ln M_{{\rm eff}}={fy['lnM_eff']:.2f}\pm{fy['lnM_eff_se']:.2f}$")
    T_s = [0.40, 0.45, 0.50, 0.54, 0.60]
    ax.errorbar([t - 0.50 for t in T_s], [y_diag["dY_harm"][f"{t:.2f}"] for t in T_s],
                yerr=[mm["harm_t0lit_se"][f"{t:.2f}"] for t in T_s],
                fmt="s", color="teal", ms=6.0, lw=1.6, zorder=5, label=r"Harmonic $\Delta Y(T)$ ($T\in[0.40,0.60]$)")
    ax.errorbar([0.70 - 0.50], [y_diag["dY_harm"]["0.70"]], yerr=[mm["harm_t0lit_se"]["0.70"]],
                fmt="s", color="teal", mfc="white", ms=6.0, alpha=0.65, label=r"Harmonic $\Delta Y(0.70)$ ($T_{\rm on}$)")
    ax.errorbar([t - 0.50 for t in anh_T_ge], [y_diag["dY_anh_mean"][f"{t:.2f}"] for t in anh_T_ge],
                yerr=[anh_se[t] for t in anh_T_ge],
                fmt="D", color="purple", ms=5.8, lw=1.6, zorder=6, label=r"Anharmonic mean $\Delta Y(T)$")
    ax.plot([t - 0.50 for t in anh_T_ge], [y_diag["dY_anh_med"][f"{t:.2f}"] for t in anh_T_ge],
            "^", color="magenta", ms=5.5, mfc="none", zorder=6, label=r"Anharmonic median $\Delta Y(T)$")
    ax.axvline(0.0, color="gray", ls=":", lw=0.8)
    ax.set_xlabel(r"$T - T_{\rm ref}$ ($T_{\rm ref} = 0.50$, $T \geq 0.40$ only)")
    ax.set_ylabel(r"$\Delta Y(T) = \Delta E_a^{\rm lit}(T;t_0) - \Delta E_g^{\rm FT}(T;t_0)$")
    ax.set_title(r"(c) $t_0$-free test: $\Delta Y(T) = -(T-0.50)\ln M$")
    ax.set_xlim(-0.125, 0.225); ax.set_ylim(-2.0, 2.25); ax.grid(alpha=0.25); ax.legend(frameon=False, fontsize=7.0, loc="upper right")

    # Panel (d): Internal N=500 reheating at matched t0 = t0_reh (explicit melting-front shading)
    ax = axes[1, 1]
    rh_T = sorted(float(k) for k in rh["dEa_reh"].keys())
    ax.axvspan(0.27, 0.42, color="salmon", alpha=0.18, label=r"Melting fronts ($\beta_{\rm reh}=1.6\text{–}2.8$)")
    ax.plot(lit_T_direct, [rh["lit_Ea_converted_ge040"][f"{t:.2f}"] for t in lit_T_direct], "k*", ms=8.5, alpha=0.7,
            label=r"Ji et al. Fig. 1d $\to t_0^{\rm reh}$ ($T\geq 0.40$)")
    ax.plot(lit_T_tts, [rh["lit_Ea_converted_ge040"][f"{t:.2f}"] for t in lit_T_tts], "k*", ms=8.5, mfc="white", alpha=0.8)
    ax.errorbar(rh_T, [rh["dEa_reh"][f"{t:.2f}"] for t in rh_T], yerr=[rh["dEa_reh_se"][f"{t:.2f}"] for t in rh_T],
                fmt="X", color="crimson", ms=7.2, zorder=5, label=r"Reheating $\Delta E_a^{\rm reh}$ ($N=500$)")
    ax.errorbar(Ts, [rh["harm_shifts"][f"{t:.2f}"] for t in Ts], yerr=[rh["harm_se"][f"{t:.2f}"] for t in Ts],
                fmt="^-", color="darkorange", lw=1.9, ms=5.2, label=r"Harmonic TST ($t_0^{\rm reh}$)")
    ax.errorbar(anh_T_all, [rh["anh_mean_shifts"][f"{t:.2f}"] for t in anh_T_all], yerr=[anh_se[t] for t in anh_T_all],
                fmt="D-", color="purple", lw=1.8, ms=5.0, label=r"Anharmonic TST mean ($t_0^{\rm reh}$)")
    ax.axhline(0, color="gray", ls=":", lw=0.8)
    ax.set_xlabel(r"Temperature $T$")
    ax.set_ylabel(r"Barrier shift relative to $T_{\rm ref}=0.50$")
    ax.set_title(r"(d) Internal $N=500$ reheating ($t_0=t_0^{\rm reh}$, front-affected)")
    ax.set_xlim(0.27, 0.725); ax.set_ylim(-3.4, 5.2); ax.grid(alpha=0.25); ax.legend(frameon=False, fontsize=7.1, loc="upper right")

    fig.savefig(os.path.join(FIG_DIR, "fig4_master_comparison.png"))
    plt.close(fig)
    print(f"Saved 4 figures to {FIG_DIR}")


if __name__ == "__main__":
    make_all()
