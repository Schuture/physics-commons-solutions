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

    # Ensure master_metrics_N500.json exists (or load it directly)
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
    T_ref = 0.50
    log_nu_ref = mm["log_nu_ref"]
    log_t0_lit = mm["log_t0_lit"]

    anh_path = os.path.join(DATA_DIR, "anh_N500_cv0_clean.json")
    anh = json.load(open(anh_path)) if os.path.exists(anh_path) else []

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
        # Note: Delta F_harm(T; t0) - Delta E_g^harm(T; t0) is identical for any fixed t0 up to a global constant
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
    n1k_path = os.path.join(DATA_DIR, "excitations_N1000.json")
    n1k_ext_path = os.path.join(DATA_DIR, "excitations_N1000_t050_t030.json")
    if os.path.exists(n1k_path):
        d1k_recs = list(json.load(open(n1k_path))["records"])
        if os.path.exists(n1k_ext_path):
            d1k_recs.extend(json.load(open(n1k_ext_path))["records"])
        by1k = {}
        for r in d1k_recs:
            by1k.setdefault(round(r["T"], 2), []).append(r)
        T1k = sorted(by1k.keys())
        fm1 = [np.mean([r["log_nu_eff"] for r in by1k[t]]) for t in T1k]
        fs1 = [np.std([r["log_nu_eff"] for r in by1k[t]], ddof=1) / np.sqrt(len(by1k[t])) for t in T1k]
        lm1 = [np.mean([r["log_nu_loc"] for r in by1k[t] if np.isfinite(r["log_nu_loc"])]) for t in T1k]
        axes[1].errorbar(T1k, fm1, yerr=fs1, fmt="^", color="teal", ms=7, label=r"Full-box ($N=1000$, $n=190$)")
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

    # --- Figure 4: Same-t0 master comparison across all three prefactors ---
    st0 = mm["same_t0_comparison"]
    fig, axes = plt.subplots(1, 3, figsize=(14.6, 4.4), sharey=False, gridspec_kw={"wspace": 0.25})
    lit_T = sorted(float(k) for k in st0["at_t0_lit"]["lit_Ea_shifts"].keys())
    anh_T = sorted(float(k) for k in st0["at_t0_lit"]["anh_mean_shifts"].keys())

    # Panel (a): Matched macroscopic prefactor t0 = t0_lit (ln t0_lit = -7.58)
    ax = axes[0]
    y_bare = [mm["bare_shifts"][f"{t:.2f}"] for t in Ts]
    e_bare = [mm["bare_se"][f"{t:.2f}"] for t in Ts]
    y_hlit = [st0["at_t0_lit"]["harm_shifts"][f"{t:.2f}"] for t in Ts]
    e_hlit = [st0["at_t0_lit"]["harm_se"][f"{t:.2f}"] for t in Ts]
    # Shaded sensitivity band for t0_lit = (2.7 ± 1.3)e-5 * tau_on
    lt0_lo = np.log(1.4e-5 * 18.9)
    lt0_hi = np.log(4.0e-5 * 19.8)
    y_lo = [y_hlit[i] - (Ts[i] - 0.50) * (lt0_lo - log_t0_lit) for i in range(len(Ts))]
    y_hi = [y_hlit[i] - (Ts[i] - 0.50) * (lt0_hi - log_t0_lit) for i in range(len(Ts))]
    ax.fill_between(Ts, np.minimum(y_lo, y_hi), np.maximum(y_lo, y_hi), color="teal", alpha=0.14, label=r"$t_0^{\rm lit}$ uncertainty")
    ax.plot(lit_T, [st0["at_t0_lit"]["lit_Ea_shifts"][f"{t:.2f}"] for t in lit_T], "k*", ms=9, zorder=5,
            label=r"Ji et al. $\Delta E_a^{\rm lit}(t_0^{\rm lit})$ ($N=2000$)")
    ax.errorbar(Ts, y_bare, yerr=e_bare, fmt="o:", color="navy", lw=1.4, ms=4.5, alpha=0.75,
                label=r"Bare $\Delta E_g^{\rm bare}$ ($N=500, T=0$)")
    ax.errorbar(Ts, y_hlit, yerr=e_hlit, fmt="s-", color="teal", lw=2.0, ms=5.5,
                label=r"Harmonic TST ($t_0^{\rm lit}$)")
    ax.errorbar(anh_T, [st0["at_t0_lit"]["anh_mean_shifts"][f"{t:.2f}"] for t in anh_T],
                yerr=[st0["at_t0_lit"]["anh_tot_se"][f"{t:.2f}"] for t in anh_T],
                fmt="D-", color="purple", lw=2.0, ms=5.5, label=r"Anharmonic TST mean ($t_0^{\rm lit}$)")
    ax.plot(anh_T, [st0["at_t0_lit"]["anh_med_shifts"][f"{t:.2f}"] for t in anh_T],
            "^--", color="magenta", lw=1.2, ms=5.5, mfc="none", label=r"Anharmonic TST median ($t_0^{\rm lit}$)")
    ax.annotate("", xy=(0.283, 2.61), xytext=(0.283, 4.90), arrowprops=dict(arrowstyle="<->", color="crimson", lw=1.4))
    ax.text(0.275, 3.75, r"$-2.29$", color="crimson", fontsize=8.5, fontweight="bold", va="center", ha="right")
    ax.axhline(0, color="gray", ls=":", lw=0.8)
    ax.set_xlabel(r"Temperature $T$")
    ax.set_ylabel(r"Barrier shift relative to $T_{\rm ref}=0.50$")
    ax.set_title(r"(a) Matched $t_0 = t_0^{\rm lit}$ ($\ln t_0 = -7.58$)")
    ax.set_xlim(0.215, 0.725); ax.set_ylim(-4.2, 6.2); ax.grid(alpha=0.25); ax.legend(frameon=False, fontsize=7.2, loc="upper right")

    # Panel (b): Matched single-barrier clock t0 = 1/nu_ref = 1/0.653 (ln t0 = +0.426)
    ax = axes[1]
    y_href = [st0["at_t0_ref"]["harm_shifts"][f"{t:.2f}"] for t in Ts]
    e_href = [st0["at_t0_ref"]["harm_se"][f"{t:.2f}"] for t in Ts]
    ax.plot(lit_T, [st0["at_t0_ref"]["lit_Ea_converted"][f"{t:.2f}"] for t in lit_T], "k*", ms=9, zorder=5,
            label=r"Ji et al. $\Delta E_a^{\rm lit} \to t_0=1/0.653$")
    ax.errorbar(Ts, y_href, yerr=e_href, fmt="s-", color="teal", lw=2.0, ms=5.5,
                label=r"Harmonic TST ($t_0=1/0.653$)")
    ax.errorbar(anh_T, [st0["at_t0_ref"]["anh_mean_shifts"][f"{t:.2f}"] for t in anh_T],
                yerr=[st0["at_t0_ref"]["anh_tot_se"][f"{t:.2f}"] for t in anh_T],
                fmt="D-", color="purple", lw=2.0, ms=5.5, label=r"Anharmonic TST mean ($t_0=1/0.653$)")
    ax.plot(anh_T, [st0["at_t0_ref"]["anh_med_shifts"][f"{t:.2f}"] for t in anh_T],
            "^--", color="magenta", lw=1.2, ms=5.5, mfc="none", label=r"Anharmonic TST median ($t_0=1/0.653$)")
    ax.annotate("", xy=(0.283, 4.21), xytext=(0.283, 6.50), arrowprops=dict(arrowstyle="<->", color="crimson", lw=1.4))
    ax.text(0.275, 5.35, r"$-2.29$" + "\n(same)", color="crimson", fontsize=8.0, fontweight="bold", va="center", ha="right")
    ax.axhline(0, color="gray", ls=":", lw=0.8)
    ax.set_xlabel(r"Temperature $T$")
    ax.set_title(r"(b) Matched $t_0 = 1/0.653$ ($\ln t_0 = +0.43$)")
    ax.set_xlim(0.20, 0.725); ax.set_ylim(-4.2, 7.4); ax.grid(alpha=0.25); ax.legend(frameon=False, fontsize=7.2, loc="upper right")

    # Panel (c): Internal N=500 matched t0 = t0_reh (with explicit melting-front shading)
    ax = axes[2]
    rh_T = sorted(float(k) for k in st0["at_t0_rh"]["dEa_reh"].keys())
    y_hrh = [st0["at_t0_rh"]["harm_shifts"][f"{t:.2f}"] for t in Ts]
    e_hrh = [st0["at_t0_rh"]["harm_se"][f"{t:.2f}"] for t in Ts]
    ax.axvspan(0.28, 0.42, color="salmon", alpha=0.16, label=r"Melting fronts ($\beta_{\rm reh}=1.6\text{–}2.8$)")
    ax.plot(lit_T, [st0["at_t0_rh"]["lit_Ea_converted"][f"{t:.2f}"] for t in lit_T], "k*", ms=8, alpha=0.65,
            label=r"Ji et al. $\Delta E_a^{\rm lit} \to t_0^{\rm reh}$")
    ax.errorbar(rh_T, [st0["at_t0_rh"]["dEa_reh"][f"{t:.2f}"] for t in rh_T],
                yerr=[st0["at_t0_rh"]["dEa_reh_se"][f"{t:.2f}"] for t in rh_T],
                fmt="X", color="crimson", ms=7.5, zorder=5, label=r"Reheating $\Delta E_a^{\rm reh}$ ($N=500$)")
    ax.errorbar(Ts, y_hrh, yerr=e_hrh, fmt="^-", color="darkorange", lw=2.0, ms=5.5,
                label=r"Harmonic TST ($t_0^{\rm reh}$)")
    ax.errorbar(anh_T, [st0["at_t0_rh"]["anh_mean_shifts"][f"{t:.2f}"] for t in anh_T],
                yerr=[st0["at_t0_rh"]["anh_tot_se"][f"{t:.2f}"] for t in anh_T],
                fmt="D-", color="purple", lw=2.0, ms=5.5, label=r"Anharmonic TST mean ($t_0^{\rm reh}$)")
    ax.axhline(0, color="gray", ls=":", lw=0.8)
    ax.set_xlabel(r"Temperature $T$")
    ax.set_title(r"(c) Internal $N=500$, $t_0 = t_0^{\rm reh}$ (front-affected)")
    ax.set_xlim(0.28, 0.72); ax.set_ylim(-4.2, 6.2); ax.grid(alpha=0.25); ax.legend(frameon=False, fontsize=7.0, loc="upper right")

    fig.savefig(os.path.join(FIG_DIR, "fig4_master_comparison.png"))
    plt.close(fig)
    print(f"Saved 4 figures to {FIG_DIR}")


if __name__ == "__main__":
    make_all()
