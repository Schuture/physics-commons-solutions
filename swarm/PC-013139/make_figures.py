"""Generate publication-quality summary figures for PC-013139 in submission/PC-013139/figures/."""
import json
import os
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
        "font.size": 10, "axes.labelsize": 11, "axes.titlesize": 11,
        "legend.fontsize": 8.5, "xtick.labelsize": 9, "ytick.labelsize": 9,
        "figure.dpi": 150, "savefig.bbox": "tight",
    })

    # Load core datasets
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
    log_nu_ref = float(np.median([r["log_nu_eff"] for r in by_T5[T_ref]]))

    # Load reheating fit
    reh_path = os.path.join(DATA_DIR, "reheat_N500.json")
    import sys
    sys.path.insert(0, _DIR)
    from stage4_analyze import fit_reheating
    reh = fit_reheating(reh_path)
    log_t0_rh = reh["shared_log_t0"]
    log_t0_lit = -7.58

    # Optional anharmonic clean cv=0 dataset
    anh_path = os.path.join(DATA_DIR, "anh_N500_cv0_clean.json")
    anh = json.load(open(anh_path)) if os.path.exists(anh_path) else []

    # --- Figure 1: Unnormalized cumulative spectrum F_T(x) & collapse (bare vs harmonic) ---
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.0))
    cmap = plt.cm.viridis
    F_grid = np.linspace(4.0, 22.0, 37)

    def unnorm_shift_curve(fn):
        mat = {}
        for T in Ts:
            vals = np.sort(np.array([fn(r) for r in by_T5[T] if np.isfinite(fn(r))]))
            nc = cfg5[T]
            mat[T] = np.array([vals[min(len(vals) - 1, max(0, int(round(fc * nc)) - 1))] for fc in F_grid])
        ref = mat[T_ref]
        sh = {T: float(np.mean(mat[T] - ref)) for T in Ts}
        return sh

    sh_bare = unnorm_shift_curve(lambda r: r["dE_f"])
    sh_hal = unnorm_shift_curve(lambda r: r["dE_f"] - r["T"] * (r["log_nu_eff"] - log_nu_ref))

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

    axes[1].set_xlabel(r"$\Delta E - \Delta E_g(T)$")
    axes[1].set_title(r"(b) Shifted bare collapse")
    axes[1].set_xlim(0, 14); axes[1].set_ylim(0, 38)

    axes[2].set_xlabel(r"$\Delta F_{\rm harm}^{\rm (al)} - \Delta E_g^{\rm harm,al}(T)$")
    axes[2].set_title(r"(c) Shifted harmonic-TST collapse ($\nu_{\rm ref}$ aligned)")
    axes[2].set_xlim(0, 14); axes[2].set_ylim(0, 38)
    for ax in axes:
        ax.grid(alpha=0.25)
    fig.savefig(os.path.join(FIG_DIR, "fig1_spectrum_collapse.png"))
    plt.close(fig)

    # --- Figure 2: Meyer-Neldel log(nu_eff) vs E, and Full-box vs Local-shell T-dependence ---
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.2), gridspec_kw={"wspace": 0.38})
    E_all = np.array([r["dE_f"] for r in recs5])
    ln_all = np.array([r["log_nu_eff"] for r in recs5])
    lnl_all = np.array([r["log_nu_loc"] for r in recs5])
    T_all = np.array([r["T"] for r in recs5])
    sc = axes[0].scatter(E_all, ln_all, c=T_all, s=12, alpha=0.45, cmap="viridis")
    # Binned means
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

    # Panel (b): Full-box vs local-shell (R=3.5) mean log(nu_eff) vs T
    full_m, full_se, loc_m, loc_se = [], [], [], []
    for T in Ts:
        sub = by_T5[T]
        vf = np.array([r["log_nu_eff"] for r in sub])
        vl = np.array([r["log_nu_loc"] for r in sub if np.isfinite(r["log_nu_loc"])])
        full_m.append(np.mean(vf)); full_se.append(np.std(vf, ddof=1) / np.sqrt(len(vf)))
        loc_m.append(np.mean(vl)); loc_se.append(np.std(vl, ddof=1) / np.sqrt(len(vl)))
    axes[1].errorbar(Ts, full_m, yerr=full_se, fmt="o-", color="navy", lw=2, label=r"Full-box $\ln \nu_{\rm eff}$")
    axes[1].errorbar(Ts, loc_m, yerr=loc_se, fmt="s--", color="darkorange", lw=2, label=r"Local shell ($R=3.5$) $\ln \nu_{\rm loc}$")
    # Overlay N=1000 if available
    n1k_path = os.path.join(DATA_DIR, "excitations_N1000.json")
    if os.path.exists(n1k_path):
        d1k = json.load(open(n1k_path))
        by1k = {}
        for r in d1k["records"]:
            by1k.setdefault(r["T"], []).append(r)
        T1k = sorted(by1k.keys())
        fm1 = [np.mean([r["log_nu_eff"] for r in by1k[t]]) for t in T1k]
        fs1 = [np.std([r["log_nu_eff"] for r in by1k[t]], ddof=1) / np.sqrt(len(by1k[t])) for t in T1k]
        lm1 = [np.mean([r["log_nu_loc"] for r in by1k[t] if np.isfinite(r["log_nu_loc"])]) for t in T1k]
        axes[1].errorbar(T1k, fm1, yerr=fs1, fmt="^", color="teal", ms=7, label=r"Full-box ($N=1000$)")
        axes[1].plot(T1k, lm1, "v", color="brown", ms=6, label=r"Local shell ($N=1000$)")
    axes[1].axhline(0, color="gray", lw=0.8, ls=":")
    axes[1].set_xlabel(r"Parent temperature $T$")
    axes[1].set_ylabel(r"Mean $\ln \nu_{\rm eff}$")
    axes[1].set_title(r"(b) Core stiffening vs far-field compensation")
    axes[1].grid(alpha=0.25); axes[1].legend(frameon=False, fontsize=8)
    fig.savefig(os.path.join(FIG_DIR, "fig2_vibrational_entropy.png"))
    plt.close(fig)

    # --- Figure 3: Anharmonic delta F_anh(T) and low-T / direct-MD verification ---
    fig, axes = plt.subplots(1, 2, figsize=(10.2, 4.1))
    if anh:
        # Native-T clean points (ov >= 0.12, abs(dF_anh) < 4.5, T_meas == T_par)
        clean_nat = [r for r in anh if r["cv_mode"] == 0 and abs(r["T_meas"] - r["T_par"]) < 1e-4
                     and r["r_cage"] > 0 and r["ov_min"] >= 0.12 and abs(r["delta_F_anh"]) < 4.5
                     and not (r["tag"] == "N500_T0.50_s0" and r["eid"] == 17 and r["r_cage"] != 0.80)]
        # Deduplicate by (tag, eid, T_meas) keeping main r_cage
        seen = {}
        for r in clean_nat:
            seen[(r["tag"], r["eid"], round(r["T_meas"], 3))] = r
        cn = list(seen.values())
        t_u = sorted(set(round(r["T_meas"], 2) for r in cn))
        means, ses, meds = [], [], []
        for t in t_u:
            vs = np.array([r["delta_F_anh"] for r in cn if abs(r["T_meas"] - t) < 1e-3])
            axes[0].scatter([t] * len(vs) + np.random.default_rng(1).uniform(-0.008, 0.008, len(vs)),
                            vs, s=22, alpha=0.55, color="steelblue")
            means.append(np.mean(vs)); meds.append(np.median(vs))
            ses.append(np.std(vs, ddof=1) / np.sqrt(len(vs)) if len(vs) > 1 else 0.0)
        axes[0].errorbar(t_u, means, yerr=ses, fmt="o-", color="crimson", lw=2, ms=6, label="Mean ± SE")
        axes[0].plot(t_u, meds, "s--", color="k", lw=1.3, ms=4, label="Median")
        axes[0].axhline(0, color="gray", ls=":", lw=1)
        axes[0].set_xlabel(r"Temperature $T = T_{\rm par}$")
        axes[0].set_ylabel(r"$\delta F_{\rm anh} = \Delta F_{\rm TST} - \Delta F_{\rm harm}$")
    axes[1].set_title(r"(a) Anharmonic barrier correction (US+WHAM, $|\delta F|<4.5$)") if False else axes[0].set_title(r"(a) Anharmonic correction (US+WHAM, $|\delta F|<4.5$)")
    axes[0].grid(alpha=0.25); axes[0].legend(frameon=False)

    # Panel (b): e=17 T_meas scan + direct unbiased MD rate check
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
    axes[1].grid(alpha=0.25); axes[1].legend(frameon=False, fontsize=8)
    fig.savefig(os.path.join(FIG_DIR, "fig3_anharmonic_validation.png"))
    plt.close(fig)

    # --- Figure 4: Master comparison E_g(T) - E_g(0.50) vs E_a(T) - E_a(0.50) ---
    fig, ax = plt.subplots(figsize=(6.8, 4.6))
    sh_ht0 = unnorm_shift_curve(lambda r: r["dE_f"] - r["T"] * (r["log_nu_eff"] + log_t0_rh))
    # Reheating dEa
    rh_Ts = sorted([float(k) for k in reh["shared_E_a"].keys()])
    ea_ref = reh["shared_E_a"]["0.50"]["E_a"]
    dEa_rh = [reh["shared_E_a"][f"{t:.2f}"]["E_a"] - ea_ref for t in rh_Ts]
    dEa_se = [reh["shared_E_a"][f"{t:.2f}"]["E_a_se"] for t in rh_Ts]

    # Bootstrap SE for bare and harm
    def boot_se(fn):
        ses = {}
        rng = np.random.default_rng(42)
        for T in Ts:
            if T == T_ref:
                ses[T] = 0.0; continue
            sT = sorted(set(r["seed"] for r in by_T5[T]))
            sR = sorted(set(r["seed"] for r in by_T5[T_ref]))
            dT = {s: np.array([fn(r) for r in by_T5[T] if r["seed"] == s and np.isfinite(fn(r))]) for s in sT}
            dR = {s: np.array([fn(r) for r in by_T5[T_ref] if r["seed"] == s and np.isfinite(fn(r))]) for s in sR}
            bs = []
            for _ in range(250):
                pT = rng.choice(sT, len(sT), replace=True); pR = rng.choice(sR, len(sR), replace=True)
                vT = np.sort(np.concatenate([dT[x] for x in pT])); vR = np.sort(np.concatenate([dR[x] for x in pR]))
                mT = np.array([vT[min(len(vT)-1, max(0, int(round(fc*len(pT)))-1))] for fc in F_grid])
                mR = np.array([vR[min(len(vR)-1, max(0, int(round(fc*len(pR)))-1))] for fc in F_grid])
                bs.append(float(np.mean(mT - mR)))
            ses[T] = float(np.std(bs, ddof=1))
        return ses

    se_b = boot_se(lambda r: r["dE_f"])
    se_h = boot_se(lambda r: r["dE_f"] - r["T"] * (r["log_nu_eff"] - log_nu_ref))

    ax.errorbar(Ts, [sh_bare[t] for t in Ts], yerr=[se_b[t] for t in Ts], fmt="o-", color="navy", lw=2, label=r"Bare $\Delta E_g(T)$ ($T=0$)")
    ax.errorbar(Ts, [sh_hal[t] for t in Ts], yerr=[se_h[t] for t in Ts], fmt="s--", color="teal", lw=2, label=r"Harmonic TST ($\nu_{\rm ref}$ aligned)")
    ax.plot(Ts, [sh_ht0[t] for t in Ts], "^:", color="darkorange", lw=1.8, ms=6, label=r"Harmonic TST (fixed $t_0^{\rm reh}=5.9\times 10^{-3}$)")
    # Add anharmonic-corrected harmonic (aligned) curve if available
    if anh:
        clean_nat = {}
        for r in anh:
            if (r["cv_mode"] == 0 and abs(r["T_meas"] - r["T_par"]) < 1e-4 and r["r_cage"] > 0
                    and r["ov_min"] >= 0.12 and abs(r["delta_F_anh"]) < 4.5
                    and not (r["tag"] == "N500_T0.50_s0" and r["eid"] == 17 and r["r_cage"] != 0.80)):
                clean_nat[(r["tag"], r["eid"], round(r["T_meas"], 2))] = r
        t_anh = sorted(set(k[2] for k in clean_nat))
        if 0.50 in t_anh:
            m_anh = {t: float(np.mean([v["delta_F_anh"] for k, v in clean_nat.items() if k[2] == t])) for t in t_anh}
            se_anh = {t: float(np.std([v["delta_F_anh"] for k, v in clean_nat.items() if k[2] == t], ddof=1) /
                               np.sqrt(sum(1 for k in clean_nat if k[2] == t))) for t in t_anh}
            y_anh = [sh_hal[t] + (m_anh[t] - m_anh[0.50]) for t in t_anh]
            ye_anh = [np.sqrt(se_h[t] ** 2 + se_anh[t] ** 2) for t in t_anh]
            ax.errorbar(t_anh, y_anh, yerr=ye_anh, fmt="D-", color="purple", lw=2, ms=6, label=r"Anharmonic $\Delta E_g^{\rm anh}$ (aligned)")
    ax.errorbar(rh_Ts, dEa_rh, yerr=dEa_se, fmt="X", color="crimson", ms=8, label=r"Measured $\Delta E_a^{\rm reh}(T)$ ($N=500$)")
    # Literature reference points from Ji et al. 2025 Fig. 1(c,d)
    lit_T = [0.60, 0.54, 0.50, 0.45, 0.40, 0.35, 0.30]
    lit_dEg = [-1.6, -0.7, 0.0, 1.1, 2.1, 3.6, 4.9]
    ax.plot(lit_T, lit_dEg, "k*", ms=8, alpha=0.65, label=r"Ji et al. (2025) bare $E_g$ ($N=2000$)")
    ax.axhline(0, color="gray", ls=":", lw=0.8)
    ax.set_xlabel(r"Temperature $T$")
    ax.set_ylabel(r"Barrier shift relative to $T_{\rm ref}=0.50$")
    ax.set_title(r"Excitation-spectrum shift: bare vs harmonic vs anharmonic")
    ax.grid(alpha=0.25); ax.legend(frameon=False, fontsize=7.8)
    fig.savefig(os.path.join(FIG_DIR, "fig4_master_comparison.png"))
    plt.close(fig)
    print(f"Saved 4 figures to {FIG_DIR}")


if __name__ == "__main__":
    make_all()
