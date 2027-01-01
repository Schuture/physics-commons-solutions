#!/usr/bin/env python3
"""
Part 1 (Test i): Quantitative test of polymer drag-reduction onset Wi_onset(c, Mw).

Tests the sharp prediction contrast between:
  - Lumley viscous / coil-stretch time criterion: Wi_onset ~ c^0 (alpha = 0)
  - Tabor-de Gennes (1986) / Sreenivasan-White (2000) wall-adapted elastic-energy
    balance: (c/c*) * Wi_onset^(pq - 1) = const  =>  Wi_onset ~ (c/c*)^(-alpha),
    with alpha = 2/3 (0.667, Flory/Pincus good solvent q=5/2, p=1),
         alpha = 4/5 (0.800, Flory cascade n=3/5),
         alpha = 1.000 (Hookean/Gaussian q=2, p=1),
         alpha = 4/11 (0.364, n=1 cascade).

Uses ONLY independently measured GPC + rheometer polymer parameters (zero per-concentration
fitting of tau_p) on compiled ViEDRA PEO (25, 50, 100, 200 wppm) and PAAm (50, 100 wppm)
datasets. Includes bootstrap 95% CIs, confounder-controlled regression (controlling for Mw
and PDI), matched-Mw comparisons, and full sensitivity tables (onset definition, shear-rate
definition, polydispersity Mn/Mw/Mz/Rh, and +/-5% calibration perturbations).
"""
import json
import os
import numpy as np

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")


def f_fanning_pk(Re):
    Re = np.asarray(Re, dtype=float)
    f = 0.0791 * np.maximum(Re, 3000.0) ** (-0.25)
    for _ in range(18):
        f = 1.0 / (4.0 * np.log10(np.maximum(Re * np.sqrt(f), 10.0)) - 0.4) ** 2
    return f


def extract_onset_from_curve(Re, f_F, DR, gamma_w, method="dr5"):
    """Extract onset (Re_onset, gamma_w_onset) from a single steady-state sweep curve."""
    ord_i = np.argsort(Re)
    Re, f_F, DR, gamma_w = Re[ord_i], f_F[ord_i], DR[ord_i], gamma_w[ord_i]

    if method.startswith("dr"):
        th = float(method[2:])
        # Require curve to rise above th at the high-Re end without isolated low-Re noise spikes
        if DR.max() < th or DR[-1] < th:
            return None
        # Last sustained upward crossing: find the last index where DR < th, so DR >= th for ALL higher Re
        below = np.where(DR < th)[0]
        if len(below) == 0:
            # Already above threshold across the entire sweep -> cannot bracket without extrapolation
            return None
        idx_lo = int(below[-1])
        idx_hi = idx_lo + 1
        if idx_hi >= len(DR) or DR[idx_hi] < th:
            return None
        # Linear interpolation in log(Re) and log(gamma_w)
        frac = (th - DR[idx_lo]) / max(DR[idx_hi] - DR[idx_lo], 1e-9)
        Re_on = float(np.exp(np.log(Re[idx_lo]) + frac * (np.log(Re[idx_hi]) - np.log(Re[idx_lo]))))
        gw_on = float(np.exp(np.log(gamma_w[idx_lo]) + frac * (np.log(gamma_w[idx_hi]) - np.log(gamma_w[idx_lo]))))
        return dict(Re_onset=Re_on, gamma_w_onset=gw_on)

    elif method == "pk_intercept":
        # Prandtl-Karman / Virk linear intercept in (X = log10(Re*sqrt(f_F)), Y = 1/sqrt(f_F))
        # Fit slope in the rising DR regime (5% <= DR <= 60%) and intersect Y_PK = 4.0*X - 0.4
        mask = (DR >= 5.0) & (DR <= 60.0)
        if mask.sum() < 3 or DR.min() > 15.0:
            return None
        X = np.log10(Re[mask] * np.sqrt(f_F[mask]))
        Y = 1.0 / np.sqrt(f_F[mask])
        slope, intercept = np.polyfit(X, Y, 1)
        if slope <= 4.8:  # must be meaningfully steeper than Prandtl-Karman slope 4.0
            return None
        X_on = (-0.4 - intercept) / (slope - 4.0)
        Y_on = 4.0 * X_on - 0.4
        if not (2.8 <= X_on <= 4.6 and Y_on > 8.0):
            return None
        f_on = 1.0 / (Y_on**2)
        Re_on = float((10.0**X_on) * Y_on)
        # Recover gamma_w_onset = tau_w / mu = 0.5 * f_on * Re_on^2 * (nu / D^2) using local Re -> gamma_w relation
        # Exact relation along PK: gamma_w_on / gamma_w_ref = (f_on * Re_on^2) / (f_ref * Re_ref^2)
        ref = np.argmin(np.abs(Re - Re_on))
        gw_on = float(gamma_w[ref] * (f_on * Re_on**2) / (f_F[ref] * Re[ref] ** 2))
        return dict(Re_onset=Re_on, gamma_w_onset=gw_on, pk_slope=float(slope))

    raise ValueError(f"Unknown onset method: {method}")


def bootstrap_ols(X, y, n_boot=5000, seed=42):
    """OLS with deterministic percentile bootstrap 95% CIs."""
    rng = np.random.default_rng(seed)
    n, p = X.shape
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    yhat = X @ beta
    ss_res = np.sum((y - yhat) ** 2)
    ss_tot = np.sum((y - y.mean()) ** 2)
    r2 = 1.0 - ss_res / max(ss_tot, 1e-12)
    boots = np.empty((n_boot, p))
    for b in range(n_boot):
        idx = rng.integers(0, n, size=n)
        Xb, yb = X[idx], y[idx]
        if np.linalg.matrix_rank(Xb) < p:
            boots[b] = np.nan
        else:
            boots[b], *_ = np.linalg.lstsq(Xb, yb, rcond=None)
    ci_lo = np.nanpercentile(boots, 2.5, axis=0)
    ci_hi = np.nanpercentile(boots, 97.5, axis=0)
    se = np.nanstd(boots, axis=0, ddof=1)
    return dict(beta=beta.tolist(), se=se.tolist(), ci_lo=ci_lo.tolist(), ci_hi=ci_hi.tolist(), r2=float(r2), n=int(n))


def run_part1(cal_q_scale=1.0, cal_l_scale=1.0, include_sensitivity=True, n_boot=5000, verbose=True):
    npz = np.load(os.path.join(DATA_DIR, "viedra_compiled.npz"))
    with open(os.path.join(DATA_DIR, "viedra_compiled_meta.json")) as f:
        meta = json.load(f)

    def collect_onsets(method="dr5", tau_key="tau_Z_w_ms", gamma_key="gamma_w_s", polymer_filter=None):
        rows = []
        for m in meta["sweeps"]:
            if not m["gpc_in_range"]:
                continue
            if polymer_filter is not None and m["polymer"] != polymer_filter:
                continue
            tau_ms = m.get(tau_key)
            if tau_ms is None or not np.isfinite(tau_ms) or tau_ms <= 0:
                continue
            k = m["key"]
            Re = npz[f"{k}_Re_sol"] * cal_q_scale
            f_F = npz[f"{k}_f_F"] / (cal_l_scale * cal_q_scale**2)
            f_PK = f_fanning_pk(Re)
            DR = (1.0 - f_F / f_PK) * 100.0
            gw = npz[f"{k}_{gamma_key}"] / cal_l_scale
            res = extract_onset_from_curve(Re, f_F, DR, gw, method=method)
            if res is None:
                continue
            tau_s = tau_ms * 1e-3
            Wi_on = tau_s * res["gamma_w_onset"]
            # Also buffer-layer Kolmogorov Weissenberg Wi_eta(y+=15) = (kappa*15)^(-1/2) * Wi_w
            Wi_buf = Wi_on / np.sqrt(0.41 * 15.0)
            rows.append(dict(
                sweep_id=m["sweep_id"], polymer=m["polymer"], series=m["series"],
                c_wppm=m["c_wppm"], c_over_cstar=m["c_over_cstar"],
                Mw_kDa=m["Mw_kDa"], PDI=m["PDI"] if m["PDI"] else 1.3,
                etaw_mL_g=m["etaw_mL_g"], tau_ms=tau_ms,
                Re_onset=res["Re_onset"], gamma_w_onset=res["gamma_w_onset"],
                Wi_onset=Wi_on, Wi_buf_onset=Wi_buf,
            ))
        return rows

    # Primary dataset: PEO (4 concentrations: 25, 50, 100, 200 wppm) and Combined (PEO + PAAm)
    peo_rows = collect_onsets("dr5", "tau_Z_w_ms", "gamma_w_s", "PEO")
    paam_rows = collect_onsets("dr5", "tau_Z_w_ms", "gamma_w_s", "PAAm")
    all_rows = peo_rows + paam_rows

    def analyze_group(rows, label):
        c = np.array([r["c_wppm"] for r in rows])
        cc = np.array([r["c_over_cstar"] for r in rows])
        mw = np.array([r["Mw_kDa"] for r in rows])
        pdi = np.array([r["PDI"] for r in rows])
        wi = np.array([r["Wi_onset"] for r in rows])
        re_on = np.array([r["Re_onset"] for r in rows])
        gw_on = np.array([r["gamma_w_onset"] for r in rows])

        # Model 1: ln(Wi_onset) = b0 - alpha * ln(c)
        X1 = np.column_stack([np.ones(len(rows)), -np.log(c)])
        fit_c = bootstrap_ols(X1, np.log(wi), n_boot=n_boot)
        # Model 2: ln(Wi_onset) = b0 - alpha_cc * ln(c/c*)
        X2 = np.column_stack([np.ones(len(rows)), -np.log(cc)])
        fit_cc = bootstrap_ols(X2, np.log(wi), n_boot=n_boot)
        # Model 3 (Confounder-controlled!): ln(Wi_onset) = b0 - alpha_ctrl * ln(c) + gamma_M * ln(Mw)
        X3 = np.column_stack([np.ones(len(rows)), -np.log(c), np.log(mw)])
        fit_ctrl_mw = bootstrap_ols(X3, np.log(wi), n_boot=n_boot)
        # Model 4 (Full controls: c, Mw, PDI):
        X4 = np.column_stack([np.ones(len(rows)), -np.log(c), np.log(mw), np.log(pdi)])
        fit_ctrl_full = bootstrap_ols(X4, np.log(wi), n_boot=n_boot)
        # Model 5: Raw Re_onset vs c (uncontrolled vs Mw-controlled)
        fit_Re_c = bootstrap_ols(np.column_stack([np.ones(len(rows)), -np.log(c)]), np.log(re_on), n_boot=n_boot)
        fit_Re_ctrl = bootstrap_ols(np.column_stack([np.ones(len(rows)), -np.log(c), np.log(mw)]), np.log(re_on), n_boot=n_boot)

        return dict(
            label=label, n=len(rows),
            Wi_med=float(np.median(wi)), Wi_iqr=[float(np.percentile(wi, 25)), float(np.percentile(wi, 75))],
            Wi_mean=float(np.mean(wi)), Wi_std=float(np.std(wi, ddof=1)),
            Wi_cv=float(np.std(wi, ddof=1) / np.mean(wi)),
            alpha_vs_c=dict(est=fit_c["beta"][1], ci95=[fit_c["ci_lo"][1], fit_c["ci_hi"][1]], r2=fit_c["r2"]),
            alpha_vs_c_cstar=dict(est=fit_cc["beta"][1], ci95=[fit_cc["ci_lo"][1], fit_cc["ci_hi"][1]], r2=fit_cc["r2"]),
            alpha_ctrl_Mw=dict(
                alpha_c=fit_ctrl_mw["beta"][1], ci95_c=[fit_ctrl_mw["ci_lo"][1], fit_ctrl_mw["ci_hi"][1]],
                gamma_Mw=fit_ctrl_mw["beta"][2], ci95_Mw=[fit_ctrl_mw["ci_lo"][2], fit_ctrl_mw["ci_hi"][2]],
                r2=fit_ctrl_mw["r2"],
            ),
            alpha_ctrl_Mw_PDI=dict(
                alpha_c=fit_ctrl_full["beta"][1], ci95_c=[fit_ctrl_full["ci_lo"][1], fit_ctrl_full["ci_hi"][1]],
                gamma_Mw=fit_ctrl_full["beta"][2], ci95_Mw=[fit_ctrl_full["ci_lo"][2], fit_ctrl_full["ci_hi"][2]],
                gamma_PDI=fit_ctrl_full["beta"][3], ci95_PDI=[fit_ctrl_full["ci_lo"][3], fit_ctrl_full["ci_hi"][3]],
                r2=fit_ctrl_full["r2"],
            ),
            Re_scaling_c=dict(est=fit_Re_c["beta"][1], ci95=[fit_Re_c["ci_lo"][1], fit_Re_c["ci_hi"][1]]),
            Re_scaling_ctrl_Mw=dict(est=fit_Re_ctrl["beta"][1], ci95=[fit_Re_ctrl["ci_lo"][1], fit_Re_ctrl["ci_hi"][1]]),
            rows=rows,
        )

    res_peo = analyze_group(peo_rows, "PEO (25-200 wppm)")
    res_paam = analyze_group(paam_rows, "PAAm (50-100 wppm)") if len(paam_rows) >= 4 else None
    res_all = analyze_group(all_rows, "Combined PEO+PAAm")

    # Matched-Mw band comparisons across PEO concentrations (eliminates degradation-rate confounding!)
    matched_bands = []
    for band_name, mw_lo, mw_hi in [("0.35-0.85 MDa (degraded)", 350, 850), ("1.0-2.1 MDa (moderate)", 1000, 2100)]:
        sub = [r for r in peo_rows if mw_lo <= r["Mw_kDa"] <= mw_hi]
        if len(sub) >= 3:
            cs = np.array([r["c_wppm"] for r in sub])
            wis = np.array([r["Wi_onset"] for r in sub])
            X = np.column_stack([np.ones(len(sub)), -np.log(cs)])
            beta, *_ = np.linalg.lstsq(X, np.log(wis), rcond=None)
            matched_bands.append(dict(
                band=band_name, n=len(sub), alpha_c=float(beta[1]),
                points=[dict(id=r["sweep_id"], c=r["c_wppm"], Mw=r["Mw_kDa"], Re_on=round(r["Re_onset"], 0), Wi_on=round(r["Wi_onset"], 3), cc=round(r["c_over_cstar"], 4)) for r in sorted(sub, key=lambda z: z["c_wppm"])]
            ))

    # Full sensitivity matrix on PEO (onset definition, tau/polydispersity definition, shear-rate definition)
    sensitivity = []
    if include_sensitivity:
        configs = [
            ("dr2", "tau_Z_w_ms", "gamma_w_s", "DR=2% | Mw | gamma_w,s"),
            ("dr5", "tau_Z_w_ms", "gamma_w_s", "DR=5% (primary) | Mw | gamma_w,s"),
            ("dr10", "tau_Z_w_ms", "gamma_w_s", "DR=10% | Mw | gamma_w,s"),
            ("pk_intercept", "tau_Z_w_ms", "gamma_w_s", "PK-intercept | Mw | gamma_w,s"),
            ("dr5", "tau_Z_n_ms", "gamma_w_s", "DR=5% | Mn (polydisp) | gamma_w,s"),
            ("dr5", "tau_Z_z_ms", "gamma_w_s", "DR=5% | Mz (high-M tail) | gamma_w,s"),
            ("dr5", "tau_Z_rh_ms", "gamma_w_s", "DR=5% | R_h Flory-Fox | gamma_w,s"),
            ("dr5", "tau_Z_w_ms", "gamma_w_sol", "DR=5% | Mw | gamma_w,sol (visc-corr)"),
        ]
        for mth, tk, gk, desc in configs:
            r_peo = collect_onsets(mth, tk, gk, "PEO")
            r_all = collect_onsets(mth, tk, gk, None)
            if len(r_peo) >= 5:
                a_p = analyze_group(r_peo, desc)
                a_a = analyze_group(r_all, desc)
                sensitivity.append(dict(
                    config=desc, n_peo=len(r_peo), n_all=len(r_all),
                    Wi_med_peo=round(a_p["Wi_med"], 3),
                    alpha_c_peo=round(a_p["alpha_vs_c"]["est"], 3),
                    ci_c_peo=[round(x, 3) for x in a_p["alpha_vs_c"]["ci95"]],
                    alpha_ctrl_peo=round(a_p["alpha_ctrl_Mw"]["alpha_c"], 3),
                    ci_ctrl_peo=[round(x, 3) for x in a_p["alpha_ctrl_Mw"]["ci95_c"]],
                    alpha_cc_peo=round(a_p["alpha_vs_c_cstar"]["est"], 3),
                    alpha_ctrl_all=round(a_a["alpha_ctrl_Mw"]["alpha_c"], 3),
                    ci_ctrl_all=[round(x, 3) for x in a_a["alpha_ctrl_Mw"]["ci95_c"]],
                ))

    out = dict(
        theory_benchmarks=dict(
            lumley_viscous_alpha=0.0,
            tdg_sw_flory_pincus_alpha=round(2.0 / 3.0, 4),
            tdg_sw_flory_cascade_alpha=round(4.0 / 5.0, 4),
            tdg_sw_gaussian_alpha=1.0,
            tdg_sw_n1_cascade_alpha=round(4.0 / 11.0, 4),
        ),
        peo=res_peo,
        paam=res_paam,
        combined=res_all,
        matched_Mw_bands=matched_bands,
        sensitivity=sensitivity,
    )

    if verbose:
        print("=== PART 1: ONSET WEISSENBERG SCALING TEST (i) ===")
        for grp in [res_peo, res_paam, res_all]:
            if grp is None:
                continue
            print(f"\n[{grp['label']}] n={grp['n']} | Wi_onset med={grp['Wi_med']:.3f} (IQR {grp['Wi_iqr'][0]:.3f}-{grp['Wi_iqr'][1]:.3f}, CV={grp['Wi_cv']:.2f})")
            print(f"  Uncontrolled ln(Wi) vs -ln(c)    : alpha = {grp['alpha_vs_c']['est']:+.3f}  95% CI [{grp['alpha_vs_c']['ci95'][0]:+.3f}, {grp['alpha_vs_c']['ci95'][1]:+.3f}]  (R^2={grp['alpha_vs_c']['r2']:.3f})")
            print(f"  Uncontrolled ln(Wi) vs -ln(c/c*) : alpha*= {grp['alpha_vs_c_cstar']['est']:+.3f}  95% CI [{grp['alpha_vs_c_cstar']['ci95'][0]:+.3f}, {grp['alpha_vs_c_cstar']['ci95'][1]:+.3f}]  (R^2={grp['alpha_vs_c_cstar']['r2']:.3f})")
            cm = grp["alpha_ctrl_Mw"]
            print(f"  Mw-controlled ln(Wi) vs -ln(c)   : alpha = {cm['alpha_c']:+.3f}  95% CI [{cm['ci95_c'][0]:+.3f}, {cm['ci95_c'][1]:+.3f}] | gamma_Mw={cm['gamma_Mw']:+.3f} [{cm['ci95_Mw'][0]:+.3f}, {cm['ci95_Mw'][1]:+.3f}] (R^2={cm['r2']:.3f})")
            cf = grp["alpha_ctrl_Mw_PDI"]
            print(f"  Mw+PDI-ctrl   ln(Wi) vs -ln(c)   : alpha = {cf['alpha_c']:+.3f}  95% CI [{cf['ci95_c'][0]:+.3f}, {cf['ci95_c'][1]:+.3f}] | gamma_PDI={cf['gamma_PDI']:+.3f} (R^2={cf['r2']:.3f})")

        print("\n--- PEO Individual Onset Points (DR=5%, primary) ---")
        for r in sorted(peo_rows, key=lambda x: (x["c_wppm"], -x["Mw_kDa"])):
            print(f"  {r['sweep_id']:12s} c={r['c_wppm']:3.0f} c/c*={r['c_over_cstar']:.4f} Mw={r['Mw_kDa']:6.1f}k tauZ={r['tau_ms']:.4f}ms Re_on={r['Re_onset']:7.0f} gw_on={r['gamma_w_onset']:7.0f} Wi_on={r['Wi_onset']:.3f}")

        print("\n--- Matched-Mw PEO Concentration Bands ---")
        for mb in matched_bands:
            print(f"  Band {mb['band']} (n={mb['n']}): alpha_c = {mb['alpha_c']:+.3f}")
            for pt in mb["points"]:
                print(f"    {pt['id']:12s} c={pt['c']:3.0f} c/c*={pt['cc']:.4f} Mw={pt['Mw']:6.1f}k Re_on={pt['Re_on']:7.0f} Wi_on={pt['Wi_on']:.3f}")

        print("\n--- Sensitivity Table (PEO & Combined) ---")
        for s in sensitivity:
            print(f"  {s['config']:38s} | n={s['n_peo']:2d} Wi_med={s['Wi_med_peo']:5.3f} | PEO a_c={s['alpha_c_peo']:+.3f} {s['ci_c_peo']} | PEO a_ctrl={s['alpha_ctrl_peo']:+.3f} {s['ci_ctrl_peo']} | ALL a_ctrl={s['alpha_ctrl_all']:+.3f} {s['ci_ctrl_all']}")

    return out


if __name__ == "__main__":
    run_part1(verbose=True)
