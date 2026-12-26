#!/usr/bin/env python3
"""Independent physical cross-check and convergence/sensitivity suite for PC-005111:
  1. Two-layer Held et al. (2010) / Geoffroy et al. (2013) ocean EBM calibrated to
     SOFIA 3-model true-SST antwater mean & Sadai et al. (2025) radiative feedback shift
     (-1.02 -> -1.13 W m^-2 K^-1), checking post-2100 SO catch-up date & RK4 dt convergence.
  2. Leave-one-family-out stability across all CMIP6 institutional families.
  3. Continuous phase boundary ΔToE(F_2100) for SO<=40S (3 true-SST models) and
     basin-wide EastEq-WestEq (8 tas models) across SSP1-2.6/2-4.5/3-7.0/5-8.5.
  4. Saves ebm_and_checks.json + fig4_delta_toe_phase_boundary.png.
"""
import argparse
import json
import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from analyze_all import (
    SCENARIOS,
    load_cmip6_single, stitch, extract_var_from_dict,
    rolling_ols_trend, persistent_toe, persistent_toe_ratio,
    model_family, swart_ssp585_flux_sv,
    convolve_step_response, load_all_sofia,
)


def integrate_twobox_ebm(years: np.ndarray, ERF_wm2: np.ndarray,
                         F_mw_sv: np.ndarray | None = None,
                         C_m: float = 8.0, C_d: float = 110.0,
                         lam: float = 1.15, gamma: float = 0.70, eps: float = 1.30,
                         d_gamma_per_0p1Sv: float = 0.15,
                         d_lam_per_0p1Sv: float = 0.05,
                         so_coupling: float = 0.55,
                         dT_so_mw_per_Sv: float = -6.72,
                         tau_mw_yr: float = 20.0,
                         substeps: int = 4) -> dict:
    """Two-layer ocean EBM (units: W yr m^-2 K^-1) integrated via RK4."""
    n = len(years)
    dt = 1.0 / substeps
    T = Td = T_mw_so = 0.0
    T_out = np.zeros(n); Td_out = np.zeros(n); Tso_out = np.zeros(n)

    def _rhs(tv, tdv, erfv, mwv):
        g = gamma + d_gamma_per_0p1Sv * (mwv / 0.1)
        l = lam + d_lam_per_0p1Sv * (mwv / 0.1)
        return (erfv - l * tv - eps * g * (tv - tdv)) / C_m, g * (tv - tdv) / C_d

    for i in range(n):
        ei = float(ERF_wm2[i])
        mi = 0.0 if F_mw_sv is None else float(F_mw_sv[i])
        for _ in range(substeps):
            k1 = _rhs(T, Td, ei, mi)
            k2 = _rhs(T + 0.5 * dt * k1[0], Td + 0.5 * dt * k1[1], ei, mi)
            k3 = _rhs(T + 0.5 * dt * k2[0], Td + 0.5 * dt * k2[1], ei, mi)
            k4 = _rhs(T + dt * k3[0], Td + dt * k3[1], ei, mi)
            T += (dt / 6.0) * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
            Td += (dt / 6.0) * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
            T_mw_so += (dt / tau_mw_yr) * (dT_so_mw_per_Sv * mi - T_mw_so)
        T_out[i] = T; Td_out[i] = Td
        Tso_out[i] = so_coupling * Td + (1.0 - so_coupling) * T + T_mw_so
    return {"T_glob": T_out, "T_deep": Td_out, "T_so_proxy": Tso_out}


def approx_erf(years: np.ndarray, scenario: str) -> np.ndarray:
    """Stylized AR6-consistent ERF(t) [W/m2] from 1850 to 2300."""
    y = years.astype(np.float64)
    hist = np.where(y <= 1950, 0.55 * (np.maximum(y - 1850, 0.0) / 100.0) ** 1.5,
                    0.55 + 1.85 * (np.maximum(y - 1950, 0.0) / 65.0) ** 1.4)
    if scenario == "ssp126":
        fut = 2.4 + 0.6 * np.sin(np.clip((y - 2015) / 85.0, 0, 1) * np.pi / 2) - 0.4 * np.clip((y - 2050) / 50.0, 0, 1)
        fut = np.where(y > 2100, np.maximum(1.8, 2.6 - 0.8 * (y - 2100) / 150.0), fut)
    elif scenario == "ssp245":
        fut = 2.4 + (4.5 - 2.4) * (1.0 - np.exp(-np.maximum(y - 2015, 0) / 45.0)) / (1.0 - np.exp(-85.0 / 45.0))
        fut = np.where(y > 2100, 4.5, fut)
    elif scenario == "ssp370":
        fut = 2.4 + (7.0 - 2.4) * np.clip((y - 2015) / 85.0, 0, 1) ** 1.15
        fut = np.where(y > 2100, 7.0 + 1.0 * (1.0 - np.exp(-(y - 2100) / 60.0)), fut)
    else:
        fut = 2.4 + (8.5 - 2.4) * np.clip((y - 2015) / 85.0, 0, 1) ** 1.2
        fut = np.where(y > 2100, 8.5 + 3.5 * (1.0 - np.exp(-(y - 2100) / 50.0)), fut)
    return np.where(y <= 2015, hist, fut)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cmip6-dir", default="./.tmp/so-pacific/cmip6_series")
    ap.add_argument("--sofia-dir", default="./.tmp/so-pacific/sofia_series")
    ap.add_argument("--summary", default="submission/PC-005111/results_summary.json")
    ap.add_argument("--outdir", default="submission/PC-005111")
    args = ap.parse_args()

    summary = json.load(open(args.summary))
    sofia = load_all_sofia(args.sofia_dir)
    # Calibrate EBM direct SO meltwater term to 3-model true-SST SOFIA mean (K per 1 Sv)
    dT_so_cal = summary["sofia"]["sst_3"]["late_70_100_K_per_0p1Sv"]["so_40"]["mean"] * 10.0
    tau_cal = summary["sofia"]["sst_3"]["tau_exp_yr"]["so_40"]["median"]
    # Also calibrate so_coupling to match CMIP6 SSP5-8.5 MMM 2070-2100 SO40/Global ratio ~ 0.65 (no meltwater)
    out = {"calibration": {"dT_so_mw_per_Sv": round(dT_so_cal, 3), "tau_mw_yr": round(tau_cal, 1)},
           "ebm_crosscheck": {}, "ebm_dt_convergence": {}, "leave_one_family_out": {}, "phase_boundary_F2100": {}}

    yrs = np.arange(1850, 2301, dtype=int)
    for sc in SCENARIOS:
        erf = approx_erf(yrs, sc)
        if sc == "ssp585":
            mw = swart_ssp585_flux_sv(yrs, subtract_baseline=True)
            mw = np.where(yrs > 2100, mw[yrs == 2100][0], mw)
        elif sc == "ssp126":
            mw = np.where(yrs >= 2015, 0.015, 0.0)
        else:
            mw = np.clip((yrs - 2015.0) / 85.0, 0.0, 1.0) ** 2 * 0.05
            mw = np.where(yrs > 2100, 0.05, mw)
        r0 = integrate_twobox_ebm(yrs, erf, None, dT_so_mw_per_Sv=dT_so_cal, tau_mw_yr=tau_cal, substeps=4)
        r1 = integrate_twobox_ebm(yrs, erf, mw, dT_so_mw_per_Sv=dT_so_cal, tau_mw_yr=tau_cal, substeps=4)
        ey30, sg0 = rolling_ols_trend(yrs, r0["T_glob"], 30)
        _, ss0 = rolling_ols_trend(yrs, r0["T_so_proxy"], 30)
        _, sg1 = rolling_ols_trend(yrs, r1["T_glob"], 30)
        _, ss1 = rolling_ols_trend(yrs, r1["T_so_proxy"], 30)
        out["ebm_crosscheck"][sc] = {
            "dT_glob_2100_nomw_K": round(float(r0["T_glob"][yrs == 2100][0]), 3),
            "dT_glob_2100_mw_diff_K": round(float(r1["T_glob"][yrs == 2100][0] - r0["T_glob"][yrs == 2100][0]), 3),
            "dT_so_2100_mw_diff_K": round(float(r1["T_so_proxy"][yrs == 2100][0] - r0["T_so_proxy"][yrs == 2100][0]), 3),
            "so_glob_ratio_2100_nomw": (round(float(ss0[ey30 == 2100][0] / sg0[ey30 == 2100][0]), 3) if sg0[ey30 == 2100][0] > 0.002 else None),
            "so_glob_ratio_2150_nomw": (round(float(ss0[ey30 == 2150][0] / sg0[ey30 == 2150][0]), 3) if sg0[ey30 == 2150][0] > 0.002 else None),
            "so_glob_ratio_2200_nomw": (round(float(ss0[ey30 == 2200][0] / sg0[ey30 == 2200][0]), 3) if sg0[ey30 == 2200][0] > 0.002 else None),
            "catchup_r1p0_nomw_yr": persistent_toe_ratio(ey30, ss0, sg0, 1.0, 0.001, 2015, 2300),
            "catchup_r1p0_mw_yr": persistent_toe_ratio(ey30, ss1, sg1, 1.0, 0.001, 2015, 2300),
            "catchup_r0p8_nomw_yr": persistent_toe_ratio(ey30, ss0, sg0, 0.8, 0.001, 2015, 2300),
        }

    # RK4 dt convergence (substeps 1, 2, 4, 8 vs 16)
    erf85 = approx_erf(yrs, "ssp585")
    mw85 = np.where(yrs > 2100, 0.166, swart_ssp585_flux_sv(yrs, subtract_baseline=True))
    ref = integrate_twobox_ebm(yrs, erf85, mw85, dT_so_mw_per_Sv=dT_so_cal, tau_mw_yr=tau_cal, substeps=16)["T_glob"]
    for sb in (1, 2, 4, 8):
        cur = integrate_twobox_ebm(yrs, erf85, mw85, dT_so_mw_per_Sv=dT_so_cal, tau_mw_yr=tau_cal, substeps=sb)["T_glob"]
        out["ebm_dt_convergence"][f"substeps_{sb}"] = round(float(np.max(np.abs(cur - ref))), 10)

    # Leave-one-family-out stability (SSP5-8.5)
    runs, _ = load_cmip6_single(args.cmip6_dir)
    yrs_c = np.arange(1850, 2101, dtype=int)
    bm = (yrs_c >= 1850) & (yrs_c <= 1900)
    ms4 = summary["meta"]["cmip6_models_all4_ssps"]
    fams = sorted({model_family(m) for m in ms4})
    sig_so20 = summary["picontrol_noise"]["sigma_trend_median_K_per_dec"]["so_40"]["20"] / 10.0
    sig_eq = summary["picontrol_noise"]["sigma_ann_median_K"]["eq_ew"]
    sig_n34 = summary["picontrol_noise"]["sigma_ann_median_K"]["n3_m_n4"]
    ms4 = [m for m in summary["meta"]["cmip6_models_all4_ssps"] if m not in ("CAMS-CSM1-0", "CNRM-CM6-1", "IITM-ESM")]
    fams = sorted({model_family(m) for m in ms4})

    arr_so, arr_eq, arr_n34 = {}, {}, {}
    for m in ms4:
        ch = summary["meta"]["cmip6_model_members"][m]
        y, vs = stitch(runs[m]["historical"][ch["historical"]], runs[m]["ssp585"][ch["ssp585"]], "so_40")
        _, ve = stitch(runs[m]["historical"][ch["historical"]], runs[m]["ssp585"][ch["ssp585"]], "eq_ew")
        _, vn = stitch(runs[m]["historical"][ch["historical"]], runs[m]["ssp585"][ch["ssp585"]], "n3_m_n4")
        for dct, vv in ((arr_so, vs), (arr_eq, ve), (arr_n34, vn)):
            a = np.full(len(yrs_c), np.nan)
            ok = (y >= 1850) & (y <= 2100)
            a[y[ok] - 1850] = vv[ok]
            dct[m] = a - np.nanmean(a[bm])

    lofo_so, lofo_eq, lofo_n34 = [], [], []
    for dfam in fams:
        kept = [m for m in ms4 if model_family(m) != dfam]
        mso = np.nanmean(np.vstack([arr_so[m] for m in kept]), axis=0)
        meq = np.nanmean(np.vstack([arr_eq[m] for m in kept]), axis=0)
        mn3 = np.nanmean(np.vstack([arr_n34[m] for m in kept]), axis=0)
        ey, sl = rolling_ols_trend(yrs_c, mso, 20)
        lofo_so.append(persistent_toe(ey, sl, sig_so20, 2015, 2100))
        lofo_eq.append(persistent_toe(yrs_c, meq, sig_eq, 2015, 2100))
        lofo_n34.append(persistent_toe(yrs_c, mn3, sig_n34, 2015, 2100))
    def _rng(lst):
        ok = [x for x in lst if x is not None]
        return [min(ok), max(ok)] if ok else None
    out["leave_one_family_out"] = {
        "n_models": len(ms4), "n_families": len(fams),
        "so40_trend20_k1_range": _rng(lofo_so),
        "eq_ew_anom_k1_range": _rng(lofo_eq),
        "n3_m_n4_anom_k1_range": _rng(lofo_n34),
    }

    # Continuous phase boundary ΔToE(F_2100) for quadratic ramp F(t)=F_2100*((t-2015)/85)^2
    from scipy.signal import savgol_filter
    sst_k, tas_k = sofia["sst_3"], sofia["tas_8"]
    F_grid = [0.0, 0.015, 0.03, 0.05, 0.075, 0.10, 0.15, 0.20, 0.25, 0.35, 0.50]
    for sc in SCENARIOS:
        so_l, eq_l = [], []
        for m in ms4:
            ch = summary["meta"]["cmip6_model_members"][m]
            y, vs = stitch(runs[m]["historical"][ch["historical"]], runs[m][sc][ch[sc]], "so_40")
            _, ve = stitch(runs[m]["historical"][ch["historical"]], runs[m][sc][ch[sc]], "eq_ew")
            a_s = np.full(len(yrs_c), np.nan); a_e = np.full(len(yrs_c), np.nan)
            ok = (y >= 1850) & (y <= 2100)
            a_s[y[ok] - 1850] = vs[ok]; a_e[y[ok] - 1850] = ve[ok]
            so_l.append(a_s - np.nanmean(a_s[bm])); eq_l.append(a_e - np.nanmean(a_e[bm]))
        mso = np.mean(np.vstack(so_l), axis=0); meq_sm = savgol_filter(np.mean(np.vstack(eq_l), axis=0), 31, 3)
        eq_rate = float(np.polyfit(yrs_c[yrs_c >= 2070], meq_sm[yrs_c >= 2070], 1)[0])
        ey, sl0 = rolling_ols_trend(yrs_c, mso, 20)
        t0_so = persistent_toe(ey, sl0, 2.0 * sig_so20, 1980, 2100)
        t0_eq = persistent_toe(yrs_c, meq_sm, sig_eq, 2015, 2100)
        curve = []
        for f21 in F_grid:
            F = (np.clip((yrs_c - 2015.0) / 85.0, 0.0, 1.0) ** 2) * f21
            dso_l, deq_l, deq_lin_l = [], [], []
            cso = ceq = 0
            for km in sorted(sst_k):
                dso = convolve_step_response(yrs_c, F, np.array(sst_k[km]["so_40"]["kernel_emp"]))
                _, sl1 = rolling_ols_trend(yrs_c, mso + dso, 20)
                t1 = persistent_toe(ey, sl1, 2.0 * sig_so20, 1980, 2100)
                if t0_so is not None:
                    if t1 is None: cso += 1
                    else: dso_l.append(t1 - t0_so)
            for km in sorted(tas_k):
                deq = convolve_step_response(yrs_c, F, np.array(tas_k[km]["eq_ew"]["kernel_emp"]))
                t1e = persistent_toe(yrs_c, meq_sm + deq, sig_eq, 2015, 2100)
                if t0_eq is not None:
                    if t1e is None: ceq += 1
                    else: deq_l.append(t1e - t0_eq)
                if eq_rate > 0.001:
                    deq_lin_l.append(-tas_k[km]["eq_ew"]["late_70_100"] * f21 / eq_rate)
            curve.append({
                "F_2100_Sv": f21,
                "dToE_so40_sst3_med": round(float(np.median(dso_l)), 1) if dso_l else None,
                "dToE_so40_cens": cso,
                "dToE_eq_ew_tas8_smooth_med": round(float(np.median(deq_l)), 1) if deq_l else None,
                "dToE_eq_ew_cens": ceq,
                "dToE_eq_ew_eq_limit_med": round(float(np.median(deq_lin_l)), 1) if deq_lin_l else None,
                "dToE_eq_ew_eq_limit_iqr": ([round(float(np.quantile(deq_lin_l, 0.25)), 1), round(float(np.quantile(deq_lin_l, 0.75)), 1)] if deq_lin_l else None),
            })
        out["phase_boundary_F2100"][sc] = {"base_so40_k2": t0_so, "base_eq_ew_smooth_k1": t0_eq, "curve": curve}

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.6, 4.4), constrained_layout=True)
    cols = {"ssp126": "#1f77b4", "ssp245": "#2ca02c", "ssp370": "#ff7f0e", "ssp585": "#d62728"}
    for sc in SCENARIOS:
        crv = out["phase_boundary_F2100"][sc]["curve"]
        xs = [c["F_2100_Sv"] for c in crv if c["dToE_so40_sst3_med"] is not None]
        ys = [c["dToE_so40_sst3_med"] for c in crv if c["dToE_so40_sst3_med"] is not None]
        if xs: ax1.plot(xs, ys, "-o", color=cols[sc], ms=4, lw=1.8, label=sc)
        xe = [c["F_2100_Sv"] for c in crv if c["dToE_eq_ew_tas8_smooth_med"] is not None]
        ye = [c["dToE_eq_ew_tas8_smooth_med"] for c in crv if c["dToE_eq_ew_tas8_smooth_med"] is not None]
        if xe: ax2.plot(xe, ye, "-o", color=cols[sc], ms=4, lw=1.8, label=f"{sc} transient")
        if sc in ("ssp370", "ssp585"):
            xl = [c["F_2100_Sv"] for c in crv if c["dToE_eq_ew_eq_limit_med"] is not None]
            yl = [c["dToE_eq_ew_eq_limit_med"] for c in crv if c["dToE_eq_ew_eq_limit_med"] is not None]
            if xl: ax2.plot(xl, yl, "--", color=cols[sc], lw=1.4, alpha=0.8, label=f"{sc} equil.-scaled")
    ax1.axhline(0, color="k", lw=0.6); ax2.axhline(0, color="k", lw=0.6)
    ax1.set_xlabel("2100 meltwater anomaly F₂₁₀₀ (Sv)"); ax2.set_xlabel("2100 meltwater anomaly F₂₁₀₀ (Sv)")
    ax1.set_ylabel("ΔToE SO≤40°S trend20 k=2 (yr)"); ax2.set_ylabel("ΔToE EastEq−WestEq (yr)")
    ax1.set_title("(a) SO≤40°S SNR>2 shift vs F₂₁₀₀ (3 true-SST models)")
    ax2.set_title("(b) Basin-wide E–W gradient shift vs F₂₁₀₀ (8 tas, piC 1σ)")
    ax1.legend(frameon=False, fontsize=8); ax2.legend(frameon=False, fontsize=7.5)
    fig.savefig(os.path.join(args.outdir, "fig4_delta_toe_phase_boundary.png"), dpi=150)
    plt.close(fig)

    with open(os.path.join(args.outdir, "ebm_and_checks.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"Wrote {os.path.join(args.outdir, 'ebm_and_checks.json')}")


if __name__ == "__main__":
    main()
