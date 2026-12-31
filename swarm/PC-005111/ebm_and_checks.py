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
    persistent_toe_direct_catchup, detrend_linear, fit_step_kernel,
    censored_stats, loess_1d,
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
    ap.add_argument("--cmip6-dir", default="data/cmip6_series")
    ap.add_argument("--sofia-dir", default="data/sofia_series")
    ap.add_argument("--summary", default="results_summary.json")
    ap.add_argument("--outdir", default=".")
    args = ap.parse_args()

    summary = json.load(open(args.summary))
    sofia = load_all_sofia(args.sofia_dir)
    # Calibrate EBM direct SO meltwater term to 3-model true-SST SOFIA mean (K per 1 Sv)
    dT_so_cal = summary["sofia"]["sst_3"]["late_70_100_K_per_0p1Sv"]["so_40"]["mean"] * 10.0
    tau_cal = summary["sofia"]["sst_3"]["tau_exp_yr"]["so_40"]["median"]
    # Also calibrate so_coupling to match CMIP6 SSP5-8.5 MMM 2070-2100 SO40/Global ratio ~ 0.65 (no meltwater)
    out = {"calibration": {"dT_so_mw_per_Sv": round(dT_so_cal, 3), "tau_mw_yr": round(tau_cal, 1)},
           "ebm_crosscheck": {}, "ebm_param_sweep": {}, "ebm_dt_convergence": {},
           "leave_one_family_out": {}, "so40_k0_sensitivity": {}, "so40_k0_deep_checks": {},
           "eq_ew_threshold_baseline_sensitivity": {},
           "phase_boundary_F2100": {}}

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
        ey20, ss20_0 = rolling_ols_trend(yrs, r0["T_so_proxy"], 20)
        _, ss20_1 = rolling_ols_trend(yrs, r1["T_so_proxy"], 20)
        out["ebm_crosscheck"][sc] = {
            "dT_glob_2100_nomw_K": round(float(r0["T_glob"][yrs == 2100][0]), 3),
            "dT_glob_2100_mw_diff_K": round(float(r1["T_glob"][yrs == 2100][0] - r0["T_glob"][yrs == 2100][0]), 3),
            "dT_so_2100_mw_diff_K": round(float(r1["T_so_proxy"][yrs == 2100][0] - r0["T_so_proxy"][yrs == 2100][0]), 3),
            "so_trend20_k0_nomw_2100_yr": persistent_toe(ey20, ss20_0, 0.0, 2015, 2100),
            "so_trend20_k0_mw_2100_yr": persistent_toe(ey20, ss20_1, 0.0, 2015, 2100),
            "so_trend20_k0_mw_2300_yr": persistent_toe(ey20, ss20_1, 0.0, 2015, 2300),
            "so_glob_ratio_2100_nomw": (round(float(ss0[ey30 == 2100][0] / sg0[ey30 == 2100][0]), 3) if sg0[ey30 == 2100][0] > 0.002 else None),
            "so_glob_ratio_2150_nomw": (round(float(ss0[ey30 == 2150][0] / sg0[ey30 == 2150][0]), 3) if sg0[ey30 == 2150][0] > 0.002 else None),
            "so_glob_ratio_2200_nomw": (round(float(ss0[ey30 == 2200][0] / sg0[ey30 == 2200][0]), 3) if sg0[ey30 == 2200][0] > 0.002 else None),
            "catchup_r1p0_direct_nomw_yr": persistent_toe_direct_catchup(ey30, ss0, sg0, False, 2015, 2300),
            "catchup_r1p0_direct_mw_yr": persistent_toe_direct_catchup(ey30, ss1, sg1, False, 2015, 2300),
            "catchup_r1p0_nomw_yr": persistent_toe_ratio(ey30, ss0, sg0, 1.0, 0.001, 2015, 2300),
            "catchup_r1p0_mw_yr": persistent_toe_ratio(ey30, ss1, sg1, 1.0, 0.001, 2015, 2300),
            "catchup_r0p8_nomw_yr": persistent_toe_ratio(ey30, ss0, sg0, 0.8, 0.001, 2015, 2300),
        }

    # EBM parameter-uncertainty sweep (27 ocean-heat-uptake configs x 3 true-SST SOFIA dT_SO/dF = 81 MW configs)
    dT_sst_list = [sofia["sst_3"][k]["so_40"]["late_70_100"] for k in sorted(sofia["sst_3"])]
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
        t0_sw, dt_sw = [], []
        for C_d in (80.0, 110.0, 150.0):
            for gam in (0.55, 0.70, 0.90):
                for scoup in (0.45, 0.55, 0.65):
                    r0 = integrate_twobox_ebm(yrs, erf, None, C_d=C_d, gamma=gam, so_coupling=scoup,
                                              dT_so_mw_per_Sv=dT_so_cal, tau_mw_yr=tau_cal, substeps=4)
                    ey30, sg0 = rolling_ols_trend(yrs, r0["T_glob"], 30)
                    _, ss0 = rolling_ols_trend(yrs, r0["T_so_proxy"], 30)
                    t0 = persistent_toe_direct_catchup(ey30, ss0, sg0, False, 2015, 2300)
                    if t0 is not None:
                        t0_sw.append(t0)
                        for dTs in dT_sst_list:
                            r1 = integrate_twobox_ebm(yrs, erf, mw, C_d=C_d, gamma=gam, so_coupling=scoup,
                                                      dT_so_mw_per_Sv=dTs, tau_mw_yr=tau_cal, substeps=4)
                            _, sg1 = rolling_ols_trend(yrs, r1["T_glob"], 30)
                            _, ss1 = rolling_ols_trend(yrs, r1["T_so_proxy"], 30)
                            t1 = persistent_toe_direct_catchup(ey30, ss1, sg1, False, 2015, 2300)
                            if t1 is not None:
                                dt_sw.append(t1 - t0)
        out["ebm_param_sweep"][sc] = {
            "n_base_configs": len(t0_sw),
            "no_mw_direct_median_yr": round(float(np.median(t0_sw)), 1) if t0_sw else None,
            "no_mw_direct_range_yr": [round(float(min(t0_sw)), 1), round(float(max(t0_sw)), 1)] if t0_sw else None,
            "n_mw_configs": len(dt_sw),
            "mw_shift_median_yr": round(float(np.median(dt_sw)), 1) if dt_sw else None,
            "mw_shift_range_yr": [round(float(min(dt_sw)), 1), round(float(max(dt_sw)), 1)] if dt_sw else None,
        }

    # RK4 dt convergence (substeps 1, 2, 4, 8 vs 16)
    erf85 = approx_erf(yrs, "ssp585")
    mw85 = np.where(yrs > 2100, 0.166, swart_ssp585_flux_sv(yrs, subtract_baseline=True))
    ref = integrate_twobox_ebm(yrs, erf85, mw85, dT_so_mw_per_Sv=dT_so_cal, tau_mw_yr=tau_cal, substeps=16)["T_glob"]
    for sb in (1, 2, 4, 8):
        cur = integrate_twobox_ebm(yrs, erf85, mw85, dT_so_mw_per_Sv=dT_so_cal, tau_mw_yr=tau_cal, substeps=sb)["T_glob"]
        out["ebm_dt_convergence"][f"substeps_{sb}"] = round(float(np.max(np.abs(cur - ref))), 10)

    # Leave-one-family-out stability (SSP5-8.5)
    runs, pic = load_cmip6_single(args.cmip6_dir)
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

    # Additional LOFO checks: SSP1-2.6 direct MMM catch-up (L=30) & SSP3-7.0 eq_ew F3a across raw/W31/W41/HS_quad
    from scipy.signal import savgol_filter
    so126, gl126 = {}, {}
    for m, ch in sorted(summary["meta"]["cmip6_model_members"].items()):
        if "ssp126" not in ch:
            continue
        ys, vs = stitch(runs[m]["historical"][ch["historical"]], runs[m]["ssp126"][ch["ssp126"]], "so_40")
        yg, vg = stitch(runs[m]["historical"][ch["historical"]], runs[m]["ssp126"][ch["ssp126"]], "glob")
        a_s = np.full(len(yrs_c), np.nan); a_g = np.full(len(yrs_c), np.nan)
        ok = (ys >= 1850) & (ys <= 2100)
        a_s[ys[ok] - 1850] = vs[ok]; a_g[yg[ok] - 1850] = vg[ok]
        if np.isfinite(a_s[-1]) and np.isfinite(a_g[-1]):
            so126[m] = a_s - np.nanmean(a_s[bm]); gl126[m] = a_g - np.nanmean(a_g[bm])
    fams126 = sorted({model_family(m) for m in so126})
    lofo126 = []
    for dfam in fams126:
        kept = [m for m in so126 if model_family(m) != dfam]
        ey30, ss30 = rolling_ols_trend(yrs_c, np.mean([so126[m] for m in kept], axis=0), 30)
        _, sg30 = rolling_ols_trend(yrs_c, np.mean([gl126[m] for m in kept], axis=0), 30)
        lofo126.append(persistent_toe_direct_catchup(ey30, ss30, sg30, False, 2015, 2100))

    eq370, gl370 = {}, {}
    for m, ch in sorted(summary["meta"]["cmip6_model_members"].items()):
        if "ssp370" not in ch:
            continue
        ys, vs = stitch(runs[m]["historical"][ch["historical"]], runs[m]["ssp370"][ch["ssp370"]], "so_40")
        ye, ve = stitch(runs[m]["historical"][ch["historical"]], runs[m]["ssp370"][ch["ssp370"]], "eq_ew")
        yg, vg = stitch(runs[m]["historical"][ch["historical"]], runs[m]["ssp370"][ch["ssp370"]], "glob")
        a_s = np.full(len(yrs_c), np.nan); a_e = np.full(len(yrs_c), np.nan); a_g = np.full(len(yrs_c), np.nan)
        ok = (ys >= 1850) & (ys <= 2100)
        a_s[ys[ok] - 1850] = vs[ok]; a_e[ye[ok] - 1850] = ve[ok]; a_g[yg[ok] - 1850] = vg[ok]
        if np.isfinite(a_s[-1]) and np.isfinite(a_e[-1]):
            eq370[m] = a_e - np.nanmean(a_e[bm]); gl370[m] = a_g - np.nanmean(a_g[bm])
    fams370 = sorted({model_family(m) for m in eq370})
    F3a_c = swart_ssp585_flux_sv(yrs_c, subtract_baseline=True)
    dvs370 = [convolve_step_response(yrs_c, F3a_c, np.array(sofia["tas_8"][km]["eq_ew"]["kernel_emp"]))
              for km in sorted(sofia["tas_8"])]
    lofo370_ew = {w: [] for w in ("raw", "W31", "W41", "HS_quad")}
    for dfam in fams370:
        kept = [m for m in eq370 if model_family(m) != dfam]
        meq = np.mean([eq370[m] for m in kept], axis=0)
        mgl = np.mean([gl370[m] for m in kept], axis=0)
        gl_sm = savgol_filter(mgl, 31, 3)
        hs_q = np.polyval(np.polyfit(gl_sm, meq, 2), gl_sm)
        for w, b in [("raw", meq), ("W31", savgol_filter(meq, 31, 3)), ("W41", savgol_filter(meq, 41, 3)), ("HS_quad", hs_q)]:
            t0 = persistent_toe(yrs_c, b, sig_eq, 2015, 2100)
            if t0 is None:
                continue
            uu = [persistent_toe(yrs_c, b + dv, sig_eq, 2015, 2100) - t0 for dv in dvs370
                  if persistent_toe(yrs_c, b + dv, sig_eq, 2015, 2100) is not None]
            if uu:
                lofo370_ew[w].append(float(np.median(uu)))
    out["leave_one_family_out"]["ssp126_mmm_direct_catchup_L30"] = {
        "n_models": len(so126), "n_families": len(fams126),
        "range": _rng(lofo126), "median": round(float(np.median([x for x in lofo126 if x is not None])), 1),
    }
    out["leave_one_family_out"]["ssp370_eq_ew_F3a_dToE"] = {
        "n_models": len(eq370), "n_families": len(fams370),
        "ranges": {w: [round(min(v), 1), round(max(v), 1)] for w, v in lofo370_ew.items()},
        "medians": {w: round(float(np.median(v)), 1) for w, v in lofo370_ew.items()},
    }

    # LOFO stability of forced SO40 20-yr trend sign (k=0, no-MW and with 3 true-SST kernels)
    from analyze_all import build_meltwater_trajectories
    trajs_c = build_meltwater_trajectories(yrs_c)
    lofo_so_k0 = {}
    for sc, fnames_k0 in [
        ("ssp126", ["F0_zero", "F1_sofia_ssp126_0p015", "F1b_ramp_0p015"]),
        ("ssp245", ["F0_zero", "F2b_mod_ramp_0p05"]),
        ("ssp370", ["F0_zero", "F3a_sofia_ssp585_anom"]),
        ("ssp585", ["F0_zero", "F3a_sofia_ssp585_anom"]),
    ]:
        so_sc = {}
        for m, ch in sorted(summary["meta"]["cmip6_model_members"].items()):
            if sc not in ch:
                continue
            ys, vs = stitch(runs[m]["historical"][ch["historical"]], runs[m][sc][ch[sc]], "so_40")
            ye, ve = stitch(runs[m]["historical"][ch["historical"]], runs[m][sc][ch[sc]], "eq_ew")
            a_s = np.full(len(yrs_c), np.nan); a_e = np.full(len(yrs_c), np.nan)
            ok = (ys >= 1850) & (ys <= 2100)
            a_s[ys[ok] - 1850] = vs[ok]; a_e[ye[ok] - 1850] = ve[ok]
            if np.isfinite(a_s[-1]) and np.isfinite(a_e[-1]):
                so_sc[m] = a_s - np.nanmean(a_s[bm])
        fams_sc = sorted({model_family(m) for m in so_sc})
        sc_k0_out = {"n_models": len(so_sc), "n_families": len(fams_sc)}
        for fn in fnames_k0:
            F_loc = trajs_c[fn]
            if fn == "F0_zero":
                vals = []
                for dfam in fams_sc:
                    kept = [m for m in so_sc if model_family(m) != dfam]
                    ey, sl = rolling_ols_trend(yrs_c, np.mean([so_sc[m] for m in kept], axis=0), 20)
                    vals.append(persistent_toe(ey, sl, 0.0, 2015, 2100))
                sc_k0_out[fn] = {"n_emerged": sum(x is not None for x in vals), "n_cens": sum(x is None for x in vals), "range": _rng(vals)}
            else:
                pk_out = {}
                for km in sorted(sofia["sst_3"]):
                    dso = convolve_step_response(yrs_c, F_loc, np.array(sofia["sst_3"][km]["so_40"]["kernel_emp"]))
                    vals = []
                    for dfam in fams_sc:
                        kept = [m for m in so_sc if model_family(m) != dfam]
                        ey, sl = rolling_ols_trend(yrs_c, np.mean([so_sc[m] for m in kept], axis=0) + dso, 20)
                        vals.append(persistent_toe(ey, sl, 0.0, 2015, 2100))
                    pk_out[km] = {"n_emerged": sum(x is not None for x in vals), "n_cens": sum(x is None for x in vals), "range": _rng(vals)}
                sc_k0_out[fn] = pk_out
        lofo_so_k0[sc] = sc_k0_out
    out["leave_one_family_out"]["so40_trend20_k0_lofo"] = lofo_so_k0

    # Window-length (L=30 vs L=20), family-weighted MMM, and 3-kernel-mean (S_sst3_mean) sensitivity for SO40 k=0
    S_sst3_mean = np.mean([np.array(sofia["sst_3"][km]["so_40"]["kernel_emp"]) for km in sorted(sofia["sst_3"])], axis=0)
    so40_k0_sens = {}
    for sc, fnames_s in [
        ("ssp126", ["F0_zero", "F1_sofia_ssp126_0p015", "F1b_ramp_0p015"]),
        ("ssp245", ["F0_zero", "F2b_mod_ramp_0p05"]),
        ("ssp370", ["F0_zero", "F3a_sofia_ssp585_anom"]),
        ("ssp585", ["F0_zero", "F3a_sofia_ssp585_anom"]),
    ]:
        so_sc, fam_sc = {}, {}
        for m, ch in sorted(summary["meta"]["cmip6_model_members"].items()):
            if sc not in ch:
                continue
            ys, vs = stitch(runs[m]["historical"][ch["historical"]], runs[m][sc][ch[sc]], "so_40")
            ye, ve = stitch(runs[m]["historical"][ch["historical"]], runs[m][sc][ch[sc]], "eq_ew")
            a_s = np.full(len(yrs_c), np.nan); a_e = np.full(len(yrs_c), np.nan)
            ok = (ys >= 1850) & (ys <= 2100)
            a_s[ys[ok] - 1850] = vs[ok]; a_e[ye[ok] - 1850] = ve[ok]
            if np.isfinite(a_s[-1]) and np.isfinite(a_e[-1]):
                an = a_s - np.nanmean(a_s[bm])
                so_sc[m] = an
                fam_sc.setdefault(model_family(m), []).append(an)
        mmm_eq = np.mean(list(so_sc.values()), axis=0)
        mmm_fam = np.mean([np.mean(v, axis=0) for v in fam_sc.values()], axis=0)
        ey20, _ = rolling_ols_trend(yrs_c, mmm_eq, 20)
        ey30, _ = rolling_ols_trend(yrs_c, mmm_eq, 30)
        sc_rec = {}
        for fn in fnames_s:
            F_loc = trajs_c[fn]
            l30_pk, fam_pk = {}, {}
            for km in sorted(sofia["sst_3"]):
                dso = convolve_step_response(yrs_c, F_loc, np.array(sofia["sst_3"][km]["so_40"]["kernel_emp"]))
                _, sl30 = rolling_ols_trend(yrs_c, mmm_eq + dso, 30)
                _, sl20f = rolling_ols_trend(yrs_c, mmm_fam + dso, 20)
                l30_pk[km] = persistent_toe(ey30, sl30, 0.0, 2015, 2100)
                fam_pk[km] = persistent_toe(ey20, sl20f, 0.0, 2015, 2100)
            dso_m = convolve_step_response(yrs_c, F_loc, S_sst3_mean)
            _, sl20m = rolling_ols_trend(yrs_c, mmm_eq + dso_m, 20)
            sc_rec[fn] = {
                "L30_per_kernel": l30_pk,
                "L30_n_cens": sum(v is None for v in l30_pk.values()),
                "L20_fam_mmm_per_kernel": fam_pk,
                "L20_fam_mmm_n_cens": sum(v is None for v in fam_pk.values()),
                "L20_S_sst3_mean": persistent_toe(ey20, sl20m, 0.0, 2015, 2100),
            }
        so40_k0_sens[sc] = sc_rec
    out["so40_k0_sensitivity"] = so40_k0_sens

    # Deep Target (a) checks: (1) MMM residual internal noise & empirical piControl noise injection,
    # (2) 500-draw family-clustered bootstrap of SO40 k=0, (3) 7 individual SOFIA true-SST members,
    # (4) exact critical warm-background damping eta_bg*, (5) poleward SO<=45S/<=50S k=0,
    # (6) coupled CanESM5-1 20-yr trend-difference validation.
    x20 = np.arange(20, dtype=np.float64)
    w20 = (x20 - x20.mean()) / float(np.sum((x20 - x20.mean()) ** 2))
    ey20_c = yrs_c[19:]
    def _fast_slope20(arr_1d):
        return np.convolve(arr_1d, w20[::-1], mode="valid")

    pic_sb20, pic_chunks = {}, []
    for pm, pd in sorted(pic.items()):
        pyrs = np.array(pd["years"], dtype=int)
        pdet = detrend_linear(extract_var_from_dict(pd, "so_40"))
        _, psl = rolling_ols_trend(pyrs, pdet, 20)
        pok = psl[np.isfinite(psl)]
        if len(pok) >= 30:
            pic_sb20[pm] = float(np.std(pok, ddof=1))
        if len(pdet) >= 251 and np.all(np.isfinite(pdet[:251])):
            pic_chunks.append(pdet[:251])
            if len(pdet) >= 400 and np.all(np.isfinite(pdet[-251:])):
                pic_chunks.append(pdet[-251:])
    pic_sb20_med = float(np.median(list(pic_sb20.values())))

    # Collect complete-2100 so_40, so_45, so_50, so_40_70, so_45_65 matrices per scenario
    comp_so = {}
    for sc in SCENARIOS:
        comp_so[sc] = {b: {} for b in ("so_40", "so_45", "so_50", "so_40_70", "so_45_65")}
        for m, ch in sorted(summary["meta"]["cmip6_model_members"].items()):
            if sc not in ch:
                continue
            ys, vs40 = stitch(runs[m]["historical"][ch["historical"]], runs[m][sc][ch[sc]], "so_40")
            ye, ve = stitch(runs[m]["historical"][ch["historical"]], runs[m][sc][ch[sc]], "eq_ew")
            ok = (ys >= 1850) & (ys <= 2100)
            a40 = np.full(len(yrs_c), np.nan); ae = np.full(len(yrs_c), np.nan)
            a40[ys[ok] - 1850] = vs40[ok]; ae[ye[ok] - 1850] = ve[ok]
            if np.isfinite(a40[-1]) and np.isfinite(ae[-1]):
                comp_so[sc]["so_40"][m] = a40 - np.nanmean(a40[bm])
                for b in ("so_45", "so_50", "so_40_70", "so_45_65"):
                    yb, vb = stitch(runs[m]["historical"][ch["historical"]], runs[m][sc][ch[sc]], b)
                    ab = np.full(len(yrs_c), np.nan)
                    okb = (yb >= 1850) & (yb <= 2100)
                    ab[yb[okb] - 1850] = vb[okb]
                    comp_so[sc][b][m] = ab - np.nanmean(ab[bm])

    noise_inj = {"n_pic_chunks": len(pic_chunks), "n_pic_models": len(pic)}
    for sc in SCENARIOS:
        ms_s = sorted(comp_so[sc]["so_40"])
        sig_mmm = float(np.sqrt(sum(pic_sb20.get(m, pic_sb20_med) ** 2 for m in ms_s)) / len(ms_s))
        mmm_s = np.mean([comp_so[sc]["so_40"][m] for m in ms_s], axis=0)
        sl0 = _fast_slope20(mmm_s)
        min_sl = float(np.min(sl0[ey20_c >= 2015]))
        inj_t = [persistent_toe(ey20_c, _fast_slope20(mmm_s + ch_p), 0.0, 2015, 2100) for ch_p in pic_chunks]
        noise_inj[sc] = {
            "n_mmm": len(ms_s),
            "sig_b20_MMM_K_per_dec": round(sig_mmm * 10.0, 4),
            "min_sl_2015_2100_K_per_dec": round(min_sl * 10.0, 4),
            "min_sl_over_sig_MMM": round(min_sl / sig_mmm, 2),
            "pure_pic_noise_on_mmm_k0": censored_stats(inj_t, 2100),
        }

    # Vectorized 500-draw family-clustered bootstrap of SO40 k=0 (no-MW and with MW)
    rng_k0 = np.random.default_rng(2026)
    boot_k0 = {}
    for sc, fnames_b in [
        ("ssp126", ["F0_zero", "F1_sofia_ssp126_0p015", "F1b_ramp_0p015"]),
        ("ssp245", ["F0_zero", "F2b_mod_ramp_0p05"]),
        ("ssp370", ["F0_zero", "F3a_sofia_ssp585_anom"]),
        ("ssp585", ["F0_zero", "F3a_sofia_ssp585_anom"]),
    ]:
        ms_s = sorted(comp_so[sc]["so_40"])
        sl_mat = np.vstack([_fast_slope20(comp_so[sc]["so_40"][m]) for m in ms_s])
        fidx = {}
        for i, m in enumerate(ms_s):
            fidx.setdefault(model_family(m), []).append(i)
        fams_b = sorted(fidx)
        draws = [ [i for f in rng_k0.choice(fams_b, size=len(fams_b), replace=True) for i in fidx[f]] for _ in range(500) ]
        sl_draws = np.vstack([sl_mat[idxs].mean(axis=0) for idxs in draws])
        sc_b = {}
        for fn in fnames_b:
            if fn == "F0_zero":
                ts = [persistent_toe(ey20_c, sl_draws[j], 0.0, 2015, 2100) for j in range(500)]
                cs = censored_stats(ts, 2100)
                sc_b[fn] = {"frac_le_2015": round(float(np.mean([x == 2015.0 for x in ts])), 4),
                            "frac_emerged": cs["frac_emerged"], "median": cs["median"], "iqr": [cs["q25"], cs["q75"]]}
            else:
                F_loc = trajs_c[fn]
                pk_b = {}
                for km in sorted(sofia["sst_3"]):
                    dso = convolve_step_response(yrs_c, F_loc, np.array(sofia["sst_3"][km]["so_40"]["kernel_emp"]))
                    sl_d = _fast_slope20(dso)
                    ts = [persistent_toe(ey20_c, sl_draws[j] + sl_d, 0.0, 2015, 2100) for j in range(500)]
                    cs = censored_stats(ts, 2100)
                    pk_b[km] = {"frac_le_2015": round(float(np.mean([x == 2015.0 for x in ts])), 4),
                                "frac_cens_gt2100": round(1.0 - cs["frac_emerged"], 4),
                                "median": cs["median"], "iqr": [cs["q25"], cs["q75"]]}
                sc_b[fn] = pk_b
        boot_k0[sc] = sc_b

    # All 7 individual SOFIA true-SST members
    indiv_7 = {}
    for ei in (1, 2, 3):
        dp = json.load(open(os.path.join(args.sofia_dir, f"access_cm2_sst__piControl__e{ei}.json")))
        da = json.load(open(os.path.join(args.sofia_dir, f"access_cm2_sst__antwater__e{ei}.json")))
        indiv_7[f"ACCESS-CM2_e{ei}"] = fit_step_kernel((extract_var_from_dict(da, "so_40")[:100] - float(np.nanmean(extract_var_from_dict(dp, "so_40")[:100]))) / 0.1)
    c5_pic = json.load(open(os.path.join(args.sofia_dir, "canesm5_tos__piControl__r1i1p2f1.json")))
    c5_pmean = float(np.nanmean(extract_var_from_dict(c5_pic, "so_40")[:150]))
    for ri in (1, 2, 3):
        da = json.load(open(os.path.join(args.sofia_dir, f"canesm5_tos__antwater__r{ri}i1p2f1.json")))
        indiv_7[f"CanESM5_r{ri}"] = fit_step_kernel((extract_var_from_dict(da, "so_40")[:100] - c5_pmean) / 0.1)
    indiv_7["CanESM5-1_r1"] = sofia["sst_3"]["CanESM5-1_1m"]["so_40"]

    indiv_k0 = {}
    for sc, fn in [("ssp126", "F1_sofia_ssp126_0p015"), ("ssp126", "F1b_ramp_0p015"),
                   ("ssp245", "F2b_mod_ramp_0p05"), ("ssp370", "F3a_sofia_ssp585_anom"), ("ssp585", "F3a_sofia_ssp585_anom")]:
        mmm_s = np.mean(list(comp_so[sc]["so_40"].values()), axis=0)
        F_loc = trajs_c[fn]
        per_m = {}
        for mn, mkd in indiv_7.items():
            dso = convolve_step_response(yrs_c, F_loc, np.array(mkd["kernel_emp"]))
            per_m[mn] = persistent_toe(ey20_c, _fast_slope20(mmm_s + dso), 0.0, 2015, 2100)
        indiv_k0[f"{sc}__{fn}"] = {
            "per_member": per_m,
            "n_le_2015": sum(v == 2015.0 for v in per_m.values()),
            "n_cens_gt2100": sum(v is None for v in per_m.values()),
        }

    # Exact critical warm-background damping eta_bg* where k=0 reversal vanishes
    eta_star_out = {}
    m15_c = ey20_c >= 2015
    for sc, fn in [("ssp126", "F1b_ramp_0p015"), ("ssp126", "F1_sofia_ssp126_0p015"),
                   ("ssp370", "F3a_sofia_ssp585_anom"), ("ssp585", "F3a_sofia_ssp585_anom")]:
        mmm_s = np.mean(list(comp_so[sc]["so_40"].values()), axis=0)
        sl0 = _fast_slope20(mmm_s)
        F_loc = trajs_c[fn]
        per_k = {}
        for km in sorted(sofia["sst_3"]):
            dso = convolve_step_response(yrs_c, F_loc, np.array(sofia["sst_3"][km]["so_40"]["kernel_emp"]))
            sl_d = _fast_slope20(dso)
            neg_m = m15_c & (sl_d < 0.0)
            if np.any(neg_m):
                ratios = sl0[neg_m] / (-sl_d[neg_m])
                idx_min = int(np.argmin(ratios))
                es, cy = round(float(ratios[idx_min]), 3), int(ey20_c[neg_m][idx_min])
            else:
                es, cy = None, None
            per_k[km] = {
                "eta_bg_star": es,
                "binding_yr": cy,
                "k0_at_eta_0p64": persistent_toe(ey20_c, sl0 + 0.64 * sl_d, 0.0, 2015, 2100),
            }
        eta_star_out[f"{sc}__{fn}"] = per_k

    # Poleward & open-ocean ACC band sensitivity (so_45, so_50, so_40_70, so_45_65) for with-MW k=0
    pole_k0 = {}
    for box in ("so_45", "so_50", "so_40_70", "so_45_65"):
        b_out = {}
        for sc, fn in [("ssp126", "F0_zero"), ("ssp126", "F1_sofia_ssp126_0p015"), ("ssp126", "F1b_ramp_0p015"),
                       ("ssp245", "F2b_mod_ramp_0p05"), ("ssp370", "F3a_sofia_ssp585_anom"), ("ssp585", "F3a_sofia_ssp585_anom")]:
            mmm_b = np.mean(list(comp_so[sc][box].values()), axis=0)
            F_loc = trajs_c[fn]
            pk = {}
            for km in sorted(sofia["sst_3"]):
                dso = convolve_step_response(yrs_c, F_loc, np.array(sofia["sst_3"][km][box]["kernel_emp"]))
                pk[km] = persistent_toe(ey20_c, _fast_slope20(mmm_b + dso), 0.0, 2015, 2100)
            b_out[f"{sc}__{fn}"] = {"per_kernel": pk, "n_cens_gt2100": sum(v is None for v in pk.values())}
        pole_k0[box] = b_out

    # Sublinear flux-amplitude scaling sensitivity F_eff = 0.1 * (F/0.1)^p (p in 0.75..1.00) on SO40 k=0
    sublin_k0 = {}
    for sc, fn in [("ssp126", "F1b_ramp_0p015"), ("ssp245", "F2b_mod_ramp_0p05"),
                   ("ssp370", "F3a_sofia_ssp585_anom"), ("ssp585", "F3a_sofia_ssp585_anom")]:
        mmm_sc = np.mean(list(comp_so[sc]["so_40"].values()), axis=0)
        F_loc = trajs_c[fn]
        p_out = {}
        for p_exp in (0.75, 0.80, 0.85, 1.00):
            F_eff = np.where(F_loc > 0.0, 0.1 * ((F_loc / 0.1) ** p_exp), 0.0)
            pk_p = {km: persistent_toe(ey20_c, _fast_slope20(mmm_sc + convolve_step_response(yrs_c, F_eff, np.array(sofia["sst_3"][km]["so_40"]["kernel_emp"]))), 0.0, 2015, 2100) for km in sorted(sofia["sst_3"])}
            p_out[f"p_{p_exp:.2f}"] = {"per_kernel": pk_p, "n_cens": sum(v is None for v in pk_p.values())}
        sublin_k0[f"{sc}__{fn}"] = p_out

    # Direct coupled CanESM5-1 SSP5-8.5 20-yr trend-difference validation (2080-2100 surge)
    dmw_c = json.load(open(os.path.join(args.sofia_dir, "canesm51__sofia-ssp585-ismip6-water_areacello.json")))
    dct_c = json.load(open(os.path.join(args.sofia_dir, "canesm51__cmip6-ssp585_areacello.json")))
    y_c = np.array(dmw_c["years"], dtype=int)
    obs_diff_c = extract_var_from_dict(dmw_c, "so_40") - extract_var_from_dict(dct_c, "so_40")
    pred_raw_c = convolve_step_response(y_c, swart_ssp585_flux_sv(y_c, subtract_baseline=False),
                                        np.array(sofia["sst_3"]["CanESM5-1_1m"]["so_40"]["kernel_emp"]))
    ey_cc, sl_obs_c = rolling_ols_trend(y_c, obs_diff_c, 20)
    _, sl_pred_c = rolling_ols_trend(y_c, pred_raw_c, 20)
    msurg = (ey_cc >= 2080) & (ey_cc <= 2100)
    c51_pi = json.load(open(os.path.join(args.sofia_dir, "canesm51__piControl_areacello.json")))
    v51_pi = extract_var_from_dict(c51_pi, "so_40")
    _, sl51_pi = rolling_ols_trend(np.arange(len(v51_pi)), detrend_linear(v51_pi), 20)
    sl51_dec = sl51_pi * 10.0
    r21_51 = np.array([np.mean(sl51_dec[i:i + 21]) for i in range(len(sl51_dec) - 20)])
    sig_r21_diff = float(np.sqrt(2.0) * np.std(r21_51, ddof=1))
    obs_m_c51 = float(np.mean(sl_obs_c[msurg])) * 10.0
    pred_m_c51 = float(np.mean(sl_pred_c[msurg])) * 10.0
    c51_trend_val = {
        "surge_2080_2100_mean_trend20_obs_K_per_dec": round(obs_m_c51, 4),
        "surge_2080_2100_mean_trend20_pred_raw_K_per_dec": round(pred_m_c51, 4),
        "surge_2080_2100_ratio_obs_over_pred": round(obs_m_c51 / pred_m_c51, 3),
        "surge_2080_2100_diff_21yr_avg_sigma_K_per_dec": round(sig_r21_diff, 4),
        "surge_2080_2100_zscore_obs_minus_pred": round((obs_m_c51 - pred_m_c51) / sig_r21_diff, 2),
        "surge_min_trend20_obs_K_per_dec": round(float(np.min(sl_obs_c[msurg])) * 10.0, 4),
        "surge_min_trend20_pred_raw_K_per_dec": round(float(np.min(sl_pred_c[msurg])) * 10.0, 4),
    }

    # Paired 3-member ACCESS-CM2 antwater-lh vs antwater significance check
    from scipy import stats as _stats
    lh_mem_test = {}
    for reg in ("so_40", "so_60", "glob", "sepac_kang", "epac_eq", "wpac_eq", "eq_ew", "e150_w120"):
        fw_l, lh_l = [], []
        for ei in (1, 2, 3):
            dp = json.load(open(os.path.join(args.sofia_dir, f"access_cm2_sst__piControl__e{ei}.json")))
            da = json.load(open(os.path.join(args.sofia_dir, f"access_cm2_sst__antwater__e{ei}.json")))
            dl = json.load(open(os.path.join(args.sofia_dir, f"access_cm2_sst__antwater-lh__e{ei}.json")))
            pm = float(np.nanmean(extract_var_from_dict(dp, reg)[:100]))
            fw_l.append(float(np.nanmean(extract_var_from_dict(da, reg)[70:100])) - pm)
            lh_l.append(float(np.nanmean(extract_var_from_dict(dl, reg)[70:100])) - pm)
        fw_a, lh_a = np.array(fw_l), np.array(lh_l)
        _, pval = _stats.ttest_rel(lh_a, fw_a)
        lh_mem_test[reg] = {
            "ens_ratio": round(float(lh_a.mean() / fw_a.mean()), 3),
            "per_member_ratios": [round(float(l / f), 3) for l, f in zip(lh_a, fw_a)],
            "paired_t_pval": round(float(pval), 4),
        }

    # Smooth forced-signal estimators for SSP1-2.6 CMIP6 MMM SO40 (no-MW and F1b)
    mmm126_so = np.mean(list(comp_so["ssp126"]["so_40"].values()), axis=0)
    F1b_c = trajs_c["F1b_ramp_0p015"]
    dso_f1b = {km: convolve_step_response(yrs_c, F1b_c, np.array(sofia["sst_3"][km]["so_40"]["kernel_emp"])) for km in sorted(sofia["sst_3"])}
    ssp126_sm_k0 = {}
    for ename, eseries in [
        ("raw_MMM", mmm126_so),
        ("SavGol_31", savgol_filter(mmm126_so, 31, 3)),
        ("SavGol_41", savgol_filter(mmm126_so, 41, 3)),
        ("LOESS_31", loess_1d(yrs_c.astype(float), mmm126_so, 31)),
        ("LOESS_41", loess_1d(yrs_c.astype(float), mmm126_so, 41)),
    ]:
        sl_e = _fast_slope20(eseries)
        f1b_pk = {km: persistent_toe(ey20_c, _fast_slope20(eseries + dso_f1b[km]), 0.0, 2015, 2100) for km in sorted(sofia["sst_3"])}
        ssp126_sm_k0[ename] = {
            "no_mw_k0": persistent_toe(ey20_c, sl_e, 0.0, 2015, 2100),
            "no_mw_min_K_per_dec": round(float(np.min(sl_e[m15_c])) * 10.0, 4),
            "F1b_per_kernel": f1b_pk,
            "F1b_n_cens": sum(v is None for v in f1b_pk.values()),
        }

    # Same-model matched CMIP6 x SOFIA pairing (SO40 for ACCESS-CM2/CanESM5; eq_ew for 6 overlapping tas models)
    same_model_so40 = {}
    for cm_m, sk_m in [("ACCESS-CM2", "ACCESS-CM2_3m"), ("CanESM5", "CanESM5_3m")]:
        ch_m = summary["meta"]["cmip6_model_members"][cm_m]
        hd_m = runs[cm_m]["historical"][ch_m["historical"]]
        S_m = np.array(sofia["sst_3"][sk_m]["so_40"]["kernel_emp"])
        rec_m = {}
        for sc, fnames_m in [("ssp126", ["F0_zero", "F1_sofia_ssp126_0p015", "F1b_ramp_0p015"]),
                             ("ssp245", ["F0_zero", "F2b_mod_ramp_0p05"]),
                             ("ssp370", ["F0_zero", "F3a_sofia_ssp585_anom"]),
                             ("ssp585", ["F0_zero", "F3a_sofia_ssp585_anom"])]:
            yy_m, vs_m = stitch(hd_m, runs[cm_m][sc][ch_m[sc]], "so_40")
            ok_m = (yy_m >= 1850) & (yy_m <= 2100)
            yy_m, vs_m = yy_m[ok_m], vs_m[ok_m]
            vs_sm = savgol_filter(vs_m, 31, 3)
            rec_m[sc] = {}
            for fn in fnames_m:
                dso_m = convolve_step_response(yy_m, trajs_c[fn], S_m)
                rec_m[sc][fn] = {
                    "raw_k0": persistent_toe(ey20_c, _fast_slope20(vs_m + dso_m), 0.0, 2015, 2100),
                    "smooth31_k0": persistent_toe(ey20_c, _fast_slope20(vs_sm + dso_m), 0.0, 2015, 2100),
                }
        same_model_so40[cm_m] = rec_m

    same_model_eq_ew = {}
    eq_pairs = [("ACCESS-ESM1-5", "access-esm1-5"), ("CanESM5", "canesm5"), ("CESM2", "cesm2"),
                ("GFDL-ESM4", "gfdl-esm4"), ("GISS-E2-1-G", "giss-e2-1-g"), ("HadGEM3-GC31-LL", "hadgem3-gc31-ll")]
    for sc in ("ssp370", "ssp585"):
        sc_eq = {}
        for cm_m, sk_m in eq_pairs:
            ch_m = summary["meta"]["cmip6_model_members"].get(cm_m, {})
            if sc not in ch_m:
                continue
            yy_m, ve_m = stitch(runs[cm_m]["historical"][ch_m["historical"]], runs[cm_m][sc][ch_m[sc]], "eq_ew")
            ok_m = (yy_m >= 1850) & (yy_m <= 2100)
            yy_m, ve_m = yy_m[ok_m], ve_m[ok_m]
            an_m = ve_m - float(np.mean(ve_m[(yy_m >= 1850) & (yy_m <= 1900)]))
            dv_m = convolve_step_response(yy_m, F3a_c, np.array(sofia["tas_8"][sk_m]["eq_ew"]["kernel_emp"]))
            rec_e = {}
            for W in (31, 41):
                sm_m = savgol_filter(an_m, W, 3)
                t0_m = persistent_toe(yy_m, sm_m, sig_eq, 2015, 2100)
                t1_m = persistent_toe(yy_m, sm_m + dv_m, sig_eq, 2015, 2100)
                rec_e[f"W{W}"] = {"base": t0_m, "mw": t1_m, "dToE": None if (t0_m is None or t1_m is None) else float(t1_m - t0_m)}
            sc_eq[cm_m] = rec_e
        same_model_eq_ew[sc] = sc_eq

    # Sadai et al. (2025) coupled CESM1.2-PSU3D cumulative GMSLR & GMST cross-check (1 m GMSLR = 361800 Gt)
    sadai_bench = {}
    for fn, ref_gmslr, ref_gmst in [("F2b_mod_ramp_0p05", 0.13, -0.29), ("F3a_sofia_ssp585_anom", 0.34, -0.33)]:
        F_loc = trajs_c[fn]
        cum_m = round(float(np.sum(F_loc[yrs_c >= 2015]) * 31536.0 / 361800.0), 3)
        dt_t8 = [float(convolve_step_response(yrs_c, F_loc, np.array(sofia["tas_8"][km]["glob"]["kernel_emp"]))[-1]) for km in sorted(sofia["tas_8"])]
        dt_s3 = [float(convolve_step_response(yrs_c, F_loc, np.array(sofia["sst_3"][km]["glob"]["kernel_emp"]))[-1]) for km in sorted(sofia["sst_3"])]
        dt_cesm = float(convolve_step_response(yrs_c, F_loc, np.array(sofia["tas_8"]["cesm2"]["glob"]["kernel_emp"]))[-1])
        sadai_bench[fn] = {
            "cum_GMSLR_m": cum_m, "sadai_ref_GMSLR_m": ref_gmslr, "sadai_ref_GMST_K": ref_gmst,
            "duhamel_dT_glob_tas8_med_K": round(float(np.median(dt_t8)), 3),
            "duhamel_dT_glob_tas8_range_K": [round(float(min(dt_t8)), 3), round(float(max(dt_t8)), 3)],
            "duhamel_dT_glob_cesm2_K": round(dt_cesm, 3),
            "duhamel_dT_glob_sst3_med_K": round(float(np.median(dt_s3)), 3),
        }

    # Uncensored post-2100 eq_ew emergence on the 4 extended 2015-2300 SSP5-8.5 GCMs (F3a held constant post-2100)
    import glob as _glob
    yrs_e23 = np.arange(1850, 2301, dtype=int)
    bm_e23 = (yrs_e23 >= 1850) & (yrs_e23 <= 1900)
    eq_e23_list = []
    for ep in sorted(_glob.glob(os.path.join(args.cmip6_dir, "*_ext.json"))):
        ed = json.load(open(ep))
        em = ed["model"]
        if em not in summary["meta"]["cmip6_model_members"]:
            continue
        hd_e = runs[em]["historical"][summary["meta"]["cmip6_model_members"][em]["historical"]]
        yy_e, ve_e = stitch(hd_e, ed, "eq_ew")
        ae = np.full(len(yrs_e23), np.nan)
        ok_e = (yy_e >= 1850) & (yy_e <= 2300)
        ae[yy_e[ok_e] - 1850] = ve_e[ok_e]
        eq_e23_list.append(ae - np.nanmean(ae[bm_e23]))
    mmm_eq_e23 = np.mean(eq_e23_list, axis=0)
    F3a_e23 = swart_ssp585_flux_sv(yrs_e23, subtract_baseline=True)
    F3a_e23 = np.where(yrs_e23 > 2100, F3a_e23[yrs_e23 == 2100][0], F3a_e23)
    ext_eq_f3a = {"n_models": len(eq_e23_list)}
    for bl, bser in [("raw", mmm_eq_e23), ("W31", savgol_filter(mmm_eq_e23, 31, 3)), ("W41", savgol_filter(mmm_eq_e23, 41, 3))]:
        t0_e = persistent_toe(yrs_e23, bser, sig_eq, 2015, 2300)
        pk_e = {}
        for km in sorted(sofia["tas_8"]):
            dv_e = convolve_step_response(yrs_e23, F3a_e23, np.array(sofia["tas_8"][km]["eq_ew"]["kernel_emp"]))
            t1_e = persistent_toe(yrs_e23, bser + dv_e, sig_eq, 2015, 2300)
            pk_e[km] = None if (t1_e is None or t0_e is None) else float(t1_e - t0_e)
        okv = [v for v in pk_e.values() if v is not None]
        ext_eq_f3a[bl] = {
            "base_toe": t0_e,
            "median_dToE": round(float(np.median(okv)), 1) if okv else None,
            "range": [round(float(min(okv)), 1), round(float(max(okv)), 1)] if okv else None,
            "n_cens_gt2300": sum(v is None for v in pk_e.values()),
            "cesm2_dToE": pk_e.get("cesm2"),
            "per_kernel": pk_e,
        }

    # Kernel smoothing-window convergence (W_kern) & nonparametric Theil-Sen 20-yr slope check for SO40 k=0
    from scipy.stats import theilslopes as _theilslopes
    def _rolling_theilsen20(arr):
        out_s = np.full(len(arr) - 19, np.nan, dtype=np.float64)
        x20 = np.arange(20, dtype=np.float64)
        for i in range(len(out_s)):
            y = arr[i:i + 20]
            if np.all(np.isfinite(y)):
                out_s[i] = float(_theilslopes(y, x20)[0])
        return out_s

    def _smooth_kern(diff, W):
        lm = float(np.nanmean(diff[-30:]))
        e = np.nan_to_num(diff.copy(), nan=lm)
        if W <= 1:
            return e
        h = W // 2
        s = np.array([float(np.mean(e[max(0, i - h):min(len(e), i + h + 1)])) for i in range(len(e))])
        for i in range(len(e) - 10, len(e)):
            a = (i - (len(e) - 10)) / 9.0
            s[i] = (1.0 - a) * s[i] + a * lm
        return s

    ac_p_raw = [json.load(open(os.path.join(args.sofia_dir, f"access_cm2_sst__piControl__e{i}.json"))) for i in (1, 2, 3)]
    ac_a_raw = [json.load(open(os.path.join(args.sofia_dir, f"access_cm2_sst__antwater__e{i}.json"))) for i in (1, 2, 3)]
    c5_p_raw = json.load(open(os.path.join(args.sofia_dir, "canesm5_tos__piControl__r1i1p2f1.json")))
    c5_pmean = float(np.nanmean(extract_var_from_dict(c5_p_raw, "so_40")[:150]))
    c51_p_raw = json.load(open(os.path.join(args.sofia_dir, "canesm51__piControl_areacello.json")))
    c51_a_raw = json.load(open(os.path.join(args.sofia_dir, "canesm51__sofia-antwater_areacello.json")))
    raw_sst3_so = {
        "ACCESS-CM2_3m": np.nanmean([(extract_var_from_dict(ac_a_raw[i], "so_40")[:100] - float(np.nanmean(extract_var_from_dict(ac_p_raw[i], "so_40")[:100]))) / 0.1 for i in range(3)], axis=0),
        "CanESM5-1_1m": (extract_var_from_dict(c51_a_raw, "so_40")[:100] - float(np.nanmean(extract_var_from_dict(c51_p_raw, "so_40")[:100]))) / 0.1,
        "CanESM5_3m": np.nanmean([(extract_var_from_dict(json.load(open(os.path.join(args.sofia_dir, f"canesm5_tos__antwater__r{r}i1p2f1.json"))), "so_40")[:100] - c5_pmean) / 0.1 for r in (1, 2, 3)], axis=0),
    }
    wkern_check = {}
    theilsen_check = {"no_mw": {}, "with_mw": {}}
    for sc in SCENARIOS:
        mmm_sc = np.mean(list(comp_so[sc]["so_40"].values()), axis=0)
        ts_sl = _rolling_theilsen20(mmm_sc)
        theilsen_check["no_mw"][sc] = {
            "k0": persistent_toe(ey20_c, ts_sl, 0.0, 2015, 2100),
            "min_K_per_dec": round(float(np.min(ts_sl[m15_c])) * 10.0, 4),
        }
    for sc, fn in [("ssp126", "F1_sofia_ssp126_0p015"), ("ssp126", "F1b_ramp_0p015"),
                   ("ssp245", "F2b_mod_ramp_0p05"), ("ssp370", "F3a_sofia_ssp585_anom"),
                   ("ssp585", "F3a_sofia_ssp585_anom")]:
        mmm_sc = np.mean(list(comp_so[sc]["so_40"].values()), axis=0)
        tag_k = f"{sc}__{fn}"
        wkern_check[tag_k] = {}
        for Wk in (1, 7, 11, 15, 21, 31):
            pk_w = {}
            for km in sorted(raw_sst3_so):
                dso_w = convolve_step_response(yrs_c, trajs_c[fn], _smooth_kern(raw_sst3_so[km], Wk))
                pk_w[km] = persistent_toe(ey20_c, _fast_slope20(mmm_sc + dso_w), 0.0, 2015, 2100)
            wkern_check[tag_k][f"W{Wk}"] = {"per_kernel": pk_w, "n_cens": sum(v is None for v in pk_w.values())}
        ts_pk = {}
        for km in sorted(sofia["sst_3"]):
            dso_t = convolve_step_response(yrs_c, trajs_c[fn], np.array(sofia["sst_3"][km]["so_40"]["kernel_emp"]))
            ts_pk[km] = persistent_toe(ey20_c, _rolling_theilsen20(mmm_sc + dso_t), 0.0, 2015, 2100)
        theilsen_check["with_mw"][tag_k] = {"per_kernel": ts_pk, "n_cens": sum(v is None for v in ts_pk.values())}

    # Cross-model variance decomposition of final 20-yr SO40 trend (internal vs structural spread)
    sig_b20_dec = summary["picontrol_noise"]["sigma_trend_median_K_per_dec"]["so_40"]["20"]
    var_decomp_so40 = {}
    for sc in SCENARIOS:
        b_so_l, b_gl_l = [], []
        for m, ch in sorted(summary["meta"]["cmip6_model_members"].items()):
            if sc not in ch:
                continue
            ys_v, vs_v = stitch(runs[m]["historical"][ch["historical"]], runs[m][sc][ch[sc]], "so_40")
            yg_v, vg_v = stitch(runs[m]["historical"][ch["historical"]], runs[m][sc][ch[sc]], "glob")
            _, sl_s = rolling_ols_trend(ys_v, vs_v, 20)
            _, sl_g = rolling_ols_trend(yg_v, vg_v, 20)
            ok_v = np.where(np.isfinite(sl_s) & np.isfinite(sl_g))[0]
            if len(ok_v):
                b_so_l.append(sl_s[ok_v[-1]] * 10.0)
                b_gl_l.append(sl_g[ok_v[-1]] * 10.0)
        b_so_a, b_gl_a = np.array(b_so_l), np.array(b_gl_l)
        v_tot = float(np.var(b_so_a, ddof=1))
        v_int = float(sig_b20_dec ** 2)
        v_str = max(0.0, v_tot - v_int)
        var_decomp_so40[sc] = {
            "n_models": len(b_so_l),
            "mean_K_per_dec": round(float(b_so_a.mean()), 4),
            "sd_total_K_per_dec": round(float(np.sqrt(v_tot)), 4),
            "sigma_internal_K_per_dec": round(float(sig_b20_dec), 4),
            "sd_structural_K_per_dec": round(float(np.sqrt(v_str)), 4),
            "frac_internal_var": round(float(min(1.0, v_int / v_tot)), 3),
            "corr_bSO_bGlob": round(float(np.corrcoef(b_so_a, b_gl_a)[0, 1]), 3),
        }

    # SOFIA piControl linear-drift sensitivity on SO40 k=0 (mean-piC vs linear-detrend-piC vs year-paired piC)
    def _lin_pi(vp, n=100):
        p = np.polyfit(np.arange(len(vp), dtype=np.float64), vp, 1)
        return np.polyval(p, np.arange(n, dtype=np.float64))

    vp_ac = [extract_var_from_dict(ac_p_raw[i], "so_40")[:100] for i in range(3)]
    vp_c5 = extract_var_from_dict(c5_p_raw, "so_40")[:150]
    vp_c51 = extract_var_from_dict(c51_p_raw, "so_40")[:100]
    k_lin_pi = {
        "ACCESS-CM2_3m": np.array(fit_step_kernel(np.nanmean([(extract_var_from_dict(ac_a_raw[i], "so_40")[:100] - _lin_pi(vp_ac[i], 100)) / 0.1 for i in range(3)], axis=0))["kernel_emp"]),
        "CanESM5_3m": np.array(fit_step_kernel(np.nanmean([(extract_var_from_dict(json.load(open(os.path.join(args.sofia_dir, f"canesm5_tos__antwater__r{r}i1p2f1.json"))), "so_40")[:100] - _lin_pi(vp_c5, 100)) / 0.1 for r in (1, 2, 3)], axis=0))["kernel_emp"]),
        "CanESM5-1_1m": np.array(fit_step_kernel((extract_var_from_dict(c51_a_raw, "so_40")[:100] - _lin_pi(vp_c51, 100)) / 0.1)["kernel_emp"]),
    }
    pic_drift_k0 = {
        "picontrol_drift_K_per_century": {
            "ACCESS-CM2_3m": round(float(np.mean([np.polyfit(np.arange(100), v, 1)[0] * 100.0 for v in vp_ac])), 4),
            "CanESM5_3m": round(float(np.polyfit(np.arange(150), vp_c5, 1)[0] * 100.0), 4),
            "CanESM5-1_1m": round(float(np.polyfit(np.arange(100), vp_c51, 1)[0] * 100.0), 4),
        },
        "linear_detrend_piC_k0": {},
    }
    for sc, fn in [("ssp126", "F1_sofia_ssp126_0p015"), ("ssp126", "F1b_ramp_0p015"),
                   ("ssp245", "F2b_mod_ramp_0p05"), ("ssp370", "F3a_sofia_ssp585_anom"),
                   ("ssp585", "F3a_sofia_ssp585_anom")]:
        mmm_sc = np.mean(list(comp_so[sc]["so_40"].values()), axis=0)
        pk_ld = {km: persistent_toe(ey20_c, _fast_slope20(mmm_sc + convolve_step_response(yrs_c, trajs_c[fn], k_lin_pi[km])), 0.0, 2015, 2100) for km in sorted(k_lin_pi)}
        pic_drift_k0["linear_detrend_piC_k0"][f"{sc}__{fn}"] = {"per_kernel": pk_ld, "n_cens": sum(v is None for v in pk_ld.values())}

    # Uncensored post-2100 SO40 k=0 recovery on the 4 extended 2015-2300 SSP5-8.5 GCMs (F3a & F5 held constant post-2100)
    so_e23_list = []
    for ep in sorted(_glob.glob(os.path.join(args.cmip6_dir, "*_ext.json"))):
        ed = json.load(open(ep))
        em = ed["model"]
        if em not in summary["meta"]["cmip6_model_members"]:
            continue
        hd_e = runs[em]["historical"][summary["meta"]["cmip6_model_members"][em]["historical"]]
        yy_e, vs_e = stitch(hd_e, ed, "so_40")
        a_se = np.full(len(yrs_e23), np.nan)
        ok_e = (yy_e >= 1850) & (yy_e <= 2300)
        a_se[yy_e[ok_e] - 1850] = vs_e[ok_e]
        so_e23_list.append(a_se - np.nanmean(a_se[bm_e23]))
    mmm_so_e23 = np.mean(so_e23_list, axis=0)
    ey_e23, sl0_e23 = rolling_ols_trend(yrs_e23, mmm_so_e23, 20)
    F5_e23 = (np.clip((yrs_e23 - 2015.0) / 85.0, 0.0, 1.0) ** 2) * 0.50
    ext_so_k0 = {
        "n_models": len(so_e23_list),
        "no_mw_k0_2015_2300": persistent_toe(ey_e23, sl0_e23, 0.0, 2015, 2300),
    }
    for fn_e, F_e in [("F3a_const_0p166", F3a_e23), ("F5_const_0p50", F5_e23)]:
        ext_so_k0[fn_e] = {
            km: persistent_toe(ey_e23, rolling_ols_trend(yrs_e23, mmm_so_e23 + convolve_step_response(yrs_e23, F_e, np.array(sofia["sst_3"][km]["so_40"]["kernel_emp"])), 20)[1], 0.0, 2015, 2300)
            for km in sorted(sofia["sst_3"])
        }

    # Full trend-window convergence L in {10, 15, 20, 30, 40} for forced MMM SO40 k=0
    win_conv_k0 = {}
    for sc, fnames_w in [("ssp126", ["F0_zero", "F1_sofia_ssp126_0p015", "F1b_ramp_0p015"]),
                         ("ssp245", ["F0_zero", "F2b_mod_ramp_0p05"]),
                         ("ssp370", ["F0_zero", "F3a_sofia_ssp585_anom"]),
                         ("ssp585", ["F0_zero", "F3a_sofia_ssp585_anom"])]:
        mmm_sc = np.mean(list(comp_so[sc]["so_40"].values()), axis=0)
        for fn in fnames_w:
            rec_w = {}
            for L_w in (10, 15, 20, 30, 40):
                if fn == "F0_zero":
                    ey_w, sl_w = rolling_ols_trend(yrs_c, mmm_sc, L_w)
                    rec_w[f"L{L_w}"] = persistent_toe(ey_w, sl_w, 0.0, 2015, 2100)
                else:
                    pk_lw = {}
                    for km in sorted(sofia["sst_3"]):
                        dso_lw = convolve_step_response(yrs_c, trajs_c[fn], np.array(sofia["sst_3"][km]["so_40"]["kernel_emp"]))
                        ey_w, sl_w = rolling_ols_trend(yrs_c, mmm_sc + dso_lw, L_w)
                        pk_lw[km] = persistent_toe(ey_w, sl_w, 0.0, 2015, 2100)
                    rec_w[f"L{L_w}"] = {"per_kernel": pk_lw, "n_cens": sum(v is None for v in pk_lw.values())}
            win_conv_k0[f"{sc}__{fn}"] = rec_w

    out["so40_k0_deep_checks"] = {
        "mmm_residual_noise_and_pic_injection": noise_inj,
        "ssp126_smooth_forced_k0": ssp126_sm_k0,
        "family_bootstrap_500": boot_k0,
        "individual_sofia_members_7": indiv_k0,
        "critical_damping_eta_bg_star": eta_star_out,
        "poleward_latitude_k0": pole_k0,
        "canesm51_coupled_trend20_validation": c51_trend_val,
        "access_lh_member_test": lh_mem_test,
        "same_model_matched_so40_k0": same_model_so40,
        "same_model_matched_eq_ew_F3a": same_model_eq_ew,
        "extended_2300_eq_ew_F3a": ext_eq_f3a,
        "extended_2300_so40_k0": ext_so_k0,
        "so40_k0_window_convergence_L10_40": win_conv_k0,
        "sadai_2025_benchmark": sadai_bench,
        "so40_k0_kernel_window_convergence": wkern_check,
        "so40_k0_theilsen_check": theilsen_check,
        "so40_final_trend_variance_decomp": var_decomp_so40,
        "sofia_picontrol_drift_k0": pic_drift_k0,
        "sublinear_flux_scaling_k0": sublin_k0,
    }

    # Sensitivity of eq_ew baseline ToE and F3a ΔToE to piControl 1σ IQR (q25, med, q75) & modern 1950-1980 baseline
    sig_q25, sig_q75 = summary["picontrol_noise"]["sigma_ann_iqr_K"]["eq_ew"]
    bm_mod = (yrs_c >= 1950) & (yrs_c <= 1980)
    for sc in ("ssp370", "ssp585"):
        eq_raw_m, gl_raw_m = [], []
        for m, ch in sorted(summary["meta"]["cmip6_model_members"].items()):
            if sc not in ch:
                continue
            ys, vs = stitch(runs[m]["historical"][ch["historical"]], runs[m][sc][ch[sc]], "so_40")
            ye, ve = stitch(runs[m]["historical"][ch["historical"]], runs[m][sc][ch[sc]], "eq_ew")
            yg, vg = stitch(runs[m]["historical"][ch["historical"]], runs[m][sc][ch[sc]], "glob")
            a_s = np.full(len(yrs_c), np.nan); a_e = np.full(len(yrs_c), np.nan); a_g = np.full(len(yrs_c), np.nan)
            ok = (ys >= 1850) & (ys <= 2100)
            a_s[ys[ok] - 1850] = vs[ok]; a_e[ye[ok] - 1850] = ve[ok]; a_g[yg[ok] - 1850] = vg[ok]
            if np.isfinite(a_s[-1]) and np.isfinite(a_e[-1]):
                eq_raw_m.append(a_e); gl_raw_m.append(a_g)
        sc_res = {}
        for cfg_name, mask_b, thr in [
            ("base1850_1900__q25", bm, sig_q25),
            ("base1850_1900__med", bm, sig_eq),
            ("base1850_1900__q75", bm, sig_q75),
            ("base1950_1980__med", bm_mod, sig_eq),
        ]:
            meq = np.mean([a - np.nanmean(a[mask_b]) for a in eq_raw_m], axis=0)
            mgl = np.mean([a - np.nanmean(a[mask_b]) for a in gl_raw_m], axis=0)
            gl_sm = savgol_filter(mgl, 31, 3)
            hs_q = np.polyval(np.polyfit(gl_sm, meq, 2), gl_sm)
            ests = [
                ("raw", meq),
                ("W11", savgol_filter(meq, 11, 3)),
                ("W21", savgol_filter(meq, 21, 3)),
                ("W31", savgol_filter(meq, 31, 3)),
                ("W41", savgol_filter(meq, 41, 3)),
                ("HS_quad", hs_q),
            ]
            cfg_out = {"threshold_K": round(float(thr), 4), "estimators": {}}
            for ename, b in ests:
                t0 = persistent_toe(yrs_c, b, thr, 2015, 2100)
                if t0 is None:
                    cfg_out["estimators"][ename] = {"base_toe": None, "dToE_med_uncens": None, "cens": 8}
                    continue
                uu = []
                cens = 0
                for dv in dvs370:
                    t1 = persistent_toe(yrs_c, b + dv, thr, 2015, 2100)
                    if t1 is None:
                        cens += 1
                    else:
                        uu.append(t1 - t0)
                cfg_out["estimators"][ename] = {
                    "base_toe": int(t0),
                    "dToE_med_uncens": round(float(np.median(uu)), 1) if uu else None,
                    "cens": int(cens),
                }
            sc_res[cfg_name] = cfg_out
        out["eq_ew_threshold_baseline_sensitivity"][sc] = sc_res

    # Continuous phase boundary ΔToE(F_2100) for quadratic ramp F(t)=F_2100*((t-2015)/85)^2
    # Uses complete-2100 models per scenario (matching analyze_all.py identically) and compares
    # raw, 31-yr smoothed, and 41-yr smoothed transient responses (no instant-adjustment eq-scaled curves).
    sst_k, tas_k = sofia["sst_3"], sofia["tas_8"]
    F_grid = [0.0, 0.015, 0.03, 0.05, 0.075, 0.10, 0.15, 0.20, 0.25, 0.35, 0.50]
    for sc in SCENARIOS:
        so_l, eq_l = [], []
        for m, ch in sorted(summary["meta"]["cmip6_model_members"].items()):
            if sc not in ch:
                continue
            y, vs = stitch(runs[m]["historical"][ch["historical"]], runs[m][sc][ch[sc]], "so_40")
            _, ve = stitch(runs[m]["historical"][ch["historical"]], runs[m][sc][ch[sc]], "eq_ew")
            a_s = np.full(len(yrs_c), np.nan); a_e = np.full(len(yrs_c), np.nan)
            ok = (y >= 1850) & (y <= 2100)
            a_s[y[ok] - 1850] = vs[ok]; a_e[y[ok] - 1850] = ve[ok]
            if np.isfinite(a_s[-1]) and np.isfinite(a_e[-1]):
                so_l.append(a_s - np.nanmean(a_s[bm])); eq_l.append(a_e - np.nanmean(a_e[bm]))
        mso = np.mean(np.vstack(so_l), axis=0)
        meq_raw = np.mean(np.vstack(eq_l), axis=0)
        meq_sm31 = savgol_filter(meq_raw, 31, 3)
        meq_sm41 = savgol_filter(meq_raw, 41, 3)
        ey, sl0 = rolling_ols_trend(yrs_c, mso, 20)
        t0_so_k0 = persistent_toe(ey, sl0, 0.0, 2015, 2100)
        t0_so = persistent_toe(ey, sl0, 2.0 * sig_so20, 1980, 2100)
        t0_eq_raw = persistent_toe(yrs_c, meq_raw, sig_eq, 2015, 2100)
        t0_eq_31 = persistent_toe(yrs_c, meq_sm31, sig_eq, 2015, 2100)
        t0_eq_41 = persistent_toe(yrs_c, meq_sm41, sig_eq, 2015, 2100)
        curve = []
        for f21 in F_grid:
            F = (np.clip((yrs_c - 2015.0) / 85.0, 0.0, 1.0) ** 2) * f21
            dso_k0_l, dso_l, deq_raw_l, deq_31_l, deq_41_l = [], [], [], [], []
            cso_k0 = cso = ceq_raw = ceq_31 = ceq_41 = 0
            pk_so_k0 = {}
            for km in sorted(sst_k):
                dso = convolve_step_response(yrs_c, F, np.array(sst_k[km]["so_40"]["kernel_emp"]))
                _, sl1 = rolling_ols_trend(yrs_c, mso + dso, 20)
                t1_k0 = persistent_toe(ey, sl1, 0.0, 2015, 2100)
                pk_so_k0[km] = t1_k0
                if t0_so_k0 is not None:
                    if t1_k0 is None: cso_k0 += 1
                    else: dso_k0_l.append(t1_k0 - t0_so_k0)
                t1 = persistent_toe(ey, sl1, 2.0 * sig_so20, 1980, 2100)
                if t0_so is not None:
                    if t1 is None: cso += 1
                    else: dso_l.append(t1 - t0_so)
            for km in sorted(tas_k):
                deq = convolve_step_response(yrs_c, F, np.array(tas_k[km]["eq_ew"]["kernel_emp"]))
                if t0_eq_raw is not None:
                    t1r = persistent_toe(yrs_c, meq_raw + deq, sig_eq, 2015, 2100)
                    if t1r is None: ceq_raw += 1
                    else: deq_raw_l.append(t1r - t0_eq_raw)
                if t0_eq_31 is not None:
                    t1e = persistent_toe(yrs_c, meq_sm31 + deq, sig_eq, 2015, 2100)
                    if t1e is None: ceq_31 += 1
                    else: deq_31_l.append(t1e - t0_eq_31)
                if t0_eq_41 is not None:
                    t1f = persistent_toe(yrs_c, meq_sm41 + deq, sig_eq, 2015, 2100)
                    if t1f is None: ceq_41 += 1
                    else: deq_41_l.append(t1f - t0_eq_41)
            curve.append({
                "F_2100_Sv": f21,
                "dToE_so40_k0_sst3_med": round(float(np.median(dso_k0_l)), 1) if dso_k0_l else None,
                "dToE_so40_k0_cens": cso_k0,
                "so40_k0_per_kernel": pk_so_k0,
                "dToE_so40_sst3_med": round(float(np.median(dso_l)), 1) if dso_l else None,
                "dToE_so40_cens": cso,
                "dToE_eq_ew_tas8_raw_med": round(float(np.median(deq_raw_l)), 1) if deq_raw_l else None,
                "dToE_eq_ew_raw_cens": ceq_raw,
                "dToE_eq_ew_tas8_smooth31_med": round(float(np.median(deq_31_l)), 1) if deq_31_l else None,
                "dToE_eq_ew_smooth31_cens": ceq_31,
                "dToE_eq_ew_tas8_smooth41_med": round(float(np.median(deq_41_l)), 1) if deq_41_l else None,
                "dToE_eq_ew_smooth41_cens": ceq_41,
            })
        out["phase_boundary_F2100"][sc] = {
            "n_models_complete2100": len(so_l),
            "base_so40_k0": t0_so_k0,
            "base_so40_k2": t0_so,
            "base_eq_ew_raw_k1": t0_eq_raw,
            "base_eq_ew_smooth31_k1": t0_eq_31,
            "base_eq_ew_smooth41_k1": t0_eq_41,
            "curve": curve,
        }

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.8, 4.4), constrained_layout=True)
    cols = {"ssp126": "#1f77b4", "ssp245": "#2ca02c", "ssp370": "#ff7f0e", "ssp585": "#d62728"}
    for sc in SCENARIOS:
        crv = out["phase_boundary_F2100"][sc]["curve"]
        xs = [c["F_2100_Sv"] for c in crv if c["dToE_so40_sst3_med"] is not None]
        ys = [c["dToE_so40_sst3_med"] for c in crv if c["dToE_so40_sst3_med"] is not None]
        if xs: ax1.plot(xs, ys, "-o", color=cols[sc], ms=4, lw=1.8, label=sc)
        xe31 = [c["F_2100_Sv"] for c in crv if c["dToE_eq_ew_tas8_smooth31_med"] is not None]
        ye31 = [c["dToE_eq_ew_tas8_smooth31_med"] for c in crv if c["dToE_eq_ew_tas8_smooth31_med"] is not None]
        if xe31: ax2.plot(xe31, ye31, "-o", color=cols[sc], ms=4, lw=1.8, label=f"{sc} 31-yr smooth")
        xe41 = [c["F_2100_Sv"] for c in crv if c["dToE_eq_ew_tas8_smooth41_med"] is not None]
        ye41 = [c["dToE_eq_ew_tas8_smooth41_med"] for c in crv if c["dToE_eq_ew_tas8_smooth41_med"] is not None]
        if xe41: ax2.plot(xe41, ye41, "--s", color=cols[sc], ms=3.5, lw=1.4, alpha=0.85, label=f"{sc} 41-yr smooth")
        xer = [c["F_2100_Sv"] for c in crv if c["dToE_eq_ew_tas8_raw_med"] is not None]
        yer = [c["dToE_eq_ew_tas8_raw_med"] for c in crv if c["dToE_eq_ew_tas8_raw_med"] is not None]
        if xer: ax2.plot(xer, yer, ":^", color=cols[sc], ms=3.5, lw=1.2, alpha=0.75, label=f"{sc} unsmoothed")
    ax1.axhline(0, color="k", lw=0.6); ax2.axhline(0, color="k", lw=0.6)
    ax1.set_xlim(-0.02, 0.52); ax2.set_xlim(-0.02, 0.52)
    ax1.axvspan(0.20, 0.52, color="#ff7f0e", alpha=0.07)
    ax1.axvspan(0.35, 0.52, color="#d62728", alpha=0.08)
    ax1.axvline(0.20, color="#ff7f0e", ls=":", lw=1.0, alpha=0.8)
    ax1.axvline(0.35, color="#d62728", ls=":", lw=1.0, alpha=0.8)
    ax1.text(0.21, 24.5, "ssp370:\n3/3 >2100\n(F ≥ 0.20 Sv)", fontsize=7.5, color="#cc5500")
    ax1.text(0.36, 13.0, "ssp585:\n3/3 >2100\n(F ≥ 0.35 Sv)", fontsize=7.5, color="#b2182b")
    ax1.set_xlabel("2100 meltwater anomaly F₂₁₀₀ (Sv)"); ax2.set_xlabel("2100 meltwater anomaly F₂₁₀₀ (Sv)")
    ax1.set_ylabel("ΔToE SO≤40°S trend20 k=2 (yr)"); ax2.set_ylabel("Transient ΔToE EastEq−WestEq (yr)")
    ax1.set_title("(a) SO≤40°S SNR>2 shift vs F₂₁₀₀ (3 true-SST models)", fontsize=10.5)
    ax2.set_title("(b) Basin-wide E–W transient shift vs F₂₁₀₀ (8 tas, 1σ)", fontsize=10.5)
    ax1.legend(frameon=False, fontsize=8, loc="upper left"); ax2.legend(frameon=False, fontsize=7.5, loc="upper left")
    fig.savefig(os.path.join(args.outdir, "fig4_delta_toe_phase_boundary.png"), dpi=150)
    plt.close(fig)

    with open(os.path.join(args.outdir, "ebm_and_checks.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"Wrote {os.path.join(args.outdir, 'ebm_and_checks.json')}")


if __name__ == "__main__":
    main()
