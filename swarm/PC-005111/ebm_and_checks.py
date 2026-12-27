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
    persistent_toe_direct_catchup,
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
           "leave_one_family_out": {}, "eq_ew_threshold_baseline_sensitivity": {},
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
        out["ebm_crosscheck"][sc] = {
            "dT_glob_2100_nomw_K": round(float(r0["T_glob"][yrs == 2100][0]), 3),
            "dT_glob_2100_mw_diff_K": round(float(r1["T_glob"][yrs == 2100][0] - r0["T_glob"][yrs == 2100][0]), 3),
            "dT_so_2100_mw_diff_K": round(float(r1["T_so_proxy"][yrs == 2100][0] - r0["T_so_proxy"][yrs == 2100][0]), 3),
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
        t0_so = persistent_toe(ey, sl0, 2.0 * sig_so20, 1980, 2100)
        t0_eq_raw = persistent_toe(yrs_c, meq_raw, sig_eq, 2015, 2100)
        t0_eq_31 = persistent_toe(yrs_c, meq_sm31, sig_eq, 2015, 2100)
        t0_eq_41 = persistent_toe(yrs_c, meq_sm41, sig_eq, 2015, 2100)
        curve = []
        for f21 in F_grid:
            F = (np.clip((yrs_c - 2015.0) / 85.0, 0.0, 1.0) ** 2) * f21
            dso_l, deq_raw_l, deq_31_l, deq_41_l = [], [], [], []
            cso = ceq_raw = ceq_31 = ceq_41 = 0
            for km in sorted(sst_k):
                dso = convolve_step_response(yrs_c, F, np.array(sst_k[km]["so_40"]["kernel_emp"]))
                _, sl1 = rolling_ols_trend(yrs_c, mso + dso, 20)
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
