#!/usr/bin/env python3
"""
Part III: Cross-Model Freshwater-Hosing & Temperature-Forcing Tests.

Tests whether square-root scaling (beta = 1/2) and/or absent CSD in Psi(26N) hold across:
  A. Freshwater hosing in other coupled models:
     - Bern3D (3 configurations: lowTP, midTP, highTP; ultra-slow 24,500-yr hysteresis)
     - HadGEM3-GC2 (eddy-permitting GCM: 0, 0.1, 0.2, 0.3, 0.5, 1.0 Sv + 15 recoveries)
     - NAHosMIP (5 CMIP6 coupled GCMs: MPI-ESM1-2-LR [0, 0.1, 0.3, 0.5 Sv], MPI-ESM1-2-HR,
       HadGEM3-GC3-1LL, IPSL-CM6A-LR, CanESM5; plus control F_ovS vs van Westen Eq. 15)
  B. Temperature / CO2 forcing in coupled GCMs & EMICs:
     - CESM1.0.5 RCP4.5 & RCP8.5 (from both 0600 & 1500 baselines, 650 yr each)
     - Bern3D 2xCO2 & 4xCO2 (pure thermal nMW vs coupled Greenland meltwater, 3000 yr)
     - 6 CMIP6 GCMs under SSP5-8.5 (incl. extended 2015-2300 ACCESS-ESM1-5 & 2015-2180 CanESM5)
"""
import numpy as np
from scipy import optimize
from part1_scaling_and_closures import newey_west_se, van_westen_reduced_model
from part2_dynamical_consistency import detrend_poly


def fit_curve_scaling(x, y, x_max_cap=None):
    """Compare linear, quadratic, square-root, and free power-law on (x, y) where x increases."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    n = len(x)
    # Linear
    c1 = np.polyfit(x, y, 1)
    rms_lin = float(np.sqrt(np.mean((y - np.polyval(c1, x)) ** 2)))
    # Quadratic
    c2 = np.polyfit(x, y, 2)
    rms_quad = float(np.sqrt(np.mean((y - np.polyval(c2, x)) ** 2)))
    # Sqrt: y = a + b * sqrt(xc - x) with xc in [x.max()+1e-4*(x.max()-x.min()), x_max_cap]
    xr = max(float(x.max() - x.min()), 1e-6)
    xlo = float(x.max()) + 1e-4 * xr
    xhi = float(x_max_cap) if x_max_cap is not None else float(x.max()) + 2.0 * xr

    def rms_sqrt(xc):
        X = np.column_stack([np.ones(n), np.sqrt(np.maximum(xc - x, 0.0))])
        c = np.linalg.lstsq(X, y, rcond=None)[0]
        return float(np.sqrt(np.mean((y - X @ c) ** 2)))

    rsq = optimize.minimize_scalar(rms_sqrt, bounds=(xlo, xhi), method="bounded")

    # Free power law (xc in [xlo, xlo + 0.35*xr], beta in [0.1, 2.0])
    xhi_pl = min(xhi, float(x.max()) + 0.35 * xr)

    def rms_pl(par):
        xc, beta = par
        if not (xlo <= xc <= xhi_pl and 0.10 <= beta <= 2.0):
            return 1e9
        X = np.column_stack([np.ones(n), np.maximum(xc - x, 1e-12) ** beta])
        c = np.linalg.lstsq(X, y, rcond=None)[0]
        return float(np.sqrt(np.mean((y - X @ c) ** 2)))

    best = (1e9, [xlo + 0.05 * xr, 0.5])
    for b0 in [0.25, 0.5, 0.75, 1.0, 1.5]:
        r = optimize.minimize(rms_pl, [xlo + 0.03 * xr, b0], method="Nelder-Mead")
        if r.fun < best[0]:
            best = (float(r.fun), [float(r.x[0]), float(r.x[1])])

    return {
        "n": n, "x_range": [float(x.min()), float(x.max())],
        "y_range": [float(y[0]), float(y[-1])],
        "linear_slope": float(c1[0]), "rms_lin": rms_lin,
        "quad_c2": float(c2[0]), "rms_quad": rms_quad,
        "sqrt_xc": float(rsq.x), "rms_sqrt": float(rsq.fun),
        "pl_xc": best[1][0], "pl_beta": best[1][1], "rms_pl": best[0],
        "curvature_sign": "concave_down" if c2[0] < -1e-3 else ("convex_up" if c2[0] > 1e-3 else "near_linear"),
    }


def run_part3(data):
    out = {}

    # ==================================================================
    # A1. Bern3D Ultra-Slow Freshwater Hysteresis (3 configs)
    # ==================================================================
    bern_hyst = {}
    for tag in ["lowTP", "midTP", "highTP"]:
        fw = data[f"bern3d_hyst_{tag}_fw"]
        psi = data[f"bern3d_hyst_{tag}_psi"]
        # Collapse point: first crossing below 10 Sv
        ic10 = int(np.where(psi < 10.0)[0][0])
        fc_10 = float(fw[ic10])
        # Also test EWS (std & AR1 in 300-yr sliding windows along the strong branch before collapse)
        win_ews = []
        step = max(1, ic10 // 5)
        for a in range(100, ic10 - 250, max(1, (ic10 - 350) // 5)):
            seg = detrend_poly(psi[a:a + 250], deg=2)
            win_ews.append({
                "FH_mid": float(np.mean(fw[a:a + 250])),
                "std": float(np.std(seg, ddof=1)),
                "ar1": float(np.corrcoef(seg[:-1], seg[1:])[0, 1]),
            })
        wins = {}
        for wlbl, lo, hi in [("5_90pctFc", 0.05, 0.90), ("30_95pctFc", 0.30, 0.95), ("50_97pctFc", 0.50, 0.97)]:
            m = (np.arange(len(fw)) < ic10) & (fw >= lo * fc_10) & (fw <= hi * fc_10)
            if np.sum(m) >= 30:
                wins[wlbl] = fit_curve_scaling(fw[m], psi[m], x_max_cap=fc_10 * 1.35)
        bern_hyst[tag] = {"Fc_below10Sv": fc_10, "Psi0": float(psi[0]), "window_fits": wins, "ews_windows": win_ews}
    out["bern3d_freshwater_hysteresis"] = bern_hyst

    # ==================================================================
    # A2. HadGEM3-GC2 Eddy-Permitting Coupled GCM (0, 0.1, 0.2, 0.3, 0.5, 1.0 Sv)
    # ==================================================================
    hgc2 = {}
    for k, fh in [("moc_26Nmax_con", 0.0), ("moc_26Nmax_hos01", 0.1), ("moc_26Nmax_hos02", 0.2),
                  ("moc_26Nmax_hos03", 0.3), ("moc_26Nmax_hos05", 0.5), ("moc_26Nmax_hos10", 1.0)]:
        arr = data[f"hadgem3_gc2_{k}"]
        seg = arr[-50:]
        seg_dt = detrend_poly(seg, 1)
        # Measure exponential decay time from initial control (~14.5 Sv) toward tail
        hgc2[k] = {
            "FH": fh, "N": int(len(arr)),
            "head10": float(np.mean(arr[:10])),
            "tail50_mean": float(np.mean(seg)),
            "tail50_std_dt": float(np.std(seg_dt, ddof=1)),
            "tail50_ar1_dt": float(np.corrcoef(seg_dt[:-1], seg_dt[1:])[0, 1]),
        }
    out["hadgem3_gc2_hosing"] = hgc2

    # ==================================================================
    # A3. NAHosMIP (5 CMIP6 Coupled GCMs + Control F_ovS vs van Westen Eq. 15)
    # ==================================================================
    nahos_models = ["MPI-ESM1-2-LR", "MPI-ESM1-2-HR", "HadGEM3-GC3-1LL", "IPSL-CM6A-LR", "CanESM5"]
    nahos_out = {}
    for mod in nahos_models:
        exps = {}
        for exp in ["g01-hos", "g03-hos", "u03-hos", "u05-hos", "g01-r50", "u03-r20", "u03-r50", "u03-r70", "u03-r100", "u05-r100"]:
            key = f"nahos_{mod}_{exp}_max26"
            if key not in data:
                continue
            arr = data[key]
            arr = arr[np.isfinite(arr)]
            n = len(arr)
            seg = arr[-50:] if n >= 50 else arr
            seg_dt = detrend_poly(seg, 1)
            # Also check first 50 yr vs last 50 yr EWS during hosing (if n >= 100)
            ews_early_late = None
            if exp.endswith("-hos") and n >= 100:
                s1 = detrend_poly(arr[:50], 1)
                s2 = detrend_poly(arr[-50:], 1)
                ews_early_late = {
                    "early50_std": float(np.std(s1, ddof=1)), "early50_ar1": float(np.corrcoef(s1[:-1], s1[1:])[0, 1]),
                    "late50_std": float(np.std(s2, ddof=1)),  "late50_ar1": float(np.corrcoef(s2[:-1], s2[1:])[0, 1]),
                }
            exps[exp] = {
                "N": n, "head10": float(np.mean(arr[:10])),
                "tail50_mean": float(np.mean(seg)),
                "tail50_se_nw": newey_west_se(seg, max_lag=8),
                "tail50_std_dt": float(np.std(seg_dt, ddof=1)),
                "tail50_ar1_dt": float(np.corrcoef(seg_dt[:-1], seg_dt[1:])[0, 1]),
                "ews_early_vs_late": ews_early_late,
            }
            k1k = f"nahos_{mod}_{exp}_1000m"
            if k1k in data:
                a1k = data[k1k]
                a1k = a1k[np.isfinite(a1k)]
                s1k = a1k[-50:] if len(a1k) >= 50 else a1k
                s1k_dt = detrend_poly(s1k, 1)
                exps[exp]["tail50_1000m_mean"] = float(np.mean(s1k))
                exps[exp]["tail50_1000m_std_dt"] = float(np.std(s1k_dt, ddof=1))
                exps[exp]["tail50_1000m_ar1_dt"] = float(np.corrcoef(s1k_dt[:-1], s1k_dt[1:])[0, 1])
        # Control F_ovS at 34S & van Westen Eq. (15) Fc prediction
        fov_key = f"nahos_ctrl_fov34s_{mod}"
        ctrl_fov = float(np.nanmean(data[fov_key])) if fov_key in data else np.nan
        psi0_est = exps["g01-hos"]["head10"] if "g01-hos" in exps else np.nan
        _, fc_vw_pred = van_westen_reduced_model(0.0, Psi0=psi0_est, FovS0=ctrl_fov, eff=1.0) if np.isfinite(ctrl_fov) else (None, np.nan)
        nahos_out[mod] = {
            "ctrl_Psi0_est_Sv": psi0_est,
            "ctrl_FovS_34S_Sv": ctrl_fov,
            "vW25_Eq15_Fc_pred_eff1_Sv": float(fc_vw_pred) if np.isfinite(fc_vw_pred) else None,
            "experiments": exps,
        }

    # Special multi-F_H curve test on MPI-ESM1-2-LR (F_H = 0, 0.1 [g01], 0.3 [u03], 0.5 [u05])
    # Note: u03 & u05 are uniform NA hosing (50-70N), g01 & g03 are Greenland hosing
    mpi_lr = nahos_out["MPI-ESM1-2-LR"]["experiments"]
    # Compare uniform points (0, 0.3, 0.5) & Greenland points (0, 0.1, 0.3)
    psi0_mpi = mpi_lr["g01-hos"]["head10"]
    nahos_out["MPI-ESM1-2-LR"]["scaling_notes"] = {
        "uniform_FH_0_0.3_0.5_Psi": [psi0_mpi, mpi_lr["u03-hos"]["tail50_mean"], mpi_lr["u05-hos"]["tail50_mean"]],
        "uniform_slope_0_to_0.3": float((mpi_lr["u03-hos"]["tail50_mean"] - psi0_mpi) / 0.3),
        "uniform_slope_0.3_to_0.5": float((mpi_lr["u05-hos"]["tail50_mean"] - mpi_lr["u03-hos"]["tail50_mean"]) / 0.2),
        "greenland_FH_0_0.1_0.3_Psi": [psi0_mpi, mpi_lr["g01-hos"]["tail50_mean"], mpi_lr["g03-hos"]["tail50_mean"]],
        "greenland_slope_0_to_0.1": float((mpi_lr["g01-hos"]["tail50_mean"] - psi0_mpi) / 0.1),
        "greenland_slope_0.1_to_0.3": float((mpi_lr["g03-hos"]["tail50_mean"] - mpi_lr["g01-hos"]["tail50_mean"]) / 0.2),
    }
    out["nahosmip_cmip6_hosing"] = nahos_out

    # ==================================================================
    # B1. Temperature Forcing: CESM1.0.5 RCP4.5 & RCP8.5 (0600 & 1500 baselines)
    # ==================================================================
    cesm_cc = {}
    for btag in ["0600", "1500"]:
        for rcp in ["RCP45", "RCP85"]:
            psi = data[f"cesm_cc_{btag}_{rcp}_psi"]
            tg  = data[f"cesm_cc_{btag}_{rcp}_tglob"]
            tnh = data[f"cesm_cc_{btag}_{rcp}_tnh"]
            dT_g  = tg - float(np.mean(tg[:50]))
            dT_nh = tnh - float(np.mean(tnh[:50]))
            # Ramping warming window: 1950-2100 (indices 100..250)
            # Also check pre-collapse / strong warming EWS (50-yr windows: 1850-1900, 1950-2000, 2000-2050, 2050-2100)
            ews_cc = []
            for a, b in [(0, 50), (100, 150), (150, 200), (200, 250)]:
                r = detrend_poly(psi[a:b], 1)
                ews_cc.append({"yr": f"{1850+a}-{1850+b}", "std": float(np.std(r, ddof=1)),
                               "ar1": float(np.corrcoef(r[:-1], r[1:])[0, 1])})
            # Fit Psi vs dT_global on 1950-2100 (monotone warming!)
            fit_g = fit_curve_scaling(dT_g[100:250], psi[100:250])
            fit_nh = fit_curve_scaling(dT_nh[100:250], psi[100:250])
            cesm_cc[f"CESM_{btag}_{rcp}"] = {
                "Psi_1850_1900": float(np.mean(psi[:50])),
                "Psi_2090_2110": float(np.mean(psi[240:260])),
                "Psi_2400_2499": float(np.mean(psi[-100:])),
                "dT_glob_2100": float(np.mean(dT_g[240:260])),
                "dT_glob_2450": float(np.mean(dT_g[-100:])),
                "fit_Psi_vs_dT_glob_1950_2100": fit_g,
                "fit_Psi_vs_dT_NH_1950_2100": fit_nh,
                "ews_50yr_windows": ews_cc,
            }
    out["cesm_temperature_forcing"] = cesm_cc

    # ==================================================================
    # B2. Temperature Forcing: Bern3D Pure Thermal (nMW) & Coupled Meltwater
    # ==================================================================
    bern_th = {}
    for tag in ["lowTP", "midTP", "highTP"]:
        for scen in ["Fut2xCO2_nMW", "Fut4xCO2_nMW", "Fut4xCO2"]:
            psi = data[f"bern3d_{tag}_{scen}_psi"]
            T   = data[f"bern3d_{tag}_{scen}_gmst"]
            # Monotone warming leg up to AMOC minimum (first 250 yr where T increases and Psi weakens)
            imin = int(np.argmin(psi[:400]))
            if imin < 20:
                imin = 150
            fit_t = fit_curve_scaling(T[:imin + 1], psi[:imin + 1])
            bern_th[f"{tag}_{scen}"] = {
                "Psi_init": float(psi[0]), "Psi_min": float(psi[imin]), "yr_min": imin,
                "Psi_end3000": float(psi[-1]), "dT_at_min": float(T[imin]), "dT_max": float(T.max()),
                "fit_initial_weakening": fit_t,
            }
    out["bern3d_temperature_forcing"] = bern_th

    # ==================================================================
    # B3. Temperature Forcing: 6 CMIP6 Coupled GCMs Under SSP5-8.5 (Pangeo GCS)
    # ==================================================================
    cmip_out = {}
    cmip_keys = sorted({k.rsplit("__", 1)[0] for k in data.files if k.startswith("cmip6_")})
    for ck in cmip_keys:
        pm = data[f"{ck}__psi_max"]
        p1k = data[f"{ck}__psi_1000"]
        tg = data[f"{ck}__tas"]
        dT = tg - float(np.mean(tg[:5]))
        # Restrict fit to warming leg up to minimum AMOC (for extended runs like ACCESS-ESM1-5 that partially recover after 2180!)
        # Smooth with 11-yr running mean to locate true minimum without single-year noise
        if len(pm) > 100:
            sm = np.convolve(pm, np.ones(11) / 11.0, mode="valid")
            i_end = int(np.argmin(sm)) + 5
        else:
            i_end = len(pm) - 1
        fit_m = fit_curve_scaling(dT[:i_end + 1], pm[:i_end + 1])
        # EWS: compare first half vs second half of weakening leg (linearly detrended)
        mid = max(20, (i_end + 1) // 2)
        r1 = detrend_poly(pm[:mid], 1)
        r2 = detrend_poly(pm[mid:i_end + 1], 1)
        # Also verify at 1000 m depth (matching the problem statement's Psi(26N, 1000m) observable)
        if len(p1k) > 100:
            sm1k = np.convolve(p1k, np.ones(11) / 11.0, mode="valid")
            i_end_1k = int(np.argmin(sm1k)) + 5
        else:
            i_end_1k = len(p1k) - 1
        fit_1k = fit_curve_scaling(dT[:i_end_1k + 1], p1k[:i_end_1k + 1])
        mid_1k = max(20, (i_end_1k + 1) // 2)
        r1_1k = detrend_poly(p1k[:mid_1k], 1)
        r2_1k = detrend_poly(p1k[mid_1k:i_end_1k + 1], 1)
        cmip_out[ck.replace("cmip6_", "")] = {
            "N_yr": int(len(pm)), "weakening_leg_yr": int(i_end + 1),
            "Psi_start5": float(np.mean(pm[:5])), "Psi_min_leg": float(np.mean(pm[max(0, i_end - 5):i_end + 1])),
            "Psi_end5": float(np.mean(pm[-5:])),
            "dT_at_leg_end": float(dT[i_end]), "dT_end5": float(np.mean(dT[-5:])),
            "fit_Psi_vs_dT": fit_m,
            "ews_first_vs_second_half": {
                "std_1": float(np.std(r1, ddof=1)), "ar1_1": float(np.corrcoef(r1[:-1], r1[1:])[0, 1]),
                "std_2": float(np.std(r2, ddof=1)), "ar1_2": float(np.corrcoef(r2[:-1], r2[1:])[0, 1]),
            },
            "depth_1000m_check": {
                "weakening_leg_yr": int(i_end_1k + 1),
                "fit_Psi1000_vs_dT": fit_1k,
                "ews_first_vs_second_half": {
                    "std_1": float(np.std(r1_1k, ddof=1)), "ar1_1": float(np.corrcoef(r1_1k[:-1], r1_1k[1:])[0, 1]),
                    "std_2": float(np.std(r2_1k, ddof=1)), "ar1_2": float(np.corrcoef(r2_1k[:-1], r2_1k[1:])[0, 1]),
                },
            },
        }
    out["cmip6_ssp585_temperature_forcing"] = cmip_out

    return out
