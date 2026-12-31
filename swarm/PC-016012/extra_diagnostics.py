#!/usr/bin/env python3
"""Additional diagnostics & joint ESM x Ice-Sheet-Model uncertainty propagation
for PC-016012. Reads only saved compact JSON files in data/ and results_summary.json."""
import os, sys, json, math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ice_flowline as ifl
import analyze_sai_antarctica as asa

DATA = os.path.join(HERE, "data")


def main():
    s = json.load(open(os.path.join(HERE, "results_summary.json")))
    rf_dir = os.path.join(DATA, "larmip2_RFunctions")
    rfs_08 = ifl.load_larmip2_rfunctions(rf_dir, "BM08")
    rfs_04 = ifl.load_larmip2_rfunctions(rf_dir, "BM04")
    rfs_02 = ifl.load_larmip2_rfunctions(rf_dir, "BM02")

    years = np.arange(2035, 2170)
    ny = len(years)
    i69, i100, i135, i169 = 2069 - 2035, 2100 - 2035, 2135 - 2035, ny - 1

    def get_dm_law(dTF_full, law, b0_scale=1.0, clamp_zero=False, dTF_ref_full=None):
        dm_r = {}
        for r in range(1, 6):
            _, B0_r, _, _ = asa.LARMIP_AREA_FRAC_B[r]
            m0_r = (B0_r * b0_scale) * 1e12 / (ifl.RHO_I * asa.LARMIP_SHELF_AREA_KM2[r] * 1e6)
            if law.startswith("linear_"):
                beta = float(law.split("_")[1])
                dm = beta * dTF_full[r]
                if clamp_zero:
                    dm = np.maximum(-m0_r, dm)
                dm_r[r] = dm
            else:
                g0 = ifl.GAMMA0_ISMIP6["nonlocal_PIGL_med"] if (law == "hybrid" and r == 3) else (
                    ifl.GAMMA0_ISMIP6["nonlocal_MeanAnt_med"] if law == "hybrid" else ifl.GAMMA0_ISMIP6[f"nonlocal_{law}"]
                )
                tf_eff = math.sqrt(m0_r / (g0 * ifl.QUAD_PREFAC))
                if dTF_ref_full is not None:
                    dm_r[r] = (ifl.quadratic_melt_rate(tf_eff + dTF_ref_full[r] + dTF_full[r], g0)
                               - ifl.quadratic_melt_rate(tf_eff + dTF_ref_full[r], g0))
                else:
                    dm_r[r] = ifl.quadratic_melt_rate(tf_eff + dTF_full[r], g0) - ifl.quadratic_melt_rate(tf_eff, g0)
        return dm_r

    def get_dm_2stage(dTF_full, sub, b0_scale=1.0, dTF_ref_full=None):
        return get_dm_law(dTF_full, sub, b0_scale=b0_scale, dTF_ref_full=dTF_ref_full)

    uh_path = os.path.join(DATA, "ukesm1_ocn3d_ssp245_hist.json")

    # 1. Exact joint ESM-member x 16-LARMIP-2 ensemble (propagates internal climate variability
    #    AND ice-sheet-model structural uncertainty; primary quadratic runs include SSP2-4.5 ocean warming!)
    out = {
        "joint_esm_larmip2": {},
        "joint_esm_larmip2_presday_ref": {},
        "extra_2stage_cases": {},
        "bm_linearity": {},
        "bm_linearity_presday": {},
        "sector_melt_sensitivities": {},
        "effective_2060_2069_sensitivities_ssp245_state": {},
        "breakeven_linear_beta": {},
        "sector_dynamic_decomposition_2135": {},
        "sector_dynamic_decomposition_2135_2stage_hist": {},
        "cesm2_hist_baseline_2stage": {},
        "cesm2_baseline_window_sensitivity": {},
        "ukesm1_hist_baseline_2stage": {},
        "probabilistic_mc_comparison": {},
        "cesm2_post2069_evolving_ssp245": {},
        "ukesm1_post2069_evolving_ssp245": {},
        "larmip2_cmip5_ocean_scaling_comparison": {},
        "depth_band_and_mask_sensitivity": {},
        "power_law_and_local_meanant": {},
        "analytical_invariants": {},
        "nonlinear_ode_cold_vs_warm_cavity": {},
        "sector_eta_b_and_pi_multi": {},
        "variance_decomposition_arise15": {},
        "variance_decomposition_arise15_with_pigl": {},
        "pism_vs_nonpism_and_dT_dS_decomp": {},
        "linear_zero_floor_check": {},
        "cavity_differentiated_check": {},
        "ukesm1_yearbyyear_tail_check": {},
        "bm_linearity_linear115": {},
        "window_sensitivity": {},
    }

    def eval_joint_cesm(exp_sai, sub="MeanAnt_med", norm_smb=True, hist_anchored=True):
        da = json.load(open(os.path.join(DATA, f"cesm2_land_atm_{exp_sai}.json")))["members"]
        dr = json.load(open(os.path.join(DATA, "cesm2_land_atm_CESM2-WACCM-SSP245.json")))["members"]
        oa = json.load(open(os.path.join(DATA, f"cesm2_ocn3d_{exp_sai}.json")))["members"]
        or_ = json.load(open(os.path.join(DATA, "cesm2_ocn3d_CESM2-WACCM-SSP245.json")))["members"]
        mems = sorted(set(da) & set(dr) & set(oa) & set(or_))
        sec_map = {
            1: ["DML_shelf__300_600", "Amery_EAISW_shelf__300_600", "Wilkes_Aur_shelf__300_600"],
            2: ["Ross_shelf__300_600"],
            3: ["Amundsen_shelf__400_700"],
            4: ["Weddell_shelf__400_700"],
            5: ["AP_Bell_shelf__400_700"],
        }
        bd = {"300_600": 450.0, "400_700": 550.0}
        p69, p100, p135 = [], [], []
        for m in mems:
            # Member QICE anomaly 2035-2069
            ys_a = da[m]["clm"]["QICE"]["years"]
            ys_r = dr[m]["clm"]["QICE"]["years"]
            ref_m = float(np.mean([dr[m]["clm"]["QICE"]["sectors"]["AIS_60"][ys_r.index(y)] for y in range(2050, 2070)]))
            scale = (asa.AIS_SMB_OBS_GT / ref_m) if norm_smb else 1.0
            dq35 = np.array([(da[m]["clm"]["QICE"]["sectors"]["AIS_60"][ys_a.index(y)] -
                              dr[m]["clm"]["QICE"]["sectors"]["AIS_60"][ys_r.index(y)]) * scale for y in range(2035, 2070)])
            dq_full = np.concatenate([dq35, np.full(ny - 35, np.mean(dq35[-10:]))])
            dsmb = -np.cumsum(dq_full) / asa.GT_PER_MM
            # Member dTF anomaly (+ SSP2-4.5 warming relative to 2015-2024)
            dTF_full = {}
            dTF_ref_full = {}
            oys = sorted(y for y in set(oa[m]["TEMP"]) & set(or_[m]["TEMP"]) if 2035 <= int(y) <= 2069)
            oy_f = np.array([int(y) for y in oys], dtype=float)
            ry_all = sorted(y for y in or_[m]["TEMP"] if 2015 <= int(y) <= 2069)
            ry_f = np.array([int(y) for y in ry_all], dtype=float)
            for r, keys in sec_map.items():
                def _tf_m(d_o, sy):
                    return float(np.mean([d_o[m]["TEMP"][sy][k] - ifl.t_freeze_millero(asa._s_psu(d_o[m]["SALT"][sy][k]), bd[k.split("__")[-1]]) for k in keys]))
                vals_y = [_tf_m(oa, sy) - _tf_m(or_, sy) for sy in oys]
                # For LOWER-0.5 (only 2050-2069 ocean saved), ramp linearly 2035->first year
                if oy_f[0] > 2036:
                    y_grid = np.concatenate([[2035.0], oy_f])
                    v_grid = np.concatenate([[0.0], np.array(vals_y)])
                else:
                    y_grid, v_grid = oy_f, np.array(vals_y)
                d35 = np.interp(np.arange(2035, 2070, dtype=float), y_grid, v_grid)
                dTF_full[r] = np.concatenate([d35, np.full(ny - 35, np.mean(d35[-10:]))])
                tf_h = float(np.mean([_tf_m(or_, str(y)) for y in range(2015, 2025) if str(y) in or_[m]["TEMP"]]))
                r35 = np.interp(np.arange(2035, 2070, dtype=float), ry_f, np.array([_tf_m(or_, sy) - tf_h for sy in ry_all]))
                dTF_ref_full[r] = np.concatenate([r35, np.full(ny - 35, np.mean(r35[-10:]))])
            dm_r = get_dm_2stage(dTF_full, sub, dTF_ref_full=(dTF_ref_full if hist_anchored else None))
            dyn = ifl.convolve_larmip2_delta(dm_r, rfs_08, ny)
            for mod in ifl.LARMIP2_MODELS:
                p69.append(float(dyn[mod][i69] + dsmb[i69]))
                p100.append(float(dyn[mod][i100] + dsmb[i100]))
                p135.append(float(dyn[mod][i135] + dsmb[i135]))
        return {
            "n_esm": len(mems), "n_pairs": len(p69),
            "2069_p05_p17_p50_p83_p95": [round(float(x), 3) for x in np.percentile(p69, [5, 16.7, 50, 83.3, 95])],
            "2069_P_worse": round(float(np.mean(np.array(p69) > 0)), 3),
            "2100_p05_p17_p50_p83_p95": [round(float(x), 3) for x in np.percentile(p100, [5, 16.7, 50, 83.3, 95])],
            "2100_P_worse": round(float(np.mean(np.array(p100) > 0)), 3),
            "2135_p05_p17_p50_p83_p95": [round(float(x), 3) for x in np.percentile(p135, [5, 16.7, 50, 83.3, 95])],
            "2135_P_worse": round(float(np.mean(np.array(p135) > 0)), 3),
        }

    def eval_joint_ukesm(sub="MeanAnt_med", norm_smb=True, runoff_frac=0.0, hist_anchored=True):
        da = json.load(open(os.path.join(DATA, "ukesm1_arise_ssp245.json")))["experiments"]
        do = json.load(open(os.path.join(DATA, "ukesm1_ocn3d.json")))["experiments"]
        uh_j = json.load(open(uh_path))["experiments"]["ssp245"] if os.path.exists(uh_path) else None
        ar, sp = da["arise-sai-1p5"], da["ssp245"]
        oar, osp = do["arise-sai-1p5"], do["ssp245"]
        mems = sorted(set(ar) & set(sp) & set(oar) & set(osp))
        sec_map = {
            1: ["DML_shelf__300_600", "Amery_EAISW_shelf__300_600", "Wilkes_Aur_shelf__300_600"],
            2: ["Ross_shelf__300_600"],
            3: ["Amundsen_shelf__400_700"],
            4: ["Weddell_shelf__400_700"],
            5: ["AP_Bell_shelf__400_700"],
        }
        bd = {"300_600": 450.0, "400_700": 550.0}
        ramp = np.clip((np.arange(2035, 2070) - 2035.0) / 15.0, 0.0, 1.0)
        ramp_ref = np.clip((np.arange(2035, 2070) - 2019.5) / (2059.5 - 2019.5), 0.0, 1.0)
        p69, p100, p135 = [], [], []
        for m in mems:
            ya, ys = ar[m]["pr"]["years"], sp[m]["pr"]["years"]
            pe_a = [ar[m]["pr"]["series"]["AIS_60_land"][ya.index(y)] - ar[m]["evspsbl"]["series"]["AIS_60_land"][ya.index(y)] for y in range(2035, 2070)]
            pe_s = [sp[m]["pr"]["series"]["AIS_60_land"][ys.index(y)] - sp[m]["evspsbl"]["series"]["AIS_60_land"][ys.index(y)] for y in range(2035, 2070)]
            snm_a = [ar[m]["snm"]["series"]["AIS_60_land"][ar[m]["snm"]["years"].index(y)] for y in range(2035, 2070)]
            snm_s = [sp[m]["snm"]["series"]["AIS_60_land"][sp[m]["snm"]["years"].index(y)] for y in range(2035, 2070)]
            ref_m = float(np.mean(pe_s[15:]))
            scale = (asa.AIS_SMB_OBS_GT / ref_m) if norm_smb else 1.0
            dq35 = (np.array(pe_a) - np.array(pe_s) - runoff_frac * (np.array(snm_a) - np.array(snm_s))) * scale
            dq_full = np.concatenate([dq35, np.full(ny - 35, np.mean(dq35[-10:]))])
            dsmb = -np.cumsum(dq_full) / asa.GT_PER_MM
            dTF_full = {}
            dTF_ref_full = {}
            oys = sorted(set(oar[m]["thetao"]) & set(osp[m]["thetao"]))
            for r, keys in sec_map.items():
                vals = []
                vals_sp = []
                for sy in oys:
                    for k in keys:
                        zm = bd[k.split("__")[-1]]
                        tfa = oar[m]["thetao"][sy][k] - ifl.t_freeze_millero(oar[m]["so"][sy][k], zm)
                        tfs = osp[m]["thetao"][sy][k] - ifl.t_freeze_millero(osp[m]["so"][sy][k], zm)
                        vals.append(tfa - tfs)
                        vals_sp.append(tfs)
                d35 = float(np.mean(vals)) * ramp
                dTF_full[r] = np.concatenate([d35, np.full(ny - 35, d35[-1])])
                if uh_j is not None and m in uh_j:
                    tf_h = float(np.mean([uh_j[m]["thetao"][y][k] - ifl.t_freeze_millero(uh_j[m]["so"][y][k], bd[k.split("__")[-1]])
                                          for y in uh_j[m]["thetao"] for k in keys]))
                    r35 = (float(np.mean(vals_sp)) - tf_h) * ramp_ref
                    dTF_ref_full[r] = np.concatenate([r35, np.full(ny - 35, float(np.mean(r35[-10:])))])
            dm_r = get_dm_2stage(dTF_full, sub, dTF_ref_full=(dTF_ref_full if (hist_anchored and dTF_ref_full) else None))
            dyn = ifl.convolve_larmip2_delta(dm_r, rfs_08, ny)
            for mod in ifl.LARMIP2_MODELS:
                p69.append(float(dyn[mod][i69] + dsmb[i69]))
                p100.append(float(dyn[mod][i100] + dsmb[i100]))
                p135.append(float(dyn[mod][i135] + dsmb[i135]))
        return {
            "n_esm": len(mems), "n_pairs": len(p69),
            "2069_p05_p17_p50_p83_p95": [round(float(x), 3) for x in np.percentile(p69, [5, 16.7, 50, 83.3, 95])],
            "2069_P_worse": round(float(np.mean(np.array(p69) > 0)), 3),
            "2100_p05_p17_p50_p83_p95": [round(float(x), 3) for x in np.percentile(p100, [5, 16.7, 50, 83.3, 95])],
            "2100_P_worse": round(float(np.mean(np.array(p100) > 0)), 3),
            "2135_p05_p17_p50_p83_p95": [round(float(x), 3) for x in np.percentile(p135, [5, 16.7, 50, 83.3, 95])],
            "2135_P_worse": round(float(np.mean(np.array(p135) > 0)), 3),
        }

    for sub in ("MeanAnt_med", "MeanAnt_p95", "PIGL_med", "PIGL_p95", "hybrid", "linear_7.0", "linear_11.5", "linear_16.0"):
        out["joint_esm_larmip2"][f"CESM2_ARISE15_obsNorm_{sub}"] = eval_joint_cesm("ARISE-SAI-1.5", sub, True, True)
        out["joint_esm_larmip2"][f"CESM2_LOWER05_obsNorm_{sub}"] = eval_joint_cesm("LOWER-0.5", sub, True, True)
        out["joint_esm_larmip2"][f"UKESM1_ARISE15_obsNorm_{sub}"] = eval_joint_ukesm(sub, True, 0.0, True)
    for sub in ("MeanAnt_med", "PIGL_med"):
        out["joint_esm_larmip2_presday_ref"][f"CESM2_ARISE15_obsNorm_{sub}"] = eval_joint_cesm("ARISE-SAI-1.5", sub, True, False)
        out["joint_esm_larmip2_presday_ref"][f"CESM2_LOWER05_obsNorm_{sub}"] = eval_joint_cesm("LOWER-0.5", sub, True, False)
        out["joint_esm_larmip2_presday_ref"][f"UKESM1_ARISE15_obsNorm_{sub}"] = eval_joint_ukesm(sub, True, 0.0, False)
    for sub in ("MeanAnt_med", "MeanAnt_p95", "PIGL_med", "hybrid", "linear_7.0", "linear_11.5", "linear_16.0"):
        out["joint_esm_larmip2"][f"UKESM1_ARISE15_obsNorm_rf35_{sub}"] = eval_joint_ukesm(sub, True, 0.35, True)
    for sub in ("MeanAnt_med", "PIGL_med", "linear_16.0"):
        out["joint_esm_larmip2"][f"UKESM1_ARISE15_obsNorm_rf100_{sub}"] = eval_joint_ukesm(sub, True, 1.00, True)

    # 2. BM02 vs BM04 vs BM08 linearity check (across the 14 models having all 3)
    #    Primary check uses SSP2-4.5-warmed 2stage_MeanAnt_med; presday_ref kept for reference.
    mods_all3 = [m for m in ifl.LARMIP2_MODELS if all(m in r and len(r[m]) == 5 for r in (rfs_02, rfs_04, rfs_08))]
    c_cesm_o = s["cesm2_ocean"]
    dTF_c_2050 = {
        1: float(np.mean([c_cesm_o["sectors"][k]["dTF_K"]["mean"] for k in ("DML_shelf__300_600", "Amery_EAISW_shelf__300_600", "Wilkes_Aur_shelf__300_600")])),
        2: c_cesm_o["sectors"]["Ross_shelf__300_600"]["dTF_K"]["mean"],
        3: c_cesm_o["sectors"]["Amundsen_shelf__400_700"]["dTF_K"]["mean"],
        4: c_cesm_o["sectors"]["Weddell_shelf__400_700"]["dTF_K"]["mean"],
        5: c_cesm_o["sectors"]["AP_Bell_shelf__400_700"]["dTF_K"]["mean"],
    }
    ramp35 = np.clip((np.arange(2035, 2070) - 2035.0) / 15.0, 0.0, 1.0)
    dTF_full_c = {r: np.concatenate([dTF_c_2050[r] * ramp35, np.full(ny - 35, dTF_c_2050[r])]) for r in range(1, 6)}
    dm_ma_pres = get_dm_2stage(dTF_full_c, "MeanAnt_med")
    dq_c_obs = float(s["cesm2_arise15"]["vars"]["clm.QICE"]["AIS_60_diff"]["mean"]) * (asa.AIS_SMB_OBS_GT / s["cesm2_arise15"]["vars"]["clm.QICE"]["AIS_60_ref"]["mean"])
    dsmb_c = -np.cumsum(np.concatenate([dq_c_obs * ramp35, np.full(ny - 35, dq_c_obs)])) / asa.GT_PER_MM
    for tag, rf in [("BM02", rfs_02), ("BM04", rfs_04), ("BM08", rfs_08)]:
        dyn = ifl.convolve_larmip2_delta(dm_ma_pres, rf, ny)
        v69 = [dyn[m][i69] + dsmb_c[i69] for m in mods_all3]
        v135 = [dyn[m][i135] + dsmb_c[i135] for m in mods_all3]
        out["bm_linearity_presday"][tag] = {
            "n_models": len(mods_all3),
            "2069_med_mm": round(float(np.median(v69)), 3), "2069_P_worse": round(float(np.mean(np.array(v69) > 0)), 3),
            "2135_med_mm": round(float(np.median(v135)), 3), "2135_P_worse": round(float(np.mean(np.array(v135) > 0)), 3),
        }

    # 3. Moore 2024 G6sulfur-like (-0.30 K Amundsen, -0.20 K others) with exact 2-stage MeanAnt_med & PIGL_med!
    #    (Evaluated both at present-day TF_eff and below on CESM2's warmed SSP2-4.5 ocean state.)
    dTF_m = {r: np.concatenate([(-0.30 if r == 3 else -0.20) * np.clip((np.arange(2035, 2070) - 2035.0) / 34.0, 0.0, 1.0),
                                np.full(ny - 35, -0.30 if r == 3 else -0.20)]) for r in range(1, 6)}
    for sub in ("MeanAnt_med", "PIGL_med", "hybrid"):
        dyn = ifl.convolve_larmip2_delta(get_dm_2stage(dTF_m, sub), rfs_08, ny)
        v69 = np.array([dyn[m][i69] + dsmb_c[i69] for m in ifl.LARMIP2_MODELS])
        v135 = np.array([dyn[m][i135] + dsmb_c[i135] for m in ifl.LARMIP2_MODELS])
        med_s = np.median(np.array([dyn[m] + dsmb_c for m in ifl.LARMIP2_MODELS]), axis=0)
        tx = next((int(years[k]) for k in range(10, ny) if np.all(med_s[k:] < 0)), None)
        out["extra_2stage_cases"][f"MooreG6sulfur_like_presday_2stage_{sub}"] = {
            "2069_med_mm": round(float(np.median(v69)), 3), "2069_P_worse": round(float(np.mean(v69 > 0)), 3),
            "2135_med_mm": round(float(np.median(v135)), 3), "2135_P_worse": round(float(np.mean(v135 > 0)), 3),
            "tx_sustained": tx,
        }

    # 4. Implied LARMIP-2 effective discharge-to-basal-melt ratio eta_b = cum_dyn_Gt / cum_dB_Gt (over 100 yr!)
    dm_step = {r: np.ones(101) for r in range(1, 6)}
    dyn_step = ifl.convolve_larmip2_delta(dm_step, rfs_08, 101)
    tot_A = sum(asa.LARMIP_SHELF_AREA_KM2.values()) * 1e6
    cum_B_Gt_100 = 1.0 * tot_A * ifl.RHO_I * 100.0 / 1e12  # Gt melted in 100 yr for +1 m/yr uniform
    etas = [float(dyn_step[m][100]) * asa.GT_PER_MM / cum_B_Gt_100 for m in ifl.LARMIP2_MODELS]
    med_eta = float(np.median(etas))
    dB_per_beta = tot_A * ifl.RHO_I / 1e12  # 1432.08 Gt/yr/K per (m/yr/K)
    out["implied_eta_b_100yr"] = {
        "cum_B_Gt_100yr_for_1myr": round(cum_B_Gt_100, 1),
        "p05_p17_p50_p83_p95": [round(float(x), 4) for x in np.percentile(etas, [5, 16.7, 50, 83.3, 95])],
        "min_model": (min(zip(etas, ifl.LARMIP2_MODELS))[1], round(min(etas), 4)),
        "max_model": (max(zip(etas, ifl.LARMIP2_MODELS))[1], round(max(etas), 4)),
        # Implied chi_crit for uniform cooling under 2stage MeanAnt_med (dB/dTF=3863 Gt/yr/K), PIGL_med (12792),
        # and uniform linear beta=7, 11.5, 16 m/yr/K vs dS/dTa=132 Gt/yr/K:
        "implied_uniform_chi_crit_MeanAnt_p50": round(132.0 / (3862.9 * med_eta), 3),
        "implied_uniform_chi_crit_PIGL_p50": round(132.0 / (12791.7 * med_eta), 3),
        "implied_uniform_chi_crit_MeanAnt_p83": round(132.0 / (3862.9 * float(np.percentile(etas, 83.3))), 3),
        "implied_uniform_chi_crit_MeanAnt_p95": round(132.0 / (3862.9 * float(np.percentile(etas, 95))), 3),
        "implied_uniform_chi_crit_linear70_p50": round(132.0 / (7.0 * dB_per_beta * med_eta), 3),
        "implied_uniform_chi_crit_linear115_p50": round(132.0 / (11.5 * dB_per_beta * med_eta), 3),
        "implied_uniform_chi_crit_linear160_p50": round(132.0 / (16.0 * dB_per_beta * med_eta), 3),
    }

    # 4b. Sector-level basal-melt sensitivities dm/dTF [m/yr/K] and dB/dTF [Gt/yr/K]
    tot_A_km2 = sum(asa.LARMIP_SHELF_AREA_KM2.values())
    for law in ("MeanAnt_p05", "MeanAnt_med", "MeanAnt_p95", "PIGL_p05", "PIGL_med", "PIGL_p95", "hybrid"):
        sec_info = {}
        aw_dm, tot_dB = 0.0, 0.0
        for r in range(1, 6):
            rname, B0_r, _, _ = asa.LARMIP_AREA_FRAC_B[r]
            A_km2 = asa.LARMIP_SHELF_AREA_KM2[r]
            m0_r = B0_r * 1e12 / (ifl.RHO_I * A_km2 * 1e6)
            g0 = ifl.GAMMA0_ISMIP6["nonlocal_PIGL_med"] if (law == "hybrid" and r == 3) else (
                ifl.GAMMA0_ISMIP6["nonlocal_MeanAnt_med"] if law == "hybrid" else ifl.GAMMA0_ISMIP6[f"nonlocal_{law}"]
            )
            tf_eff = math.sqrt(m0_r / (g0 * ifl.QUAD_PREFAC))
            dmdtf = 2.0 * g0 * ifl.QUAD_PREFAC * tf_eff
            dBdtf = dmdtf * ifl.RHO_I * A_km2 * 1e6 / 1e12
            aw_dm += dmdtf * (A_km2 / tot_A_km2)
            tot_dB += dBdtf
            sec_info[f"R{r}_{rname}"] = {
                "m0_m_yr": round(m0_r, 3), "TF_eff_K": round(tf_eff, 3),
                "dm_dTF_m_yr_K": round(dmdtf, 3), "dB_dTF_Gt_yr_K": round(dBdtf, 1),
            }
        sec_info["area_weighted_dm_dTF_m_yr_K"] = round(aw_dm, 3)
        sec_info["total_dB_dTF_Gt_yr_K"] = round(tot_dB, 1)
        out["sector_melt_sensitivities"][f"2stage_{law}"] = sec_info

    # 4c. Break-even uniform linear sensitivity beta_crit, sector dynamic decomposition, & zero-floor linear check
    def interp_ts_ens(ts_dict, key):
        yrs_raw = np.array(ts_dict[key]["years"], dtype=float)
        mu_raw = np.array([np.nan if v is None else float(v) for v in ts_dict[key]["mean"]])
        ok = np.isfinite(mu_raw)
        ys, ms = yrs_raw[ok], mu_raw[ok]
        if ys[0] > 2036.0:
            ys = np.concatenate([[2035.0], ys]); ms = np.concatenate([[0.0], ms])
        return np.interp(np.arange(2035, 2070, dtype=float), ys, ms)

    sec_map_all = {
        1: ["DML_shelf__300_600", "Amery_EAISW_shelf__300_600", "Wilkes_Aur_shelf__300_600"],
        2: ["Ross_shelf__300_600"],
        3: ["Amundsen_shelf__400_700"],
        4: ["Weddell_shelf__400_700"],
        5: ["AP_Bell_shelf__400_700"],
    }
    uk = s["ukesm1"]
    uo = uk["ocean3d"]["sectors"]
    ramp_uk = np.clip((np.arange(2035, 2070) - 2035.0) / 15.0, 0.0, 1.0)
    dPE_uk_raw = np.array([0.0 if v is None else float(v) for v in uk["annual_ts"]["dP_minus_E"]["mean"]])
    ref_PE_uk = uk["vars"]["P_minus_E.AIS_60_land"]["ref"]["mean"]
    dPE_uk_norm = dPE_uk_raw * (asa.AIS_SMB_OBS_GT / ref_PE_uk)
    dSNM_uk = uk["vars"]["snm.AIS_60_land"]["diff"]["mean"]
    scenario_forcings = {
        "CESM2_ARISE15_obsNorm": (
            {r: np.mean([interp_ts_ens(s["cesm2_ocean"]["annual_ts"], k) for k in ks], axis=0) for r, ks in sec_map_all.items()},
            np.array([0.0 if v is None else float(v) for v in s["cesm2_arise15"]["annual_ts"]["dQICE_60_Gt"]["mean"]])
            * (asa.AIS_SMB_OBS_GT / s["cesm2_arise15"]["vars"]["clm.QICE"]["AIS_60_ref"]["mean"]),
        ),
        "CESM2_LOWER05_obsNorm": (
            {r: np.mean([interp_ts_ens(s["cesm2_lower05_ocean"]["annual_ts"], k) for k in ks], axis=0) for r, ks in sec_map_all.items()},
            np.array([0.0 if v is None else float(v) for v in s["cesm2_lower05"]["annual_ts"]["dQICE_60_Gt"]["mean"]])
            * (asa.AIS_SMB_OBS_GT / s["cesm2_lower05"]["vars"]["clm.QICE"]["AIS_60_ref"]["mean"]),
        ),
        "UKESM1_ARISE15_obsNorm": (
            {r: float(np.mean([uo[k]["dTF_K"]["mean"] for k in ks])) * ramp_uk for r, ks in sec_map_all.items()},
            dPE_uk_norm,
        ),
        "UKESM1_ARISE15_obsNorm_rf35": (
            {r: float(np.mean([uo[k]["dTF_K"]["mean"] for k in ks])) * ramp_uk for r, ks in sec_map_all.items()},
            dPE_uk_norm - 0.35 * dSNM_uk * ramp_uk * (asa.AIS_SMB_OBS_GT / ref_PE_uk),
        ),
        "UKESM1_ARISE15_obsNorm_rf100": (
            {r: float(np.mean([uo[k]["dTF_K"]["mean"] for k in ks])) * ramp_uk for r, ks in sec_map_all.items()},
            dPE_uk_norm - 1.00 * dSNM_uk * ramp_uk * (asa.AIS_SMB_OBS_GT / ref_PE_uk),
        ),
    }
    for sc_key, (dTF35, dSMB35) in scenario_forcings.items():
        dTF_full = {r: np.concatenate([dTF35[r], np.full(ny - 35, float(np.mean(dTF35[r][-10:])))]) for r in range(1, 6)}
        dSMB_full = np.concatenate([dSMB35, np.full(ny - 35, float(np.mean(dSMB35[-10:])))])
        dSLE_smb = -np.cumsum(dSMB_full) / asa.GT_PER_MM
        dyn1 = ifl.convolve_larmip2_delta(dTF_full, rfs_08, ny)
        med_dyn1_69 = float(np.median([dyn1[m][i69] for m in ifl.LARMIP2_MODELS]))
        med_dyn1_135 = float(np.median([dyn1[m][i135] for m in ifl.LARMIP2_MODELS]))
        out["breakeven_linear_beta"][sc_key] = {
            "dSLE_smb_2069_mm": round(float(dSLE_smb[i69]), 3),
            "dSLE_smb_2135_mm": round(float(dSLE_smb[i135]), 3),
            "dSLE_dyn_per_unit_beta_2069_mm": round(med_dyn1_69, 4),
            "dSLE_dyn_per_unit_beta_2135_mm": round(med_dyn1_135, 4),
            "beta_crit_2069_m_yr_K": round(-float(dSLE_smb[i69]) / med_dyn1_69, 2) if med_dyn1_69 < 0 else None,
            "beta_crit_2135_m_yr_K": round(-float(dSLE_smb[i135]) / med_dyn1_135, 2) if med_dyn1_135 < 0 else None,
        }
        if sc_key in ("CESM2_ARISE15_obsNorm", "CESM2_LOWER05_obsNorm", "UKESM1_ARISE15_obsNorm"):
            sec_dec = {}
            for r in range(1, 6):
                rname, B0_r, _, _ = asa.LARMIP_AREA_FRAC_B[r]
                m0_r = B0_r * 1e12 / (ifl.RHO_I * asa.LARMIP_SHELF_AREA_KM2[r] * 1e6)
                dm_only = {rr: (dTF_full[r] if rr == r else np.zeros(ny)) for rr in range(1, 6)}
                du = ifl.convolve_larmip2_delta(dm_only, rfs_08, ny)
                med_u135 = float(np.median([du[m][i135] for m in ifl.LARMIP2_MODELS]))
                dtf_tail = float(dTF_full[r][-1])
                sec_dec[f"R{r}_{rname}"] = {
                    "dTF_2060_2069_K": round(dtf_tail, 4),
                    "m0_m_yr": round(m0_r, 3),
                    "dm_lin7_m_yr": round(7.0 * dtf_tail, 3),
                    "dm_lin16_m_yr": round(16.0 * dtf_tail, 3),
                    "dSLE_dyn_2135_per_beta_mm": round(med_u135, 4),
                    "dSLE_dyn_2135_lin115_mm": round(11.5 * med_u135, 2),
                    "share_of_total_lin_dyn": round(med_u135 / med_dyn1_135, 3) if abs(med_dyn1_135) > 1e-9 else None,
                }
            out["sector_dynamic_decomposition_2135"][sc_key] = sec_dec
            cl_res = {}
            for beta in (7.0, 11.5, 16.0):
                dm_cl = get_dm_law(dTF_full, f"linear_{beta}", clamp_zero=True)
                dcl = ifl.convolve_larmip2_delta(dm_cl, rfs_08, ny)
                v69 = np.array([dcl[m][i69] + dSLE_smb[i69] for m in ifl.LARMIP2_MODELS])
                v135 = np.array([dcl[m][i135] + dSLE_smb[i135] for m in ifl.LARMIP2_MODELS])
                cl_res[f"linear_{beta}_clamp0"] = {
                    "2069_med_mm": round(float(np.median(v69)), 3), "2069_n_worse": int(np.sum(v69 > 0)),
                    "2135_med_mm": round(float(np.median(v135)), 3), "2135_n_worse": int(np.sum(v135 > 0)),
                }
            out["linear_zero_floor_check"][sc_key] = cl_res

    # 4e. Cavity-differentiated linear (1.5 Ross/Weddell, 5 EAIS, 10 Pen., 14 Amundsen m/yr/K)
    #     and 1-stage obs_TF0 MeanAnt_med (1.80-14.42 m/yr/K) across all 3 scenarios
    beta_cav = {1: 5.0, 2: 1.5, 3: 14.0, 4: 1.5, 5: 10.0}
    for sc_key in ("CESM2_ARISE15_obsNorm", "CESM2_LOWER05_obsNorm", "UKESM1_ARISE15_obsNorm"):
        dTF35, dSMB35 = scenario_forcings[sc_key]
        dTF_full = {r: np.concatenate([dTF35[r], np.full(ny - 35, float(np.mean(dTF35[r][-10:])))]) for r in range(1, 6)}
        dSMB_full = np.concatenate([dSMB35, np.full(ny - 35, float(np.mean(dSMB35[-10:])))])
        dSLE_smb = -np.cumsum(dSMB_full) / asa.GT_PER_MM
        dm_cav = {r: beta_cav[r] * dTF_full[r] for r in range(1, 6)}
        dm_obs = {}
        for r in range(1, 6):
            tf0 = asa.LARMIP_AREA_FRAC_B[r][2]
            g0 = ifl.GAMMA0_ISMIP6["nonlocal_MeanAnt_med"]
            dm_obs[r] = ifl.quadratic_melt_rate(tf0 + dTF_full[r], g0) - ifl.quadratic_melt_rate(tf0, g0)
        sc_out = {}
        for lbl, dm_use in (("cavity_diff_linear", dm_cav), ("1stage_obsTF0_MeanAnt_med", dm_obs)):
            du = ifl.convolve_larmip2_delta(dm_use, rfs_08, ny)
            v69 = np.array([du[m][i69] + dSLE_smb[i69] for m in ifl.LARMIP2_MODELS])
            v135 = np.array([du[m][i135] + dSLE_smb[i135] for m in ifl.LARMIP2_MODELS])
            sc_out[lbl] = {
                "2069_med_mm": round(float(np.median(v69)), 3), "2069_n_worse": int(np.sum(v69 > 0)),
                "2135_med_mm": round(float(np.median(v135)), 3), "2135_n_worse": int(np.sum(v135 > 0)),
            }
        out["cavity_differentiated_check"][sc_key] = sc_out

    # 4f. UKESM1 year-by-year ocean interpolation with 2060-2069 sustained tail (matching CESM2 treatment)
    #     Includes BOTH primary SSP2-4.5-state (2015-2024 anchored) quadratic laws AND uniform linear / presday ref
    uo_full = json.load(open(os.path.join(DATA, "ukesm1_ocn3d.json")))["experiments"]
    uh_full = json.load(open(uh_path))["experiments"]["ssp245"] if os.path.exists(uh_path) else None
    omems = sorted(set(uo_full["arise-sai-1p5"]) & set(uo_full["ssp245"]))
    bd_uk = {"300_600": 450.0, "400_700": 550.0}
    dTF_uk_yr, dTF_uk_ref_yr = {}, {}
    for r, keys in sec_map_all.items():
        yrs_u = sorted(int(y) for y in uo_full["arise-sai-1p5"][omems[0]]["thetao"])
        df_ts, sp_ts = [], []
        for y in yrs_u:
            sy = str(y)
            va = [float(np.mean([uo_full["arise-sai-1p5"][m]["thetao"][sy][k] - ifl.t_freeze_millero(uo_full["arise-sai-1p5"][m]["so"][sy][k], bd_uk[k.split("__")[-1]]) for k in keys])) for m in omems]
            vs = [float(np.mean([uo_full["ssp245"][m]["thetao"][sy][k] - ifl.t_freeze_millero(uo_full["ssp245"][m]["so"][sy][k], bd_uk[k.split("__")[-1]]) for k in keys])) for m in omems]
            df_ts.append(float(np.mean(va) - np.mean(vs)))
            sp_ts.append(float(np.mean(vs)))
        y_g = np.concatenate([[2035.0], np.array(yrs_u, dtype=float)])
        v_g = np.concatenate([[0.0], np.array(df_ts)])
        d35_u = np.interp(np.arange(2035, 2070, dtype=float), y_g, v_g)
        dTF_uk_yr[r] = np.concatenate([d35_u, np.full(ny - 35, float(np.mean(d35_u[-10:])))])
        if uh_full is not None:
            tf_hu = float(np.mean([
                float(np.mean([uh_full[m]["thetao"][sy][k] - ifl.t_freeze_millero(uh_full[m]["so"][sy][k], bd_uk[k.split("__")[-1]])
                               for sy in uh_full[m]["thetao"] for k in keys]))
                for m in omems if m in uh_full
            ]))
            r_y = np.concatenate([[2019.5], np.array(yrs_u, dtype=float)])
            r_v = np.concatenate([[0.0], np.array(sp_ts) - tf_hu])
            r35_u = np.interp(np.arange(2035, 2070, dtype=float), r_y, r_v)
            dTF_uk_ref_yr[r] = np.concatenate([r35_u, np.full(ny - 35, float(np.mean(r35_u[-10:])))])
    dSMB_uk_f = np.concatenate([dPE_uk_norm, np.full(ny - 35, float(np.mean(dPE_uk_norm[-10:])))])
    dSLE_uk_smb = -np.cumsum(dSMB_uk_f) / asa.GT_PER_MM
    for law in ("MeanAnt_med", "MeanAnt_p95", "PIGL_med", "hybrid"):
        if dTF_uk_ref_yr:
            du_h = ifl.convolve_larmip2_delta(get_dm_law(dTF_uk_yr, law, dTF_ref_full=dTF_uk_ref_yr), rfs_08, ny)
            v69_h = np.array([du_h[m][i69] + dSLE_uk_smb[i69] for m in ifl.LARMIP2_MODELS])
            v135_h = np.array([du_h[m][i135] + dSLE_uk_smb[i135] for m in ifl.LARMIP2_MODELS])
            out["ukesm1_yearbyyear_tail_check"][f"hist_{law}"] = {
                "2069_med_mm": round(float(np.median(v69_h)), 3), "2069_n_worse": int(np.sum(v69_h > 0)),
                "2135_med_mm": round(float(np.median(v135_h)), 3), "2135_n_worse": int(np.sum(v135_h > 0)),
            }
    for law in ("MeanAnt_med", "PIGL_med", "linear_7.0", "linear_11.5", "linear_16.0"):
        du = ifl.convolve_larmip2_delta(get_dm_law(dTF_uk_yr, law), rfs_08, ny)
        v69 = np.array([du[m][i69] + dSLE_uk_smb[i69] for m in ifl.LARMIP2_MODELS])
        v135 = np.array([du[m][i135] + dSLE_uk_smb[i135] for m in ifl.LARMIP2_MODELS])
        lbl_out = f"presday_{law}" if not law.startswith("linear_") else law
        out["ukesm1_yearbyyear_tail_check"][lbl_out] = {
            "2069_med_mm": round(float(np.median(v69)), 3), "2069_n_worse": int(np.sum(v69 > 0)),
            "2135_med_mm": round(float(np.median(v135)), 3), "2135_n_worse": int(np.sum(v135 > 0)),
        }

    # 4g. BM02/BM04/BM08 linearity under uniform linear beta=11.5 (CESM2 ARISE-1.5)
    dTF_c35, dQ_c35 = scenario_forcings["CESM2_ARISE15_obsNorm"]
    dTF_cf = {r: np.concatenate([dTF_c35[r], np.full(ny - 35, float(np.mean(dTF_c35[r][-10:])))]) for r in range(1, 6)}
    dsmb_cf = -np.cumsum(np.concatenate([dQ_c35, np.full(ny - 35, float(np.mean(dQ_c35[-10:])))])) / asa.GT_PER_MM
    dm_c115 = get_dm_law(dTF_cf, "linear_11.5")
    for tag, rf in (("BM02", rfs_02), ("BM04", rfs_04), ("BM08", rfs_08)):
        dl_bm = ifl.convolve_larmip2_delta(dm_c115, rf, ny)
        v69 = [dl_bm[m][i69] + dsmb_cf[i69] for m in mods_all3]
        v135 = [dl_bm[m][i135] + dsmb_cf[i135] for m in mods_all3]
        out["bm_linearity_linear115"][tag] = {
            "n_models": len(mods_all3),
            "2069_med_mm": round(float(np.median(v69)), 3), "2069_P_worse": round(float(np.mean(np.array(v69) > 0)), 3),
            "2135_med_mm": round(float(np.median(v135)), 3), "2135_P_worse": round(float(np.mean(np.array(v135) > 0)), 3),
        }

    # 4d. Historical-baseline-referenced (2015-2024) two-stage quadratic primary runs & diagnostics in CESM2
    dr_o = json.load(open(os.path.join(DATA, "cesm2_ocn3d_CESM2-WACCM-SSP245.json")))["members"]
    bd_o = {"300_600": 450.0, "400_700": 550.0}
    scenario_ref_full = {}
    scenario_diff_full = {}
    for exp_sai, sc_key in (("ARISE-SAI-1.5", "CESM2_ARISE15_obsNorm"), ("LOWER-0.5", "CESM2_LOWER05_obsNorm")):
        da_o = json.load(open(os.path.join(DATA, f"cesm2_ocn3d_{exp_sai}.json")))["members"]
        mems_o = sorted(set(dr_o) & set(da_o))
        dTF_ref_35, dTF_sai_35, dTF_diff_35, ssp_warm_60s = {}, {}, {}, {}
        for r, keys in sec_map_all.items():
            def ens_tf_yr(d_obj, yr):
                sy = str(yr)
                vs_m = []
                for m in mems_o:
                    if sy in d_obj[m]["TEMP"]:
                        vs_m.append(float(np.mean([
                            d_obj[m]["TEMP"][sy][k] - ifl.t_freeze_millero(asa._s_psu(d_obj[m]["SALT"][sy][k]), bd_o[k.split("__")[-1]])
                            for k in keys
                        ])))
                return float(np.mean(vs_m)) if vs_m else np.nan
            tf_hist = float(np.mean([ens_tf_yr(dr_o, y) for y in range(2015, 2025) if np.isfinite(ens_tf_yr(dr_o, y))]))
            ryrs = [y for y in range(2015, 2070) if np.isfinite(ens_tf_yr(dr_o, y))]
            rvals = [ens_tf_yr(dr_o, y) - tf_hist for y in ryrs]
            dTF_ref_35[r] = np.interp(np.arange(2035, 2070, dtype=float), ryrs, rvals)
            syrs = [y for y in range(2035, 2070) if np.isfinite(ens_tf_yr(da_o, y)) and np.isfinite(ens_tf_yr(dr_o, y))]
            diffs = [ens_tf_yr(da_o, y) - ens_tf_yr(dr_o, y) for y in syrs]
            if syrs[0] > 2036:
                syrs = [2035] + syrs; diffs = [0.0] + diffs
            dTF_diff_35[r] = np.interp(np.arange(2035, 2070, dtype=float), syrs, diffs)
            dTF_sai_35[r] = dTF_ref_35[r] + dTF_diff_35[r]
            ssp_warm_60s[f"R{r}_{ifl.LARMIP2_REGIONS[r]}"] = round(float(np.mean(dTF_ref_35[r][-10:])), 3)
        scenario_ref_full[sc_key] = {r: np.concatenate([dTF_ref_35[r], np.full(ny - 35, float(np.mean(dTF_ref_35[r][-10:])))]) for r in range(1, 6)}
        scenario_diff_full[sc_key] = {r: np.concatenate([dTF_diff_35[r], np.full(ny - 35, float(np.mean(dTF_diff_35[r][-10:])))]) for r in range(1, 6)}
        _, dSMB35 = scenario_forcings[sc_key]
        dSMB_full = np.concatenate([dSMB35, np.full(ny - 35, float(np.mean(dSMB35[-10:])))])
        dSLE_smb = -np.cumsum(dSMB_full) / asa.GT_PER_MM
        hist_cases = {"ssp245_warming_2060_2069_vs_2015_2024_K": ssp_warm_60s}
        for sub in ("MeanAnt_med", "MeanAnt_p95", "PIGL_med", "hybrid"):
            dm_h = {}
            for r in range(1, 6):
                _, B0_r, _, _ = asa.LARMIP_AREA_FRAC_B[r]
                m0_r = B0_r * 1e12 / (ifl.RHO_I * asa.LARMIP_SHELF_AREA_KM2[r] * 1e6)
                g0 = ifl.GAMMA0_ISMIP6["nonlocal_PIGL_med"] if (sub == "hybrid" and r == 3) else (
                    ifl.GAMMA0_ISMIP6["nonlocal_MeanAnt_med"] if sub == "hybrid" else ifl.GAMMA0_ISMIP6[f"nonlocal_{sub}"]
                )
                tf_eff = math.sqrt(m0_r / (g0 * ifl.QUAD_PREFAC))
                ref_f = scenario_ref_full[sc_key][r]
                sai_f = ref_f + scenario_diff_full[sc_key][r]
                dm_h[r] = ifl.quadratic_melt_rate(tf_eff + sai_f, g0) - ifl.quadratic_melt_rate(tf_eff + ref_f, g0)
            dyn_h = ifl.convolve_larmip2_delta(dm_h, rfs_08, ny)
            mat_h = np.array([dyn_h[m] + dSLE_smb for m in ifl.LARMIP2_MODELS])
            dmat_h = np.array([dyn_h[m] for m in ifl.LARMIP2_MODELS])
            med_h = np.median(mat_h, axis=0)
            tx_h = next((int(years[k]) for k in range(10, ny) if np.all(med_h[k:] < 0.0)), None)
            hist_cases[f"2stage_{sub}"] = {
                "2069_med_mm": round(float(np.median(mat_h[:, i69])), 3),
                "2069_n_worse": int(np.sum(mat_h[:, i69] > 0)),
                "2100_med_mm": round(float(np.median(mat_h[:, i100])), 3),
                "2135_med_mm": round(float(np.median(mat_h[:, i135])), 3),
                "2135_dyn_med_mm": round(float(np.median(dmat_h[:, i135])), 3),
                "2135_p05_p17_p50_p83_p95": [round(float(x), 3) for x in np.percentile(mat_h[:, i135], [5, 16.7, 50, 83.3, 95])],
                "2135_n_worse": int(np.sum(mat_h[:, i135] > 0)),
                "tx_sustained": tx_h,
            }
        out["cesm2_hist_baseline_2stage"][sc_key] = hist_cases

        # Historical-baseline window sensitivity (2015-2024 vs 2015-2025 vs 2015-2034)
        bw_out = {}
        for wlbl, y_end in (("2015_2024", 2024), ("2015_2025", 2025), ("2015_2034", 2034)):
            ref_w = {}
            for r, keys in sec_map_all.items():
                def ens_tf_w(yr):
                    sy = str(yr)
                    vs_m = [float(np.mean([dr_o[m]["TEMP"][sy][k] - ifl.t_freeze_millero(asa._s_psu(dr_o[m]["SALT"][sy][k]), bd_o[k.split("__")[-1]]) for k in keys]))
                            for m in mems_o if sy in dr_o[m]["TEMP"]]
                    return float(np.mean(vs_m)) if vs_m else np.nan
                tf_hw = float(np.mean([ens_tf_w(y) for y in range(2015, y_end + 1) if np.isfinite(ens_tf_w(y))]))
                ry_w = [y for y in range(2015, 2070) if np.isfinite(ens_tf_w(y))]
                r35_w = np.interp(np.arange(2035, 2070, dtype=float), ry_w, [ens_tf_w(y) - tf_hw for y in ry_w])
                ref_w[r] = np.concatenate([r35_w, np.full(ny - 35, float(np.mean(r35_w[-10:])))])
            bw_out[wlbl] = {}
            for sub in ("MeanAnt_med", "MeanAnt_p95", "PIGL_med", "hybrid"):
                dm_w = get_dm_law(scenario_diff_full[sc_key], sub, dTF_ref_full=ref_w)
                du_w = ifl.convolve_larmip2_delta(dm_w, rfs_08, ny)
                a135_w = np.array([du_w[m][i135] + dSLE_smb[i135] for m in ifl.LARMIP2_MODELS])
                bw_out[wlbl][sub] = {"2135_med_mm": round(float(np.median(a135_w)), 3), "2135_n_worse": int(np.sum(a135_w > 0))}
        out["cesm2_baseline_window_sensitivity"][sc_key] = bw_out

    # Primary BM02/BM04/BM08 linearity check under SSP2-4.5-state 2stage_MeanAnt_med (CESM2 ARISE-1.5)
    dm_bm_primary = get_dm_law(scenario_diff_full["CESM2_ARISE15_obsNorm"], "MeanAnt_med",
                               dTF_ref_full=scenario_ref_full["CESM2_ARISE15_obsNorm"])
    for tag, rf in (("BM02", rfs_02), ("BM04", rfs_04), ("BM08", rfs_08)):
        dyn_p = ifl.convolve_larmip2_delta(dm_bm_primary, rf, ny)
        v69 = [dyn_p[m][i69] + dsmb_cf[i69] for m in mods_all3]
        v135 = [dyn_p[m][i135] + dsmb_cf[i135] for m in mods_all3]
        out["bm_linearity"][tag] = {
            "n_models": len(mods_all3),
            "2069_med_mm": round(float(np.median(v69)), 3), "2069_P_worse": round(float(np.mean(np.array(v69) > 0)), 3),
            "2135_med_mm": round(float(np.median(v135)), 3), "2135_P_worse": round(float(np.mean(np.array(v135) > 0)), 3),
        }

    # 4d-ii. Historical-baseline-referenced (2015-2024) two-stage quadratic primary run in UKESM1 (real S3 data!)
    if os.path.exists(uh_path):
        uh_o = json.load(open(uh_path))["experiments"]["ssp245"]
        uo_o = json.load(open(os.path.join(DATA, "ukesm1_ocn3d.json")))["experiments"]
        umems_h = sorted(set(uh_o) & set(uo_o["ssp245"]) & set(uo_o["arise-sai-1p5"]))
        dTF_u_ref_f, dTF_u_sai_f, dTF_u_diff_f, u_warm_50s, u_warm_60s = {}, {}, {}, {}, {}
        for r, keys in sec_map_all.items():
            w50s, w60s, diffs_u = [], [], []
            for m in umems_h:
                tf_h = float(np.mean([uh_o[m]["thetao"][y][k] - ifl.t_freeze_millero(uh_o[m]["so"][y][k], bd_o[k.split("__")[-1]]) for y in uh_o[m]["thetao"] for k in keys]))
                tf_50 = float(np.mean([uo_o["ssp245"][m]["thetao"][y][k] - ifl.t_freeze_millero(uo_o["ssp245"][m]["so"][y][k], bd_o[k.split("__")[-1]]) for y in uo_o["ssp245"][m]["thetao"] for k in keys]))
                tf_60 = float(np.mean([uo_o["ssp245"][m]["thetao"][y][k] - ifl.t_freeze_millero(uo_o["ssp245"][m]["so"][y][k], bd_o[k.split("__")[-1]]) for y in uo_o["ssp245"][m]["thetao"] if int(y) >= 2060 for k in keys]))
                tf_a50 = float(np.mean([uo_o["arise-sai-1p5"][m]["thetao"][y][k] - ifl.t_freeze_millero(uo_o["arise-sai-1p5"][m]["so"][y][k], bd_o[k.split("__")[-1]]) for y in uo_o["arise-sai-1p5"][m]["thetao"] for k in keys]))
                w50s.append(tf_50 - tf_h); w60s.append(tf_60 - tf_h); diffs_u.append(tf_a50 - tf_50)
            u_warm_50s[f"R{r}_{ifl.LARMIP2_REGIONS[r]}"] = round(float(np.mean(w50s)), 3)
            u_warm_60s[f"R{r}_{ifl.LARMIP2_REGIONS[r]}"] = round(float(np.mean(w60s)), 3)
            ref_35 = float(np.mean(w50s)) * np.clip((np.arange(2035, 2070) - 2019.5) / (2059.5 - 2019.5), 0.0, 1.0)
            diff_35 = float(np.mean(diffs_u)) * ramp_uk
            dTF_u_ref_f[r] = np.concatenate([ref_35, np.full(ny - 35, float(np.mean(ref_35[-10:])))])
            dTF_u_diff_f[r] = np.concatenate([diff_35, np.full(ny - 35, diff_35[-1])])
            dTF_u_sai_f[r] = dTF_u_ref_f[r] + dTF_u_diff_f[r]
        scenario_ref_full["UKESM1_ARISE15_obsNorm"] = dTF_u_ref_f
        scenario_diff_full["UKESM1_ARISE15_obsNorm"] = dTF_u_diff_f
        dSMB_u_f = np.concatenate([dPE_uk_norm, np.full(ny - 35, float(np.mean(dPE_uk_norm[-10:])))])
        dSLE_u_smb = -np.cumsum(dSMB_u_f) / asa.GT_PER_MM
        uk_hist_cases = {
            "n_members": len(umems_h),
            "ssp245_warming_2050_2069_vs_2015_2024_K": u_warm_50s,
            "ssp245_warming_2060_2069_vs_2015_2024_K": u_warm_60s,
        }
        for sub in ("MeanAnt_med", "MeanAnt_p95", "PIGL_med", "hybrid"):
            dm_h = {}
            for r in range(1, 6):
                _, B0_r, _, _ = asa.LARMIP_AREA_FRAC_B[r]
                m0_r = B0_r * 1e12 / (ifl.RHO_I * asa.LARMIP_SHELF_AREA_KM2[r] * 1e6)
                g0 = ifl.GAMMA0_ISMIP6["nonlocal_PIGL_med"] if (sub == "hybrid" and r == 3) else (
                    ifl.GAMMA0_ISMIP6["nonlocal_MeanAnt_med"] if sub == "hybrid" else ifl.GAMMA0_ISMIP6[f"nonlocal_{sub}"]
                )
                tf_eff = math.sqrt(m0_r / (g0 * ifl.QUAD_PREFAC))
                dm_h[r] = ifl.quadratic_melt_rate(tf_eff + dTF_u_sai_f[r], g0) - ifl.quadratic_melt_rate(tf_eff + dTF_u_ref_f[r], g0)
            dyn_h = ifl.convolve_larmip2_delta(dm_h, rfs_08, ny)
            mat_h = np.array([dyn_h[m] + dSLE_u_smb for m in ifl.LARMIP2_MODELS])
            dmat_h = np.array([dyn_h[m] for m in ifl.LARMIP2_MODELS])
            med_h = np.median(mat_h, axis=0)
            tx_h = next((int(years[k]) for k in range(10, ny) if np.all(med_h[k:] < 0.0)), None)
            uk_hist_cases[f"2stage_{sub}"] = {
                "2069_med_mm": round(float(np.median(mat_h[:, i69])), 3),
                "2069_n_worse": int(np.sum(mat_h[:, i69] > 0)),
                "2100_med_mm": round(float(np.median(mat_h[:, i100])), 3),
                "2135_med_mm": round(float(np.median(mat_h[:, i135])), 3),
                "2135_dyn_med_mm": round(float(np.median(dmat_h[:, i135])), 3),
                "2135_p05_p17_p50_p83_p95": [round(float(x), 3) for x in np.percentile(mat_h[:, i135], [5, 16.7, 50, 83.3, 95])],
                "2135_n_worse": int(np.sum(mat_h[:, i135] > 0)),
                "tx_sustained": tx_h,
            }
        out["ukesm1_hist_baseline_2stage"] = uk_hist_cases

    # Moore 2024 G6sulfur-like (-0.30 K Amundsen, -0.20 K others) evaluated on CESM2 SSP2-4.5 warmed ocean state
    for sub in ("MeanAnt_med", "PIGL_med", "hybrid"):
        dyn_mh = ifl.convolve_larmip2_delta(
            get_dm_2stage(dTF_m, sub, dTF_ref_full=scenario_ref_full["CESM2_ARISE15_obsNorm"]), rfs_08, ny
        )
        v69 = np.array([dyn_mh[m][i69] + dsmb_c[i69] for m in ifl.LARMIP2_MODELS])
        v135 = np.array([dyn_mh[m][i135] + dsmb_c[i135] for m in ifl.LARMIP2_MODELS])
        med_s = np.median(np.array([dyn_mh[m] + dsmb_c for m in ifl.LARMIP2_MODELS]), axis=0)
        tx = next((int(years[k]) for k in range(10, ny) if np.all(med_s[k:] < 0)), None)
        out["extra_2stage_cases"][f"MooreG6sulfur_like_2stage_{sub}"] = {
            "2069_med_mm": round(float(np.median(v69)), 3), "2069_P_worse": round(float(np.mean(v69 > 0)), 3),
            "2135_med_mm": round(float(np.median(v135)), 3), "2135_P_worse": round(float(np.mean(v135 > 0)), 3),
            "tx_sustained": tx,
        }

    # 4d-iii. Effective 2060-2069 secant sensitivities beta_eff = dm / dTF_SAI_minus_SSP on warmed SSP2-4.5 state
    #         AND 2135 sector dynamic decomposition for primary SSP2-4.5-state 2-stage quadratic laws!
    for sc_key in ("CESM2_ARISE15_obsNorm", "CESM2_LOWER05_obsNorm", "UKESM1_ARISE15_obsNorm"):
        if sc_key not in scenario_ref_full:
            continue
        ref_f_s = scenario_ref_full[sc_key]
        diff_f_s = scenario_diff_full[sc_key]
        eff_sc = {}
        dec_sc = {}
        for sub in ("MeanAnt_med", "MeanAnt_p95", "PIGL_med", "hybrid"):
            dm_all = get_dm_law(diff_f_s, sub, dTF_ref_full=ref_f_s)
            eff_sub = {}
            dec_sub = {}
            dyn_tot = ifl.convolve_larmip2_delta(dm_all, rfs_08, ny)
            tot_dyn135 = float(np.median([dyn_tot[m][i135] for m in ifl.LARMIP2_MODELS]))
            for r in range(1, 6):
                rname = ifl.LARMIP2_REGIONS[r]
                rn = f"R{r}_{rname}"
                dtf_w = float(ref_f_s[r][-1])
                dtf_d = float(diff_f_s[r][-1])
                dm_t = float(dm_all[r][-1])
                eff_sub[rn] = {
                    "dTF_ssp_warm_K": round(dtf_w, 4),
                    "dTF_sai_minus_ssp_K": round(dtf_d, 4),
                    "dm_2060_2069_m_yr": round(dm_t, 4),
                    "beta_eff_m_yr_K": round(dm_t / dtf_d, 3) if abs(dtf_d) > 1e-6 else None,
                }
                dm_one = {rr: (dm_all[r] if rr == r else np.zeros(ny)) for rr in range(1, 6)}
                du_one = ifl.convolve_larmip2_delta(dm_one, rfs_08, ny)
                med_one = float(np.median([du_one[m][i135] for m in ifl.LARMIP2_MODELS]))
                dec_sub[rn] = {
                    "dSLE_dyn_2135_mm": round(med_one, 3),
                    "share_of_total_dyn": round(med_one / tot_dyn135, 3) if abs(tot_dyn135) > 1e-6 else None,
                }
            dec_sub["total_dyn_2135_mm"] = round(tot_dyn135, 3)
            eff_sc[f"2stage_{sub}"] = eff_sub
            dec_sc[f"2stage_{sub}"] = dec_sub
        out["effective_2060_2069_sensitivities_ssp245_state"][sc_key] = eff_sc
        out["sector_dynamic_decomposition_2135_2stage_hist"][sc_key] = dec_sc
        # Record 1-stage obsTF0 with SSP2-4.5 warming too + warmed-baseline Weddell linear melt check
        dm_obs_h = {}
        for r in range(1, 6):
            tf0 = asa.LARMIP_AREA_FRAC_B[r][2]
            g0 = ifl.GAMMA0_ISMIP6["nonlocal_MeanAnt_med"]
            dm_obs_h[r] = ifl.quadratic_melt_rate(tf0 + ref_f_s[r] + diff_f_s[r], g0) - ifl.quadratic_melt_rate(tf0 + ref_f_s[r], g0)
        du_oh = ifl.convolve_larmip2_delta(dm_obs_h, rfs_08, ny)
        _, dSMB35_c = scenario_forcings[sc_key]
        dSLE_smb_c = -np.cumsum(np.concatenate([dSMB35_c, np.full(ny - 35, float(np.mean(dSMB35_c[-10:])))])) / asa.GT_PER_MM
        v69_oh = np.array([du_oh[m][i69] + dSLE_smb_c[i69] for m in ifl.LARMIP2_MODELS])
        v135_oh = np.array([du_oh[m][i135] + dSLE_smb_c[i135] for m in ifl.LARMIP2_MODELS])
        out["cavity_differentiated_check"][sc_key]["1stage_obsTF0_MeanAnt_med_ssp245_state"] = {
            "2069_med_mm": round(float(np.median(v69_oh)), 3), "2069_n_worse": int(np.sum(v69_oh > 0)),
            "2135_med_mm": round(float(np.median(v135_oh)), 3), "2135_n_worse": int(np.sum(v135_oh > 0)),
        }
        # Record actual warmed-state Weddell melt rates under uniform linear 7 and 16 m/yr/K
        m0_wed = asa.LARMIP_AREA_FRAC_B[4][1] * 1e12 / (ifl.RHO_I * asa.LARMIP_SHELF_AREA_KM2[4] * 1e6)
        w_wed = float(ref_f_s[4][-1])
        d_wed = float(diff_f_s[4][-1])
        out["linear_zero_floor_check"][sc_key]["warmed_ssp245_weddell_melt_m_yr"] = {
            "m0_presday": round(m0_wed, 3),
            "beta7_ssp245": round(m0_wed + 7.0 * w_wed, 3),
            "beta7_sai": round(m0_wed + 7.0 * (w_wed + d_wed), 3),
            "beta16_ssp245": round(m0_wed + 16.0 * w_wed, 3),
            "beta16_sai": round(m0_wed + 16.0 * (w_wed + d_wed), 3),
        }

    # 4h. Full probabilistic Monte Carlo comparison: LARMIP-2 U[7,16] (uniform & sector-independent)
    #     vs ISMIP6 MeanAnt log-normal gamma_0 (present-day & 2015-2024 historical-anchored)
    rng = np.random.default_rng(42)
    rng_quad = np.random.default_rng(43)
    N_MC = 5000
    mu_ln_ma = math.log(14500.0)
    sig_ln_ma = (math.log(21000.0) - math.log(9620.0)) / (2.0 * 1.6448536)
    mu_ln_pi = math.log(159000.0)
    sig_ln_pi_lo = (math.log(159000.0) - math.log(88000.0)) / 1.6448536
    sig_ln_pi_hi = (math.log(471000.0) - math.log(159000.0)) / 1.6448536
    # Precompute exact reversed LARMIP-2 RF weight matrices for vectorized N=5000 MC convolution
    n_im_mc = len(ifl.LARMIP2_MODELS)
    W69_mc = np.zeros((n_im_mc, 5, i69))
    W135_mc = np.zeros((n_im_mc, 5, i135))
    for ji_mc, mod_mc in enumerate(ifl.LARMIP2_MODELS):
        for r_mc in range(1, 6):
            rf_mc = rfs_08[mod_mc][r_mc]
            W69_mc[ji_mc, r_mc - 1, :] = rf_mc[np.arange(i69, 0, -1)] * 1000.0
            W135_mc[ji_mc, r_mc - 1, :] = rf_mc[np.arange(i135, 0, -1)] * 1000.0
    m0_vec_mc = np.array([
        asa.LARMIP_AREA_FRAC_B[r][1] * 1e12 / (ifl.RHO_I * asa.LARMIP_SHELF_AREA_KM2[r] * 1e6)
        for r in range(1, 6)
    ])

    def _pack_dist(arr69, arr135):
        a69, a135 = np.asarray(arr69), np.asarray(arr135)
        return {
            "2069_p05_p17_p50_p83_p95": [round(float(x), 3) for x in np.percentile(a69, [5, 16.7, 50, 83.3, 95])],
            "2069_P_worse": round(float(np.mean(a69 > 0)), 3),
            "2135_p05_p17_p50_p83_p95": [round(float(x), 3) for x in np.percentile(a135, [5, 16.7, 50, 83.3, 95])],
            "2135_P_worse": round(float(np.mean(a135 > 0)), 3),
        }

    def _build_cesm_mem_records(exp_sai):
        da_m = json.load(open(os.path.join(DATA, f"cesm2_land_atm_{exp_sai}.json")))["members"]
        dr_m = json.load(open(os.path.join(DATA, "cesm2_land_atm_CESM2-WACCM-SSP245.json")))["members"]
        oa_m = json.load(open(os.path.join(DATA, f"cesm2_ocn3d_{exp_sai}.json")))["members"]
        or_m = json.load(open(os.path.join(DATA, "cesm2_ocn3d_CESM2-WACCM-SSP245.json")))["members"]
        mems_l = sorted(set(da_m) & set(dr_m) & set(oa_m) & set(or_m))
        recs = []
        for m in mems_l:
            ys_a, ys_r = da_m[m]["clm"]["QICE"]["years"], dr_m[m]["clm"]["QICE"]["years"]
            ref_m = float(np.mean([dr_m[m]["clm"]["QICE"]["sectors"]["AIS_60"][ys_r.index(y)] for y in range(2050, 2070)]))
            scale = asa.AIS_SMB_OBS_GT / ref_m
            dq35 = np.array([(da_m[m]["clm"]["QICE"]["sectors"]["AIS_60"][ys_a.index(y)] - dr_m[m]["clm"]["QICE"]["sectors"]["AIS_60"][ys_r.index(y)]) * scale for y in range(2035, 2070)])
            dsmb = -np.cumsum(np.concatenate([dq35, np.full(ny - 35, np.mean(dq35[-10:]))])) / asa.GT_PER_MM
            dTF_d, dTF_rh, dTF_sh = {}, {}, {}
            oys = sorted(y for y in set(oa_m[m]["TEMP"]) & set(or_m[m]["TEMP"]) if 2035 <= int(y) <= 2069)
            oy_f = np.array([int(y) for y in oys], dtype=float)
            ry_all = sorted(y for y in or_m[m]["TEMP"] if 2015 <= int(y) <= 2069)
            ry_f = np.array([int(y) for y in ry_all], dtype=float)
            for r, keys in sec_map_all.items():
                def tf_m(d_o, sy):
                    return float(np.mean([d_o[m]["TEMP"][sy][k] - ifl.t_freeze_millero(asa._s_psu(d_o[m]["SALT"][sy][k]), bd_o[k.split("__")[-1]]) for k in keys]))
                tf_h = float(np.mean([tf_m(or_m, str(y)) for y in range(2015, 2025) if str(y) in or_m[m]["TEMP"]]))
                r35 = np.interp(np.arange(2035, 2070, dtype=float), ry_f, np.array([tf_m(or_m, sy) - tf_h for sy in ry_all]))
                diffs = np.array([tf_m(oa_m, sy) - tf_m(or_m, sy) for sy in oys])
                yg, vg = (np.concatenate([[2035.0], oy_f]), np.concatenate([[0.0], diffs])) if oy_f[0] > 2036 else (oy_f, diffs)
                d35 = np.interp(np.arange(2035, 2070, dtype=float), yg, vg)
                dTF_d[r] = np.concatenate([d35, np.full(ny - 35, np.mean(d35[-10:]))])
                dTF_rh[r] = np.concatenate([r35, np.full(ny - 35, np.mean(r35[-10:]))])
                dTF_sh[r] = dTF_rh[r] + dTF_d[r]
            recs.append({"dsmb": dsmb, "dTF_diff": dTF_d, "dTF_ref_h": dTF_rh, "dTF_sai_h": dTF_sh})
        return recs

    def _build_uk_mem_records():
        da_u = json.load(open(os.path.join(DATA, "ukesm1_arise_ssp245.json")))["experiments"]
        do_u = json.load(open(os.path.join(DATA, "ukesm1_ocn3d.json")))["experiments"]
        uh_u = json.load(open(uh_path))["experiments"]["ssp245"] if os.path.exists(uh_path) else None
        ar, sp = da_u["arise-sai-1p5"], da_u["ssp245"]
        oar, osp = do_u["arise-sai-1p5"], do_u["ssp245"]
        mems_l = sorted(set(ar) & set(sp) & set(oar) & set(osp))
        recs = []
        for m in mems_l:
            ya, ys = ar[m]["pr"]["years"], sp[m]["pr"]["years"]
            pe_a = [ar[m]["pr"]["series"]["AIS_60_land"][ya.index(y)] - ar[m]["evspsbl"]["series"]["AIS_60_land"][ya.index(y)] for y in range(2035, 2070)]
            pe_s = [sp[m]["pr"]["series"]["AIS_60_land"][ys.index(y)] - sp[m]["evspsbl"]["series"]["AIS_60_land"][ys.index(y)] for y in range(2035, 2070)]
            dq35 = (np.array(pe_a) - np.array(pe_s)) * (asa.AIS_SMB_OBS_GT / float(np.mean(pe_s[15:])))
            dsmb = -np.cumsum(np.concatenate([dq35, np.full(ny - 35, np.mean(dq35[-10:]))])) / asa.GT_PER_MM
            oys = sorted(set(oar[m]["thetao"]) & set(osp[m]["thetao"]))
            dTF_d, dTF_rh, dTF_sh = {}, {}, {}
            for r, keys in sec_map_all.items():
                d_val = float(np.mean([oar[m]["thetao"][sy][k] - ifl.t_freeze_millero(oar[m]["so"][sy][k], bd_o[k.split("__")[-1]])
                                       - (osp[m]["thetao"][sy][k] - ifl.t_freeze_millero(osp[m]["so"][sy][k], bd_o[k.split("__")[-1]]))
                                       for sy in oys for k in keys]))
                d35 = d_val * ramp_uk
                dTF_d[r] = np.concatenate([d35, np.full(ny - 35, d35[-1])])
                if uh_u and m in uh_u:
                    tf_h = float(np.mean([uh_u[m]["thetao"][y][k] - ifl.t_freeze_millero(uh_u[m]["so"][y][k], bd_o[k.split("__")[-1]]) for y in uh_u[m]["thetao"] for k in keys]))
                    tf_50 = float(np.mean([osp[m]["thetao"][sy][k] - ifl.t_freeze_millero(osp[m]["so"][sy][k], bd_o[k.split("__")[-1]]) for sy in oys for k in keys]))
                    r35 = (tf_50 - tf_h) * np.clip((np.arange(2035, 2070) - 2019.5) / (2059.5 - 2019.5), 0.0, 1.0)
                    dTF_rh[r] = np.concatenate([r35, np.full(ny - 35, float(np.mean(r35[-10:])))])
                    dTF_sh[r] = dTF_rh[r] + dTF_d[r]
            rec_d = {"dsmb": dsmb, "dTF_diff": dTF_d}
            if dTF_rh:
                rec_d["dTF_ref_h"] = dTF_rh; rec_d["dTF_sai_h"] = dTF_sh
            recs.append(rec_d)
        return recs

    for sc_key, mlist in (
        ("CESM2_ARISE15_obsNorm", _build_cesm_mem_records("ARISE-SAI-1.5")),
        ("CESM2_LOWER05_obsNorm", _build_cesm_mem_records("LOWER-0.5")),
        ("UKESM1_ARISE15_obsNorm", _build_uk_mem_records()),
    ):
        n_m, n_im = len(mlist), len(ifl.LARMIP2_MODELS)
        lin_reg_69 = np.zeros((n_m, n_im, 5))
        lin_reg_135 = np.zeros((n_m, n_im, 5))
        smb_69 = np.array([x["dsmb"][i69] for x in mlist])
        smb_135 = np.array([x["dsmb"][i135] for x in mlist])
        for ie, x in enumerate(mlist):
            for r in range(1, 6):
                du = ifl.convolve_larmip2_delta({rr: (x["dTF_diff"][r] if rr == r else np.zeros(ny)) for rr in range(1, 6)}, rfs_08, ny)
                for ji, mod in enumerate(ifl.LARMIP2_MODELS):
                    lin_reg_69[ie, ji, r - 1] = du[mod][i69]
                    lin_reg_135[ie, ji, r - 1] = du[mod][i135]
        idx_e = rng.integers(0, n_m, size=N_MC)
        idx_i = rng.integers(0, n_im, size=N_MC)
        b_u = rng.uniform(7.0, 16.0, size=N_MC)
        b_s = rng.uniform(7.0, 16.0, size=(N_MC, 5))
        s69_u = smb_69[idx_e] + b_u * np.sum(lin_reg_69[idx_e, idx_i, :], axis=1)
        s135_u = smb_135[idx_e] + b_u * np.sum(lin_reg_135[idx_e, idx_i, :], axis=1)
        s69_s = smb_69[idx_e] + np.sum(b_s * lin_reg_69[idx_e, idx_i, :], axis=1)
        s135_s = smb_135[idx_e] + np.sum(b_s * lin_reg_135[idx_e, idx_i, :], axis=1)

        # True N=5000 joint Monte Carlo draws for ISMIP6 MeanAnt (log-normal) and PIGL (split log-normal matching Jourdain 2020 p05/p50/p95)
        dTF_d_arr = np.stack([np.stack([x["dTF_diff"][r] for r in range(1, 6)], axis=0) for x in mlist], axis=0)
        has_hist = all("dTF_ref_h" in x for x in mlist)
        if has_hist:
            dTF_rh_arr = np.stack([np.stack([x["dTF_ref_h"][r] for r in range(1, 6)], axis=0) for x in mlist], axis=0)
            dTF_sh_arr = np.stack([np.stack([x["dTF_sai_h"][r] for r in range(1, 6)], axis=0) for x in mlist], axis=0)

        def _eval_quad_mc(g_draws, use_hist):
            tfe = np.sqrt(m0_vec_mc[None, :] / (g_draws[:, None] * ifl.QUAD_PREFAC))
            if use_hist:
                dm69 = g_draws[:, None, None] * ifl.QUAD_PREFAC * (
                    np.maximum(0.0, tfe[:, :, None] + dTF_sh_arr[idx_e, :, :i69]) ** 2
                    - np.maximum(0.0, tfe[:, :, None] + dTF_rh_arr[idx_e, :, :i69]) ** 2
                )
                dm135 = g_draws[:, None, None] * ifl.QUAD_PREFAC * (
                    np.maximum(0.0, tfe[:, :, None] + dTF_sh_arr[idx_e, :, :i135]) ** 2
                    - np.maximum(0.0, tfe[:, :, None] + dTF_rh_arr[idx_e, :, :i135]) ** 2
                )
            else:
                dm69 = g_draws[:, None, None] * ifl.QUAD_PREFAC * (
                    np.maximum(0.0, tfe[:, :, None] + dTF_d_arr[idx_e, :, :i69]) ** 2 - tfe[:, :, None] ** 2
                )
                dm135 = g_draws[:, None, None] * ifl.QUAD_PREFAC * (
                    np.maximum(0.0, tfe[:, :, None] + dTF_d_arr[idx_e, :, :i135]) ** 2 - tfe[:, :, None] ** 2
                )
            n69 = np.einsum("nrt,nrt->n", dm69, W69_mc[idx_i]) + smb_69[idx_e]
            n135 = np.einsum("nrt,nrt->n", dm135, W135_mc[idx_i]) + smb_135[idx_e]
            return _pack_dist(n69, n135)

        g_ma_draws = np.exp(rng_quad.normal(mu_ln_ma, sig_ln_ma, size=N_MC))
        z_pi = rng_quad.normal(0.0, 1.0, size=N_MC)
        g_pi_draws = np.exp(mu_ln_pi + np.where(z_pi < 0.0, sig_ln_pi_lo * z_pi, sig_ln_pi_hi * z_pi))
        mc_entry = {
            "N_MC": N_MC,
            "LARMIP2_U7_16_uniform": _pack_dist(s69_u, s135_u),
            "LARMIP2_U7_16_sector_indep": _pack_dist(s69_s, s135_s),
            "ISMIP6_MeanAnt_lognorm_presday": _eval_quad_mc(g_ma_draws, False),
        }
        if has_hist:
            mc_entry["ISMIP6_MeanAnt_lognorm_hist2015_2024"] = _eval_quad_mc(g_ma_draws, True)
            mc_entry["ISMIP6_PIGL_lognorm_hist2015_2024"] = _eval_quad_mc(g_pi_draws, True)
            # Also retain fixed-gamma0 PIGL_med exact joint ESM x LARMIP-2 distribution for reference
            hpig69, hpig135 = [], []
            g0p = ifl.GAMMA0_ISMIP6["nonlocal_PIGL_med"]
            for x in mlist:
                dm_hp = {}
                for r in range(1, 6):
                    _, B0_r, _, _ = asa.LARMIP_AREA_FRAC_B[r]
                    m0_r = B0_r * 1e12 / (ifl.RHO_I * asa.LARMIP_SHELF_AREA_KM2[r] * 1e6)
                    tf_e = math.sqrt(m0_r / (g0p * ifl.QUAD_PREFAC))
                    dm_hp[r] = ifl.quadratic_melt_rate(tf_e + x["dTF_sai_h"][r], g0p) - ifl.quadratic_melt_rate(tf_e + x["dTF_ref_h"][r], g0p)
                duhp = ifl.convolve_larmip2_delta(dm_hp, rfs_08, ny)
                for mod in ifl.LARMIP2_MODELS:
                    hpig69.append(duhp[mod][i69] + x["dsmb"][i69]); hpig135.append(duhp[mod][i135] + x["dsmb"][i135])
            mc_entry["ISMIP6_PIGL_med_fixed_gamma0_joint"] = _pack_dist(hpig69, hpig135)
        out["probabilistic_mc_comparison"][sc_key] = mc_entry

    # 4i. Post-2069 evolving-SSP2-4.5 (actual CESM2 2070-2099, n=5 paired members 001-005) counterfactual
    la_r5 = json.load(open(os.path.join(DATA, "cesm2_land_atm_CESM2-WACCM-SSP245.json")))["members"]
    mems5 = ["001", "002", "003", "004", "005"]
    for exp_sai, sc_key in (("ARISE-SAI-1.5", "CESM2_ARISE15_n5_obsNorm"), ("LOWER-0.5", "CESM2_LOWER05_n5_obsNorm")):
        la_a5 = json.load(open(os.path.join(DATA, f"cesm2_land_atm_{exp_sai}.json")))["members"]
        oc_a5 = json.load(open(os.path.join(DATA, f"cesm2_ocn3d_{exp_sai}.json")))["members"]
        ref_Q5 = float(np.mean([asa.window_mean(la_r5[m]["clm"]["QICE"]["years"], la_r5[m]["clm"]["QICE"]["sectors"]["AIS_60"], 2050, 2069) for m in mems5]))
        sc5 = asa.AIS_SMB_OBS_GT / ref_Q5
        dq35, q_sai60 = [], []
        for y in range(2035, 2070):
            va = float(np.mean([la_a5[m]["clm"]["QICE"]["sectors"]["AIS_60"][la_a5[m]["clm"]["QICE"]["years"].index(y)] for m in mems5]))
            vr = float(np.mean([la_r5[m]["clm"]["QICE"]["sectors"]["AIS_60"][la_r5[m]["clm"]["QICE"]["years"].index(y)] for m in mems5]))
            dq35.append((va - vr) * sc5)
            if y >= 2060:
                q_sai60.append(va)
        q_stab = float(np.mean(q_sai60))
        dq_70_99 = [(q_stab - float(np.mean([la_r5[m]["clm"]["QICE"]["sectors"]["AIS_60"][la_r5[m]["clm"]["QICE"]["years"].index(y)] for m in mems5]))) * sc5 for y in range(2070, 2100)]
        dsmb_const = -np.cumsum(np.concatenate([dq35, np.full(ny - 35, np.mean(dq35[-10:]))])) / asa.GT_PER_MM
        dsmb_evol = -np.cumsum(np.concatenate([dq35, dq_70_99, np.full(ny - 65, np.mean(dq_70_99[-10:]))])) / asa.GT_PER_MM
        dTF_c5, dTF_e5, ref_c5, sai_c5, ref_e5, sai_e5 = {}, {}, {}, {}, {}, {}
        for r, keys in sec_map_all.items():
            def etf5(d_o, y):
                sy = str(y)
                vs = [float(np.mean([d_o[m]["TEMP"][sy][k] - ifl.t_freeze_millero(asa._s_psu(d_o[m]["SALT"][sy][k]), bd_o[k.split("__")[-1]]) for k in keys])) for m in mems5 if sy in d_o[m]["TEMP"]]
                return float(np.mean(vs)) if vs else np.nan
            tf_h5 = float(np.mean([etf5(dr_o, y) for y in range(2015, 2025) if np.isfinite(etf5(dr_o, y))]))
            ry5 = [y for y in range(2015, 2100) if np.isfinite(etf5(dr_o, y))]
            ref_35_99 = np.interp(np.arange(2035, 2100, dtype=float), ry5, [etf5(dr_o, y) - tf_h5 for y in ry5])
            sy5 = [y for y in range(2035, 2070) if np.isfinite(etf5(oc_a5, y)) and np.isfinite(etf5(dr_o, y))]
            df5 = [etf5(oc_a5, y) - etf5(dr_o, y) for y in sy5]
            if sy5[0] > 2036:
                sy5 = [2035] + sy5; df5 = [0.0] + df5
            diff35 = np.interp(np.arange(2035, 2070, dtype=float), sy5, df5)
            sai35 = ref_35_99[:35] + diff35
            sai_st = float(np.mean(sai35[-10:]))
            dTF_c5[r] = np.concatenate([diff35, np.full(ny - 35, np.mean(diff35[-10:]))])
            ref_c5[r] = np.concatenate([ref_35_99[:35], np.full(ny - 35, np.mean(ref_35_99[25:35]))])
            sai_c5[r] = np.concatenate([sai35, np.full(ny - 35, sai_st)])
            ref_e5[r] = np.concatenate([ref_35_99, np.full(ny - 65, np.mean(ref_35_99[-10:]))])
            sai_e5[r] = np.concatenate([sai35, np.full(ny - 35, sai_st)])
            dTF_e5[r] = sai_e5[r] - ref_e5[r]
        ev_res = {
            "dSLE_smb_2135_const_vs_evol_mm": [round(float(dsmb_const[i135]), 3), round(float(dsmb_evol[i135]), 3)],
            "dTF_2090s_Weddell_EAIS_Amundsen_evol_K": [round(float(dTF_e5[4][-1]), 3), round(float(dTF_e5[1][-1]), 3), round(float(dTF_e5[3][-1]), 3)],
        }
        for law in ("2stage_presday_MeanAnt_med", "hist_MeanAnt_med", "hist_MeanAnt_p95", "hist_PIGL_med", "linear_7.0", "linear_11.5", "linear_16.0"):
            ev_res[law] = {}
            for tag, dtf_u, ref_u, sai_u, dsmb_u in (("const2060s", dTF_c5, ref_c5, sai_c5, dsmb_const), ("evolSSP2099", dTF_e5, ref_e5, sai_e5, dsmb_evol)):
                dm_u = {}
                for r in range(1, 6):
                    _, B0_r, _, _ = asa.LARMIP_AREA_FRAC_B[r]
                    m0_r = B0_r * 1e12 / (ifl.RHO_I * asa.LARMIP_SHELF_AREA_KM2[r] * 1e6)
                    if law.startswith("linear_"):
                        dm_u[r] = float(law.split("_")[1]) * dtf_u[r]
                    elif law.startswith("2stage_presday_"):
                        g0 = ifl.GAMMA0_ISMIP6[f"nonlocal_{law[len('2stage_presday_'):]}"]
                        tf_e = math.sqrt(m0_r / (g0 * ifl.QUAD_PREFAC))
                        dm_u[r] = ifl.quadratic_melt_rate(tf_e + dtf_u[r], g0) - m0_r
                    else:
                        g0 = ifl.GAMMA0_ISMIP6[f"nonlocal_{law[5:]}"]
                        tf_e = math.sqrt(m0_r / (g0 * ifl.QUAD_PREFAC))
                        dm_u[r] = ifl.quadratic_melt_rate(tf_e + sai_u[r], g0) - ifl.quadratic_melt_rate(tf_e + ref_u[r], g0)
                du = ifl.convolve_larmip2_delta(dm_u, rfs_08, ny)
                mat = np.array([du[m] + dsmb_u for m in ifl.LARMIP2_MODELS])
                ev_res[law][tag] = {
                    "2100_med_mm": round(float(np.median(mat[:, i100])), 3),
                    "2135_med_mm": round(float(np.median(mat[:, i135])), 3),
                    "2135_n_worse": int(np.sum(mat[:, i135] > 0)),
                }
        out["cesm2_post2069_evolving_ssp245"][sc_key] = ev_res

    # 4i-ii. Post-2069 evolving-SSP2-4.5 (actual UKESM1 2070-2099, n=5) counterfactual
    up_path = os.path.join(DATA, "ukesm1_ssp245_2070_2099.json")
    if os.path.exists(up_path) and os.path.exists(uh_path):
        u_base_e = json.load(open(os.path.join(DATA, "ukesm1_arise_ssp245.json")))["experiments"]
        u_ocn_e = json.load(open(os.path.join(DATA, "ukesm1_ocn3d.json")))["experiments"]
        u_hist_e = json.load(open(uh_path))["experiments"]["ssp245"]
        u_post_e = json.load(open(up_path))["experiments"]["ssp245"]
        um5 = sorted(set(u_post_e) & set(u_base_e["ssp245"]) & set(u_ocn_e["arise-sai-1p5"]))
        ov_err = max(
            abs(u_base_e["ssp245"][m]["pr"]["series"]["AIS_60_land"][u_base_e["ssp245"][m]["pr"]["years"].index(2069)]
                - u_post_e[m]["amon"]["pr"]["AIS_60_land"][0])
            for m in um5
        )
        pe_ar_35, pe_sp_35 = [], []
        for y in range(2035, 2070):
            va = [u_base_e["arise-sai-1p5"][m]["pr"]["series"]["AIS_60_land"][u_base_e["arise-sai-1p5"][m]["pr"]["years"].index(y)]
                  - u_base_e["arise-sai-1p5"][m]["evspsbl"]["series"]["AIS_60_land"][u_base_e["arise-sai-1p5"][m]["evspsbl"]["years"].index(y)] for m in um5]
            vs = [u_base_e["ssp245"][m]["pr"]["series"]["AIS_60_land"][u_base_e["ssp245"][m]["pr"]["years"].index(y)]
                  - u_base_e["ssp245"][m]["evspsbl"]["series"]["AIS_60_land"][u_base_e["ssp245"][m]["evspsbl"]["years"].index(y)] for m in um5]
            pe_ar_35.append(float(np.mean(va))); pe_sp_35.append(float(np.mean(vs)))
        pe_sp_70_99 = [float(np.mean([u_post_e[m]["amon"]["pr"]["AIS_60_land"][iy + 1] - u_post_e[m]["amon"]["evspsbl"]["AIS_60_land"][iy + 1] for m in um5])) for iy in range(30)]
        sc_u = asa.AIS_SMB_OBS_GT / float(np.mean(pe_sp_35[15:]))
        pe_ar_st = float(np.mean(pe_ar_35[-10:]))
        dq_u35 = (np.array(pe_ar_35) - np.array(pe_sp_35)) * sc_u
        dq_u70_99 = (pe_ar_st - np.array(pe_sp_70_99)) * sc_u
        dsmb_uc = -np.cumsum(np.concatenate([dq_u35, np.full(ny - 35, np.mean(dq_u35[-10:]))])) / asa.GT_PER_MM
        dsmb_ue = -np.cumsum(np.concatenate([dq_u35, dq_u70_99, np.full(ny - 65, np.mean(dq_u70_99[-10:]))])) / asa.GT_PER_MM
        dTF_uc, dTF_ue, ref_uc, sai_uc, ref_ue, sai_ue = {}, {}, {}, {}, {}, {}
        for r, keys in sec_map_all.items():
            def etfu(d_o, y):
                sy = str(y)
                vs = [float(np.mean([d_o[m]["thetao"][sy][k] - ifl.t_freeze_millero(d_o[m]["so"][sy][k], bd_o[k.split("__")[-1]]) for k in keys])) for m in um5 if sy in d_o[m]["thetao"]]
                return float(np.mean(vs)) if vs else np.nan
            tf_hu = float(np.mean([etfu(u_hist_e, y) for y in (2015, 2018, 2021, 2024)]))
            oy_m = sorted(int(y) for y in u_ocn_e["ssp245"][um5[0]]["thetao"])
            oy_p = sorted(int(y) for y in u_post_e[um5[0]]["thetao"])
            sp_y = [2019.5] + oy_m + oy_p
            sp_v = [0.0] + [etfu(u_ocn_e["ssp245"], y) - tf_hu for y in oy_m] + [etfu(u_post_e, y) - tf_hu for y in oy_p]
            ref_u35_99 = np.interp(np.arange(2035, 2100, dtype=float), sp_y, sp_v)
            ad_u = [etfu(u_ocn_e["arise-sai-1p5"], y) - etfu(u_ocn_e["ssp245"], y) for y in oy_m]
            diff_u35 = np.interp(np.arange(2035, 2070, dtype=float), [2035.0] + oy_m, [0.0] + ad_u)
            sai_u35 = ref_u35_99[:35] + diff_u35
            sai_ust = float(np.mean(sai_u35[-10:]))
            dTF_uc[r] = np.concatenate([diff_u35, np.full(ny - 35, np.mean(diff_u35[-10:]))])
            ref_uc[r] = np.concatenate([ref_u35_99[:35], np.full(ny - 35, np.mean(ref_u35_99[25:35]))])
            sai_uc[r] = np.concatenate([sai_u35, np.full(ny - 35, sai_ust)])
            ref_ue[r] = np.concatenate([ref_u35_99, np.full(ny - 65, np.mean(ref_u35_99[-10:]))])
            sai_ue[r] = np.concatenate([sai_u35, np.full(ny - 35, sai_ust)])
            dTF_ue[r] = sai_ue[r] - ref_ue[r]
        uev_res = {
            "n_members": len(um5),
            "overlap_2069_max_pr_diff_Gt_yr": round(float(ov_err), 6),
            "dSLE_smb_2135_const_vs_evol_mm": [round(float(dsmb_uc[i135]), 3), round(float(dsmb_ue[i135]), 3)],
            "dTF_2090s_Weddell_EAIS_Amundsen_evol_K": [round(float(dTF_ue[4][-1]), 3), round(float(dTF_ue[1][-1]), 3), round(float(dTF_ue[3][-1]), 3)],
        }
        for law in ("2stage_presday_MeanAnt_med", "hist_MeanAnt_med", "hist_MeanAnt_p95", "hist_PIGL_med", "linear_7.0", "linear_11.5", "linear_16.0"):
            uev_res[law] = {}
            for tag, dtf_u, ref_u, sai_u, dsmb_u in (("const2060s", dTF_uc, ref_uc, sai_uc, dsmb_uc), ("evolSSP2099", dTF_ue, ref_ue, sai_ue, dsmb_ue)):
                dm_u = {}
                for r in range(1, 6):
                    _, B0_r, _, _ = asa.LARMIP_AREA_FRAC_B[r]
                    m0_r = B0_r * 1e12 / (ifl.RHO_I * asa.LARMIP_SHELF_AREA_KM2[r] * 1e6)
                    if law.startswith("linear_"):
                        dm_u[r] = float(law.split("_")[1]) * dtf_u[r]
                    elif law.startswith("2stage_presday_"):
                        g0 = ifl.GAMMA0_ISMIP6[f"nonlocal_{law[len('2stage_presday_'):]}"]
                        tf_e = math.sqrt(m0_r / (g0 * ifl.QUAD_PREFAC))
                        dm_u[r] = ifl.quadratic_melt_rate(tf_e + dtf_u[r], g0) - m0_r
                    else:
                        g0 = ifl.GAMMA0_ISMIP6[f"nonlocal_{law[5:]}"]
                        tf_e = math.sqrt(m0_r / (g0 * ifl.QUAD_PREFAC))
                        dm_u[r] = ifl.quadratic_melt_rate(tf_e + sai_u[r], g0) - ifl.quadratic_melt_rate(tf_e + ref_u[r], g0)
                du = ifl.convolve_larmip2_delta(dm_u, rfs_08, ny)
                mat = np.array([du[m] + dsmb_u for m in ifl.LARMIP2_MODELS])
                uev_res[law][tag] = {
                    "2100_med_mm": round(float(np.median(mat[:, i100])), 3),
                    "2135_med_mm": round(float(np.median(mat[:, i135])), 3),
                    "2135_n_worse": int(np.sum(mat[:, i135] > 0)),
                }
        out["ukesm1_post2069_evolving_ssp245"] = uev_res

    # 4i-iii. Compare direct ARISE-SAI ocean-to-global scaling dTF_r/dT_glob against LARMIP-2 19-CMIP5 OS_R1..R4.dat
    os_dir = os.path.join(DATA, "larmip2_ScalingCoefficients", "OceanScaling")
    dTg_c15 = s["cesm2_arise15"]["vars"]["cam.TREFHT.global"]["diff"]["mean"]
    dTg_cl05 = s["cesm2_lower05"]["vars"]["cam.TREFHT.global"]["diff"]["mean"]
    dTg_uk = s["ukesm1"]["vars"]["tas.global"]["diff"]["mean"]
    for r in range(1, 5):
        os_p = os.path.join(os_dir, f"OS_R{r}.dat")
        if os.path.exists(os_p):
            arr = np.loadtxt(os_p)
            ks = sec_map_all[r]
            c15_sc = float(np.mean([s["cesm2_ocean"]["sectors"][k]["dTF_K"]["mean"] for k in ks])) / dTg_c15
            cl05_sc = float(np.mean([s["cesm2_lower05_ocean"]["sectors"][k]["dTF_K"]["mean"] for k in ks])) / dTg_cl05
            uk_sc = float(np.mean([s["ukesm1"]["ocean3d"]["sectors"][k]["dTF_K"]["mean"] for k in ks])) / dTg_uk
            out["larmip2_cmip5_ocean_scaling_comparison"][f"R{r}_{ifl.LARMIP2_REGIONS[r]}"] = {
                "cmip5_unlag_p17_p50_p83": [round(float(x), 3) for x in np.percentile(arr[:, 0], [16.7, 50, 83.3])],
                "cmip5_lag_p50": round(float(np.median(arr[:, 3])), 3),
                "cmip5_lag_tau_med_yr": round(float(np.median(arr[:, 2])), 1),
                "SAI_dTF_per_dTglob_CESM2_A15": round(c15_sc, 3),
                "SAI_dTF_per_dTglob_CESM2_L05": round(cl05_sc, 3),
                "SAI_dTF_per_dTglob_UKESM1": round(uk_sc, 3),
            }

    # 4i-iv. Ocean depth-band (200-500, 300-600, 400-700, LARMIP-2 draft-matched) & mask (shelf vs all) sensitivity
    bd_all = {"200_500": 350.0, "300_600": 450.0, "400_700": 550.0}
    sec_prefs = {1: ["DML", "Amery_EAISW", "Wilkes_Aur"], 2: ["Ross"], 3: ["Amundsen"], 4: ["Weddell"], 5: ["AP_Bell"]}
    c_oa_d = json.load(open(os.path.join(DATA, "cesm2_ocn3d_ARISE-SAI-1.5.json")))["members"]
    c_ol_d = json.load(open(os.path.join(DATA, "cesm2_ocn3d_LOWER-0.5.json")))["members"]
    u_o_d = json.load(open(os.path.join(DATA, "ukesm1_ocn3d.json")))["experiments"]

    def _build_cesm_band(exp_o, ref_o, bmap, mtag):
        ml = sorted(set(exp_o) & set(ref_o))
        res_d, res_ref = {}, {}
        for r, prefs in sec_prefs.items():
            b = bmap[r]; zm = bd_all[b]
            ks = [f"{p}_{mtag}__{b}" for p in prefs]
            oys = sorted(int(y) for y in set(exp_o[ml[0]]["TEMP"]) & set(ref_o[ml[0]]["TEMP"]) if 2035 <= int(y) <= 2069)
            vals = []
            for y in oys:
                sy = str(y)
                mv = [float(np.mean([(exp_o[m]["TEMP"][sy][k] - ifl.t_freeze_millero(asa._s_psu(exp_o[m]["SALT"][sy][k]), zm))
                                     - (ref_o[m]["TEMP"][sy][k] - ifl.t_freeze_millero(asa._s_psu(ref_o[m]["SALT"][sy][k]), zm)) for k in ks]))
                      for m in ml if sy in exp_o[m]["TEMP"] and sy in ref_o[m]["TEMP"]]
                vals.append(float(np.mean(mv)))
            if oys[0] > 2036:
                oys = [2035] + oys; vals = [0.0] + vals
            d35 = np.interp(np.arange(2035, 2070, dtype=float), oys, vals)
            res_d[r] = np.concatenate([d35, np.full(ny - 35, np.mean(d35[-10:]))])
            # SSP2-4.5 ocean warming vs 2015-2024 for the same depth band & mask
            ry_b = sorted(int(y) for y in ref_o[ml[0]]["TEMP"] if 2015 <= int(y) <= 2069)
            rv_b = []
            for y in ry_b:
                sy = str(y)
                mv_r = [float(np.mean([ref_o[m]["TEMP"][sy][k] - ifl.t_freeze_millero(asa._s_psu(ref_o[m]["SALT"][sy][k]), zm) for k in ks]))
                        for m in ml if sy in ref_o[m]["TEMP"]]
                rv_b.append(float(np.mean(mv_r)))
            tf_hb = float(np.mean([v for y, v in zip(ry_b, rv_b) if 2015 <= y <= 2024]))
            r35_b = np.interp(np.arange(2035, 2070, dtype=float), ry_b, [v - tf_hb for v in rv_b])
            res_ref[r] = np.concatenate([r35_b, np.full(ny - 35, np.mean(r35_b[-10:]))])
        return res_d, res_ref

    def _build_uk_band(bmap, mtag):
        ml = sorted(set(u_o_d["arise-sai-1p5"]) & set(u_o_d["ssp245"]))
        uh_b = json.load(open(uh_path))["experiments"]["ssp245"] if os.path.exists(uh_path) else None
        ramp_ref_b = np.clip((np.arange(2035, 2070) - 2019.5) / (2059.5 - 2019.5), 0.0, 1.0)
        res_d, res_ref = {}, {}
        for r, prefs in sec_prefs.items():
            b = bmap[r]; zm = bd_all[b]
            ks = [f"{p}_{mtag}__{b}" for p in prefs]
            mv, mw = [], []
            for m in ml:
                ys_u = sorted(set(u_o_d["arise-sai-1p5"][m]["thetao"]) & set(u_o_d["ssp245"][m]["thetao"]))
                mv.append(float(np.mean([
                    (u_o_d["arise-sai-1p5"][m]["thetao"][y][k] - ifl.t_freeze_millero(u_o_d["arise-sai-1p5"][m]["so"][y][k], zm))
                    - (u_o_d["ssp245"][m]["thetao"][y][k] - ifl.t_freeze_millero(u_o_d["ssp245"][m]["so"][y][k], zm))
                    for y in ys_u for k in ks
                ])))
                if uh_b is not None and m in uh_b:
                    tf_hu = float(np.mean([uh_b[m]["thetao"][y][k] - ifl.t_freeze_millero(uh_b[m]["so"][y][k], zm) for y in uh_b[m]["thetao"] for k in ks]))
                    tf_su = float(np.mean([u_o_d["ssp245"][m]["thetao"][y][k] - ifl.t_freeze_millero(u_o_d["ssp245"][m]["so"][y][k], zm) for y in ys_u for k in ks]))
                    mw.append(tf_su - tf_hu)
            d35 = float(np.mean(mv)) * ramp_uk
            res_d[r] = np.concatenate([d35, np.full(ny - 35, d35[-1])])
            r35 = (float(np.mean(mw)) if mw else 0.0) * ramp_ref_b
            res_ref[r] = np.concatenate([r35, np.full(ny - 35, float(np.mean(r35[-10:])))])
        return res_d, res_ref

    depth_cfgs = [
        ("shallow_200_500_shelf", {1: "200_500", 2: "200_500", 3: "200_500", 4: "200_500", 5: "200_500"}, "shelf"),
        ("mid_300_600_shelf",     {1: "300_600", 2: "300_600", 3: "300_600", 4: "300_600", 5: "300_600"}, "shelf"),
        ("deep_400_700_shelf",    {1: "400_700", 2: "400_700", 3: "400_700", 4: "400_700", 5: "400_700"}, "shelf"),
        ("larmip2_draft_shelf",   {1: "300_600", 2: "200_500", 3: "200_500", 4: "300_600", 5: "300_600"}, "shelf"),
        ("baseline_depth_all",    {1: "300_600", 2: "300_600", 3: "400_700", 4: "400_700", 5: "400_700"}, "all"),
    ]
    for sc_key in ("CESM2_ARISE15_obsNorm", "CESM2_LOWER05_obsNorm", "UKESM1_ARISE15_obsNorm"):
        _, dSMB35 = scenario_forcings[sc_key]
        dSLE_smb = -np.cumsum(np.concatenate([dSMB35, np.full(ny - 35, float(np.mean(dSMB35[-10:])))])) / asa.GT_PER_MM
        out["depth_band_and_mask_sensitivity"][sc_key] = {}
        for cname, bmap, mtag in depth_cfgs:
            dtf_f, dtf_rf = _build_cesm_band(c_oa_d, dr_o, bmap, mtag) if sc_key == "CESM2_ARISE15_obsNorm" else (
                            _build_cesm_band(c_ol_d, dr_o, bmap, mtag) if sc_key == "CESM2_LOWER05_obsNorm" else _build_uk_band(bmap, mtag))
            c_res = {}
            for law in ("MeanAnt_med", "MeanAnt_p95", "PIGL_med", "linear_7.0", "linear_11.5", "linear_16.0"):
                du = ifl.convolve_larmip2_delta(get_dm_law(dtf_f, law, dTF_ref_full=dtf_rf), rfs_08, ny)
                a135 = np.array([du[m][i135] + dSLE_smb[i135] for m in ifl.LARMIP2_MODELS])
                c_res[law] = {"2135_med_mm": round(float(np.median(a135)), 3), "2135_n_worse": int(np.sum(a135 > 0))}
            du_pr = ifl.convolve_larmip2_delta(get_dm_law(dtf_f, "MeanAnt_med"), rfs_08, ny)
            a135_pr = np.array([du_pr[m][i135] + dSLE_smb[i135] for m in ifl.LARMIP2_MODELS])
            c_res["presday_MeanAnt_med"] = {"2135_med_mm": round(float(np.median(a135_pr)), 3), "2135_n_worse": int(np.sum(a135_pr > 0))}
            out["depth_band_and_mask_sensitivity"][sc_key][cname] = c_res

        # 4i-v. Power-law cavity melt m ~ TF^p (p=1.0, 1.5, 2.0) & Jourdain local_MeanAnt_med (11100)
        #       Evaluated WITH SSP2-4.5 ocean warming (primary) AND present-day frozen ref
        dtf_b = scenario_diff_full[sc_key]
        dtf_rb = scenario_ref_full[sc_key]
        pl_res = {}
        for mode_lbl, rf_use in (("ssp245_state", dtf_rb), ("presday_ref", None)):
            dm_loc = {}
            for r in range(1, 6):
                _, B0_r, _, _ = asa.LARMIP_AREA_FRAC_B[r]
                m0_r = B0_r * 1e12 / (ifl.RHO_I * asa.LARMIP_SHELF_AREA_KM2[r] * 1e6)
                g0_l = ifl.GAMMA0_ISMIP6["local_MeanAnt_med"]
                tf_e = math.sqrt(m0_r / (g0_l * ifl.QUAD_PREFAC))
                if rf_use is not None:
                    dm_loc[r] = ifl.quadratic_melt_rate(tf_e + rf_use[r] + dtf_b[r], g0_l) - ifl.quadratic_melt_rate(tf_e + rf_use[r], g0_l)
                else:
                    dm_loc[r] = ifl.quadratic_melt_rate(tf_e + dtf_b[r], g0_l) - m0_r
            du_l = ifl.convolve_larmip2_delta(dm_loc, rfs_08, ny)
            a_l = np.array([du_l[m][i135] + dSLE_smb[i135] for m in ifl.LARMIP2_MODELS])
            pl_res[f"{mode_lbl}__local_MeanAnt_med"] = {"2135_med_mm": round(float(np.median(a_l)), 3), "2135_n_worse": int(np.sum(a_l > 0))}
            for p_exp in (1.0, 1.5, 2.0):
                dm_p = {}
                for r in range(1, 6):
                    _, B0_r, tf0_obs, _ = asa.LARMIP_AREA_FRAC_B[r]
                    m0_r = B0_r * 1e12 / (ifl.RHO_I * asa.LARMIP_SHELF_AREA_KM2[r] * 1e6)
                    if rf_use is not None:
                        dm_p[r] = m0_r * ((np.maximum(tf0_obs + rf_use[r] + dtf_b[r], 0.0) / tf0_obs) ** p_exp
                                          - (np.maximum(tf0_obs + rf_use[r], 0.0) / tf0_obs) ** p_exp)
                    else:
                        dm_p[r] = m0_r * ((np.maximum(tf0_obs + dtf_b[r], 0.0) / tf0_obs) ** p_exp - 1.0)
                du_p = ifl.convolve_larmip2_delta(dm_p, rfs_08, ny)
                a_p = np.array([du_p[m][i135] + dSLE_smb[i135] for m in ifl.LARMIP2_MODELS])
                pl_res[f"{mode_lbl}__power_p{p_exp:.1f}"] = {"2135_med_mm": round(float(np.median(a_p)), 3), "2135_n_worse": int(np.sum(a_p > 0))}
        out["power_law_and_local_meanant"][sc_key] = pl_res

    # 4i-vi. Analytical two-lag degenerate-limit invariants vs RK4 (dt=0.02 yr)
    for lbl_i, to_, ts_, pi_ in (
        ("equal_tau_30_30_Pi2p5", 30.0, 30.0, 2.5),
        ("zero_tau_o_25_Pi2p0", 0.0, 25.0, 2.0),
        ("zero_tau_s_40_Pi3p0", 40.0, 0.0, 3.0),
        ("critical_Pi1p0", 30.0, 20.0, 1.0),
    ):
        y_a = float(ifl.analytical_dM_cum(200.0, 100.0, pi_, to_, ts_))
        dt_i = 0.02; x1 = x2 = M = 0.0
        for _ in range(int(200.0 / dt_i)):
            def _rhs(u1, u2):
                r1 = (1.0 - u1) / to_ if to_ > 0 else 0.0
                e1 = 1.0 if to_ <= 0 else u1
                r2 = (e1 - u2) / ts_ if ts_ > 0 else 0.0
                e2 = e1 if ts_ <= 0 else u2
                return r1, r2, 100.0 * (pi_ * e2 - 1.0)
            k1 = _rhs(x1, x2)
            k2 = _rhs(x1 + 0.5 * dt_i * k1[0], x2 + 0.5 * dt_i * k1[1])
            k3 = _rhs(x1 + 0.5 * dt_i * k2[0], x2 + 0.5 * dt_i * k2[1])
            k4 = _rhs(x1 + dt_i * k3[0], x2 + dt_i * k3[1])
            x1 += dt_i / 6.0 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
            x2 += dt_i / 6.0 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
            M += dt_i / 6.0 * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2])
        tx_i = ifl.analytical_crossover_time(pi_, to_, ts_)
        out["analytical_invariants"][lbl_i] = {
            "abs_rk4_minus_ana_200": float(f"{abs(M - y_a):.3e}"),
            "tx_yr": None if not np.isfinite(tx_i) else round(float(tx_i), 3),
        }

    # 4j. Nonlinear 1D Schoof ODE & moving-grid SIA+Schoof PDE cold (Weddell) vs warm (Amundsen) cavity check
    for key_c, TF0_c, dTa_c, dTF_c in (
        ("warm_Amundsen_TF2p5_dTFm0p10", 2.5, -1.2, -0.10),
        ("cold_Weddell_TF0p4_dTFm0p22", 0.4, -1.2, -0.22),
    ):
        o_r = ifl.simulate_coupled_sector_ode(t_end=100.0, dt=0.5, forcing_fn=lambda t: (0.0, 0.0), bed_regime="retrograde", TF0=TF0_c, gamma0=14500.0)
        o_s = ifl.simulate_coupled_sector_ode(t_end=100.0, dt=0.5, forcing_fn=lambda t, a=dTa_c, f=dTF_c: (a, f), bed_regime="retrograde", TF0=TF0_c, gamma0=14500.0)
        g_lin = 11.5 / (2.0 * ifl.QUAD_PREFAC * TF0_c)
        o_rl = ifl.simulate_coupled_sector_ode(t_end=100.0, dt=0.5, forcing_fn=lambda t: (0.0, 0.0), bed_regime="retrograde", TF0=TF0_c, gamma0=g_lin)
        o_sl = ifl.simulate_coupled_sector_ode(t_end=100.0, dt=0.5, forcing_fn=lambda t, a=dTa_c, f=dTF_c: (a, f), bed_regime="retrograde", TF0=TF0_c, gamma0=g_lin)
        p_r = ifl.simulate_1d_sia_flowline_pde(nx=80, t_end=100.0, dt=0.5, forcing_fn=lambda t: (0.0, 0.0), TF0=TF0_c, gamma0=14500.0)
        p_s = ifl.simulate_1d_sia_flowline_pde(nx=80, t_end=100.0, dt=0.5, forcing_fn=lambda t, a=dTa_c, f=dTF_c: (a, f), TF0=TF0_c, gamma0=14500.0)
        p_rl = ifl.simulate_1d_sia_flowline_pde(nx=80, t_end=100.0, dt=0.5, forcing_fn=lambda t: (0.0, 0.0), TF0=TF0_c, gamma0=g_lin)
        p_sl = ifl.simulate_1d_sia_flowline_pde(nx=80, t_end=100.0, dt=0.5, forcing_fn=lambda t, a=dTa_c, f=dTF_c: (a, f), TF0=TF0_c, gamma0=g_lin)
        out["nonlinear_ode_cold_vs_warm_cavity"][key_c] = {
            "quad_MeanAnt_dm_dTF_m_yr_K": round(2.0 * 14500.0 * ifl.QUAD_PREFAC * TF0_c, 2),
            "ode_quad_MeanAnt_dVAF_100_Gt": round(float(o_s["dVAF_Gt"][-1] - o_r["dVAF_Gt"][-1]), 1),
            "ode_equiv_slope11p5_dVAF_100_Gt": round(float(o_sl["dVAF_Gt"][-1] - o_rl["dVAF_Gt"][-1]), 1),
            "pde_nx80_quad_MeanAnt_dVAF_100_Gt": round(float(p_s["dVAF_Gt"][-1] - p_r["dVAF_Gt"][-1]), 1),
            "pde_nx80_equiv_slope11p5_dVAF_100_Gt": round(float(p_sl["dVAF_Gt"][-1] - p_rl["dVAF_Gt"][-1]), 1),
        }
    # Cold Weddell cavity WITH +0.56 K SSP2-4.5 ocean warming in both scenarios (matching CESM2 ARISE-1.5 Weddell!)
    o_rw = ifl.simulate_coupled_sector_ode(t_end=100.0, dt=0.5, forcing_fn=lambda t: (0.0, +0.56), bed_regime="retrograde", TF0=0.4, gamma0=14500.0)
    o_sw = ifl.simulate_coupled_sector_ode(t_end=100.0, dt=0.5, forcing_fn=lambda t: (-1.2, +0.56 - 0.22), bed_regime="retrograde", TF0=0.4, gamma0=14500.0)
    p_rw = ifl.simulate_1d_sia_flowline_pde(nx=80, t_end=100.0, dt=0.5, forcing_fn=lambda t: (0.0, +0.56), TF0=0.4, gamma0=14500.0)
    p_sw = ifl.simulate_1d_sia_flowline_pde(nx=80, t_end=100.0, dt=0.5, forcing_fn=lambda t: (-1.2, +0.56 - 0.22), TF0=0.4, gamma0=14500.0)
    out["nonlinear_ode_cold_vs_warm_cavity"]["cold_Weddell_TF0p4_plus0p56_SSP245_dTFm0p22"] = {
        "eff_MeanAnt_dm_dTF_m_yr_K": round(2.0 * 14500.0 * ifl.QUAD_PREFAC * (0.4 + 0.56 - 0.11), 2),
        "ode_quad_MeanAnt_dVAF_100_Gt": round(float(o_sw["dVAF_Gt"][-1] - o_rw["dVAF_Gt"][-1]), 1),
        "pde_nx80_quad_MeanAnt_dVAF_100_Gt": round(float(p_sw["dVAF_Gt"][-1] - p_rw["dVAF_Gt"][-1]), 1),
    }

    # 4k. Sector-resolved LARMIP-2 100-yr eta_{b,r} and multi-sector spatial-pattern criterion Pi_multi
    reg_names_k = {1: "R1_EAIS", 2: "R2_Ross", 3: "R3_Amundsen", 4: "R4_Weddell", 5: "R5_Peninsula"}
    sec_eta_info = {}
    eta_med_r = {}
    for r in range(1, 6):
        dm_u = {k: np.ones(101) if k == r else np.zeros(101) for k in range(1, 6)}
        du_u = ifl.convolve_larmip2_delta(dm_u, rfs_08, 101)
        melt_Gt_100 = 1.0 * asa.LARMIP_SHELF_AREA_KM2[r] * 1e6 * ifl.RHO_I * 1e-12 * 100.0
        sles_u = np.array([du_u[m][100] for m in ifl.LARMIP2_MODELS])
        etas_u = sles_u * ifl.GT_PER_MM_SLE / melt_Gt_100
        p_e = np.percentile(etas_u, [5, 16.7, 50, 83.3, 95])
        p_s = np.percentile(sles_u, [16.7, 50, 83.3])
        eta_med_r[r] = float(p_e[2])
        sec_eta_info[reg_names_k[r]] = {
            "eta_b_100yr_p05_p17_p50_p83_p95": [round(float(x), 4) for x in p_e],
            "dSLE_100yr_mm_per_m_yr_p17_p50_p83": [round(float(x), 2) for x in p_s],
        }
    pi_multi_info = {}
    for sc_lbl, case_k, dec_k in (
        ("CESM2_ARISE15_obsNorm", "CESM2_obsNorm_2stage_MeanAnt_med_sustained", "CESM2_ARISE15_obsNorm"),
        ("CESM2_LOWER05_obsNorm", "CESM2_LOWER05_obsNorm_2stage_MeanAnt_med_sustained", "CESM2_LOWER05_obsNorm"),
        ("UKESM1_ARISE15_obsNorm", "UKESM1_obsNorm_2stage_MeanAnt_med_sustained", "UKESM1_ARISE15_obsNorm"),
    ):
        smb_s = s["larmip2"]["cases"][case_k]["smb_series_mm"]
        dSMB_tail_Gt = (smb_s[-1] - smb_s[-2]) * ifl.GT_PER_MM_SLE
        dec_d = out["sector_dynamic_decomposition_2135"][dec_k]
        eff_d = out["effective_2060_2069_sensitivities_ssp245_state"][dec_k]
        sc_pi = {"sustained_dSMB_obsNorm_Gt_yr": round(float(dSMB_tail_Gt), 2)}
        for law_lbl, mode_k, ck_act in (
            ("2stage_MeanAnt_med", "hist_MeanAnt_med", case_k),
            ("2stage_MeanAnt_p95", "hist_MeanAnt_p95", case_k.replace("MeanAnt_med", "MeanAnt_p95")),
            ("2stage_PIGL_med", "hist_PIGL_med", case_k.replace("MeanAnt_med", "PIGL_med")),
            ("2stage_presday_MeanAnt_med", "presday_MeanAnt", case_k.replace("2stage_MeanAnt_med", "2stage_presday_MeanAnt_med")),
            ("linear_7.0", 7.0, case_k.replace("2stage_MeanAnt_med", "linear70")),
            ("linear_11.5", 11.5, case_k.replace("2stage_MeanAnt_med", "linear115")),
            ("linear_16.0", 16.0, case_k.replace("2stage_MeanAnt_med", "linear160")),
        ):
            parts = {}
            for r in range(1, 6):
                rn = reg_names_k[r]
                dtf_r = dec_d[rn]["dTF_2060_2069_K"]
                if isinstance(mode_k, str) and mode_k.startswith("hist_"):
                    sub_m = mode_k[5:]
                    dm_r_tail = eff_d[f"2stage_{sub_m}"][rn]["dm_2060_2069_m_yr"]
                    dB_neg = (-dm_r_tail) * asa.LARMIP_SHELF_AREA_KM2[r] * 1e6 * ifl.RHO_I * 1e-12
                    parts[rn] = round(float(eta_med_r[r] * dB_neg / dSMB_tail_Gt), 4)
                elif mode_k == "presday_MeanAnt":
                    dB_dTF = out["sector_melt_sensitivities"]["2stage_MeanAnt_med"][rn]["dB_dTF_Gt_yr_K"]
                    parts[rn] = round(float(eta_med_r[r] * dB_dTF * (-dtf_r) / dSMB_tail_Gt), 4)
                else:
                    dB_dTF = mode_k * asa.LARMIP_SHELF_AREA_KM2[r] * 1e6 * ifl.RHO_I * 1e-12
                    parts[rn] = round(float(eta_med_r[r] * dB_dTF * (-dtf_r) / dSMB_tail_Gt), 4)
            pi_tot = sum(parts.values())
            act_2135 = s["larmip2"]["cases"][ck_act]["t_2135"]["dSLE_net_p05_p17_p50_p83_p95_mm"][2]
            sc_pi[law_lbl] = {
                "Pi_multi": round(float(pi_tot), 3),
                "actual_2135_med_mm": round(float(act_2135), 2),
                "sign_match": bool((pi_tot > 1.0 and act_2135 < 0.0) or (pi_tot < 1.0 and act_2135 > 0.0)),
                "sector_parts": parts,
            }
        sc_pi["analytical_beta_crit_m_yr_K"] = round(float(7.0 / sc_pi["linear_7.0"]["Pi_multi"]), 2)
        pi_multi_info[sc_lbl] = sc_pi
    out["sector_eta_b_and_pi_multi"] = {"sector_100yr_leverage": sec_eta_info, "multi_sector_Pi": pi_multi_info}

    # 4l. Exact orthogonal 4-way variance decomposition (ARISE-SAI-1.5: ESM x MeltLaw x IceModel x InternalMember)
    # Equal ESM weighting (0.5 CESM2 across all 10 members, 0.5 UKESM1 across all 5 members),
    # using PRIMARY SSP2-4.5-state (2015-2024 anchored) quadratic melt laws!
    sec_map_v = {
        1: ["DML_shelf__300_600", "Amery_EAISW_shelf__300_600", "Wilkes_Aur_shelf__300_600"],
        2: ["Ross_shelf__300_600"],
        3: ["Amundsen_shelf__400_700"],
        4: ["Weddell_shelf__400_700"],
        5: ["AP_Bell_shelf__400_700"],
    }
    bd_v = {"300_600": 450.0, "400_700": 550.0}
    c_recs_v = _build_cesm_mem_records("ARISE-SAI-1.5")
    u_recs_v = _build_uk_mem_records()
    # Keep oar_v, osp_v handles for section 4m below
    udo_v = json.load(open(os.path.join(DATA, "ukesm1_ocn3d.json")))["experiments"]
    oar_v, osp_v = udo_v["arise-sai-1p5"], udo_v["ssp245"]

    def _run_var_decomp(law_list):
        Y_es_all = []
        for rlist in (c_recs_v, u_recs_v):
            arr3 = np.zeros((len(rlist), len(law_list), len(ifl.LARMIP2_MODELS), 3))
            for mi, rec in enumerate(rlist):
                dsmb_v = rec["dsmb"]; dtf_v = rec["dTF_diff"]; dtf_ref_v = rec.get("dTF_ref_h")
                for li, lw in enumerate(law_list):
                    dyn_v = ifl.convolve_larmip2_delta(get_dm_law(dtf_v, lw, dTF_ref_full=dtf_ref_v), rfs_08, ny)
                    for im, mod in enumerate(ifl.LARMIP2_MODELS):
                        arr3[mi, li, im, 0] = dyn_v[mod][i69] + dsmb_v[i69]
                        arr3[mi, li, im, 1] = dyn_v[mod][i100] + dsmb_v[i100]
                        arr3[mi, li, im, 2] = dyn_v[mod][i135] + dsmb_v[i135]
            Y_es_all.append(arr3)
        vd_res = {"laws": law_list}
        for yk, ylbl in ((0, "2069"), (1, "2100"), (2, "2135")):
            Y0, Y1 = Y_es_all[0][:, :, :, yk], Y_es_all[1][:, :, :, yk]
            M_v = np.stack([Y0.mean(axis=0), Y1.mean(axis=0)], axis=0)
            mu_v = float(M_v.mean())
            vt = 0.5 * float(np.mean((Y0 - mu_v) ** 2)) + 0.5 * float(np.mean((Y1 - mu_v) ** 2))
            v_int = 0.5 * float(np.mean(Y0.var(axis=0))) + 0.5 * float(np.mean(Y1.var(axis=0)))
            mE = M_v.mean(axis=(1, 2), keepdims=True); mL = M_v.mean(axis=(0, 2), keepdims=True); mI = M_v.mean(axis=(0, 1), keepdims=True)
            mEL = M_v.mean(axis=2, keepdims=True); mEI = M_v.mean(axis=1, keepdims=True); mLI = M_v.mean(axis=0, keepdims=True)
            vE = float(np.mean((mE - mu_v) ** 2)); vL = float(np.mean((mL - mu_v) ** 2)); vI = float(np.mean((mI - mu_v) ** 2))
            vEL = float(np.mean((mEL - mE - mL + mu_v) ** 2))
            vEI = float(np.mean((mEI - mE - mI + mu_v) ** 2))
            vLI = float(np.mean((mLI - mL - mI + mu_v) ** 2))
            vELI = float(np.mean((M_v - mEL - mEI - mLI + mE + mL + mI - mu_v) ** 2))
            vd_res[ylbl] = {
                "total_sd_mm": round(math.sqrt(vt), 2),
                "sum_check": round((vE + vL + vI + vEL + vEI + vLI + vELI + v_int) / vt, 12),
                "pct_ESM": round(100.0 * vE / vt, 1),
                "pct_melt_law": round(100.0 * vL / vt, 1),
                "pct_ice_model": round(100.0 * vI / vt, 1),
                "pct_ESM_x_melt_law": round(100.0 * vEL / vt, 1),
                "pct_ESM_x_ice": round(100.0 * vEI / vt, 1),
                "pct_melt_law_x_ice": round(100.0 * vLI / vt, 1),
                "pct_3way": round(100.0 * vELI / vt, 1),
                "pct_internal_variability": round(100.0 * v_int / vt, 1),
            }
        return vd_res

    out["variance_decomposition_arise15"] = _run_var_decomp(["MeanAnt_med", "linear_7.0", "linear_11.5", "linear_16.0"])
    out["variance_decomposition_arise15_with_pigl"] = _run_var_decomp(
        ["MeanAnt_med", "MeanAnt_p95", "PIGL_med", "linear_7.0", "linear_11.5", "linear_16.0"]
    )

    # 4m. PISM (n=4) vs non-PISM (n=12) LARMIP-2 subset check & deep-shelf dT vs -dTf(dS) decomposition
    pism_cmp = {}
    for ck_p in (
        "CESM2_obsNorm_2stage_MeanAnt_med_sustained", "CESM2_obsNorm_2stage_MeanAnt_p95_sustained",
        "CESM2_obsNorm_2stage_PIGL_med_sustained", "CESM2_obsNorm_linear70_sustained",
        "CESM2_obsNorm_linear115_sustained", "CESM2_obsNorm_linear160_sustained",
        "CESM2_LOWER05_obsNorm_2stage_MeanAnt_med_sustained", "CESM2_LOWER05_obsNorm_2stage_PIGL_med_sustained",
        "CESM2_LOWER05_obsNorm_linear115_sustained",
        "UKESM1_obsNorm_2stage_MeanAnt_med_sustained", "UKESM1_obsNorm_2stage_PIGL_med_sustained",
        "UKESM1_obsNorm_linear115_sustained", "UKESM1_obsNorm_linear160_sustained",
    ):
        pm_p = {m: v for m, v in s["larmip2"]["cases"][ck_p]["per_model"].items() if m in ifl.LARMIP2_MODELS}
        pv = [v["dSLE_net_2135"] for m, v in pm_p.items() if m.startswith("PISM")]
        nv = [v["dSLE_net_2135"] for m, v in pm_p.items() if not m.startswith("PISM")]
        pism_cmp[ck_p] = {
            "PISM4_values_2135_mm": {m: round(v["dSLE_net_2135"], 2) for m, v in sorted(pm_p.items()) if m.startswith("PISM")},
            "PISM4_med_2135_mm": round(float(np.median(pv)), 2),
            "PISM4_n_worse": int(sum(x > 0 for x in pv)),
            "nonPISM12_med_2135_mm": round(float(np.median(nv)), 2),
            "nonPISM12_n_worse": int(sum(x > 0 for x in nv)),
        }
    dt_ds_cmp = {}
    for exp_d in ("ARISE-SAI-1.5", "LOWER-0.5"):
        oad = json.load(open(os.path.join(DATA, f"cesm2_ocn3d_{exp_d}.json")))["members"]
        ord_ = json.load(open(os.path.join(DATA, "cesm2_ocn3d_CESM2-WACCM-SSP245.json")))["members"]
        md_l = sorted(set(oad) & set(ord_))
        dt_ds_cmp[f"CESM2_{exp_d}"] = {}
        for r, keys in sec_map_v.items():
            dTs, dTfs = [], []
            for m in md_l:
                for sy in sorted(y for y in set(oad[m]["TEMP"]) & set(ord_[m]["TEMP"]) if 2050 <= int(y) <= 2069):
                    for k in keys:
                        dTs.append(oad[m]["TEMP"][sy][k] - ord_[m]["TEMP"][sy][k])
                        dS_v = asa._s_psu(oad[m]["SALT"][sy][k]) - asa._s_psu(ord_[m]["SALT"][sy][k])
                        dTfs.append(0.0575 * dS_v)
            dt_ds_cmp[f"CESM2_{exp_d}"][reg_names_k[r]] = {
                "dT_K": round(float(np.mean(dTs)), 4),
                "neg_dTf_from_dS_K": round(float(np.mean(dTfs)), 4),
                "dS_psu": round(float(np.mean(dTfs) / 0.0575), 4),
            }
    dt_ds_cmp["UKESM1_arise-sai-1p5"] = {}
    for r, keys in sec_map_v.items():
        dTs, dTfs = [], []
        for m in sorted(set(oar_v) & set(osp_v)):
            for sy in sorted(y for y in set(oar_v[m]["thetao"]) & set(osp_v[m]["thetao"]) if 2050 <= int(y) <= 2069):
                for k in keys:
                    dTs.append(oar_v[m]["thetao"][sy][k] - osp_v[m]["thetao"][sy][k])
                    dTfs.append(0.0575 * (oar_v[m]["so"][sy][k] - osp_v[m]["so"][sy][k]))
        dt_ds_cmp["UKESM1_arise-sai-1p5"][reg_names_k[r]] = {
            "dT_K": round(float(np.mean(dTs)), 4),
            "neg_dTf_from_dS_K": round(float(np.mean(dTfs)), 4),
            "dS_psu": round(float(np.mean(dTfs) / 0.0575), 4),
        }
    out["pism_vs_nonpism_and_dT_dS_decomp"] = {"pism4_vs_nonpism12_2135": pism_cmp, "deep_shelf_dT_vs_dS_2050_2069": dt_ds_cmp}

    # 5. Window sensitivity of CESM2 ARISE-1.5 & UKESM1 QICE/P-E
    for wlbl, y0, y1 in [("2035-2049", 2035, 2049), ("2050-2069", 2050, 2069), ("2060-2069", 2060, 2069), ("2035-2069", 2035, 2069)]:
        c_ts = s["cesm2_arise15"]["annual_ts"]["dQICE_60_Gt"]
        u_ts = s["ukesm1"]["annual_ts"]["dP_minus_E"]
        out["window_sensitivity"][wlbl] = {
            "CESM2_ARISE15_dQICE_Gt_yr": round(float(np.mean([v for y, v in zip(c_ts["years"], c_ts["mean"]) if y0 <= y <= y1])), 2),
            "UKESM1_ARISE15_dPE_Gt_yr": round(float(np.mean([v for y, v in zip(u_ts["years"], u_ts["mean"]) if y0 <= y <= y1])), 2),
        }

    # 5b. Exact algebraic decomposition of SSP2-4.5 ocean-warming shift (cross-term vs presday zero-floor clamping)
    #     and member-by-member SSP2-4.5 ocean-warming consistency + BM02/BM04/BM08 check across MeanAnt_p95 & PIGL_med
    quad_decomp = {}
    for sc_key, c_pref in (
        ("CESM2_ARISE15_obsNorm", "CESM2_obsNorm"),
        ("CESM2_LOWER05_obsNorm", "CESM2_LOWER05_obsNorm"),
        ("UKESM1_ARISE15_obsNorm", "UKESM1_obsNorm"),
    ):
        quad_decomp[sc_key] = {}
        for law in ("MeanAnt_med", "MeanAnt_p95", "PIGL_med"):
            g0 = ifl.GAMMA0_ISMIP6[f"nonlocal_{law}"]
            eff_sc = out["effective_2060_2069_sensitivities_ssp245_state"][sc_key][f"2stage_{law}"]
            v_ssp = s["larmip2"]["cases"][f"{c_pref}_2stage_{law}_sustained"]["t_2135"]["dSLE_net_p05_p17_p50_p83_p95_mm"][2]
            v_pre = s["larmip2"]["cases"][f"{c_pref}_2stage_presday_{law}_sustained"]["t_2135"]["dSLE_net_p05_p17_p50_p83_p95_mm"][2]
            sec_d = {}
            for r in range(1, 6):
                rn = reg_names_k[r]
                m0_r = asa.LARMIP_AREA_FRAC_B[r][1] * 1e12 / (ifl.RHO_I * asa.LARMIP_SHELF_AREA_KM2[r] * 1e6)
                tfe = math.sqrt(m0_r / (g0 * ifl.QUAD_PREFAC))
                dssp = eff_sc[rn]["dTF_ssp_warm_K"]
                dsai = eff_sc[rn]["dTF_sai_minus_ssp_K"]
                dm_ssp = g0 * ifl.QUAD_PREFAC * (max(0.0, tfe + dssp + dsai) ** 2 - max(0.0, tfe + dssp) ** 2)
                dm_pre = g0 * ifl.QUAD_PREFAC * (max(0.0, tfe + dsai) ** 2 - tfe ** 2)
                cross = 2.0 * g0 * ifl.QUAD_PREFAC * dssp * dsai
                sec_d[rn] = {
                    "dm_presday_m_yr": round(float(dm_pre), 4),
                    "dm_ssp_state_m_yr": round(float(dm_ssp), 4),
                    "exact_crossterm_m_yr": round(float(cross), 4),
                    "presday_floor_clip_m_yr": round(float((dm_ssp - dm_pre) - cross), 4),
                }
            quad_decomp[sc_key][f"2stage_{law}"] = {
                "2135_shift_mm": round(float(v_ssp - v_pre), 3),
                "sectors_2060_2069": sec_d,
            }
    out["quadratic_ssp245_crossterm_decomp"] = quad_decomp

    # Member-by-member SSP2-4.5 warming consistency (CESM2 n=10 2060-2069 vs 2015-2024; UKESM1 n=5 2050-2069 vs 2015-2024)
    oc_c_ssp_all = json.load(open(os.path.join(DATA, "cesm2_ocn3d_CESM2-WACCM-SSP245.json")))["members"]
    warm_cons = {"CESM2_SSP245_2060_2069_vs_2015_2024_n10": {}, "UKESM1_SSP245_2050_2069_vs_2015_2024_n5": {}}
    for r, keys in sec_map_all.items():
        rn = reg_names_k[r]
        c_vals = []
        for m in sorted(oc_c_ssp_all):
            ys_h = [str(y) for y in range(2015, 2025) if str(y) in oc_c_ssp_all[m]["TEMP"]]
            ys_6 = [y for y in oc_c_ssp_all[m]["TEMP"] if 2060 <= int(y) <= 2069]
            h = float(np.mean([oc_c_ssp_all[m]["TEMP"][sy][k] - ifl.t_freeze_millero(asa._s_psu(oc_c_ssp_all[m]["SALT"][sy][k]), bd_o[k.split("__")[-1]]) for sy in ys_h for k in keys]))
            l = float(np.mean([oc_c_ssp_all[m]["TEMP"][sy][k] - ifl.t_freeze_millero(asa._s_psu(oc_c_ssp_all[m]["SALT"][sy][k]), bd_o[k.split("__")[-1]]) for sy in ys_6 for k in keys]))
            c_vals.append(l - h)
        ca = np.array(c_vals)
        warm_cons["CESM2_SSP245_2060_2069_vs_2015_2024_n10"][rn] = {
            "mean_K": round(float(ca.mean()), 3), "se_K": round(float(ca.std(ddof=1) / math.sqrt(len(ca))), 3),
            "min_K": round(float(ca.min()), 3), "max_K": round(float(ca.max()), 3), "n_pos": int(np.sum(ca > 0)), "n": len(ca),
        }
        if os.path.exists(uh_path):
            uh_w = json.load(open(uh_path))["experiments"]["ssp245"]
            u_vals = []
            for m in sorted(set(osp_v) & set(uh_w)):
                h = float(np.mean([uh_w[m]["thetao"][sy][k] - ifl.t_freeze_millero(uh_w[m]["so"][sy][k], bd_o[k.split("__")[-1]]) for sy in uh_w[m]["thetao"] for k in keys]))
                l = float(np.mean([osp_v[m]["thetao"][sy][k] - ifl.t_freeze_millero(osp_v[m]["so"][sy][k], bd_o[k.split("__")[-1]]) for sy in osp_v[m]["thetao"] for k in keys]))
                u_vals.append(l - h)
            ua = np.array(u_vals)
            warm_cons["UKESM1_SSP245_2050_2069_vs_2015_2024_n5"][rn] = {
                "mean_K": round(float(ua.mean()), 3), "se_K": round(float(ua.std(ddof=1) / math.sqrt(len(ua))), 3),
                "min_K": round(float(ua.min()), 3), "max_K": round(float(ua.max()), 3), "n_pos": int(np.sum(ua > 0)), "n": len(ua),
            }
    out["ssp245_ocean_warming_member_consistency"] = warm_cons

    # BM02/BM04/BM08 linearity across MeanAnt_med, MeanAnt_p95, and PIGL_med (CESM2 ARISE-1.5 & UKESM1, 14 common models)
    bm_all = {}
    for sc_bm, dsmb_bm in (
        ("CESM2_ARISE15_obsNorm", dsmb_cf),
        ("UKESM1_ARISE15_obsNorm", dSLE_u_smb),
    ):
        if sc_bm not in scenario_diff_full:
            continue
        dtf_s_bm = scenario_diff_full[sc_bm]
        dtf_r_bm = scenario_ref_full[sc_bm]
        bm_all[sc_bm] = {}
        for sub_bm in ("MeanAnt_med", "MeanAnt_p95", "PIGL_med"):
            dm_bm = get_dm_2stage(dtf_s_bm, sub_bm, dTF_ref_full=dtf_r_bm)
            bm_all[sc_bm][f"2stage_{sub_bm}"] = {}
            for bm_lbl, rfs_cur in (("BM02", rfs_02), ("BM04", rfs_04), ("BM08", rfs_08)):
                du_bm = ifl.convolve_larmip2_delta(dm_bm, rfs_cur, ny)
                a135 = np.array([du_bm[m][i135] + dsmb_bm[i135] for m in mods_all3])
                bm_all[sc_bm][f"2stage_{sub_bm}"][bm_lbl] = {
                    "2135_med_mm": round(float(np.median(a135)), 3),
                    "2135_n_worse": int(np.sum(a135 > 0)),
                    "n_models": len(mods_all3),
                }
    out["bm_linearity_all_quadratic"] = bm_all

    # 5c. Exact continuous quadratic break-even gamma0_crit at 2135 (SSP2-4.5 state vs frozen present-day)
    #     plus symmetric UKESM1-style 15-yr ramp-to-2050-69-mean protocol applied to CESM2!
    from scipy.optimize import brentq as _brentq
    from scipy.stats import norm as _norm
    be_quad = {}
    for sc_q, sc_ocn in (
        ("CESM2_ARISE15_obsNorm", "CESM2_ARISE15_obsNorm"),
        ("CESM2_LOWER05_obsNorm", "CESM2_LOWER05_obsNorm"),
        ("UKESM1_ARISE15_obsNorm", "UKESM1_ARISE15_obsNorm"),
        ("UKESM1_ARISE15_obsNorm_rf35", "UKESM1_ARISE15_obsNorm"),
        ("UKESM1_ARISE15_obsNorm_rf100", "UKESM1_ARISE15_obsNorm"),
    ):
        if sc_ocn not in scenario_diff_full or sc_q not in out["breakeven_linear_beta"]:
            continue
        smb135_q = out["breakeven_linear_beta"][sc_q]["dSLE_smb_2135_mm"]
        dtf_s_q = np.stack([scenario_diff_full[sc_ocn][r][:i135] for r in range(1, 6)], axis=0)
        dtf_r_q = np.stack([scenario_ref_full[sc_ocn][r][:i135] for r in range(1, 6)], axis=0)

        def _eval_g(g0_val, use_ssp):
            tfe = np.sqrt(m0_vec_mc / (g0_val * ifl.QUAD_PREFAC))[:, None]
            if use_ssp:
                dm = g0_val * ifl.QUAD_PREFAC * (np.maximum(0.0, tfe + dtf_r_q + dtf_s_q) ** 2 - np.maximum(0.0, tfe + dtf_r_q) ** 2)
            else:
                dm = g0_val * ifl.QUAD_PREFAC * (np.maximum(0.0, tfe + dtf_s_q) ** 2 - tfe ** 2)
            return np.einsum("irt,rt->i", W135_mc, dm) + smb135_q

        def _root_med(use_ssp):
            f_m = lambda g: float(np.median(_eval_g(g, use_ssp)))
            if f_m(1000.0) * f_m(5000000.0) > 0:
                return None
            return round(float(_brentq(f_m, 1000.0, 5000000.0, xtol=1.0)), 1)

        g_ssp_med = _root_med(True)
        g_pre_med = _root_med(False)
        g_mods = []
        for ji_q in range(len(ifl.LARMIP2_MODELS)):
            f_j = lambda g, j=ji_q: float(_eval_g(g, True)[j])
            if f_j(1000.0) > 0 and f_j(5000000.0) < 0:
                g_mods.append(float(_brentq(f_j, 1000.0, 5000000.0, xtol=1.0)))
            elif f_j(1000.0) <= 0:
                g_mods.append(0.0)
            else:
                g_mods.append(float("inf"))
        p17_g, p83_g = [round(float(x), 1) if math.isfinite(x) else None for x in np.percentile(g_mods, [16.7, 83.3])]
        ma_cdf = round(float(_norm.cdf((math.log(g_ssp_med) - mu_ln_ma) / sig_ln_ma) * 100.0), 1) if g_ssp_med else None
        pi_cdf = round(float(_norm.cdf((math.log(g_ssp_med) - mu_ln_pi) / (sig_ln_pi_lo if g_ssp_med < 159000.0 else sig_ln_pi_hi)) * 100.0), 1) if g_ssp_med else None
        be_quad[sc_q] = {
            "ssp245_state_gamma0_crit_2135_m_yr": g_ssp_med,
            "ssp245_state_p17_p83_m_yr": [p17_g, p83_g],
            "MeanAnt_lognorm_cdf_pct": ma_cdf,
            "PIGL_splitlognorm_cdf_pct": pi_cdf,
            "presday_frozen_gamma0_crit_2135_m_yr": g_pre_med,
        }
    out["breakeven_quadratic_gamma0"] = be_quad

    # Symmetric UKESM1-style 15-yr ramp to 2050-2069 mean applied to CESM2 (tests temporal-protocol symmetry)
    sym_chk = {}
    ramp_r_sym = np.clip((np.arange(2035, 2070) - 2019.5) / (2059.5 - 2019.5), 0.0, 1.0)
    for exp_sym, sc_sym, mems_sym in (
        ("ARISE-SAI-1.5", "CESM2_ARISE15_obsNorm", [f"{i:03d}" for i in range(1, 11)]),
        ("LOWER-0.5", "CESM2_LOWER05_obsNorm", [f"{i:03d}" for i in range(1, 6)]),
    ):
        oa_sym = json.load(open(os.path.join(DATA, f"cesm2_ocn3d_{exp_sym}.json")))["members"]
        smb135_sym = out["breakeven_linear_beta"][sc_sym]["dSLE_smb_2135_mm"]
        dtf_s_sym = np.zeros((5, i135))
        dtf_r_sym = np.zeros((5, i135))
        for r, keys in sec_map_all.items():
            d50, w50 = [], []
            for m in mems_sym:
                ys_h = [str(y) for y in range(2015, 2025) if str(y) in oc_c_ssp_all[m]["TEMP"]]
                tf_h = float(np.mean([oc_c_ssp_all[m]["TEMP"][sy][k] - ifl.t_freeze_millero(asa._s_psu(oc_c_ssp_all[m]["SALT"][sy][k]), bd_o[k.split("__")[-1]]) for sy in ys_h for k in keys]))
                ys_50 = [y for y in sorted(set(oa_sym[m]["TEMP"]) & set(oc_c_ssp_all[m]["TEMP"])) if 2050 <= int(y) <= 2069]
                d50.append(float(np.mean([
                    (oa_sym[m]["TEMP"][sy][k] - ifl.t_freeze_millero(asa._s_psu(oa_sym[m]["SALT"][sy][k]), bd_o[k.split("__")[-1]]))
                    - (oc_c_ssp_all[m]["TEMP"][sy][k] - ifl.t_freeze_millero(asa._s_psu(oc_c_ssp_all[m]["SALT"][sy][k]), bd_o[k.split("__")[-1]]))
                    for sy in ys_50 for k in keys
                ])))
                w50.append(float(np.mean([
                    (oc_c_ssp_all[m]["TEMP"][sy][k] - ifl.t_freeze_millero(asa._s_psu(oc_c_ssp_all[m]["SALT"][sy][k]), bd_o[k.split("__")[-1]])) - tf_h
                    for sy in ys_50 for k in keys
                ])))
            ds_m, ws_m = float(np.mean(d50)), float(np.mean(w50))
            dtf_s_sym[r - 1] = np.concatenate([ds_m * ramp_uk, np.full(i135 - 35, ds_m)])
            dtf_r_sym[r - 1] = np.concatenate([ws_m * ramp_r_sym, np.full(i135 - 35, ws_m)])
        sym_chk[sc_sym] = {}
        for sub_sym in ("MeanAnt_med", "MeanAnt_p95", "PIGL_med"):
            g0 = ifl.GAMMA0_ISMIP6[f"nonlocal_{sub_sym}"]
            tfe = np.sqrt(m0_vec_mc / (g0 * ifl.QUAD_PREFAC))[:, None]
            dm = g0 * ifl.QUAD_PREFAC * (np.maximum(0.0, tfe + dtf_r_sym + dtf_s_sym) ** 2 - np.maximum(0.0, tfe + dtf_r_sym) ** 2)
            a135 = np.einsum("irt,rt->i", W135_mc, dm) + smb135_sym
            sym_chk[sc_sym][f"2stage_{sub_sym}"] = {
                "2135_med_mm": round(float(np.median(a135)), 3),
                "2135_n_worse": int(np.sum(a135 > 0)),
            }
    out["cesm2_symmetric_ramp_check"] = sym_chk

    # 5d. Exact 2x2 factorial ESM Atmosphere (SMB) vs Southern Ocean forcing swap (CESM2 ARISE-1.5 vs UKESM1),
    #     2D (B0 +-20% x SMB 1900-2500 Gt/yr) sign-boundary sweep, and Leave-One-ESM-Member-Out (Jackknife) stability!
    swap_2x2 = {}
    for law_sw, sfx_sw in (
        ("MeanAnt_med", "2stage_MeanAnt_med_sustained"),
        ("MeanAnt_p95", "2stage_MeanAnt_p95_sustained"),
        ("hybrid", "2stage_hybrid_sustained"),
        ("PIGL_med", "2stage_PIGL_med_sustained"),
        ("linear_7.0", "linear70_sustained"),
        ("linear_11.5", "linear115_sustained"),
        ("linear_16.0", "linear160_sustained"),
    ):
        cc_s = s["larmip2"]["cases"][f"CESM2_obsNorm_{sfx_sw}"]
        uu_s = s["larmip2"]["cases"][f"UKESM1_obsNorm_{sfx_sw}"]
        smb_c_v = cc_s["t_2135"]["dSLE_smb_mm"]
        smb_u_v = uu_s["t_2135"]["dSLE_smb_mm"]
        dyn_c_v = np.array([cc_s["per_model"][m]["dSLE_net_2135"] - smb_c_v for m in ifl.LARMIP2_MODELS])
        dyn_u_v = np.array([uu_s["per_model"][m]["dSLE_net_2135"] - smb_u_v for m in ifl.LARMIP2_MODELS])
        m_cc = float(np.median(dyn_c_v + smb_c_v))
        m_uc = float(np.median(dyn_c_v + smb_u_v))
        m_cu = float(np.median(dyn_u_v + smb_c_v))
        m_uu = float(np.median(dyn_u_v + smb_u_v))
        gap_v = m_uu - m_cc
        d_smb_v = smb_u_v - smb_c_v
        d_ocn_v = float(np.median(dyn_u_v) - np.median(dyn_c_v))
        swap_2x2[law_sw] = {
            "CESM2_smb_CESM2_ocn_mm": round(m_cc, 2),
            "UKESM1_smb_CESM2_ocn_mm": round(m_uc, 2),
            "CESM2_smb_UKESM1_ocn_mm": round(m_cu, 2),
            "UKESM1_smb_UKESM1_ocn_mm": round(m_uu, 2),
            "total_gap_mm": round(gap_v, 2),
            "smb_component_mm": round(d_smb_v, 2),
            "ocean_component_mm": round(d_ocn_v, 2),
            "smb_share_pct": round(100.0 * d_smb_v / gap_v, 1),
            "ocean_share_pct": round(100.0 * d_ocn_v / gap_v, 1),
        }
    out["esm_atm_vs_ocean_swap_2135"] = swap_2x2

    # 2D (B0 +-20% x SMB 1900-2500) sweep and Leave-One-ESM-Member-Out jackknife using exact 101-yr (2035..2135) SMB sum
    def _eval_member_subset_135(recs_list, idxs, law_k, smb_ref_gt=2200.0, b0_sc=1.0):
        # recs_list elements come from _build_cesm_mem_records / _build_uk_mem_records (dsmb already normalized to 2200 Gt/yr!)
        dsmb_m = float(np.mean([recs_list[k]["dsmb"][i135] for k in idxs])) * (smb_ref_gt / asa.AIS_SMB_OBS_GT)
        sai_m = np.mean([np.stack([recs_list[k]["dTF_diff"][r][:i135] for r in range(1, 6)], axis=0) for k in idxs], axis=0)
        ssp_m = np.mean([np.stack([recs_list[k]["dTF_ref_h"][r][:i135] for r in range(1, 6)], axis=0) for k in idxs], axis=0)
        if law_k.startswith("linear_"):
            dm = float(law_k.split("_")[1]) * sai_m
        else:
            g0 = ifl.GAMMA0_ISMIP6[f"nonlocal_{law_k}"]
            tfe = np.sqrt((m0_vec_mc * b0_sc) / (g0 * ifl.QUAD_PREFAC))[:, None]
            dm = g0 * ifl.QUAD_PREFAC * (np.maximum(0.0, tfe + ssp_m + sai_m) ** 2 - np.maximum(0.0, tfe + ssp_m) ** 2)
        arr = np.einsum("irt,rt->i", W135_mc, dm) + dsmb_m
        return float(np.median(arr)), int(np.sum(arr > 0))

    grid_2d, loo_jk = {}, {}
    for sc_j, recs_j in (
        ("CESM2_ARISE15_obsNorm", _build_cesm_mem_records("ARISE-SAI-1.5")),
        ("CESM2_LOWER05_obsNorm", _build_cesm_mem_records("LOWER-0.5")),
        ("UKESM1_ARISE15_obsNorm", _build_uk_mem_records()),
    ):
        all_idx = list(range(len(recs_j)))
        grid_2d[sc_j], loo_jk[sc_j] = {}, {}
        for law_j in ("MeanAnt_med", "MeanAnt_p95", "PIGL_med", "linear_11.5"):
            gvals = []
            for b0s in (0.8, 1.0, 1.2):
                for smb0 in (1900.0, 2200.0, 2500.0):
                    med_g, nw_g = _eval_member_subset_135(recs_j, all_idx, law_j, smb0, b0s)
                    gvals.append({"B0_scale": b0s, "SMB_Gt_yr": smb0, "2135_med_mm": round(med_g, 2), "2135_n_worse": nw_g})
            meds_g = [x["2135_med_mm"] for x in gvals]
            grid_2d[sc_j][law_j] = {
                "range_mm": [min(meds_g), max(meds_g)],
                "n_grid_positive": int(sum(v > 0 for v in meds_g)),
                "n_grid": len(gvals),
                "grid": gvals,
            }
            full_m = _eval_member_subset_135(recs_j, all_idx, law_j)[0]
            j_meds = [round(_eval_member_subset_135(recs_j, [k for k in all_idx if k != drop], law_j)[0], 2) for drop in all_idx]
            loo_jk[sc_j][law_j] = {
                "full_ens_2135_med_mm": round(full_m, 2),
                "loo_range_mm": [min(j_meds), max(j_meds)],
                "loo_n_positive": int(sum(v > 0 for v in j_meds)),
                "n_members": len(all_idx),
            }
    out["baseline_B0_SMB_2d_sweep"] = grid_2d
    out["leave_one_esm_member_out_jackknife"] = loo_jk

    # 6. Check exact global/sector dT, SAM, U10, PDD, QRUNOFF summary table + generate Fig 5
    json.dump(out, open(os.path.join(HERE, "extra_diagnostics.json"), "w"), indent=2)
    make_fig5(s, out)
    print("=== JOINT ESM x 16-LARMIP-2 ENSEMBLE (mm SLE; >0 = SAI INCREASES MASS LOSS) ===")
    for k, v in out["joint_esm_larmip2"].items():
        print(f"  {k:46s} (n={v['n_pairs']:3d}): 2069={v['2069_p05_p17_p50_p83_p95'][2]:+6.2f} [{v['2069_p05_p17_p50_p83_p95'][1]:+6.2f},{v['2069_p05_p17_p50_p83_p95'][3]:+6.2f}] P={v['2069_P_worse']:.2f} | 2135={v['2135_p05_p17_p50_p83_p95'][2]:+6.2f} [{v['2135_p05_p17_p50_p83_p95'][1]:+6.2f},{v['2135_p05_p17_p50_p83_p95'][3]:+6.2f}] P={v['2135_P_worse']:.2f}")
    print("\n=== BM02/BM04/BM08 LINEARITY CHECK ===")
    print(json.dumps(out["bm_linearity"], indent=2))
    print("\n=== MOORE 2024 G6SULFUR-LIKE (-0.30K Am / -0.20K rest, 2-STAGE) ===")
    print(json.dumps(out["extra_2stage_cases"], indent=2))
    print("\n=== IMPLIED LARMIP-2 ETA_B & UNIFORM CHI_CRIT (100 yr) ===")
    print(json.dumps(out["implied_eta_b_100yr"], indent=2))
    print("\n=== BREAK-EVEN UNIFORM LINEAR beta_crit (m/yr/K) ===")
    print(json.dumps(out["breakeven_linear_beta"], indent=2))
    print("\n=== PRIMARY SSP2-4.5-STATE (2015-2024 BASELINE) 2-STAGE QUADRATIC CHECK ===")
    print(json.dumps({"CESM2": out["cesm2_hist_baseline_2stage"], "UKESM1": out["ukesm1_hist_baseline_2stage"]}, indent=2))
    print("\n=== WINDOW SENSITIVITY ===")
    print(json.dumps(out["window_sensitivity"], indent=2))


def make_fig5(s, out):
    """Generate fig5_melt_law_sensitivity_matrix.png:
    Panel A: 2135 net dSLE across primary SSP2-4.5-state quadratic laws, uniform linear laws, & MC protocols.
    Panel B: 2135 SMB vs regional dynamic decomposition under primary SSP2-4.5-state 2-stage MeanAnt_med.
    Panel C: 2135 SMB vs regional dynamic decomposition under uniform linear beta=11.5 m/yr/K."""
    plt.rcParams.update({"font.size": 9.2, "axes.grid": True, "grid.alpha": 0.25})
    fig, axes = plt.subplots(1, 3, figsize=(17.6, 5.6), gridspec_kw={"width_ratios": [1.35, 1.0, 1.0]})

    # Panel A: ordered melt-law rows (primary SSP2-4.5-state quadratic laws first, then uniform linear, then presday ref)
    l2c = s["larmip2"]["cases"]
    mc = out["probabilistic_mc_comparison"]
    rows_spec = [
        ("2-st MeanAnt med\n(SSP2-4.5 state)",
         l2c["CESM2_obsNorm_2stage_MeanAnt_med_sustained"]["t_2135"]["dSLE_net_p05_p17_p50_p83_p95_mm"],
         l2c["CESM2_LOWER05_obsNorm_2stage_MeanAnt_med_sustained"]["t_2135"]["dSLE_net_p05_p17_p50_p83_p95_mm"],
         l2c["UKESM1_obsNorm_2stage_MeanAnt_med_sustained"]["t_2135"]["dSLE_net_p05_p17_p50_p83_p95_mm"]),
        ("2-st MeanAnt MC\n(SSP2-4.5 state)",
         mc["CESM2_ARISE15_obsNorm"]["ISMIP6_MeanAnt_lognorm_hist2015_2024"]["2135_p05_p17_p50_p83_p95"],
         mc["CESM2_LOWER05_obsNorm"]["ISMIP6_MeanAnt_lognorm_hist2015_2024"]["2135_p05_p17_p50_p83_p95"],
         mc["UKESM1_ARISE15_obsNorm"]["ISMIP6_MeanAnt_lognorm_hist2015_2024"]["2135_p05_p17_p50_p83_p95"]),
        ("2-st hybrid\n(SSP2-4.5 state)",
         l2c["CESM2_obsNorm_2stage_hybrid_sustained"]["t_2135"]["dSLE_net_p05_p17_p50_p83_p95_mm"],
         l2c["CESM2_LOWER05_obsNorm_2stage_hybrid_sustained"]["t_2135"]["dSLE_net_p05_p17_p50_p83_p95_mm"],
         l2c["UKESM1_obsNorm_2stage_hybrid_sustained"]["t_2135"]["dSLE_net_p05_p17_p50_p83_p95_mm"]),
        ("2-st MeanAnt p95\n(SSP2-4.5 state)",
         l2c["CESM2_obsNorm_2stage_MeanAnt_p95_sustained"]["t_2135"]["dSLE_net_p05_p17_p50_p83_p95_mm"],
         l2c["CESM2_LOWER05_obsNorm_2stage_MeanAnt_p95_sustained"]["t_2135"]["dSLE_net_p05_p17_p50_p83_p95_mm"],
         l2c["UKESM1_obsNorm_2stage_MeanAnt_p95_sustained"]["t_2135"]["dSLE_net_p05_p17_p50_p83_p95_mm"]),
        ("Uniform linear\nβ = 7.0 m yr⁻¹ K⁻¹",
         l2c["CESM2_obsNorm_linear70_sustained"]["t_2135"]["dSLE_net_p05_p17_p50_p83_p95_mm"],
         l2c["CESM2_LOWER05_obsNorm_linear70_sustained"]["t_2135"]["dSLE_net_p05_p17_p50_p83_p95_mm"],
         l2c["UKESM1_obsNorm_linear70_sustained"]["t_2135"]["dSLE_net_p05_p17_p50_p83_p95_mm"]),
        ("LARMIP-2 U[7,16]\nMC (uniform β)",
         mc["CESM2_ARISE15_obsNorm"]["LARMIP2_U7_16_uniform"]["2135_p05_p17_p50_p83_p95"],
         mc["CESM2_LOWER05_obsNorm"]["LARMIP2_U7_16_uniform"]["2135_p05_p17_p50_p83_p95"],
         mc["UKESM1_ARISE15_obsNorm"]["LARMIP2_U7_16_uniform"]["2135_p05_p17_p50_p83_p95"]),
        ("Uniform linear\nβ = 16.0 m yr⁻¹ K⁻¹",
         l2c["CESM2_obsNorm_linear160_sustained"]["t_2135"]["dSLE_net_p05_p17_p50_p83_p95_mm"],
         l2c["CESM2_LOWER05_obsNorm_linear160_sustained"]["t_2135"]["dSLE_net_p05_p17_p50_p83_p95_mm"],
         l2c["UKESM1_obsNorm_linear160_sustained"]["t_2135"]["dSLE_net_p05_p17_p50_p83_p95_mm"]),
        ("2-st PIGL med\n(SSP2-4.5 state)",
         l2c["CESM2_obsNorm_2stage_PIGL_med_sustained"]["t_2135"]["dSLE_net_p05_p17_p50_p83_p95_mm"],
         l2c["CESM2_LOWER05_obsNorm_2stage_PIGL_med_sustained"]["t_2135"]["dSLE_net_p05_p17_p50_p83_p95_mm"],
         l2c["UKESM1_obsNorm_2stage_PIGL_med_sustained"]["t_2135"]["dSLE_net_p05_p17_p50_p83_p95_mm"]),
        ("Ref: MeanAnt med\n(no SSP2-4.5 warm.)",
         l2c["CESM2_obsNorm_2stage_presday_MeanAnt_med_sustained"]["t_2135"]["dSLE_net_p05_p17_p50_p83_p95_mm"],
         l2c["CESM2_LOWER05_obsNorm_2stage_presday_MeanAnt_med_sustained"]["t_2135"]["dSLE_net_p05_p17_p50_p83_p95_mm"],
         l2c["UKESM1_obsNorm_2stage_presday_MeanAnt_med_sustained"]["t_2135"]["dSLE_net_p05_p17_p50_p83_p95_mm"]),
    ]
    ax0 = axes[0]
    ax0.axvspan(0, 75, color="#ffe8e8", alpha=0.35, zorder=0)
    ax0.axvspan(-340, 0, color="#e8f0ff", alpha=0.35, zorder=0)
    ax0.axvline(0, color="k", lw=1.2, zorder=2)
    y_pos = np.arange(len(rows_spec))[::-1]
    ax0.axhline(0.5, color="#666666", lw=0.9, ls="--", zorder=2)
    sc_styles = [
        ("CESM2 ARISE-1.5", "#1f77b4", "o", +0.23),
        ("CESM2 LOWER-0.5", "#0b3c75", "s",  0.00),
        ("UKESM1 ARISE-1.5", "#d62728", "^", -0.23),
    ]
    for ri, (rlbl, v1, v2, v3) in enumerate(rows_spec):
        yy = y_pos[ri]
        is_ref = ri == len(rows_spec) - 1
        for (slbl, col, mk, dy), vals in zip(sc_styles, (v1, v2, v3)):
            med = vals[2]
            lbl = slbl if ri == 0 else None
            if vals[1] is not None and vals[3] is not None:
                lo, hi = vals[1], vals[3]
                ax0.plot([lo, hi], [yy + dy, yy + dy], color=col, lw=1.6, alpha=(0.45 if is_ref else 0.78), zorder=3)
            ax0.scatter([med], [yy + dy], color=("white" if is_ref else col), marker=mk, s=40,
                        edgecolor=col if is_ref else "k", lw=(1.2 if is_ref else 0.45), label=lbl, zorder=4)
    ax0.set_yticks(y_pos)
    ax0.set_yticklabels([r[0] for r in rows_spec], fontsize=7.8)
    ax0.set_xlim(-340, 72)
    ax0.set_xlabel("2135 Net ΔSLE (mm SLE; >0 = SAI worse, <0 = saves ice)")
    ax0.set_title("A. Sign Dependence Across Basal-Melt Laws (2135, p17–p83)")
    ax0.legend(fontsize=7.6, loc="lower left", framealpha=0.92)

    # Panel B: Regional dynamic decomposition under PRIMARY SSP2-4.5-state 2-stage MeanAnt_med
    ax1 = axes[1]
    dec_q = out["sector_dynamic_decomposition_2135_2stage_hist"]
    be = out["breakeven_linear_beta"]
    cats_q = ["SMB\npen.", "R1\nEAIS", "R2\nRoss", "R3\nAmund.", "R4\nWedd.", "R5\nPen.", "Net\n(MeanAnt)"]
    cx = np.arange(len(cats_q))
    w = 0.25
    for idx, (sck, slbl, col, net_k) in enumerate([
        ("CESM2_ARISE15_obsNorm", "CESM2 ARISE-1.5", "#1f77b4", "CESM2_obsNorm_2stage_MeanAnt_med_sustained"),
        ("CESM2_LOWER05_obsNorm", "CESM2 LOWER-0.5", "#0b3c75", "CESM2_LOWER05_obsNorm_2stage_MeanAnt_med_sustained"),
        ("UKESM1_ARISE15_obsNorm", "UKESM1 ARISE-1.5", "#d62728", "UKESM1_obsNorm_2stage_MeanAnt_med_sustained"),
    ]):
        dq = dec_q[sck]["2stage_MeanAnt_med"]
        smb_v = be[sck]["dSLE_smb_2135_mm"]
        net_v = l2c[net_k]["t_2135"]["dSLE_net_p05_p17_p50_p83_p95_mm"][2]
        vals = [
            smb_v,
            dq["R1_EAIS"]["dSLE_dyn_2135_mm"],
            dq["R2_Ross"]["dSLE_dyn_2135_mm"],
            dq["R3_Amundsen"]["dSLE_dyn_2135_mm"],
            dq["R4_Weddell"]["dSLE_dyn_2135_mm"],
            dq["R5_Peninsula"]["dSLE_dyn_2135_mm"],
            net_v,
        ]
        ax1.bar(cx + (idx - 1) * w, vals, width=w, color=col, edgecolor="k", lw=0.4, label=slbl)
    ax1.axhline(0, color="k", lw=1.2)
    ax1.set_xticks(cx); ax1.set_xticklabels(cats_q, fontsize=7.8)
    ax1.set_ylabel("2135 ΔSLE Contribution (mm SLE)")
    ax1.set_title("B. Primary 2-st MeanAnt_med Budget (SSP2-4.5 State)")
    ax1.legend(fontsize=7.4, loc="lower left", framealpha=0.92)

    # Panel C: Regional dynamic decomposition under uniform linear beta=11.5 m/yr/K
    ax2 = axes[2]
    dec = out["sector_dynamic_decomposition_2135"]
    cats_l = ["SMB\npen.", "R1\nEAIS", "R2\nRoss", "R3\nAmund.", "R4\nWedd.", "R5\nPen.", "Net\n(β=11.5)"]
    for idx, (sck, slbl, col, net_k) in enumerate([
        ("CESM2_ARISE15_obsNorm", "CESM2 ARISE-1.5", "#1f77b4", "CESM2_obsNorm_linear115_sustained"),
        ("CESM2_LOWER05_obsNorm", "CESM2 LOWER-0.5", "#0b3c75", "CESM2_LOWER05_obsNorm_linear115_sustained"),
        ("UKESM1_ARISE15_obsNorm", "UKESM1 ARISE-1.5", "#d62728", "UKESM1_obsNorm_linear115_sustained"),
    ]):
        d = dec[sck]
        smb_v = be[sck]["dSLE_smb_2135_mm"]
        net_v = l2c[net_k]["t_2135"]["dSLE_net_p05_p17_p50_p83_p95_mm"][2]
        vals = [
            smb_v,
            d["R1_EAIS"]["dSLE_dyn_2135_lin115_mm"],
            d["R2_Ross"]["dSLE_dyn_2135_lin115_mm"],
            d["R3_Amundsen"]["dSLE_dyn_2135_lin115_mm"],
            d["R4_Weddell"]["dSLE_dyn_2135_lin115_mm"],
            d["R5_Peninsula"]["dSLE_dyn_2135_lin115_mm"],
            net_v,
        ]
        ax2.bar(cx + (idx - 1) * w, vals, width=w, color=col, edgecolor="k", lw=0.4, label=slbl)
    ax2.axhline(0, color="k", lw=1.2)
    ax2.set_xticks(cx); ax2.set_xticklabels(cats_l, fontsize=7.8)
    ax2.set_ylabel("2135 ΔSLE Contribution (mm SLE)")
    ax2.set_title("C. Uniform Linear Budget (β = 11.5 m yr⁻¹ K⁻¹)")
    ax2.legend(fontsize=7.4, loc="upper right", framealpha=0.92)
    plt.tight_layout()
    plt.savefig(os.path.join(HERE, "fig5_melt_law_sensitivity_matrix.png"), dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    main()
