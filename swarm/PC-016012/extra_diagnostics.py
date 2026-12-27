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

    def get_dm_law(dTF_full, law, b0_scale=1.0, clamp_zero=False):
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
                dm_r[r] = ifl.quadratic_melt_rate(tf_eff + dTF_full[r], g0) - ifl.quadratic_melt_rate(tf_eff, g0)
        return dm_r

    def get_dm_2stage(dTF_full, sub, b0_scale=1.0):
        return get_dm_law(dTF_full, sub, b0_scale=b0_scale)

    # 1. Exact joint ESM-member x 16-LARMIP-2 ensemble (propagates internal climate variability
    #    AND ice-sheet-model structural uncertainty!)
    out = {
        "joint_esm_larmip2": {},
        "extra_2stage_cases": {},
        "bm_linearity": {},
        "sector_melt_sensitivities": {},
        "breakeven_linear_beta": {},
        "sector_dynamic_decomposition_2135": {},
        "cesm2_hist_baseline_2stage": {},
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
        "pism_vs_nonpism_and_dT_dS_decomp": {},
        "linear_zero_floor_check": {},
        "cavity_differentiated_check": {},
        "ukesm1_yearbyyear_tail_check": {},
        "bm_linearity_linear115": {},
        "window_sensitivity": {},
    }

    def eval_joint_cesm(exp_sai, sub="MeanAnt_med", norm_smb=True):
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
            # Member dTF anomaly
            dTF_full = {}
            oys = sorted(y for y in set(oa[m]["TEMP"]) & set(or_[m]["TEMP"]) if 2035 <= int(y) <= 2069)
            oy_f = np.array([int(y) for y in oys], dtype=float)
            for r, keys in sec_map.items():
                vals_y = []
                for sy in oys:
                    vs = []
                    for k in keys:
                        zm = bd[k.split("__")[-1]]
                        sa = asa._s_psu(oa[m]["SALT"][sy][k]); sr = asa._s_psu(or_[m]["SALT"][sy][k])
                        tfa = oa[m]["TEMP"][sy][k] - ifl.t_freeze_millero(sa, zm)
                        tfr = or_[m]["TEMP"][sy][k] - ifl.t_freeze_millero(sr, zm)
                        vs.append(tfa - tfr)
                    vals_y.append(float(np.mean(vs)))
                # For LOWER-0.5 (only 2050-2069 ocean saved), ramp linearly 2035->first year
                if oy_f[0] > 2036:
                    y_grid = np.concatenate([[2035.0], oy_f])
                    v_grid = np.concatenate([[0.0], np.array(vals_y)])
                else:
                    y_grid, v_grid = oy_f, np.array(vals_y)
                d35 = np.interp(np.arange(2035, 2070, dtype=float), y_grid, v_grid)
                dTF_full[r] = np.concatenate([d35, np.full(ny - 35, np.mean(d35[-10:]))])
            dm_r = get_dm_2stage(dTF_full, sub)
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

    def eval_joint_ukesm(sub="MeanAnt_med", norm_smb=True, runoff_frac=0.0):
        da = json.load(open(os.path.join(DATA, "ukesm1_arise_ssp245.json")))["experiments"]
        do = json.load(open(os.path.join(DATA, "ukesm1_ocn3d.json")))["experiments"]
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
            oys = sorted(set(oar[m]["thetao"]) & set(osp[m]["thetao"]))
            for r, keys in sec_map.items():
                vals = []
                for sy in oys:
                    for k in keys:
                        zm = bd[k.split("__")[-1]]
                        tfa = oar[m]["thetao"][sy][k] - ifl.t_freeze_millero(oar[m]["so"][sy][k], zm)
                        tfs = osp[m]["thetao"][sy][k] - ifl.t_freeze_millero(osp[m]["so"][sy][k], zm)
                        vals.append(tfa - tfs)
                d35 = float(np.mean(vals)) * ramp
                dTF_full[r] = np.concatenate([d35, np.full(ny - 35, d35[-1])])
            dm_r = get_dm_2stage(dTF_full, sub)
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

    for sub in ("MeanAnt_med", "PIGL_med", "PIGL_p95", "hybrid", "linear_7.0", "linear_11.5", "linear_16.0"):
        out["joint_esm_larmip2"][f"CESM2_ARISE15_obsNorm_{sub}"] = eval_joint_cesm("ARISE-SAI-1.5", sub, True)
        out["joint_esm_larmip2"][f"CESM2_LOWER05_obsNorm_{sub}"] = eval_joint_cesm("LOWER-0.5", sub, True)
        out["joint_esm_larmip2"][f"UKESM1_ARISE15_obsNorm_{sub}"] = eval_joint_ukesm(sub, True, 0.0)
    out["joint_esm_larmip2"]["UKESM1_ARISE15_obsNorm_rf35_MeanAnt_med"] = eval_joint_ukesm("MeanAnt_med", True, 0.35)
    out["joint_esm_larmip2"]["UKESM1_ARISE15_obsNorm_rf35_PIGL_med"] = eval_joint_ukesm("PIGL_med", True, 0.35)
    out["joint_esm_larmip2"]["UKESM1_ARISE15_obsNorm_rf35_linear_7.0"] = eval_joint_ukesm("linear_7.0", True, 0.35)
    out["joint_esm_larmip2"]["UKESM1_ARISE15_obsNorm_rf35_linear_11.5"] = eval_joint_ukesm("linear_11.5", True, 0.35)
    out["joint_esm_larmip2"]["UKESM1_ARISE15_obsNorm_rf35_linear_16.0"] = eval_joint_ukesm("linear_16.0", True, 0.35)
    out["joint_esm_larmip2"]["UKESM1_ARISE15_obsNorm_rf100_MeanAnt_med"] = eval_joint_ukesm("MeanAnt_med", True, 1.00)
    out["joint_esm_larmip2"]["UKESM1_ARISE15_obsNorm_rf100_linear_16.0"] = eval_joint_ukesm("linear_16.0", True, 1.00)

    # 2. BM02 vs BM04 vs BM08 linearity check (across the 15 models having all 3)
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
    dm_ma = get_dm_2stage(dTF_full_c, "MeanAnt_med")
    dq_c_obs = float(s["cesm2_arise15"]["vars"]["clm.QICE"]["AIS_60_diff"]["mean"]) * (asa.AIS_SMB_OBS_GT / s["cesm2_arise15"]["vars"]["clm.QICE"]["AIS_60_ref"]["mean"])
    dsmb_c = -np.cumsum(np.concatenate([dq_c_obs * ramp35, np.full(ny - 35, dq_c_obs)])) / asa.GT_PER_MM
    for tag, rf in [("BM02", rfs_02), ("BM04", rfs_04), ("BM08", rfs_08)]:
        dyn = ifl.convolve_larmip2_delta(dm_ma, rf, ny)
        v69 = [dyn[m][i69] + dsmb_c[i69] for m in mods_all3]
        v135 = [dyn[m][i135] + dsmb_c[i135] for m in mods_all3]
        out["bm_linearity"][tag] = {
            "n_models": len(mods_all3),
            "2069_med_mm": round(float(np.median(v69)), 3), "2069_P_worse": round(float(np.mean(np.array(v69) > 0)), 3),
            "2135_med_mm": round(float(np.median(v135)), 3), "2135_P_worse": round(float(np.mean(np.array(v135) > 0)), 3),
        }

    # 3. Moore 2024 G6sulfur-like (-0.30 K Amundsen, -0.20 K others) with exact 2-stage MeanAnt_med & PIGL_med!
    dTF_m = {r: np.concatenate([(-0.30 if r == 3 else -0.20) * np.clip((np.arange(2035, 2070) - 2035.0) / 34.0, 0.0, 1.0),
                                np.full(ny - 35, -0.30 if r == 3 else -0.20)]) for r in range(1, 6)}
    for sub in ("MeanAnt_med", "PIGL_med", "hybrid"):
        dyn = ifl.convolve_larmip2_delta(get_dm_2stage(dTF_m, sub), rfs_08, ny)
        v69 = np.array([dyn[m][i69] + dsmb_c[i69] for m in ifl.LARMIP2_MODELS])
        v135 = np.array([dyn[m][i135] + dsmb_c[i135] for m in ifl.LARMIP2_MODELS])
        med_s = np.median(np.array([dyn[m] + dsmb_c for m in ifl.LARMIP2_MODELS]), axis=0)
        tx = next((int(years[k]) for k in range(10, ny) if np.all(med_s[k:] < 0)), None)
        out["extra_2stage_cases"][f"MooreG6sulfur_like_2stage_{sub}"] = {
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
    uo_full = json.load(open(os.path.join(DATA, "ukesm1_ocn3d.json")))["experiments"]
    omems = sorted(set(uo_full["arise-sai-1p5"]) & set(uo_full["ssp245"]))
    bd_uk = {"300_600": 450.0, "400_700": 550.0}
    dTF_uk_yr = {}
    for r, keys in sec_map_all.items():
        yrs_u = sorted(int(y) for y in uo_full["arise-sai-1p5"][omems[0]]["thetao"])
        df_ts = []
        for y in yrs_u:
            sy = str(y)
            va = [float(np.mean([uo_full["arise-sai-1p5"][m]["thetao"][sy][k] - ifl.t_freeze_millero(uo_full["arise-sai-1p5"][m]["so"][sy][k], bd_uk[k.split("__")[-1]]) for k in keys])) for m in omems]
            vs = [float(np.mean([uo_full["ssp245"][m]["thetao"][sy][k] - ifl.t_freeze_millero(uo_full["ssp245"][m]["so"][sy][k], bd_uk[k.split("__")[-1]]) for k in keys])) for m in omems]
            df_ts.append(float(np.mean(va) - np.mean(vs)))
        y_g = np.concatenate([[2035.0], np.array(yrs_u, dtype=float)])
        v_g = np.concatenate([[0.0], np.array(df_ts)])
        d35_u = np.interp(np.arange(2035, 2070, dtype=float), y_g, v_g)
        dTF_uk_yr[r] = np.concatenate([d35_u, np.full(ny - 35, float(np.mean(d35_u[-10:])))])
    dSMB_uk_f = np.concatenate([dPE_uk_norm, np.full(ny - 35, float(np.mean(dPE_uk_norm[-10:])))])
    dSLE_uk_smb = -np.cumsum(dSMB_uk_f) / asa.GT_PER_MM
    for law in ("MeanAnt_med", "PIGL_med", "linear_7.0", "linear_11.5", "linear_16.0"):
        du = ifl.convolve_larmip2_delta(get_dm_law(dTF_uk_yr, law), rfs_08, ny)
        v69 = np.array([du[m][i69] + dSLE_uk_smb[i69] for m in ifl.LARMIP2_MODELS])
        v135 = np.array([du[m][i135] + dSLE_uk_smb[i135] for m in ifl.LARMIP2_MODELS])
        out["ukesm1_yearbyyear_tail_check"][law] = {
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

    # 4d. Historical-baseline-referenced (2015-2024) two-stage quadratic check in CESM2
    dr_o = json.load(open(os.path.join(DATA, "cesm2_ocn3d_CESM2-WACCM-SSP245.json")))["members"]
    bd_o = {"300_600": 450.0, "400_700": 550.0}
    for exp_sai, sc_key in (("ARISE-SAI-1.5", "CESM2_ARISE15_obsNorm"), ("LOWER-0.5", "CESM2_LOWER05_obsNorm")):
        da_o = json.load(open(os.path.join(DATA, f"cesm2_ocn3d_{exp_sai}.json")))["members"]
        mems_o = sorted(set(dr_o) & set(da_o))
        dTF_ref_35, dTF_sai_35, ssp_warm_60s = {}, {}, {}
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
            dTF_sai_35[r] = dTF_ref_35[r] + np.interp(np.arange(2035, 2070, dtype=float), syrs, diffs)
            ssp_warm_60s[f"R{r}_{ifl.LARMIP2_REGIONS[r]}"] = round(float(np.mean(dTF_ref_35[r][-10:])), 3)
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
                ref_f = np.concatenate([dTF_ref_35[r], np.full(ny - 35, float(np.mean(dTF_ref_35[r][-10:])))])
                sai_f = np.concatenate([dTF_sai_35[r], np.full(ny - 35, float(np.mean(dTF_sai_35[r][-10:])))])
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
                "2135_n_worse": int(np.sum(mat_h[:, i135] > 0)),
                "tx_sustained": tx_h,
            }
        out["cesm2_hist_baseline_2stage"][sc_key] = hist_cases

    # 4d-ii. Historical-baseline-referenced (2015-2024) two-stage quadratic check in UKESM1 (real S3 data!)
    uh_path = os.path.join(DATA, "ukesm1_ocn3d_ssp245_hist.json")
    if os.path.exists(uh_path):
        uh_o = json.load(open(uh_path))["experiments"]["ssp245"]
        uo_o = json.load(open(os.path.join(DATA, "ukesm1_ocn3d.json")))["experiments"]
        umems_h = sorted(set(uh_o) & set(uo_o["ssp245"]) & set(uo_o["arise-sai-1p5"]))
        dTF_u_ref_f, dTF_u_sai_f, u_warm_50s, u_warm_60s = {}, {}, {}, {}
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
            dTF_u_sai_f[r] = dTF_u_ref_f[r] + np.concatenate([diff_35, np.full(ny - 35, diff_35[-1])])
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
                "2135_n_worse": int(np.sum(mat_h[:, i135] > 0)),
                "tx_sustained": tx_h,
            }
        out["ukesm1_hist_baseline_2stage"] = uk_hist_cases

    # 4h. Full probabilistic Monte Carlo comparison: LARMIP-2 U[7,16] (uniform & sector-independent)
    #     vs ISMIP6 MeanAnt log-normal gamma_0 (present-day & 2015-2024 historical-anchored)
    rng = np.random.default_rng(42)
    N_MC = 5000
    mu_ln_ma = math.log(14500.0)
    sig_ln_ma = (math.log(21000.0) - math.log(9620.0)) / (2.0 * 1.6448536)
    q_pts = np.array([-1.645, -1.150, -0.842, -0.524, 0.0, 0.524, 0.842, 1.150, 1.645])
    g_pts = np.exp(mu_ln_ma + sig_ln_ma * q_pts)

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

        ma69, ma135, hma69, hma135, hpig69, hpig135 = [], [], [], [], [], []
        for x in mlist:
            for g0 in g_pts:
                dm_p = {}
                for r in range(1, 6):
                    _, B0_r, _, _ = asa.LARMIP_AREA_FRAC_B[r]
                    m0_r = B0_r * 1e12 / (ifl.RHO_I * asa.LARMIP_SHELF_AREA_KM2[r] * 1e6)
                    tf_e = math.sqrt(m0_r / (g0 * ifl.QUAD_PREFAC))
                    dm_p[r] = ifl.quadratic_melt_rate(tf_e + x["dTF_diff"][r], g0) - m0_r
                du = ifl.convolve_larmip2_delta(dm_p, rfs_08, ny)
                for mod in ifl.LARMIP2_MODELS:
                    ma69.append(du[mod][i69] + x["dsmb"][i69]); ma135.append(du[mod][i135] + x["dsmb"][i135])
                if "dTF_ref_h" in x:
                    dm_h = {}
                    for r in range(1, 6):
                        _, B0_r, _, _ = asa.LARMIP_AREA_FRAC_B[r]
                        m0_r = B0_r * 1e12 / (ifl.RHO_I * asa.LARMIP_SHELF_AREA_KM2[r] * 1e6)
                        tf_e = math.sqrt(m0_r / (g0 * ifl.QUAD_PREFAC))
                        dm_h[r] = ifl.quadratic_melt_rate(tf_e + x["dTF_sai_h"][r], g0) - ifl.quadratic_melt_rate(tf_e + x["dTF_ref_h"][r], g0)
                    duh = ifl.convolve_larmip2_delta(dm_h, rfs_08, ny)
                    for mod in ifl.LARMIP2_MODELS:
                        hma69.append(duh[mod][i69] + x["dsmb"][i69]); hma135.append(duh[mod][i135] + x["dsmb"][i135])
            if "dTF_ref_h" in x:
                g0p = ifl.GAMMA0_ISMIP6["nonlocal_PIGL_med"]
                dm_hp = {}
                for r in range(1, 6):
                    _, B0_r, _, _ = asa.LARMIP_AREA_FRAC_B[r]
                    m0_r = B0_r * 1e12 / (ifl.RHO_I * asa.LARMIP_SHELF_AREA_KM2[r] * 1e6)
                    tf_e = math.sqrt(m0_r / (g0p * ifl.QUAD_PREFAC))
                    dm_hp[r] = ifl.quadratic_melt_rate(tf_e + x["dTF_sai_h"][r], g0p) - ifl.quadratic_melt_rate(tf_e + x["dTF_ref_h"][r], g0p)
                duhp = ifl.convolve_larmip2_delta(dm_hp, rfs_08, ny)
                for mod in ifl.LARMIP2_MODELS:
                    hpig69.append(duhp[mod][i69] + x["dsmb"][i69]); hpig135.append(duhp[mod][i135] + x["dsmb"][i135])
        mc_entry = {
            "LARMIP2_U7_16_uniform": _pack_dist(s69_u, s135_u),
            "LARMIP2_U7_16_sector_indep": _pack_dist(s69_s, s135_s),
            "ISMIP6_MeanAnt_lognorm_presday": _pack_dist(ma69, ma135),
        }
        if hma135:
            mc_entry["ISMIP6_MeanAnt_lognorm_hist2015_2024"] = _pack_dist(hma69, hma135)
            mc_entry["ISMIP6_PIGL_med_hist2015_2024"] = _pack_dist(hpig69, hpig135)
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
        for law in ("2stage_MeanAnt_med", "hist_MeanAnt_med", "hist_PIGL_med", "linear_7.0", "linear_11.5", "linear_16.0"):
            ev_res[law] = {}
            for tag, dtf_u, ref_u, sai_u, dsmb_u in (("const2060s", dTF_c5, ref_c5, sai_c5, dsmb_const), ("evolSSP2099", dTF_e5, ref_e5, sai_e5, dsmb_evol)):
                dm_u = {}
                for r in range(1, 6):
                    _, B0_r, _, _ = asa.LARMIP_AREA_FRAC_B[r]
                    m0_r = B0_r * 1e12 / (ifl.RHO_I * asa.LARMIP_SHELF_AREA_KM2[r] * 1e6)
                    if law.startswith("linear_"):
                        dm_u[r] = float(law.split("_")[1]) * dtf_u[r]
                    elif law.startswith("2stage_"):
                        g0 = ifl.GAMMA0_ISMIP6[f"nonlocal_{law[7:]}"]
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
        for law in ("2stage_MeanAnt_med", "hist_MeanAnt_med", "hist_PIGL_med", "linear_7.0", "linear_11.5", "linear_16.0"):
            uev_res[law] = {}
            for tag, dtf_u, ref_u, sai_u, dsmb_u in (("const2060s", dTF_uc, ref_uc, sai_uc, dsmb_uc), ("evolSSP2099", dTF_ue, ref_ue, sai_ue, dsmb_ue)):
                dm_u = {}
                for r in range(1, 6):
                    _, B0_r, _, _ = asa.LARMIP_AREA_FRAC_B[r]
                    m0_r = B0_r * 1e12 / (ifl.RHO_I * asa.LARMIP_SHELF_AREA_KM2[r] * 1e6)
                    if law.startswith("linear_"):
                        dm_u[r] = float(law.split("_")[1]) * dtf_u[r]
                    elif law.startswith("2stage_"):
                        g0 = ifl.GAMMA0_ISMIP6[f"nonlocal_{law[7:]}"]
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
        res_d = {}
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
        return res_d

    def _build_uk_band(bmap, mtag):
        ml = sorted(set(u_o_d["arise-sai-1p5"]) & set(u_o_d["ssp245"]))
        res_d = {}
        for r, prefs in sec_prefs.items():
            b = bmap[r]; zm = bd_all[b]
            ks = [f"{p}_{mtag}__{b}" for p in prefs]
            mv = []
            for m in ml:
                ys_u = sorted(set(u_o_d["arise-sai-1p5"][m]["thetao"]) & set(u_o_d["ssp245"][m]["thetao"]))
                mv.append(float(np.mean([
                    (u_o_d["arise-sai-1p5"][m]["thetao"][y][k] - ifl.t_freeze_millero(u_o_d["arise-sai-1p5"][m]["so"][y][k], zm))
                    - (u_o_d["ssp245"][m]["thetao"][y][k] - ifl.t_freeze_millero(u_o_d["ssp245"][m]["so"][y][k], zm))
                    for y in ys_u for k in ks
                ])))
            d35 = float(np.mean(mv)) * ramp_uk
            res_d[r] = np.concatenate([d35, np.full(ny - 35, d35[-1])])
        return res_d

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
            dtf_f = _build_cesm_band(c_oa_d, dr_o, bmap, mtag) if sc_key == "CESM2_ARISE15_obsNorm" else (
                    _build_cesm_band(c_ol_d, dr_o, bmap, mtag) if sc_key == "CESM2_LOWER05_obsNorm" else _build_uk_band(bmap, mtag))
            c_res = {}
            for law in ("MeanAnt_med", "linear_7.0", "linear_11.5", "linear_16.0"):
                du = ifl.convolve_larmip2_delta(get_dm_law(dtf_f, law), rfs_08, ny)
                a135 = np.array([du[m][i135] + dSLE_smb[i135] for m in ifl.LARMIP2_MODELS])
                c_res[law] = {"2135_med_mm": round(float(np.median(a135)), 3), "2135_n_worse": int(np.sum(a135 > 0))}
            out["depth_band_and_mask_sensitivity"][sc_key][cname] = c_res

        # 4i-v. Power-law cavity melt m ~ TF^p (p=1.0, 1.5, 2.0) & Jourdain local_MeanAnt_med (11100)
        dTF35_b, _ = scenario_forcings[sc_key]
        dtf_b = {r: np.concatenate([dTF35_b[r], np.full(ny - 35, float(np.mean(dTF35_b[r][-10:])))]) for r in range(1, 6)}
        pl_res = {}
        dm_loc = {}
        for r in range(1, 6):
            _, B0_r, _, _ = asa.LARMIP_AREA_FRAC_B[r]
            m0_r = B0_r * 1e12 / (ifl.RHO_I * asa.LARMIP_SHELF_AREA_KM2[r] * 1e6)
            g0_l = ifl.GAMMA0_ISMIP6["local_MeanAnt_med"]
            tf_e = math.sqrt(m0_r / (g0_l * ifl.QUAD_PREFAC))
            dm_loc[r] = ifl.quadratic_melt_rate(tf_e + dtf_b[r], g0_l) - m0_r
        du_l = ifl.convolve_larmip2_delta(dm_loc, rfs_08, ny)
        a_l = np.array([du_l[m][i135] + dSLE_smb[i135] for m in ifl.LARMIP2_MODELS])
        pl_res["local_MeanAnt_med"] = {"2135_med_mm": round(float(np.median(a_l)), 3), "2135_n_worse": int(np.sum(a_l > 0))}
        for p_exp in (1.0, 1.5, 2.0):
            dm_p = {}
            for r in range(1, 6):
                _, B0_r, tf0_obs, _ = asa.LARMIP_AREA_FRAC_B[r]
                m0_r = B0_r * 1e12 / (ifl.RHO_I * asa.LARMIP_SHELF_AREA_KM2[r] * 1e6)
                dm_p[r] = m0_r * ((np.maximum(tf0_obs + dtf_b[r], 0.0) / tf0_obs) ** p_exp - 1.0)
            du_p = ifl.convolve_larmip2_delta(dm_p, rfs_08, ny)
            a_p = np.array([du_p[m][i135] + dSLE_smb[i135] for m in ifl.LARMIP2_MODELS])
            pl_res[f"power_p{p_exp:.1f}"] = {"2135_med_mm": round(float(np.median(a_p)), 3), "2135_n_worse": int(np.sum(a_p > 0))}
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
        sc_pi = {"sustained_dSMB_obsNorm_Gt_yr": round(float(dSMB_tail_Gt), 2)}
        for law_lbl, mode_k, ck_act in (
            ("2stage_MeanAnt_med", "MeanAnt", case_k),
            ("linear_7.0", 7.0, case_k.replace("2stage_MeanAnt_med", "linear70")),
            ("linear_11.5", 11.5, case_k.replace("2stage_MeanAnt_med", "linear115")),
            ("linear_16.0", 16.0, case_k.replace("2stage_MeanAnt_med", "linear160")),
        ):
            parts = {}
            for r in range(1, 6):
                rn = reg_names_k[r]
                dtf_r = dec_d[rn]["dTF_2060_2069_K"]
                if mode_k == "MeanAnt":
                    dB_dTF = out["sector_melt_sensitivities"]["2stage_MeanAnt_med"][rn]["dB_dTF_Gt_yr_K"]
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
    # Equal ESM weighting (0.5 CESM2 across all 10 members, 0.5 UKESM1 across all 5 members)
    sec_map_v = {
        1: ["DML_shelf__300_600", "Amery_EAISW_shelf__300_600", "Wilkes_Aur_shelf__300_600"],
        2: ["Ross_shelf__300_600"],
        3: ["Amundsen_shelf__400_700"],
        4: ["Weddell_shelf__400_700"],
        5: ["AP_Bell_shelf__400_700"],
    }
    bd_v = {"300_600": 450.0, "400_700": 550.0}
    da_v = json.load(open(os.path.join(DATA, "cesm2_land_atm_ARISE-SAI-1.5.json")))["members"]
    dr_v = json.load(open(os.path.join(DATA, "cesm2_land_atm_CESM2-WACCM-SSP245.json")))["members"]
    oa_v = json.load(open(os.path.join(DATA, "cesm2_ocn3d_ARISE-SAI-1.5.json")))["members"]
    or_v = json.load(open(os.path.join(DATA, "cesm2_ocn3d_CESM2-WACCM-SSP245.json")))["members"]
    c_forc_v = []
    for mv in sorted(set(da_v) & set(dr_v) & set(oa_v) & set(or_v)):
        ysa = da_v[mv]["clm"]["QICE"]["years"]; ysr = dr_v[mv]["clm"]["QICE"]["years"]
        refm = float(np.mean([dr_v[mv]["clm"]["QICE"]["sectors"]["AIS_60"][ysr.index(y)] for y in range(2050, 2070)]))
        scv = asa.AIS_SMB_OBS_GT / refm
        dq35 = np.array([(da_v[mv]["clm"]["QICE"]["sectors"]["AIS_60"][ysa.index(y)] -
                          dr_v[mv]["clm"]["QICE"]["sectors"]["AIS_60"][ysr.index(y)]) * scv for y in range(2035, 2070)])
        dsmb_v = -np.cumsum(np.concatenate([dq35, np.full(ny - 35, np.mean(dq35[-10:]))])) / asa.GT_PER_MM
        dtf_v = {}
        oysv = sorted(y for y in set(oa_v[mv]["TEMP"]) & set(or_v[mv]["TEMP"]) if 2035 <= int(y) <= 2069)
        oyfv = np.array([int(y) for y in oysv], dtype=float)
        for r, keys in sec_map_v.items():
            vy = []
            for sy in oysv:
                vs = []
                for k in keys:
                    zm = bd_v[k.split("__")[-1]]
                    vs.append((oa_v[mv]["TEMP"][sy][k] - ifl.t_freeze_millero(asa._s_psu(oa_v[mv]["SALT"][sy][k]), zm)) -
                              (or_v[mv]["TEMP"][sy][k] - ifl.t_freeze_millero(asa._s_psu(or_v[mv]["SALT"][sy][k]), zm)))
                vy.append(float(np.mean(vs)))
            d35 = np.interp(np.arange(2035, 2070, dtype=float), oyfv, np.array(vy))
            dtf_v[r] = np.concatenate([d35, np.full(ny - 35, np.mean(d35[-10:]))])
        c_forc_v.append((dsmb_v, dtf_v))
    uda_v = json.load(open(os.path.join(DATA, "ukesm1_arise_ssp245.json")))["experiments"]
    udo_v = json.load(open(os.path.join(DATA, "ukesm1_ocn3d.json")))["experiments"]
    ar_v, sp_v = uda_v["arise-sai-1p5"], uda_v["ssp245"]
    oar_v, osp_v = udo_v["arise-sai-1p5"], udo_v["ssp245"]
    ramp_v = np.clip((np.arange(2035, 2070) - 2035.0) / 15.0, 0.0, 1.0)
    u_forc_v = []
    for mv in sorted(set(ar_v) & set(sp_v) & set(oar_v) & set(osp_v)):
        ya = ar_v[mv]["pr"]["years"]; ys_ = sp_v[mv]["pr"]["years"]
        pea = [ar_v[mv]["pr"]["series"]["AIS_60_land"][ya.index(y)] - ar_v[mv]["evspsbl"]["series"]["AIS_60_land"][ya.index(y)] for y in range(2035, 2070)]
        pes = [sp_v[mv]["pr"]["series"]["AIS_60_land"][ys_.index(y)] - sp_v[mv]["evspsbl"]["series"]["AIS_60_land"][ys_.index(y)] for y in range(2035, 2070)]
        scv = asa.AIS_SMB_OBS_GT / float(np.mean(pes[15:]))
        dq35 = (np.array(pea) - np.array(pes)) * scv
        dsmb_v = -np.cumsum(np.concatenate([dq35, np.full(ny - 35, np.mean(dq35[-10:]))])) / asa.GT_PER_MM
        dtf_v = {}
        oysv = sorted(set(oar_v[mv]["thetao"]) & set(osp_v[mv]["thetao"]))
        for r, keys in sec_map_v.items():
            vs = []
            for sy in oysv:
                for k in keys:
                    zm = bd_v[k.split("__")[-1]]
                    vs.append((oar_v[mv]["thetao"][sy][k] - ifl.t_freeze_millero(oar_v[mv]["so"][sy][k], zm)) -
                              (osp_v[mv]["thetao"][sy][k] - ifl.t_freeze_millero(osp_v[mv]["so"][sy][k], zm)))
            d35 = float(np.mean(vs)) * ramp_v
            dtf_v[r] = np.concatenate([d35, np.full(ny - 35, d35[-1])])
        u_forc_v.append((dsmb_v, dtf_v))
    laws_v = ["MeanAnt_med", "linear_7.0", "linear_11.5", "linear_16.0"]
    # Precompute full member x law x ice-model tensors once across all years
    Y_es_all = []
    for flist in (c_forc_v, u_forc_v):
        arr3 = np.zeros((len(flist), len(laws_v), len(ifl.LARMIP2_MODELS), 3))
        for mi, (dsmb_v, dtf_v) in enumerate(flist):
            for li, lw in enumerate(laws_v):
                dyn_v = ifl.convolve_larmip2_delta(get_dm_law(dtf_v, lw), rfs_08, ny)
                for im, mod in enumerate(ifl.LARMIP2_MODELS):
                    arr3[mi, li, im, 0] = dyn_v[mod][i69] + dsmb_v[i69]
                    arr3[mi, li, im, 1] = dyn_v[mod][i100] + dsmb_v[i100]
                    arr3[mi, li, im, 2] = dyn_v[mod][i135] + dsmb_v[i135]
        Y_es_all.append(arr3)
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
        out["variance_decomposition_arise15"][ylbl] = {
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

    # 4m. PISM (n=4) vs non-PISM (n=12) LARMIP-2 subset check & deep-shelf dT vs -dTf(dS) decomposition
    pism_cmp = {}
    for ck_p in (
        "CESM2_obsNorm_2stage_MeanAnt_med_sustained", "CESM2_obsNorm_linear70_sustained",
        "CESM2_obsNorm_linear115_sustained", "CESM2_obsNorm_linear160_sustained",
        "CESM2_LOWER05_obsNorm_2stage_MeanAnt_med_sustained", "CESM2_LOWER05_obsNorm_linear115_sustained",
        "UKESM1_obsNorm_2stage_MeanAnt_med_sustained", "UKESM1_obsNorm_linear115_sustained",
        "UKESM1_obsNorm_linear160_sustained",
    ):
        pm_p = {m: v for m, v in s["larmip2"]["cases"][ck_p]["per_model"].items() if m in ifl.LARMIP2_MODELS}
        pv = [v["dSLE_net_2135"] for m, v in pm_p.items() if m.startswith("PISM")]
        nv = [v["dSLE_net_2135"] for m, v in pm_p.items() if not m.startswith("PISM")]
        pism_cmp[ck_p] = {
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
    print("\n=== CESM2 HISTORICAL-BASELINE (2015-2024) 2-STAGE QUADRATIC CHECK ===")
    print(json.dumps(out["cesm2_hist_baseline_2stage"], indent=2))
    print("\n=== WINDOW SENSITIVITY ===")
    print(json.dumps(out["window_sensitivity"], indent=2))


def make_fig5(s, out):
    """Generate fig5_melt_law_sensitivity_matrix.png:
    Panel A: 2135 net dSLE across basal-melt laws, baseline anchoring, and probabilistic protocols.
    Panel B: 2135 SMB vs regional dynamic decomposition under uniform linear beta=11.5 m/yr/K."""
    plt.rcParams.update({"font.size": 9.5, "axes.grid": True, "grid.alpha": 0.25})
    fig, axes = plt.subplots(1, 2, figsize=(15.2, 5.6), gridspec_kw={"width_ratios": [1.22, 1.0]})

    # Panel A: ordered melt-law rows (from calibrated MeanAnt down to uniform linear & hist PIGL)
    l2c = s["larmip2"]["cases"]
    mc = out["probabilistic_mc_comparison"]
    ch = out["cesm2_hist_baseline_2stage"]
    uh = out["ukesm1_hist_baseline_2stage"]
    cav = out["cavity_differentiated_check"]
    rows_spec = [
        ("2-st MeanAnt (pres-day, MC)",
         mc["CESM2_ARISE15_obsNorm"]["ISMIP6_MeanAnt_lognorm_presday"]["2135_p05_p17_p50_p83_p95"],
         mc["CESM2_LOWER05_obsNorm"]["ISMIP6_MeanAnt_lognorm_presday"]["2135_p05_p17_p50_p83_p95"],
         mc["UKESM1_ARISE15_obsNorm"]["ISMIP6_MeanAnt_lognorm_presday"]["2135_p05_p17_p50_p83_p95"]),
        ("Cavity-diff linear (1.5–14)",
         [None, None, cav["CESM2_ARISE15_obsNorm"]["cavity_diff_linear"]["2135_med_mm"], None, None],
         [None, None, cav["CESM2_LOWER05_obsNorm"]["cavity_diff_linear"]["2135_med_mm"], None, None],
         [None, None, cav["UKESM1_ARISE15_obsNorm"]["cavity_diff_linear"]["2135_med_mm"], None, None]),
        ("2-st MeanAnt (2015–24, MC)",
         mc["CESM2_ARISE15_obsNorm"]["ISMIP6_MeanAnt_lognorm_hist2015_2024"]["2135_p05_p17_p50_p83_p95"],
         mc["CESM2_LOWER05_obsNorm"]["ISMIP6_MeanAnt_lognorm_hist2015_2024"]["2135_p05_p17_p50_p83_p95"],
         mc["UKESM1_ARISE15_obsNorm"]["ISMIP6_MeanAnt_lognorm_hist2015_2024"]["2135_p05_p17_p50_p83_p95"]),
        ("2-st hybrid (2015–24)",
         [None, None, ch["CESM2_ARISE15_obsNorm"]["2stage_hybrid"]["2135_med_mm"], None, None],
         [None, None, ch["CESM2_LOWER05_obsNorm"]["2stage_hybrid"]["2135_med_mm"], None, None],
         [None, None, uh["2stage_hybrid"]["2135_med_mm"], None, None]),
        ("2-st MeanAnt p95 (2015–24)",
         [None, None, ch["CESM2_ARISE15_obsNorm"]["2stage_MeanAnt_p95"]["2135_med_mm"], None, None],
         [None, None, ch["CESM2_LOWER05_obsNorm"]["2stage_MeanAnt_p95"]["2135_med_mm"], None, None],
         [None, None, uh["2stage_MeanAnt_p95"]["2135_med_mm"], None, None]),
        ("Uniform linear β = 7.0",
         l2c["CESM2_obsNorm_linear70_sustained"]["t_2135"]["dSLE_net_p05_p17_p50_p83_p95_mm"],
         l2c["CESM2_LOWER05_obsNorm_linear70_sustained"]["t_2135"]["dSLE_net_p05_p17_p50_p83_p95_mm"],
         l2c["UKESM1_obsNorm_linear70_sustained"]["t_2135"]["dSLE_net_p05_p17_p50_p83_p95_mm"]),
        ("LARMIP-2 U[7,16] MC",
         mc["CESM2_ARISE15_obsNorm"]["LARMIP2_U7_16_uniform"]["2135_p05_p17_p50_p83_p95"],
         mc["CESM2_LOWER05_obsNorm"]["LARMIP2_U7_16_uniform"]["2135_p05_p17_p50_p83_p95"],
         mc["UKESM1_ARISE15_obsNorm"]["LARMIP2_U7_16_uniform"]["2135_p05_p17_p50_p83_p95"]),
        ("Uniform linear β = 16.0",
         l2c["CESM2_obsNorm_linear160_sustained"]["t_2135"]["dSLE_net_p05_p17_p50_p83_p95_mm"],
         l2c["CESM2_LOWER05_obsNorm_linear160_sustained"]["t_2135"]["dSLE_net_p05_p17_p50_p83_p95_mm"],
         l2c["UKESM1_obsNorm_linear160_sustained"]["t_2135"]["dSLE_net_p05_p17_p50_p83_p95_mm"]),
        ("2-st PIGL med (2015–24)",
         [None, None, ch["CESM2_ARISE15_obsNorm"]["2stage_PIGL_med"]["2135_med_mm"], None, None],
         [None, None, ch["CESM2_LOWER05_obsNorm"]["2stage_PIGL_med"]["2135_med_mm"], None, None],
         [None, None, uh["2stage_PIGL_med"]["2135_med_mm"], None, None]),
    ]
    ax0 = axes[0]
    ax0.axvspan(0, 75, color="#ffe8e8", alpha=0.35, zorder=0)
    ax0.axvspan(-205, 0, color="#e8f0ff", alpha=0.35, zorder=0)
    ax0.axvline(0, color="k", lw=1.2, zorder=2)
    y_pos = np.arange(len(rows_spec))[::-1]
    sc_styles = [
        ("CESM2 ARISE-1.5", "#1f77b4", "o", +0.22),
        ("CESM2 LOWER-0.5", "#0b3c75", "s",  0.00),
        ("UKESM1 ARISE-1.5", "#d62728", "^", -0.22),
    ]
    for ri, (rlbl, v1, v2, v3) in enumerate(rows_spec):
        yy = y_pos[ri]
        for (slbl, col, mk, dy), vals in zip(sc_styles, (v1, v2, v3)):
            med = vals[2]
            lbl = slbl if ri == 0 else None
            if vals[1] is not None and vals[3] is not None:
                lo = vals[1]
                hi = vals[3]
                ax0.plot([lo, hi], [yy + dy, yy + dy], color=col, lw=1.8, alpha=0.75, zorder=3)
            ax0.scatter([med], [yy + dy], color=col, marker=mk, s=42, edgecolor="k", lw=0.4, label=lbl, zorder=4)
    ax0.set_yticks(y_pos)
    ax0.set_yticklabels([r[0] for r in rows_spec], fontsize=8.3)
    ax0.set_xlim(-202, 72)
    ax0.set_xlabel("2135 Net ΔSLE (mm SLE; >0 = SAI increases loss, <0 = SAI saves ice)")
    ax0.set_title("A. Sign Dependence Across Basal-Melt Laws & Anchoring (2135)")
    ax0.legend(fontsize=8, loc="upper left", framealpha=0.92)

    # Panel B: Regional dynamic decomposition (beta=11.5 m/yr/K) vs SMB penalty at 2135
    ax1 = axes[1]
    dec = out["sector_dynamic_decomposition_2135"]
    be = out["breakeven_linear_beta"]
    cats = ["SMB\npenalty", "R1\nEAIS", "R2\nRoss", "R3\nAmund.", "R4\nWeddell", "R5\nPenins.", "Net\n(β=11.5)"]
    cx = np.arange(len(cats))
    w = 0.25
    for idx, (sck, slbl, col) in enumerate([
        ("CESM2_ARISE15_obsNorm", "CESM2 ARISE-1.5", "#1f77b4"),
        ("CESM2_LOWER05_obsNorm", "CESM2 LOWER-0.5", "#0b3c75"),
        ("UKESM1_ARISE15_obsNorm", "UKESM1 ARISE-1.5", "#d62728"),
    ]):
        d = dec[sck]
        smb_v = be[sck]["dSLE_smb_2135_mm"]
        net_k = {"CESM2_ARISE15_obsNorm": "CESM2_obsNorm_linear115_sustained",
                 "CESM2_LOWER05_obsNorm": "CESM2_LOWER05_obsNorm_linear115_sustained",
                 "UKESM1_ARISE15_obsNorm": "UKESM1_obsNorm_linear115_sustained"}[sck]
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
        ax1.bar(cx + (idx - 1) * w, vals, width=w, color=col, edgecolor="k", lw=0.4, label=slbl)
    ax1.axhline(0, color="k", lw=1.2)
    ax1.set_xticks(cx); ax1.set_xticklabels(cats, fontsize=8.2)
    ax1.set_ylabel("2135 ΔSLE Contribution (mm SLE)")
    ax1.set_title("B. SMB vs Regional Dynamic Budget (Uniform Linear β = 11.5)")
    ax1.legend(fontsize=8, loc="upper right", framealpha=0.92)
    plt.tight_layout()
    plt.savefig(os.path.join(HERE, "fig5_melt_law_sensitivity_matrix.png"), dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    main()
