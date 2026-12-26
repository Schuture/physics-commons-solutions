#!/usr/bin/env python3
"""Additional diagnostics & joint ESM x Ice-Sheet-Model uncertainty propagation
for PC-016012. Reads only saved compact JSON files in data/ and results_summary.json."""
import os, sys, json, math
import numpy as np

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

    def get_dm_2stage(dTF_full, sub, b0_scale=1.0):
        dm_r = {}
        for r in range(1, 6):
            _, B0_r, _, _ = asa.LARMIP_AREA_FRAC_B[r]
            m0_r = (B0_r * b0_scale) * 1e12 / (ifl.RHO_I * asa.LARMIP_SHELF_AREA_KM2[r] * 1e6)
            g0 = ifl.GAMMA0_ISMIP6["nonlocal_PIGL_med"] if (sub == "hybrid" and r == 3) else (
                ifl.GAMMA0_ISMIP6["nonlocal_MeanAnt_med"] if sub == "hybrid" else ifl.GAMMA0_ISMIP6[f"nonlocal_{sub}"]
            )
            tf_eff = math.sqrt(m0_r / (g0 * ifl.QUAD_PREFAC))
            dm_r[r] = ifl.quadratic_melt_rate(tf_eff + dTF_full[r], g0) - ifl.quadratic_melt_rate(tf_eff, g0)
        return dm_r

    # 1. Exact joint ESM-member x 16-LARMIP-2 ensemble (propagates internal climate variability
    #    AND ice-sheet-model structural uncertainty!)
    out = {"joint_esm_larmip2": {}, "extra_2stage_cases": {}, "bm_linearity": {}, "implied_eta_b": {}, "window_sensitivity": {}}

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

    for sub in ("MeanAnt_med", "PIGL_med", "PIGL_p95", "hybrid"):
        out["joint_esm_larmip2"][f"CESM2_ARISE15_obsNorm_{sub}"] = eval_joint_cesm("ARISE-SAI-1.5", sub, True)
        out["joint_esm_larmip2"][f"CESM2_LOWER05_obsNorm_{sub}"] = eval_joint_cesm("LOWER-0.5", sub, True)
        out["joint_esm_larmip2"][f"UKESM1_ARISE15_obsNorm_{sub}"] = eval_joint_ukesm(sub, True, 0.0)
    out["joint_esm_larmip2"]["UKESM1_ARISE15_obsNorm_rf35_MeanAnt_med"] = eval_joint_ukesm("MeanAnt_med", True, 0.35)
    out["joint_esm_larmip2"]["UKESM1_ARISE15_obsNorm_rf35_PIGL_med"] = eval_joint_ukesm("PIGL_med", True, 0.35)
    out["joint_esm_larmip2"]["UKESM1_ARISE15_obsNorm_rf100_MeanAnt_med"] = eval_joint_ukesm("MeanAnt_med", True, 1.00)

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
    out["implied_eta_b_100yr"] = {
        "cum_B_Gt_100yr_for_1myr": round(cum_B_Gt_100, 1),
        "p05_p17_p50_p83_p95": [round(float(x), 4) for x in np.percentile(etas, [5, 16.7, 50, 83.3, 95])],
        "min_model": (min(zip(etas, ifl.LARMIP2_MODELS))[1], round(min(etas), 4)),
        "max_model": (max(zip(etas, ifl.LARMIP2_MODELS))[1], round(max(etas), 4)),
        # Implied chi_crit for uniform cooling under 2stage MeanAnt_med (dB/dTF=3863 Gt/yr/K) vs dS/dTa=132 Gt/yr/K:
        "implied_uniform_chi_crit_MeanAnt_p50": round(132.0 / (3862.9 * float(np.median(etas))), 3),
        "implied_uniform_chi_crit_PIGL_p50": round(132.0 / (12791.7 * float(np.median(etas))), 3),
        "implied_uniform_chi_crit_MeanAnt_p83": round(132.0 / (3862.9 * float(np.percentile(etas, 83.3))), 3),
        "implied_uniform_chi_crit_MeanAnt_p95": round(132.0 / (3862.9 * float(np.percentile(etas, 95))), 3),
    }

    # 5. Window sensitivity of CESM2 ARISE-1.5 & UKESM1 QICE/P-E
    for wlbl, y0, y1 in [("2035-2049", 2035, 2049), ("2050-2069", 2050, 2069), ("2060-2069", 2060, 2069), ("2035-2069", 2035, 2069)]:
        c_ts = s["cesm2_arise15"]["annual_ts"]["dQICE_60_Gt"]
        u_ts = s["ukesm1"]["annual_ts"]["dP_minus_E"]
        out["window_sensitivity"][wlbl] = {
            "CESM2_ARISE15_dQICE_Gt_yr": round(float(np.mean([v for y, v in zip(c_ts["years"], c_ts["mean"]) if y0 <= y <= y1])), 2),
            "UKESM1_ARISE15_dPE_Gt_yr": round(float(np.mean([v for y, v in zip(u_ts["years"], u_ts["mean"]) if y0 <= y <= y1])), 2),
        }

    # 6. Check exact global/sector dT, SAM, U10, PDD, QRUNOFF summary table
    json.dump(out, open(os.path.join(HERE, "extra_diagnostics.json"), "w"), indent=2)
    print("=== JOINT ESM x 16-LARMIP-2 ENSEMBLE (mm SLE; >0 = SAI INCREASES MASS LOSS) ===")
    for k, v in out["joint_esm_larmip2"].items():
        print(f"  {k:46s} (n={v['n_pairs']:3d}): 2069={v['2069_p05_p17_p50_p83_p95'][2]:+6.2f} [{v['2069_p05_p17_p50_p83_p95'][1]:+6.2f},{v['2069_p05_p17_p50_p83_p95'][3]:+6.2f}] P={v['2069_P_worse']:.2f} | 2135={v['2135_p05_p17_p50_p83_p95'][2]:+6.2f} [{v['2135_p05_p17_p50_p83_p95'][1]:+6.2f},{v['2135_p05_p17_p50_p83_p95'][3]:+6.2f}] P={v['2135_P_worse']:.2f}")
    print("\n=== BM02/BM04/BM08 LINEARITY CHECK ===")
    print(json.dumps(out["bm_linearity"], indent=2))
    print("\n=== MOORE 2024 G6SULFUR-LIKE (-0.30K Am / -0.20K rest, 2-STAGE) ===")
    print(json.dumps(out["extra_2stage_cases"], indent=2))
    print("\n=== IMPLIED LARMIP-2 ETA_B & UNIFORM CHI_CRIT (100 yr) ===")
    print(json.dumps(out["implied_eta_b_100yr"], indent=2))
    print("\n=== WINDOW SENSITIVITY ===")
    print(json.dumps(out["window_sensitivity"], indent=2))


if __name__ == "__main__":
    main()
