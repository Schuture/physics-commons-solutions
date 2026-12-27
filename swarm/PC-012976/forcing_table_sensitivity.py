#!/usr/bin/env python3
"""
Traceable Method A lookup-table sensitivity and sign-stability audit for PC-012976.

Evaluates all 14 global parcel-ensemble configurations (9 in data/study_results.json
+ 5 in data/matched_tau.json) across:
  - Defensible traceable Beer et al. (2024) vector-extracted tables:
      * vec_3band_fhom       (primary: exact 64-lat Gaussian averages over SH/TR/NH)
      * vec_5band_fhom       (separates 60-90 deg polar from 30-60 deg midlatitudes)
      * vec_6band_fhom       (separates |lat|<=15 TTL, 15-30 subtropics, 30-60, 60-90)
      * sig95_zero_fhom      (3-band keeping >=95%-significant Fig. 8 latitudes, 0 elsewhere)
      * vec_3band_bandavg    (band-averaged f_hom mapped once per SH/TR/NH band)
      * fig7_global_regime   (Beer Fig. 7 global ERF(f_hom) applied per regime)
      * fig7_global_mean     (Beer Fig. 7 global ERF(f_hom) applied to area-mean f_hom)
      * vec_3band_wrms / vec_5band_wrms / vec_6band_wrms (w_rms mapping, 0% clipping)
  - Legacy audit tables from initial submission:
      * legacy_raster_sig_on_v1fhom   (incomplete colored-only raster ERF on v1 f_hom)
      * legacy_raster_sig_on_vec3fhom (incomplete colored-only raster ERF on vec3 f_hom)
      * legacy_rf_py_v1               (initial hand-adjusted radiative_forcing.py table)
  - Independent Method B (two-stream RT, unconditional 2 h and in-cloud metrics)

Also computes:
  - Area-weighted vs number-weighted global f_hom decomposition (orographic vs non-orographic)
  - SH_polar Monte Carlo sensitivity (n=250 vs n=2000 from convergence_hom.json) on KP19_mid
  - Exact vec_3band clip fractions and segment Jacobians (dERF/df_hom)
  - Optional --update-study flag to sync Method A fields in study_results.json & matched_tau.json
"""
import argparse, json, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import radiative_forcing as rf

CONFIG_ORDER = [
    "ref_EMAC", "ref_EMAC_sig5",
    "nGW_KP19_lo", "nGW_KP19_mid", "nGW_KP19_hi",
    "nGW_OU30_mid", "nGW_Nfilt_mid", "nGW_KP19_2ta",
    "nGW_FL21_lo", "nGW_FL21_mid", "nGW_FL21_hi",
    "nGW_Burst_mid", "nGW_KP19_noAmSu", "nGW_KP19_onset",
]

DEFENSIBLE_ZONAL_FHOM = ["vec_3band_fhom", "vec_5band_fhom", "vec_6band_fhom", "sig95_zero_fhom"]
DEFENSIBLE_ALL_FHOM = DEFENSIBLE_ZONAL_FHOM + ["vec_3band_bandavg", "fig7_global_regime", "fig7_global_mean"]
DEFENSIBLE_ALL_WRMS = ["vec_3band_wrms", "vec_5band_wrms", "vec_6band_wrms"]
DEFENSIBLE_ALL_METHODA = DEFENSIBLE_ALL_FHOM + DEFENSIBLE_ALL_WRMS
LEGACY_TABLES = ["legacy_raster_sig_on_v1fhom", "legacy_raster_sig_on_vec3fhom", "legacy_rf_py_v1"]


def eval_per_regime_fhom(cfg_data, regimes, table, override_fhom=None):
    scheme = rf.BEER_TABLES[table]["scheme"]
    tot = 0.0
    band_sum = {"SH": 0.0, "TR": 0.0, "NH": 0.0}
    band_area = {"SH": 0.0, "TR": 0.0, "NH": 0.0}
    clip_lo = clip_hi = 0.0
    for r in regimes:
        rid = r["id"]
        ar = r["area"]
        fh = override_fhom[rid] if (override_fhom and rid in override_fhom) else cfg_data[rid]["INP"]["f_hom_num_wt"]
        b = rf.regime_band_for_scheme(rid, r["band"], scheme)
        xs, _ = rf._monotone_xy(rf.BEER_TABLES[table]["f_hom"][b], rf.BEER_TABLES[table]["ERF"][b])
        if fh <= xs[0]:
            clip_lo += ar
        if fh >= xs[-1]:
            clip_hi += ar
        e = rf.interp_beer_erf_from_fhom(b, fh, False, table=table)
        tot += ar * e
        band_sum[r["band"]] += ar * e
        band_area[r["band"]] += ar
    bands = {bd: band_sum[bd] / band_area[bd] for bd in ("SH", "TR", "NH")}
    return float(tot), bands, float(clip_lo), float(clip_hi)


def eval_bandavg_fhom(cfg_data, regimes, table="vec_3band", override_fhom=None):
    scheme = rf.BEER_TABLES[table]["scheme"]
    b_ar = {}
    b_fh = {}
    for r in regimes:
        rid = r["id"]
        b = rf.regime_band_for_scheme(rid, r["band"], scheme)
        fh = override_fhom[rid] if (override_fhom and rid in override_fhom) else cfg_data[rid]["INP"]["f_hom_num_wt"]
        b_ar[b] = b_ar.get(b, 0.0) + r["area"]
        b_fh[b] = b_fh.get(b, 0.0) + r["area"] * fh
    tot = 0.0
    for b, ar in b_ar.items():
        tot += ar * rf.interp_beer_erf_from_fhom(b, b_fh[b] / ar, False, table=table)
    return float(tot)


def eval_per_regime_wrms(cfg_data, regimes, table="vec_3band"):
    scheme = rf.BEER_TABLES[table]["scheme"]
    tot = 0.0
    band_sum = {"SH": 0.0, "TR": 0.0, "NH": 0.0}
    band_area = {"SH": 0.0, "TR": 0.0, "NH": 0.0}
    for r in regimes:
        ar = r["area"]
        b = rf.regime_band_for_scheme(r["id"], r["band"], scheme)
        e = rf.interp_beer_erf(b, cfg_data[r["id"]]["w_rms_cms"], False, table=table)
        tot += ar * e
        band_sum[r["band"]] += ar * e
        band_area[r["band"]] += ar
    bands = {bd: band_sum[bd] / band_area[bd] for bd in ("SH", "TR", "NH")}
    return float(tot), bands


def eval_fig7(cfg_data, regimes, per_regime=True, override_fhom=None):
    if per_regime:
        tot = 0.0
        for r in regimes:
            rid = r["id"]
            fh = override_fhom[rid] if (override_fhom and rid in override_fhom) else cfg_data[rid]["INP"]["f_hom_num_wt"]
            tot += r["area"] * rf.interp_beer_global_erf_from_fhom(fh)
        return float(tot)
    fh_g = sum(
        r["area"] * (override_fhom[r["id"]] if (override_fhom and r["id"] in override_fhom) else cfg_data[r["id"]]["INP"]["f_hom_num_wt"])
        for r in regimes
    )
    return float(rf.interp_beer_global_erf_from_fhom(fh_g))


def compute_all_tables_for_cfg(cfg_data, regimes, override_fhom=None):
    out = {}
    clips = {}
    bands_v3 = {}
    for key, tab in [
        ("vec_3band_fhom", "vec_3band"),
        ("vec_5band_fhom", "vec_5band"),
        ("vec_6band_fhom", "vec_6band"),
        ("sig95_zero_fhom", "sig95_zero"),
        ("legacy_raster_sig_on_v1fhom", "legacy_raster_sig_on_v1fhom"),
        ("legacy_raster_sig_on_vec3fhom", "legacy_raster_sig_on_vec3fhom"),
        ("legacy_rf_py_v1", "legacy_rf_py_v1"),
    ]:
        val, bds, clo, chi = eval_per_regime_fhom(cfg_data, regimes, tab, override_fhom=override_fhom)
        out[key] = round(val, 3)
        if key == "vec_3band_fhom":
            clips = {"clip_lo_area": round(clo, 4), "clip_hi_area": round(chi, 4)}
            bands_v3 = {k: round(v, 3) for k, v in bds.items()}
    out["vec_3band_bandavg"] = round(eval_bandavg_fhom(cfg_data, regimes, "vec_3band", override_fhom=override_fhom), 3)
    out["fig7_global_regime"] = round(eval_fig7(cfg_data, regimes, True, override_fhom=override_fhom), 3)
    out["fig7_global_mean"] = round(eval_fig7(cfg_data, regimes, False, override_fhom=override_fhom), 3)
    for key, tab in [("vec_3band_wrms", "vec_3band"), ("vec_5band_wrms", "vec_5band"), ("vec_6band_wrms", "vec_6band")]:
        val, _ = eval_per_regime_wrms(cfg_data, regimes, tab)
        out[key] = round(val, 3)
    return out, bands_v3, clips


def sign_label(vals):
    mn, mx = min(vals), max(vals)
    if mx < 0.0:
        return "negative"
    if mn > 0.0:
        return "positive"
    return "indeterminate"


def update_study_and_matched_json(study_path, matched_path):
    """Sync Method A RF summaries in study_results.json and matched_tau.json with vec_3band."""
    st = json.load(open(study_path))
    mt = json.load(open(matched_path))
    regimes = st["meta"]["regimes"]

    # Update C1_methodB_bench Beer Fig. 7 reference numbers to exact vector values
    for i, w in enumerate(rf.BEER_W_CMS):
        wk = str(int(w))
        if wk in st["C1_methodB_bench"]:
            st["C1_methodB_bench"][wk]["beer_SW_mWm2"] = float(rf.BEER_FIG7["SW_all"][i])
            st["C1_methodB_bench"][wk]["beer_LW_mWm2"] = float(rf.BEER_FIG7["LW_all"][i])
            st["C1_methodB_bench"][wk]["beer_net_mWm2"] = float(rf.BEER_FIG7["ERF_all"][i])

    # Update C1_rf_summary in study_results.json
    for gc, cfg_data in st["B1_global_regimes"].items():
        e_fh, b_fh, clo, chi = eval_per_regime_fhom(cfg_data, regimes, "vec_3band")
        e_wr, b_wr = eval_per_regime_wrms(cfg_data, regimes, "vec_3band")
        rfs = st["C1_rf_summary"][gc]
        rfs["global_fhom_area_orog"] = float(sum(r["area"] * cfg_data[r["id"]]["INP"]["f_hom_num_wt"] for r in regimes if "orog" in r["id"]))
        rfs["global_fhom_area_nonorog"] = float(sum(r["area"] * cfg_data[r["id"]]["INP"]["f_hom_num_wt"] for r in regimes if "orog" not in r["id"]))
        rfs["methodA_table"] = "vec_3band"
        rfs["methodA_fhom_ERF_mWm2"] = float(e_fh)
        rfs["methodA_wrms_ERF_mWm2"] = float(e_wr)
        rfs["methodA_fhom_ERF_free_mWm2"] = float(e_fh * rf.BEER_FREE_RUNNING_FACTOR)
        rfs["methodA_wrms_ERF_free_mWm2"] = float(e_wr * rf.BEER_FREE_RUNNING_FACTOR)
        rfs["methodA_fhom_bands"] = b_fh
        rfs["methodA_wrms_bands"] = b_wr
        rfs["methodA_fhom_clip_lo_area"] = float(clo)
        rfs["methodA_fhom_clip_hi_area"] = float(chi)

    # Update global_rf_extra in matched_tau.json
    for gc, cfg_data in mt["global_11reg_extra"].items():
        e_fh, b_fh, clo, chi = eval_per_regime_fhom(cfg_data, regimes, "vec_3band")
        e_wr, b_wr = eval_per_regime_wrms(cfg_data, regimes, "vec_3band")
        rfe = mt["global_rf_extra"][gc]
        rfe["global_fhom_area_orog"] = float(sum(r["area"] * cfg_data[r["id"]]["INP"]["f_hom_num_wt"] for r in regimes if "orog" in r["id"]))
        rfe["global_fhom_area_nonorog"] = float(sum(r["area"] * cfg_data[r["id"]]["INP"]["f_hom_num_wt"] for r in regimes if "orog" not in r["id"]))
        rfe["methodA_table"] = "vec_3band"
        rfe["methodA_fhom_ERF_mWm2"] = float(e_fh)
        rfe["methodA_wrms_ERF_mWm2"] = float(e_wr)
        rfe["methodA_fhom_ERF_free_mWm2"] = float(e_fh * rf.BEER_FREE_RUNNING_FACTOR)
        rfe["methodA_wrms_ERF_free_mWm2"] = float(e_wr * rf.BEER_FREE_RUNNING_FACTOR)
        rfe["methodA_fhom_bands"] = b_fh
        rfe["methodA_wrms_bands"] = b_wr
        rfe["methodA_fhom_clip_lo_area"] = float(clo)
        rfe["methodA_fhom_clip_hi_area"] = float(chi)

    with open(study_path, "w") as f:
        json.dump(st, f, indent=2)
    with open(matched_path, "w") as f:
        json.dump(mt, f, indent=2)
    print(f"Synced Method A (vec_3band) RF summaries in {study_path} and {matched_path}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--study", default=os.path.join(HERE, "data", "study_results.json"))
    ap.add_argument("--matched", default=os.path.join(HERE, "data", "matched_tau.json"))
    ap.add_argument("--conv_hom", default=os.path.join(HERE, "data", "convergence_hom.json"))
    ap.add_argument("--out", default=os.path.join(HERE, "data", "forcing_table_sensitivity.json"))
    ap.add_argument("--update-study", action="store_true", help="Also sync study_results.json and matched_tau.json to vec_3band")
    args = ap.parse_args()

    if args.update_study:
        update_study_and_matched_json(args.study, args.matched)

    st = json.load(open(args.study))
    mt = json.load(open(args.matched))
    ch = json.load(open(args.conv_hom))
    regimes = st["meta"]["regimes"]
    all_cfgs = {**st["B1_global_regimes"], **mt["global_11reg_extra"]}
    all_rf = {**st["C1_rf_summary"], **mt["global_rf_extra"]}

    # 1. Exact vec_3band segment Jacobians (dERF / df_hom)
    jacobians = {}
    for b in ("SH", "TR", "NH"):
        xs = rf.BEER_ZONAL_FHOM[b]
        ys = rf.BEER_ZONAL_ERF[b]
        segs = []
        for i in range(4):
            df = float(xs[i + 1] - xs[i])
            de = float(ys[i + 1] - ys[i])
            segs.append({
                "w_interval_cms": [int(rf.BEER_W_CMS[i]), int(rf.BEER_W_CMS[i + 1])],
                "f_hom_interval": [round(float(xs[i]), 5), round(float(xs[i + 1]), 5)],
                "ERF_interval_mWm2": [round(float(ys[i]), 2), round(float(ys[i + 1]), 2)],
                "slope_mWm2_per_fhom": round(de / df, 1) if df > 0 else None,
            })
        jacobians[b] = segs

    # 2. Evaluate all tables + f_hom decomposition for all 14 configs
    abs_tables = {}
    bands_v3 = {}
    clips_v3 = {}
    fhom_decomp = {}
    methodB = {}
    for gc in CONFIG_ORDER:
        d = all_cfgs[gc]
        abs_tables[gc], bands_v3[gc], clips_v3[gc] = compute_all_tables_for_cfg(d, regimes)
        fh_area = sum(r["area"] * d[r["id"]]["INP"]["f_hom_num_wt"] for r in regimes)
        fh_orog = sum(r["area"] * d[r["id"]]["INP"]["f_hom_num_wt"] for r in regimes if "orog" in r["id"])
        fh_non = sum(r["area"] * d[r["id"]]["INP"]["f_hom_num_wt"] for r in regimes if "orog" not in r["id"])
        nh_tot = sum(r["area"] * d[r["id"]]["INP"]["N_hom_L"] for r in regimes)
        nt_tot = sum(r["area"] * d[r["id"]]["INP"]["N_tot_L"] for r in regimes)
        nt_orog = sum(r["area"] * d[r["id"]]["INP"]["N_tot_L"] for r in regimes if "orog" in r["id"])
        fhom_decomp[gc] = {
            "global_fhom_area": round(float(fh_area), 4),
            "orog_area_contrib": round(float(fh_orog), 4),
            "nonorog_area_contrib": round(float(fh_non), 4),
            "orog_share_of_area_fhom": round(float(fh_orog / fh_area), 4) if fh_area > 0 else 0.0,
            "global_fhom_numwt": round(float(nh_tot / nt_tot), 4) if nt_tot > 0 else 0.0,
            "global_Ni_L": round(float(nt_tot), 2),
            "orog_share_of_global_Ni": round(float(nt_orog / nt_tot), 4) if nt_tot > 0 else 0.0,
        }
        methodB[gc] = {
            "uncond_net_mWm2": round(float(all_rf[gc]["methodB_net_mWm2"]), 2),
            "uncond_SW_mWm2": round(float(all_rf[gc]["methodB_SW_mWm2"]), 2),
            "uncond_LW_mWm2": round(float(all_rf[gc]["methodB_LW_mWm2"]), 2),
        }

    ref_abs = abs_tables["ref_EMAC"]
    ref_mb = methodB["ref_EMAC"]["uncond_net_mWm2"]

    deltas = {}
    sign_summary = {}
    for gc in CONFIG_ORDER:
        dl = {k: round(abs_tables[gc][k] - ref_abs[k], 3) for k in abs_tables[gc]}
        dl["methodB_uncond_delta"] = round(methodB[gc]["uncond_net_mWm2"] - ref_mb, 2)
        deltas[gc] = dl

        if gc == "ref_EMAC":
            continue
        z_vals = [dl[k] for k in DEFENSIBLE_ZONAL_FHOM]
        af_vals = [dl[k] for k in DEFENSIBLE_ALL_FHOM]
        ma_vals = [dl[k] for k in DEFENSIBLE_ALL_METHODA]
        all_vals = ma_vals + [dl["methodB_uncond_delta"]]
        sign_summary[gc] = {
            "delta_zonal_fhom_range_mWm2": [round(min(z_vals), 1), round(max(z_vals), 1)],
            "delta_all_fhom_range_mWm2": [round(min(af_vals), 1), round(max(af_vals), 1)],
            "delta_all_methodA_range_mWm2": [round(min(ma_vals), 1), round(max(ma_vals), 1)],
            "delta_incl_legacy_raster_range_mWm2": [round(min(ma_vals + [dl["legacy_raster_sig_on_v1fhom"]]), 1), round(max(ma_vals + [dl["legacy_raster_sig_on_v1fhom"]]), 1)],
            "delta_methodB_uncond_mWm2": dl["methodB_uncond_delta"],
            "sign_zonal_fhom": sign_label(z_vals),
            "sign_all_methodA": sign_label(ma_vals),
            "sign_across_methodA_and_B": sign_label(all_vals),
        }

    # 3. KP19_mid regime decomposition & SH_polar high-sample MC check (n=2000 from convergence_hom.json)
    sh_n2000 = [r for r in ch["n_ens_sh_polar"] if r["n_ens"] == 2000][0]
    sh_mc_cases = {}
    for label, fh_val in [
        ("n250_prod (0.806)", all_cfgs["nGW_KP19_mid"]["SH_polar"]["INP"]["f_hom_num_wt"]),
        ("n2000_mean (0.687)", sh_n2000["f_hom"]),
        ("n2000_minus1SE (0.558)", sh_n2000["f_hom"] - sh_n2000["f_hom_se"]),
        ("n2000_plus1SE (0.816)", sh_n2000["f_hom"] + sh_n2000["f_hom_se"]),
    ]:
        tvals, _, _ = compute_all_tables_for_cfg(all_cfgs["nGW_KP19_mid"], regimes, override_fhom={"SH_polar": fh_val})
        sh_mc_cases[label] = {
            "SH_polar_f_hom": round(float(fh_val), 4),
            "deltas_vs_ref": {k: round(tvals[k] - ref_abs[k], 2) for k in DEFENSIBLE_ZONAL_FHOM + ["legacy_raster_sig_on_v1fhom", "vec_3band_wrms"]},
        }

    # Regime-by-regime breakdown of KP19_mid delta on vec_3band, vec_5band, vec_6band, legacy_raster_sig
    kp19_breakdown = {}
    for tab in ("vec_3band", "vec_5band", "vec_6band", "sig95_zero", "legacy_raster_sig_on_v1fhom"):
        scheme = rf.BEER_TABLES[tab]["scheme"]
        rows = {}
        for r in regimes:
            rid = r["id"]
            b = rf.regime_band_for_scheme(rid, r["band"], scheme)
            e0 = rf.interp_beer_erf_from_fhom(b, all_cfgs["ref_EMAC"][rid]["INP"]["f_hom_num_wt"], False, table=tab)
            e1 = rf.interp_beer_erf_from_fhom(b, all_cfgs["nGW_KP19_mid"][rid]["INP"]["f_hom_num_wt"], False, table=tab)
            d_ar = r["area"] * (e1 - e0)
            if abs(d_ar) > 0.05:
                rows[rid] = round(float(d_ar), 2)
        rows["TOTAL"] = round(sum(rows.values()), 2)
        kp19_breakdown[tab] = rows

    # 3b. Additional structural sensitivity checks:
    #     - local_lat11: exact Beer Fig 8(a)/(g) averaged within +-7.5 deg of each regime's latitude
    #     - cont_3band: continuous cos(lat) integration with exact +-30 deg boundaries
    #     - f7scaled_3band: 3-band f_hom knots rescaled to match Fig. 7g (600 hPa vs 400 hPa)
    b8 = rf.BEER_DATA
    lats = np.array(b8["fig8_latitudes_deg"], dtype=float)
    gw = np.array(b8["fig8_gauss_weights"], dtype=float)
    W_list = [1, 5, 10, 20, 50]
    local_erf, local_fhom = {}, {}
    for r in regimes:
        rid, rl = r["id"], r["lat"]
        m = (np.abs(np.abs(lats) - abs(rl)) <= 7.5) if r["band"] == "TR" else (np.abs(lats - rl) <= 7.5)
        erfs, fhs = [], []
        for w in W_list:
            pa = np.array(b8["fig8_profiles"]["ERF_all"][str(w)], dtype=float)
            pf = np.array(b8["fig8_profiles"]["f_hom_rel"][str(w)], dtype=float)
            erfs.append(float(np.sum(gw[m] * pa[m]) / np.sum(gw[m])))
            fhs.append(max(0.0, 1.0 + float(np.sum(gw[m] * pf[m]) / np.sum(gw[m])) / 100.0))
        local_erf[rid] = np.array(erfs)
        local_fhom[rid] = np.array(fhs)

    fine_lat = np.linspace(-89.99, 89.99, 18001)
    fine_cos = np.cos(np.deg2rad(fine_lat))
    cont_erf = {b: [] for b in ("SH", "TR", "NH")}
    cont_fhom = {b: [] for b in ("SH", "TR", "NH")}
    for w in W_list:
        pa = np.interp(fine_lat, lats, np.array(b8["fig8_profiles"]["ERF_all"][str(w)], dtype=float))
        pf = np.interp(fine_lat, lats, np.array(b8["fig8_profiles"]["f_hom_rel"][str(w)], dtype=float))
        for b, m in [("SH", fine_lat < -30), ("TR", np.abs(fine_lat) <= 30), ("NH", fine_lat > 30)]:
            cont_erf[b].append(float(np.trapezoid(pa[m] * fine_cos[m], fine_lat[m]) / np.trapezoid(fine_cos[m], fine_lat[m])))
            cont_fhom[b].append(max(0.0, 1.0 + float(np.trapezoid(pf[m] * fine_cos[m], fine_lat[m]) / np.trapezoid(fine_cos[m], fine_lat[m])) / 100.0))
    cont_erf = {b: np.array(v) for b, v in cont_erf.items()}
    cont_fhom = {b: np.array(v) for b, v in cont_fhom.items()}

    ga = b8["bands_3"]["gauss_area_frac"]
    f7_fhom = np.array(b8["fig7_global"]["f_hom"], dtype=float)
    f8_gl_fhom = np.array([sum(ga[b] * b8["bands_3"]["f_hom"][b][i] for b in ("SH", "TR", "NH")) for i in range(5)])
    f7_ratios = f7_fhom / np.maximum(f8_gl_fhom, 1e-9)
    f7s_fhom = {b: np.clip(np.array(b8["bands_3"]["f_hom"][b], dtype=float) * f7_ratios, 0.0, 1.0) for b in ("SH", "TR", "NH")}

    def _eval_custom(cfg_d, mode):
        tot = 0.0
        for r in regimes:
            fh = cfg_d[r["id"]]["INP"]["f_hom_num_wt"]
            if mode == "local_lat11":
                xs, ys = rf._monotone_xy(local_fhom[r["id"]], local_erf[r["id"]])
            elif mode == "cont_3band":
                xs, ys = rf._monotone_xy(cont_fhom[r["band"]], cont_erf[r["band"]])
            else:
                xs, ys = rf._monotone_xy(f7s_fhom[r["band"]], rf.BEER_ZONAL_ERF[r["band"]])
            tot += r["area"] * float(np.interp(np.clip(fh, xs[0], xs[-1]), xs, ys))
        return round(float(tot), 3)

    extra_structural = {"absolute_ERF_mWm2": {}, "delta_vs_ref_mWm2": {}}
    for gc in CONFIG_ORDER:
        extra_structural["absolute_ERF_mWm2"][gc] = {
            "local_lat11": _eval_custom(all_cfgs[gc], "local_lat11"),
            "cont_3band": _eval_custom(all_cfgs[gc], "cont_3band"),
            "f7scaled_3band": _eval_custom(all_cfgs[gc], "f7scaled_3band"),
        }
    ref_ex = extra_structural["absolute_ERF_mWm2"]["ref_EMAC"]
    for gc in CONFIG_ORDER:
        extra_structural["delta_vs_ref_mWm2"][gc] = {
            k: round(extra_structural["absolute_ERF_mWm2"][gc][k] - ref_ex[k], 2) for k in ref_ex
        }

    # 3c. Simultaneous 11-regime parametric bootstrap of f_hom_se (10,000 draws) on vec_3band/5band/6band
    rng = np.random.default_rng(2026)
    mc_11reg_95ci = {}
    for gc in CONFIG_ORDER:
        if gc == "ref_EMAC":
            continue
        ci_row = {}
        for tab in ("vec_3band", "vec_5band", "vec_6band"):
            scheme = rf.BEER_TABLES[tab]["scheme"]
            d_ref = np.zeros(10000)
            d_cur = np.zeros(10000)
            for r in regimes:
                rid = r["id"]
                b = rf.regime_band_for_scheme(rid, r["band"], scheme)
                xs, ys = rf._monotone_xy(rf.BEER_TABLES[tab]["f_hom"][b], rf.BEER_TABLES[tab]["ERF"][b])
                for arr_out, cfg_d in [(d_ref, all_cfgs["ref_EMAC"]), (d_cur, all_cfgs[gc])]:
                    mu = cfg_d[rid]["INP"]["f_hom_num_wt"]
                    se = cfg_d[rid]["INP"]["f_hom_se"]
                    if se > 0:
                        samp = np.clip(rng.normal(mu, se, 10000), 0.0, 1.0)
                        arr_out += r["area"] * np.interp(np.clip(samp, xs[0], xs[-1]), xs, ys)
                    else:
                        arr_out += r["area"] * float(np.interp(np.clip(mu, xs[0], xs[-1]), xs, ys))
            ds = d_cur - d_ref
            ci_row[tab] = [round(float(np.percentile(ds, 2.5)), 1), round(float(np.percentile(ds, 97.5)), 1)]
        mc_11reg_95ci[gc] = ci_row

    result = {
        "description": "Traceable Beer et al. (2024) lookup-table sensitivity and sign-stability audit for Method A vs Method B",
        "table_groups": {
            "defensible_zonal_fhom": DEFENSIBLE_ZONAL_FHOM,
            "defensible_all_fhom": DEFENSIBLE_ALL_FHOM,
            "defensible_all_wrms": DEFENSIBLE_ALL_WRMS,
            "defensible_all_methodA": DEFENSIBLE_ALL_METHODA,
            "legacy_audit": LEGACY_TABLES,
        },
        "vec_3band_jacobians": jacobians,
        "fhom_decomposition": fhom_decomp,
        "vec_3band_bands_abs_mWm2": bands_v3,
        "vec_3band_clip_areas": clips_v3,
        "absolute_ERF_mWm2": abs_tables,
        "delta_ERF_vs_ref_mWm2": deltas,
        "extra_structural_tables": extra_structural,
        "mc_11regime_95ci_delta_mWm2": mc_11reg_95ci,
        "methodB_uncond_mWm2": methodB,
        "sign_stability": sign_summary,
        "kp19_mid_regime_breakdown_mWm2": kp19_breakdown,
        "kp19_mid_sh_polar_mc_sensitivity": sh_mc_cases,
    }

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, "w") as f:
        json.dump(result, f, indent=2)

    print(f"\nSaved {args.out}")
    print("\n=== SUMMARY: DELTA ERF RELATIVE TO ref_EMAC [mW m^-2] ===")
    hdr = f"{'Config':16s} | {'vec3':>6s} | {'vec5':>6s} | {'vec6':>6s} | {'sig0':>6s} | {'v3BA':>6s} | {'fig7r':>6s} | {'wrms3':>6s} | {'legSig':>6s} | {'MethB':>6s} | {'zonal_sign':>13s} | {'A+B_sign':>13s}"
    print(hdr)
    print("-" * len(hdr))
    for gc in CONFIG_ORDER:
        dl = deltas[gc]
        zs = sign_summary[gc]["sign_zonal_fhom"] if gc in sign_summary else "baseline"
        ab = sign_summary[gc]["sign_across_methodA_and_B"] if gc in sign_summary else "baseline"
        print(f"{gc:16s} | {dl['vec_3band_fhom']:+6.1f} | {dl['vec_5band_fhom']:+6.1f} | {dl['vec_6band_fhom']:+6.1f} | {dl['sig95_zero_fhom']:+6.1f} | {dl['vec_3band_bandavg']:+6.1f} | {dl['fig7_global_regime']:+6.1f} | {dl['vec_3band_wrms']:+6.1f} | {dl['legacy_raster_sig_on_v1fhom']:+6.1f} | {dl['methodB_uncond_delta']:+6.1f} | {zs:>13s} | {ab:>13s}")

    print("\n=== KP19_mid REGIME BREAKDOWN OF DELTA ERF [mW m^-2] ===")
    for tab, rows in kp19_breakdown.items():
        print(f"  {tab:28s}: {rows}")

    print("\n=== KP19_mid SH_polar MC SENSITIVITY (n=250 vs n=2000) ===")
    for k, v in sh_mc_cases.items():
        print(f"  {k:24s}: {v['deltas_vs_ref']}")


if __name__ == "__main__":
    main()
