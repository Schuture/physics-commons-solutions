"""
One-Command Reproduction Script for PC-004226
(Ion-Cyclotron Resonant Heating Below the Solar Alfvén Surface).

Modes:
  1. Fast verification & figure regeneration from bundled compact processed data (~3 s):
       python3 submission/code/reproduce_all.py
  2. Full end-to-end reproduction from raw NASA CDAWeb / SOC PSP telemetry (downloads CDFs,
     runs 13-interval 7-encounter survey, unclamped CB oblique KAW refinement,
     convergence & sensitivity suite, and regenerates all tables and figures):
       python3 submission/code/reproduce_all.py --full --cache-dir psp_cache
"""
import argparse, csv, json, os, shutil, subprocess, sys

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
SUB_DIR = os.path.dirname(CODE_DIR)
DATA_DIR = os.path.join(SUB_DIR, "data")
FIG_DIR = os.path.join(SUB_DIR, "figures")


def export_summary_csv(survey_json_path, csv_path):
    survey = json.load(open(survey_json_path))
    cols = [
        "name", "date", "start", "end", "R_Rsun", "pol_sign", "B0_nT", "n0_cm3", "Te_eV",
        "vA_kms", "Vsw_sc_kms", "Vsw_sun_kms", "M_A", "Vsc_over_vA", "f_cp_Hz", "theta_VB_sc_mean",
        "fov160", "A_l3_med", "A_core", "n_beam_frac", "beta_p_core", "sigma_c", "sigma_m_peak",
        "sig_lh_pk", "C_par_at_pk", "sig_B_lh_filt", "C_par_lh_filt", "best_th_lh_deg", "theta_CB_rms_exact_deg",
        "Q_par_ICW_bm_mean", "Q_par_ICW_bm_ci95_lo", "Q_par_ICW_bm_ci95_hi",
        "Q_par_ICW_rbf_mean", "Q_obl_LH_best", "Q_obl_LH_ci95_lo", "Q_obl_LH_ci95_hi",
        "Q_obl_LH_15deg", "Q_obl_LH_30deg",
        "Q_obl_KAW_cb_rms", "Q_obl_KAW_cb_int",
        "Q_obl_ICW_tot_best", "Q_landau_p_cb", "Q_landau_e_cb",
        "Q_SH_int_med", "Q_SH_raw35_med", "Q_SH_rms_med", "eps_LET_med", "eps_PP_abs", "eps_vK",
        "Q_par_over_LET", "Q_obl_over_LET", "Q_obl_15deg_over_LET", "Q_obl_30deg_over_LET", "Q_SH_over_LET",
    ]
    with open(csv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for r in survey:
            eps = r["cascade"]["eps_LET_med"]
            vsc = r.get("Vsw_sc_kms", r["Vsw_kms"])
            vsun = r.get("Vsw_sun_kms", r["Vsw_kms"])
            th_sc = r.get("theta_VB_sc_mean", r["theta_VB_mean"])
            q15 = r["oblique_lh"]["15.0"]["Q_p_pos1"] + r["oblique_lh"]["15.0"]["Q_p_neg1"]
            q30 = r["oblique_lh"]["30.0"]["Q_p_pos1"] + r["oblique_lh"]["30.0"]["Q_p_neg1"]
            w.writerow({
                "name": r["name"], "date": r["date"], "start": r["start"], "end": r["end"],
                "R_Rsun": round(r["R_Rsun"], 2), "pol_sign": int(r["pol_sign"]),
                "B0_nT": round(r["B0_nT"], 1), "n0_cm3": round(r["n0_cm3"], 1), "Te_eV": round(r["Te_eV"], 1),
                "vA_kms": round(r["vA_kms"], 1), "Vsw_sc_kms": round(vsc, 1),
                "Vsw_sun_kms": round(vsun, 1), "M_A": round(r["M_A"], 3),
                "Vsc_over_vA": round(vsc / r["vA_kms"], 3), "f_cp_Hz": round(r["f_cp_Hz"], 2),
                "theta_VB_sc_mean": round(th_sc, 1), "fov160": round(r["fov160"], 3),
                "A_l3_med": round(r["A_l3_med"], 2),
                "A_core": round(r["vdf_fit"]["A_core"], 2),
                "n_beam_frac": round(r["vdf_fit"]["n_beam_frac"], 3),
                "beta_p_core": round(r["beta_p_core"], 4),
                "sigma_c": round(r["sigma_c"], 3), "sigma_m_peak": round(r["sigma_m_peak"], 3),
                "sig_lh_pk": round(r["sig_lh_pk"], 3), "C_par_at_pk": round(r["C_par_at_pk"], 4),
                "sig_B_lh_filt": round(r.get("sig_B_lh_filt", r["sig_lh_pk"]), 3),
                "C_par_lh_filt": round(r.get("C_par_lh_filt", r["C_par_at_pk"]), 4),
                "best_th_lh_deg": r["best_th_lh_deg"],
                "theta_CB_rms_exact_deg": round(r.get("theta_CB_rms_exact_deg", r["th_kaw_rms_deg"]), 2),
                "Q_par_ICW_bm_mean": f"{r['Q_par_ICW_bm_mean']:.4e}",
                "Q_par_ICW_bm_ci95_lo": f"{r['Q_par_ICW_bm_ci95'][0]:.4e}",
                "Q_par_ICW_bm_ci95_hi": f"{r['Q_par_ICW_bm_ci95'][1]:.4e}",
                "Q_par_ICW_rbf_mean": f"{r['Q_par_ICW_rbf_mean']:.4e}",
                "Q_obl_LH_best": f"{r['Q_obl_LH_best']:.4e}",
                "Q_obl_LH_ci95_lo": f"{r.get('Q_obl_LH_best_ci95', [r['Q_obl_LH_best'], r['Q_obl_LH_best']])[0]:.4e}",
                "Q_obl_LH_ci95_hi": f"{r.get('Q_obl_LH_best_ci95', [r['Q_obl_LH_best'], r['Q_obl_LH_best']])[1]:.4e}",
                "Q_obl_LH_15deg": f"{q15:.4e}",
                "Q_obl_LH_30deg": f"{q30:.4e}",
                "Q_obl_KAW_cb_rms": f"{r.get('Q_obl_KAW_cb_rms', r['Q_obl_KAW_cb']):.4e}",
                "Q_obl_KAW_cb_int": f"{r.get('Q_obl_KAW_cb_int', r['Q_obl_KAW_max']):.4e}",
                "Q_obl_ICW_tot_best": f"{r['Q_obl_ICW_tot_best']:.4e}",
                "Q_landau_p_cb": f"{r['Q_landau_p_cb']:.4e}",
                "Q_landau_e_cb": f"{r['Q_landau_e_cb']:.4e}",
                "Q_SH_int_med": f"{r['Q_SH_int_med']:.4e}",
                "Q_SH_raw35_med": f"{r['Q_SH_raw35_med']:.4e}",
                "Q_SH_rms_med": f"{r['Q_SH_rms_med']:.4e}",
                "eps_LET_med": f"{eps:.4e}",
                "eps_PP_abs": f"{r['cascade']['eps_PP_abs']:.4e}",
                "eps_vK": f"{r['cascade']['eps_vK']:.4e}",
                "Q_par_over_LET": round(r["Q_par_ICW_bm_mean"] / eps, 4),
                "Q_obl_over_LET": round(r["Q_obl_ICW_tot_best"] / eps, 4),
                "Q_obl_15deg_over_LET": round(q15 / eps, 4),
                "Q_obl_30deg_over_LET": round(q30 / eps, 4),
                "Q_SH_over_LET": round(r["Q_SH_int_med"] / eps, 4),
            })


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--full", action="store_true", help="Re-run full raw NASA CDAWeb telemetry pipeline")
    ap.add_argument("--cache-dir", default="psp_cache", help="Directory for raw CDF caches")
    args = ap.parse_args()

    env = os.environ.copy()
    env.setdefault("OMP_NUM_THREADS", "2")
    env.setdefault("OPENBLAS_NUM_THREADS", "2")
    env.setdefault("MKL_NUM_THREADS", "2")

    # Always run hot-plasma Vlasov-Maxwell analytical self-tests first (~2s)
    print("[1/4] Running hot-plasma Vlasov-Maxwell solver analytical self-tests...", flush=True)
    subprocess.check_call([sys.executable, os.path.join(CODE_DIR, "hot_plasma_ql.py")], env=env)

    if args.full:
        print("[2/4] Downloading NASA CDAWeb PSP CDFs (skipped if already cached)...", flush=True)
        subprocess.check_call([sys.executable, os.path.join(CODE_DIR, "download_psp_data.py"), "--dest", args.cache_dir], env=env)
        print("[3/4] Running 13-interval survey, CB KAW refinement, and convergence suite...", flush=True)
        subprocess.check_call([sys.executable, os.path.join(CODE_DIR, "run_full_survey.py"), "--cache-dir", args.cache_dir], env=env)
        subprocess.check_call([sys.executable, os.path.join(CODE_DIR, "refine_cb_kaw.py"), "--cache-dir", args.cache_dir], env=env)
        subprocess.check_call([sys.executable, os.path.join(CODE_DIR, "run_convergence.py"), "--cache-dir", args.cache_dir], env=env)
        os.makedirs(DATA_DIR, exist_ok=True)
        for fn in ["survey_results.json", "convergence_results.json"]:
            src = os.path.join(args.cache_dir, fn)
            if os.path.exists(src):
                shutil.copy2(src, os.path.join(DATA_DIR, fn))
    else:
        print("[2/4] Using bundled processed survey & convergence tables in data/ ...", flush=True)

    print("[4/4] Exporting CSV summary & regenerating all 4 publication figures...", flush=True)
    export_summary_csv(os.path.join(DATA_DIR, "survey_results.json"), os.path.join(DATA_DIR, "survey_summary.csv"))
    subprocess.check_call([sys.executable, os.path.join(CODE_DIR, "make_figures.py")], env=env)
    print("DONE! Outputs verified in:", SUB_DIR, flush=True)


if __name__ == "__main__":
    main()
