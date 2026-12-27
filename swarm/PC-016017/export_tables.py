#!/usr/bin/env python3
"""
Export compact human-readable CSV tables (regional diagnostics, Shapley VPD
decomposition, window sensitivity, coupled M0->M4 ablation, convergence) from
esm_aridity_summary.json and coupled_stability_results.json.
"""
import argparse
import csv
import json
import math
import os
from scipy import stats

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--data-dir", default=os.path.join(SCRIPT_DIR, "data"))
    args = p.parse_args()
    data_dir = args.data_dir
    s = json.load(open(os.path.join(data_dir, "esm_aridity_summary.json")))
    c = json.load(open(os.path.join(data_dir, "coupled_stability_results.json")))

    # 1. Regional DRY3 & ANN summary CSV
    out1 = os.path.join(data_dir, "regional_summary.csv")
    with open(out1, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["model", "region", "season", "variable", "ssp_mean", "sai_mean",
                    "diff_mean", "diff_se", "ci95_lo", "ci95_hi", "p_paired", "p_welch",
                    "agree_pos", "agree_neg", "n"])
        for mod, md in s["models"].items():
            for rn, rd in md["regional"].items():
                for seas in ["DRY3", "ANN", "JJA", "JAS", "ASO", "SON", "DJF"]:
                    for var, st in rd["vars"][seas].items():
                        w.writerow([mod, rn, seas, var, st.get("ssp_mean"), st.get("sai_mean"),
                                    st.get("diff_mean"), st.get("diff_se"), st.get("ci95_lo"), st.get("ci95_hi"),
                                    st.get("p_paired"), st.get("p_welch"), st.get("agree_pos"), st.get("agree_neg"), st.get("n")])
                for idx_name, st in rd["indices"].items():
                    w.writerow([mod, rn, "ANNUAL_IDX", idx_name, st.get("ssp_mean"), st.get("sai_mean"),
                                st.get("diff_mean"), st.get("diff_se"), st.get("ci95_lo"), st.get("ci95_hi"),
                                st.get("p_paired"), st.get("p_welch"), st.get("agree_pos"), st.get("agree_neg"), st.get("n")])

    # 2. VPD Shapley decomposition CSV
    out2 = os.path.join(data_dir, "vpd_shapley_decomp.csv")
    with open(out2, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["model", "region", "season", "dVPD_actual_monthly", "dVPD_tqp",
                    "dVPD_T", "dVPD_T_se", "dVPD_q", "dVPD_q_se", "dVPD_p",
                    "dVPD_trh", "dVPD_T_constRH", "dVPD_RH_constT", "agree_neg_n"])
        for mod, md in s["models"].items():
            for rn, rd in md["regional"].items():
                for seas in ["DRY3", "ANN", "JJA", "JAS", "ASO", "SON", "DJF"]:
                    vd = rd["vpd_decomp"][seas]
                    w.writerow([mod, rn, seas, vd["dVPD_actual_monthly"], vd["dVPD_tqp"],
                                vd["dVPD_T"], vd["dVPD_T_se"], vd["dVPD_q"], vd["dVPD_q_se"], vd["dVPD_p"],
                                vd["dVPD_trh"], vd["dVPD_T_constRH"], vd["dVPD_RH_constT"], vd["dVPD_tqp_agree_neg"]])

    # 3. Coupled stability ablation CSV
    out3 = os.path.join(data_dir, "coupled_ablations.csv")
    with open(out3, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["model", "deforest_tag", "mode", "ssp_T_intact", "sai_T_intact",
                    "dT_intact", "d_ff_intact", "dP_eff_intact",
                    "n_intact", "n_lost", "n_gained", "dT_nonswitch", "dT_switch",
                    "NW_dT", "NE_dT", "SW_dT", "SE_dT"])
        for mod, cd in c.items():
            for dtag, modes in cd["ablations"].items():
                for mode, st in modes.items():
                    rr = st["regions"]
                    w.writerow([mod, dtag, mode, st["ssp_T_intact"], st["sai_T_intact"],
                                st["dT_intact"], st["d_ff_intact"], st["dP_eff_intact"],
                                st.get("n_intact"), st.get("n_lost"), st.get("n_gained"),
                                st.get("dT_nonswitch"), st.get("dT_switch"),
                                rr["NW"]["dT"], rr["NE"]["dT"], rr["SW"]["dT"], rr["SE"]["dT"]])

    # 4. Per-Kelvin cross-model comparison CSV (Table 4.2 + fixed dry seasons, with 95% CIs & Welch p_diff)
    out4 = os.path.join(data_dir, "per_kelvin_cross_model.csv")
    mc_tg = abs(s["models"]["cesm2"]["checks"]["T_gmean"]["diff_mean"])
    sec_tg = s["models"]["cesm2"]["checks"]["T_gmean"]["diff_se"]
    mu_tg = abs(s["models"]["ukesm1"]["checks"]["T_gmean"]["diff_mean"])
    seu_tg = s["models"]["ukesm1"]["checks"]["T_gmean"]["diff_se"]

    def _welch_p(m1, s1, n1, m2, s2, n2):
        se = math.hypot(s1, s2)
        if se == 0:
            return float("nan")
        t_val = (m1 - m2) / se
        df = (s1**2 + s2**2) ** 2 / ((s1**4) / (n1 - 1) + (s2**4) / (n2 - 1))
        return float(2.0 * stats.t.sf(abs(t_val), df))

    pk_specs = [
        ("T_DRY3", "vars", "DRY3", "T", 1.0),
        ("VPD_DRY3_monthly", "vars", "DRY3", "VPD", 1.0),
        ("P_DRY3", "vars", "DRY3", "P", 1.0),
        ("P_JJA", "vars", "JJA", "P", 1.0),
        ("P_JAS", "vars", "JAS", "P", 1.0),
        ("P_ASO", "vars", "ASO", "P", 1.0),
        ("P_SON", "vars", "SON", "P", 1.0),
        ("P_ANN", "vars", "ANN", "P", 12.0),
        ("ET_DRY3", "vars", "DRY3", "ET", 1.0),
        ("P_minus_ET_DRY3", "vars", "DRY3", "P_minus_ET", 1.0),
        ("SM_surf_DRY3", "vars", "DRY3", "sm_surf", 1.0),
        ("SM_root_DRY3", "vars", "DRY3", "sm_root", 1.0),
        ("MCWD_100", "indices", None, "MCWD_100", 1.0),
        ("MCWD_ET", "indices", None, "MCWD_ET", 1.0),
        ("MCWD_PET", "indices", None, "MCWD_PET", 1.0),
        ("DSL_100", "indices", None, "DSL_100", 1.0),
        ("AI_P_over_PET_DRY3", "vars", "DRY3", "AI_P_over_PET", 1.0),
        ("cVeg_ANN", "vars", "ANN", "cVeg", 1.0),
        ("NPP_DRY3", "vars", "DRY3", "npp", 1.0),
    ]
    with open(out4, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["metric", "cesm2_perK", "cesm2_ci95_lo_delta", "cesm2_ci95_hi_delta", "cesm2_p_paired", "cesm2_pos_neg",
                    "ukesm1_perK", "ukesm1_ci95_lo_delta", "ukesm1_ci95_hi_delta", "ukesm1_p_paired", "ukesm1_pos_neg",
                    "welch_p_diff_fixed_dTg", "welch_p_diff_delta_ratio"])
        for label, kind, seas, key, mult in pk_specs:
            sc = s["models"]["cesm2"]["regional"]["Basin"][kind][seas][key] if seas else s["models"]["cesm2"]["regional"]["Basin"][kind][key]
            su = s["models"]["ukesm1"]["regional"]["Basin"][kind][seas][key] if seas else s["models"]["ukesm1"]["regional"]["Basin"][kind][key]
            xc, sxc, nc = sc["diff_mean"] * mult, sc["diff_se"] * mult, sc["n"]
            xu, sxu, nu = su["diff_mean"] * mult, su["diff_se"] * mult, su["n"]
            rc, ru = xc / mc_tg, xu / mu_tg
            sec_fix, seu_fix = sxc / mc_tg, sxu / mu_tg
            sec_del = math.hypot(sxc / mc_tg, xc * sec_tg / (mc_tg**2))
            seu_del = math.hypot(sxu / mu_tg, xu * seu_tg / (mu_tg**2))
            tc = float(stats.t.ppf(0.975, nc - 1))
            tu = float(stats.t.ppf(0.975, nu - 1))
            w.writerow([
                label, rc, rc - tc * sec_del, rc + tc * sec_del, sc["p_paired"], f"{sc['agree_pos']}/{sc['agree_neg']}",
                ru, ru - tu * seu_del, ru + tu * seu_del, su["p_paired"], f"{su['agree_pos']}/{su['agree_neg']}",
                _welch_p(rc, sec_fix, nc, ru, seu_fix, nu),
                _welch_p(rc, sec_del, nc, ru, seu_del, nu),
            ])

    # 5. 2D model convergence & robustness audit CSV
    out5 = os.path.join(data_dir, "robustness_audit.csv")
    with open(out5, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["model", "audit_type", "case", "param_value", "n_intact", "n_lost", "n_gained", "dT", "dT_nonswitch", "dT_switch", "dFF"])
        for mod, cd in c.items():
            conv = cd.get("convergence", {})
            for ctag, rows in conv.get("grid_by_case", {}).items():
                for r in rows:
                    w.writerow([mod, "grid_resolution", ctag, r["ddeg"], r["n_intact"], r["n_lost"], r["n_gained"], r["dT"], r["dT_nonswitch"], r["dT_switch"], r["dFF"]])
            for key_t, atype in [("t_end", "t_end_1.25deg"), ("t_end_0625", "t_end_0.625deg")]:
                for ctag, rows in conv.get(key_t, {}).items():
                    for r in rows:
                        w.writerow([mod, atype, ctag, r["t_end"], r["n_intact"], r["n_lost"], r["n_gained"], r["dT"], r["dT_nonswitch"], r["dT_switch"], r["dFF"]])
            ra = cd.get("robustness_audit", {})
            for ctag, rows in ra.get("grid_phase_shifts_125", {}).items():
                for r in rows:
                    w.writerow([mod, "grid_phase_1.25deg", ctag, r["shift"], r["n_intact"], r["n_lost"], r["n_gained"], r["dT"], r["dT_nonswitch"], r["dT_switch"], r["dFF"]])
            for r in ra.get("dense_deforestation_125", []):
                w.writerow([mod, "dense_deforestation_1.25deg", "D0_M4", r["deforest_frac"], r["n_intact"], r["n_lost"], r["n_gained"], r["dT"], r["dT_nonswitch"], r["dT_switch"], r["dFF"]])
            for r in ra.get("native_grid_zero_interp", []):
                w.writerow([mod, "native_grid_zero_interp", "D0_M4", r["deforest_frac"], r["n_intact"], r["n_lost"], r["n_gained"], r["dT"], r["dT_nonswitch"], r["dT_switch"], r["dFF"]])
            for r in ra.get("kernel_structure_125", []):
                w.writerow([mod, "kernel_structure_1.25deg", r["case"], f"L{int(r['L_km'])}_a{r['aniso']}", r["n_intact"], r["n_lost"], r["n_gained"], r["dT"], r["dT_nonswitch"], r["dT_switch"], r["dFF"]])

    print(f"[wrote] {out1}, {out2}, {out3}, {out4}, {out5}")


if __name__ == "__main__":
    main()
