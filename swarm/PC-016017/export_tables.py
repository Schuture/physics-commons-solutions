#!/usr/bin/env python3
"""
Export compact human-readable CSV tables (regional diagnostics, Shapley VPD
decomposition, window sensitivity, coupled M0->M4 ablation, convergence) from
esm_aridity_summary.json and coupled_stability_results.json.
"""
import csv
import json
import os


def main():
    data_dir = "submission/PC-016017/data"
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
                    "dT_intact", "d_ff_intact", "dP_eff_intact", "NW_dT", "NE_dT", "SW_dT", "SE_dT"])
        for mod, cd in c.items():
            for dtag, modes in cd["ablations"].items():
                for mode, st in modes.items():
                    rr = st["regions"]
                    w.writerow([mod, dtag, mode, st["ssp_T_intact"], st["sai_T_intact"],
                                st["dT_intact"], st["d_ff_intact"], st["dP_eff_intact"],
                                rr["NW"]["dT"], rr["NE"]["dT"], rr["SW"]["dT"], rr["SE"]["dT"]])

    print(f"[wrote] {out1}, {out2}, {out3}")


if __name__ == "__main__":
    main()
