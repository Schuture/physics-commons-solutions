#!/usr/bin/env python3
"""Summarize all Suite 1 & Suite 2 numerical convergence and systematic checks into CSV/MD."""
import csv
import glob
import os
import sys
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from analyze_kernels import analyze_suite1_file, analyze_suite2_file


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--conv-dir", required=True)
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args()
    cd = args.conv_dir
    od = args.out_dir
    os.makedirs(od, exist_ok=True)

    s1_tests = []
    specs_s1 = [
        ("rtol", "1e-8", "s1_rt_1e-8.csv", 1.0, 0.5),
        ("rtol", "1e-9", "s1_rt_1e-9.csv", 1.0, 0.5),
        ("rtol", "1e-10", "s1_rt_1e-10.csv", 1.0, 0.5),
        ("s_off_mult", "5.0", "s1_soff_5.0.csv", 1.0, 0.5),
        ("s_off_mult", "10.0", "s1_soff_10.0.csv", 1.0, 0.5),
        ("s_off_mult", "20.0", "s1_soff_20.0.csv", 1.0, 0.5),
        ("eps_hop", "0.0", "s1_ehop_0.0.csv", 1.0, 0.5),
        ("eps_hop", "1e-5", "s1_ehop_1e-5.csv", 1.0, 0.5),
        ("eps_hop", "1e-6", "s1_ehop_1e-6.csv", 1.0, 0.5),
        ("eps_hop", "1e-7", "s1_ehop_1e-7.csv", 1.0, 0.5),
        ("N", "500", "s1_N_500.csv", 1.0, 0.5),
        ("N", "1000", "s1_N_1000.csv", 1.0, 0.5),
        ("N", "2000", "s1_N_2000.csv", 1.0, 0.5),
        ("N", "4000", "s1_N_4000.csv", 1.0, 0.5),
        ("RDMD_delta12", "10", "s1_rdmd_d10.csv", 1.0, 0.5),
        ("RDMD_delta12", "100", "s1_rdmd_d100.csv", 1.0, 0.5),
        ("RDMD_delta12", "1000", "s1_rdmd_d1000.csv", 1.0, 0.5),
        ("RDMD_delta12", "10000", "s1_rdmd_d10000.csv", 1.0, 0.5),
        ("mu100_maxt", "200", "s1_mu100_mt200.csv", 1.0, 100.0),
        ("mu100_maxt", "1000", "s1_mu100_mt1000.csv", 1.0, 100.0),
    ]
    for grp, val, fn, q, mu in specs_s1:
        p = os.path.join(cd, fn)
        if not os.path.exists(p):
            continue
        r = analyze_suite1_file(p, q, mu)
        if r:
            s1_tests.append({
                "sweep": grp, "value": val, "n_tot": r["n_tot"], "n_esc": r["n_esc"],
                "f_esc": r["f_esc"], "f_triple": r["f_triple"], "f_badE": r["f_badE"],
                "p_ej0": r["p_ej0"], "p_ej1": r["p_ej1"], "p_ej2": r["p_ej2"],
                "gamma": r["gamma"], "gamma_se": r["gamma_se"],
                "alpha_fit": r["alpha_fit"], "alpha_se": r["alpha_se"],
                "K_cap100": r["K_cap100"], "K_cap100_se": r["K_cap100_se"],
                "med_dE_post": r["med_dE_post"], "p95_dE_post": r["p95_dE_post"],
            })
    if s1_tests:
        with open(os.path.join(od, "convergence_suite1.csv"), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(s1_tests[0].keys()))
            w.writeheader(); w.writerows(s1_tests)

    s2_tests = []
    specs_s2 = [
        ("rtol", "1e-8", "s2_rt_1e-8.csv", 0),
        ("rtol", "1e-9", "s2_rt_1e-9.csv", 0),
        ("rtol", "1e-10", "s2_rt_1e-10.csv", 0),
        ("eps_hop", "0.0", "s2_ehop_0.0.csv", 0),
        ("eps_hop", "1e-5", "s2_ehop_1e-5.csv", 0),
        ("eps_hop", "1e-6", "s2_ehop_1e-6.csv", 0),
        ("eps_hop", "1e-7", "s2_ehop_1e-7.csv", 0),
        ("max_t_mult", "200", "s2_mt_200.csv", 0),
        ("max_t_mult", "500", "s2_mt_500.csv", 0),
        ("max_t_mult", "1500", "s2_mt_1500.csv", 0),
        ("rp_mode", "0_log_rp", "s2_mt_500.csv", 0),
        ("rp_mode", "1_unif_b2", "s2_rpmode1.csv", 1),
        ("N", "500", "s2_N_500.csv", 0),
        ("N", "1000", "s2_N_1000.csv", 0),
        ("N", "2000", "s2_N_2000.csv", 0),
        ("N", "4000", "s2_N_4000.csv", 0),
    ]
    for grp, val, fn, rpm in specs_s2:
        p = os.path.join(cd, fn)
        if not os.path.exists(p):
            continue
        r = analyze_suite2_file(p, 1.0, 0.5, 0.01, 0.1, 0.02, 15.0, rpm)
        if r:
            s2_tests.append({
                "sweep": grp, "value": val, "n_tot": r["n_tot"], "n_esc": r["n_esc"],
                "f_res": r["f_res"], "f_badE": r["f_badE"], "f_ion": r["f_ion"],
                "sigma_pert_j": r["sigma_pert_j"], "sigma_pert_j_se": r["sigma_pert_j_se"],
                "sigma_tau10": r["sigma_tau10"], "sigma_tau10_se": r["sigma_tau10_se"],
                "sigma_swap": r["sigma_swap"],
                "gamma_close": r["gamma_close"], "gamma_close_se": r["gamma_close_se"],
                "p_ej2_close": r["p_ej2_close"], "med_dE_err": r["med_dE_err"], "p95_dE_err": r["p95_dE_err"],
            })
    if s2_tests:
        with open(os.path.join(od, "convergence_suite2.csv"), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(s2_tests[0].keys()))
            w.writeheader(); w.writerows(s2_tests)
    print(f"Wrote {len(s1_tests)} Suite-1 and {len(s2_tests)} Suite-2 convergence rows.")


if __name__ == "__main__":
    main()
