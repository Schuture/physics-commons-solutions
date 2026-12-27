#!/usr/bin/env python3
"""
Master Reproducible Analysis Pipeline for PC-001001:
  "Particle Acceleration at Relativistic Collisionless Shocks:
   Kinetic Transport in Spatially Decaying Weibel Turbulence + Ambient Magnetization
   and Intermittent-Field Synchrotron/KN-SSC Confrontation with 2026 GRB Observations."

Usage (100% offline deterministic, ~90-120 s on 1 CPU core):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-001001/run_all.py
"""

import os
import sys
import json
import time
import argparse
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)

from shock_transport_mc import analytic_shock_scales, run_mc_experiment
from grb_intermittent_afterglow import (
    HUANG26_GRBS, WU26_BENCHMARKS,
    build_intermittent_epsB_pdf, solve_afterglow_spectrum,
    compute_intermittent_cutoff_boost_factor, huang2026_eats_psi_bounds,
)


def strip_arrays(d):
    """Remove bulky plotting arrays from MC/spectrum dicts before saving compact JSON."""
    drop = {"g_c", "gdNdg_last", "mu_c", "ang_last", "E_obs_eV", "nuFnu_syn", "nuFnu_ic"}
    return {k: v for k, v in d.items() if k not in drop}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--part2-only", action="store_true",
                        help="Reuse saved Part I results in data_cache/results_all.json and recompute Part II only (~15 s)")
    args = parser.parse_args()

    t0 = time.time()
    out_dir = os.path.join(SCRIPT_DIR, "data_cache")
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, "results_all.json")

    print("================================================================================")
    print("  PC-001001 MASTER PIPELINE: DECAYING-TURBULENCE SHOCK MC & INTERMITTENT GRBs")
    print("================================================================================")

    if args.part2_only and os.path.exists(out_path):
        print("\n[1-2/4] Reusing saved Part I results from data_cache/results_all.json (--part2-only)...", flush=True)
        prev = json.load(open(out_path))
        p1_bench = prev["part1_benchmarks"]
        alpha_scan = prev["part1_alpha_scan"]
        gd_phase = prev["part1_gd26_phase_diagram"]
        conv_mc = prev["part1_convergence"]
    else:
        # ==========================================================================
        # PART I: RELATIVISTIC SHOCK KINETIC TRANSPORT (ANALYTICAL + C MONTE CARLO)
        # ==========================================================================
        print("\n[1/4] Part I Limiting-Case Benchmarks (Kirk+00/Huang+23/Sironi+13)...", flush=True)
        # L1: Parallel shock (alpha=0, sigma=0) -> s = 38/9 = 4.222, gamma_c ~ t^{1/2}
        L1 = run_mc_experiment(alpha_u=0.0, alpha_d=0.0, omega_d=0.0, gamma_inj=100.0,
                               t_snaps=(1e6, 1e7, 1e8, 1e9), dt_frac=0.004, n_part=2000, seed=101)
        # L2: Magnetized downstream revival (Huang+23 Fig 3: g_max- = 3e4, g_max+ = 6e6 -> Bohm gamma_c ~ t)
        L2 = run_mc_experiment(alpha_u=0.0, alpha_d=0.0, omega_d=1.0/3e4, nu0_u=1.0, nu0_d=1.0,
                               gamma_inj=3e3, gmin=1e3, gmax=1e8,
                               t_snaps=(3e8, 3e9, 3e10, 3e11), dt_frac=0.005, n_part=1000, seed=102)
        # L3: Magnetized both sides (Huang+23 Fig 2 / Sironi+13: g_max+ = 600 << g_max- = 3e4 -> cutoff)
        L3 = run_mc_experiment(alpha_u=0.0, alpha_d=0.0, omega_d=1.0/3e4, nu0_u=1e-4, nu0_d=1.0,
                               gamma_inj=1e3, gmin=5e2, gmax=1e7,
                               t_snaps=(1e9, 1e10, 1e11), dt_frac=0.005, n_part=1000, seed=103)
        l2_cuts = [f"{s['gamma_cut_10']:.2e}" for s in L2["snapshots"]]
        l3_cuts = [f"{s['gamma_cut_10']:.2e}" for s in L3["snapshots"]]
        print(f"  L1 Parallel (a=0, sig=0): s={L1['snapshots'][-1]['s_index']:.3f} (exact 4.222), p_t={L1['p_t_gamma_cut10']:.3f} (exact 0.500)")
        print(f"  L2 Revival  (g-=3e4, g+=6e6): s={L2['snapshots'][-1]['s_index']:.3f} (Kirk+23: 4.17), "
              f"g_cut10={l2_cuts}, p_t={L2['p_t_gamma_cut10']:.3f}")
        print(f"  L3 Both-Mag (g+=600, g-=3e4): g_cut10={l3_cuts}")
        p1_bench = {"L1_parallel": strip_arrays(L1), "L2_revival": strip_arrays(L2), "L3_both_mag": strip_arrays(L3)}

        print("\n[2/4] Part I Decay Scaling Theorem (alpha_c = 1) & Garasev+26 Phase Diagram...", flush=True)
        alpha_scan = []
        for i_a, ad in enumerate([0.0, 0.4, 0.6, 0.8, 1.0, 1.2, 1.5]):
            ra = run_mc_experiment(alpha_u=ad, alpha_d=ad, x0_u=5e5, x0_d=5e5, omega_d=0.0,
                                   gamma_inj=100.0, t_snaps=(1e7, 1e8, 1e9, 5e9),
                                   dt_frac=0.005, n_part=2500, split_stride=3, max_gen=9, seed=200 + i_a)
            sn = ra["snapshots"]
            p_t_late = float(np.polyfit(np.log10([sn[1]["t_df"], sn[2]["t_df"], sn[3]["t_df"]]),
                                        np.log10([sn[1]["gamma_cut_10"], sn[2]["gamma_cut_10"], sn[3]["gamma_cut_10"]]), 1)[0])
            p_t_eff = float(np.polyfit(np.log10([sn[1]["t_df"], sn[2]["t_df"], sn[3]["t_df"]]),
                                       np.log10([sn[1]["gamma_eff_int"], sn[2]["gamma_eff_int"], sn[3]["gamma_eff_int"]]), 1)[0])
            pt_th = 0.5 * (1.0 - ad) if ad < 1.0 else 0.0
            entry = strip_arrays(ra)
            entry["alpha"] = ad
            entry["p_t_theory"] = pt_th
            entry["p_t_late"] = p_t_late
            entry["p_t_eff_late"] = p_t_eff
            alpha_scan.append(entry)
            print(f"  alpha={ad:.1f} | p_t_late={p_t_late:.3f} (eff={p_t_eff:.3f}, th={pt_th:.3f}) | "
                  f"g_cut10={[round(s['gamma_cut_10']) for s in sn]} | g_eff={[round(s['gamma_eff_int']) for s in sn]} | "
                  f"s_last={sn[-1]['s_index']:.2f}")

        gd_phase = []
        gd_configs = [
            ("GD26_sigma0_nocool",      1.2, 0.8, 0.05, 1.0, 5e4, 2e5, 0.0,     0.0),
            ("GD26_weakB_rescue",       1.2, 0.8, 0.05, 1.0, 5e4, 2e5, 3e-5,    0.0),
            ("GD26_modB_mag_cut",       1.2, 0.8, 0.05, 1.0, 5e4, 2e5, 2e-4,    0.0),
            ("GD26_strongB_quench",     1.2, 0.8, 0.05, 1.0, 5e4, 2e5, 1e-3,    0.0),
            ("GD26_sigma0_syn_cool",    1.2, 0.8, 0.05, 1.0, 5e4, 2e5, 0.0,     1e-11),
            ("Homog_ref_weakB",         0.0, 0.0, 0.05, 1.0, 5e4, 2e5, 3e-5,    0.0),
            ("Homog_ref_modB",          0.0, 0.0, 0.05, 1.0, 5e4, 2e5, 2e-4,    0.0),
        ]
        for idx_c, (label, au, ad, nuu, nud, x0u, x0d, omd, csd) in enumerate(gd_configs):
            is_homog = label.startswith("Homog_")
            np_run = 1000 if is_homog else 2500
            mg_run = 7 if is_homog else 9
            rc = run_mc_experiment(alpha_u=au, alpha_d=ad, nu0_u=nuu, nu0_d=nud,
                                   x0_u=x0u, x0_d=x0d, omega_d=omd, csyn_d=csd, csyn_u=0.05*csd,
                                   gamma_inj=100.0, t_snaps=(1e7, 1e8, 1e9, 5e9),
                                   dt_frac=0.005, n_part=np_run, split_stride=3, max_gen=mg_run, seed=300 + idx_c)
            e_c = strip_arrays(rc)
            e_c["label"] = label
            e_c["params"] = {"alpha_u": au, "alpha_d": ad, "nu0_u": nuu, "x0_u": x0u, "x0_d": x0d,
                             "omega_d": omd, "csyn_d": csd}
            gd_phase.append(e_c)
            sn = rc["snapshots"]
            an = rc["analytic"]
            print(f"  {label:22s} | g_max-(dec)={an['gamma_max_d_dec']:8.0f} | g_max+(dec)={an['gamma_max_u_dec']:8.0f} | "
                  f"g_stall+={an['gamma_stall_u']:6.0f} | g_cut10(5e9)={sn[-1]['gamma_cut_10']:8.0f} | g_eff={sn[-1]['gamma_eff_int']:8.0f} | "
                  f"s={sn[-1]['s_index']:4.2f} | surf={sn[-1]['surf_aniso_enh']:.2f} | esc_u={rc['n_esc_u']}", flush=True)

        print("\n  Running Part I MC Convergence Scans (dt_frac, n_part, max_gen — 1 step beyond reliance)...", flush=True)
        conv_mc = {"test_case": "alpha=0.6_t=1e9", "reliance": {"dt_frac": 0.005, "n_part": 1500, "max_gen": 8, "split_stride": 3},
                   "dt_scan": [], "npart_scan": [], "gen_scan": []}
        for dtf in [0.015, 0.005, 0.002]:
            r = run_mc_experiment(alpha_u=0.6, alpha_d=0.6, x0_u=5e5, x0_d=5e5, omega_d=0.0,
                                  gamma_inj=100.0, t_snaps=(1e8, 1e9), dt_frac=dtf, n_part=1500, split_stride=3, max_gen=8, seed=401)
            sn = r["snapshots"][-1]
            conv_mc["dt_scan"].append({"dt_frac": dtf, "s": sn["s_index"], "g_eff_int": sn["gamma_eff_int"],
                                       "g_cut_10": sn["gamma_cut_10"], "n_cross": r["n_cross"]})
        for np_c in [800, 1500, 3500]:
            r = run_mc_experiment(alpha_u=0.6, alpha_d=0.6, x0_u=5e5, x0_d=5e5, omega_d=0.0,
                                  gamma_inj=100.0, t_snaps=(1e8, 1e9), dt_frac=0.005, n_part=np_c, split_stride=3, max_gen=8, seed=402)
            sn = r["snapshots"][-1]
            conv_mc["npart_scan"].append({"n_part": np_c, "s": sn["s_index"], "g_eff_int": sn["gamma_eff_int"],
                                          "g_cut_10": sn["gamma_cut_10"], "n_cross": r["n_cross"]})
        for mg in [6, 8, 10]:
            r = run_mc_experiment(alpha_u=0.6, alpha_d=0.6, x0_u=5e5, x0_d=5e5, omega_d=0.0,
                                  gamma_inj=100.0, t_snaps=(1e8, 1e9), dt_frac=0.005, n_part=1500, split_stride=3, max_gen=mg, seed=403)
            sn = r["snapshots"][-1]
            conv_mc["gen_scan"].append({"max_gen": mg, "s": sn["s_index"], "g_eff_int": sn["gamma_eff_int"],
                                        "g_cut_10": sn["gamma_cut_10"], "n_cross": r["n_cross"]})
        print("    dt_scan:", [(x["dt_frac"], round(x["s"], 3), round(x["g_eff_int"]), round(x["g_cut_10"])) for x in conv_mc["dt_scan"]])
        print("    npart_scan:", [(x["n_part"], round(x["s"], 3), round(x["g_eff_int"]), round(x["g_cut_10"])) for x in conv_mc["npart_scan"]])
        print("    gen_scan:", [(x["max_gen"], round(x["s"], 3), round(x["g_eff_int"]), round(x["g_cut_10"])) for x in conv_mc["gen_scan"]])

    # ==========================================================================
    # PART II: INTERMITTENT + DECAYING-FIELD GRB AFTERGLOWS (WU+26 & HUANG+26)
    # ==========================================================================
    print("\n[3/4] Part II Intermittent eps_B PDFs & Wu et al. (May 2026) F-Diagnostic Confrontation...", flush=True)
    pdf_boosts = [
        compute_intermittent_cutoff_boost_factor(kappa=1.0, tail_slope=0.5, p=2.2, cut_shape="sharp"),
        compute_intermittent_cutoff_boost_factor(kappa=3.0, tail_slope=0.5, p=2.2, cut_shape="sharp"),
        compute_intermittent_cutoff_boost_factor(kappa=25.0, tail_slope=0.5, p=2.2, cut_shape="sharp"),
        compute_intermittent_cutoff_boost_factor(kappa=100.0, tail_slope=0.5, p=2.2, cut_shape="sharp"),
        compute_intermittent_cutoff_boost_factor(kappa=25.0, tail_slope=0.35, p=2.2, cut_shape="sharp"),
        compute_intermittent_cutoff_boost_factor(kappa=25.0, tail_slope=0.5, p=2.2, cut_shape="exp"),
        compute_intermittent_cutoff_boost_factor(kappa=25.0, tail_slope=0.5, p=2.2, cut_shape="superexp"),
    ]
    b25 = pdf_boosts[2]
    b100 = pdf_boosts[3]
    for b_row in pdf_boosts:
        print(f"  PDF kap={b_row['kappa']:5.1f} slope={b_row['tail_slope']:.2f} cut={b_row['cut_shape']:8s} | "
              f"vol50={b_row['vol50']*100:5.2f}% | boost_1e={b_row['boost_1e']:.3f}x | boost_10%={b_row['boost_10pct']:.3f}x")

    # Explicit Wu+26 Fig. 1 Benchmark (E=1e54, n=0.5, T=100s, z=0, eps_e=0.1, eps_B=3.5e-3, p=2.4)
    wu_fig1 = {
        "PIC_unif": strip_arrays(solve_afterglow_spectrum(1e54, 0.5, 100.0, 0.0, 0.1, 3.5e-3, 2.4, "PIC", kappa=1.0)),
        "PIC_kap25": strip_arrays(solve_afterglow_spectrum(1e54, 0.5, 100.0, 0.0, 0.1, 3.5e-3, 2.4, "PIC", kappa=25.0)),
        "PIC_kap25_superexp": strip_arrays(solve_afterglow_spectrum(1e54, 0.5, 100.0, 0.0, 0.1, 3.5e-3, 2.4, "PIC", kappa=25.0, cut_shape="superexp")),
        "Bohm_unif": strip_arrays(solve_afterglow_spectrum(1e54, 0.5, 100.0, 0.0, 0.1, 3.5e-3, 2.4, "Bohm", kappa=1.0)),
    }
    print(f"  L4 Wu+26 Fig.1 bench     | PIC_unif: Egap={wu_fig1['PIC_unif']['E_gap_GeV']:.2f} GeV, F={wu_fig1['PIC_unif']['F_diag']:.2f} "
          f"| kap25: Egap={wu_fig1['PIC_kap25']['E_gap_GeV']:.2f}, F={wu_fig1['PIC_kap25']['F_diag']:.2f} "
          f"| Bohm: F={wu_fig1['Bohm_unif']['F_diag']:.2f}")

    # Wu et al. (2026) 3 benchmark bursts across 5 models
    wu_bursts = []
    for bm in WU26_BENCHMARKS:
        models = {}
        for mname, mode, kap, ad in [
            ("PIC_unif", "PIC", 1.0, 0.0),
            ("PIC_gauss", "PIC", 3.0, 0.0),
            ("PIC_kap25", "PIC", 25.0, 0.0),
            ("PIC_kap25_dec08", "PIC", 25.0, 0.8),
            ("Bohm_unif", "Bohm", 1.0, 0.0),
        ]:
            res = solve_afterglow_spectrum(bm["E_iso"], bm["n0"], bm["T_obs"], bm["z"],
                                           bm["eps_e"], bm["eps_B"], bm["p"], mode,
                                           kappa=kap, alpha_d=ad)
            models[mname] = strip_arrays(res)
        wu_bursts.append({"burst": bm, "models": models})
        mu, mi, md, mb = models["PIC_unif"], models["PIC_kap25"], models["PIC_kap25_dec08"], models["Bohm_unif"]
        print(f"  {bm['name']:24s} | PIC_unif: Ecut10={mu['E_cut_10_GeV']:.2f} GeV, Egap={mu['E_gap_GeV']:.2f}, F={mu['F_diag']:.2f} "
              f"| PIC_kap25: Ecut10={mi['E_cut_10_GeV']:.2f} ({mi['E_cut_10_GeV']/max(mu['E_cut_10_GeV'],1e-9):.2f}x), Egap={mi['E_gap_GeV']:.2f}, F={mi['F_diag']:.2f} "
              f"| +dec0.8: Ecut10={md['E_cut_10_GeV']:.2f}, F={md['F_diag']:.2f} | Bohm: Ecut10={mb['E_cut_10_GeV']:.1f}, F={mb['F_diag']:.2f}")

    # Wu et al. (2026) (E_iso, n0) 4x4 grid at T_obs = 250 s, z = 0.2, eps_e = 0.1, eps_B = 3.5e-3, p = 2.4 (matching Fig. 2!)
    wu_grid = []
    for E_i in [1e52, 1e53, 1e54, 1e55]:
        for n_i in [1e-2, 5e-2, 1.5e-1, 5e-1]:
            ru = solve_afterglow_spectrum(E_i, n_i, 250.0, 0.2, 0.1, 3.5e-3, 2.4, "PIC", kappa=1.0, n_g=120, n_nu=180, n_u=200)
            ri = solve_afterglow_spectrum(E_i, n_i, 250.0, 0.2, 0.1, 3.5e-3, 2.4, "PIC", kappa=25.0, n_g=120, n_nu=180, n_u=200)
            rb = solve_afterglow_spectrum(E_i, n_i, 250.0, 0.2, 0.1, 3.5e-3, 2.4, "Bohm", kappa=1.0, n_g=120, n_nu=180, n_u=200)
            # Exact Wu+26 Eq. (42) & Eq. (B31) analytic formulas (verified from 2601.19135.pdf p. 7 & p. 16!):
            # F(Y>=1) = 2.2 * eps_{e,-1}^{1.3} * eps_{B,-2.5}^{-0.1} * E_{54}^{-0.78} * n_0^{-1.6} * T_2^{-0.95}
            F_eq42 = 2.2 * (1.0**1.3) * ((3.5e-3 / 10**(-2.5))**(-0.1)) * ((E_i / 1e54)**(-0.78)) * (n_i**(-1.6)) * ((250.0 / 100.0)**(-0.95))
            wu_grid.append({
                "E_iso": E_i, "n0": n_i, "F_wu_eq42": float(F_eq42),
                "Egap_unif_GeV": ru["E_gap_GeV"], "Egap_kap25_GeV": ri["E_gap_GeV"],
                "F_pic_unif": ru["F_diag"], "F_pic_kap25": ri["F_diag"], "F_bohm_unif": rb["F_diag"],
                "F_reduction_kap25": float(ri["F_diag"] / max(ru["F_diag"], 1e-12)),
                "Ecut10_boost_kap25": float(ri["E_cut_10_GeV"] / max(ru["E_cut_10_GeV"], 1e-12)),
            })

    # Part II Radiation Convergence Table (reliance: 140,220,240; beyond: 220,340,400 on sGRB 200 Mpc kappa=25)
    conv_rad = {"reliance": {"n_g": 140, "n_nu": 220, "n_u": 240}, "grid_scan": []}
    for ng, nnu, nu_ in [(90, 140, 140), (140, 220, 240), (220, 340, 400)]:
        r = solve_afterglow_spectrum(2e52, 1e-3, 250.0, 0.045, 0.1, 1e-3, 2.17, "PIC",
                                     kappa=25.0, n_g=ng, n_nu=nnu, n_u=nu_)
        conv_rad["grid_scan"].append({"n_g": ng, "n_nu": nnu, "n_u": nu_,
                                      "E_cut_e_GeV": r["E_cut_e_GeV"], "E_cut_10_GeV": r["E_cut_10_GeV"],
                                      "E_gap_GeV": r["E_gap_GeV"], "F_diag": r["F_diag"]})
    print("  Part II Rad Convergence (sGRB kap25):",
          [(x["n_g"], round(x["E_cut_10_GeV"], 4), round(x["E_gap_GeV"], 3), round(x["F_diag"], 2)) for x in conv_rad["grid_scan"]])

    # ==========================================================================
    # HUANG ET AL. (JUL 2026) 6 LATE-TIME SWIFT/XRT GRBs (ISM & WIND)
    # ==========================================================================
    print("\n[4/4] Part II Huang et al. (Jul 2026) 6 Late-Time Swift/XRT GRBs (ISM & Wind)...", flush=True)
    huang_results = {}
    for med in ["ISM", "Wind"]:
        h_u = huang2026_eats_psi_bounds(medium=med, boost_interm=1.0, ell_w=10.0)
        h_k25_1e = huang2026_eats_psi_bounds(medium=med, boost_interm=b25["boost_1e"], ell_w=10.0)
        h_k25_10 = huang2026_eats_psi_bounds(medium=med, boost_interm=b25["boost_10pct"], ell_w=10.0)
        h_k100 = huang2026_eats_psi_bounds(medium=med, boost_interm=b100["boost_1e"], ell_w=10.0)
        h_lw60_u = huang2026_eats_psi_bounds(medium=med, boost_interm=1.0, ell_w=60.0)
        h_lw60_i = huang2026_eats_psi_bounds(medium=med, boost_interm=b25["boost_1e"], ell_w=60.0)
        h_lw100_i = huang2026_eats_psi_bounds(medium=med, boost_interm=b25["boost_1e"], ell_w=100.0)
        # Also compute exact minimum ell_w required to reach Psi/Eg53 = 1 (at t_j = 1e5 s) with & without kappa=25!
        # Since Psi ~ ell_w^{-4} (as h*nu_sat ~ Psi^{1/2} * ell_w^2), ell_w_min = 10 * (Psi_lw10 / 1.0)^{1/4}!
        lw_req = []
        for u_row, k_row in zip(h_u, h_k25_1e):
            p_u = u_row["Psi_over_Eg53_by_tj"]["1e+05"]
            p_k = k_row["Psi_over_Eg53_by_tj"]["1e+05"]
            lw_req.append({
                "name": u_row["name"],
                "ell_w_min_unif_psi1": float(10.0 * max(1.0, p_u)**0.25),
                "ell_w_min_kap25_psi1": float(10.0 * max(1.0, p_k)**0.25),
                "ell_w_min_kap25_psi01": float(10.0 * max(1.0, p_k / 0.1)**0.25),
            })
        huang_results[med] = {
            "unif_lw10": h_u, "kap25_1e_lw10": h_k25_1e, "kap25_10pct_lw10": h_k25_10,
            "kap100_1e_lw10": h_k100, "unif_lw60": h_lw60_u, "kap25_1e_lw60": h_lw60_i,
            "kap25_1e_lw100": h_lw100_i, "ell_w_required_tj1e5": lw_req,
        }
        print(f"  {med} (t_j=1e5 s) min ell_w for Psi/Eg53=1:")
        for r_l, u_r, k_r in zip(lw_req, h_u, h_k25_1e):
            print(f"    {r_l['name']:12s}: Psi_unif={u_r['Psi_over_Eg53_by_tj']['1e+05']:7.2f} -> Psi_kap25={k_r['Psi_over_Eg53_by_tj']['1e+05']:6.2f} "
                  f"| ell_w_min(unif)={r_l['ell_w_min_unif_psi1']:4.1f}, ell_w_min(kap25)={r_l['ell_w_min_kap25_psi1']:4.1f} (at epsB=1e-4: {r_l['ell_w_min_kap25_psi01']:4.1f})")

    results = {
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "runtime_sec": round(time.time() - t0, 2),
        "part1_benchmarks": p1_bench,
        "part1_alpha_scan": alpha_scan,
        "part1_gd26_phase_diagram": gd_phase,
        "part1_convergence": conv_mc,
        "part2_pdf_boosts": pdf_boosts,
        "part2_wu26_fig1_bench": wu_fig1,
        "part2_wu26_benchmarks": wu_bursts,
        "part2_wu26_grid": wu_grid,
        "part2_convergence": conv_rad,
        "part2_huang26_grbs": huang_results,
    }
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\n[DONE] Saved complete PC-001001 results to {out_path} in {results['runtime_sec']:.1f} s.")


if __name__ == "__main__":
    main()
