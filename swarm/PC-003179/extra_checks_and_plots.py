#!/usr/bin/env python3
"""
Coupled Spin-Soltan-Bellman Compatibility Synthesis (Theorem 1D Population Optimization
over Mass-Dependent R(M) on the Sampled DP Bellman Curve vs Uniform-R Restriction) +
Fixed-A Ridge + Convergence + Summary Figure.
"""

import json
import math
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import lil_matrix
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from theorem1_variational_bounds import (
    eps_isco_kerr, W_minor_analytic, solve_unconstrained_ceiling,
    solve_budget_constrained_bellman, optimize_population_soltan_ceiling, solve_chi_crit,
    certify_dual_bellman_continuous, eval_certified_population_upper,
)
from bhmf_catalog_and_benchmarks import build_all_bhmfs, compute_bhmf_moments, pz_pq_moments
from discrete_spectrum_cw_audit import (
    load_ng15_kde_dataset, compute_chirp_mass_function, build_redshift_grid,
    compute_luminosity_function_dNdlog10h2, invert_compound_poisson_fft,
    eval_free_spectrum_likelihood, compute_cw_expected_detections,
)

BASE_DIR = Path(__file__).resolve().parent
DATA_DIR = BASE_DIR / "data"


def run():
    with open(BASE_DIR / "bhmf_audit_results.json") as f:
        bhmf_res = json.load(f)
    with open(BASE_DIR / "discrete_cw_audit_results.json") as f:
        disc_res = json.load(f)

    # Dense spin grid for Theorem 1D DP spin curves, grid peaks, and Table 4.2
    spins_dense = [-0.998, -0.5, 0.0, 0.1, 0.3, 0.39, 0.5, 0.6, 0.67, 0.7, 0.75, 0.77, 0.8, 0.85, 0.9, 0.91, 0.95]
    spins_plot_a = [-0.998, 0.0, 0.5, 0.7, 0.9]
    dp_tables, unc_tables, dp_diag = {}, {}, {}
    for chi in spins_dense:
        Rg, Bg, _, it_c, diff_c = solve_budget_constrained_bellman(
            chi, chi, R_max=12.0, n_R=800, n_x=400, n_alpha=61, tol=1e-9, n_iter=300
        )
        dp_tables[chi] = (Rg, Bg)
        dp_diag[chi] = (it_c, diff_c)
        unc_tables[chi] = solve_unconstrained_ceiling(chi, chi)

    u_agn_med = 4.81e5 / 9.0
    u_agn_hi = (4.81e5 + 1.24e5) / 9.0
    u_agn_lo = (4.81e5 - 0.99e5) / 9.0
    moms = pz_pq_moments()

    # Exact BHMF grids matching bhmf_catalog_and_benchmarks.py (log10_M in [6.0, 12.5], n_M=1600)
    log10_M_pop, bhmfs_pop = build_all_bhmfs(n_M=1600, log10_M_min=6.0, log10_M_max=12.5)

    # Outward-rounded interval-arithmetic Dual Bellman continuous upper-bound certificates
    # across all 10 Table 4.2 spins (5 benchmark columns + 5 peak spins)
    cert_spins = [-0.998, 0.0, 0.1, 0.39, 0.5, 0.67, 0.7, 0.77, 0.9, 0.91]
    dual_certs = {}
    dual_cert_summary = {}
    print("=== 1A. OUTWARD-ROUNDED INTERVAL-ARITHMETIC HYBRID DUAL BELLMAN CERTIFICATION ===")
    for chi_c in cert_spins:
        cert_c = certify_dual_bellman_continuous(chi_c, n_lam=1400)
        dual_certs[chi_c] = cert_c
        dual_cert_summary[f"chi_{chi_c}"] = {
            "lam_c": cert_c["lam_c"], "R_opt_cert": cert_c["R_opt_cert"],
            "C_cert": cert_c["C_cert"], "B_inf_cert": cert_c["B_inf_cert"], "Phi0": cert_c["Phi0"],
            "max_eox_cert": cert_c["max_eox_cert"],
            "max_small_res": cert_c["max_small_res"], "max_iv_res": cert_c["max_iv_res"],
            "n_lam": cert_c["n_lam"], "n_x": cert_c["n_x"], "time_s": cert_c["time_s"],
        }
        print(f"  CERT chi={chi_c:+.3f} ({cert_c['time_s']:.2f}s): lam_c={cert_c['lam_c']:.4f}, R_opt={cert_c['R_opt_cert']:.6f}, "
              f"B_inf={cert_c['B_inf_cert']:.6f}, Phi0={cert_c['Phi0']:.6f}, "
              f"max_res=({cert_c['max_small_res']:+.1e}, {cert_c['max_iv_res']:+.1e})")

    print("\n=== 1B. THEOREM 1D: POPULATION-OPTIMIZED R(M) vs UNIFORM-R SOLTAN-PTA CEILINGS ===")
    hdr = (
        f"{'Model':21s} | {'rho':>6s} | {'chi_c':>6s} | "
        f"{'opt(-1)':>7s} | {'opt(0)':>6s} | {'opt(.5)':>7s} | {'opt(.7)':>7s} | {'opt(.9)':>7s} | "
        f"{'peak(chi)':>13s} | {'u(.5)':>6s} | {'u(.7)':>6s} | {'u(.9)':>6s}"
    )
    print(hdr)
    print("-" * len(hdr))

    models_ordered = [
        "LM24_Comb+MM13", "LM24_Dyn+MM13", "LM24_SPS+MM13",
        "B13+MM13", "DS15+MM13", "Leja20+MM13",
        "B10+MM13_sig", "B10+KH13_sig", "SZ25_sig_Re",
        "B10+Shankar16_sig", "LM24+Shankar16_Mstar",
    ]
    coupled_summary = {}
    spin_curves = {}
    for name in models_ordered:
        st = bhmf_res[name]["LM24_kernel"]
        phi = bhmfs_pop[name]
        rho = st["rho_BH"]
        A1_ref = st["A1_1yr"] / math.sqrt((moms["LM24"]["eta_mom"] / 0.25) * moms["LM24"]["z_mom"])
        A_unc_0 = A1_ref * math.sqrt(unc_tables[0.0]["B_inf"])
        chi_crit_med = solve_chi_crit(rho, u_agn_med)
        chi_crit_hi = solve_chi_crit(rho, u_agn_hi)
        chi_crit_lo = solve_chi_crit(rho, u_agn_lo)

        row = {
            "rho_BH": rho,
            "A1_eq_z0": A1_ref,
            "A_unc_chi0": A_unc_0,
            "chi_crit_med": chi_crit_med,
            "chi_crit_hi1sig": chi_crit_hi,
            "chi_crit_lo1sig": chi_crit_lo,
        }

        eval_specs = [
            ("Solt_chiM1", -0.998, u_agn_med),
            ("Solt_chi0", 0.0, u_agn_med),
            ("Solt_chi05", 0.5, u_agn_med),
            ("Solt_chi07", 0.7, u_agn_med),
            ("Solt_chi09", 0.9, u_agn_med),
            ("Solt_hi_chiM1", -0.998, u_agn_hi),
            ("Solt_hi_chi0", 0.0, u_agn_hi),
            ("Solt_hi_chi05", 0.5, u_agn_hi),
            ("Solt_hi_chi07", 0.7, u_agn_hi),
            ("Solt_hi_chi09", 0.9, u_agn_hi),
        ]
        for lbl, chi_v, u_val in eval_specs:
            eps_nt = float(eps_isco_kerr(chi_v))
            R_bar = (u_val * (1.0 - eps_nt) / eps_nt) / rho
            Rg, Bg = dp_tables[chi_v]
            B_inf_v = unc_tables[chi_v]["B_inf"]
            B_unif = 0.0 if R_bar <= 1.0 else float(np.interp(R_bar, Rg, Bg, right=B_inf_v))
            opt = optimize_population_soltan_ceiling(log10_M_pop, phi, R_bar, Rg, Bg, B_inf_v)
            row[f"R_{lbl}"] = R_bar
            row[f"B_unif_{lbl}"] = B_unif
            row[f"A_unif_{lbl}"] = A1_ref * math.sqrt(B_unif)
            row[f"B_opt_{lbl}"] = opt["B_pop"]
            row[f"A_opt_{lbl}"] = A1_ref * math.sqrt(opt["B_pop"])
            row[f"A_opt_sampled_tail_upper_{lbl}"] = A1_ref * math.sqrt(opt["B_pop_sampled_tail_upper"])
            row[f"duality_gap_{lbl}"] = opt["duality_gap"]
            B_cert_v = eval_certified_population_upper(log10_M_pop, phi, R_bar, dual_certs[chi_v])
            assert B_cert_v >= opt["B_pop"], f"Cert violated for {name} {lbl}: {B_cert_v} < {opt['B_pop']}"
            row[f"B_cert_cont_{lbl}"] = B_cert_v
            row[f"A_cert_cont_{lbl}"] = A1_ref * math.sqrt(B_cert_v)
            row[f"mu_{lbl}"] = opt["mu"]
            row[f"log10_M_thr_{lbl}"] = opt["log10_M_thr"]
            row[f"frac_mass_active_{lbl}"] = opt["frac_mass_active"]
            row[f"frac_gw_active_{lbl}"] = opt["frac_gw_active"]

        # Dense spin curve & grid peak over spins_dense (median QLF)
        c_chi, c_a_opt, c_a_unif, c_a_opt_hi = [], [], [], []
        best_opt = (0.0, None)
        best_unif = (0.0, None)
        for chi_v in spins_dense:
            eps_nt = float(eps_isco_kerr(chi_v))
            R_m = (u_agn_med * (1.0 - eps_nt) / eps_nt) / rho
            R_h = (u_agn_hi * (1.0 - eps_nt) / eps_nt) / rho
            Rg, Bg = dp_tables[chi_v]
            B_inf_v = unc_tables[chi_v]["B_inf"]
            Bu_m = 0.0 if R_m <= 1.0 else float(np.interp(R_m, Rg, Bg, right=B_inf_v))
            opt_m = optimize_population_soltan_ceiling(log10_M_pop, phi, R_m, Rg, Bg, B_inf_v)
            opt_h = optimize_population_soltan_ceiling(log10_M_pop, phi, R_h, Rg, Bg, B_inf_v)
            Ao_m = A1_ref * math.sqrt(opt_m["B_pop"])
            Au_m = A1_ref * math.sqrt(Bu_m)
            Ao_h = A1_ref * math.sqrt(opt_h["B_pop"])
            c_chi.append(chi_v)
            c_a_opt.append(Ao_m)
            c_a_unif.append(Au_m)
            c_a_opt_hi.append(Ao_h)
            if Ao_m > best_opt[0]:
                best_opt = (Ao_m, chi_v)
            if Au_m > best_unif[0]:
                best_unif = (Au_m, chi_v)

        row["A_opt_peak_med"] = best_opt[0]
        row["chi_opt_peak_med"] = best_opt[1]
        if best_opt[1] is not None and best_opt[1] in dual_certs:
            e_pk = float(eps_isco_kerr(best_opt[1]))
            R_pk = (u_agn_med * (1.0 - e_pk) / e_pk) / rho
            B_pk_cert = eval_certified_population_upper(log10_M_pop, phi, R_pk, dual_certs[best_opt[1]])
            row["B_cert_cont_peak_med"] = B_pk_cert
            row["A_cert_cont_peak_med"] = A1_ref * math.sqrt(B_pk_cert)
        else:
            row["B_cert_cont_peak_med"] = 0.0
            row["A_cert_cont_peak_med"] = 0.0
        row["A_unif_peak_med"] = best_unif[0]
        row["chi_unif_peak_med"] = best_unif[1]
        spin_curves[name] = {
            "chi": c_chi, "A_opt_med": c_a_opt, "A_unif_med": c_a_unif, "A_opt_hi1sig": c_a_opt_hi,
            "chi_crit_med": chi_crit_med, "chi_crit_hi1sig": chi_crit_hi,
        }

        A1_real_chi0 = st["A1_1yr_chi0_GR"]
        row["f_post_max_unc_cnm90"] = (1.0 - (1.60e-15 / A_unc_0)**1.2) if A_unc_0 >= 1.60e-15 else None
        row["f_post_max_K1_cnm90"] = (1.0 - (1.60e-15 / A1_real_chi0)**1.2) if A1_real_chi0 >= 1.60e-15 else None
        coupled_summary[name] = row

        fmt = lambda v: f"{v*1e15:6.3f}" if v > 0 else "INFEAS"
        cc_s = f"{chi_crit_med:+.3f}" if chi_crit_med is not None else "INFEAS"
        pk_s = f"{best_opt[0]*1e15:.3f}({best_opt[1]:+.2f})" if best_opt[1] is not None else "   INFEAS    "
        print(
            f"{name:21s} | {rho/1e5:4.2f}e5 | {cc_s:>6s} | "
            f"{fmt(row['A_opt_Solt_chiM1']):>7s} | {fmt(row['A_opt_Solt_chi0']):>6s} | "
            f"{fmt(row['A_opt_Solt_chi05']):>7s} | {fmt(row['A_opt_Solt_chi07']):>7s} | "
            f"{fmt(row['A_opt_Solt_chi09']):>7s} | {pk_s:>13s} | "
            f"{fmt(row['A_unif_Solt_chi05']):>6s} | {fmt(row['A_unif_Solt_chi07']):>6s} | {fmt(row['A_unif_Solt_chi09']):>6s}"
        )

    max_dp_it = max(v[0] for v in dp_diag.values())
    max_dp_df = max(v[1] for v in dp_diag.values())
    max_gap_all = max(abs(d[k]) for d in coupled_summary.values() for k in d if k.startswith("duality_gap_") and d[k] is not None)
    max_br_med = max((d[k] - d[k.replace("A_opt_sampled_tail_upper_", "A_opt_")]) / d[k.replace("A_opt_sampled_tail_upper_", "A_opt_")]
                     for d in coupled_summary.values() for k in d
                     if k.startswith("A_opt_sampled_tail_upper_") and "_hi_" not in k and d[k.replace("A_opt_sampled_tail_upper_", "A_opt_")] > 0)
    max_br_all = max((d[k] - d[k.replace("A_opt_sampled_tail_upper_", "A_opt_")]) / d[k.replace("A_opt_sampled_tail_upper_", "A_opt_")]
                     for d in coupled_summary.values() for k in d
                     if k.startswith("A_opt_sampled_tail_upper_") and d[k.replace("A_opt_sampled_tail_upper_", "A_opt_")] > 0)
    max_cert_dB_med = max(
        d[k] - d[k.replace("B_cert_cont_", "B_opt_")]
        for d in coupled_summary.values() for k in d
        if k.startswith("B_cert_cont_Solt_") and "_hi_" not in k and d[k.replace("B_cert_cont_", "B_opt_")] > 0
    )
    max_cert_dB_all = max(
        d[k] - d[k.replace("B_cert_cont_", "B_opt_")]
        for d in coupled_summary.values() for k in d
        if k.startswith("B_cert_cont_Solt_") and d[k.replace("B_cert_cont_", "B_opt_")] > 0
    )
    max_cert_dArel_med = max(
        (d[k] - d[k.replace("A_cert_cont_", "A_opt_")]) / d[k.replace("A_cert_cont_", "A_opt_")]
        for d in coupled_summary.values() for k in d
        if k.startswith("A_cert_cont_Solt_") and "_hi_" not in k and d[k.replace("A_cert_cont_", "A_opt_")] > 0
    )
    max_cert_dArel_all = max(
        (d[k] - d[k.replace("A_cert_cont_", "A_opt_")]) / d[k.replace("A_cert_cont_", "A_opt_")]
        for d in coupled_summary.values() for k in d
        if k.startswith("A_cert_cont_Solt_") and d[k.replace("A_cert_cont_", "A_opt_")] > 0
    )
    max_cert_dAabs_all = max(
        d[k] - d[k.replace("A_cert_cont_", "A_opt_")]
        for d in coupled_summary.values() for k in d
        if k.startswith("A_cert_cont_Solt_") and d[k.replace("A_cert_cont_", "A_opt_")] > 0
    )
    b10_d = coupled_summary["B10+MM13_sig"]
    print(f"\n  Dense-spin DP (17 spins in [-0.998, 0.95]): max_sweeps={max_dp_it}, max_diff={max_dp_df:.2e}")
    print(f"  Sampled-curve Theorem 1D primal-dual & R>12 tail brackets (sampled Bellman curve only): "
          f"max|gap|={max_gap_all:.2e}, max_rel_tail_bracket(med/all)={max_br_med:.2e}/{max_br_all:.2e}")
    print(f"  Certified continuous Dual Bellman upper bounds (all models x 5 spins, 1600-pt mass grid): "
          f"max_dB(med/all)={max_cert_dB_med:.2e}/{max_cert_dB_all:.2e}, "
          f"max_dA_rel(med/all)={max_cert_dArel_med:.2e}/{max_cert_dArel_all:.2e}, max_dA_abs={max_cert_dAabs_all*1e15:.2e}e-15")
    print(f"  Certified bracket B10+MM13 (chi=0.7): B_pop in [{b10_d['B_opt_Solt_chi07']:.8f}, {b10_d['B_cert_cont_Solt_chi07']:.8f}], "
          f"A in [{b10_d['A_opt_Solt_chi07']*1e15:.6f}, {b10_d['A_cert_cont_Solt_chi07']*1e15:.6f}]e-15")

    # Explicit constructive minor-merger step check & convergence check for Theorem 1D
    phi_b10 = bhmfs_pop["B10+MM13_sig"]
    st_b10 = bhmf_res["B10+MM13_sig"]["LM24_kernel"]
    A1_b10 = st_b10["A1_1yr"] / math.sqrt((moms["LM24"]["eta_mom"] / 0.25) * moms["LM24"]["z_mom"])
    eps07 = float(eps_isco_kerr(0.7))
    R_bar_b10_07 = (u_agn_med * (1.0 - eps07) / eps07) / st_b10["rho_BH"]
    R_sat_07 = 1.0 + eps07 / (1.0 - eps07)
    dl_p = np.diff(log10_M_pop)
    wt_p = np.zeros_like(log10_M_pop)
    wt_p[0], wt_p[-1] = 0.5 * dl_p[0], 0.5 * dl_p[-1]
    wt_p[1:-1] = 0.5 * (dl_p[:-1] + dl_p[1:])
    wm_b10 = wt_p * phi_b10 * (10.0**log10_M_pop)
    wg_b10 = wt_p * phi_b10 * (10.0**((5.0 / 3.0) * log10_M_pop))
    cum_m_above = np.cumsum((wm_b10 / np.sum(wm_b10))[::-1])[::-1]
    f_m_target = (R_bar_b10_07 - 1.0) / (R_sat_07 - 1.0)
    idx_cut = int(np.argmin(np.abs(cum_m_above - f_m_target)))
    f_m_step = float(cum_m_above[idx_cut])
    f_gw_step = float(np.sum(wg_b10[idx_cut:]) / np.sum(wg_b10))
    B_sat_07 = float(W_minor_analytic(R_sat_07, 0.7))
    A_step_b10_07 = A1_b10 * math.sqrt(f_gw_step * B_sat_07)
    minor_step_example = {
        "model": "B10+MM13_sig", "chi": 0.7, "R_bar": R_bar_b10_07, "R_sat": R_sat_07,
        "log10_M_cut": float(log10_M_pop[idx_cut]), "frac_mass_above": f_m_step,
        "frac_gw_above": f_gw_step, "B_sat": B_sat_07, "A_step": A_step_b10_07,
    }
    print(f"\n  Constructive minor-merger step (B10+MM13, chi=0.7): log10 M >= {minor_step_example['log10_M_cut']:.3f} "
          f"(f_m={f_m_step:.3f}, f_gw={f_gw_step:.3f}) -> A={A_step_b10_07*1e15:.3f}e-15 "
          f"(vs sampled-curve opt {coupled_summary['B10+MM13_sig']['A_opt_Solt_chi07']*1e15:.3f}e-15, uniform {coupled_summary['B10+MM13_sig']['A_unif_Solt_chi07']*1e15:.3f}e-15)")

    # Population optimization DP-grid & continuous-W_minor convergence audit (including (1200,500,101))
    pop_conv = []
    st_sz = bhmf_res["SZ25_sig_Re"]["LM24_kernel"]
    A1_sz = st_sz["A1_1yr"] / math.sqrt((moms["LM24"]["eta_mom"] / 0.25) * moms["LM24"]["z_mom"])
    eps09 = float(eps_isco_kerr(0.9))
    R_bar_sz_09 = (u_agn_med * (1.0 - eps09) / eps09) / st_sz["rho_BH"]
    Rd_low = np.linspace(1.0, 1.113, 10000)
    Bd_low = W_minor_analytic(Rd_low, 0.7)
    for n_R, n_x, n_a in [(200, 150, 21), (400, 250, 41), (800, 400, 61), (1200, 500, 101)]:
        Rg7, Bg7, _, _, _ = solve_budget_constrained_bellman(0.7, 0.7, R_max=12.0, n_R=n_R, n_x=n_x, n_alpha=n_a)
        Rg9, Bg9, _, _, _ = solve_budget_constrained_bellman(0.9, 0.9, R_max=12.0, n_R=n_R, n_x=n_x, n_alpha=n_a)
        o7 = optimize_population_soltan_ceiling(log10_M_pop, phi_b10, R_bar_b10_07, Rg7, Bg7, unc_tables[0.7]["B_inf"])
        o9 = optimize_population_soltan_ceiling(log10_M_pop, bhmfs_pop["SZ25_sig_Re"], R_bar_sz_09, Rg9, Bg9, unc_tables[0.9]["B_inf"])
        o7_dense_wmin = optimize_population_soltan_ceiling(
            log10_M_pop, phi_b10, R_bar_b10_07,
            np.concatenate([Rd_low, Rg7[Rg7 > 1.113]]),
            np.concatenate([Bd_low, Bg7[Rg7 > 1.113]]),
            unc_tables[0.7]["B_inf"],
        )
        pop_conv.append({
            "dp_grid": [n_R, n_x, n_a],
            "B10_MM13_chi07_B_pop": o7["B_pop"],
            "B10_MM13_chi07_A_opt": A1_b10 * math.sqrt(o7["B_pop"]),
            "B10_MM13_chi07_B_pop_dense_Wminor": o7_dense_wmin["B_pop"],
            "B10_MM13_chi07_A_opt_dense_Wminor": A1_b10 * math.sqrt(o7_dense_wmin["B_pop"]),
            "SZ25_chi09_B_pop": o9["B_pop"],
            "SZ25_chi09_A_opt": A1_sz * math.sqrt(o9["B_pop"]),
        })
        print(f"  Pop-opt DP ({n_R:4d},{n_x:3d},{n_a:3d}): B10+MM13(0.7) B_pop={o7['B_pop']:.8f} (+dense Wmin {o7_dense_wmin['B_pop']:.8f}, "
              f"A={A1_b10*math.sqrt(o7['B_pop'])*1e15:.6f}e-15), SZ25(0.9) B_pop={o9['B_pop']:.8f} (A={A1_sz*math.sqrt(o9['B_pop'])*1e15:.6f}e-15)")

    # Mass-grid convergence on fixed (800, 400, 61) DP curve for B10+MM13 chi=0.7
    mass_grid_conv = []
    for n_M_chk in [800, 1600, 3200]:
        lMc_g, bs_g = build_all_bhmfs(n_M=n_M_chk, log10_M_min=6.0, log10_M_max=12.5)
        st_g = compute_bhmf_moments(lMc_g, bs_g["B10+MM13_sig"], moms["LM24"]["z_mom"], moms["LM24"]["eta_mom"])
        Rb_g = (u_agn_med * (1.0 - eps07) / eps07) / st_g["rho_BH"]
        A1_g = st_g["A1_1yr"] / math.sqrt((moms["LM24"]["eta_mom"] / 0.25) * moms["LM24"]["z_mom"])
        og = optimize_population_soltan_ceiling(lMc_g, bs_g["B10+MM13_sig"], Rb_g, dp_tables[0.7][0], dp_tables[0.7][1], unc_tables[0.7]["B_inf"])
        mass_grid_conv.append({"n_M": n_M_chk, "R_bar": Rb_g, "B_pop": og["B_pop"], "A_opt": A1_g * math.sqrt(og["B_pop"])})
        print(f"  Mass-grid check (B10+MM13, chi=0.7) n_M={n_M_chk:4d}: B_pop={og['B_pop']:.8f}, A_opt={A1_g*math.sqrt(og['B_pop'])*1e15:.6f}e-15")

    # Independent HiGHS LP verification over arbitrary discrete heterogeneous p(R | M)
    def _solve_lp_check(lM_arr, phi_arr, R_bar_v, Rg_arr, Bg_arr, stride_M=8, stride_R=4):
        lMs, phis = lM_arr[::stride_M], phi_arr[::stride_M]
        Rgs, Bgs = Rg_arr[::stride_R], Bg_arr[::stride_R]
        if Rgs[-1] < Rg_arr[-1]:
            Rgs = np.append(Rgs, Rg_arr[-1])
            Bgs = np.append(Bgs, Bg_arr[-1])
        Ms = 10.0**lMs
        dls = np.diff(lMs)
        wts = np.zeros_like(lMs)
        wts[0], wts[-1] = 0.5 * dls[0], 0.5 * dls[-1]
        wts[1:-1] = 0.5 * (dls[:-1] + dls[1:])
        wms = wts * phis * Ms
        wgs = wts * phis * (Ms**(5.0 / 3.0))
        wms /= np.sum(wms)
        wgs /= np.sum(wgs)
        nM_s, nR_s = len(lMs), len(Rgs)
        c_lp = -(wgs[:, None] * Bgs[None, :]).ravel()
        A_eq = lil_matrix((nM_s, nM_s * nR_s), dtype=float)
        for j_m in range(nM_s):
            A_eq[j_m, j_m * nR_s:(j_m + 1) * nR_s] = 1.0
        res_lp = linprog(
            c_lp,
            A_ub=(wms[:, None] * Rgs[None, :]).ravel()[None, :],
            b_ub=np.array([R_bar_v]),
            A_eq=A_eq.tocsr(),
            b_eq=np.ones(nM_s),
            bounds=(0.0, 1.0),
            method="highs",
        )
        assert res_lp.success, f"LP verification failed: {res_lp.message}"
        return -float(res_lp.fun)

    lp_checks = []
    for m_lp, c_lp, k_lp in [
        ("B10+MM13_sig", 0.5, "Solt_chi05"),
        ("B10+MM13_sig", 0.7, "Solt_chi07"),
        ("B10+KH13_sig", 0.0, "Solt_chi0"),
        ("SZ25_sig_Re", 0.7, "Solt_chi07"),
        ("SZ25_sig_Re", 0.9, "Solt_chi09"),
    ]:
        st_lp = bhmf_res[m_lp]["LM24_kernel"]
        A1_lp = st_lp["A1_1yr"] / math.sqrt((moms["LM24"]["eta_mom"] / 0.25) * moms["LM24"]["z_mom"])
        Rb_lp = coupled_summary[m_lp][f"R_{k_lp}"]
        B_lp = _solve_lp_check(log10_M_pop, bhmfs_pop[m_lp], Rb_lp, dp_tables[c_lp][0], dp_tables[c_lp][1])
        A_lp = A1_lp * math.sqrt(B_lp)
        A_lf = coupled_summary[m_lp][f"A_opt_{k_lp}"]
        rel_lp = abs(A_lp - A_lf) / A_lf
        lp_checks.append({"model": m_lp, "chi": c_lp, "A_lp": A_lp, "A_lf": A_lf, "rel_diff": rel_lp})
        print(f"  HiGHS LP check {m_lp:14s} (chi={c_lp:+.1f}): LP={A_lp*1e15:.5f} vs LF={A_lf*1e15:.5f} (rel={rel_lp:.2e})")

    # Low-mass cutoff sensitivity check (log10_M_min = 5.0 vs 6.0)
    log10_M5, bhmfs5 = build_all_bhmfs(n_M=1800, log10_M_min=5.0, log10_M_max=12.5)
    mmin5_checks = {}
    for m_c, c_c in [("B10+MM13_sig", 0.5), ("B10+MM13_sig", 0.7), ("SZ25_sig_Re", 0.7), ("SZ25_sig_Re", 0.9)]:
        st5 = compute_bhmf_moments(log10_M5, bhmfs5[m_c], moms["LM24"]["z_mom"], moms["LM24"]["eta_mom"])
        A1_5 = st5["A1_1yr"] / math.sqrt((moms["LM24"]["eta_mom"] / 0.25) * moms["LM24"]["z_mom"])
        e_c = float(eps_isco_kerr(c_c))
        Rb5 = (u_agn_med * (1.0 - e_c) / e_c) / st5["rho_BH"]
        o5 = optimize_population_soltan_ceiling(log10_M5, bhmfs5[m_c], Rb5, dp_tables[c_c][0], dp_tables[c_c][1], unc_tables[c_c]["B_inf"])
        mmin5_checks[f"{m_c}_chi{c_c}"] = {"R_bar_Mmin5": Rb5, "A_opt_Mmin5": A1_5 * math.sqrt(o5["B_pop"])}
        print(f"  M_min=5.0 check {m_c:13s} (chi={c_c:+.1f}): R_bar={Rb5:.4f}, A_opt={A1_5*math.sqrt(o5['B_pop'])*1e15:.4f}e-15")

    # Population-level Monte Carlo stress test (20,000 random mass-dependent profiles per case)
    rng_pop = np.random.default_rng(777)
    pop_mc_checks = {}
    M_pop = 10.0**log10_M_pop
    dl_m = np.diff(log10_M_pop)
    wt_m = np.zeros_like(log10_M_pop)
    wt_m[0], wt_m[-1] = 0.5 * dl_m[0], 0.5 * dl_m[-1]
    wt_m[1:-1] = 0.5 * (dl_m[:-1] + dl_m[1:])
    for m_mc, c_mc, k_mc in [("B10+MM13_sig", 0.7, "Solt_chi07"), ("B10+MM13_sig", 0.5, "Solt_chi05"), ("SZ25_sig_Re", 0.9, "Solt_chi09")]:
        phi_mc = bhmfs_pop[m_mc]
        wm_mc = wt_m * phi_mc * M_pop
        wm_mc /= np.sum(wm_mc)
        wg_mc = wt_m * phi_mc * (M_pop**(5.0 / 3.0))
        wg_mc /= np.sum(wg_mc)
        Rb_mc = coupled_summary[m_mc][f"R_{k_mc}"]
        A_opt_mc = coupled_summary[m_mc][f"A_opt_{k_mc}"]
        A_unif_mc = coupled_summary[m_mc][f"A_unif_{k_mc}"]
        A1_mc = coupled_summary[m_mc]["A1_eq_z0"]
        Rg_mc, Bg_mc = dp_tables[c_mc]
        Binf_mc = unc_tables[c_mc]["B_inf"]
        max_A_mc, n_viol, n_beat = 0.0, 0, 0
        for tr in range(20_000):
            mode = tr % 4
            if mode == 0:
                g = np.where(log10_M_pop >= rng_pop.uniform(6.0, 10.5), 1.0, 0.0)
            elif mode == 1:
                g = (M_pop / 1e9)**rng_pop.uniform(-1.0, 3.0)
            elif mode == 2:
                cut = rng_pop.uniform(7.5, 10.2)
                g = np.where(log10_M_pop >= cut, (M_pop / (10.0**cut))**rng_pop.uniform(0.0, 2.0), 0.0)
            else:
                edges = np.linspace(6.0, 12.5, 17)
                bw = rng_pop.exponential(1.0, size=16) * (rng_pop.random(16) > 0.4)
                g = bw[np.clip(np.searchsorted(edges, log10_M_pop, side="right") - 1, 0, 15)]
            den = float(np.sum(wm_mc * g))
            if den <= 1e-18:
                continue
            R_pr = 1.0 + (Rb_mc - 1.0) * g / den
            A_tr = A1_mc * math.sqrt(float(np.sum(wg_mc * np.interp(R_pr, Rg_mc, Bg_mc, right=Binf_mc))))
            if A_tr > max_A_mc:
                max_A_mc = A_tr
            if A_tr > A_unif_mc * (1.0 + 1e-9):
                n_beat += 1
            if A_tr > A_opt_mc * (1.0 + 1e-9):
                n_viol += 1
        pop_mc_checks[f"{m_mc}_chi{c_mc}"] = {
            "n_trials": 20_000, "max_A_obs": max_A_mc, "A_opt": A_opt_mc, "A_unif": A_unif_mc,
            "violations_opt": n_viol, "beat_unif": n_beat,
        }
        print(f"  Pop-MC (20k) {m_mc:13s} (chi={c_mc:+.1f}): max={max_A_mc*1e15:.5f} <= opt={A_opt_mc*1e15:.5f} (viol={n_viol}, beat_unif={n_beat})")

    # Primary-only spin (chi1, 0) vs equal-spin (chi, chi) envelope check
    prim_env_checks = {}
    for c_p in [0.5, 0.7, 0.9]:
        Rg_p, Bg_p, _, _, _ = solve_budget_constrained_bellman(c_p, 0.0, R_max=12.0, n_R=600, n_x=300, n_alpha=51)
        Binf_p = solve_unconstrained_ceiling(c_p, 0.0)["B_inf"]
        for m_p, k_p in [("B10+MM13_sig", f"Solt_chi0{int(c_p*10)}"), ("SZ25_sig_Re", f"Solt_chi0{int(c_p*10)}")]:
            Rb_p = coupled_summary[m_p][f"R_{k_p}"]
            if Rb_p <= 1.0:
                continue
            op_p = optimize_population_soltan_ceiling(log10_M_pop, bhmfs_pop[m_p], Rb_p, Rg_p, Bg_p, Binf_p)
            A_pr = coupled_summary[m_p]["A1_eq_z0"] * math.sqrt(op_p["B_pop"])
            A_eq = coupled_summary[m_p][f"A_opt_{k_p}"]
            prim_env_checks[f"{m_p}_chi{c_p}"] = {"A_opt_eq": A_eq, "A_opt_prim": A_pr}
            print(f"  Primary-only check {m_p:13s} (chi={c_p:+.1f}): eq={A_eq*1e15:.4f} >= prim={A_pr*1e15:.4f}")

    print("\n=== 2. EXACT M_peak^GW EXCLUSION THRESHOLD AT FIXED A_1yr = 2.10e-15 ===")
    log10_M, bhmfs = build_all_bhmfs(n_M=1800, log10_M_min=5.0, log10_M_max=12.5)
    f_pure, Tobs, rho_pure, pdf_pure = load_ng15_kde_dataset("ng15_hd_pure")
    f_hd, _, rho_hd, pdf_hd = load_ng15_kde_dataset("ng15_hd")
    f_dmgp, _, rho_dmgp, pdf_dmgp = load_ng15_kde_dataset("ng15_hd_dmgp")
    cw_data = np.load(DATA_DIR / "ng15_cw_curves.npz")
    f_cw, h_ul_dmx = cw_data["f_cw_hz"], cw_data["h_ul_dmx"]
    vr_at_fcw = np.interp(np.log10(f_cw), np.log10(cw_data["f_vol_hz"]), cw_data["vol_ratio_cnm_dmx"],
                          left=cw_data["vol_ratio_cnm_dmx"][0], right=cw_data["vol_ratio_cnm_dmx"][-1])
    h_ul_cnm = h_ul_dmx * (vr_at_fcw**(-1.0 / 3.0))
    h_ul_cnm_reff = h_ul_cnm / 1.5
    z_lm, wz_lm, pz_lm, chi_lm = build_redshift_grid("LM24", n_z=120)
    log10_h2_grid = np.linspace(-46.0, -22.0, 1200)
    base_phi = bhmfs["B10+MM13_sig"]
    base_lMpk = compute_bhmf_moments(log10_M, base_phi, moms["LM24"]["z_mom"], moms["LM24"]["eta_mom"])["log10_Mpeak_GW"]

    A_target = 2.10e-15
    Mpk_scan = np.linspace(9.0, 11.4, 25)
    ridge_rows = []
    ref_hd5 = disc_res["ref_power_law"]["NG15_HD_pure_5f"]["max_logL"]
    ref_dm14 = disc_res["ref_power_law"]["NG15_HD_DMGP_14f"]["max_logL"]
    ref_mp14 = disc_res["ref_power_law"]["NG15_HD_MPDP_14f"]["max_logL"]

    # Deterministic smooth power-law dlnL at key z=0 peak ceilings (SZ25 vs Shankar+16 vs B10+MM13 chi=0.7)
    from bhmf_catalog_and_benchmarks import F_YEAR_HZ
    det_ceiling_dLL = {}
    for lbl_d, Av_d in [
        ("SZ25_z0_chi0", coupled_summary["SZ25_sig_Re"]["A_opt_Solt_chi0"]),
        ("SZ25_z0_chi05", coupled_summary["SZ25_sig_Re"]["A_opt_Solt_chi05"]),
        ("SZ25_z0_peak", coupled_summary["SZ25_sig_Re"]["A_opt_peak_med"]),
        ("SZ25_z0_hi1sig_chi07", coupled_summary["SZ25_sig_Re"]["A_opt_Solt_hi_chi07"]),
        ("SZ25_SZQ24pz_peak", coupled_summary["SZ25_sig_Re"]["A_opt_peak_med"] * math.sqrt(moms["SZQ24"]["z_mom"])),
        ("B10_MM13_z0_chi07", coupled_summary["B10+MM13_sig"]["A_opt_Solt_chi07"]),
        ("LM24_Shankar16_peak", coupled_summary["LM24+Shankar16_Mstar"]["A_opt_peak_med"]),
        ("B10_Shankar16_peak", coupled_summary["B10+Shankar16_sig"]["A_opt_peak_med"]),
    ]:
        def _det_ll(f_d, rho_d, pdf_d, nb):
            return sum(
                math.log(max(float(np.interp(
                    0.5 * math.log10((Av_d**2) * ((f_d[k] / F_YEAR_HZ)**(-4.0 / 3.0)) / (12.0 * (math.pi**2) * (f_d[k]**3) * Tobs)),
                    rho_d, pdf_d[k], left=1e-300, right=1e-300)), 1e-300))
                for k in range(nb)
            )
        det_ceiling_dLL[lbl_d] = {
            "A_1yr": Av_d,
            "dLL_HD5": _det_ll(f_pure, rho_pure, pdf_pure, 5) - ref_hd5,
            "dLL_MP14": _det_ll(f_hd, rho_hd, pdf_hd, 14) - ref_mp14,
            "dLL_DM14": _det_ll(f_dmgp, rho_dmgp, pdf_dmgp, 14) - ref_dm14,
        }
        r_d = det_ceiling_dLL[lbl_d]
        print(f"  Smooth ceiling dlnL {lbl_d:21s} (A={Av_d*1e15:.3f}e-15): HD5={r_d['dLL_HD5']:6.2f}, MP14={r_d['dLL_MP14']:6.2f}, DM14={r_d['dLL_DM14']:6.2f}")
    for lMpk in Mpk_scan:
        phi_s = np.interp(log10_M - (lMpk - base_lMpk), log10_M, base_phi, left=0.0, right=0.0)
        st_s = compute_bhmf_moments(log10_M, phi_s, moms["LM24"]["z_mom"], moms["LM24"]["eta_mom"])
        scale = (A_target / st_s["A1_1yr"])**2
        phi_norm = phi_s * scale
        rho_req = st_s["rho_BH"] * scale
        eps_r_k1 = u_agn_med / (rho_req / (1.0 - 0.04827) + u_agn_med)
        lMc, phiMc = compute_chirp_mass_function(log10_M, phi_norm, q_kernel="LM24", n_q=48)
        bin_pdfs = [
            invert_compound_poisson_fft(
                log10_h2_grid,
                compute_luminosity_function_dNdlog10h2(f_pure[k], Tobs, lMc, phiMc, z_lm, wz_lm, pz_lm, chi_lm, log10_h2_grid),
                n_fft=32768, max_x_factor=80.0
            )
            for k in range(14)
        ]
        ll_dm14 = eval_free_spectrum_likelihood(f_dmgp, Tobs, rho_dmgp, pdf_dmgp, bin_pdfs, n_bins=14)["logL_disc"] - ref_dm14
        ll_mp14 = eval_free_spectrum_likelihood(f_hd, Tobs, rho_hd, pdf_hd, bin_pdfs, n_bins=14)["logL_disc"] - ref_mp14
        cw_c = compute_cw_expected_detections(lMc, phiMc, z_lm, wz_lm, pz_lm, chi_lm, f_cw, h_ul_cnm)
        cw_r = compute_cw_expected_detections(lMc, phiMc, z_lm, wz_lm, pz_lm, chi_lm, f_cw, h_ul_cnm_reff)
        ridge_rows.append({
            "log10_Mpeak_GW": float(lMpk), "rho_BH": rho_req, "eps_r_K1": eps_r_k1,
            "med_over_mean_4nHz": math.sqrt(bin_pdfs[1]["y_med"]),
            "dLL_DM14": ll_dm14, "dLL_MP14": ll_mp14,
            "Ncw_CNM": cw_c["N_det_fid"], "Ncw_CNM_Reff": cw_r["N_det_fid"], "Ncw_CNM_zmax": cw_c["N_det_zmax"],
        })

    # Template-shape sensitivity check for K=1 thin-disk Soltan (chi=0) + DMGP-14f (dLL >= -2) window
    template_windows = {}
    eps_nt0 = float(eps_isco_kerr(0.0))
    for tname in ["B10+MM13_sig", "LM24_Comb+MM13", "B10+KH13_sig"]:
        t_phi = bhmfs[tname]
        t_lMpk0 = compute_bhmf_moments(log10_M, t_phi, moms["LM24"]["z_mom"], moms["LM24"]["eta_mom"])["log10_Mpeak_GW"]
        lM_lo, lM_hi, rho_lo, rho_hi = None, None, None, None
        for lMpk in np.linspace(9.6, 10.2, 61):
            phi_s = np.interp(log10_M - (lMpk - t_lMpk0), log10_M, t_phi, left=0.0, right=0.0)
            st_s = compute_bhmf_moments(log10_M, phi_s, moms["LM24"]["z_mom"], moms["LM24"]["eta_mom"])
            scale = (A_target / st_s["A1_1yr"])**2
            rho_req = st_s["rho_BH"] * scale
            eps_req = u_agn_med / (rho_req / (1.0 - 0.04827) + u_agn_med)
            if eps_req >= eps_nt0:
                lMc_t, phiMc_t = compute_chirp_mass_function(log10_M, phi_s * scale, q_kernel="LM24", n_q=32)
                bps_t = [invert_compound_poisson_fft(log10_h2_grid, compute_luminosity_function_dNdlog10h2(f_pure[k], Tobs, lMc_t, phiMc_t, z_lm, wz_lm, pz_lm, chi_lm, log10_h2_grid), n_fft=16384, max_x_factor=60.0) for k in range(14)]
                dll_t = eval_free_spectrum_likelihood(f_dmgp, Tobs, rho_dmgp, pdf_dmgp, bps_t, n_bins=14)["logL_disc"] - ref_dm14
                if dll_t >= -2.0:
                    if lM_lo is None:
                        lM_lo, rho_hi = float(lMpk), float(rho_req)
                    lM_hi, rho_lo = float(lMpk), float(rho_req)
        template_windows[tname] = {"log10_Mpk_min": lM_lo, "log10_Mpk_max": lM_hi, "rho_min": rho_lo, "rho_max": rho_hi}
        print(f"  K=1 chi=0 Soltan+DM14 window ({tname:15s}): log10 M_pk in [{lM_lo:.2f}, {lM_hi:.2f}], rho in [{rho_lo/1e5:.2f}, {rho_hi/1e5:.2f}]e5")

    print("\n=== 3. FREE-SPECTRUM LIKELIHOOD CONVERGENCE CHECK ===")
    for mname, kern in [("LM24_Comb+MM13", "LM24"), ("B10+MM13_sig", "SZQ24")]:
        lMc, phiMc = compute_chirp_mass_function(log10_M, bhmfs[mname], q_kernel=kern)
        zg, wz, pz, chig = build_redshift_grid(kern, n_z=120)
        for nfft, ymax in [(16384, 60.0), (32768, 60.0), (65536, 60.0), (65536, 120.0)]:
            bps = [invert_compound_poisson_fft(log10_h2_grid, compute_luminosity_function_dNdlog10h2(f_pure[k], Tobs, lMc, phiMc, zg, wz, pz, chig, log10_h2_grid), n_fft=nfft, max_x_factor=ymax) for k in range(14)]
            print(f"  {mname:16s} N_FFT={nfft:5d} Ymax={ymax:5.1f}: logL_HD5={eval_free_spectrum_likelihood(f_pure, Tobs, rho_pure, pdf_pure, bps, n_bins=5)['logL_disc']:.6f}, logL_DM14={eval_free_spectrum_likelihood(f_dmgp, Tobs, rho_dmgp, pdf_dmgp, bps, n_bins=14)['logL_disc']:.6f}")

    # 4-panel publication-grade summary figure
    fig, axes = plt.subplots(2, 2, figsize=(12.8, 10.2), dpi=160)

    ax = axes[0, 0]
    R_plot = np.linspace(1.0, 2.2, 300)
    colors_s = {-0.998: "#1f77b4", 0.0: "#2ca02c", 0.5: "#ff7f0e", 0.7: "#d62728", 0.9: "#9467bd"}
    for chi in spins_plot_a:
        ax.plot(R_plot, np.interp(R_plot, dp_tables[chi][0], dp_tables[chi][1]),
                label=rf"$\chi={chi:+.2g}$ ($B_\infty={unc_tables[chi]['B_inf']:.2f}$)", color=colors_s[chi], lw=2.0)
    ax.axhline(1.0 / (1.0 - 2.0**(-2.0 / 3.0)), color="k", ls="--", lw=1.3, label=r"SZQ24 zero-loss $B_\infty=2.702$")
    ax.scatter([1.0 / (1.0 - 0.04827)], [(1.0 - 0.04827)**(-5.0 / 3.0)], color="#2ca02c", s=60, zorder=5, label=r"$K=1$ equal-mass ($\chi=0$)")
    ax.set_xlabel(r"Progenitor-to-remnant mass ratio $R = M_{\rm init}/M_0$", fontsize=11)
    ax.set_ylabel(r"Maximal GWB boost $\mathcal{B}(R; \chi)$ in $h_c^2$", fontsize=11)
    ax.set_title("(a) Theorem 1C: Single-Remnant Bellman Ceiling", fontsize=11.5, fontweight="bold")
    ax.set_xlim(1.0, 2.2); ax.set_ylim(0.0, 4.8); ax.grid(alpha=0.3); ax.legend(fontsize=8.5, loc="lower right")

    ax = axes[0, 1]
    panel_b_models = [
        ("B10+MM13_sig", "B10+MM13", "#1f77b4", "o"),
        ("B10+KH13_sig", "B10+KH13", "#ff7f0e", "s"),
        ("SZ25_sig_Re", r"SZ25 ($\sigma_{R_e}$)", "#9467bd", "^"),
        ("DS15+MM13", "DS15+MM13", "#2ca02c", "D"),
        ("LM24+Shankar16_Mstar", "LM24+Shankar16", "#d62728", "v"),
    ]
    for mname, lbl, col, mk in panel_b_models:
        sc = spin_curves[mname]
        xs = list(sc["chi"])
        ys_opt = [v * 1e15 for v in sc["A_opt_med"]]
        ys_unif = [v * 1e15 for v in sc["A_unif_med"]]
        cc = sc["chi_crit_med"]
        # Insert exact zero point at chi_crit to depict the exact thin-disk Soltan wall cleanly
        pts_opt = sorted([(x, y) for x, y in zip(xs, ys_opt) if (cc is None or x < cc)] + ([(cc, 0.0)] if cc is not None else []))
        pts_unif = sorted([(x, y) for x, y in zip(xs, ys_unif) if (cc is None or x < cc)] + ([(cc, 0.0)] if cc is not None else []))
        xo, yo = zip(*pts_opt)
        xu, yu = zip(*pts_unif)
        ax.plot(xo, yo, color=col, lw=2.1, marker=mk, ms=4.2, markevery=1, label=f"{lbl}")
        ax.plot(xu, yu, color=col, lw=1.2, ls="--", alpha=0.65)
    # Dummy line legend entries for solid vs dashed
    ax.plot([], [], color="k", lw=2.0, ls="-", label=r"Optimal $R(M)$ (solid)")
    ax.plot([], [], color="k", lw=1.2, ls="--", alpha=0.7, label=r"Uniform $R$ (dashed)")
    ax.axhspan(1.6, 2.7, color="gray", alpha=0.22, label=r"NG15 CNM 90% CI ($2.1^{+0.6}_{-0.5}$)")
    ax.axhline(2.1, color="k", ls=":", lw=1.1)
    ax.set_xlabel(r"Fixed aligned SMBH spin $\chi$", fontsize=11)
    ax.set_ylabel(r"Max Soltan-consistent $A(1\,{\rm yr}^{-1})\;[10^{-15}]$", fontsize=11)
    ax.set_title(r"(b) Theorem 1D: Population $R(M)$ vs Uniform-$R$ Ceiling", fontsize=11.5, fontweight="bold")
    ax.set_xlim(-1.05, 1.0); ax.set_ylim(0.0, 3.38); ax.grid(alpha=0.3); ax.legend(fontsize=7.3, loc="upper center", ncol=3, framealpha=0.95)

    ax = axes[1, 0]
    m2d = np.load(BASE_DIR / "joint_2d_map.npz")
    lR, lMpk = m2d["log10_Rrho_grid"], m2d["log10_Mpk_grid"]
    dLL = (m2d["grid_ll_dm14"] - m2d["grid_Ncw_cnm"]) - np.max(m2d["grid_ll_dm14"] - m2d["grid_Ncw_cnm"])
    ax.contourf(lMpk, lR, dLL, levels=[-12, -5.91, -3.00, -1.15, 0.0], colors=["#f0f0f0", "#c6dbef", "#6baed6", "#2171b5"], extend="min")
    ax.contour(lMpk, lR, dLL, levels=[-5.91, -3.00, -1.15], colors=["#666666", "#08519c", "#08306b"], linewidths=[1.0, 1.5, 1.8])
    cs_cw = ax.contour(lMpk, lR, m2d["grid_Ncw_cnm"], levels=[0.1, 1.0, 3.0], colors="red", linestyles=["--", "-.", "-"], linewidths=1.3)
    ax.clabel(cs_cw, fmt={0.1: r"$\bar{N}_{\rm cw}=0.1$", 1.0: r"$\bar{N}_{\rm cw}=1$", 3.0: r"$\bar{N}_{\rm cw}=3$"}, fontsize=7.6, inline=True, manual=[(10.32, 0.16), (10.84, 0.79)])
    ax.axhline(math.log10(4.81e5 / 4.532e5), color="darkorange", ls="-", lw=1.6, label=r"Soltan $\epsilon_r=0.10$")
    ax.axhline(math.log10(8.81e5 / 4.532e5), color="darkorange", ls="--", lw=1.5, label=r"Soltan NT $\chi=0$ ($\epsilon_r=0.057$)")
    ax.axhline(math.log10(13.61e5 / 4.532e5), color="darkorange", ls=":", lw=1.4, label=r"Soltan NT $\chi=-1$ ($\epsilon_r=0.038$)")
    pts_plot = [
        ("LM24_Comb+MM13", "LM24", "o", "gold", (0.04, 0.03)),
        ("B13+MM13", "B13", "s", "lime", (0.05, 0.02)),
        ("DS15+MM13", "DS15", "^", "cyan", (-0.26, -0.05)),
        ("B10+MM13_sig", "B10+MM13", "D", "magenta", (0.05, 0.02)),
        ("B10+KH13_sig", "B10+KH13", "v", "white", (0.05, 0.02)),
        ("SZ25_sig_Re", "SZ25($\\sigma_{R_e}$)", "P", "black", (0.05, -0.02)),
    ]
    for kname, lbl, mk, col, (dx, dy) in pts_plot:
        st = bhmf_res[kname]["LM24_kernel"]
        y_val = math.log10(st["rho_BH"] / 4.532e5)
        x_val = st["log10_Mpeak_GW"]
        ax.scatter([x_val], [y_val], marker=mk, s=75, facecolor=col, edgecolor="k", zorder=6)
        ax.annotate(lbl, (x_val + dx, y_val + dy), fontsize=8, fontweight="bold", color="black")
    ax.set_xlabel(r"GW-weighted peak BH mass $\log_{10}(M_{\rm peak}^{\rm GW}/M_\odot)$", fontsize=11)
    ax.set_ylabel(r"Local mass density $\log_{10}(\rho_\bullet / 4.53\times 10^5\,M_\odot\,{\rm Mpc}^{-3})$", fontsize=11)
    ax.set_title("(c) Joint NG15-DMGP + CNM-CW + Soltan Compatibility", fontsize=11.5, fontweight="bold")
    ax.set_xlim(8.7, 11.1); ax.set_ylim(-0.4, 1.2); ax.legend(fontsize=7.8, loc="upper right")

    ax = axes[1, 1]
    lM_r = [r["log10_Mpeak_GW"] for r in ridge_rows]
    ax.plot(lM_r, [r["dLL_DM14"] for r in ridge_rows], color="#1f77b4", lw=2.2, label=r"Free-spec $\Delta\ln\mathcal{L}$ (NG15-DMGP 14f)")
    ax.plot(lM_r, [r["dLL_MP14"] for r in ridge_rows], color="#1f77b4", lw=1.6, ls="--", label=r"Free-spec $\Delta\ln\mathcal{L}$ (NG15-MPDP 14f)")
    ax.plot(lM_r, [-r["Ncw_CNM"] for r in ridge_rows], color="#d62728", lw=2.0, label=r"CW $\ln P(0) = -\bar{N}_{\rm cw}$ (CNM all-sky)")
    ax.plot(lM_r, [-r["Ncw_CNM_Reff"] for r in ridge_rows], color="#d62728", lw=1.5, ls=":", label=r"CW $\ln P(0)$ (CNM $R_{\rm eff}$)")
    ax.axhline(-2.0, color="gray", ls="--", lw=1.0, label=r"$2\sigma$ single-param ($\Delta\ln\mathcal{L}=-2$)")
    ax.axvline(9.36, color="gold", lw=2.0, ls="-.", label=r"LM24 ($M_{\rm peak}^{\rm GW}=10^{9.36}M_\odot$)")
    ax.axvline(10.48, color="purple", lw=1.6, ls=":", label=r"SZQ24 ($3\times10^{10}M_\odot$)")
    ax.set_xlabel(r"$\log_{10}(M_{\rm peak}^{\rm GW}/M_\odot)$ at fixed $A_{1\,{\rm yr}}=2.1\times 10^{-15}$", fontsize=11)
    ax.set_ylabel(r"Log-likelihood penalty $\Delta\ln\mathcal{L}$", fontsize=11)
    ax.set_title("(d) Discreteness vs CNM-CW Penalty along $A=2.1\\times 10^{-15}$", fontsize=11.5, fontweight="bold")
    ax.set_xlim(9.0, 11.4); ax.set_ylim(-8.5, 0.5); ax.grid(alpha=0.3); ax.legend(fontsize=7.8, loc="lower left")

    plt.tight_layout()
    plt.savefig(BASE_DIR / "pc003179_summary.png", dpi=160)
    out = {
        "precision_scope": (
            "Reported B_opt and A_opt values are numerical DP estimates of the continuous Theorem 1D "
            "population ceilings evaluated on the sampled (800, 400, 61) cubic-clustered Bellman curve "
            "B_DP(R_i; chi) over [1, 12] and the 1600-point log10(M/Msun) in [6.0, 12.5] mass grid. "
            "The <= 5e-15 duality_gap and <= 2e-10 (<= 7e-8 at +1-sigma QLF) sampled_tail_upper brackets "
            "apply strictly to that sampled Bellman curve. Continuous Bellman discretization error on "
            "the same 1600-point mass grid is rigorously bounded above by B_cert_cont and A_cert_cont "
            "via outward-rounded interval-arithmetic certification of the 1D Dual Bellman super-solution "
            f"(all models x 5 benchmark spins, median & +1-sigma QLF: max_dB <= {max_cert_dB_all:.2e}, "
            f"max_dA_rel <= {max_cert_dArel_all:.2e}, max_dA_abs <= {max_cert_dAabs_all*1e15:.2e}e-15)."
        ),
        "continuous_dual_certification": {
            "spin_certificates": dual_cert_summary,
            "max_cert_dB_med": max_cert_dB_med,
            "max_cert_dB_all": max_cert_dB_all,
            "max_cert_dA_rel_med": max_cert_dArel_med,
            "max_cert_dA_rel_all": max_cert_dArel_all,
            "max_cert_dA_abs_all": max_cert_dAabs_all,
        },
        "coupled_summary": coupled_summary,
        "spin_curves": spin_curves,
        "minor_step_example": minor_step_example,
        "pop_opt_convergence": pop_conv,
        "mass_grid_convergence": mass_grid_conv,
        "lp_verification": lp_checks,
        "mmin5_sensitivity": mmin5_checks,
        "pop_mc_stress_test": pop_mc_checks,
        "primary_only_envelope": prim_env_checks,
        "det_ceiling_dLL": det_ceiling_dLL,
        "fixed_A_ridge": ridge_rows,
        "template_windows": template_windows,
    }
    with open(BASE_DIR / "coupled_synthesis_results.json", "w") as f:
        json.dump(out, f, indent=2)
    return out


if __name__ == "__main__":
    run()
