#!/usr/bin/env python3
"""
Stage 2 (PC-003162): Dimensionless Regime Diagram in (Kn_T, beta_{e||}, e Phi / T_e),
Continuous Crossover Scalings, Cattell+2022 ~28 R_sun Transition Factorial Test,
and Quantitative Model-vs-Observation Validation Against Live Wind 1 AU & PSP Data
======================================================================================
Computes:
  1. Full 2D (Kn_T, beta_{e||}) regime map (8 x 9 = 72 self-consistent 2D FP+Whistler
     solves) at fiducial phi_amb = 5.0, extracting:
       - Exact whistler-onset boundary beta_crit(Kn_T, phi_amb) across phi_amb = 3.5, 5.0, 6.5
       - Dominance boundaries for the 4 physical regimes:
           (I)   Collisional Spitzer-Harm (Kn_T < Kn_crit, f_wave = 0)
           (II)  Collisionless Ambipolar / Low-beta Stable (Kn_T >= Kn_crit, beta < beta_crit, f_wave = 0)
           (III) Mixed Coulomb + Whistler Crossover (0.05 <= f_wave < 0.50)
           (IV)  Whistler-Regulated Marginal-Stability (f_wave >= 0.50, q/q0 ~ C / beta^delta)
       - Continuous crossover scaling fit q_||e / q_0(Kn_T, beta_{e||}, phi_amb) and residuals.
  2. Quantitative test of Cattell et al. (2022) ~28 R_sun whistler onset along the
     PSP E4+E6+E7 (core beta_ec, N = 46,457) + Wind 1 AU (parallel beta_{e||}, N = 25,768)
     radial profile (r = 21.3 -> 215 R_sun), reporting both beta_{||,crit} and beta_{tot,crit},
     exact distribution-free monotone exceedance bounds when raw CDAWeb files are absent, and
     testing low-beta(r) vs high-phi_amb(r) effects under the reconciled beta_{e||} convention.
  3. Direct quantitative comparison (R^2, median fractional residual, power-law slopes)
     between the self-consistent 2D FP + Whistler model and:
       - Wind 1 AU (N = 25,768) binned in Kn_T, binned in beta_{e||}, and joint 2D (Kn_T, beta)
       - PSP near-Sun (N = 46,457 + 4,074 PAD scans) across 20-54 R_sun!
"""

import os
os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("NUMBA_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import csv
import json
import time
import numpy as np
from scipy.optimize import least_squares

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

from coulomb_whistler_fp import (
    solve_2d_fp,
    whistler_growth_rate_from_2d_f,
    solve_self_consistent_coulomb_whistler,
)

# Exact empirical survival-function anchors S(x) = P(beta >= x) directly computed on the live
# NASA CDAWeb PSP (N=46,457, core beta_ec) and Wind 1 AU (N=25,768, parallel beta_{e||})
# time series in Stage 3 / earlier raw reduction. Used when raw .tmp/PC-003162/data/ ASCII
# files are absent to compute exact distribution-free monotone bounds [P_lo, P_hi] at any
# updated threshold beta_crit (without unverified interpolation or stale-threshold assertions).
BUNDLED_PSP_EMPIRICAL = {
    (20.0, 24.0): {
        "n_psp": 6641, "beta_p90": 0.6419521347177607,
        "anchors": [(1.6378587648064877, 0.010088842041861166), (1.8258518708225664, 0.009637102845956935)],
    },
    (24.0, 28.0): {
        "n_psp": 4544, "beta_p90": 1.711081460156513,
        "anchors": [(1.669948479311773, 0.10299295774647887), (1.8282152014290003, 0.09639084507042253)],
    },
    (28.0, 34.0): {
        "n_psp": 10507, "beta_p90": 2.383354222677179,
        "anchors": [(1.713714891814274, 0.15760921290568192), (1.8568149089665775, 0.14028742742933284)],
    },
    (34.0, 42.0): {
        "n_psp": 10719, "beta_p90": 2.848737594015481,
        "anchors": [(1.7723305277314725, 0.17268401903162608), (1.8858620163893525, 0.163727959697733)],
    },
    (42.0, 52.0): {
        "n_psp": 12891, "beta_p90": 2.3070885433048325,
        "anchors": [(1.8282152014290003, 0.1750058180125669), (1.9079451593098622, 0.16143045535645023)],
    },
    (52.0, 68.0): {
        "n_psp": 1155, "beta_p90": 1.8618151863515633,
        "anchors": [(1.9604833596257272, 0.06926406926406926), (2.027539425590054, 0.05714285714285714)],
    },
}

BUNDLED_WIND_ALL_EMPIRICAL = {
    "n_wind": 25768,
    "beta_p90": 2.21931671614249,
    "anchors": [
        (0.59, 0.75), (0.90, 0.50), (1.46, 0.25),
        (1.6063856859578038, 0.2039351133188451),
        (1.8258518708225664, 0.15437752250853773),
        (1.8282152014290003, 0.15379540515367898),
        (1.8568149089665775, 0.14847873331263584),
        (1.8858620163893525, 0.14382179447376592),
        (1.9079451593098622, 0.14013505122632722),
        (2.027539425590054, 0.12263272275690779),
        (2.21931671614249, 0.10),
    ],
    # Guaranteed subset lower bounds from exact high-Kn (>=0.5) counts in stage3 JSON:
    # N(Kn>=0.5 & beta>=3.5) = 271, N(Kn>=0.5 & beta>=6.0) = 84 out of N_total = 25,768.
    "subset_lower_bounds": [(3.50, 271.0 / 25768.0), (6.00, 84.0 / 25768.0)],
}


def bound_survival_prob(threshold, exact_anchors, subset_lower_bounds=()):
    """Distribution-free exact monotone bounds [P_lo, P_hi] on S(threshold) = P(beta >= threshold)."""
    if not np.isfinite(threshold):
        return 0.0, 0.0
    p_hi = 1.0
    p_lo = 0.0
    for x_a, s_a in exact_anchors:
        if x_a <= threshold + 1e-12:
            p_hi = min(p_hi, float(s_a))
        if x_a >= threshold - 1e-12:
            p_lo = max(p_lo, float(s_a))
    for x_lb, s_lb in subset_lower_bounds:
        if x_lb >= threshold - 1e-12:
            p_lo = max(p_lo, float(s_lb))
    p_lo = min(p_lo, p_hi)
    return float(p_lo), float(p_hi)


def find_beta_crit(Kn_T, phi_amb, gamma_thresh=1e-4, Nx=80, Nmu=96):
    """Find exact electromagnetic whistler-onset beta_{||,crit}(Kn_T, phi_amb) via bisection
    over beta_{e||} in [0.10, 40.0] on gamma_fan[f_0; beta_{e||}] = gamma_thresh, returning
    both beta_{||,crit} and scalar beta_{tot,crit} = beta_{||,crit} * (T_tot / T_par)."""
    s0 = solve_2d_fp(Kn_T, phi_amb=phi_amb, Dw_2d=None, Nx=Nx, Nmu=Nmu)
    t_rat = s0["T_tot"] / s0["T_par"]
    g_lo = whistler_growth_rate_from_2d_f(s0["f_loc"], s0["x_loc"], s0["mu"], 0.10, T_tot_over_T_par=t_rat)[1]
    g_hi = whistler_growth_rate_from_2d_f(s0["f_loc"], s0["x_loc"], s0["mu"], 40.0, T_tot_over_T_par=t_rat)[1]
    if g_hi <= gamma_thresh:
        return np.inf, np.inf, t_rat, s0["q_over_q0"], s0["v_dc_over_vth"], s0["strahl_fwhm_deg"]
    if g_lo > gamma_thresh:
        return 0.10, 0.10 * t_rat, t_rat, s0["q_over_q0"], s0["v_dc_over_vth"], s0["strahl_fwhm_deg"]
    lo, hi = np.log10(0.10), np.log10(40.0)
    for _ in range(14):
        mid = 0.5 * (lo + hi)
        gm = whistler_growth_rate_from_2d_f(s0["f_loc"], s0["x_loc"], s0["mu"], 10.0 ** mid, T_tot_over_T_par=t_rat)[1]
        if gm > gamma_thresh:
            hi = mid
        else:
            lo = mid
    bc_par = float(10.0 ** (0.5 * (lo + hi)))
    return bc_par, float(bc_par * t_rat), float(t_rat), s0["q_over_q0"], s0["v_dc_over_vth"], s0["strahl_fwhm_deg"]


def run_stage2():
    t0 = time.time()
    print("=" * 78)
    print("STAGE 2 (PC-003162): REGIME DIAGRAM, 28 R_SUN ABLATION & WIND/PSP VALIDATION")
    print("=" * 78)
    out = {}

    # ------------------------------------------------------------------
    # 1. Exact Whistler-Onset Boundary beta_crit(Kn_T, phi_amb) across phi_amb = 3.5, 5.0, 6.5
    # ------------------------------------------------------------------
    print("\n[Map 1] Exact Whistler-Onset Boundary beta_{||,crit}(Kn_T, phi_amb) [and beta_{tot,crit}]:")
    kn_b_grid = [0.15, 0.25, 0.40, 0.60, 1.0, 2.0, 5.0, 10.0]
    onset_rows = []
    for phi_v in [3.5, 5.0, 6.5]:
        line = f"  phi_amb={phi_v:.1f}:"
        for kn in kn_b_grid:
            bc, bc_tot, t_rat, qc, vdc, fw = find_beta_crit(kn, phi_v, Nx=80, Nmu=96)
            onset_rows.append({
                "phi_amb": phi_v, "Kn_T": kn,
                "beta_crit": None if not np.isfinite(bc) else bc,
                "beta_tot_crit": None if not np.isfinite(bc_tot) else bc_tot,
                "T_tot_over_T_par": t_rat,
                "q_coul": qc, "v_dc_coul": vdc, "fwhm_coul": fw,
            })
            b_s = "  STAB" if not np.isfinite(bc) else f"{bc:5.2f}({bc_tot:4.2f})"
            line += f" Kn={kn:4.2f}:{b_s}"
        print(line)
    out["whistler_onset_boundary"] = onset_rows

    # ------------------------------------------------------------------
    # 2. Full 2D Regime Diagram across (Kn_T, beta_{e||}) at fiducial phi_amb = 5.0
    #    Primary state: Root 1 (first marginally stable state reached as D grows from zero).
    #    Also records upper Root 2 diagnostics and valley interval [D_1, D_1b].
    # ------------------------------------------------------------------
    print("\n[Map 2] Full 2D (Kn_T, beta_e||) Self-Consistent Regime Diagram (phi_amb=5.0, 8 x 9 = 72 points, Root 1 Primary):")
    kn_grid = [0.05, 0.15, 0.30, 0.60, 1.0, 2.0, 4.0, 8.0]
    beta_grid = [0.10, 0.25, 0.50, 0.80, 1.20, 2.0, 3.5, 5.5, 8.0]
    regime_rows = []
    for kn in kn_grid:
        for b in beta_grid:
            r = solve_self_consistent_coulomb_whistler(kn, b, phi_amb=5.0, ql_mode="broadband_cascade", Nx=80, Nmu=96, select_root="root1")
            fw = r["f_wave_reg"]
            if not r["whistler_active"] or fw < 0.05:
                reg = "I_Collisional_SH" if kn < 0.30 else "II_Ambipolar_Dominated"
            elif fw < 0.50:
                reg = "III_Mixed_Coulomb_Whistler"
            else:
                reg = "IV_Whistler_Regulated"
            regime_rows.append({
                "Kn_T": kn, "beta_epar": b, "phi_amb": 5.0, "regime": reg,
                "whistler_active": r["whistler_active"], "gamma_fan_0": r["gamma_fan_0"],
                "has_stable_valley": r["has_secondary_whfi_island"],
                "q_coul": r["q_over_q0_coul_only"], "q_sat": r["q_over_q0"],
                "f_wave_reg": fw, "v_dc_coul": r["v_dc_coul_only"], "v_dc_sat": r["v_dc_over_vth"],
                "fwhm_coul": r["fwhm_coul_only"], "fwhm_sat": r["strahl_fwhm_deg"],
                "D_w_amp": r["D_w_amp"], "D_w_valley_end": r["D_w_valley_end"],
                "q_sat_root2": r["q_over_q0_root2"], "f_wave_root2": r["f_wave_root2"],
                "D_w_root2": r["D_w_root2"],
            })
        sub = [x for x in regime_rows if x["Kn_T"] == kn]
        s_str = " ".join(f"b={x['beta_epar']:.1f}:{x['q_sat']:.3f}({int(round(x['f_wave_reg']*100)):2d}%)" for x in sub[::2])
        print(f"  Kn_T={kn:4.2f}: {s_str}")
    out["regime_diagram_2d"] = regime_rows

    reg_counts = {}
    for x in regime_rows:
        reg_counts[x["regime"]] = reg_counts.get(x["regime"], 0) + 1
    n_active_weak = sum(1 for x in regime_rows if x["whistler_active"] and x["f_wave_reg"] < 0.05)
    print(f"  Regime counts (Root 1, N=72): {reg_counts} (within II_Ambipolar_Dominated: {reg_counts.get('II_Ambipolar_Dominated',0)-n_active_weak} linearly stable + {n_active_weak} active weak-fan <5%)")
    out["regime_counts_root1"] = {**reg_counts, "active_weak_fan_lt5pct": n_active_weak}

    # Fit continuous crossover scaling law on BOTH Root 1 (primary) and Root 2 (upper-branch reference)
    Kns = np.array([r["Kn_T"] for r in regime_rows])
    Bts = np.array([r["beta_epar"] for r in regime_rows])
    Qs_r1 = np.array([r["q_sat"] for r in regime_rows])
    Qs_r2 = np.array([r["q_sat_root2"] for r in regime_rows])

    def crossover_formula(params, kn, bt):
        q_amb, p_c, b_star, delta, m_tr = params
        q_c = ((1.0676 * kn) ** (-p_c) + q_amb ** (-p_c)) ** (-1.0 / p_c)
        return q_c * ((1.0 + (bt / b_star) ** m_tr) ** (-delta / m_tr))

    def fit_crossover(Q_target):
        def res_vec(params):
            pred = crossover_formula(params, Kns, Bts)
            return np.log(np.maximum(pred, 1e-6)) - np.log(np.maximum(Q_target, 1e-6))
        opt = least_squares(
            res_vec,
            x0=[0.40, 1.8, 3.5, 1.15, 3.5],
            bounds=([0.15, 0.6, 0.8, 0.2, 1.2], [0.70, 5.0, 10.0, 3.0, 12.0]),
        )
        p_fit = [float(x) for x in opt.x]
        q_pred = crossover_formula(p_fit, Kns, Bts)
        rel_err = np.abs(q_pred - Q_target) / np.maximum(Q_target, 1e-5)
        r2 = float(1.0 - np.sum((Q_target - q_pred) ** 2) / np.sum((Q_target - np.mean(Q_target)) ** 2))
        return {
            "q_amb": p_fit[0], "p_c": p_fit[1], "beta_star": p_fit[2], "delta": p_fit[3], "m_tr": p_fit[4],
            "R2": r2, "median_rel_err": float(np.median(rel_err)),
        }

    fit_r1 = fit_crossover(Qs_r1)
    fit_r2 = fit_crossover(Qs_r2)
    print(f"\n  Continuous Crossover Fit (Root 1 primary, N=72): q_amb={fit_r1['q_amb']:.3f}, p_c={fit_r1['p_c']:.2f}, "
          f"beta_*={fit_r1['beta_star']:.2f}, delta={fit_r1['delta']:.2f}, m={fit_r1['m_tr']:.2f} | R^2={fit_r1['R2']:.4f}, med_rel_err={fit_r1['median_rel_err']*100:.1f}%")
    print(f"  Continuous Crossover Fit (Root 2 upper ref, N=72): q_amb={fit_r2['q_amb']:.3f}, beta_*={fit_r2['beta_star']:.2f}, "
          f"delta={fit_r2['delta']:.2f} | R^2={fit_r2['R2']:.4f}, med_rel_err={fit_r2['median_rel_err']*100:.1f}%")
    out["crossover_scaling_fit"] = fit_r1
    out["crossover_scaling_fit_root2_ref"] = fit_r2

    # High-Kn (Kn_T = 2.0) power-law fits:
    #   (a) Root 1 post-merger high-beta branch (beta_{e||} in [6.0, 10.0], strictly > beta_merge ~ 5.5)
    #   (b) Root 1 full active range (3.0..10.0) showing poor single-power-law fit across the fold jump
    #   (c) Upper Root 2 reference over [3.0, 10.0]
    merged_betas = [6.0, 7.0, 8.0, 10.0]
    merged_qs = []
    for bm in merged_betas:
        rm = solve_self_consistent_coulomb_whistler(2.0, bm, phi_amb=5.0, ql_mode="broadband_cascade", Nx=80, Nmu=96, select_root="root1")
        merged_qs.append(rm["q_over_q0"])
    sl_m, ic_m = np.polyfit(np.log(merged_betas), np.log(merged_qs), 1)
    r2_m = float(1.0 - np.sum((np.log(merged_qs) - (sl_m * np.log(merged_betas) + ic_m)) ** 2)
                 / np.sum((np.log(merged_qs) - np.mean(np.log(merged_qs))) ** 2))

    act_betas = [3.0, 4.0, 5.0, 6.0, 8.0, 10.0]
    act_r1, act_r2 = [], []
    for ba in act_betas:
        ra = solve_self_consistent_coulomb_whistler(2.0, ba, phi_amb=5.0, ql_mode="broadband_cascade", Nx=80, Nmu=96, select_root="root1")
        act_r1.append(ra["q_over_q0_root1"])
        act_r2.append(ra["q_over_q0_root2"])
    xb_all = np.log(act_betas)
    yq_r1_all = np.log(act_r1)
    yq_r2_all = np.log(act_r2)
    sl_r1a, ic_r1a = np.polyfit(xb_all, yq_r1_all, 1)
    r2_r1a = float(1.0 - np.sum((yq_r1_all - (sl_r1a * xb_all + ic_r1a)) ** 2) / np.sum((yq_r1_all - np.mean(yq_r1_all)) ** 2))
    sl_r2a, ic_r2a = np.polyfit(xb_all, yq_r2_all, 1)
    r2_r2a = float(1.0 - np.sum((yq_r2_all - (sl_r2a * xb_all + ic_r2a)) ** 2) / np.sum((yq_r2_all - np.mean(yq_r2_all)) ** 2))

    out["asymptotic_whistler_scaling"] = {
        "Kn_T": 2.0,
        "root1_post_merger_beta_6_to_10": {
            "betas": merged_betas, "q_sat": [float(q) for q in merged_qs],
            "C_merged": float(np.exp(ic_m)), "delta_beta": float(-sl_m), "log_R2": r2_m,
        },
        "root1_full_active_beta_3_to_10_poor_single_powerlaw": {
            "C": float(np.exp(ic_r1a)), "delta_beta": float(-sl_r1a), "log_R2": r2_r1a,
            "beta_range": [act_betas[0], act_betas[-1]],
        },
        "root2_upper_branch_ref_beta_3_to_10": {
            "C_fan": float(np.exp(ic_r2a)), "delta_beta": float(-sl_r2a), "log_R2": r2_r2a,
            "beta_range": [act_betas[0], act_betas[-1]],
        },
    }
    print(f"  High-Kn (Kn_T=2) Root 1 post-merger ceiling (beta=6..10): q/q0 = {np.exp(ic_m):.4f} * beta^({sl_m:+.3f}) (log R^2={r2_m:.4f})")
    print(f"  High-Kn (Kn_T=2) Root 1 full active (beta=3..10, across jump): q/q0 = {np.exp(ic_r1a):.4f} * beta^({sl_r1a:+.3f}) (log R^2={r2_r1a:.4f})")
    print(f"  High-Kn (Kn_T=2) Root 2 upper-branch ref (beta=3..10): q/q0 = {np.exp(ic_r2a):.4f} * beta^({sl_r2a:+.3f}) (log R^2={r2_r2a:.4f})")

    # ------------------------------------------------------------------
    # 3. Direct Quantitative Test of Cattell+2022 ~28 R_sun Transition + 2x2 Factorial Ablation
    # ------------------------------------------------------------------
    print("\n[Map 3] Radial Heliospheric Profile & Cattell+2022 ~28 R_sun Transition Factorial Ablation:")
    obs = json.load(open(os.path.join(SCRIPT_DIR, "stage3_wind_psp_observations.json")))
    raw_available = os.path.exists(".tmp/PC-003162/data/wind_3dp_full_201901.txt") and os.path.exists(".tmp/PC-003162/data/psp_E4_sqtn.txt")
    if raw_available:
        from validate_wind_psp import load_psp_table, match_nearest, BETA_PREF, RSUN_KM, RSUN_CM, compute_coulomb_knudsen, load_wind_3dp
        psp_r_all, psp_b_all, psp_kn_all = [], [], []
        for enc in ["E4", "E6", "E7"]:
            sq = load_psp_table(f".tmp/PC-003162/data/psp_{enc}_sqtn.txt", 2)
            mg = load_psp_table(f".tmp/PC-003162/data/psp_{enc}_mag.txt", 3)
            sp = load_psp_table(f".tmp/PC-003162/data/psp_{enc}_spi.txt", 5)
            t_m = mg[:, 0]; Bmag = np.linalg.norm(mg[:, 1:4], axis=1)
            i_sq, ok_sq = match_nearest(t_m, sq[:, 0], max_dt=90.0)
            i_sp, ok_sp = match_nearest(t_m, sp[:, 0], max_dt=90.0)
            ok = ok_sq & ok_sp & (Bmag > 1.0) & (Bmag < 2000.0) & (sq[i_sq, 1] > 5.0) & (sq[i_sq, 2] > 2.0) & (sq[i_sq, 2] < 150.0)
            r_Rs = sp[i_sp[ok], 1] / RSUN_KM
            ne = sq[i_sq[ok], 1]; Tc = sq[i_sq[ok], 2]; Bm = Bmag[ok]
            beta_e = BETA_PREF * ne * Tc / (Bm * Bm)
            Kn_T, _, _ = compute_coulomb_knudsen(ne, Tc, r_Rs * RSUN_CM, gamma_T=2.0 / 3.0)
            psp_r_all.append(r_Rs); psp_b_all.append(beta_e); psp_kn_all.append(Kn_T)
        psp_r_all = np.concatenate(psp_r_all)
        psp_b_all = np.concatenate(psp_b_all)
        w3_ref = load_wind_3dp(".tmp/PC-003162/data/wind_3dp_full_201901.txt")
        wind_beta_dist = w3_ref["beta_epar"]
    else:
        print("  (Raw CDAWeb time series absent; computing exact beta_{||,crit}, beta_{tot,crit}, FP+QL solves, and distribution-free monotone bounds [P_lo, P_hi] from bundled empirical CDF anchors.)")

    radial_rows = []
    print(f"  {'r(Rs)':>5} {'Kn_T':>5} {'b_med':>5} {'b_p90':>5} {'phi':>4} | {'b_par_c(full)':>13} {'b_par_c(4.5)':>12} {'b_tot_c':>7} | {'P_full[lo,hi]':>14} {'P_lowB[lo,hi]':>14} | {'q_p90(R1)':>9} {'fw(R1)':>6}")

    for pr in obs["psp_near_sun"]["radial_profile"]:
        r_lo, r_hi, r_m = pr["r_lo"], pr["r_hi"], pr["r_med"]
        kn_r, b_med, b_q75 = pr["Kn_T_med"], pr["beta_med"], pr["beta_q75"]
        phi_r = 4.5 + 2.7 * ((21.0 / r_m) ** 1.2)

        bc_full, bc_tot_full, trat_full, q_full_0, vdc_0, fw_0 = find_beta_crit(kn_r, phi_r, Nx=80, Nmu=96)
        bc_lowb, bc_tot_lowb, trat_lowb, _, _, _ = find_beta_crit(kn_r, 4.5, Nx=80, Nmu=96)

        if raw_available:
            m_r = (psp_r_all >= r_lo) & (psp_r_all < r_hi)
            b_bin = psp_b_all[m_r]
            n_bin = int(np.sum(m_r))
            b_p90 = float(np.percentile(b_bin, 90))
            p_full = float(np.mean(b_bin >= bc_full)) if np.isfinite(bc_full) else 0.0
            p_lowb = float(np.mean(b_bin >= bc_lowb)) if np.isfinite(bc_lowb) else 0.0
            p_hiphi = float(np.mean(wind_beta_dist >= bc_full)) if np.isfinite(bc_full) else 0.0
            p_full_b = (p_full, p_full)
            p_lowb_b = (p_lowb, p_lowb)
            p_hiphi_b = (p_hiphi, p_hiphi)
            p_full_tot_b = (float(np.mean(b_bin >= bc_tot_full)), float(np.mean(b_bin >= bc_tot_full)))
        else:
            c_bin = BUNDLED_PSP_EMPIRICAL[(float(r_lo), float(r_hi))]
            n_bin = c_bin["n_psp"]
            b_p90 = c_bin["beta_p90"]
            psp_anchors = [
                (0.30, pr["frac_beta_ge_0p3"]), (0.50, pr["frac_beta_ge_0p5"]), (1.00, pr["frac_beta_ge_1p0"]),
                (pr["beta_q25"], 0.75), (b_med, 0.50), (b_q75, 0.25), (b_p90, 0.10),
            ] + list(c_bin["anchors"])
            p_full_b = bound_survival_prob(bc_full, psp_anchors)
            p_lowb_b = bound_survival_prob(bc_lowb, psp_anchors)
            p_hiphi_b = bound_survival_prob(
                bc_full, BUNDLED_WIND_ALL_EMPIRICAL["anchors"], BUNDLED_WIND_ALL_EMPIRICAL["subset_lower_bounds"]
            )
            p_full_tot_b = bound_survival_prob(bc_tot_full, psp_anchors)

        r_full_med = solve_self_consistent_coulomb_whistler(kn_r, b_med, phi_amb=phi_r, Nx=80, Nmu=96, select_root="root1")
        r_full_p90 = solve_self_consistent_coulomb_whistler(kn_r, b_p90, phi_amb=phi_r, Nx=80, Nmu=96, select_root="root1")
        radial_rows.append({
            "r_Rs": r_m, "r_lo": r_lo, "r_hi": r_hi, "n_psp": n_bin, "source": "PSP_obs_core_beta_ec",
            "Kn_T": kn_r, "beta_med": b_med, "beta_q75": b_q75, "beta_p90": b_p90, "phi_amb": phi_r,
            "beta_crit_full": None if not np.isfinite(bc_full) else bc_full,
            "beta_crit_fixed_phi4p5": None if not np.isfinite(bc_lowb) else bc_lowb,
            "beta_tot_crit_full": None if not np.isfinite(bc_tot_full) else bc_tot_full,
            "beta_tot_crit_fixed_phi4p5": None if not np.isfinite(bc_tot_lowb) else bc_tot_lowb,
            "T_tot_over_T_par_full": trat_full, "T_tot_over_T_par_phi4p5": trat_lowb,
            "P_whistler_full_lo": p_full_b[0], "P_whistler_full_hi": p_full_b[1],
            "P_whistler_lowbeta_lo": p_lowb_b[0], "P_whistler_lowbeta_hi": p_lowb_b[1],
            "P_whistler_highphi_lo": p_hiphi_b[0], "P_whistler_highphi_hi": p_hiphi_b[1],
            "P_whistler_beta_tot_lo": p_full_tot_b[0], "P_whistler_beta_tot_hi": p_full_tot_b[1],
            "full_med_q": r_full_med["q_over_q0"], "full_p90_q": r_full_p90["q_over_q0"],
            "full_p90_active": r_full_p90["whistler_active"], "full_p90_fwave": r_full_p90["f_wave_reg"],
            "full_p90_q_root2": r_full_p90["q_over_q0_root2"], "full_p90_fwave_root2": r_full_p90["f_wave_root2"],
            "full_med_vdc": r_full_med["v_dc_over_vth"], "full_med_fwhm": r_full_med["strahl_fwhm_deg"],
        })
        print(f"  {r_m:5.1f} {kn_r:5.2f} {b_med:5.2f} {b_p90:5.2f} {phi_r:4.1f} | {bc_full:13.2f} {bc_lowb:12.2f} {bc_tot_full:7.2f} | "
              f"[{p_full_b[0]*100:4.1f},{p_full_b[1]*100:4.1f}]% [{p_lowb_b[0]*100:4.1f},{p_lowb_b[1]*100:4.1f}]% | "
              f"{r_full_p90['q_over_q0']:9.4f} {r_full_p90['f_wave_reg']*100:5.1f}%")

    # Add 1 AU Wind waypoint
    bc_1au, bc_tot_1au, trat_1au, _, _, _ = find_beta_crit(1.67, 4.5, Nx=80, Nmu=96)
    if raw_available:
        p_1au = float(np.mean(wind_beta_dist >= bc_1au)) if np.isfinite(bc_1au) else 0.0
        b_p90_w = float(np.percentile(wind_beta_dist, 90))
        n_w = int(len(wind_beta_dist))
        p_1au_b = (p_1au, p_1au)
        p_1au_tot_b = (float(np.mean(wind_beta_dist >= bc_tot_1au)), float(np.mean(wind_beta_dist >= bc_tot_1au)))
    else:
        b_p90_w = BUNDLED_WIND_ALL_EMPIRICAL["beta_p90"]
        n_w = BUNDLED_WIND_ALL_EMPIRICAL["n_wind"]
        p_1au_b = bound_survival_prob(
            bc_1au, BUNDLED_WIND_ALL_EMPIRICAL["anchors"], BUNDLED_WIND_ALL_EMPIRICAL["subset_lower_bounds"]
        )
        p_1au_tot_b = bound_survival_prob(
            bc_tot_1au, BUNDLED_WIND_ALL_EMPIRICAL["anchors"], BUNDLED_WIND_ALL_EMPIRICAL["subset_lower_bounds"]
        )

    r_w_med = solve_self_consistent_coulomb_whistler(1.67, 0.90, phi_amb=4.5, Nx=80, Nmu=96, select_root="root1")
    r_w_p90 = solve_self_consistent_coulomb_whistler(1.67, b_p90_w, phi_amb=4.5, Nx=80, Nmu=96, select_root="root1")
    radial_rows.append({
        "r_Rs": 215.0, "r_lo": 210.0, "r_hi": 220.0, "n_psp": n_w, "source": "Wind_1AU_obs_beta_epar",
        "Kn_T": 1.67, "beta_med": 0.90, "beta_q75": 1.46, "beta_p90": b_p90_w, "phi_amb": 4.5,
        "beta_crit_full": bc_1au, "beta_crit_fixed_phi4p5": bc_1au,
        "beta_tot_crit_full": bc_tot_1au, "beta_tot_crit_fixed_phi4p5": bc_tot_1au,
        "T_tot_over_T_par_full": trat_1au, "T_tot_over_T_par_phi4p5": trat_1au,
        "P_whistler_full_lo": p_1au_b[0], "P_whistler_full_hi": p_1au_b[1],
        "P_whistler_lowbeta_lo": p_1au_b[0], "P_whistler_lowbeta_hi": p_1au_b[1],
        "P_whistler_highphi_lo": p_1au_b[0], "P_whistler_highphi_hi": p_1au_b[1],
        "P_whistler_beta_tot_lo": p_1au_tot_b[0], "P_whistler_beta_tot_hi": p_1au_tot_b[1],
        "full_med_q": r_w_med["q_over_q0"], "full_p90_q": r_w_p90["q_over_q0"],
        "full_p90_active": r_w_p90["whistler_active"], "full_p90_fwave": r_w_p90["f_wave_reg"],
        "full_p90_q_root2": r_w_p90["q_over_q0_root2"], "full_p90_fwave_root2": r_w_p90["f_wave_root2"],
        "full_med_vdc": r_w_med["v_dc_over_vth"], "full_med_fwhm": r_w_med["strahl_fwhm_deg"],
    })
    print(f"  215.0  1.67  0.90 {b_p90_w:5.2f}  4.5 | {bc_1au:13.2f} {bc_1au:12.2f} {bc_tot_1au:7.2f} | "
          f"[{p_1au_b[0]*100:4.1f},{p_1au_b[1]*100:4.1f}]% [{p_1au_b[0]*100:4.1f},{p_1au_b[1]*100:4.1f}]% | "
          f"{r_w_p90['q_over_q0']:9.4f} {r_w_p90['f_wave_reg']*100:5.1f}%")
    out["radial_28Rs_ablation"] = radial_rows

    # ------------------------------------------------------------------
    # 4. Direct Quantitative Model vs Live Wind 1 AU & PSP Data Comparison (Root 1 Primary)
    # ------------------------------------------------------------------
    print("\n[Validation] Direct Quantitative Comparison: 2D FP+Whistler Model (Root 1 Primary) vs Live Wind 1 AU (N=25,768):")
    val_wind_kn = []
    for row in obs["wind_1au"]["by_kn"]:
        rm = solve_self_consistent_coulomb_whistler(row["Kn_T_med"], row["beta_med"], phi_amb=4.8, Nx=80, Nmu=96, select_root="root1")
        rm_sp = solve_self_consistent_coulomb_whistler(0.35 * row["Kn_T_med"], row["beta_med"], phi_amb=4.8, Nx=80, Nmu=96, select_root="root1")
        frac_err = (rm_sp["q_over_q0"] - row["q_q0_med"]) / max(row["q_q0_med"], 1e-6)
        val_wind_kn.append({
            "Kn_T_med": row["Kn_T_med"], "Kn_T_spiral_eff": 0.35 * row["Kn_T_med"],
            "beta_med": row["beta_med"], "n_obs": row["n"],
            "obs_q_med": row["q_q0_med"], "obs_q_iqr": [row["q_q0_q25"], row["q_q0_q75"]],
            "model_q_radial_kn": rm["q_over_q0"], "model_q_radial_kn_root2": rm["q_over_q0_root2"],
            "model_q_spiral_eff": rm_sp["q_over_q0"],
            "model_q_coul": rm_sp["q_over_q0_coul_only"], "model_f_wave": rm_sp["f_wave_reg"],
            "model_v_dc": rm_sp["v_dc_over_vth"],
            "frac_residual_spiral": frac_err,
        })
        print(f"  Kn={row['Kn_T_med']:4.2f} (Kn_eff={0.35*row['Kn_T_med']:4.2f}, b={row['beta_med']:4.2f}): Obs q/q0={row['q_q0_med']:.4f} [{row['q_q0_q25']:.4f}-{row['q_q0_q75']:.4f}] "
              f"vs Mod(spiral)={rm_sp['q_over_q0']:.4f} (Mod_rad={rm['q_over_q0']:.4f})")

    print("\n  Direct Comparison vs Wind 1 AU (Kn_T > 0.5) binned by beta_e|| (Root 1 Primary & Root 2 Upper Ref):")
    val_wind_beta = []
    for row in obs["wind_1au"]["by_beta_high_kn"]:
        rm = solve_self_consistent_coulomb_whistler(row["Kn_T_med"], row["beta_med"], phi_amb=4.8, Nx=80, Nmu=96, select_root="root1")
        val_wind_beta.append({
            "beta_med": row["beta_med"], "Kn_T_med": row["Kn_T_med"], "n_obs": row["n"],
            "obs_q_med": row["q_q0_med"], "obs_q_p90": row["q_q0_p90"],
            "model_q_coul": rm["q_over_q0_coul_only"],
            "model_q_sat": rm["q_over_q0"], "model_f_wave": rm["f_wave_reg"],
            "model_v_dc": rm["v_dc_over_vth"], "model_fwhm": rm["strahl_fwhm_deg"],
            "has_stable_valley": rm["has_secondary_whfi_island"],
            "D_w_root1": rm["D_w_root1"], "D_w_valley_end": rm["D_w_valley_end"],
            "model_q_sat_root2": rm["q_over_q0_root2"], "model_f_wave_root2": rm["f_wave_root2"],
            "D_w_root2": rm["D_w_root2"],
        })
        print(f"  beta={row['beta_med']:4.2f} (Kn={row['Kn_T_med']:4.2f}): Obs med={row['q_q0_med']:.4f} p90={row['q_q0_p90']:.4f} "
              f"| R1={rm['q_over_q0']:.4f} (fw={rm['f_wave_reg']*100:4.1f}%) | R2={rm['q_over_q0_root2']:.4f} (fw={rm['f_wave_root2']*100:4.1f}%)")

    obs_q_b = np.array([r["obs_q_p90"] for r in val_wind_beta])
    mod_q_r1 = np.array([r["model_q_sat"] for r in val_wind_beta])
    mod_q_r2 = np.array([r["model_q_sat_root2"] for r in val_wind_beta])
    coul_q_b = np.array([r["model_q_coul"] for r in val_wind_beta])
    med_res_r1 = float(np.median(np.abs(mod_q_r1 - obs_q_b) / obs_q_b))
    med_res_r2 = float(np.median(np.abs(mod_q_r2 - obs_q_b) / obs_q_b))

    obs_q_k = np.array([r["obs_q_med"] for r in val_wind_kn])
    mod_q_k = np.array([r["model_q_spiral_eff"] for r in val_wind_kn])
    med_res_k = float(np.median(np.abs(mod_q_k - obs_q_k) / obs_q_k))

    denom_log = float(np.sum((np.log(obs_q_b) - np.mean(np.log(obs_q_b))) ** 2))
    r2_beta_log_r1 = float(1.0 - np.sum((np.log(obs_q_b) - np.log(mod_q_r1)) ** 2) / denom_log)
    r2_beta_log_r2 = float(1.0 - np.sum((np.log(obs_q_b) - np.log(mod_q_r2)) ** 2) / denom_log)
    r2_beta_log_coul = float(1.0 - np.sum((np.log(obs_q_b) - np.log(coul_q_b)) ** 2) / denom_log)
    print(f"\n  Goodness of fit vs Wind 1 AU:")
    print(f"    Kn_T curve (Parker-spiral eff): med |frac err| = {med_res_k*100:.1f}%, corr = {np.corrcoef(obs_q_k, mod_q_k)[0,1]:.3f}")
    print(f"    beta_e|| ceiling (p90, log-q): R^2(Root 1) = {r2_beta_log_r1:.3f} (med err={med_res_r1*100:.1f}%) "
          f"vs R^2(Coul only) = {r2_beta_log_coul:.3f} | [Upper Root 2 ref: R^2={r2_beta_log_r2:.3f}, med err={med_res_r2*100:.1f}%]")

    # 4c. Compare against live PSP SPAN-E PAD windows (20-54 R_sun)
    val_psp_pad = []
    for row in obs["psp_near_sun"]["pad_radial_windows"]:
        r_m = row["r_Rs_med"]
        phi_r = 4.5 + 2.7 * ((21.0 / r_m) ** 1.2)
        rm = solve_self_consistent_coulomb_whistler(row["Kn_T_med"], row["beta_med"], phi_amb=phi_r, Nx=80, Nmu=96, select_root="root1")
        val_psp_pad.append({
            "window": row["window"], "r_Rs": r_m, "beta_med": row["beta_med"], "Kn_T_med": row["Kn_T_med"],
            "phi_amb": phi_r, "obs_q_med": row["q_q0_med"], "model_q_sat": rm["q_over_q0"],
            "obs_fwhm": row["fwhm_deg_med"], "model_fwhm": rm["strahl_fwhm_deg"],
            "obs_v_dc": row["v_dc_med"], "model_v_dc": rm["v_dc_over_vth"],
            "whistler_active": rm["whistler_active"],
        })

    # Point-1 diagnostic at Wind beta_med = 4.31 bin: old scalar-beta_tot (32x10 vs +1 wave vs continuous)
    # vs reconciled beta_{e||} (continuous)
    row_431 = [r for r in obs["wind_1au"]["by_beta_high_kn"] if 3.5 <= r["beta_lo"] <= 4.0][0]
    wg_old = np.geomspace(0.005, 0.55, 32)
    th_old = np.array([0.0, 30.0, 50.0, 62.0, 70.0, 74.0, 76.5, 78.5, 80.5, 82.5])
    wg_p1 = np.sort(np.append(wg_old, 0.10322034))
    th_p1 = np.sort(np.append(th_old, 79.25926))
    r431_old_32 = solve_self_consistent_coulomb_whistler(
        row_431["Kn_T_med"], row_431["beta_med"], phi_amb=4.8, Nx=80, Nmu=96, select_root="root1",
        w_grid=wg_old, theta_grid_deg=th_old, T_tot_over_T_par_override=1.0, refine_continuous=False
    )
    r431_old_p1 = solve_self_consistent_coulomb_whistler(
        row_431["Kn_T_med"], row_431["beta_med"], phi_amb=4.8, Nx=80, Nmu=96, select_root="root1",
        w_grid=wg_p1, theta_grid_deg=th_p1, T_tot_over_T_par_override=1.0, refine_continuous=False
    )
    r431_old_cont = solve_self_consistent_coulomb_whistler(
        row_431["Kn_T_med"], row_431["beta_med"], phi_amb=4.8, Nx=80, Nmu=96, select_root="root1",
        T_tot_over_T_par_override=1.0, refine_continuous=True
    )
    r431_new_cont = [r for r in val_wind_beta if abs(r["beta_med"] - row_431["beta_med"]) < 1e-6][0]
    p1_wind_diag = {
        "beta_med": row_431["beta_med"], "Kn_T_med": row_431["Kn_T_med"], "phi_amb": 4.8,
        "old_scalar_beta_32x10_q1": r431_old_32["q_over_q0_root1"],
        "old_scalar_beta_32x10_plus1wave_q1": r431_old_p1["q_over_q0_root1"],
        "old_scalar_beta_continuous_q1": r431_old_cont["q_over_q0_root1"],
        "reconciled_beta_epar_continuous_q1": r431_new_cont["model_q_sat"],
        "reconciled_beta_epar_continuous_valley": [r431_new_cont["D_w_root1"], r431_new_cont["D_w_valley_end"]],
    }
    print(f"  Point-1 diagnostic at Wind b=4.31: old-beta 32x10={p1_wind_diag['old_scalar_beta_32x10_q1']:.4f} "
          f"-> +1wave={p1_wind_diag['old_scalar_beta_32x10_plus1wave_q1']:.4f} "
          f"-> cont={p1_wind_diag['old_scalar_beta_continuous_q1']:.4f} "
          f"| reconciled beta_epar cont={p1_wind_diag['reconciled_beta_epar_continuous_q1']:.4f}")

    out["model_vs_obs_validation"] = {
        "wind_by_kn": val_wind_kn, "wind_by_beta": val_wind_beta, "psp_pad_windows": val_psp_pad,
        "point1_wind_b4p31_diagnostic": p1_wind_diag,
        "metrics": {
            "wind_kn_corr": float(np.corrcoef(obs_q_k, mod_q_k)[0, 1]), "wind_kn_med_rel_err": med_res_k,
            "wind_beta_p90_logR2_full": r2_beta_log_r1,
            "wind_beta_p90_logR2_root2_ref": r2_beta_log_r2,
            "wind_beta_p90_logR2_coul_only": r2_beta_log_coul,
            "wind_beta_p90_med_rel_err": med_res_r1,
            "wind_beta_p90_med_rel_err_root2_ref": med_res_r2,
        }
    }

    with open(os.path.join(SCRIPT_DIR, "stage2_regime_and_validation.json"), "w") as f:
        json.dump(out, f, indent=2)

    with open(os.path.join(SCRIPT_DIR, "table_regime_diagram.csv"), "w", newline="") as f:
        cols = ["Kn_T", "beta_epar", "regime", "whistler_active", "has_stable_valley", "q_coul", "q_sat", "f_wave_reg",
                "v_dc_coul", "v_dc_sat", "fwhm_coul", "fwhm_sat", "gamma_fan_0", "D_w_amp", "D_w_valley_end",
                "q_sat_root2", "f_wave_root2", "D_w_root2"]
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for r in regime_rows:
            w.writerow({k: r[k] for k in cols})

    with open(os.path.join(SCRIPT_DIR, "table_28Rs_ablation.csv"), "w", newline="") as f:
        cols = ["r_Rs", "n_psp", "Kn_T", "beta_med", "beta_q75", "beta_p90", "phi_amb",
                "beta_crit_full", "beta_crit_fixed_phi4p5", "beta_tot_crit_full", "beta_tot_crit_fixed_phi4p5",
                "P_whistler_full_lo", "P_whistler_full_hi",
                "P_whistler_lowbeta_lo", "P_whistler_lowbeta_hi",
                "P_whistler_highphi_lo", "P_whistler_highphi_hi",
                "full_med_q", "full_p90_q", "full_p90_fwave", "full_p90_q_root2", "full_p90_fwave_root2"]
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for r in radial_rows:
            w.writerow({k: r[k] for k in cols})

    print(f"\nStage 2 completed in {time.time()-t0:.1f}s -> {os.path.join(SCRIPT_DIR, 'stage2_regime_and_validation.json')}")


if __name__ == "__main__":
    run_stage2()
