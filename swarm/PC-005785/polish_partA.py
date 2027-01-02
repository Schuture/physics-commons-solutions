"""
Refines two Part A outputs in partA_results.json:
  1. Exact semirelativistic least-damped compressive slow-mode (aperiodic Barnes-damped)
     linear transit-time damping electron share f_{e,S}^{TTD}(beta_i, theta_e, T_i/T_e),
     delegating directly to run_partA_heating.run_slow_mode_suite().
  2. Exact pair-symmetry-respecting, Howes-anchored 5-parameter closed-form relativistic
     prescription for Q_i/Q_e(beta_i, sigma_i, T_i/T_e, theta_e) that recovers:
       - exact Howes (2010) Eq. (3) at M = 1 for all tau >= 1, beta_i > 0, and v_A/c,
       - exact pair symmetry Q_i/Q_e = 1 identically at M = 0, tau = 1 for all beta_i > 0
         and all v_A/c in [0, 1) (achieved by removing the non-vanishing c_v*(1-M)^2 term
         and removing the artificial 1.0001 floor on mu_eff),
       - plus out-of-sample (OOS) verification on 12 unseen interior RIAF states.
"""
import os
import sys
import json
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.optimize import least_squares
from run_partA_heating import (
    OUT_JSON, MU_PE, howes2010, run_slow_mode_suite, run_kaw_cascade
)


OOS_SPECS = [
    (0.2, 1e-4, 1.0), (0.2, 0.2, 1.0), (0.2, 2.0, 1.0),
    (0.5, 3e-3, 1.0), (0.5, 0.3, 1.0), (2.0, 5e-3, 1.0),
    (2.0, 0.05, 1.0), (6.0, 2e-3, 1.0), (6.0, 0.02, 1.0),
    (0.5, 0.2, 5.0),  (2.0, 0.03, 5.0), (6.0, 5e-3, 5.0),
]


def _run_oos_one(spec):
    bi, si, tt = spec
    return run_kaw_cascade(bi, si, tt, nk=90, kp_max=40.0)


def pred_Q_5param(params, r):
    """
    Howes-anchored, exact pair-symmetric 5-parameter relativistic heating prescription:
        ln(Q_i/Q_e)_AW = M^{a_M} ln[c_1 ((c_2^2 + beta_i^p)/(c_3^2 + beta_i^p)) sqrt(mu_eff * tau)]
                         - M^{b_M} / beta_i
                         + d_tau * (1 - M) * ln(tau)
                         - d_v * M * (1 - M) * (v_A^2/c^2) / (1 + v_A^2/c^2)
                         + g_M * M * (1 - M) * ln(beta_i),
    with M = clip[ln(max(mu_eff, 1.0)) / ln(mu), 0, 1], mu_eff = mu * h_i / h_e.

    Exact boundary identities:
      - M = 0, tau = 1 (pair symmetry): every term vanishes identically for all beta_i > 0
        and all v_A/c in [0, 1), yielding Q_i/Q_e = 1 exactly.
      - M = 1, tau >= 1 (nonrelativistic limit): recovers Howes (2010) Eq. (3) identically
        for all tau >= 1, beta_i > 0, and v_A/c.
    """
    a_M, b_M, d_tau, d_v, g_M = params
    bi = r["beta_i"]
    tau = r["TiTe"]
    mu_eff = MU_PE * r["h_i"] / r["h_e"]
    M = float(np.clip(np.log(max(mu_eff, 1.0)) / np.log(MU_PE), 0.0, 1.0))
    c1 = 0.92
    c2 = (1.6 if tau >= 1.0 else 1.2) / tau
    c3 = (18.0 + 5.0 * np.log10(max(tau, 1.0))) if tau >= 1.0 else 18.0
    p = (2.0 - 0.2 * np.log10(max(tau, 1.0))) if tau >= 1.0 else 2.0
    base = c1 * ((c2**2 + bi**p) / (c3**2 + bi**p)) * np.sqrt(mu_eff * tau)
    v2 = r["vA_over_c"] ** 2
    lnQ = (
        (M ** a_M) * np.log(max(base, 1e-30))
        - (M ** b_M) / bi
        + d_tau * (1.0 - M) * np.log(tau)
        - d_v * M * (1.0 - M) * (v2 / (1.0 + v2))
        + g_M * M * (1.0 - M) * np.log(bi)
    )
    return float(np.exp(np.clip(lnQ, -40.0, 40.0)))


def refit_parametric_formula(grid_res):
    def residuals(params):
        res = []
        for r in grid_res:
            q_pred = pred_Q_5param(params, r)
            fe_pred = 1.0 / (1.0 + q_pred)
            res.append(fe_pred - r["f_e"])
            if r["Qi_over_Qe"] > 0.05:
                res.append(0.08 * np.log(max(q_pred, 1e-12) / r["Qi_over_Qe"]))
        return np.array(res)

    p0 = [1.0, 2.5, 0.5, 30.0, 1.0]
    lo = [0.05, 0.05, -10.0, -100.0, -10.0]
    hi = [5.0,  8.0,  10.0,  100.0,  10.0]
    opt = least_squares(residuals, p0, bounds=(lo, hi), max_nfev=8000)
    pf = opt.x
    fe_errs = [abs(1.0 / (1.0 + pred_Q_5param(pf, r)) - r["f_e"]) for r in grid_res]
    q_rel_errs = [
        abs(pred_Q_5param(pf, r) - r["Qi_over_Qe"]) / r["Qi_over_Qe"]
        for r in grid_res if r["Qi_over_Qe"] > 0.05
    ]
    return pf, fe_errs, q_rel_errs


if __name__ == "__main__":
    data = json.load(open(OUT_JSON))
    if "--refit-only" not in sys.argv:
        print("=== Updating Exact Least-Damped Aperiodic Slow-Mode Suite ===")
        slow_res, slow_high_beta, slow_kperp_scan, slow_conv = run_slow_mode_suite()
        data["slow_mode_partition"] = slow_res
        data["slow_mode_high_beta_check"] = slow_high_beta
        data["slow_mode_kperp_scan"] = slow_kperp_scan
        data["slow_mode_convergence"] = slow_conv

    print("\n=== Refining Exact Pair-Symmetric & Howes-Anchored 5-Parameter Fit ===")
    grid = data["riaf_2d3d_grid"]
    pf, fe_errs, q_rel_errs = refit_parametric_formula(grid)
    names = ["a_M", "b_M", "d_tau", "d_v", "g_M"]
    print("  Params:", {k: round(float(v), 5) for k, v in zip(names, pf)})
    print(f"  Max |Delta f_e| across ALL {len(grid)} points: {max(fe_errs):.6f} (RMS = {np.sqrt(np.mean(np.square(fe_errs))):.6f})")
    print(f"  Median / Max rel err in Q_i/Q_e (for Q_i/Q_e > 0.05): {np.median(q_rel_errs):.4f} / {max(q_rel_errs):.4f}")

    # Exact boundary verifications
    q_nr10 = pred_Q_5param(pf, {"beta_i": 10.0, "TiTe": 1.0, "h_i": 1.0, "h_e": 1.0, "vA_over_c": 0.0})
    q_nr1_t10 = pred_Q_5param(pf, {"beta_i": 1.0, "TiTe": 10.0, "h_i": 1.0, "h_e": 1.0, "vA_over_c": 0.0})
    q_pair_b10_v09 = pred_Q_5param(pf, {"beta_i": 10.0, "TiTe": 1.0, "h_i": 1.0, "h_e": MU_PE, "vA_over_c": 0.9})
    q_pair_b01_v05 = pred_Q_5param(pf, {"beta_i": 0.1,  "TiTe": 1.0, "h_i": 1.0, "h_e": MU_PE, "vA_over_c": 0.5})
    g25_r = [r for r in data["gorbunov2025_bridge"]["theta_e_sweep_beta10"] if abs(r["theta_e"] - 19.1266) < 0.1][0]
    print(f"  Exact Howes10 check (M=1, tau=1, beta=10): Fit={q_nr10:.6f} vs Howes={howes2010(10.0, 1.0):.6f}")
    print(f"  Exact Howes10 check (M=1, tau=10, beta=1): Fit={q_nr1_t10:.6f} vs Howes={howes2010(1.0, 10.0):.6f}")
    print(f"  Exact pair-symmetry checks (M=0, tau=1): (b=10,vA=0.9)->{q_pair_b10_v09:.12f}, (b=0.1,vA=0.5)->{q_pair_b01_v05:.12f}")
    print(f"  Check at ref state (th_e=19.13, beta=10): Exact={g25_r['Qi_over_Qe']:.4f}, Fit={pred_Q_5param(pf, g25_r):.4f}")

    # Out-of-sample (OOS) check on 12 unseen interior RIAF points
    print("\n=== Computing 12 Unseen Interior Out-of-Sample (OOS) Checkpoints ===")
    with ProcessPoolExecutor(max_workers=2) as ex:
        oos_pts = list(ex.map(_run_oos_one, OOS_SPECS))
    oos_errs = [abs(1.0 / (1.0 + pred_Q_5param(pf, r)) - r["f_e"]) for r in oos_pts]
    oos_howes = [abs(1.0 / (1.0 + howes2010(r["beta_i"], r["TiTe"])) - r["f_e"]) for r in oos_pts]
    print(f"  OOS (12 pts): RMS(|Delta f_e|)={np.sqrt(np.mean(np.square(oos_errs))):.6f}, max={max(oos_errs):.6f} "
          f"(Howes10 OOS: RMS={np.sqrt(np.mean(np.square(oos_howes))):.6f}, max={max(oos_howes):.6f})")

    data["parametric_fit_v2"] = {
        "n_params": 5,
        "params": {k: float(v) for k, v in zip(names, pf)},
        "formula_note": "5-parameter Howes-anchored, exact pair-symmetric formula (c_v*(1-M)^2 term removed; exact Howes 2010 c_2 = 1.6/tau; M = clip(ln(max(mu_eff,1))/ln(mu), 0, 1)). Exact Q_i/Q_e = 1 at M=0, tau=1 for all beta_i > 0 and v_A/c in [0, 1); exact Howes (2010) Eq. (3) at M=1 for all tau >= 1.",
        "fitted_domain": {
            "beta_i": [0.03, 30.0], "sigma_i": [1e-5, 5.0],
            "TiTe": [1.0, 10.0], "theta_i_max": 0.30, "n_points": len(grid),
        },
        "max_abs_fe_err": float(max(fe_errs)),
        "rms_fe_err": float(np.sqrt(np.mean(np.square(fe_errs)))),
        "median_rel_Q_err_gt005": float(np.median(q_rel_errs)),
        "max_rel_Q_err_gt005": float(max(q_rel_errs)),
        "nonrel_beta10_tau1_fit": float(q_nr10),
        "nonrel_beta10_tau1_howes10": float(howes2010(10.0, 1.0)),
        "nonrel_beta1_tau10_fit": float(q_nr1_t10),
        "nonrel_beta1_tau10_howes10": float(howes2010(1.0, 10.0)),
        "pair_symmetry_check_b10_vA09": float(q_pair_b10_v09),
        "pair_symmetry_check_b01_vA05": float(q_pair_b01_v05),
        "ref_state_th19_b10_fit": float(pred_Q_5param(pf, g25_r)),
        "howes2010_max_abs_fe_err": data["parametric_fit"]["howes2010_max_abs_fe_err"],
        "howes2010_rms_fe_err": data["parametric_fit"]["howes2010_rms_fe_err"],
        "oos_12_rms_fe_err": float(np.sqrt(np.mean(np.square(oos_errs)))),
        "oos_12_max_abs_fe_err": float(max(oos_errs)),
        "oos_12_howes2010_rms_fe_err": float(np.sqrt(np.mean(np.square(oos_howes)))),
        "oos_12_howes2010_max_abs_fe_err": float(max(oos_howes)),
        "oos_12_points": [
            {
                "beta_i": r["beta_i"], "sigma_i": r["sigma_i"], "TiTe": r["TiTe"],
                "f_e_exact": r["f_e"], "Qi_over_Qe_exact": r["Qi_over_Qe"],
                "f_e_fit": float(1.0 / (1.0 + pred_Q_5param(pf, r))),
                "max_poynt": r["max_poynt"],
            }
            for r in oos_pts
        ],
    }
    data["gorbunov2025_bridge"]["benchmark_note"] = (
        "Gorbunov2025_Eq8 evaluates Eq. (8) of Gorbunov et al. (2025, arXiv:2410.02872), "
        "Q_i/Q_e = 1.3 * (rho_i/rho_e)^(1/3) * exp(-1/(2*beta_i)), using the modeled "
        "Maxwell-Juttner enthalpy gyroradius ratio rho_i/rho_e = sqrt(mu*(T_i/T_e)*h_i/h_e). "
        "The reference point (beta_i=10, theta_i=1/96, theta_e=19.13, T_i/T_e=1) combines "
        "Gorbunov et al.'s initial thermal parameters with a representative disk beta_i=10 "
        "rather than representing a single simultaneous measured PIC snapshot."
    )
    with open(OUT_JSON, "w") as f:
        json.dump(data, f, indent=2)
    print("Updated", OUT_JSON)
