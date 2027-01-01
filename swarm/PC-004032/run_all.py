#!/usr/bin/env python3
"""
Single CLI entry point to reproduce all quantitative calculations for PC-004032:
  1. Analytical Chevalier (1982) self-similar & ODE step-size convergence verification
  2. 91-SESN HST UV + WISE Bayesian shock-physics inference suite (M0, M0-H, M1, M2, M3, M4)
     plus convergence (3 levels, 1 step beyond baseline) and 15-variant sensitivity table
  3. Selection-matched completeness-corrected massive-shell upper bounds (91 HST+WISE +
     Bietenholz+21 radio + Margutti+17 radio) and exact H-layer vs He-layer envelope
     mass-removal timing budgets (Souropanis+25/26, Ercolino+25, Wei+26, Wu & Tsuna 25,
     Warwick+26, audited SESNe) with full shell-mass cutoff sensitivity.

Usage (1 CPU thread):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
      python3 run_all.py
"""
import os
import json
import math
import numpy as np

from shock_physics import verify_analytical_chevalier
from inference_91sesne import (
    run_all_inference,
    exact_lognormal_moments,
    POP_BUDGET_CUTOFFS_MSUN,
)
from bounds_and_mass_budget import run_bounds_and_budget
from make_figures import make_all_figures

BASE = os.path.dirname(os.path.abspath(__file__))
OUT_DIR = os.path.join(BASE, "outputs")


def verify_analytic_lognormal_moments():
    """Verify closed-form clipped/truncated lognormal formulas against adaptive scipy.integrate.quad."""
    from scipy.integrate import quad

    mu, sig = -0.7135, 0.9321
    inv_norm = 1.0 / (sig * math.sqrt(2.0 * math.pi))

    def pdf(x):
        return inv_norm * math.exp(-0.5 * ((x - mu) / sig) ** 2)

    max_err = 0.0
    for cap in (1.0, 1.25, 2.0, 5.0, 9.0, 10.0, float("inf")):
        e_clip, e_trunc, p_ab = exact_lognormal_moments(mu, sig, cap)
        if math.isinf(cap):
            num_c, _ = quad(lambda x: (10.0 ** x) * pdf(x), -15.0, 15.0, epsabs=1e-12, epsrel=1e-11)
            num_t = num_c
        else:
            xc = math.log10(cap)
            part_m, _ = quad(lambda x: (10.0 ** x) * pdf(x), -15.0, xc, epsabs=1e-12, epsrel=1e-11)
            p_le, _ = quad(pdf, -15.0, xc, epsabs=1e-12, epsrel=1e-11)
            num_c = part_m + cap * (1.0 - p_le)
            num_t = part_m / p_le
        max_err = max(max_err, abs(float(e_clip) - num_c) / num_c, abs(float(e_trunc) - num_t) / num_t)
    assert max_err < 1e-10, f"Analytic lognormal check failed: max_err={max_err}"
    return float(max_err)


def compute_population_late_mass_fraction(inf_res, bud_res):
    """
    Combine the converged M3-cens homologous hierarchical posterior (f_CSM, mu_logM, sigma_logM)
    for BOTH Window A (R_in <= 1.73e17 cm) and Window B (R_in <= 4.32e17 cm) with typical SESN
    progenitor H-envelope (9.0 Msun; range 6.2-11 Msun) and He-layer (1.25 Msun; range 1.0-1.6 Msun)
    masses to compute exact population-averaged fractions of H-layer and He-layer removal
    occurring in late (t_pre <= 10^3 yr) shells across upper shell-mass cutoffs
    M_max in {1.0, 1.25, 2.0, 5.0, 9.0, 10.0, inf} Msun over the full (-inf, +inf) lognormal
    (no finite-grid truncation or renormalization).
    """
    out = {}
    for tag, model_key in [
        ("winA_R1.7e17cm", "ode_s0_winA_cens_hier"),
        ("winB_R4.3e17cm", "ode_s0_winB_cens_hier"),
        ("slab_cens_hier", "slab_cens_hier"),
    ]:
        m_entry = inf_res["M3_joint_uv_wise"][model_key]
        p = m_entry["params"]
        f_csm = p["f_CSM"]["median"]
        mu = p["mu_logM"]["median"]
        sig = p["sigma_logM"]["median"]
        m_med = float(10.0 ** mu)

        plugin_by_cutoff = {}
        for cap in POP_BUDGET_CUTOFFS_MSUN:
            ctag = "unclipped" if math.isinf(cap) else f"cap_{cap:g}Msun"
            e_clip, e_trunc, p_ab = exact_lognormal_moments(mu, sig, cap)
            e_clip = float(e_clip)
            e_trunc = float(e_trunc)
            p_ab = float(p_ab)
            pop_clip = f_csm * e_clip
            pop_trunc = f_csm * e_trunc
            plugin_by_cutoff[ctag] = {
                "M_max_Msun": None if math.isinf(cap) else float(cap),
                "tail_prob_gt_Mmax_pct": round(100.0 * p_ab, 2),
                "clipped": {
                    "cond_mean_M_CSM_Msun": round(e_clip, 4),
                    "pop_avg_M_CSM_Msun": round(pop_clip, 4),
                    "pop_avg_H_env_pct": round(100.0 * pop_clip / 9.0, 3),
                    "pop_avg_He_layer_pct": round(100.0 * pop_clip / 1.25, 2),
                },
                "truncated": {
                    "cond_mean_M_CSM_Msun": round(e_trunc, 4),
                    "pop_avg_M_CSM_Msun": round(pop_trunc, 4),
                    "pop_avg_H_env_pct": round(100.0 * pop_trunc / 9.0, 3),
                    "pop_avg_He_layer_pct": round(100.0 * pop_trunc / 1.25, 2),
                },
            }

        out[tag] = {
            "posterior_medians": {"f_CSM": f_csm, "mu_logM": mu, "sigma_logM": sig, "M_median_Msun": round(m_med, 4)},
            "typical_interactor_frac_of_H_env_pct": round(100.0 * m_med / 9.0, 3),
            "typical_interactor_frac_of_He_layer_pct": round(100.0 * m_med / 1.25, 2),
            "implied_pop_incidence_ge_M_pct": {
                f"ge_{mth:g}Msun": round(100.0 * f_csm * float(exact_lognormal_moments(mu, sig, mth)[2]), 2)
                for mth in (0.5, 1.0, 2.0, 5.0, 9.0, 10.0)
            },
            "median_shell_product": {
                "pop_med_M_CSM_Msun": round(f_csm * m_med, 4),
                "pop_med_H_env_pct": round(100.0 * f_csm * m_med / 9.0, 3),
                "pop_med_He_layer_pct": round(100.0 * f_csm * m_med / 1.25, 2),
            },
            "median_plugin_by_cutoff": plugin_by_cutoff,
            "posterior_draw_propagated_q16_50_84": m_entry.get("pop_budget_posterior_q16_50_84", {}),
        }
    return out


def main():
    print("=" * 72)
    print("PC-004032 FULL REPRODUCIBLE PIPELINE")
    print("=" * 72)
    checks = verify_analytical_chevalier()
    assert checks["chevalier_s0"]["rel_L_err"] < 5e-4, f"s=0 check failed: {checks['chevalier_s0']}"
    assert checks["chevalier_s2"]["rel_L_err"] < 5e-4, f"s=2 check failed: {checks['chevalier_s2']}"
    ln_err = verify_analytic_lognormal_moments()
    print(f"[PASS] Chevalier s=0 rel_L_err={checks['chevalier_s0']['rel_L_err']:.2e}, E_err={checks['chevalier_s0']['E_cons_rel_err']:.2e}")
    print(f"[PASS] Chevalier s=2 rel_L_err={checks['chevalier_s2']['rel_L_err']:.2e}, E_err={checks['chevalier_s2']['E_cons_rel_err']:.2e}")
    print(f"[PASS] Analytic lognormal clipped/truncated moments vs quadrature max_rel_err={ln_err:.2e}")

    inf_res = run_all_inference()
    bud_res = run_bounds_and_budget()
    pop_frac = compute_population_late_mass_fraction(inf_res, bud_res)

    combined = {
        "analytic_lognormal_check_max_rel_err": ln_err,
        "population_late_mass_fraction": pop_frac,
        "inference_summary_path": "outputs/inference_91sesne_results.json",
        "bounds_budget_path": "outputs/bounds_and_mass_budget_results.json",
    }
    with open(os.path.join(OUT_DIR, "summary_combined.json"), "w") as f:
        json.dump(combined, f, indent=2)
    make_all_figures()
    print("\n=== COMBINED LATE-SHELL ENVELOPE FRACTION ===")
    print(json.dumps(pop_frac, indent=2))
    print("\nALL PC-004032 CALCULATIONS COMPLETE.")


if __name__ == "__main__":
    main()
