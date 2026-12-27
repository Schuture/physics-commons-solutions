#!/usr/bin/env python3
"""
Single CLI entry point to reproduce all quantitative calculations for PC-004032:
  1. Analytical Chevalier (1982) self-similar & ODE step-size convergence verification
  2. 91-SESN HST UV + WISE Bayesian shock-physics inference suite (M0, M0-H, M1, M2, M3, M4)
     plus convergence (3 levels, 1 step beyond baseline) and 12-variant sensitivity table
  3. Completeness-corrected massive-shell upper bounds (91 HST+WISE + Bietenholz+21 radio +
     Margutti+17 radio) and exact H-layer vs He-layer envelope mass-removal timing budgets
     (Souropanis+25/26, Ercolino+25, Wei+26, Wu & Tsuna 25, Warwick+26, audited SESNe).

Usage (1 CPU thread):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
      python3 submission/PC-004032/run_all.py
"""
import os
import json
import numpy as np

from shock_physics import verify_analytical_chevalier
from inference_91sesne import run_all_inference
from bounds_and_mass_budget import run_bounds_and_budget
from make_figures import make_all_figures

BASE = os.path.dirname(os.path.abspath(__file__))
OUT_DIR = os.path.join(BASE, "outputs")


def compute_population_late_mass_fraction(inf_res, bud_res):
    """
    Combine the converged M3-cens homologous hierarchical posterior (f_CSM, mu_logM, sigma_logM)
    for BOTH Window A (R_in <= 1.73e17 cm) and Window B (R_in <= 4.32e17 cm) with typical SESN
    progenitor H-envelope (9.0 Msun; range 6.2-11 Msun) and He-layer (1.25 Msun; range 1.0-1.6 Msun)
    masses to compute the exact population-averaged fraction of total H-layer and He-layer
    removal occurring in late (t_pre <= 10^3 yr) shells.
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

        lm = np.linspace(-4.0, 0.5, 4501)
        pdf = np.exp(-0.5 * ((lm - mu) / max(sig, 1e-4)) ** 2)
        pdf /= np.trapezoid(pdf, lm)
        M_vals = 10.0 ** lm

        m_med = float(10.0 ** mu)
        m_mean_cap1 = float(np.trapezoid(np.minimum(M_vals, 1.0) * pdf, lm))
        m_mean_cap2 = float(np.trapezoid(np.minimum(M_vals, 2.0) * pdf, lm))
        pop_mean_cap1 = f_csm * m_mean_cap1
        pop_mean_cap2 = f_csm * m_mean_cap2

        out[tag] = {
            "posterior_medians": {"f_CSM": f_csm, "mu_logM": mu, "sigma_logM": sig, "M_median_Msun": round(m_med, 4)},
            "median_plugin_cond_mean_M_CSM_cap1Msun": round(m_mean_cap1, 4),
            "median_plugin_cond_mean_M_CSM_cap2Msun": round(m_mean_cap2, 4),
            "pop_avg_M_CSM_per_SESN_cap1Msun": round(pop_mean_cap1, 4),
            "pop_avg_M_CSM_per_SESN_cap2Msun": round(pop_mean_cap2, 4),
            "typical_interactor_frac_of_H_env_pct": round(100.0 * m_med / 9.0, 3),
            "pop_avg_late_frac_of_H_env_pct_cap1": round(100.0 * pop_mean_cap1 / 9.0, 3),
            "pop_avg_late_frac_of_H_env_pct_cap2": round(100.0 * pop_mean_cap2 / 9.0, 3),
            "typical_interactor_frac_of_He_layer_pct": round(100.0 * m_med / 1.25, 2),
            "pop_avg_late_frac_of_He_layer_pct_cap1": round(100.0 * pop_mean_cap1 / 1.25, 2),
            "pop_avg_late_frac_of_He_layer_pct_cap2": round(100.0 * pop_mean_cap2 / 1.25, 2),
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
    print(f"[PASS] Chevalier s=0 rel_L_err={checks['chevalier_s0']['rel_L_err']:.2e}, E_err={checks['chevalier_s0']['E_cons_rel_err']:.2e}")
    print(f"[PASS] Chevalier s=2 rel_L_err={checks['chevalier_s2']['rel_L_err']:.2e}, E_err={checks['chevalier_s2']['E_cons_rel_err']:.2e}")

    inf_res = run_all_inference()
    bud_res = run_bounds_and_budget()
    pop_frac = compute_population_late_mass_fraction(inf_res, bud_res)

    combined = {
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
