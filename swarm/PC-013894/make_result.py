"""Build the public claim and compact, unrounded results from results_summary.json."""

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def compact_fit(fit):
    names = (
        "T_MeV", "A400_free", "A400_free_err", "b_free", "b_free_err",
        "chi2_free", "dof_free", "cov_A400_b", "corr_A400_b",
        "A400_b2", "A400_b2_err", "chi2_b2", "dof_b2",
    )
    return {key: fit[key] for key in names if key in fit}


def build_result(summary):
    panel = summary["module_DE_reconcile"]
    scheme = summary["module_A_scheme"]
    theory = summary["module_B_charm_and_diga"]
    bm = panel["power_law_fits"][0]
    main, wide = panel["power_law_fits"][-2:]
    sensitivity = panel["fit_covariance"]["sensitivity"]["300-600"]
    curve = [r for r in panel["reconciled_curve"] if r["T_MeV"] >= 300]
    weight = {str(int(r["T_MeV"])): r["bmwc_weight"] for r in curve}
    below = [100*w for t, w in weight.items() if int(t) < 600]
    above = [100*w for t, w in weight.items() if int(t) >= 600]
    assert min(above) > 100-1e-10
    sp_rows = panel["spectral_projector_vs_bmwc"]
    sp = {str(int(r["T_MeV"])): r["sigma"] for r in sp_rows}
    sp_ib_only = {str(int(r["T_MeV"])): r["sigma_ib_removed_only"] for r in sp_rows}
    sp_pet = {
        str(int(r["T_MeV"])): r["sigma_vs_Petreczky_aligned"]
        for r in sp_rows
        if r["sigma_vs_Petreczky_aligned"] is not None
    }
    pulls = panel["tension_pet_vs_bmwc_before_after"]
    z0 = [r["sigma_before"] for r in pulls]
    z_norc = [r["sigma_after_ib_and_mass_no_Rc"] for r in pulls]
    z1 = [r["sigma_after"] for r in pulls]
    pet_pulls_by_t = {
        str(int(r["T_MeV"])): {
            "before": r["sigma_before"],
            "ib_and_mass_no_Rc": r["sigma_after_ib_and_mass_no_Rc"],
            "after": r["sigma_after"],
            "athenodorou_style": r["sigma_athenodorou_style"],
        }
        for r in pulls
    }
    pref = theory["diga_prefactor_conventions"]
    return {
        "problem_id": summary["problem_id"],
        "verdict": "partial",
        "claim": (
            "The 300–1000 MeV common-scheme reference is essentially BMWc 2016. "
            f"BMWc has {min(below):.2f}–{max(below):.2f}% of the pointwise inverse-variance weight "
            "at 300–570 MeV and 100% from 600 MeV. "
            "The correlated fit of chi_iso^(1/4) = A(T/400 MeV)^(-b) over 300–600 MeV gives "
            f"A = {main['A400_free']:.2f} ± {main['A400_free_err']:.2f} MeV and "
            f"b = {main['b_free']:.3f} ± {main['b_free_err']:.3f} "
            f"(chi2 = {main['chi2_free']:.3f} for {main['dof_free']} nominal degrees of freedom). "
            f"BMWc alone at 290–600 MeV gives A = {bm['A400_free']:.2f}({100*bm['A400_free_err']:.0f}) MeV "
            f"and b = {bm['b_free']:.2f}({100*bm['b_free_err']:.0f}) using diagonal tabulated errors only. "
            "Athenodorou et al. (arXiv:2208.08921, Secs. 3.2–3.3 and Fig. 11) already compared their "
            "spectral-projector results with BMWc after removing its isospin factor and with Petreczky et al. "
            "after rescaling to the physical pion mass, and already reported a 2.5–3σ tension with BMWc "
            "at 300 and 365 MeV. Adding modeled N_f = 2+1 -> 2+1+1 charm matching and common m_s/m_l = 27.42 "
            f"alignment shifts the SP–BMWc pulls only from {sp_ib_only['300']:+.2f}σ and {sp_ib_only['365']:+.2f}σ "
            f"(isospin removal alone on the BMWc spline) to {sp['300']:+.2f}σ and {sp['365']:+.2f}σ "
            f"(and gives aligned SP–Petreczky pulls of {sp_pet['300']:+.2f}σ and {sp_pet['365']:+.2f}σ), "
            "showing that charm and light-mass conventions do not resolve the tension within our "
            "semiclassical charm-matching model. "
            "For Petreczky–BMWc across five temperatures in 200–500 MeV, aligning Petreczky et al. "
            "(geometric mean at 200 MeV, cont_all at 300–500 MeV) with Ding et al.'s temperature-dependent "
            "C_top(T) below 300 MeV and modeled charm matching moves the pulls "
            f"from [{min(z0):+.2f}, {max(z0):+.2f}]σ (raw) and [{min(z_norc):+.2f}, {max(z_norc):+.2f}]σ "
            f"(isospin and mass alignment without R_c) to [{min(z1):+.2f}, {max(z1):+.2f}]σ. "
            "These are pointwise comparisons. Absolute differences across formulations remain open."
        ),
        "scheme": {
            "target": "Continuum, infinite-volume equilibrium QCD at theta = 0, mu_q = 0 and alpha_em = 0.",
            "T_range_MeV": [155, 1000],
            "light_pair": "m_u = m_d = physical average, physical m_s",
            "ms_over_ml": scheme["H_phys_inv"],
            "flavors": "2+1 through 250 MeV and 2+1+1 with physical charm above 250 MeV",
            "f_IB_chi_two_flavor": scheme["f_IB_2f_LO"],
            "f_IB_chi_three_flavor": scheme["f_IB_3f_LO"],
            "BMWc_IB_removed": scheme["bmwc_ib_factor"],
            "Rc_model_chi": {str(r["T_MeV"]): r["Rc"] for r in theory["Rc_table"] if r["T_MeV"] <= 1000},
        },
        "power_law": {
            "units": "T and A in MeV. b is the exponent of the fourth root, pivot 400 MeV.",
            "method": (
                "GLS in log fourth root with absolute covariance. BMWc spline propagation, "
                "one Petreczky curve mode, pointwise excess scatter and separate fully shared "
                "scale and charm modes. The main fit assumes uncorrelated BMWc table entries "
                "before interpolation. Errors are conditional on the covariance choices."
            ),
            "fit_300_600": compact_fit(main),
            "fit_300_1000": compact_fit(wide),
            "BMWc_only_290_600_diagonal_input_errors": compact_fit(bm),
            "sensitivity_300_600": {
                k: compact_fit(sensitivity[k]) for k in (
                    "scale_charm_shared_only", "tabulated_BMWc_temperatures",
                    "bmwc_knot_rho_0.5", "bmwc_knot_rho_0.9", "charm_on_converted_inputs_only")
            },
        },
        "BMWc_pointwise_weights_by_MeV": weight,
        "SP_minus_BMWc_pulls_by_MeV": sp,
        "SP_minus_BMWc_ib_only_pulls_by_MeV": sp_ib_only,
        "SP_minus_Petreczky_aligned_pulls_by_MeV": sp_pet,
        "Petreczky_minus_BMWc_pulls_by_MeV": pet_pulls_by_t,
        "DIGA_conventions": (
            "The power in arXiv:1606.03145 Eq. (9) is consistent with the d normalization. "
            "At fixed scheme and flavor convention, d = 64 C and d(2π/α_s)^6 = C(4π/α_s)^6. "
            f"For N_f = 0 the printed exponent in arXiv:1508.06917 Eq. (17) gives d/(64 C) = "
            f"{pref['d_printed_over_64C']:.8f} with C from arXiv:2001.03383 Eq. (3.3). "
            "Changing conventions consistently leaves the susceptibility and K unchanged."
        ),
        "still_open": (
            "The spectral-projector, Wilson twisted-mass and domain-wall discrepancies, "
            "control of cutoff and sampling effects, independent high-temperature continuum "
            "confirmation and nonperturbative validation of charm matching remain open. "
            "The study uses published data and no new ensembles."
        ),
        "closest_prior_result": (
            "Borsanyi et al. (BMWc), arXiv:1606.07494, give the underlying high-temperature "
            "normalization via sector integration and light-mass rescaling. "
            "Athenodorou et al., arXiv:2208.08921 (Secs. 3.2–3.3 and Fig. 11), already compared "
            "their spectral-projector results with isospin-corrected BMWc and pion-mass-rescaled "
            "Petreczky et al. data and reported a 2.5–3σ tension with BMWc at 300 and 365 MeV. "
            "The comparisons with arXiv:2502.15407, 2603.23022 and 2611.09150 retain their respective "
            "cutoff, sampling and mass-extrapolation limitations."
        ),
        "searches": [
            "Published tables and figure data listed in solution.md §§4,7–8 and data/*.json.",
            "DIGA convention comparison using arXiv:1508.06917, 1606.03145 and 2001.03383."
        ],
        "verification": (
            "Run analyze_chi.py and verify_revision.py offline. The leading 8 by 8 block "
            "of module_DE_reconcile.fit_covariance.log_covariance in results_summary.json "
            "is used in the main fit. Sensitivities include removing all four interpolated "
            "BMWc nodes and varying intrinsic BMWc correlations."
        ),
        "weakest_step": (
            "The marginal errors leave room for different within-study covariances. "
            f"At BMWc table correlation 0.5 the amplitude error becomes "
            f"{sensitivity['bmwc_knot_rho_0.5']['A400_free_err']:.2f} MeV. "
            "The charm allowance is a model variation, particularly uncertain at 250–350 MeV."
        ),
    }


def write_result(summary):
    result = build_result(summary)
    (ROOT / "result.json").write_text(
        json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    write_result(json.loads((ROOT / "results_summary.json").read_text(encoding="utf-8")))
