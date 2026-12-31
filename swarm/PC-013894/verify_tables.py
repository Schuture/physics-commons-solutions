#!/usr/bin/env python3
"""Optional editorial check that solution.md reports the numerical outputs correctly.

Read the body rows of the Markdown tables in order. Compare their numeric
entries with the corresponding unrounded JSON fields, within half a unit
of the last displayed place. The physics and covariance are checked
separately in verify_revision.py. This file only tests transcription.
"""

from pathlib import Path
import json
import re

root = Path(__file__).resolve().parent
tabs = [
    p.splitlines()[2:]
    for p in (root / "solution.md").read_text(encoding="utf-8").split("\n\n")
    if p.startswith("|")
]
s = json.loads((root / "results_summary.json").read_text(encoding="utf-8"))
B, C, D = [s[k] for k in ["module_B_charm_and_diga", "module_C_audits", "module_DE_reconcile"]]
sp_raw = {
    r["T_MeV"]: r
    for r in json.loads((root / "data/athenodorou2022_table2.json").read_text(encoding="utf-8"))["rows"]
}


def vals(r, fields):
    return [r[key] for key in fields.split()]


if not __debug__:
    raise RuntimeError("Run without -O to enable assertions.")
assert len(tabs) == 13
total = 0
problems = []


def test(n, expected, skip=0):
    """Skip label cells when they include numbers outside the results."""
    global total
    assert len(tabs[n]) == len(expected), (n, len(tabs[n]), len(expected))
    for raw, row in zip(tabs[n], expected):
        text = " ".join(raw.strip("|").split("|")[skip:]).replace("−", "-").replace(r"\times10^{-4}", "e-4")
        values = re.findall(r"[-+]?\d+(?:\.\d+)?(?:e-4)?", text)
        assert len(values) == len(row), (n, raw, values, row)
        for old, num in zip(values, row):
            dec = len(old.split("e")[0].partition(".")[2]) + 4 * ("e-4" in old)
            if abs(float(old) - num) > 0.500001 * 10**-dec:
                problems.append((n, raw, old, num))
            total += 1


def fit(r):
    return vals(r, "A400_free A400_free_err b_free b_free_err")


def goodness(r):
    return vals(r, "chi2_free dof_free")


bm = D["power_law_fits"][0]
main, wide = D["power_law_fits"][-2:]

# The BMWc comparator uses errors in units of its last displayed digit.
test(
    0,
    [fit(main) + goodness(main), [v * (100 if i % 2 else 1) for i, v in enumerate(fit(bm))] + goodness(bm)],
    1,
)
test(
    1,
    [
        vals(r, "m_rho L15 L25 L40 rich_25_40 fig1_eps diff_rich_vs_fig1")
        for r in s["module_0_dhlm"]["ode_checks"]
    ],
)
test(2, [vals(r, "n_grid Rc_500 Rc_1000") for r in B["quadrature_convergence"]])
test(
    3,
    [
        vals(r, "T_MeV Rc Rc_lo Rc_hi Rc14 mc_mu_MeV f_F Rc_fixed_mc127")
        for r in B["Rc_table"]
        if r["T_MeV"] <= 1000
    ],
)
test(
    4,
    [
        vals(
            r,
            "T_MeV pet_raw bmwc_raw_ib sigma_before sigma_after_ib_and_mass_no_Rc pet_aligned_2p1p1_iso bmwc_aligned_iso sigma_after",
        )
        for r in D["tension_pet_vs_bmwc_before_after"]
    ],
)
test(
    5,
    [
        [r["T_MeV"]]
        + vals(sp_raw[r["T_MeV"]], "chi14_sp_MeV chi14_sp_err_MeV")
        + vals(r, "SP_MeV SP_err_MeV BMWc_MeV BMWc_err_MeV sigma_ib_removed_only sigma")
        + ([r["sigma_vs_Petreczky_aligned"]] if r["sigma_vs_Petreczky_aligned"] is not None else [])
        for r in D["spectral_projector_vs_bmwc"]
    ],
)
test(
    6,
    [
        [r["T_MeV"]]
        + vals(r["linear_a2"], "c0 c0_err chi2")
        + vals(r["loglinear_a2"], "c0 c0_err chi2")
        + vals(r, "bmwc_iso_chi14 bmwc_iso_err tension_pub_vs_bmwc_sigma")
        for r in C["kotov_extrap_audit"].values()
    ],
)
test(
    7,
    [
        vals(
            r,
            "T_MeV n_inputs chi14_iso_MeV stat_single_MeV birge_S stat_birge_MeV syst_scale_MeV syst_charm_MeV tot_iso_MeV chi14_pure_2p1_MeV chi14_pure_2p1p1_MeV chi14_phys_IB_MeV",
        )
        for r in D["reconciled_curve"]
    ],
)
loo = {r["T_MeV"]: r["minus_BMWc"] for r in D["sensitivity_leave_one_out"]}
test(
    8,
    [
        [t, r["bmwc_weight"] * 100, r["inputs"][0]["chi14_MeV"]]
        + vals(r, "chi14_iso_MeV stat_birge_MeV")
        + (vals(loo[t], "mean err_inflated") if loo[t] else [])
        for r in D["reconciled_curve"]
        if (t := r["T_MeV"]) >= 300
    ],
)
test(
    9,
    [
        r["T_range"] + fit(r) + vals(r, "corr_A400_b chi2_free dof_free A400_b2 A400_b2_err chi2_b2 dof_b2")
        for r in [main, wide]
    ],
)
parts = main["error_components"]
order = (
    "bmwc_knots bmwc_interpolation_remainder petreczky_curve sp_and_ptbc birge_excess scale charm".split()
)
test(
    10, [vals(parts[k], "A400_err_MeV b_err") for k in order] + [vals(main, "A400_free_err b_free_err")], 1
)
tests = D["fit_covariance"]["sensitivity"]["300-600"]
test(
    11,
    [
        fit(tests[k])
        for k in "scale_charm_shared_only tabulated_BMWc_temperatures bmwc_knot_rho_0.5 bmwc_knot_rho_0.9 no_interpolation_remainder petreczky_diagonal charm_on_converted_inputs_only".split()
    ],
    1,
)
test(
    12,
    [
        vals(r, "T_MeV BMWc_iso_chi14 DIGA_2L_BN_MSbar_nf4_chi14 K_nf4 K_nf4_lat_err")
        + r["K_nf4_lam_range"]
        + [r["K_nf3_via_Rc"]]
        for r in D["diga_k_factors"]
    ],
)
if problems:
    raise AssertionError(f"Table mismatches (index, row, reported, calculated) {problems}")
print(f"All {len(tabs)} manuscript tables passed ({total} numeric entries).")
