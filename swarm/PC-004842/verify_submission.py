#!/usr/bin/env python3
"""
Fast (<1 s) standalone verification and consistency audit for the PC-004842
submission package.

Checks:
  1. Analytical non-unit-metric 2nd-order ODE convergence, real CHEASE ITER
     geometry torque conservation (NBI-only & NBI + residual stress), and exact
     physical invariances via iter_rotation_solver.verify_solver().
  2. Complete JSON integrity of data/rotation_results.json (zero NaN/Inf,
     100% convergence across all entries, residual <= tol for every entry,
     real-geometry torque conservation bounds across all N>=256 self-consistent runs,
     and cold- vs hot-start uniqueness across nonlinear feedback checks).
  3. Deliverable completeness, absence of stale files/claims (draft_result.json,
     superseded 17.87/9.75/Sec. 8/reconcil wording), and RESPONSE.md constraints.
"""
from __future__ import annotations
import json
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from iter_rotation_solver import (
    verify_solver, bosch_hale_dt, alpha_heating_split, nbi_torque_kinematic_Nm,
    compute_omega_dia_pol, softplus, B0_ITER,
)


def _check_no_nan_inf(obj, path="root"):
    if isinstance(obj, float):
        if math.isnan(obj) or math.isinf(obj):
            raise AssertionError(f"Non-finite float at {path}: {obj}")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            _check_no_nan_inf(v, f"{path}.{k}")
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            _check_no_nan_inf(v, f"{path}[{i}]")


def _walk_dicts(obj, path="root"):
    if isinstance(obj, dict):
        yield path, obj
        for k, v in obj.items():
            yield from _walk_dicts(v, f"{path}.{k}")
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            yield from _walk_dicts(v, f"{path}[{i}]")


def main():
    # 1. Analytical & real-geometry solver verification
    ver = verify_solver()
    assert min(ver["fvm_orders"]) >= 1.99, f"FVM orders too low: {ver['fvm_orders']}"
    assert min(ver["if_orders"]) >= 1.98, f"IF orders too low: {ver['if_orders']}"
    rgt = ver["real_geometry_torque_check"]
    nbi_map = {x["N_rho"]: x for x in rgt["nbi_only_33Nm"]}
    res_map = {x["N_rho"]: x for x in rgt["nbi_33Nm_res_m45Nm"]}
    assert nbi_map[256]["T_rho085_rel"] < 1e-4
    assert nbi_map[512]["T_rho085_rel"] < 5e-5
    assert res_map[256]["T_rho085_rel"] < 1e-4
    assert res_map[512]["T_rho085_rel"] < 5e-5
    inv = ver["physical_invariances"]
    assert inv["superposition_rel"] < 1e-13
    assert inv["zero_torque_Pr_invariance_rel"] < 1e-13
    assert inv["pure_nbi_inv_Pr_scaling_rel"] < 1e-13
    assert inv["zero_source_zero_bc_norm"] < 1e-13

    # 1b. Independent physics-submodel unit tests
    # Bosch & Hale (1992) Table VIII reference D-T reactivities [m^3/s]
    bh_ref = [(1.0, 6.857e-27), (5.0, 1.366e-23), (10.0, 1.136e-22),
              (15.0, 2.740e-22), (20.0, 4.330e-22), (50.0, 8.649e-22)]
    for T_ref, sv_ref in bh_ref:
        sv_calc = float(bosch_hale_dt(T_ref))
        assert abs(sv_calc - sv_ref) / sv_ref < 2e-3, f"Bosch-Hale mismatch at {T_ref} keV: {sv_calc} vs {sv_ref}"
    # Stix alpha heating partition identity & monotonicity
    fi_prev = 0.0
    for Te_v in [5.0, 10.0, 20.0, 30.0]:
        fi, fe = alpha_heating_split(Te_v, 1.0e20)
        assert abs((fi + fe) - 1.0) < 1e-14 and fi > fi_prev
        fi_prev = fi
    # Exact NBI kinematics (33 MW / 1 MeV D / R_tan = 5.3 m)
    assert abs(nbi_torque_kinematic_Nm(33.0, 1.0, 5.3) - 35.866517) < 1e-4
    # Exact cylindrical limit of compute_omega_dia_pol: kappa=1, linear Ti(rho) => (1-k_neo)*1e3*dTi/(a^2*rho*B0/q)
    import numpy as np
    rho_c = np.linspace(0.05, 0.85, 81)
    a_c = 2.0; q_c = 1.5; slope_T = -10.0
    g_cyl = dict(rho=rho_c, kap=np.ones_like(rho_c), a_max=a_c, q_full=np.full_like(rho_c, q_c),
                 q_flat=np.full_like(rho_c, q_c), f_DT=np.ones_like(rho_c))
    Ti_c = 20.0 + slope_T * rho_c
    ne_c = np.full_like(rho_c, 1.0e20)
    om_c = compute_omega_dia_pol(g_cyl, Ti_c, ne_c, k_neo=1.17)
    om_exact = 1.0e3 * (1.0 - 1.17) * slope_T / ((a_c**2) * rho_c * B0_ITER / q_c)
    assert float(np.max(np.abs(om_c[5:-5] - om_exact[5:-5]) / np.abs(om_exact[5:-5]))) < 1e-12
    # Quench parity smoothness at omega_E = 0: quadratic quench has O(eps) one-sided slope vs O(1) cusp for linear Waltz
    g0, wq0, fl0, eps0 = 0.17, 0.15, 0.20, 1e-6
    f0_lin = fl0 + (1.0 - fl0) * (softplus(g0, wq0 * g0) / g0)
    s_lin = ((fl0 + (1.0 - fl0) * (softplus(g0 - eps0, wq0 * g0) / g0)) / f0_lin - 1.0) / eps0
    s_lor = ((fl0 + (1.0 - fl0) / (1.0 + (eps0 / g0) ** 2)) - 1.0) / eps0
    s_cut = ((fl0 + (1.0 - fl0) * (softplus(1.0 - (eps0 / g0) ** 2, wq0) / softplus(1.0, wq0))) - 1.0) / eps0
    assert abs(s_lin) > 4.0 and abs(s_lor) < 1e-4 and abs(s_cut) < 1e-4

    # 2. JSON integrity, convergence, residuals, torque conservation
    res_path = os.path.join(HERE, "data", "rotation_results.json")
    data = json.load(open(res_path))
    _check_no_nan_inf(data)

    conv_entries = []
    sc_t85 = []
    all_t85 = []
    sc_tedge = []
    for path, d in _walk_dicts(data):
        if "converged" in d:
            conv_entries.append((path, d))
            assert d["converged"] is True, f"Unconverged entry at {path}"
            if "final_resid" in d:
                tol_expected = float(d.get("tol", 1e-10))
                assert d["final_resid"] <= tol_expected * 1.01, (
                    f"Residual {d['final_resid']} > tol {tol_expected} at {path}"
                )
        for tk in ("torque_rho085_rel", "nom_torque_rho085_rel", "Op4_torque_rho085_rel"):
            if d.get(tk) is not None:
                n_rho = d.get("N_rho", 256)
                if n_rho >= 256:
                    all_t85.append((f"{path}.{tk}", float(d[tk])))
                    if tk == "torque_rho085_rel" and "converged" in d:
                        sc_t85.append((path, float(d[tk])))
        if d.get("torque_edge_rel") is not None:
            n_rho = d.get("N_rho", 256)
            if n_rho >= 256:
                sc_tedge.append((path, float(d["torque_edge_rel"])))

    n_conv = len(conv_entries)
    t85_vals = sorted(v for _, v in sc_t85)
    all_t85_vals = sorted(v for _, v in all_t85)
    tedge_vals = sorted(v for _, v in sc_tedge)
    assert n_conv == 297, f"Expected 297 converged entries, got {n_conv}"
    assert max(t85_vals) < 2.5e-4, f"Max standard N>=256 rho=0.85 torque error too high: {max(t85_vals)}"
    assert max(all_t85_vals) < 6e-4, f"Max overall rho=0.85 torque error too high: {max(all_t85_vals)}"
    assert max(tedge_vals) < 1e-4, f"Max edge torque error too high: {max(tedge_vals)}"

    # Check cold vs hot uniqueness across coupled cross-checks & Pr(gE) feedback runs
    for cc in data["robustness_checks"]["coupled_if_vs_fvm_and_uniqueness"]:
        assert cc["cold_converged"] and cc["hot_converged"] and cc["fvm_converged"]
        assert cc["cold_vs_hot_Omega_L2_rel"] < 1e-9
    ext = data["extended_physics_checks"]
    for fb in ext["chrystal_sat1_pedestal_amp_and_Pr_feedback"]["feedback_runs"]:
        assert fb["converged"] is True
        assert fb["Op0_cold_vs_hot_Omega_L2_rel"] < 1e-8
        assert fb["Op4_cold_vs_hot_Omega_L2_rel"] < 1e-8
    # Check required extended sections exist
    for k_ext in ["radial_force_balance_Er_check", "nbi_deposition_and_dilution_bounds",
                  "chrystal_sat1_pedestal_amp_and_Pr_feedback"]:
        assert k_ext in ext and len(ext[k_ext]) > 0

    # 3. Deliverable completeness & hygiene checks
    required_files = [
        "solution.md", "result.json", "README.md", "ISSUE.md", "RESPONSE.md",
        "iter_rotation_solver.py", "run_experiments.py", "make_figures.py",
        "data/iter_2511_03336.npz", "data/published_benchmarks.json", "data/rotation_results.json",
        "figures/fig1_reconciliation.png", "figures/fig2_pr_cp_and_hollowing.png",
        "figures/fig3_profiles_and_convergence.png", "figures/fig4_chrystal2020_comparison.png",
        "figures/fig5_quench_law_and_particle_checks.png",
    ]
    for rf in required_files:
        fp = os.path.join(HERE, rf)
        assert os.path.isfile(fp) and os.path.getsize(fp) > 0, f"Missing or empty: {rf}"
    assert not os.path.exists(os.path.join(HERE, "draft_result.json")), "Stale draft_result.json present"

    # Check result.json schema
    rj = json.load(open(os.path.join(HERE, "result.json")))
    assert rj["verdict"] == "partial"
    assert all(k in rj for k in ["verdict", "claim", "still_open", "closest_prior_result", "searches", "verification", "weakest_step"])

    # Check stale strings across docs (allow preserved filename fig1_reconciliation.png;
    # RESPONSE.md may cite removed superseded values when directly answering review points)
    for doc in ["solution.md", "result.json", "README.md", "ISSUE.md", "RESPONSE.md"]:
        txt = open(os.path.join(HERE, doc)).read()
        for bad in ["17.87", "9.75%", "Sec. 8", "Section 8"]:
            if doc == "RESPONSE.md" and bad in ("17.87", "9.75%", "Sec. 8"):
                continue
            assert bad not in txt, f"Stale string {bad!r} found in {doc}"
        txt_no_fn = txt.replace("fig1_reconciliation.png", "")
        if doc != "RESPONSE.md":
            assert not re.search(r"\breconcil", txt_no_fn, re.IGNORECASE), (
                f"Found 'reconcil*' claim wording in {doc}"
            )

    # Check RESPONSE.md format & word count
    resp = open(os.path.join(HERE, "RESPONSE.md")).read()
    resp_words = len(resp.split())
    assert resp_words <= 600, f"RESPONSE.md has {resp_words} words (>600)"
    for forbidden in ["<path>", ".tmp/", "Antigravity", "Gemini", "Claude"]:
        assert forbidden not in resp, f"Forbidden token {forbidden!r} in RESPONSE.md"

    # Check ISSUE.md sections
    issue_txt = open(os.path.join(HERE, "ISSUE.md")).read()
    assert issue_txt.startswith("# ")
    for hdr in ["### Problem", "### Which open part does this address?", "### Earlier submissions this builds on",
                "### Result", "### Claim", "### Checker verdict", "### Materials", "### Sources used", "### Notes"]:
        assert hdr in issue_txt, f"Missing header {hdr!r} in ISSUE.md"

    # 4. Programmatic document-to-JSON transcription cross-audit
    pub = json.load(open(os.path.join(HERE, "data", "published_benchmarks.json")))
    nom = data["representative_profiles"]["sc_nom_Pr1_Cp2"]
    r0 = data["representative_profiles"]["zero"]
    nom_dp = 100.0 * (nom["P_fus_MW"] / r0["P_fus_MW"] - 1.0)
    ch_sc_nom = [x for x in data["chrystal_2020_comparison"]["self_consistent_runs"] if x["label"] == "nom_Op4_g0.17_aE1.0"][0]
    ch_cool_nom = [x for x in data["chrystal_2020_comparison"]["cool_pedestal_bc_runs"] if x["label"] == "coolBC_Pr1_Cp2_Op4"][0]
    dom_map = {x["mode"]: x["dPfus_vs_zero_pct"] for x in data["chrystal_2020_comparison"]["domain_shear_split_g0p17"]}
    ql_map = {x["label"]: x for x in ext["quench_law_and_2511_calibration"]}
    f12_05 = ext["fig12_nonlinear_spectrum_audit"]["rho_0p5"]
    f12_wg = ext["fig12_nonlinear_spectrum_audit"]["rho_0p5_flux_weighted_gamma"]
    nbi_map_b = {x["label"]: x for x in ext["nbi_deposition_and_dilution_bounds"]}
    er_map = {x["label"]: x for x in ext["radial_force_balance_Er_check"]}
    ad_map = {x["label"]: x for x in ext["radial_pr_cp_zimmermann2023_ad0489"]}
    p2512 = pub["arXiv_2512_23682"]["vector_measured"]["P_sep_rho1_MW"]
    p2512_gain = 100.0 * (p2512["30_krad"] / p2512["0_krad"] - 1.0)

    sol_txt = open(os.path.join(HERE, "solution.md")).read()
    rj_txt = open(os.path.join(HERE, "result.json")).read()
    iss_txt = open(os.path.join(HERE, "ISSUE.md")).read()
    resp_txt = open(os.path.join(HERE, "RESPONSE.md")).read()

    # Verify exact rounded headline tokens appear consistently in documents
    doc_checks = [
        (sol_txt, [
            f"{nom['Omega0_krad']:.2f}", f"{nom['P_fus_MW']:.1f}", f"+{nom_dp:.2f}%",
            f"{ch_sc_nom['Omega0_krad']:.2f}", f"{ch_sc_nom['Omega_rho05_krad']:.2f}",
            f"+{ch_sc_nom['dPfus_vs_zero_pct']:.2f}%", f"+{ch_cool_nom['dPfus_vs_zero_pct']:.2f}%",
            f"+{dom_map['chrystal_sat0']:.2f}%", f"+{dom_map['chrystal_sat1']:.2f}%",
            f"{f12_05['Qi_ions']['frac_ky_le_0p152_pct']:.1f}%",
            f"{f12_wg['Qi_mean_gamma_ES']:.3f}", f"{f12_wg['Qi_mean_gamma_EM']:.3f}",
            f"+{ql_map['lorentz_quad_aE1.0']['sc_nom_dPfus_pct']:.2f}%",
            f"+{ql_map['linear_aE0.30_2511cal']['sc_nom_dPfus_pct']:.2f}%",
            f"{nbi_map_b['point_axis_upper_bound']['Op4_Omega_rho05_krad']:.2f}",
            f"{nbi_map_b['point_axis_upper_bound']['Op4_gE_rho05']:.4f}",
            f"+{nbi_map_b['point_axis_upper_bound']['Op4_dPfus_vs_zero_pct']:.2f}%",
            f"+{er_map['rot_plus_banana_neo_k1p17']['nom_dPfus_vs_own_zero_pct']:.2f}%",
            f"+{er_map['rot_plus_pure_dia_k0']['nom_dPfus_vs_own_zero_pct']:.2f}%",
            f"{ad_map['radial_Pr_Cp_RLn_nom']['Omega0_krad']:.2f}",
            f"+{p2512_gain:.1f}%", f"{n_conv}/{n_conv}",
        ]),
        (iss_txt, [
            f"{nom['Omega0_krad']:.2f}", f"{nom['P_fus_MW']:.1f}", f"{nom_dp:.2f}%",
            f"{ch_sc_nom['Omega0_krad']:.2f}", f"{ch_sc_nom['Omega_rho05_krad']:.2f}",
            f"+{ch_sc_nom['dPfus_vs_zero_pct']:.2f}%", f"+{ch_cool_nom['dPfus_vs_zero_pct']:.2f}%",
            f"{f12_05['Qi_ions']['frac_ky_le_0p152_pct']:.1f}%", f"{n_conv}/{n_conv}",
        ]),
        (resp_txt, [
            f"{ch_sc_nom['Omega0_krad']:.2f}", f"{ch_sc_nom['Omega_rho05_krad']:.2f}",
            f"+{ch_sc_nom['dPfus_vs_zero_pct']:.2f}%", f"+{ch_cool_nom['dPfus_vs_zero_pct']:.2f}%",
            f"{nbi_map_b['point_axis_upper_bound']['Op4_Omega_rho05_krad']:.2f}",
            f"{f12_wg['Qi_mean_gamma_ES']:.3f}", f"{f12_wg['Qi_mean_gamma_EM']:.3f}",
            f"{n_conv}/{n_conv}",
        ]),
        (rj_txt, [
            f"{nom['Omega0_krad']:.2f}", f"{nom['P_fus_MW']:.1f}", f"+{nom_dp:.2f}%",
            f"{ch_sc_nom['Omega0_krad']:.2f}", f"+{ch_sc_nom['dPfus_vs_zero_pct']:.2f}%",
            f"{nbi_map_b['point_axis_upper_bound']['Op4_Omega_rho05_krad']:.2f}",
            f"{n_conv}/{n_conv}",
        ]),
    ]
    n_tok_checked = 0
    for txt_doc, toks in doc_checks:
        for tok in toks:
            assert tok in txt_doc, f"Transcription mismatch: expected token {tok!r} missing from document"
            n_tok_checked += 1

    # Print crisp audit summary
    med_t85 = t85_vals[len(t85_vals) // 2]
    print(f"PASS: verify_submission.py")
    print(f"  Solver analytical orders : FVM={ver['fvm_orders']} | IF={[round(x,3) for x in ver['if_orders']]}")
    print(f"  Physics submodel tests   : Bosch-Hale(6 pts), Stix partition, NBI kinematics, cyl E_r, quench parity OK")
    print(f"  JSON converged entries   : {n_conv}/{n_conv} (100%, zero NaN/Inf, all resid <= tol)")
    print(f"  N>=256 SC torque errors  : count={len(sc_t85)} | rho=0.85 median={med_t85:.2e}, max={max(t85_vals):.2e} | edge max={max(tedge_vals):.2e}")
    print(f"  Doc-to-JSON cross-audit  : {n_tok_checked}/{n_tok_checked} headline numerical tokens matched exactly")
    print(f"  Nominal SC baseline      : Om0={nom['Omega0_krad']:.2f} krad/s, gE(0.5)={nom['gE_rho05']:.4f}, Pfus={nom['P_fus_MW']:.1f} MW")
    print(f"  RESPONSE.md word count   : {resp_words} words (<=600 limit)")


if __name__ == "__main__":
    main()
