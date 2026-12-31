#!/usr/bin/env python3
"""Deterministic self-audit verifying all headline numbers and review invariants against generated JSONs."""
import json, os, re, sys

BASE = os.path.dirname(os.path.abspath(__file__))
rs = json.load(open(os.path.join(BASE, "data", "results_summary.json")))
dr = json.load(open(os.path.join(BASE, "data", "distinguishability_results.json")))
bc = json.load(open(os.path.join(BASE, "data", "boolean_control.json")))
rj = json.load(open(os.path.join(BASE, "result.json")))

# 1. Published Scalliet T=0.095 checks
r95 = rs["published"]["indiv_raw"]["0.095"]
assert r95["n"] == 37 and abs(r95["c2"] - 0.01988) < 1e-4
assert abs(r95["rms_e10"] - 0.0185) < 2e-4 and abs(r95["rms_pl"] - 0.0890) < 2e-4
assert abs((r95["bic_e10"] - r95["bic_pl"]) - (-120.01)) < 0.05
assert abs((r95["bic_e10"] - r95["bic_pla"]) - (-13.31)) < 0.05
assert abs((r95["aicc_e10"] - r95["aicc_pla"]) - (-11.94)) < 0.05
assert abs(r95["rms_pl3"] - 0.0190) < 2e-4 and abs(r95["pl3_a"] - 1.060) < 0.01
assert abs((r95["bic_e10"] - r95["bic_pl3"]) - (-9.42)) < 0.05
assert abs(rs["published"]["robustness_T0095"]["tau_cb_shift"]["0.85"]["rms_e10"] - 0.0292) < 2e-4
inc95 = rs["published"]["robustness_T0095"]["offset_free_increments"]["step2"]
assert inc95["dw_pl"] > 1.8 and inc95["dw_epm"] > 1.7 and -3.0 < inc95["dbic_pl_minus_epm"] < -1.5
assert dr["max_closed_form_err"] < 1e-11
assert dr["max_corollary_pl3_err_rho002"] < 5e-4
assert abs(dr["D_min_5sig_pl3_nu09"]["5.0"]["0.01"] - 4.64) < 0.02
assert abs(dr["D_min_5sig_pl3_nu09"]["7.0"]["0.01"] - 6.02) < 0.02
assert abs(dr["scalliet_audit"]["0.095"]["snr_pl3_nu09"] - 6.23) < 0.05
assert abs(dr["scalliet_audit"]["0.11"]["snr_pl3_nu09"] - 1.97) < 0.05
assert abs(dr["epm_vs_pl1_linf"][0]["linf_err"] - 0.0294) < 2e-4
assert abs(dr["epm_vs_pl3"][2]["min_rms"] - 0.0050) < 2e-4

# 2. Core 12-run EPM audit invariants (Round 1 Points 1-2 & Round 2 Point 1)
aud = rs["epm"]["audit_summary"]
assert aud["n_runs"] == 12
assert aud["ell_epm_beats_pl_count"] == 12
assert aud["ell_epm_beats_pla_count"] == 10
assert sorted(x["run"] for x in aud["ell_pla_better_runs"]) == ["sca_L64_T0.040", "ten_L64_T0.040"]
assert aud["ell_pl3_beats_epm2_bic_count"] == 10
assert aud["ell_pl3_beats_epm2_aicc_count"] == 10
assert sorted(x["run"] for x in aud["ell_epm2_better_than_pl3_runs"]) == ["ten_L64_T0.014", "ten_L64_T0.022"]
assert aud["ell_pl3_beats_epm3_bic_count"] == 8
assert aud["stereo_epm_beats_pl_count"] == 12
assert aud["stereo_epm_beats_pla_count"] == 9
assert aud["stereo_pl3_beats_epm2_bic_count"] == 11
assert aud["demerged_pl3_beats_epm2_bic_count"] == 11
assert aud["lc_gav_epm_beats_pl_count"] == 12
assert aud["lc_gav_pl3_beats_epm2_bic_count"] == 11
assert aud["lc_gav_pl3_beats_epm2_aicc_count"] == 11
assert sorted(x["run"] for x in aud["lc_gav_epm2_better_than_pl3_runs"]) == ["ten_L64_T0.014"]
assert aud["lc_gav_epm3_beats_pl3_bic_count"] == 8
assert aud["linear_ols_ell_pl3_beats_epm2_count"] == 12
assert aud["linear_ols_gav_pl3_beats_epm2_count"] == 11
s17 = rs["epm"]["runs"]["sca_L64_T0.017"]["ell_raw"]
assert abs(s17["rms_pl3"] - 0.0080) < 2e-4 and abs(s17["rms_ef"] - 0.0259) < 2e-4
assert abs(s17["dbic_pl3_minus_ef"] - (-71.74)) < 0.1
assert aud["ell_exp_pl_beats_epm_count"] == 12
assert aud["ell_exp_neg_c2_count"] == 8
assert abs(aud["ell_exp_nu_range"][1] - 1.812) < 0.01
assert 3.10 <= aud["dln_gav_dln_ell_range_all12"][0] <= 3.15
assert 4.00 <= aud["dln_gav_dln_ell_range_all12"][1] <= 4.10
assert 0.0025 <= aud["pl3_corollary_min_rms_range_ell"][0] <= 0.0030
assert 0.0140 <= aud["pl3_corollary_min_rms_range_ell"][1] <= 0.0155
assert 0.0150 <= aud["pl3_corollary_min_rms_range_gav"][0] <= 0.0165
assert 0.0575 <= aud["pl3_corollary_min_rms_range_gav"][1] <= 0.0595
er = rs["epm"]["extended_offset_robustness"]
assert er["ell_pooled"]["k2_prewindow_a0_pl_beats_epm2"] == 7
assert er["lc_gav"]["k2_prewindow_a0_pl_beats_epm2"] == 8
assert er["ell_pooled"]["subsampled_every3_pl3_beats_epm2_bic"] == 9
assert er["ell_pooled"]["neff_adjusted_pl3_beats_epm2_bic"] == 10
assert er["lc_gav"]["subsampled_every3_pl3_beats_epm2_bic"] == 11
assert er["lc_gav"]["neff_adjusted_pl3_beats_epm2_bic"] == 10
assert er["ell_pooled"]["ultradilute_phi0001_pl3_beats_epm2_bic"] == 8
assert er["lc_gav"]["ultradilute_phi0001_pl3_beats_epm2_bic"] == 10
assert er["ell_pooled"]["oos_bwd_pl3_beats_epm2"] == 10 and er["ell_pooled"]["oos_fwd_pl3_beats_epm2"] == 3
assert er["lc_gav"]["oos_bwd_pl3_beats_epm2"] == 9 and er["lc_gav"]["oos_fwd_pl3_beats_epm2"] == 4
assert er["ell_pooled"]["offset_free_increments"]["step2_pl_beats_epm"] == 8
assert er["lc_gav"]["offset_free_increments"]["step2_pl_beats_epm"] == 4
assert er["ell_pooled"]["offset_free_increments"]["step2_median_dw_pl"] > 1.7
assert er["lc_gav"]["offset_free_increments"]["step2_median_dw_epm"] > 1.9
jm = rs["epm"]["joint_multiT"]
assert jm["ten"]["ell_pooled"]["pl3_shared_b"]["bic"] < jm["ten"]["ell_pooled"]["epm2_free_nu"]["bic"] - 80.0
assert jm["ten"]["lc_gav"]["pl3_shared_b"]["bic"] < jm["ten"]["lc_gav"]["epm2_free_nu"]["bic"] - 40.0
assert jm["sca"]["ell_pooled"]["pl3_shared_b"]["bic"] < jm["sca"]["ell_pooled"]["epm2_free_nu"]["bic"] - 100.0
assert jm["sca"]["lc_gav"]["epm3_shared_nu"]["bic"] < jm["sca"]["lc_gav"]["pl3_shared_b"]["bic"] - 50.0

# 3. Cluster-size exponent sensitivity & model selection (Round 1 Point 3)
s6_17 = rs["epm"]["runs"]["ten_L64_T0.017"]["cluster_tau_sensitivity"]["pooled"]["by_smin"]["6"]
s6_14 = rs["epm"]["runs"]["ten_L64_T0.014"]["cluster_tau_sensitivity"]["pooled"]["by_smin"]["6"]
assert 1.70 <= s6_17["tau_zeta_mle"] <= 1.85 and 1.40 <= s6_17["tau_pl_exp"] <= 1.55
assert 1.75 <= s6_14["tau_zeta_mle"] <= 1.90 and 1.60 <= s6_14["tau_pl_exp"] <= 1.75
for k in ("ten_L64_T0.017", "ten_L64_T0.014", "sca_L64_T0.017"):
    ms = rs["epm"]["cluster_dist_model_selection"][k]["s>=2"]
    assert ms["BrokenPL_exp"]["dbic_vs_best"] == 0.0 and ms["PL"]["dbic_vs_best"] > 10.0

# 4. Supplementary L=64, 128 diagnostics (including PL3 vs EPM2 checks)
assert set(rs["epm_diag"].keys()) == {"diag_L64_T0.017", "diag_L128_T0.022", "diag_L128_T0.017"}
diag_ell_pl3_wins = 0
diag_gav_pl3_wins = 0
for k, d in rs["epm_diag"].items():
    el, gv, ep = d["fits"]["ell_pooled"], d["fits"]["lc_gav"], d["fits"]["ell_exp_pool"]
    assert el["rms_ef"] < el["rms_pla"] < el["rms_pl"]
    assert gv["rms_ef"] < gv["rms_pl"]
    if el["bic_pl3"] < el["bic_ef"]:
        diag_ell_pl3_wins += 1
    if gv["bic_pl3"] < gv["bic_ef"]:
        diag_gav_pl3_wins += 1
    assert 0.40 <= ep["nu_epm"] <= 0.55
    assert 1.03 <= d["avalanche_fragmentation"]["single_cascade_stereo_4AP"] <= 1.05
assert diag_ell_pl3_wins == 3 and diag_gav_pl3_wins == 2
pctrl = rs["epm_diag"]["diag_L128_T0.017"]["dilute_dist_model_selection"]["pure_invlog_stereology_control"]
assert pctrl["ell_fit"]["dbic_pl3_minus_ef"] < -30.0 and pctrl["ell_fit"]["rms_epm3"] < 0.002
assert pctrl["lc_gav_fit"]["dbic_pl3_minus_ef"] > 20.0

# 5. Deliverable files, clean directory, and formatting present
assert not os.path.exists(os.path.join(BASE, "result_draft.json")), "Stale result_draft.json must be removed"
for rel in ("solution.md", "result.json", "ISSUE.md", "RESPONSE.md",
            "figures/fig1_scalliet_reanalysis.png", "figures/fig2_scaling_and_bounds.png",
            "figures/fig3_epm_stereology.png", "figures/fig4_md2d_multigrid.png",
            "figures/fig5_epm_diagnostics.png"):
    assert os.path.isfile(os.path.join(BASE, rel)), f"Missing {rel}"
assert rj["verdict"] == "partial"
resp_words = len(open(os.path.join(BASE, "RESPONSE.md")).read().split())
assert resp_words <= 600, f"RESPONSE.md too long: {resp_words} words"
issue_txt = open(os.path.join(BASE, "ISSUE.md")).read()
assert issue_txt.startswith("# [PC-3924] ")
for sec in ("### Problem", "### Which open part does this address?", "### Earlier submissions this builds on",
            "### Result", "### Claim", "### Checker verdict", "### Materials", "### Sources used"):
    assert sec in issue_txt, f"Missing section {sec} in ISSUE.md"
print("verify_claims.py: ALL INVARIANTS PASSED.")
