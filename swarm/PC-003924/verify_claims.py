#!/usr/bin/env python3
"""Deterministic self-audit verifying all headline numbers and review invariants against generated JSONs."""
import json, os, sys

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
assert abs(rs["published"]["robustness_T0095"]["tau_cb_shift"]["0.85"]["rms_e10"] - 0.0292) < 2e-4
assert dr["max_closed_form_err"] < 1e-11
assert abs(dr["epm_vs_pl1_linf"][0]["linf_err"] - 0.0294) < 2e-4

# 2. Core 12-run EPM audit invariants (Reviewer Points 1 & 2)
aud = rs["epm"]["audit_summary"]
assert aud["n_runs"] == 12
assert aud["ell_epm_beats_pl_count"] == 12
assert aud["ell_epm_beats_pla_count"] == 10
assert sorted(x["run"] for x in aud["ell_pla_better_runs"]) == ["sca_L64_T0.040", "ten_L64_T0.040"]
assert aud["stereo_epm_beats_pl_count"] == 12
assert aud["stereo_epm_beats_pla_count"] == 9
assert aud["lc_gav_epm_beats_pl_count"] == 12
assert aud["ell_exp_pl_beats_epm_count"] == 12
assert aud["ell_exp_neg_c2_count"] == 8
assert abs(aud["ell_exp_nu_range"][1] - 1.812) < 0.01

# 3. Cluster-size exponent sensitivity & model selection (Reviewer Point 3)
s6_17 = rs["epm"]["runs"]["ten_L64_T0.017"]["cluster_tau_sensitivity"]["pooled"]["by_smin"]["6"]
s6_14 = rs["epm"]["runs"]["ten_L64_T0.014"]["cluster_tau_sensitivity"]["pooled"]["by_smin"]["6"]
assert 1.70 <= s6_17["tau_zeta_mle"] <= 1.85 and 1.40 <= s6_17["tau_pl_exp"] <= 1.55
assert 1.75 <= s6_14["tau_zeta_mle"] <= 1.90 and 1.60 <= s6_14["tau_pl_exp"] <= 1.75
for k in ("ten_L64_T0.017", "ten_L64_T0.014", "sca_L64_T0.017"):
    ms = rs["epm"]["cluster_dist_model_selection"][k]["s>=2"]
    assert ms["BrokenPL_exp"]["dbic_vs_best"] == 0.0 and ms["PL"]["dbic_vs_best"] > 10.0

# 4. Supplementary L=64, 128 diagnostics
assert set(rs["epm_diag"].keys()) == {"diag_L64_T0.017", "diag_L128_T0.022", "diag_L128_T0.017"}
for k, d in rs["epm_diag"].items():
    el, gv, ep = d["fits"]["ell_pooled"], d["fits"]["lc_gav"], d["fits"]["ell_exp_pool"]
    assert el["rms_ef"] < el["rms_pla"] < el["rms_pl"]
    assert gv["rms_ef"] < gv["rms_pl"]
    assert 0.40 <= ep["nu_epm"] <= 0.55

# 5. Deliverable files & figures present
for rel in ("solution.md", "result.json", "ISSUE.md", "RESPONSE.md",
            "figures/fig1_scalliet_reanalysis.png", "figures/fig2_scaling_and_bounds.png",
            "figures/fig3_epm_stereology.png", "figures/fig4_md2d_multigrid.png",
            "figures/fig5_epm_diagnostics.png"):
    assert os.path.isfile(os.path.join(BASE, rel)), f"Missing {rel}"
assert rj["verdict"] == "partial"
assert len(open(os.path.join(BASE, "RESPONSE.md")).read().split()) <= 600
print("verify_claims.py: ALL INVARIANTS PASSED.")
