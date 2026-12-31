"""Fast standalone verification script for the PC-006998 revised submission (~5 s).

Checks:
  1. results_summary.json integrity (0 NaN/Inf) and result.json validity.
  2. cosmology_and_theory.percus_yevick_g(x, eta) vs. exact closed-form
     Wertheim (1963) / Smith & Henderson (1970) solution for 1 <= x <= 2.
  3. Exact Matérn Type-II (deepest-first greedy thinning) g_MII(x) for both
     uncorrelated Poisson and Kac-Rice-depleted overlap vs. equilibrium g_PY.
  4. Default Case A v_vg_r void-center velocity pull, scale_velocity_amplitude,
     and Exp 0 cross-Kaiser analytic limit verification.
  5. Independent spline re-evaluation of saved Exp 3 chi^2 surfaces & p-values.
  6. Markdown link, table column, word-count, stale-number, and text-to-JSON
     consistency checks across solution.md, README.md, ISSUE.md, RESPONSE.md.
"""

from __future__ import annotations

import json
import math
import os
import re
import sys

import numpy as np
from scipy import stats as sp_stats
from scipy.interpolate import RectBivariateSpline

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)

import cosmology_and_theory as ct
import kac_rice as kr
import run_experiments as rexp


def wertheim_exact_g_1to2(x_arr: np.ndarray, eta: float) -> np.ndarray:
    """Exact closed-form Wertheim (1963) / Smith & Henderson (1970) g_PY(x; eta) on 1 <= x <= 2."""
    c3 = (1.0 - eta) ** 2
    c2 = 6.0 * eta * (1.0 - eta)
    c1 = 18.0 * eta ** 2
    c0 = -12.0 * eta * (1.0 + 2.0 * eta)
    roots = np.roots([c3, c2, c1, c0])
    out = np.zeros_like(x_arr, dtype=float)
    for r in roots:
        L_r = 12.0 * eta * ((1.0 + 0.5 * eta) * r + (1.0 + 2.0 * eta))
        Sp_r = 3.0 * c3 * r ** 2 + 2.0 * c2 * r + c1
        out += np.real((r * L_r / (12.0 * eta * Sp_r)) * np.exp(r * (x_arr - 1.0)))
    return out / x_arr


def g_matern_II(x_arr: np.ndarray, lam_v_ex: float) -> np.ndarray:
    """Exact Matérn Type-II (deepest-first greedy thinning) radial distribution function."""
    x_arr = np.asarray(x_arr, dtype=float)
    out = np.ones_like(x_arr, dtype=float)
    mask = (x_arr >= 1.0) & (x_arr < 2.0)
    xm = x_arr[mask]
    f_int = 1.0 - 0.75 * xm + (xm ** 3) / 16.0
    c_u = lam_v_ex * (2.0 - f_int)
    p1 = (1.0 - np.exp(-lam_v_ex)) / lam_v_ex
    pu = (1.0 - np.exp(-c_u)) / c_u
    out[mask] = 2.0 * (p1 - pu) / (lam_v_ex * (1.0 - f_int) * p1 ** 2)
    out[x_arr < 1.0] = 0.0
    return out


def main() -> None:
    # 1. JSON finiteness
    res = json.load(open(os.path.join(SCRIPT_DIR, "results_summary.json")))
    resj = json.load(open(os.path.join(SCRIPT_DIR, "result.json")))
    assert isinstance(resj, dict) and resj.get("verdict") == "partial"

    def _check_finite(obj, path=""):
        if isinstance(obj, float):
            assert math.isfinite(obj), f"Non-finite at {path}"
        elif isinstance(obj, dict):
            for k, v in obj.items():
                _check_finite(v, f"{path}.{k}")
        elif isinstance(obj, list):
            for i, v in enumerate(obj):
                _check_finite(v, f"{path}[{i}]")

    _check_finite(res)
    print("[1/6] JSON validity & finiteness: PASS (0 NaN/Inf)")

    # 2. Wertheim exact closed-form check on [1, 2]
    xs = np.linspace(1.0, 2.0, 21)
    for eta in (0.01779, 0.02901, 0.15):
        err = float(np.max(np.abs(ct.percus_yevick_g(xs, eta) - wertheim_exact_g_1to2(xs, eta))))
        assert err < 1e-5, f"Wertheim check failed for eta={eta}: {err}"
    err_fid = float(np.max(np.abs(ct.percus_yevick_g(xs, 0.01779) - wertheim_exact_g_1to2(xs, 0.01779))))
    print(f"[2/6] Wertheim exact PY check (x in [1,2]): PASS (max diff {err_fid:.2e} at fiducial eta)")

    # 3. Matérn Type-II vs. equilibrium PY for fiducial Case A Kac-Rice voids
    cosmo = ct.FlatLCDM(**rexp.FID_COSMO_CFG)
    m = ct.UnifiedVoidModel(cosmo, z=rexp.Z_OUT, **rexp.FID_FINDER, b_g=1.0, use_py=True)
    pred = kr.KacRiceVoidPredictor(m, m_mc=rexp.M_MC_PROD, n_mu_k=20, n_k=260, b_each=0.9)
    lam_v = m.n_raw * (4.0 / 3.0) * np.pi * (m.R_ex ** 3)
    r_in = np.linspace(0.5, m.R_ex, 200)
    mean_1pxi_in = float(3.0 * np.trapezoid(r_in ** 2 * (1.0 + pred.xi_vv_pk_iso(r_in)), r_in) / (m.R_ex ** 3))
    lam_v_kr = lam_v * mean_1pxi_in
    g_py_1 = float(wertheim_exact_g_1to2(np.array([1.0]), m.eta_ex)[0])
    g_m2_1 = float(g_matern_II(np.array([1.0]), lam_v)[0])
    g_m2_kr_1 = float(g_matern_II(np.array([1.0]), lam_v_kr)[0])
    print(
        f"[3/6] Greedy-thinning contact check: g_PY(1+)={g_py_1:.4f}, "
        f"g_MII_Poisson(1+)={g_m2_1:.4f}, g_MII_KRdepl(1+)={g_m2_kr_1:.4f} "
        f"(mean 1+xi_pk inside R_ex={mean_1pxi_in:.4f})"
    )

    # 4. Default Case A v_vg_r void-center velocity pull & scaling check
    r_chk = np.array([32.5, 37.5, 42.5])
    v_def = m.v_vg_r(r_chk)
    v_np = m.v_vg_r(r_chk, include_void_pull=False)
    e1 = res["exp1_fiducial_24box"]
    pm_v = np.array([e1["measured_mean"]["v_vg"][i] for i in (6, 7, 8)])
    assert np.all(np.abs((v_def - pm_v) / pm_v) < 0.04), f"Default v_vg_r mismatch vs PM: {v_def} vs {pm_v}"
    assert np.all((v_np - pm_v) / pm_v > 0.25), f"Unexpected nopull v_vg_r: {v_np} vs {pm_v}"
    m_sc = ct.UnifiedVoidModel(cosmo, z=rexp.Z_OUT, **rexp.FID_FINDER, b_g=1.0)
    m_sc.scale_velocity_amplitude(1.5 * m.f)
    assert np.allclose(m_sc.v_vg_r(r_chk), 1.5 * v_def, rtol=1e-12)
    vgk = res["exp0_limits_convergence"]["analytic_limits"]["vg_kaiser_limit"]
    assert vgk["bg1_s100_xi0_rel"] < 0.01 and vgk["bg1965_s100_xi2_rel"] < 0.02
    print(
        f"[4/6] Default v_vg_r void-center pull & cross-Kaiser check: PASS "
        f"(r=32.5/37.5/42.5: th={np.round(v_def, 3)} vs PM={np.round(pm_v, 3)})"
    )

    # 5. Independent re-evaluation of saved Exp 3 chi2 surfaces
    for row in res["exp3_parameter_recovery"]["fits"]:
        if "surface" not in row:
            continue
        fg = np.array(row["surface"]["fg"])
        eg = np.array(row["surface"]["eg"])
        c2 = np.array(row["surface"]["chi2"])
        sp = RectBivariateSpline(fg, eg, c2)
        ff = np.linspace(fg[0], fg[-1], 241)
        ee = np.linspace(eg[0], eg[-1], 241)
        c2f = sp(ff, ee)
        bi, bj = np.unravel_index(np.argmin(c2f), c2f.shape)
        c2m = float(c2f[bi, bj])
        pv = float(sp_stats.chi2.sf(c2m, row["dof"]))
        assert abs(round(c2m, 2) - row["chi2_min"]) <= 0.01, f"{row['label']}: {c2m} vs {row['chi2_min']}"
        assert abs(round(float(ff[bi]), 4) - row["f_best"]) <= 1e-4, f"{row['label']}: {ff[bi]} vs {row['f_best']}"
        assert abs(round(float(ee[bj]), 5) - row["eps_best"]) <= 1e-5, f"{row['label']}: {ee[bj]} vs {row['eps_best']}"
        assert abs(pv - row["p_value"]) / max(pv, 1e-30) < 0.02, f"{row['label']}: {pv} vs {row['p_value']}"
    print("[5/6] Exp 3 saved chi2 surfaces & p-values: PASS")

    # 6. Markdown file:// link, table column, word-count, stale-number, and text-to-JSON consistency checks
    sol = open(os.path.join(SCRIPT_DIR, "solution.md")).read()
    rmd = open(os.path.join(SCRIPT_DIR, "README.md")).read()
    iss = open(os.path.join(SCRIPT_DIR, "ISSUE.md")).read()
    resp = open(os.path.join(SCRIPT_DIR, "RESPONSE.md")).read()
    for fname in ("solution.md", "README.md", "ISSUE.md", "RESPONSE.md"):
        fpath = os.path.join(SCRIPT_DIR, fname)
        txt = open(fpath).read()
        for mlink in re.finditer(r"\]\(file://([^)#]+)", txt):
            assert os.path.exists(os.path.join(SCRIPT_DIR, mlink.group(1))), f"Broken link in {fname}: {mlink.group(1)}"
        tcols = None
        for ln, line in enumerate(txt.splitlines(), 1):
            s = line.strip()
            if s.startswith("|") and s.endswith("|"):
                nc = len(s.split("|")) - 2
                if tcols is None:
                    tcols = nc
                else:
                    assert nc == tcols, f"Table mismatch {fname}:{ln}"
            else:
                tcols = None
            if not s.startswith("```"):
                parts = line.split("`")
                for idx in range(1, len(parts), 2):
                    assert "\\" not in parts[idx], f"LaTeX backslash in backtick {fname}:{ln}"

    assert len(resp.split()) <= 600, f"RESPONSE.md exceeds 600 words ({len(resp.split())})"
    for forbidden in ("<path>", "submission/", "files/", "Antigravity", "Gemini", "Neon", "Claude"):
        assert forbidden not in resp, f"Forbidden token {forbidden!r} in RESPONSE.md"

    # Ensure stale incomplete-model numbers are not presented as the result in result.json, README.md, ISSUE.md
    resj_txt = json.dumps(resj)
    for label, txt in (("result.json", resj_txt), ("README.md", rmd), ("ISSUE.md", iss)):
        for stale in ("0.7631", "0.7634", "-0.00040", "72.97", "72.98"):
            assert stale not in txt, f"Stale stationary-center result {stale} found in {label}"
        for req_num in ("0.9215", "-0.00740", "27.06/8", "22.71", "6.16", "40.95/12", "40.96/8"):
            assert req_num in txt, f"Missing updated number {req_num} in {label}"

    # Cross-check Exp 0, Exp 1, Exp 2, Exp 3, Exp 4, and error-separation numbers in solution.md
    e0a = res["exp0_limits_convergence"]["analytic_limits"]
    assert f"{e0a['kac_rice_r_inf_vs_bbks_nraw2']['ratio']:.5f}" in sol
    assert f"{e0a['caseA_kr_pair_conservation_1d_rel']:.2e}".replace("e-0", "e-") in sol
    assert f"{res['exp0_limits_convergence']['convergence']['n_k'][-1]['max_abs_C12_diff_vs_160']:.2e}".replace("e-0", "e-") in sol
    for lab, d in res["exp1_fiducial_24box"]["chi2_summary"].items():
        assert f"{d['chi2_24box_mean']:.2f}" in sol and f"{d['chi2_per_dof']:.2f}" in sol, f"Missing Exp1 {lab}"
    for lab, d in res["exp2_biased_tracers"]["chi2_summary"].items():
        assert f"{d['chi2_per_dof']:.2f}" in sol, f"Missing Exp2 {lab}"
    for name in ("Om025_sig070", "Om035_sig090", "fid_RG10_Rex22"):
        for lab, d in res["exp4_out_of_sample"][name]["chi2_summary"].items():
            if lab == "vvA2_py":
                continue
            assert f"{d['chi2_per_dof']:.2f}" in sol, f"Missing Exp4 {name}.{lab} ({d['chi2_per_dof']:.2f})"
    for row in res["exp3_parameter_recovery"]["fits"]:
        assert f"{row['f_best']:.4f}" in sol and f"{row['chi2_min']:.2f}" in sol and f"{row['p_value']:.1e}" in sol, f"Missing Exp3 {row['label']}"
    es = res["exp1_fiducial_24box"]["error_separation"]
    assert f"{es['vvA']['pm_xi_vv_r_plus_th_stream']['vvA0_chi2_per_dof']:.2f}" in sol
    assert f"{es['vgA']['pm_xi_r_plus_th_v_r']['vgA0_chi2_per_dof']:.2f}" in sol
    assert f"{es['vgA']['pm_xi_r_plus_pm_v_r_th_sig']['vgA2_chi2_per_dof']:.2f}" in sol
    assert f"{es['vgA']['pm_xi_r_plus_pm_v_r_plus_pm_sig']['vgA2_chi2_per_dof']:.2f}" in sol
    for row in res["exp2_biased_tracers"]["vgA_fits"]:
        assert f"{row['chi2_min']:.2f}" in sol and f"{row['f_best']:.4f}" in sol
    for name in ("Om025_sig070", "Om035_sig090", "fid_RG10_Rex22"):
        for row in res["exp4_out_of_sample"][name]["vgA_fits"]:
            assert f"{row['chi2_min']:.2f}" in sol and f"{row['f_best']:.4f}" in sol
    for row in res["exp3_parameter_recovery"]["stationary_center_ablation_fits"]:
        assert f"{row['chi2_min']:.2f}" in sol and f"{row['f_best']:.4f}" in sol

    # Check ISSUE.md required headings
    iss_heads = [l.strip() for l in iss.splitlines() if l.startswith("#")]
    req_heads = [
        "### Problem",
        "### Which open part does this address?",
        "### Earlier submissions this builds on",
        "### Result",
        "### Claim",
        "### Checker verdict",
        "### Materials",
        "### Sources used",
    ]
    assert iss_heads[0].startswith("# ") and iss_heads[1:] == req_heads, f"Unexpected ISSUE.md headings: {iss_heads}"
    print(f"[6/6] Markdown links, tables, backticks, stale-number audit, ISSUE schema, RESPONSE ({len(resp.split())} words), & full Exp 0-4 cross-check: PASS")


if __name__ == "__main__":
    main()
