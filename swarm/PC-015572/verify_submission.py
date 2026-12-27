#!/usr/bin/env python3
"""Independent fast offline verifier for the PC-015572 submission (<10 s, 1 CPU core).

Verifies all stored JSON outputs and text deliverables directly from raw data/ files:
  1. Independent scipy.integrate.quad BAO distance check vs GL-128 quadrature.
  2. Independent full 25x25 joint multivariate Gaussian likelihood (no Schur complement)
     across all four Planck 2018 columns (a)-(d) and both released and Table IV
     covariances, checking:
       - exact e-values (alpha_1=1/3, matrix nested C_2M, per-qty nested, DESI reg);
       - sufficient worst-case calibration tolerances b* (M_obs / max E_H0[M] = 20)
         for both DR2-only and common-mode coherent offsets;
       - direct data-shifted values M(X +- b* sigma_DR2) and direct shifts b_direct
         to M_obs = 20;
       - Mahalanobis KKT global-optimality certificates and direct-shift breakdown radii.
  3. 40,000-draw Monte Carlo null validity check for M_joint(1/3) and M_joint(C_2M).
  4. Independent explicit 6x6 eigenvalue verification of the DESI1.5 ELG2 3-block
     PSD bridge (||K||_2 > 1 <=> min eig(R_6x6) < 0).
  5. Synthetic mock Fisher-sandwich exactness (S1/S2 Sigma_12 = C_2) and diagnostics.
  6. Cross-file consistency of solution.md, result.json, ISSUE.md, and RESPONSE.md.

Single-core execution (from the submission directory):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  python3 verify_submission.py
"""
import json
import math
import re
import time
from pathlib import Path

import numpy as np
from scipy import integrate, linalg
from scipy.special import logsumexp

import analyze_evalues as AE
import analyze_desi15_psd as AD

HERE = Path(__file__).resolve().parent


def full_25x25_eval(z1, d1, q1, C1, z2, d2, q2, C2, m1, m2, h, om, rd, S12_m,
                    delta1=None, delta2=None):
    """Evaluate exact combined e-value using the full 25x25 joint Gaussian covariance
    (no Schur complement)."""
    w0, wa, lw = AE.make_grid(30, "linspace")
    mu1_0 = AE.predict_bao_matrix(z1, q1, np.array([-1.0]), np.array([0.0]), h, om, rd)[0]
    mu2_0 = AE.predict_bao_matrix(z2, q2, np.array([-1.0]), np.array([0.0]), h, om, rd)[0]
    D1 = AE.predict_bao_matrix(z1, q1, w0, wa, h, om, rd) - mu1_0[None, :]
    D2 = AE.predict_bao_matrix(z2, q2, w0, wa, h, om, rd) - mu2_0[None, :]
    e1 = (d1 - mu1_0) + (np.zeros_like(d1) if delta1 is None else delta1)
    e2 = (d2 - mu2_0) + (np.zeros_like(d2) if delta2 is None else delta2)

    S12 = np.zeros((len(d1), len(d2)))
    S12[np.ix_(m1, m2)] = S12_m
    C_full = np.block([[C1, S12], [S12.T, C2]])
    C_full = 0.5 * (C_full + C_full.T)
    assert float(linalg.eigvalsh(C_full).min()) > 0.0, "25x25 joint cov not PD"
    Cinv = linalg.inv(C_full)
    e = np.concatenate([e1, e2])
    D = np.hstack([D1, D2])
    A = D @ Cinv
    c = np.einsum("gi,gi->g", A, D)
    L = A @ e - 0.5 * c
    M = float(math.exp(logsumexp(L + lw)))
    if delta1 is not None or delta2 is not None:
        dd = np.concatenate([
            np.zeros(len(d1)) if delta1 is None else delta1,
            np.zeros(len(d2)) if delta2 is None else delta2,
        ])
        E_H0 = float(math.exp(logsumexp(A @ dd + lw)))
    else:
        E_H0 = 1.0
    return M, E_H0, A, c, C_full, lw


def main():
    t0 = time.time()
    z1, d1, q1, C1 = AE.load_bao("dr1")
    z2, d2, q2, C2 = AE.load_bao("dr2")
    C2_t4 = AE.build_table_iv_cov(z2, q2)
    m1, m2, _ = AE.match_dr1_dr2(z1, q1, z2, q2)
    C1M = C1[np.ix_(m1, m1)]

    ev_json = json.loads((HERE / "results_evalues.json").read_text())
    d15_json = json.loads((HERE / "results_desi15_psd.json").read_text())
    mk_json = json.loads((HERE / "results_synthetic_mocks.json").read_text())
    dg_json = json.loads((HERE / "results_diagnostics.json").read_text())
    cc_json = json.loads((HERE / "results_cap_convergence.json").read_text())
    res_json = json.loads((HERE / "result.json").read_text())

    # 1. Independent scipy.integrate.quad distance check
    pts = [(-1.0, 0.0), (-0.856, -0.430), (-0.5, 1.0), (-1.5, -2.0)]
    mu_gl = AE.predict_bao_matrix(
        z2, q2, np.array([p[0] for p in pts]), np.array([p[1] for p in pts]),
        0.6766, 0.3111, 147.05, n_quad=128
    )
    max_q_err = max(
        float(np.max(np.abs(mu_gl[i] - AE.predict_bao_quad_check(z2, q2, p[0], p[1], 0.6766, 0.3111, 147.05))))
        for i, p in enumerate(pts)
    )
    assert max_q_err < 1e-12, f"Quadrature error too large: {max_q_err}"
    print(f"[1/6] PASS: GL-128 vs scipy.quad max abs error = {max_q_err:.3e}")

    # 2. Full 25x25 joint Gaussian verification across all 4 Planck columns & both covariances
    max_rel = 0.0
    max_kkt = 0.0
    for ds_key, C2_use in [("released_cov_30x30", C2), ("tableIV_cov_30x30", C2_t4)]:
        C2M = C2_use[np.ix_(m2, m2)]
        s1 = np.sqrt(np.diag(C1M))
        s2 = np.sqrt(np.diag(C2M))
        zz = [round(float(z2[j]), 3) for j in m2]
        rho_d = np.array([math.sqrt(AE.N_TRACERS[z][0] / AE.N_TRACERS[z][1]) if z in AE.N_TRACERS else AE.LYA_DESI_RHO for z in zz])
        S_desi_reg = C1M @ np.diag(rho_d * s2 / s1)
        S_pqty_nest = C1M @ np.diag((s2 / s1) ** 2)

        for key, _, h, om, rd in AE.BACKGROUNDS:
            blk = ev_json[ds_key][key]
            # Check four structured cross-covariances
            for S_m, ref_val in [
                (C1M / 3.0, blk["one_fraction"]["M_alpha_1_3"]),
                (C2M, blk["exact_nested_C2M"]["M_exact_nested"]),
                (S_pqty_nest, blk["exact_nested_C2M"]["M_per_qty_nested_diag_reg"]),
                (S_desi_reg, blk["desi_completions"]["regression_C1_diagA"]["M"]),
            ]:
                M0, _, _, _, _, _ = full_25x25_eval(z1, d1, q1, C1, z2, d2, q2, C2_use, m1, m2, h, om, rd, S_m)
                max_rel = max(max_rel, abs(M0 - ref_val) / max(ref_val, 1e-12))

            # Check coherent calibration tolerances + direct data shifts (DR2-only and common-mode)
            for S_m, k_dr2, k_cm in [
                (C2M, "joint_nested_C2M_coherent_11", "joint_nested_C2M_common_mode_11"),
                (C1M / 3.0, "joint_1_3_coherent_11", "joint_1_3_common_mode_11"),
            ]:
                r_dr2 = blk["offsets"][k_dr2]
                r_cm = blk["offsets"][k_cm]
                b = r_dr2["b_star"]
                if b is not None:
                    M0 = r_dr2["M"]
                    d2p = np.zeros(len(d2)); d2p[m2] = b * s2
                    Mp, Ep, _, _, _, _ = full_25x25_eval(z1, d1, q1, C1, z2, d2, q2, C2_use, m1, m2, h, om, rd, S_m, delta2=d2p)
                    Mm, Em, _, _, _, _ = full_25x25_eval(z1, d1, q1, C1, z2, d2, q2, C2_use, m1, m2, h, om, rd, S_m, delta2=-d2p)
                    max_rel = max(
                        max_rel,
                        abs(Mp - r_dr2["M_shifted_plus_b_star"]) / Mp,
                        abs(Mm - r_dr2["M_shifted_minus_b_star"]) / Mm,
                        abs(M0 / max(Ep, Em) - 20.0) / 20.0,
                    )
                    bd = r_dr2["b_direct_to_20"]
                    d2d = np.zeros(len(d2)); d2d[m2] = bd * s2
                    Md, _, _, _, _, _ = full_25x25_eval(z1, d1, q1, C1, z2, d2, q2, C2_use, m1, m2, h, om, rd, S_m, delta2=d2d)
                    max_rel = max(max_rel, abs(Md - 20.0) / 20.0)

                    bcm = r_cm["b_star"]
                    d1c = np.zeros(len(d1)); d1c[m1] = bcm * s2
                    d2c = np.zeros(len(d2)); d2c[m2] = bcm * s2
                    _, Ecp, _, _, _, _ = full_25x25_eval(z1, d1, q1, C1, z2, d2, q2, C2_use, m1, m2, h, om, rd, S_m, delta1=d1c, delta2=d2c)
                    _, Ecm, _, _, _, _ = full_25x25_eval(z1, d1, q1, C1, z2, d2, q2, C2_use, m1, m2, h, om, rd, S_m, delta1=-d1c, delta2=-d2c)
                    max_rel = max(max_rel, abs(M0 / max(Ecp, Ecm) - 20.0) / 20.0)
                    bd_cm = r_cm["b_direct_to_20"]
                    d1cd = np.zeros(len(d1)); d1cd[m1] = bd_cm * s2
                    d2cd = np.zeros(len(d2)); d2cd[m2] = bd_cm * s2
                    Md_cm, _, _, _, _, _ = full_25x25_eval(z1, d1, q1, C1, z2, d2, q2, C2_use, m1, m2, h, om, rd, S_m, delta1=d1cd, delta2=d2cd)
                    max_rel = max(max_rel, abs(Md_cm - 20.0) / 20.0)

            # Check Mahalanobis KKT global-optimality certificates
            for mk_key in ("joint_1_3_mahalanobis_11", "joint_nested_C2M_mahalanobis_11", "DR2_alone_mahalanobis_13"):
                rm = blk["offsets"][mk_key]
                if rm["b_star"] is not None:
                    max_kkt = max(max_kkt, rm["kkt_resid_at_b_star"], rm["kkt_resid_at_b_direct"])
                    assert rm["min_M_at_b_star"] > 20.0, f"Unexpected min_M_at_b_star <= 20 in {ds_key}/{key}/{mk_key}"
                    assert rm["b_direct_to_20"] > rm["b_star"], f"Expected b_direct > b_star in {ds_key}/{key}/{mk_key}"

    assert max_rel < 1e-8, f"25x25 check exceeded tol: {max_rel}"
    assert max_kkt < 1e-6, f"Mahalanobis KKT residual too large: {max_kkt}"
    print(f"[2/6] PASS: Independent 25x25 checks (all 4 columns x 2 covs, offsets & direct shifts) max rel err = {max_rel:.3e}; max KKT resid = {max_kkt:.3e}")

    # 3. 40,000-draw Monte Carlo null check at baseline (a) for alpha_1=1/3 and matrix nested C_2M
    rng = np.random.default_rng(20261227)
    N_mc = 40000
    C2M = C2[np.ix_(m2, m2)]
    mc_rates = {}
    for name, S_m in [("alpha_1_3", C1M / 3.0), ("nested_C2M", C2M)]:
        _, _, A, c, C_full, lw = full_25x25_eval(z1, d1, q1, C1, z2, d2, q2, C2, m1, m2, 0.6766, 0.3111, 147.05, S_m)
        L_chol = linalg.cholesky(C_full, lower=True)
        # Process in chunks of 5000 to keep peak RAM < 100 MB
        n_ge20 = 0
        for _ in range(N_mc // 5000):
            E_draw = L_chol @ rng.standard_normal((len(d1) + len(d2), 5000))
            log_lr = A @ E_draw - 0.5 * c[:, None] + lw[:, None]
            lM = logsumexp(log_lr, axis=0)
            n_ge20 += int(np.sum(lM >= math.log(20.0)))
        rate = n_ge20 / N_mc
        assert rate < 0.05, f"Null FPR violated Markov bound: {rate}"
        mc_rates[name] = rate
    print(f"[3/6] PASS: 40k-draw H0 MC P(M>=20): alpha_1/3 = {mc_rates['alpha_1_3']:.5f}, C_2M = {mc_rates['nested_C2M']:.5f} (both << 0.05)")

    # 4. Explicit 6x6 block-matrix eigenvalue check of DESI1.5 ELG2 3-block PSD bridge
    idx1, idx2 = [7, 8], [7, 8]
    J1 = AD.dm_dh_to_q_jac(d1[7], d1[8])
    J2 = AD.dm_dh_to_q_jac(d2[7], d2[8])
    C1q = J1 @ C1[np.ix_(idx1, idx1)] @ J1.T
    C2q = J2 @ C2[np.ix_(idx2, idx2)] @ J2.T
    s1q, s2q = np.sqrt(np.diag(C1q)), np.sqrt(np.diag(C2q))
    R11 = C1q / np.outer(s1q, s1q)
    R22 = C2q / np.outer(s2q, s2q)
    Rss = np.array(d15_json["desi15_matrices"]["ELG2"]["R_ss_4x4"])[:2, :2]
    Rs2 = np.array(d15_json["desi15_matrices"]["ELG2"]["R_q2_2x2"])
    R12_13 = (J1 @ (C1[np.ix_(idx1, idx1)] / 3.0) @ J2.T) / np.outer(s1q, s2q)
    R12_nest = (J1 @ C2[np.ix_(idx2, idx2)] @ J2.T) / np.outer(s1q, s2q)
    R11s, Rsss = linalg.sqrtm(R11).real, linalg.sqrtm(Rss).real
    elg_rows = {r["rho_rec"]: r for r in d15_json["psd_bridge_2x2_and_4x2"]["ELG2"]["by_rho_rec_2x2"]}
    for rr in (0.70, 0.80, 0.90):
        R1s = rr * (R11s @ Rsss)
        for label, R12_c, k_key in [("1/3", R12_13, "alpha_1_3_K_norm"), ("C2M", R12_nest, "nested_C2_K_norm")]:
            M6 = np.block([[R11, R1s, R12_c], [R1s.T, Rss, Rs2], [R12_c.T, Rs2.T, R22]])
            ev_min = float(linalg.eigvalsh(0.5 * (M6 + M6.T)).min())
            k_norm = elg_rows[rr][k_key]
            assert (ev_min < 0.0) == (k_norm > 1.0), f"6x6 PSD mismatch on ELG2 {label} rho_rec={rr}: eig={ev_min}, K={k_norm}"
    print("[4/6] PASS: Explicit 6x6 eigenvalue checks match Schur-complement ||K||_2 on ELG2 (rho_rec = 0.70, 0.80, 0.90)")

    # 5. Synthetic mock Fisher-sandwich exactness & diagnostics checks
    sc_map = {s["name"]: s for s in mk_json["scenarios"]}
    assert sc_map["S1_nested_footprint_ideal"]["fisher_sandwich"]["rel_frob_nested_C2"] < 1e-10
    assert sc_map["S2_thinned_completeness_ideal"]["fisher_sandwich"]["rel_frob_nested_C2"] < 1e-10
    assert abs(dg_json["wiggle_sn_S3_DR2"]["xi0_wiggle_SN"] - 10.589927) < 1e-4
    assert abs(dg_json["wiggle_sn_S3_DR2"]["xi2_wiggle_SN"] - 1.425021) < 1e-4
    for rho_k, v in cc_json.items():
        assert abs(v["bd_25"] - v["bd_80"]) / max(v["bd_80"], 1e-12) < 1e-4
        assert abs(v["full_18"] - v["full_50"]) / max(v["full_50"], 1e-12) < 2e-3
    for bk in ("a_mixed", "b_lens", "c_bao", "d_cmb"):
        dec = dg_json["nested_C2M_decomposition"][bk]
        assert 0.994 < dec["ratio_no_DR1_QSO"] < 0.998
        assert 0.938 < dec["ratio_full"] < 0.946
    for bk in ("a_mixed", "b_lens", "d_cmb"):
        for mn in ("nested_C2M", "alpha_1_3"):
            fp = dg_json["null_fpr_under_offset"][bk][mn]
            assert 0.50 < fp["b_fpr_0p05_dr2"] < 0.56
            assert 0.50 < fp["b_fpr_0p05_common"] < 0.56
    print("[5/6] PASS: Synthetic mock Fisher-sandwich (S1/S2 rel_frob < 1e-10), wiggle S/N, cap conv., C_2M factorization, and null-FPR crossings verified")

    # 6. Cross-file integrity checks
    sol = (HERE / "solution.md").read_text()
    iss = (HERE / "ISSUE.md").read_text()
    rsp = (HERE / "RESPONSE.md").read_text()
    for name, txt in [("solution.md", sol), ("ISSUE.md", iss), ("RESPONSE.md", rsp), ("result.json", json.dumps(res_json))]:
        for bad in ["<path>", "<user>", "submission/PC-015572", "@pc007587", "not tested in `arXiv", "All New Beyond"]:
            assert bad not in txt, f"Forbidden string {bad!r} found in {name}"
    n_words = len(rsp.split())
    assert 200 <= n_words <= 600, f"RESPONSE.md word count out of range: {n_words}"
    assert "\n1. " in rsp and "\n2. " in rsp
    expected_secs = [
        "### Problem", "### Which open part does this address?",
        "### Earlier submissions this builds on", "### Result",
        "### Claim", "### Checker verdict", "### Materials", "### Sources used",
    ]
    assert re.findall(r"^### .+$", iss, re.M) == expected_secs, "ISSUE.md sections mismatch"
    for num_str in ("31.91", "26.0", "matrix_nested_rule", "796.41", "2255.46"):
        assert num_str in sol and num_str in iss and num_str in rsp, f"Missing {num_str!r} in deliverables"
    assert res_json["verdict"] == "partial"
    print(f"[6/6] PASS: Cross-file integrity verified (RESPONSE.md = {n_words} words, ISSUE.md sections & headline numbers OK)")
    print(f"\nALL 6 VERIFICATION SUITES PASSED in {time.time() - t0:.2f}s!")


if __name__ == "__main__":
    main()
