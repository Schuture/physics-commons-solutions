#!/usr/bin/env python3
"""
Independent constructive certificate proving that Cleveland LOWESS(frac=0.20, it=3)
cannot uniquely identify single-model 31-year centered (31c) integer-year
zero-crossing intervals, mid-century trough depth, or yr-150 sign from digitized
Jones et al. (2026) Fig. 4(c) curves — even under ZERO cessation baseline-stitching
error and sub-pixel (< 1 PNG pixel = 0.00187 K) digitization precision.

Self-contained verifier: re-implements Cleveland LOWESS(frac=0.20, it=3) and the
exact linear operator L (300 x 300) and 31c boxcar B (270 x 300) independently of
analyze_tipmip_zec.py, verifies:
  1. The 271-D linear near-nullspace bound and explicit nonlinear witness pair
     (Pair A, Pair B) against CNRM-ESM2-2's Fig. 4(c) curve (cross-checked to
     < 1e-12 K against analysis_outputs.json);
  2. The estimator-independent Bayes-optimal MMSE / Wiener deconvolution lower
     bound Cov(B31 x | L x + eps) across all 9 ESMs' empirical esm-piControl
     autocovariances (exact PSD Toeplitz & AR(1)) at the ideal 1-pixel raster
     quantization floor (0.00187/sqrt(12) = 0.00054 K), 1-pixel noise (0.00187 K),
     and empirical PNG digitization RMS (0.0125 K).

Usage:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
        python3 -W default verify_lowess_certificate.py
"""
import json
import os
import numpy as np
from scipy.linalg import svd, svdvals, toeplitz

HERE = os.path.dirname(os.path.abspath(__file__))


def lowess_exact_independent(y, frac=0.20, it=3):
    """Independent Cleveland (1979) LOWESS implementation."""
    y = np.asarray(y, dtype=float)
    n = len(y)
    x = np.arange(n, dtype=float)
    r = min(n - 1, max(2, int(frac * n + 1e-10)))
    h = np.array([np.sort(np.abs(x - xi))[r] for xi in x])
    u = np.clip(np.abs((x[:, None] - x[None, :]) / np.maximum(h[:, None], 1e-12)), 0.0, 1.0)
    w = (1.0 - u ** 3) ** 3
    yest = np.zeros(n)
    delta = np.ones(n)
    for _ in range(it + 1):
        for i in range(n):
            wi = delta * w[i]
            b0 = np.sum(wi)
            b1 = np.sum(wi * x)
            b2 = np.sum(wi * y)
            b3 = np.sum(wi * x * y)
            b4 = np.sum(wi * x * x)
            den = b0 * b4 - b1 * b1
            yest[i] = ((b4 * b2 - b1 * b3) + (b0 * b3 - b1 * b2) * x[i]) / den
        if it == 0:
            break
        res = y - yest
        s = np.median(np.abs(res))
        if s < 1e-12:
            break
        delta = (1.0 - np.clip(res / (6.0 * s), -1.0, 1.0) ** 2) ** 2
    return yest


def main():
    with open(os.path.join(HERE, "data", "cnrm_esm2_2_jones2026_digitized.json")) as fp:
        cd = json.load(fp)
    with open(os.path.join(HERE, "data", "tipmip_annual_data.json")) as fp:
        tip = json.load(fp)
    with open(os.path.join(HERE, "analysis_outputs.json")) as fp:
        out = json.load(fp)

    n = 300
    x = np.arange(n, dtype=float)
    r = min(n - 1, max(2, int(0.20 * n + 1e-10)))
    h = np.array([np.sort(np.abs(x - xi))[r] for xi in x])
    W = (1.0 - np.clip(np.abs((x[:, None] - x[None, :]) / np.maximum(h[:, None], 1e-12)), 0.0, 1.0) ** 3) ** 3
    L = np.zeros((n, n))
    for i in range(n):
        wi = W[i]
        b0, b1, b4 = np.sum(wi), np.sum(wi * x), np.sum(wi * x * x)
        L[i] = ((b4 - b1 * x[i]) + (b0 * x[i] - b1) * x) * wi / (b0 * b4 - b1 * b1)

    B = np.zeros((n, n))
    for i in range(15, 285):
        B[i, i - 15 : i + 16] = 1.0 / 31.0

    # 1. Verify exact operator rank & linear near-nullspace theorem
    sv_low = svdvals(L[15:285, :])
    sv_box = svdvals(B[15:285, :])
    U, s, Vt = svd(L, full_matrices=True)
    k_null = int(np.sum(s >= 0.015))
    P_null = Vt[k_null:].T @ Vt[k_null:]
    v138 = P_null @ B[138]
    v_unit = v138 * (0.05 / float(np.std(v138)))
    max_L_v = float(np.max(np.abs(L @ v_unit)))
    b31_shift = float(B[138] @ v_unit)

    assert k_null == 29 and (n - k_null) == 271
    assert max_L_v < 0.0010, f"Expected sub-pixel linear residual < 0.001 K, got {max_L_v}"
    assert b31_shift > 0.040, f"Expected > 0.040 K shift at yr 138, got {b31_shift}"

    # 2. Verify realistic 9-ESM annual piControl pair-difference SD reference range
    ann_sds = []
    for m, md in tip["models"].items():
        tp = np.array(md["experiments"]["esm-piControl"]["tas_K"], dtype=float)
        tt = np.arange(len(tp))
        tp_d = tp - np.polyval(np.polyfit(tt, tp, 1), tt)
        ann_sds.append(float(np.std(tp_d, ddof=1) * np.sqrt(2.0)))
    esm_ann_min, esm_ann_max = min(ann_sds), max(ann_sds)

    # 3. Independently construct and check nonlinear LOWESS(frac=0.20, it=3) witness pair (A, B)
    c = cd["cnrm_esm2_2"]
    f4_2 = np.array(c["f04c_2C_K"][:300], dtype=float)
    f4_4 = np.array(c["f04c_4C_K"][:300], dtype=float)
    Tst2 = float(c["f03b_alignment"]["T_branch2_start_K"])
    Tst4 = float(c["f03b_alignment"]["T_branch4_start_K"])
    cs = out["cnrm_esm2_2_summary"]
    base_shift = (Tst4 - cs["T0_4_K"]) - (Tst2 - cs["T0_2_K"])

    D2 = np.zeros((n - 2, n))
    for i in range(n - 2):
        D2[i, i : i + 3] = [1.0, -2.0, 1.0]
    K_reg = np.linalg.solve(L.T @ L + 2.0 * (D2.T @ D2), L.T)
    u2, u4 = K_reg @ f4_2, K_reg @ f4_4
    U25, s25, Vt25 = U[:, :25], s[:25], Vt[:25, :]

    def fit_preimage(f_tgt, y_init, n_iter=45):
        y = y_init.copy()
        for _ in range(n_iter):
            ly = lowess_exact_independent(y, 0.20, 3)
            y = y - ly[0]
            ly = ly - ly[0]
            y = y + 0.5 * (Vt25.T @ ((U25.T @ (f_tgt - ly)) / np.maximum(s25, 0.12)))
        ly = lowess_exact_independent(y, 0.20, 3)
        return y - ly[0], ly - ly[0]

    rng = np.random.default_rng(202609916)

    def ar1(nn, phi=0.35, sd=0.12):
        e = rng.normal(size=nn)
        z = np.zeros(nn)
        for ii in range(1, nn):
            z[ii] = phi * z[ii - 1] + e[ii]
        z -= np.mean(z)
        return z * (sd / np.std(z))

    c0, c1 = ar1(n), ar1(n)
    y2_0, ref2 = fit_preimage(f4_2, u2 + P_null @ c0)
    y4_0, ref4 = fit_preimage(f4_4, u4 + P_null @ c1)
    delta = v138 * (0.045 / float(B[138] @ v138))
    y2_A, l2_A = fit_preimage(ref2, y2_0 - 0.5 * delta)
    y4_A, l4_A = fit_preimage(ref4, y4_0 + 0.5 * delta)
    y2_B, l2_B = fit_preimage(ref2, y2_0 + 0.5 * delta)
    y4_B, l4_B = fit_preimage(ref4, y4_0 - 0.5 * delta)

    dz_lA, dz_lB, dz_f4 = l4_A - l2_A, l4_B - l2_B, f4_4 - f4_2
    max_ab_low = float(np.max(np.abs(dz_lA - dz_lB)))
    rms_ab_low = float(np.sqrt(np.mean((dz_lA - dz_lB) ** 2)))
    rms_a_f4 = float(np.sqrt(np.mean((dz_lA - dz_f4) ** 2)))
    rms_b_f4 = float(np.sqrt(np.mean((dz_lB - dz_f4) ** 2)))
    ann_sd_a = float(np.std((y4_A - y2_A) - (u4 - u2)))
    ann_sd_b = float(np.std((y4_B - y2_B) - (u4 - u2)))

    # Exact 31c evaluation with ZERO baseline-stitching error
    b31_A = (B @ (y4_A - y2_A))[15:285] + base_shift
    b31_B = (B @ (y4_B - y2_B))[15:285] + base_shift
    neg_A = [int(15 + ii) for ii in range(5, 240) if b31_A[ii] <= 0.0]
    neg_B = [int(15 + ii) for ii in range(5, 240) if b31_B[ii] <= 0.0]

    # Strict certificate assertions
    assert max_ab_low < 0.00187, f"Witness pair LOWESS diff {max_ab_low:.6f} K exceeds 1 Fig. 4c pixel (0.00187 K)"
    assert rms_ab_low < 0.0010, f"Witness pair LOWESS RMS {rms_ab_low:.6f} K >= 0.001 K"
    assert rms_a_f4 < 0.0050 and rms_b_f4 < 0.0050, "Witness pair does not match Fig. 4c PNG within 0.005 K RMS"
    assert esm_ann_min <= ann_sd_a <= esm_ann_max and esm_ann_min <= ann_sd_b <= esm_ann_max, "Annual SD outside real ESM range"
    assert (b31_A[138 - 15] - b31_B[138 - 15]) > 0.080, "Expected > 0.080 K 31c swing at yr 138"
    assert b31_A[150 - 15] < 0.0 < b31_B[150 - 15], "Expected exact sign flip at yr 150"
    assert abs(len(neg_A) - len(neg_B)) >= 10, "Expected >= 10-yr difference in non-positive span"

    # 4. Cross-check against analysis_outputs.json to machine precision
    cert = out["cnrm_reconstruction_validation_8models"]["lowess_to_31c_resolution_limits"]["constructive_subpixel_nonidentifiability_certificate"]
    assert abs(cert["linear_operator_near_nullspace"]["max_abs_L_delta_K"] - max_L_v) < 1e-12
    assert abs(cert["linear_operator_near_nullspace"]["b31_yr138_shift_K"] - b31_shift) < 1e-12
    w = cert["nonlinear_lowess_subpixel_witness_pair"]
    assert abs(w["pair_A_vs_B_lowess_max_abs_K"] - max_ab_low) < 1e-12
    assert abs(w["pair_A_vs_B_lowess_rms_K"] - rms_ab_low) < 1e-12
    assert abs(w["zero_baseline_stitch_err_31c"]["yr138_swing_K"] - (b31_A[138 - 15] - b31_B[138 - 15])) < 1e-12
    assert w["zero_baseline_stitch_err_31c"]["pair_A_nonpos_span_20_254"] == [neg_A[0], neg_A[-1]]
    assert w["zero_baseline_stitch_err_31c"]["pair_B_nonpos_span_20_254"] == [neg_B[0], neg_B[-1]]

    # 5. Information-theoretic Bayes-MMSE / Wiener deconvolution lower bound
    #    Cov(B31 x | L x + eps) under empirical 9-ESM piControl covariances (ZERO baseline error)
    px_scale = 0.00187  # Fig. 4c K/px
    sig_q = px_scale / np.sqrt(12.0)  # ideal Shannon/Bennett 1-px raster quantization floor
    sig_1px = px_scale
    sig_png = 0.0125  # empirical 8-model PNG digitization RMS
    B_int = B[15:285, :]

    cov_toep, cov_ar1 = {}, {}
    for m, md in tip["models"].items():
        tp = np.array(md["experiments"]["esm-piControl"]["tas_K"], dtype=float)
        tt = np.arange(len(tp), dtype=float)
        u = tp - np.polyval(np.polyfit(tt, tp, 1), tt)
        N_u = len(u)
        acf = np.array([np.dot(u[:N_u - k], u[k:]) / N_u if k < N_u else 0.0 for k in range(n)])
        S_t = 2.0 * toeplitz(acf)
        assert float(np.min(np.linalg.eigvalsh(S_t))) >= -1e-12, f"Non-PSD Toeplitz cov for {m}"
        cov_toep[m] = S_t
        var0 = float(np.var(u, ddof=1))
        phi1 = float(np.corrcoef(u[:-1], u[1:])[0, 1])
        S_a = 2.0 * var0 * toeplitz(phi1 ** np.arange(n))
        assert float(np.min(np.linalg.eigvalsh(S_a))) >= -1e-12, f"Non-PSD AR(1) cov for {m}"
        cov_ar1[m] = S_a

    def bayes_mmse_stats(S, se):
        prior = B_int @ S @ B_int.T
        Syy = L @ S @ L.T + (se ** 2) * np.eye(n)
        Szy = B_int @ S @ L.T
        post = prior - Szy @ np.linalg.solve(Syy, Szy.T)
        sd_int = float(np.sqrt(np.mean(np.maximum(0.0, np.diag(post)[5:240]))))
        return sd_int, post

    D_naive = B_int - L[15:285, :]
    mmse_toep = {se: float(np.mean([bayes_mmse_stats(S, se)[0] for S in cov_toep.values()])) for se in [sig_q, sig_1px, sig_png]}
    mmse_ar1 = {se: float(np.mean([bayes_mmse_stats(S, se)[0] for S in cov_ar1.values()])) for se in [sig_q, sig_1px, sig_png]}
    naive_toep = float(np.mean([np.sqrt(np.mean(np.diag(D_naive @ S @ D_naive.T)[5:240])) for S in cov_toep.values()]))
    naive_ar1 = float(np.mean([np.sqrt(np.mean(np.diag(D_naive @ S @ D_naive.T)[5:240])) for S in cov_ar1.values()]))

    # Calibrate pooled 8-long-piControl covariance to CNRM-ESM2-2's Fig. 3b piControl LOWESS SD
    long8 = [m for m in cov_toep if len(tip["models"][m]["experiments"]["esm-piControl"]["tas_K"]) >= 450]
    cnrm_pi_low = float(cs["piControl_lowess_sd_K"])
    cnrm_mmse = {}
    for cname, covs in [("toep", cov_toep), ("ar1", cov_ar1)]:
        S_pool = np.mean([covs[m] for m in long8], axis=0)
        low_var_1 = float(np.mean(np.diag(L @ (0.5 * S_pool) @ L.T)))
        S_cnrm = S_pool * ((cnrm_pi_low ** 2) / low_var_1)
        cnrm_mmse[cname] = {}
        for tag, se in [("quant", sig_q), ("1px", sig_1px), ("png", sig_png)]:
            sd_int, post_c = bayes_mmse_stats(S_cnrm, se)
            rng_p = np.random.default_rng(9916)
            eigs, V = np.linalg.eigh(post_c[5:240, 5:240])
            A_c = V @ np.diag(np.sqrt(np.maximum(eigs, 0.0)))
            draws = rng_p.normal(size=(5000, 235)) @ A_c.T
            p95_max = float(np.percentile(np.max(np.abs(draws), axis=1), 95))
            cnrm_mmse[cname][tag] = (sd_int, p95_max)

    # Strict information-theoretic assertions
    assert mmse_toep[sig_q] > 0.0065 and mmse_ar1[sig_q] > 0.0075
    assert mmse_toep[sig_png] > 0.0110 and mmse_ar1[sig_png] > 0.0135
    assert cnrm_mmse["toep"]["quant"][0] > 0.0100 and cnrm_mmse["toep"]["png"][0] > 0.0155
    assert cnrm_mmse["ar1"]["quant"][0] > 0.0150 and cnrm_mmse["ar1"]["png"][0] > 0.0270
    assert (1.0 - mmse_toep[sig_png] / naive_toep) < 0.25 and (1.0 - mmse_ar1[sig_png] / naive_ar1) < 0.25

    print("CERTIFICATE VERIFIED: LOWESS(frac=0.20, it=3) -> 31c single-model non-identifiability")
    print(f"  Operator effective rank (n=300, yr 15-284): LOWESS={np.sum(sv_low):.2f} vs 31c={np.sum(sv_box):.2f}; near-nullspace (s<0.015) dim={n-k_null}/300")
    print(f"  Linear mode (ann SD=0.05 K): max|L delta|={max_L_v:.5f} K (0.34 px) -> B31(138) shift = +/-{b31_shift:.4f} K")
    print(f"  Nonlinear witness pair (ann SD {ann_sd_a:.3f}/{ann_sd_b:.3f} K, inside 9-ESM range {esm_ann_min:.3f}-{esm_ann_max:.3f} K):")
    print(f"    max|LOWESS(A) - LOWESS(B)| = {max_ab_low:.6f} K (< 1 px = 0.00187 K), RMS = {rms_ab_low:.6f} K")
    print(f"    RMS vs digitized Fig. 4c   = {rms_a_f4:.5f} K (A), {rms_b_f4:.5f} K (B)")
    print(f"    Zero-baseline-err 31c yr138: A={b31_A[138-15]:+.4f} K vs B={b31_B[138-15]:+.4f} K (swing {b31_A[138-15]-b31_B[138-15]:+.4f} K)")
    print(f"    Zero-baseline-err 31c yr150: A={b31_A[150-15]:+.4f} K vs B={b31_B[150-15]:+.4f} K (sign flip)")
    print(f"    Zero-baseline-err <=0 span : A={neg_A[0]}-{neg_A[-1]} ({len(neg_A)} yr) vs B={neg_B[0]}-{neg_B[-1]} ({len(neg_B)} yr)")
    print("  Bayes-MMSE / Wiener deconvolution lower bound (yr 20-254, ZERO baseline-stitching error):")
    print(f"    9-ESM PSD Toeplitz mean    : quant(0.54mK)={mmse_toep[sig_q]:.4f} K, 1px(1.87mK)={mmse_toep[sig_1px]:.4f} K, PNG(12.5mK)={mmse_toep[sig_png]:.4f} K (naive={naive_toep:.4f} K, max gain={(1-mmse_toep[sig_png]/naive_toep)*100:.1f}%)")
    print(f"    9-ESM AR(1) mean           : quant(0.54mK)={mmse_ar1[sig_q]:.4f} K, 1px(1.87mK)={mmse_ar1[sig_1px]:.4f} K, PNG(12.5mK)={mmse_ar1[sig_png]:.4f} K (naive={naive_ar1:.4f} K, max gain={(1-mmse_ar1[sig_png]/naive_ar1)*100:.1f}%)")
    print(f"    CNRM-calibrated Toeplitz   : quant={cnrm_mmse['toep']['quant'][0]:.4f} K (95% max {cnrm_mmse['toep']['quant'][1]:.4f} K), PNG={cnrm_mmse['toep']['png'][0]:.4f} K (95% max {cnrm_mmse['toep']['png'][1]:.4f} K)")
    print(f"    CNRM-calibrated AR(1)      : quant={cnrm_mmse['ar1']['quant'][0]:.4f} K (95% max {cnrm_mmse['ar1']['quant'][1]:.4f} K), PNG={cnrm_mmse['ar1']['png'][0]:.4f} K (95% max {cnrm_mmse['ar1']['png'][1]:.4f} K)")


if __name__ == "__main__":
    main()
