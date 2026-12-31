#!/usr/bin/env python3
"""
Standalone joint 4x4 (GMST_1, GMST_2, GMST_3, OHC_1971_2024) internal-variability
cross-covariance and historical natural-forcing (solar + volcanic) error-covariance
check for PC-001250 (N=200,000, dt=0.5 yr, seed=20261225).

Tests two remaining independence / zero-error assumptions not previously checked:
  1. Joint 4x4 (3 GMST windows + OHC_1971_2024) internal-variability covariance
     derived analytically from the 40 clean CMIP6 stochastic 3-layer EBM models
     in data/4xCO2_cummins_ebm3.csv (Cummins et al. 2020; Smith et al. 2024):
     quantifies unforced OHC_1971_2024 IV SD (ZJ), cross-correlations between
     GMST anomaly windows and OHC_1971_2024, and posterior impact when replacing
     block-diagonal (GMST, OHC) with the full 4x4 joint covariance (both with
     total OHC variance 66^2 ZJ^2 and explicit IGCC observational 39.45^2 ZJ^2
     + CMIP6 OHC IV).
  2. Historical solar + volcanic ERF uncertainty covariance Sigma_nat propagated
     from IGCC 2025 erf_p05/erf_p95 (data/igcc2025_fair_inputs.json) through
     the median C2 two-layer EBM onto both the 4x4 (3 GMST + OHC) and 5-window
     post-1950 (W5) likelihoods.

Usage:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
        python3 -u run_joint_gmst_ohc_nat_check.py
"""
import csv
import json
import os
import sys
import time
import numpy as np
from scipy.linalg import expm, solve_continuous_lyapunov
from scipy.stats import norm

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_aerosol_nz as rz
import run_sensitivities as rs
import run_review_analyses as rr
import run_gmst_covariance_extensions as rext

DATA_DIR = os.path.join(HERE, "data")
OUT_JSON = os.path.join(HERE, "joint_gmst_ohc_nat_outputs.json")


def build_4x4_cmip6_gmst_ohc_iv(data_dir=DATA_DIR):
    """
    Exact analytical 4x4 stationary internal-variability covariance of
      y = [T_1951_1980 - T_1850_1900,
           T_1995_2014 - T_1850_1900,
           T_2016_2025 - T_1850_1900,
           OHC(2024) - OHC(1971)]
    across all 40 clean CMIP6 models in 4xCO2_cummins_ebm3.csv.
    """
    nT = 176  # 1850..2025
    W3 = rz.get_gmst_window_operator(nT)
    # 1971 is index 1971-1850 = 121; 2024 is index 2024-1850 = 174
    i71, i24 = 1971 - 1850, 2024 - 1850
    w_ohc = np.zeros(nT, dtype=float)
    w_ohc[i24] = 1.0
    w_ohc[i71] = -1.0

    ebm_path = os.path.join(data_dir, "4xCO2_cummins_ebm3.csv")
    with open(ebm_path) as fp:
        crows = list(csv.DictReader(fp))

    seen = set()
    models = []
    S4_list = []
    ohc_iv_sds = []
    corr_t3_ohc = []

    sub = 5
    # Sub-step offset grid for annual averaging: 5 points per year
    for r in crows:
        m = r["model"]
        if m in seen or r["conv"] != "TRUE":
            continue
        v = {k: float(r[k]) for k in [
            "gamma", "C1", "C2", "C3", "kappa1", "kappa2", "kappa3", "epsilon", "sigma_eta", "sigma_xi"
        ]}
        if not (v["gamma"] > 0.5 and v["C1"] > 1.8 and v["C2"] > v["C1"] and v["C3"] > v["C2"]
                and v["kappa1"] > 0.3 and v["kappa2"] > 0 and v["kappa3"] > 0
                and 0.5 <= v["epsilon"] <= 2.5 and v["sigma_eta"] > 0 and v["sigma_xi"] > 0):
            continue
        seen.add(m)
        models.append(m)
        g, C1, C2, C3 = v["gamma"], v["C1"], v["C2"], v["C3"]
        k1, k2, k3, eps = v["kappa1"], v["kappa2"], v["kappa3"], v["epsilon"]
        A = np.array([
            [-g, 0.0, 0.0, 0.0],
            [1.0 / C1, -(k1 + k2) / C1, k2 / C1, 0.0],
            [0.0, k2 / C2, -(k2 + eps * k3) / C2, (eps * k3) / C2],
            [0.0, 0.0, k3 / C3, -k3 / C3],
        ])
        Q = np.diag([v["sigma_eta"] ** 2, (v["sigma_xi"] / C1) ** 2, 0.0, 0.0])
        P = solve_continuous_lyapunov(A, -Q)

        # Observation vectors: c_T (K) and c_H (ZJ = ZJ_PER_WM2_YR * sum C_j T_j)
        c_T = np.array([0.0, 1.0, 0.0, 0.0])
        c_H = rz.ZJ_PER_WM2_YR * np.array([0.0, C1, C2, C3])

        # Compute sub-annual cross-covariances for lag >= 0:
        # C_TT(s) = c_T^T e^{A s} P c_T, C_HH(s) = c_H^T e^{A s} P c_H,
        # C_TH(s) = c_T^T e^{A s} P c_H (T at t+s, H at t),
        # C_HT(s) = c_H^T e^{A s} P c_T (H at t+s, T at t)
        Ad5 = expm(A * (1.0 / sub))
        n_sub = (nT + 1) * sub
        cTT = np.zeros(n_sub)
        cHH = np.zeros(n_sub)
        cTH = np.zeros(n_sub)
        cHT = np.zeros(n_sub)
        Ak = np.eye(4)
        for kk in range(n_sub):
            M = Ak @ P
            cTT[kk] = float(c_T @ M @ c_T)
            cHH[kk] = float(c_H @ M @ c_H)
            cTH[kk] = float(c_T @ M @ c_H)
            cHT[kk] = float(c_H @ M @ c_T)
            Ak = Ak @ Ad5

        # Annual-averaged autocovariances (nT, nT)
        idx_a = np.arange(sub)[:, None]
        idx_b = np.arange(sub)[None, :]
        # Symmetric TT and HH
        acov_TT = np.array([cTT[np.abs(sub * L + idx_a - idx_b)].mean() for L in range(nT)])
        acov_HH = np.array([cHH[np.abs(sub * L + idx_a - idx_b)].mean() for L in range(nT)])
        lags = np.abs(np.arange(nT)[:, None] - np.arange(nT)[None, :])
        Cov_TT = acov_TT[lags]
        Cov_HH = acov_HH[lags]

        # Asymmetric TH: Cov(T_bar[t1], H_bar[t2]) where diff = t1 - t2
        # For lag d = t1 - t2 in [-(nT-1)..+(nT-1)]:
        # average over (a, b): if s = sub*d + a - b >= 0 -> cTH[s], else cHT[-s]
        cov_TH_by_d = np.zeros(2 * nT - 1)
        for d in range(-(nT - 1), nT):
            s_mat = sub * d + idx_a - idx_b
            vals = np.where(s_mat >= 0, cTH[np.abs(s_mat)], cHT[np.abs(s_mat)])
            cov_TH_by_d[d + (nT - 1)] = float(vals.mean())
        diff_mat = np.arange(nT)[:, None] - np.arange(nT)[None, :] + (nT - 1)
        Cov_TH = cov_TH_by_d[diff_mat]  # (176, 176): Cov(T[i], H[j])

        # Project onto 4x4: [W3 @ T; w_ohc @ H]
        S_TT = W3 @ Cov_TT @ W3.T
        S_TH = W3 @ Cov_TH @ w_ohc  # (3,)
        S_HH = float(w_ohc @ Cov_HH @ w_ohc)
        S4 = np.zeros((4, 4), dtype=float)
        S4[:3, :3] = S_TT
        S4[:3, 3] = S_TH
        S4[3, :3] = S_TH
        S4[3, 3] = S_HH
        S4_list.append(S4)
        ohc_iv_sds.append(float(np.sqrt(S_HH)))
        corr_t3_ohc.append(float(S_TH[2] / np.sqrt(S_TT[2, 2] * S_HH)))

    S4_mean = np.mean(S4_list, axis=0)
    sd4 = np.sqrt(np.diag(S4_mean))
    corr4 = S4_mean / np.outer(sd4, sd4)
    return {
        "n_models": len(models),
        "S4_iv_mean": S4_mean,
        "sd4_iv_mean": sd4.tolist(),
        "corr4_iv_mean": corr4.tolist(),
        "ohc_iv_sd_ZJ_quantiles": {
            "p05": float(np.percentile(ohc_iv_sds, 5)),
            "p16": float(np.percentile(ohc_iv_sds, 16)),
            "p50": float(np.median(ohc_iv_sds)),
            "mean": float(np.mean(ohc_iv_sds)),
            "p84": float(np.percentile(ohc_iv_sds, 84)),
            "p95": float(np.percentile(ohc_iv_sds, 95)),
        },
        "corr_gmst3_ohc_quantiles": {
            "p05": float(np.percentile(corr_t3_ohc, 5)),
            "p50": float(np.median(corr_t3_ohc)),
            "mean": float(np.mean(corr_t3_ohc)),
            "p95": float(np.percentile(corr_t3_ohc, 95)),
        },
    }


def propagate_ebm2_1d(F_series, lam, gam, cml, cdeep, eps, dt=0.5):
    """Exact linear 2-layer EBM step for a single forcing time series F_series (1750..2025)."""
    # State [T1, T2]
    A = np.array([
        [(lam - gam) / cml, gam / cml],
        [gam / cdeep, -gam / cdeep],
    ], dtype=float)
    # Wait: include deep-ocean efficacy eps as in run_aerosol_nz.py!
    # In run_aerosol_nz.py:
    # cml dT1/dt = F + lam*T1 - eps*gam*(T1 - T2)
    # cdeep dT2/dt = gam*(T1 - T2)
    A = np.array([
        [(lam - eps * gam) / cml, (eps * gam) / cml],
        [gam / cdeep, -gam / cdeep],
    ], dtype=float)
    M = np.zeros((3, 3), dtype=float)
    M[:2, :2] = A
    M[0, 2] = 1.0 / cml
    E = expm(M * dt)
    A_d = E[:2, :2]
    b_d = E[:2, 2]

    n_yr = len(F_series)
    sub = int(round(1.0 / dt))
    T1 = np.zeros(n_yr)
    OHC = np.zeros(n_yr)
    x = np.zeros(2)
    for k in range(n_yr):
        Fk = F_series[k]
        for _ in range(sub):
            x = A_d @ x + b_d * Fk
        T1[k] = x[0]
        OHC[k] = (cml * x[0] + cdeep * x[1]) * rz.ZJ_PER_WM2_YR
    return T1, OHC


def build_natural_forcing_covariance(inp, med_params, W3, W5):
    """
    Propagate IGCC 2025 historical solar & volcanic ERF 1-sigma uncertainty
    (from erf_p05/erf_p95, 1750..2025) through the C2-median two-layer EBM.
    Computes two natural-forcing covariance models:
      (a) Coherent scaling: 1-sigma correlated scaling of volcanic history
          (df_vol = sd_vol * sign(F_vol), matching AR6/IGCC +/-25% 5-95% scaling)
          + 1-sigma correlated scaling of solar history (df_sol = sd_sol * sign_or_1).
      (b) Independent decadal-block natural forcing + coherent scaling upper bound:
          adds independent 10-yr-block solar/volcanic timing/magnitude variance
          (half variance coherent, half independent across 10-yr blocks).
    """
    eb, elo, ehi = inp["erf_best"], inp["erf_p05"], inp["erf_p95"]
    f_sol = np.asarray(eb["solar"], dtype=float)
    f_vol = np.asarray(eb["volcanic"], dtype=float)
    sd_sol = (np.asarray(ehi["solar"], dtype=float) - np.asarray(elo["solar"], dtype=float)) / (2.0 * rz.Z95)
    sd_vol = (np.asarray(ehi["volcanic"], dtype=float) - np.asarray(elo["volcanic"], dtype=float)) / (2.0 * rz.Z95)

    # Signed coherent perturbations (exact scaling of volcanic & solar anomalies)
    df_vol_coh = np.where(f_vol != 0.0, np.sign(f_vol) * sd_vol, sd_vol)
    # Solar has both positive/negative phases plus a baseline trend; check both signed and positive shift
    df_sol_coh = sd_sol.copy()
    df_sol_signed = np.where(f_sol != 0.0, np.sign(f_sol) * sd_sol, sd_sol)

    lam, gam, cml, cdeep, eps = med_params
    T_v, H_v = propagate_ebm2_1d(df_vol_coh, lam, gam, cml, cdeep, eps)
    T_s, H_s = propagate_ebm2_1d(df_sol_coh, lam, gam, cml, cdeep, eps)
    T_ss, H_ss = propagate_ebm2_1d(df_sol_signed, lam, gam, cml, cdeep, eps)

    i71, i24 = 1971 - 1750, 2024 - 1750
    v4_vol = np.concatenate([W3 @ T_v[100:276], [H_v[i24] - H_v[i71]]])
    v4_sol = np.concatenate([W3 @ T_s[100:276], [H_s[i24] - H_s[i71]]])
    v4_sol_s = np.concatenate([W3 @ T_ss[100:276], [H_ss[i24] - H_ss[i71]]])

    S4_nat_coh = np.outer(v4_vol, v4_vol) + np.outer(v4_sol, v4_sol)
    S4_nat_signed = np.outer(v4_vol, v4_vol) + np.outer(v4_sol_s, v4_sol_s)

    # Also build independent 10-yr block volcanic + solar perturbations (captures eruption-by-eruption uncertainty!)
    S4_nat_blocks = np.zeros((4, 4), dtype=float)
    S5_nat_blocks = np.zeros((5, 5), dtype=float)
    for b0 in range(0, 276, 10):
        b1 = min(b0 + 10, 276)
        dv_b = np.zeros(276)
        dv_b[b0:b1] = df_vol_coh[b0:b1]
        ds_b = np.zeros(276)
        ds_b[b0:b1] = df_sol_coh[b0:b1]
        Tv_b, Hv_b = propagate_ebm2_1d(dv_b, lam, gam, cml, cdeep, eps)
        Ts_b, Hs_b = propagate_ebm2_1d(ds_b, lam, gam, cml, cdeep, eps)
        u4_v = np.concatenate([W3 @ Tv_b[100:276], [Hv_b[i24] - Hv_b[i71]]])
        u4_s = np.concatenate([W3 @ Ts_b[100:276], [Hs_b[i24] - Hs_b[i71]]])
        S4_nat_blocks += np.outer(u4_v, u4_v) + np.outer(u4_s, u4_s)
        u5_v = W5 @ Tv_b[100:276]
        u5_s = W5 @ Ts_b[100:276]
        S5_nat_blocks += np.outer(u5_v, u5_v) + np.outer(u5_s, u5_s)

    S5_nat_coh = np.outer(W5 @ T_v[100:276], W5 @ T_v[100:276]) + np.outer(W5 @ T_s[100:276], W5 @ T_s[100:276])

    return {
        "v4_vol_coh": v4_vol.tolist(),
        "v4_sol_coh": v4_sol.tolist(),
        "v4_sol_signed": v4_sol_s.tolist(),
        "S4_nat_coh": S4_nat_coh,
        "S4_nat_signed": S4_nat_signed,
        "S4_nat_blocks": S4_nat_blocks,
        "S5_nat_coh": S5_nat_coh,
        "S5_nat_blocks": S5_nat_blocks,
    }


def main():
    t0 = time.time()
    print("=== PC-001250 Joint 4x4 GMST-OHC & Historical Natural-Forcing Covariance Check ===")
    inp = json.load(open(os.path.join(DATA_DIR, "igcc2025_fair_inputs.json")))
    years, base_em = rz.build_emissions_arrays(inp, end_yr=2120)
    prior = rz.sample_prior(200_000, inp["cmip6_2layer_fits"], seed=20261225)
    eb = inp["erf_best"]
    sol_25, vol_25 = float(eb["solar"][-1]), float(eb["volcanic"][-1])

    # 1. Exact 4x4 CMIP6 GMST-OHC IV covariance
    cmip4 = build_4x4_cmip6_gmst_ohc_iv(DATA_DIR)
    S4_iv = cmip4["S4_iv_mean"]
    print(f"40-model CMIP6 4x4 IV built ({time.time()-t0:.1f}s):")
    print(f"  IV SDs [T1,T2,T3 (K), OHC (ZJ)]: {[round(x, 4) for x in cmip4['sd4_iv_mean']]}")
    print(f"  IV OHC_1971_2024 SD quantiles (ZJ): { {k: round(v, 2) for k, v in cmip4['ohc_iv_sd_ZJ_quantiles'].items()} }")
    print(f"  IV corr(GMST_1..3, OHC): {[round(cmip4['corr4_iv_mean'][i][3], 3) for i in range(3)]}")

    # Verify top-left 3x3 matches load_documented_gmst_covariance - S_obs_had to machine precision!
    comp176 = rext.load_full_176_components(DATA_DIR)
    W3 = rz.get_gmst_window_operator(176)
    W5 = rext.build_window_operator([(1951, 1970), (1971, 1990), (1991, 2005), (2006, 2015), (2016, 2025)])
    S_obs_had = W3 @ comp176["S_meas_176"] @ W3.T
    S_prim_3 = rz.load_documented_gmst_covariance("Had5_CMIP6_EBM3")
    diff_3x3 = float(np.max(np.abs((S_obs_had + S4_iv[:3, :3]) - S_prim_3)))
    print(f"  Top-left 3x3 check vs Had5_CMIP6_EBM3: max_diff = {diff_3x3:.3e}")
    assert diff_3x3 < 1e-15

    # 2. Simulate P0_drop (with save_hist=True for W5) & P0_hold
    em_p0, hal_p0, lu_p0, con_p0 = rz.make_pathway_emissions(years, base_em, inp, "P0_zero_all")
    res_p0 = rz.simulate_ensemble(years, em_p0, hal_p0, lu_p0, con_p0, inp, prior, substeps=2, save_hist=True)
    igcc_176 = np.asarray(inp["gmst_K"], dtype=float)
    R5 = res_p0["T_hist"][:, 100:276] @ W5.T - (W5 @ igcc_176)[None, :]
    res_p0["T_hist"] = None

    res_p0_h = rs.run_post2025_coupled(
        years, em_p0, hal_p0, lu_p0, con_p0, inp, prior, res_p0["hist_cache"],
        sol_fut=sol_25, vol_fut=vol_25, substeps=2
    )
    print(f"Simulated P0_drop + P0_hold ({time.time()-t0:.1f}s)")

    # C2 median EBM parameters for natural-forcing propagation
    w_ref, ess_ref = rz.compute_weights(res_p0, prior, mode="C2_IGCC2025_full")
    med_params = [
        rz.w_quantiles(prior["lam"], w_ref)["p50"],
        rz.w_quantiles(prior["gam"], w_ref)["p50"],
        rz.w_quantiles(prior["C_ml"], w_ref)["p50"],
        rz.w_quantiles(prior["C_deep"], w_ref)["p50"],
        rz.w_quantiles(prior["eps"], w_ref)["p50"],
    ]
    nat_cov = build_natural_forcing_covariance(inp, med_params, W3, W5)
    print("Natural-forcing uncertainty (median C2 2-layer EBM):")
    print(f"  Coherent vol response [T1,T2,T3 (K), OHC (ZJ)]: {[round(x, 4) for x in nat_cov['v4_vol_coh']]}")
    print(f"  Coherent sol response [T1,T2,T3 (K), OHC (ZJ)]: {[round(x, 4) for x in nat_cov['v4_sol_coh']]}")
    print(f"  S4_nat_coh SDs: {[round(x, 4) for x in np.sqrt(np.diag(nat_cov['S4_nat_coh']))]}")
    print(f"  S4_nat_blocks SDs: {[round(x, 4) for x in np.sqrt(np.diag(nat_cov['S4_nat_blocks']))]}")

    # Residuals for 4D (GMST_1..3, OHC_1971_2024)
    R4 = np.column_stack([
        res_p0["T_1951_1980"] - 0.258,
        res_p0["T_1995_2014"] - 0.838,
        res_p0["T_2016_2025"] - 1.256,
        res_p0["OHC_1971_2024_ZJ"] - 554.5,
    ])
    # Log-likelihood excluding BOTH GMST and OHC (CO2 + ERFari + ERFaci only)
    ll_co2_aer = (
        -0.5 * ((res_p0["C_2025"] - 425.65) / 3.0) ** 2
        + norm.logpdf(prior["erf_ari_25"], -0.199, 0.122)
        - norm.logpdf(prior["erf_ari_25"], -0.20, 0.20)
        + rz.skewnorm_logpdf_from_q(prior["erf_aci_25"], -1.369, -0.763, -0.226)
    )
    ll_ohc_co2_aer = ll_co2_aer - 0.5 * ((res_p0["OHC_1971_2024_ZJ"] - 554.5) / 66.0) ** 2

    # Build 4x4 covariance test cases:
    # (1) Block-diagonal primary (exact check vs Had5_CMIP6_EBM3 + independent OHC 66 ZJ)
    S4_block_prim = np.zeros((4, 4))
    S4_block_prim[:3, :3] = S_prim_3
    S4_block_prim[3, 3] = 66.0 ** 2

    # (2) Joint 4x4 CMIP6 IV with OHC obs+structural SD = 66 ZJ (total OHC var = 66^2 + S_iv_HH, or fixed 66^2)
    # (2a) Additive: Sigma_obs = diag(S_obs_had, 66^2) + S4_iv (total OHC SD = sqrt(66^2 + 37.8^2) = 76.1 ZJ)
    S4_joint_obs66_plus_iv = S4_iv.copy()
    S4_joint_obs66_plus_iv[:3, :3] += S_obs_had
    S4_joint_obs66_plus_iv[3, 3] += 66.0 ** 2

    # (2b) Exact IGCC Table-like OHC obs (39.45 ZJ * 1.09 total-Earth scale = 43.0 ZJ) + CMIP6 OHC IV
    # Note: IGCC eei_ocean_1sig_ZJ at 2024.5 is 39.45 ZJ -> total-Earth obs SD ~ 43.0 ZJ; sqrt(43^2 + iv^2) ~ 57 ZJ!
    ohc_obs_igcc = 39.45 * (554.5 / 508.85)
    S4_joint_igcc_ohc_plus_iv = S4_iv.copy()
    S4_joint_igcc_ohc_plus_iv[:3, :3] += S_obs_had
    S4_joint_igcc_ohc_plus_iv[3, 3] += ohc_obs_igcc ** 2

    # (2c) Fixed total OHC SD = 66 ZJ with exact CMIP6 GMST-OHC off-diagonal cross-covariance
    # (decomposes 66^2 = obs_rem^2 + S_iv_HH, keeping marginal OHC SD exactly 66 ZJ!)
    S4_joint_fixed66_ohc = S4_iv.copy()
    S4_joint_fixed66_ohc[:3, :3] += S_obs_had
    S4_joint_fixed66_ohc[3, 3] = 66.0 ** 2

    # (3) Adding IGCC historical solar+volcanic forcing uncertainty Sigma_nat
    S4_prim_plus_nat_coh = S4_block_prim + nat_cov["S4_nat_coh"]
    S4_prim_plus_nat_blk = S4_block_prim + nat_cov["S4_nat_blocks"]
    S4_joint_fixed66_plus_nat_coh = S4_joint_fixed66_ohc + nat_cov["S4_nat_coh"]
    S4_joint_obs66_plus_iv_nat_blk = S4_joint_obs66_plus_iv + nat_cov["S4_nat_blocks"]

    cases_4d = {
        "Primary_3x3_block_indep_OHC66": S4_block_prim,
        "Joint4x4_fixed66_OHC_CMIP6_IV": S4_joint_fixed66_ohc,
        "Joint4x4_obs66_plus_CMIP6_IV": S4_joint_obs66_plus_iv,
        "Joint4x4_IGCCobs43_plus_CMIP6_IV": S4_joint_igcc_ohc_plus_iv,
        "Primary_plus_nat_coherent": S4_prim_plus_nat_coh,
        "Primary_plus_nat_decadal_blocks": S4_prim_plus_nat_blk,
        "Joint4x4_fixed66_plus_nat_coh": S4_joint_fixed66_plus_nat_coh,
        "Joint4x4_obs66_IV_plus_nat_blk": S4_joint_obs66_plus_iv_nat_blk,
    }

    print("\n--- 4x4 Joint (GMST_1..3, OHC_1971_2024) & Natural-Forcing Covariance Results ---")
    T25 = res_p0["T_2025"]
    aer_25 = res_p0["aer_2025"]
    p0_d_Tfut = res_p0["T_fut_rel"]
    p0_h_Tfut = res_p0_h["T_fut_rel"]

    results_4d = {}
    for cname, S4 in cases_4d.items():
        eigs = np.linalg.eigvalsh(S4)
        assert np.all(eigs > 0), f"Non-PD 4x4 matrix {cname}: {eigs}"
        w, quad = rext.weights_from_cov(R4, S4, ll_co2_aer)
        if cname == "Primary_3x3_block_indep_OHC66":
            max_chk = float(np.max(np.abs(w - w_ref)))
            print(f"  Exact check block-4x4 vs rz.compute_weights: max_diff = {max_chk:.3e}")
            assert max_chk < 1e-15
        d = rext.summarize_from_weights(w, prior, aer_25, T25, p0_d_Tfut, p0_h_Tfut)
        sd4 = np.sqrt(np.diag(S4))
        c4 = S4 / np.outer(sd4, sd4)
        d["sd4"] = sd4.tolist()
        d["corr_gmst_ohc"] = [float(c4[i, 3]) for i in range(3)]
        d["OHC_post_p50_ZJ"] = rz.w_quantiles(res_p0["OHC_1971_2024_ZJ"], w)["p50"]
        d["post_mean_D2_4d"] = float(np.sum(w * quad))
        results_4d[cname] = d
        print(f"  {cname:34s} | ESS={d['ESS']:5.0f} | OHC_SD={sd4[3]:4.1f} r_T3H={c4[2,3]:+.2f} | aer={d['ERF_aer_p50']:.3f} ECS={d['ECS_p50']:.2f} "
              f"| alr={d['P_alr_15']*100:4.1f}% | D_m20={d['P0_drop_m20_15']*100:4.1f}({d['P0_drop_new_m20_15']*100:4.1f}) "
              f"| H_m20={d['P0_hold_m20_15']*100:4.1f}({d['P0_hold_new_m20_15']*100:4.1f}) | >2={d['P0_drop_pk20']*100:.2f}/{d['P0_hold_pk20']*100:.2f}")

    # Also test adding historical natural-forcing uncertainty to W5 (5 contiguous post-1950 windows)
    print("\n--- W5 (5 Contiguous Post-1950 Windows) + Historical Natural-Forcing Uncertainty ---")
    S5_base = W5 @ (comp176["S_meas_176"] + comp176["C_iv_avg_mean_176"]) @ W5.T
    results_w5_nat = {}
    for wname, S5 in [
        ("W5_Had5_CMIP6_EBM3", S5_base),
        ("W5_plus_nat_coherent", S5_base + nat_cov["S5_nat_coh"]),
        ("W5_plus_nat_decadal_blocks", S5_base + nat_cov["S5_nat_blocks"]),
    ]:
        w5, q5 = rext.weights_from_cov(R5, S5, ll_ohc_co2_aer)
        d5 = rext.summarize_from_weights(w5, prior, aer_25, T25, p0_d_Tfut, p0_h_Tfut)
        d5["post_mean_D2_per_dof"] = float(np.sum(w5 * q5) / 5.0)
        d5["sd5_K"] = np.sqrt(np.diag(S5)).tolist()
        results_w5_nat[wname] = d5
        print(f"  {wname:28s} | ESS={d5['ESS']:5.0f} D2/5={d5['post_mean_D2_per_dof']:.2f} | aer={d5['ERF_aer_p50']:.3f} "
              f"| alr={d5['P_alr_15']*100:4.1f}% | D_m20={d5['P0_drop_m20_15']*100:4.1f}({d5['P0_drop_new_m20_15']*100:4.1f}) "
              f"| H_m20={d5['P0_hold_m20_15']*100:4.1f}({d5['P0_hold_new_m20_15']*100:4.1f})")

    out = {
        "runtime_sec": float(time.time() - t0),
        "N": 200_000,
        "dt_yr": 0.5,
        "top_left_3x3_diff_vs_primary": diff_3x3,
        "cmip6_40_models_4x4_iv": {k: v.tolist() if isinstance(v, np.ndarray) else v for k, v in cmip4.items()},
        "natural_forcing_ebm2_params_C2_med": {
            "lam": med_params[0], "gamma": med_params[1], "C_ml": med_params[2], "C_deep": med_params[3], "eps": med_params[4]
        },
        "natural_forcing_cov": {k: v.tolist() if isinstance(v, np.ndarray) else v for k, v in nat_cov.items()},
        "igcc_ohc_obs_total_earth_sd_ZJ": ohc_obs_igcc,
        "results_4x4_joint_and_nat": results_4d,
        "results_W5_with_nat": results_w5_nat,
    }
    with open(OUT_JSON, "w") as fp:
        json.dump(out, fp, indent=2)
    print(f"\nSaved {OUT_JSON} in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
