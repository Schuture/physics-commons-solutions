#!/usr/bin/env python3
"""
Pillar 1 (Analytical + Monte Carlo + Empirical):
Exact Berkson Historical-Warming Collider Conditioning Theorem verified against
500k-draw linear and nonlinear energy-balance Monte Carlo (including rho0=-0.50
and asymmetric mean-bias sensitivity Delta_0 = T_obs - T_ens_mean), plus
small-sample ABC/likelihood posterior over symmetric rho0 in [-0.7, +0.7] for
BOTH model-level N=18 (9/9) AND family-level N_fam=11 (6/5)!
"""
import os
import numpy as np
import pandas as pd
from scipy import stats, special

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
os.makedirs(OUT_DIR, exist_ok=True)
_TRAPZ = getattr(np, "trapezoid", np.trapz)


def analytical_berkson_gaussian(sigma_a, sigma_c, T0, sigma_oth, rho0=0.0, q_split=0.5):
    """Exact Gaussian Berkson collider conditional correlations for symmetric |U| <= z_q vs |U| > z_q."""
    V_Z = sigma_a**2 + (T0 * sigma_c)**2 + 2.0 * rho0 * T0 * sigma_a * sigma_c + sigma_oth**2
    c_a = sigma_a**2 + rho0 * T0 * sigma_a * sigma_c
    c_c = T0 * (sigma_c**2) + rho0 * sigma_a * sigma_c

    z_q = stats.norm.ppf(0.5 * (1.0 + q_split))
    phi_z = stats.norm.pdf(z_q)
    gamma_in  = 1.0 - (2.0 * z_q * phi_z) / q_split
    gamma_out = 1.0 + (2.0 * z_q * phi_z) / (1.0 - q_split)

    def corr_for_gamma(g):
        va = sigma_a**2 - (1.0 - g) * (c_a**2) / V_Z
        vc = sigma_c**2 - (1.0 - g) * (c_c**2) / V_Z
        cov = rho0 * sigma_a * sigma_c - (1.0 - g) * (c_a * c_c) / V_Z
        return cov / np.sqrt(va * vc)

    return {
        "r_prior": rho0,
        "r_in_band": corr_for_gamma(gamma_in),
        "r_out_band": corr_for_gamma(gamma_out),
        "r_partial_Z": corr_for_gamma(0.0),
        "gamma_in": gamma_in,
        "gamma_out": gamma_out,
    }


def batch_corr(A, B):
    Am = A - A.mean(axis=1, keepdims=True)
    Bm = B - B.mean(axis=1, keepdims=True)
    den = np.sqrt((Am * Am).sum(axis=1) * (Bm * Bm).sum(axis=1))
    return np.where(den > 0, (Am * Bm).sum(axis=1) / den, np.nan)


def verify_berkson_mc_and_nonlinear(n_mc=500000, seed=42):
    rng = np.random.default_rng(seed)
    sigma_a, sigma_c, T0 = 0.34, 0.31, 0.87

    # 1. Exact Berkson theorem verification across rho0 in [0.0, -0.2, -0.4, -0.5, -0.6]
    rows_ver = []
    for rho0 in [0.0, -0.2, -0.4, -0.5, -0.6]:
        for sigma_oth in [0.15, 0.25, 0.35, 0.45]:
            ana = analytical_berkson_gaussian(sigma_a, sigma_c, T0, sigma_oth, rho0=rho0, q_split=0.5)
            cov_m = [[sigma_a**2, rho0 * sigma_a * sigma_c],
                     [rho0 * sigma_a * sigma_c, sigma_c**2]]
            xy = rng.multivariate_normal([0.0, 0.0], cov_m, size=n_mc)
            Fa, lc = xy[:, 0], xy[:, 1]
            eta = rng.normal(0.0, sigma_oth, size=n_mc)
            Z = Fa + T0 * lc + eta
            med = np.median(np.abs(Z))
            r_in_mc  = np.corrcoef(Fa[np.abs(Z) <= med], lc[np.abs(Z) <= med])[0, 1]
            r_out_mc = np.corrcoef(Fa[np.abs(Z) >  med], lc[np.abs(Z) >  med])[0, 1]

            # Exact nonlinear energy balance centered at T_obs = 0.87 K (zero mean bias)
            Fa_nl = -0.88 + Fa
            lc_nl = 0.49 + lc
            F_num = 1.89 + Fa_nl + eta
            den = np.clip(1.65 - lc_nl, 0.3, None)
            dT_nl = F_num / den
            err_nl = np.abs(dT_nl - T0)
            med_nl = np.median(err_nl)
            r_in_nl  = np.corrcoef(Fa_nl[err_nl <= med_nl], lc_nl[err_nl <= med_nl])[0, 1]
            r_out_nl = np.corrcoef(Fa_nl[err_nl >  med_nl], lc_nl[err_nl >  med_nl])[0, 1]

            rows_ver.append({
                "rho0": rho0, "sigma_oth": sigma_oth,
                "r_in_ana": ana["r_in_band"], "r_in_mc": r_in_mc, "r_in_nonlin": r_in_nl,
                "r_out_ana": ana["r_out_band"], "r_out_mc": r_out_mc, "r_out_nonlin": r_out_nl,
                "r_partial_ana": ana["r_partial_Z"],
                "max_ana_mc_err": max(abs(ana["r_in_band"] - r_in_mc), abs(ana["r_out_band"] - r_out_mc)),
            })
    df_v = pd.DataFrame(rows_ver)
    df_v.to_csv(os.path.join(OUT_DIR, "berkson_theorem_verification.csv"), index=False)
    print("=== Exact Berkson Conditioning Theorem vs Linear & Nonlinear EBM MC (500k) ===")
    print(df_v[df_v["sigma_oth"] == 0.25].to_string(index=False, float_format=lambda x: f"{x:+.4f}"))
    assert df_v["max_ana_mc_err"].max() < 0.008, "MC verification drift too large!"

    # 2. Asymmetric mean-bias sensitivity (Delta_0 = T_obs - T_ens_mean in [0.0, 0.1, 0.2, 0.3, 0.4] K, rho0=0)
    bias_rows = []
    xy0 = rng.multivariate_normal([0.0, 0.0], [[sigma_a**2, 0.0], [0.0, sigma_c**2]], size=n_mc)
    Fa0, lc0 = -0.88 + xy0[:, 0], 0.49 + xy0[:, 1]
    eta0 = rng.normal(0.0, 0.25, size=n_mc)
    den0 = np.clip(1.65 - lc0, 0.3, None)
    for d_bias in [0.00, 0.10, 0.20, 0.30, 0.35, 0.40]:
        # Target mean dT_ens = 0.87 - d_bias
        F_base = (0.87 - d_bias) * (1.65 - 0.49) + 0.88
        dT_b = (F_base + Fa0 + eta0) / den0
        err_b = np.abs(dT_b - T0)
        med_b = np.median(err_b)
        r_in_b  = np.corrcoef(Fa0[err_b <= med_b], lc0[err_b <= med_b])[0, 1]
        r_out_b = np.corrcoef(Fa0[err_b >  med_b], lc0[err_b >  med_b])[0, 1]
        bias_rows.append({"cold_bias_K": d_bias, "r_in_nonlin": r_in_b, "r_out_nonlin": r_out_b})
    df_bias = pd.DataFrame(bias_rows)
    df_bias.to_csv(os.path.join(OUT_DIR, "berkson_asymmetric_bias_sensitivity.csv"), index=False)
    print("\n=== Asymmetric Ensemble Mean-Bias Sensitivity (rho0=0, sigma_oth=0.25, 500k) ===")
    print(df_bias.to_string(index=False, float_format=lambda x: f"{x:+.4f}"))

    # 3. Vectorized Small-Sample Nonlinear EBM ABC Posterior over SYMMETRIC rho0 in [-0.7, +0.7]
    #    Run BOTH with MPI-ESM-1-2-HAM (model-level N=18 9/9, family-level N_fam=11 6/5)
    #    AND without MPI-ESM-1-2-HAM (model-level N=17 9/8, family-level N_fam=10 5/5 & 6/4),
    #    plus refitted-moment and bandwidth/noise sensitivity checks!
    N_sim = 50000
    rho_grid = [round(x, 1) for x in np.linspace(-0.7, 0.7, 15)]

    def run_small_sample(n_tot, n_in, obs_rall, obs_rin, obs_rout, tag,
                         sa=sigma_a, sc=sigma_c, ma=-0.88, mc=0.49, F_base=1.66,
                         s_oth=0.25, bw=0.12):
        ss_rows = []
        for rho0 in rho_grid:
            z1 = rng.standard_normal((N_sim, n_tot))
            z2 = rng.standard_normal((N_sim, n_tot))
            Fa = sa * z1
            lc = sc * (rho0 * z1 + np.sqrt(1.0 - rho0**2) * z2)
            eta = rng.normal(0.0, s_oth, size=(N_sim, n_tot))
            # Nonlinear EBM matched to CMIP6 RFMIP cold bias (~0.20 K below obs=0.87 K)
            dT = (F_base + (ma + Fa) + eta) / np.clip(1.65 - (mc + lc), 0.3, None)
            order = np.argsort(np.abs(dT - 0.87), axis=1)
            ridx = np.arange(N_sim)[:, None]
            Fa_s = Fa[ridx, order]
            lc_s = lc[ridx, order]
            r_all_s = batch_corr(Fa, lc)
            r_in_s  = batch_corr(Fa_s[:, :n_in], lc_s[:, :n_in])
            r_out_s = batch_corr(Fa_s[:, n_in:], lc_s[:, n_in:])
            lik_all = np.mean(np.exp(-0.5 * ((r_all_s - obs_rall) / bw) ** 2))
            lik_joint = np.mean(np.exp(-0.5 * (((r_in_s - obs_rin) / bw) ** 2 + ((r_out_s - obs_rout) / bw) ** 2)))
            ss_rows.append({
                "sample": tag, "N": n_tot, "n_in": n_in, "n_out": n_tot - n_in, "rho0": rho0,
                "r_all_med": np.median(r_all_s),
                "r_in_med": np.median(r_in_s), "r_in_p05": np.percentile(r_in_s, 5), "r_in_p95": np.percentile(r_in_s, 95),
                "r_out_med": np.median(r_out_s), "r_out_p05": np.percentile(r_out_s, 5), "r_out_p95": np.percentile(r_out_s, 95),
                "P_rall_ge_obs": np.mean(r_all_s >= obs_rall),
                "P_rin_le_obs": np.mean(r_in_s <= obs_rin),
                "P_rout_ge_obs": np.mean(r_out_s >= obs_rout),
                "P_gap_ge_obs": np.mean((r_out_s - r_in_s) >= (obs_rout - obs_rin)),
                "lik_all": lik_all, "lik_joint_inout": lik_joint,
            })
        df_s = pd.DataFrame(ss_rows)
        df_s["post_joint_flat_prior"] = df_s["lik_joint_inout"] / df_s["lik_joint_inout"].sum()
        df_s["post_all_flat_prior"] = df_s["lik_all"] / df_s["lik_all"].sum()
        return df_s

    df_n18 = run_small_sample(18, 9, -0.086, -0.622, +0.420, "CMIP6_RFMIP_N18")
    df_n11 = run_small_sample(11, 6, +0.133, -0.311, +0.315, "CMIP6_Family_N11")
    # Without MPI-ESM-1-2-HAM (same likelihood parameters for exact apples-to-apples comparison)
    df_n17_noham = run_small_sample(17, 9, -0.427, -0.622, -0.112, "CMIP6_RFMIP_N17_noHAM")
    df_n10_noham = run_small_sample(10, 5, -0.389, -0.302, -0.380, "CMIP6_Family_N10_noHAM_5_5")

    df_n18.to_csv(os.path.join(OUT_DIR, "berkson_small_sample_N18.csv"), index=False)
    df_n11.to_csv(os.path.join(OUT_DIR, "berkson_small_sample_N11_fam.csv"), index=False)
    df_n17_noham.to_csv(os.path.join(OUT_DIR, "berkson_small_sample_N17_noHAM.csv"), index=False)
    df_n10_noham.to_csv(os.path.join(OUT_DIR, "berkson_small_sample_N10_fam_noHAM.csv"), index=False)

    # Refitted-moment, specification, and hierarchical nuisance-marginalized sensitivity checks
    def run_small_sample_hierarchical(n_tot, n_in, obs_rall, obs_rin, obs_rout, tag, n_sim_h=60000):
        ss_rows = []
        for rho0 in rho_grid:
            sa_h = rng.uniform(0.28, 0.38, size=(n_sim_h, 1))
            sc_h = rng.uniform(0.22, 0.36, size=(n_sim_h, 1))
            soth_h = rng.uniform(0.15, 0.40, size=(n_sim_h, 1))
            dbias_h = rng.uniform(0.00, 0.35, size=(n_sim_h, 1))
            F_base_h = (0.87 - dbias_h) * (1.65 - 0.49) + 0.88
            z1 = rng.standard_normal((n_sim_h, n_tot))
            z2 = rng.standard_normal((n_sim_h, n_tot))
            Fa = sa_h * z1
            lc = sc_h * (rho0 * z1 + np.sqrt(1.0 - rho0**2) * z2)
            eta = soth_h * rng.standard_normal((n_sim_h, n_tot))
            dT = (F_base_h + (-0.88 + Fa) + eta) / np.clip(1.65 - (0.49 + lc), 0.3, None)
            order = np.argsort(np.abs(dT - 0.87), axis=1)
            ridx = np.arange(n_sim_h)[:, None]
            Fa_s, lc_s = Fa[ridx, order], lc[ridx, order]
            r_all_s = batch_corr(Fa, lc)
            r_in_s  = batch_corr(Fa_s[:, :n_in], lc_s[:, :n_in])
            r_out_s = batch_corr(Fa_s[:, n_in:], lc_s[:, n_in:])
            bw = 0.12
            lik_all = np.mean(np.exp(-0.5 * ((r_all_s - obs_rall) / bw) ** 2))
            lik_joint = np.mean(np.exp(-0.5 * (((r_in_s - obs_rin) / bw) ** 2 + ((r_out_s - obs_rout) / bw) ** 2)))
            ss_rows.append({
                "sample": tag, "N": n_tot, "n_in": n_in, "n_out": n_tot - n_in, "rho0": rho0,
                "P_rall_ge_obs": np.mean(r_all_s >= obs_rall),
                "P_rout_ge_obs": np.mean(r_out_s >= obs_rout),
                "P_gap_ge_obs": np.mean((r_out_s - r_in_s) >= (obs_rout - obs_rin)),
                "lik_all": lik_all, "lik_joint_inout": lik_joint,
            })
        df_s = pd.DataFrame(ss_rows)
        df_s["post_joint_flat_prior"] = df_s["lik_joint_inout"] / df_s["lik_joint_inout"].sum()
        df_s["post_all_flat_prior"] = df_s["lik_all"] / df_s["lik_all"].sum()
        return df_s

    sens_cases = [
        ("N18_withHAM_base",         df_n18),
        ("N17_noHAM_base",           df_n17_noham),
        ("N17_noHAM_refit_moments",  run_small_sample(17, 9, -0.427, -0.622, -0.112, "N17_noHAM_refit", sa=0.304, sc=0.250, ma=-0.908, mc=0.529, F_base=1.64)),
        ("N17_noHAM_bw008",          run_small_sample(17, 9, -0.427, -0.622, -0.112, "N17_noHAM_bw008", bw=0.08)),
        ("N17_noHAM_bw018",          run_small_sample(17, 9, -0.427, -0.622, -0.112, "N17_noHAM_bw018", bw=0.18)),
        ("N17_noHAM_soth015",        run_small_sample(17, 9, -0.427, -0.622, -0.112, "N17_noHAM_soth015", s_oth=0.15)),
        ("N17_noHAM_soth035",        run_small_sample(17, 9, -0.427, -0.622, -0.112, "N17_noHAM_soth035", s_oth=0.35)),
        ("N18_withHAM_hierarchical", run_small_sample_hierarchical(18, 9, -0.086, -0.622, +0.420, "N18_withHAM_hier")),
        ("N17_noHAM_hierarchical",   run_small_sample_hierarchical(17, 9, -0.427, -0.622, -0.112, "N17_noHAM_hier")),
        ("Nfam11_withHAM_base",      df_n11),
        ("Nfam10_noHAM_5_5",         df_n10_noham),
        ("Nfam10_noHAM_6_4",         run_small_sample(10, 6, -0.389, -0.311, -0.413, "CMIP6_Family_N10_noHAM_6_4")),
        ("Nfam11_withHAM_hier",      run_small_sample_hierarchical(11, 6, +0.133, -0.311, +0.315, "Nfam11_withHAM_hier")),
        ("Nfam10_noHAM_hier",        run_small_sample_hierarchical(10, 5, -0.389, -0.302, -0.380, "Nfam10_noHAM_hier")),
        # Empirically calibrated larger sigma_oth (matching CMIP5+6 R2=0.38 -> 0.65 W/m2 & CMIP6 R2=0.27 -> 1.00 W/m2)
        ("N18_withHAM_soth065",      run_small_sample(18, 9, -0.086, -0.622, +0.420, "N18_withHAM_soth065", s_oth=0.65)),
        ("N17_noHAM_soth065",        run_small_sample(17, 9, -0.427, -0.622, -0.112, "N17_noHAM_soth065", s_oth=0.65)),
        ("N18_withHAM_soth100",      run_small_sample(18, 9, -0.086, -0.622, +0.420, "N18_withHAM_soth100", s_oth=1.00)),
        ("N17_noHAM_soth100",        run_small_sample(17, 9, -0.427, -0.622, -0.112, "N17_noHAM_soth100", s_oth=1.00)),
        # Combined CMIP5+6 interactive-AIE ensemble (with HAM, without HAM, without HAM+IPSL-CM5A-LR)
        ("CMIP56_N25_withHAM",       run_small_sample(25, 13, +0.076, -0.485, +0.658, "CMIP56_N25_withHAM", sa=0.314, sc=0.328, ma=-0.907, mc=0.483, F_base=1.712, s_oth=0.25)),
        ("CMIP56_N24_noHAM",         run_small_sample(24, 12, -0.099, -0.502, +0.360, "CMIP56_N24_noHAM",   sa=0.300, sc=0.300, ma=-0.885, mc=0.513, F_base=1.684, s_oth=0.25)),
        ("CMIP56_N24_noHAM_soth065", run_small_sample(24, 12, -0.099, -0.502, +0.360, "CMIP56_N24_noHAM_soth065", sa=0.300, sc=0.300, ma=-0.885, mc=0.513, F_base=1.684, s_oth=0.65)),
        ("CMIP56_N23_noHAM_noIPSL5", run_small_sample(23, 12, -0.324, -0.502, -0.101, "CMIP56_N23_noHAM_noIPSL5", sa=0.282, sc=0.276, ma=-0.909, mc=0.487, F_base=1.699, s_oth=0.25)),
    ]
    sum_rows = []
    for lbl, d in sens_cases:
        r5 = d[np.isclose(d["rho0"], -0.5)].iloc[0]
        sum_rows.append({
            "case": lbl,
            "N": int(d["N"].iloc[0]), "n_in": int(d["n_in"].iloc[0]), "n_out": int(d["n_out"].iloc[0]),
            "peak_rho0": float(d.loc[d["post_joint_flat_prior"].idxmax(), "rho0"]),
            "post_P_le_m05": float(d[d["rho0"] <= -0.5]["post_joint_flat_prior"].sum()),
            "post_P_le_m06": float(d[d["rho0"] <= -0.6]["post_joint_flat_prior"].sum()),
            "post_all_P_le_m05": float(d[d["rho0"] <= -0.5]["post_all_flat_prior"].sum()),
            "P_rall_at_m05": float(r5["P_rall_ge_obs"]),
            "P_rout_at_m05": float(r5["P_rout_ge_obs"]),
            "P_gap_at_m05": float(r5["P_gap_ge_obs"]),
        })
    df_sum = pd.DataFrame(sum_rows)
    df_sum.to_csv(os.path.join(OUT_DIR, "berkson_mpi_ham_sensitivity_summary.csv"), index=False)

    print("\n=== Small-Sample Berkson Likelihood Summary (With vs Without MPI-ESM-1-2-HAM) ===")
    print(df_sum.to_string(index=False, float_format=lambda x: f"{x:+.3f}" if abs(x) < 2 else f"{x:.0f}"))

    # 4. Exact Analytical Hotelling (1953) Sample-Correlation Posterior (Zero ABC, Zero EBM)
    def exact_corr_post(r_obs, n, lo, hi, prior_kind="flat"):
        rhos = np.linspace(lo + 1e-4, hi - 1e-4, 4001)
        log_lik = (
            0.5 * (n - 1) * np.log(1.0 - rhos**2)
            - (n - 1.5) * np.log(1.0 - rhos * r_obs)
            + np.log(special.hyp2f1(0.5, 0.5, n - 0.5, 0.5 * (1.0 + rhos * r_obs)))
        )
        if prior_kind == "jeffreys":
            log_lik = log_lik - np.log(1.0 - rhos**2)
        elif prior_kind == "beta22":
            log_lik = log_lik + np.log(1.0 - rhos**2)
        log_lik -= np.max(log_lik)
        lik = np.exp(log_lik)
        post = lik / _TRAPZ(lik, rhos)
        cdf = np.concatenate([[0.0], np.cumsum(0.5 * (post[:-1] + post[1:]) * np.diff(rhos))])
        return {
            "mode_rho0": float(rhos[np.argmax(post)]),
            "cri95_lo": float(rhos[np.searchsorted(cdf, 0.025)]),
            "cri95_hi": float(rhos[np.searchsorted(cdf, 0.975)]),
            "P_le_m05": float(_TRAPZ(post[rhos <= -0.5], rhos[rhos <= -0.5])),
            "P_le_m03": float(_TRAPZ(post[rhos <= -0.3], rhos[rhos <= -0.3])),
        }

    ex_rows = []
    for lbl, r_obs, n in [
        ("CMIP6_N19_withHAM", -0.097779, 19),
        ("CMIP6_N18_noHAM",   -0.428979, 18),
        ("CMIP6_Fam11_withHAM", +0.151757, 11),
        ("CMIP6_Fam10_noHAM",   -0.377272, 10),
        ("CMIP56_AIE_N26_withHAM", +0.060109, 26),
        ("CMIP56_AIE_N25_noHAM",   -0.112808, 25),
        ("CMIP56_AIE_Fam12_withHAM", +0.478313, 12),
        ("CMIP56_AIE_Fam11_noHAM",   +0.118678, 11),
        ("CMIP6_NetTot_N19_withHAM", +0.137974, 19),
        ("CMIP6_NetTot_N18_noHAM",   -0.026800, 18),
        ("CMIP6_SW_N19_withHAM",     -0.053726, 19),
        ("CMIP6_SW_N18_noHAM",       -0.187306, 18),
        ("CMIP6_SW_Fam10_noHAM",     -0.143026, 10),
    ]:
        priors = [("flat_[-1,+1]", -1.0, 1.0, "flat"), ("flat_[-0.7,+0.7]", -0.7, 0.7, "flat")]
        if lbl in ("CMIP6_N19_withHAM", "CMIP6_N18_noHAM", "CMIP6_Fam11_withHAM", "CMIP6_Fam10_noHAM"):
            priors += [("jeffreys_[-1,+1]", -1.0, 1.0, "jeffreys"), ("beta22_[-1,+1]", -1.0, 1.0, "beta22")]
        for pr_lbl, lo, hi, pk in priors:
            ex_rows.append({"sample": lbl, "prior": pr_lbl, "N": n, "r_obs": r_obs, **exact_corr_post(r_obs, n, lo, hi, pk)})
    df_ex = pd.DataFrame(ex_rows)
    df_ex.to_csv(os.path.join(OUT_DIR, "berkson_exact_correlation_posterior.csv"), index=False)
    print("\n=== Exact Analytical Hotelling Correlation Posterior (Zero ABC / Zero EBM) ===")
    print(df_ex[df_ex["prior"] == "flat_[-1,+1]"][["sample", "N", "r_obs", "mode_rho0", "cri95_lo", "cri95_hi", "P_le_m05"]].to_string(
        index=False, float_format=lambda x: f"{x:+.3f}" if abs(x) < 2 else f"{x:.0f}"
    ))


def verify_berkson_monotonicity_theorem(n_check=50000, seed=20270104):
    """
    Verify the exact derivative identity dr/dgamma = (1-rho0^2)*P(gamma) / (2*V_Z^2*(D_a*D_c)^(3/2)),
    the sufficient condition rho0 >= -min(a/b, b/a) (c_a >= 0, c_c >= 0) for r_in < rho0 < r_out,
    its coverage of the CMIP6 prior grid [-0.7, +0.7], and the reversal counterexample when rho0 < -min(a/b, b/a).
    """
    rng = np.random.default_rng(seed)
    # 1. Derivative identity against central finite differences
    max_rel = 0.0
    for _ in range(1000):
        a = float(np.exp(rng.uniform(-3.0, 3.0)))
        b = float(np.exp(rng.uniform(-3.0, 3.0)))
        rho0 = float(rng.uniform(-0.95, 0.95))
        soth = float(rng.uniform(0.0, 3.0))
        g = float(rng.uniform(0.01, 5.0))
        V0 = a**2 + 2.0 * rho0 * a * b + b**2
        VZ = V0 + soth**2
        ra = (a + rho0 * b) / np.sqrt(VZ)
        rc = (b + rho0 * a) / np.sqrt(VZ)

        def r_of_g(gv):
            t = 1.0 - gv
            return (rho0 - t * ra * rc) / np.sqrt((1.0 - t * ra**2) * (1.0 - t * rc**2))

        eps = 1e-6
        dr_num = (r_of_g(g + eps) - r_of_g(g - eps)) / (2.0 * eps)
        P_g = a * b * (1.0 - rho0**2) * V0 + (soth**2) * (2.0 * a * b + rho0 * (a**2 + b**2)) + g * (a + rho0 * b) * (b + rho0 * a) * V0
        Da = 1.0 - (1.0 - g) * ra**2
        Dc = 1.0 - (1.0 - g) * rc**2
        dr_ana = (1.0 - rho0**2) * P_g / (2.0 * (VZ**2) * ((Da * Dc) ** 1.5))
        max_rel = max(max_rel, abs(dr_num - dr_ana) / max(1.0, abs(dr_ana)))
    assert max_rel < 1e-8, f"Derivative identity mismatch: {max_rel}"

    # 2. Zero violations of r(0) < r_in < rho0 < r_out under rho0 >= -min(a/b, b/a),
    #    testing interior draws, boundary rho0 = -m, sigma_oth = 0, a = b, and multiple quantiles q
    aa = np.exp(rng.uniform(-4.0, 4.0, n_check))
    bb = np.exp(rng.uniform(-4.0, 4.0, n_check))
    so = np.exp(rng.uniform(-6.0, 4.0, n_check))
    rh = rng.uniform(-0.999, 0.999, n_check)
    m_bal = np.minimum(aa / bb, bb / aa)
    keep = rh >= -m_bal
    aa, bb, so, rh = aa[keep], bb[keep], so[keep], rh[keep]
    # Append explicit boundary edge cases (sigma_oth=0, rho0=-m, a=b)
    aa_e = np.array([1.0, 1.0, 0.5, 1.0, 0.34, 0.304])
    bb_e = np.array([0.5, 0.5, 1.0, 1.0, 0.87 * 0.31, 0.87 * 0.250])
    so_e = np.array([0.0, 0.25, 0.0, 0.0, 0.0, 0.0])
    rh_e = np.array([-0.5, -0.5, -0.5, -0.9, -0.87 * 0.31 / 0.34, -0.87 * 0.250 / 0.304])
    aa = np.concatenate([aa, aa_e])
    bb = np.concatenate([bb, bb_e])
    so = np.concatenate([so, so_e])
    rh = np.concatenate([rh, rh_e])
    VZ = aa**2 + bb**2 + 2.0 * rh * aa * bb + so**2
    ra = (aa + rh * bb) / np.sqrt(VZ)
    rc = (bb + rh * aa) / np.sqrt(VZ)
    r_0 = (rh - ra * rc) / np.sqrt((1.0 - ra**2) * (1.0 - rc**2))
    assert np.all(r_0 < rh), "Partial-correlation limit gamma=0 violated!"
    for q_val in (0.1, 0.25, 0.5, 0.75, 0.9):
        zq = stats.norm.ppf(0.5 * (1.0 + q_val))
        phi_q = stats.norm.pdf(zq)
        g_in = 1.0 - 2.0 * zq * phi_q / q_val
        g_out = 1.0 + 2.0 * zq * phi_q / (1.0 - q_val)
        r_in = (rh - (1.0 - g_in) * ra * rc) / np.sqrt((1.0 - (1.0 - g_in) * ra**2) * (1.0 - (1.0 - g_in) * rc**2))
        r_out = (rh - (1.0 - g_out) * ra * rc) / np.sqrt((1.0 - (1.0 - g_out) * ra**2) * (1.0 - (1.0 - g_out) * rc**2))
        assert np.all(r_0 < r_in) and np.all(r_in < rh) and np.all(rh < r_out), f"Sufficient condition violated at q={q_val}!"

    # 3. Verify reversal regime counterexample (sigma_a=1, T0*sigma_c=0.1, sigma_oth=0.25, rho0=-0.5)
    cex = analytical_berkson_gaussian(sigma_a=1.0, sigma_c=0.1 / 0.87, T0=0.87, sigma_oth=0.25, rho0=-0.5, q_split=0.5)
    assert cex["r_in_band"] > -0.5 > cex["r_out_band"], "Counterexample did not reverse both inequalities!"
    print("\n=== Berkson Monotonicity Sufficient Condition & Reversal Verification ===")
    print(f"  dr/dgamma identity max rel. err (1000 random draws) = {max_rel:.2e}")
    print(f"  Sufficient condition rho0 >= -min(a/b,b/a) tested on {len(rh)} draws: 0 violations")
    print(f"  CMIP6 thresholds: with HAM -m={-min(0.34/(0.87*0.31), (0.87*0.31)/0.34):.4f}, "
          f"without HAM -m={-min(0.304/(0.87*0.250), (0.87*0.250)/0.304):.4f} (both cover [-0.7, +0.7])")
    print(f"  Reversal check (a=1, b=0.1, s_oth=0.25, rho0=-0.5; -m=-0.10): "
          f"r_in={cex['r_in_band']:+.4f} > -0.5000 > r_out={cex['r_out_band']:+.4f}")


if __name__ == "__main__":
    verify_berkson_mc_and_nonlinear()
    verify_berkson_monotonicity_theorem()
