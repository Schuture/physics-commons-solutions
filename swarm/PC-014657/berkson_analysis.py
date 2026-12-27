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
from scipy import stats

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
os.makedirs(OUT_DIR, exist_ok=True)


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
    #    Run BOTH exact model-level N=18 (9/9, obs r_all=-0.086, r_in=-0.622, r_out=+0.420)
    #    AND direct family-level N_fam=11 (6/5, obs r_all=+0.133, r_in=-0.311, r_out=+0.315)!
    N_sim = 50000
    rho_grid = [round(x, 1) for x in np.linspace(-0.7, 0.7, 15)]

    def run_small_sample(n_tot, n_in, obs_rall, obs_rin, obs_rout, tag):
        ss_rows = []
        for rho0 in rho_grid:
            z1 = rng.standard_normal((N_sim, n_tot))
            z2 = rng.standard_normal((N_sim, n_tot))
            Fa = sigma_a * z1
            lc = sigma_c * (rho0 * z1 + np.sqrt(1.0 - rho0**2) * z2)
            eta = rng.normal(0.0, 0.25, size=(N_sim, n_tot))
            # Nonlinear EBM matched to CMIP6 RFMIP cold bias (~0.20 K below obs=0.87 K)
            dT = (1.66 + (-0.88 + Fa) + eta) / np.clip(1.65 - (0.49 + lc), 0.3, None)
            order = np.argsort(np.abs(dT - 0.87), axis=1)
            ridx = np.arange(N_sim)[:, None]
            Fa_s = Fa[ridx, order]
            lc_s = lc[ridx, order]
            r_all_s = batch_corr(Fa, lc)
            r_in_s  = batch_corr(Fa_s[:, :n_in], lc_s[:, :n_in])
            r_out_s = batch_corr(Fa_s[:, n_in:], lc_s[:, n_in:])
            bw = 0.12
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
        return df_s

    df_n18 = run_small_sample(18, 9, -0.086, -0.622, +0.420, "CMIP6_RFMIP_N18")
    df_n11 = run_small_sample(11, 6, +0.133, -0.311, +0.315, "CMIP6_Family_N11")
    df_n18.to_csv(os.path.join(OUT_DIR, "berkson_small_sample_N18.csv"), index=False)
    df_n11.to_csv(os.path.join(OUT_DIR, "berkson_small_sample_N11_fam.csv"), index=False)

    print("\n=== Small-Sample Berkson Likelihood (Model-level N=18, 9/9, symmetric rho0 in [-0.7,+0.7]) ===")
    print(df_n18[["rho0", "r_in_med", "r_out_med", "P_rall_ge_obs", "P_rout_ge_obs", "P_gap_ge_obs", "post_joint_flat_prior"]].to_string(
        index=False, float_format=lambda x: f"{x:+.3f}"
    ))
    print(f"  N=18 cumulative posterior P(rho0 <= -0.5) = {df_n18[df_n18['rho0'] <= -0.5]['post_joint_flat_prior'].sum():.3f}")
    print("\n=== Small-Sample Berkson Likelihood (Family-level N_fam=11, 6/5, symmetric rho0 in [-0.7,+0.7]) ===")
    print(df_n11[["rho0", "r_in_med", "r_out_med", "P_rall_ge_obs", "P_rout_ge_obs", "P_gap_ge_obs", "post_joint_flat_prior"]].to_string(
        index=False, float_format=lambda x: f"{x:+.3f}"
    ))
    print(f"  N_fam=11 cumulative posterior P(rho0 <= -0.5) = {df_n11[df_n11['rho0'] <= -0.5]['post_joint_flat_prior'].sum():.3f}")


if __name__ == "__main__":
    verify_berkson_mc_and_nonlinear()
