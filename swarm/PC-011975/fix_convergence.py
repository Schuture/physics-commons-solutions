#!/usr/bin/env python3
"""Reproduce the original exploratory two-stage chains and calibration subset.
These are separate from the multi-start results in experiment_c.py and
relocation.py. The old unconverged PSD chain is no longer used.
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.stats import kstest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import lisa_model as lm
import samplers as sp
import run_experiments as rexp

DATA_DIR = HERE / "data"


def two_stage_rwmh(logp_fn, x_map, cov, n_chains=4, n_steps=6000, burn=2000, seed=101):
    """4-chain RWMH with two-stage burn-in covariance adaptation for tight high-d mixing."""
    # First run short pilot to capture exact nonlinear covariance (stopped before final sampling!)
    pilot = sp.preconditioned_rwmh(
        logp_fn, x_map, cov, n_chains=2, n_steps=800, burn=400, seed=seed, adapt_burn=True
    )
    emp_cov = np.cov(pilot["samples"], rowvar=False)
    emp_cov = 0.5 * (emp_cov + emp_cov.T)
    mix_cov = 0.85 * emp_cov + 0.15 * cov
    # Final strictly stationary Markov chains (NO adaptation during saved steps!)
    return sp.preconditioned_rwmh(
        logp_fn, x_map, mix_cov, n_chains=n_chains, n_steps=n_steps, burn=burn, seed=seed + 10, adapt_burn=False
    )


def main():
    t0 = time.perf_counter()
    out = {}

    # --- 1. Exploratory 4-chain RWMH on flagship 2-MBHB (d=23) and 3-MBHB (d=34) ---
    print("=== 1. Exploratory 4-chain RWMH (2-stage covariance) ===")
    t_obs, df, freqs = rexp.make_grid(5.0, 4.0e-4, 2.0e-2)
    s_ae, s_t = lm.noise_psd_aet(freqs, gal_on=True)
    p1, p2, p3, _ = rexp.canonical_sources(t_obs, dtc_2=50.0, dtc_3=5.0, dl_scale=0.2)
    noise = lm.generate_noise_aet(np.random.default_rng(1001), s_ae, s_t, df)

    conv_cases = {}
    for cname, mlist in [("2MBHB_df220_5sig", [p1, p2]), ("3MBHB_df220_5sig", [p1, p2, p3])]:
        _, Gn, sc, drv = rexp.build_mbhb_fisher(freqs, s_ae, s_t, df, mlist, ["df_220"])
        idx_c = list(range(12, 12 + 11 * (len(mlist) - 1)))
        rf = lm.duque_gair_ratios(Gn, [0], list(range(1, 12)), idx_c)
        sig_gf = float(rf["sig_cv"][0] / sc[0])
        val_inj = 5.0 * sig_gf
        d = tuple(
            noise[c] + lm.mbhb_tdi_demod(freqs, mlist[0], tgr={"df_220": val_inj})[c]
            + sum(lm.mbhb_tdi_demod(freqs, pm)[c] for pm in mlist[1:])
            for c in range(3)
        )
        lo_gf, hi_gf = rexp.make_bounds_multi(mlist, ["df_220"])
        xm_gf, cov_gf, _, lp_gf, _, _ = rexp.fast_gn_map_and_cov(
            d, freqs, df, s_ae, s_t, mlist, ["df_220"], np.array([val_inj]), prior_lo=lo_gf, prior_hi=hi_gf
        )
        n_st = 3500 if len(mlist) == 2 else 3500
        rs = two_stage_rwmh(lp_gf, xm_gf, cov_gf, n_chains=4, n_steps=n_st, burn=1000, seed=31)
        # Also run exploratory GR-only chain for Eq.(78) check on 3-MBHB
        eq78_res = None
        if len(mlist) == 3:
            lo_gr, hi_gr = rexp.make_bounds_multi(mlist, [])
            xm_gr, cov_gr, _, lp_gr, unpack_gr, _ = rexp.fast_gn_map_and_cov(
                d, freqs, df, s_ae, s_t, mlist, [], np.zeros(0), prior_lo=lo_gr, prior_hi=hi_gr
            )
            rs_gr = two_stage_rwmh(lp_gr, xm_gr, cov_gr, n_chains=4, n_steps=2500, burn=900, seed=51)
            _, ml_gr = unpack_gr(xm_gr)
            _, Gn_gr, sc_gr, d_gr = rexp.build_mbhb_fisher(freqs, s_ae, s_t, df, ml_gr, ["df_220"])
            G_vv = Gn_gr[1:12, 1:12]; G_bv = Gn_gr[0, 1:12]
            cv = np.linalg.solve(G_vv, G_bv)
            uA = d_gr[0][0] / sc_gr[0]; uE = d_gr[0][1] / sc_gr[0]; uT = d_gr[0][2] / sc_gr[0]
            for j in range(11):
                uA = uA - cv[j] * (d_gr[1 + j][0] / sc_gr[1 + j])
                uE = uE - cv[j] * (d_gr[1 + j][1] / sc_gr[1 + j])
                uT = uT - cv[j] * (d_gr[1 + j][2] / sc_gr[1 + j])
            gbv = float(lm.inner_product((uA, uE, uT), (uA, uE, uT), s_ae, s_t, df))
            idx_sub = np.linspace(0, len(rs_gr["samples"]) - 1, 400, dtype=int)
            hc = []
            for si in idx_sub:
                _, mls = unpack_gr(rs_gr["samples"][si])
                h2s = lm.mbhb_tdi_demod(freqs, mls[1])
                h3s = lm.mbhb_tdi_demod(freqs, mls[2])
                hc.append((h2s[0] + h3s[0], h2s[1] + h3s[1], h2s[2] + h3s[2]))
            eq78_res = sp.posterior_masking_estimate_eq78((uA, uE, uT), gbv, hc, s_ae, s_t, df, lm.inner_product)
            eq78_res["gr_rhat_tgr_proxy_max"] = float(np.nanmax(rs_gr["rhat"]))
            eq78_res["gr_ess_min"] = float(np.min(rs_gr["ess"]))

        conv_cases[cname] = {
            "dim": len(xm_gf),
            "n_chains": 4,
            "n_steps_per_chain": n_st,
            "burn": 1000,
            "injected": val_inj,
            "R_fisher": rf["R_dir"],
            "sig_fisher": sig_gf,
            "map_mean": float(xm_gf[0]),
            "map_std": float(math.sqrt(cov_gf[0, 0])),
            "mcmc_mean": float(np.mean(rs["samples"][:, 0])),
            "mcmc_std": float(np.std(rs["samples"][:, 0])),
            "rhat_tgr": float(rs["rhat"][0]),
            "rhat_max": float(np.nanmax(rs["rhat"])),
            "rhat_med": float(np.nanmedian(rs["rhat"])),
            "tau_tgr": float(rs["tau_int"][0]),
            "ess_tgr": float(rs["ess"][0]),
            "ess_min": float(np.min(rs["ess"])),
            "acc_rate": rs["acc_rate"],
            "eq78_estimate": eq78_res,
        }
        c = conv_cases[cname]
        print(f"  {cname}: d={c['dim']} | inj={val_inj:.4e} | MCMC={c['mcmc_mean']:+.4e}±{c['mcmc_std']:.3e} | Fisher_sig={sig_gf:.3e} | Rhat_tgr={c['rhat_tgr']:.4f} Rhat_max={c['rhat_max']:.4f} ESS_tgr={c['ess_tgr']:.0f} ESS_min={c['ess_min']:.0f} acc={c['acc_rate']:.3f}")
        if eq78_res is not None:
            print(f"    Eq.(78) exploratory GR chain: R_hat={eq78_res['R_hat']:.3f}±{eq78_res['rel_err_mc']:.3f} vs R_fish={rf['R_dir']:.3f} (GR Rhat_max={eq78_res['gr_rhat_tgr_proxy_max']:.4f}, ESS_min={eq78_res['gr_ess_min']:.0f})")
    out["exploratory_mcmc"] = conv_cases

    # --- 2. Approximate GF calibration check (nonlinear GN-MAP/Fisher vs PP-MAP/Fisher across N=50 realizations) ---
    print("=== 2. Approximate calibration check (3-MBHB df_220, N=50/amp, short Gauss-Newton + Fisher) ===")
    _, Gn3, sc3, _ = rexp.build_mbhb_fisher(freqs, s_ae, s_t, df, [p1, p2, p3], ["df_220"])
    rf3 = lm.duque_gair_ratios(Gn3, [0], list(range(1, 12)), list(range(12, 34)))
    sig_gf3 = float(rf3["sig_cv"][0] / sc3[0])
    R3 = rf3["R_dir"]
    lo_gf, hi_gf = rexp.make_bounds_multi([p1, p2, p3], ["df_220"])
    lo_gr, hi_gr = rexp.make_bounds_multi([p1, p2, p3], [])
    lo_pp, hi_pp = rexp.make_bounds_multi([p1], ["df_220"])
    h2_0 = lm.mbhb_tdi_demod(freqs, p2)
    h3_0 = lm.mbhb_tdi_demod(freqs, p3)
    cal_laplace = {}
    for mult in [0.0, 2.0]:
        nr = 50
        val_inj = mult * sig_gf3
        h1_inj = lm.mbhb_tdi_demod(freqs, p1, tgr={"df_220": val_inj})
        h_tot = (h1_inj[0] + h2_0[0] + h3_0[0], h1_inj[1] + h2_0[1] + h3_0[1], h1_inj[2] + h2_0[2] + h3_0[2])
        rec = {k: {"z": [], "cov90": [], "cov68": [], "det3": [], "ul90": [], "cdf": []} for k in ["GF", "PP", "PP_sub2"]}
        from scipy.stats import norm
        for r_i in range(nr):
            n_vec = lm.generate_noise_aet(np.random.default_rng(15000 + int(mult * 100) + r_i), s_ae, s_t, df)
            d = (h_tot[0] + n_vec[0], h_tot[1] + n_vec[1], h_tot[2] + n_vec[2])
            xm_gf, cov_gf, _, _, _, _ = rexp.fast_gn_map_and_cov(
                d, freqs, df, s_ae, s_t, [p1, p2, p3], ["df_220"], np.array([val_inj]), prior_lo=lo_gf, prior_hi=hi_gf, n_iter=4
            )
            xm_gr, _, _, _, unpack_gr, _ = rexp.fast_gn_map_and_cov(
                d, freqs, df, s_ae, s_t, [p1, p2, p3], [], np.zeros(0), prior_lo=lo_gr, prior_hi=hi_gr, n_iter=4
            )
            _, ml_gr = unpack_gr(xm_gr)
            h2b = lm.mbhb_tdi_demod(freqs, ml_gr[1]); h3b = lm.mbhb_tdi_demod(freqs, ml_gr[2])
            d_pp = (d[0] - h2b[0] - h3b[0], d[1] - h2b[1] - h3b[1], d[2] - h2b[2] - h3b[2])
            d_s2 = (d[0] - h3b[0], d[1] - h3b[1], d[2] - h3b[2])
            xm_pp, cov_pp, _, _, _, _ = rexp.fast_gn_map_and_cov(
                d_pp, freqs, df, s_ae, s_t, [ml_gr[0]], ["df_220"], np.array([val_inj * R3**2]), prior_lo=lo_pp, prior_hi=hi_pp, n_iter=3
            )
            lo_s2, hi_s2 = rexp.make_bounds_multi([ml_gr[0], ml_gr[1]], ["df_220"])
            xm_s2, cov_s2, _, _, _, _ = rexp.fast_gn_map_and_cov(
                d_s2, freqs, df, s_ae, s_t, [ml_gr[0], ml_gr[1]], ["df_220"], np.array([val_inj * 0.7]), prior_lo=lo_s2, prior_hi=hi_s2, n_iter=3
            )
            for k, mu, sd in [
                ("GF", float(xm_gf[0]), float(math.sqrt(cov_gf[0, 0]))),
                ("PP", float(xm_pp[0]), float(math.sqrt(cov_pp[0, 0]))),
                ("PP_sub2", float(xm_s2[0]), float(math.sqrt(cov_s2[0, 0]))),
            ]:
                zt = (mu - val_inj) / sd
                rec[k]["z"].append(zt)
                rec[k]["cov68"].append(float(abs(zt) <= 1.0))
                rec[k]["cov90"].append(float(abs(zt) <= 1.6448536))
                rec[k]["det3"].append(float(abs(mu / sd) > 3.0))
                rec[k]["ul90"].append(float(1.6448536 * sd))
                rec[k]["cdf"].append(float(norm.cdf((val_inj - mu) / sd)))
        s = {"mult": mult, "n_real": nr}
        for k in ["GF", "PP", "PP_sub2"]:
            z = np.array(rec[k]["z"])
            ks = kstest(rec[k]["cdf"], "uniform")
            s[k] = {
                "cov68": float(np.mean(rec[k]["cov68"])),
                "cov90": float(np.mean(rec[k]["cov90"])),
                "z_mean": float(np.mean(z)), "z_std": float(np.std(z, ddof=1)),
                "ks_pval": float(ks.pvalue),
                "det3": float(np.mean(rec[k]["det3"])),
                "ul90_mean": float(np.mean(rec[k]["ul90"])),
            }
        cal_laplace[f"{mult:.0f}sig"] = s
        print(f"  {mult:2.0f}sig (N={nr}): GF[cov90={s['GF']['cov90']:.2f}, z={s['GF']['z_mean']:+.2f}±{s['GF']['z_std']:.2f}, ks={s['GF']['ks_pval']:.3f}, det3={s['GF']['det3']:.2f}] | PP[cov90={s['PP']['cov90']:.2f}, z={s['PP']['z_mean']:+.2f}±{s['PP']['z_std']:.2f}, ks={s['PP']['ks_pval']:.4f}, det3={s['PP']['det3']:.2f}, ul90={s['PP']['ul90_mean']/s['GF']['ul90_mean']:.2f}] | S2[cov90={s['PP_sub2']['cov90']:.2f}, det3={s['PP_sub2']['det3']:.2f}]")
    out["cal_laplace_n50_partial"] = cal_laplace

    out["runtime_s"] = time.perf_counter() - t0
    (DATA_DIR / "convergence_supplement.json").write_text(json.dumps(out, indent=2))
    print(f"=== Done in {out['runtime_s']:.1f} s -> data/convergence_supplement.json ===")


if __name__ == "__main__":
    main()
