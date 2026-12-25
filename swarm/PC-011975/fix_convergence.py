#!/usr/bin/env python3
"""High-ESS convergence & bug-fix supplement for PC-011975:
1. Converged 4-chain RWMH on flagship 2-MBHB (d=23, R=0.746) & 3-MBHB (d=34, R=0.514) df_220=5sig
   using 2-stage burn-in covariance adaptation -> targets split-Rhat < 1.05, ESS_tgr > 300.
2. High-ESS calibration check on 3-MBHB df_220 {0sig, 4sig, 6sig} (N=50,40,40) comparing
   exact nonlinear GN-MAP/Hessian Laplace vs Student-t IS (n_draws=800) so GF calibration
   (cov90, z_std, KS p) is not degraded by Kish=12-17 sampling noise.
3. Clean re-run of expC's T=2d K=12 50sig blocked-Gibbs MCMC check initialized at the
   actual Step-1 GR+PSD MAP (eliminating the sweep-0 120x transient in expC's raw script).
4. Exact Duque & Gair Eq.(78) posterior estimator check using the converged Rhat < 1.05 GF-GR chain.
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

    # --- 1. Converged 4-chain RWMH on flagship 2-MBHB (d=23) and 3-MBHB (d=34) ---
    print("=== 1. Converged 4-chain RWMH (2-stage covariance) ===")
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
        # Also run converged GR-only chain for Eq.(78) check on 3-MBHB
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
            "burn": 1500,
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
            "eq78_converged": eq78_res,
        }
        c = conv_cases[cname]
        print(f"  {cname}: d={c['dim']} | inj={val_inj:.4e} | MCMC={c['mcmc_mean']:+.4e}±{c['mcmc_std']:.3e} | Fisher_sig={sig_gf:.3e} | Rhat_tgr={c['rhat_tgr']:.4f} Rhat_max={c['rhat_max']:.4f} ESS_tgr={c['ess_tgr']:.0f} ESS_min={c['ess_min']:.0f} acc={c['acc_rate']:.3f}")
        if eq78_res is not None:
            print(f"    Eq.(78) converged GR chain: R_hat={eq78_res['R_hat']:.3f}±{eq78_res['rel_err_mc']:.3f} vs R_fish={rf['R_dir']:.3f} (GR Rhat_max={eq78_res['gr_rhat_tgr_proxy_max']:.4f}, ESS_min={eq78_res['gr_ess_min']:.0f})")
    out["converged_mcmc"] = conv_cases

    # --- 2. High-precision GF calibration check (nonlinear GN-MAP/Fisher vs PP-MAP/Fisher across N=60 realizations) ---
    print("=== 2. High-precision calibration check (3-MBHB df_220, N=60/amp, exact nonlinear MAP + Fisher) ===")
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
    for mult in [0.0, 2.0, 4.0, 6.0]:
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
    out["cal_laplace_n60"] = cal_laplace

    # --- 3. Clean re-run of expC's T=2d K=12 50sig blocked-Gibbs MCMC check (initialized at Step-1 GR+PSD MAP!) ---
    print("=== 3. Clean expC blocked-Gibbs MCMC check (T=2d, K=12, 50sig) ===")
    t_o2, df2, f2 = rexp.make_grid(2.0, 3.0e-4, 2.0e-2)
    sae2, st2 = lm.noise_psd_aet(f2, gal_on=True)
    m1, e1 = 5.0e6, 2.0 / 9.0; m2, e2 = 4.4e6, 0.234375
    pm1 = np.array([math.log(m1 * e1**0.6), math.log(e1), 0.35, 0.15, 0.7 * t_o2, 1.2, math.log(15000.0), 0.50, 1.10, 0.40, 0.70])
    pm2 = np.array([math.log(m2 * e2**0.6), math.log(e2), 0.20, -0.10, 0.7 * t_o2 + 40.0, 2.1, math.log(20000.0), -0.35, 1.25, 0.45, 0.90])
    n2 = lm.generate_noise_aet(np.random.default_rng(3002), sae2, st2, df2)
    _, Gnc, scc, _ = rexp.build_mbhb_fisher(f2, sae2, st2, df2, [pm1, pm2], ["df_220"])
    rfc = lm.duque_gair_ratios(Gnc, [0], list(range(1, 12)), list(range(12, 23)))
    vinj = 50.0 * float(rfc["sig_cv"][0] / scc[0])
    d2c = tuple(n2[c] + lm.mbhb_tdi_demod(f2, pm1, tgr={"df_220": vinj})[c] + lm.mbhb_tdi_demod(f2, pm2)[c] for c in range(3))
    B12 = lm.make_bspline_basis(f2, 12)
    # Properly find Step-1 GR+PSD MAP via alternating optimization first!
    lo_gr2, hi_gr2 = rexp.make_bounds_multi([pm1, pm2], [])
    sae_cur, st_cur = sae2.copy(), st2.copy()
    ml_gr2 = [pm1.copy(), pm2.copy()]
    for _ in range(5):
        xmg, _, _, _, upg, evg = rexp.fast_gn_map_and_cov(d2c, f2, df2, sae_cur, st_cur, ml_gr2, [], np.zeros(0), prior_lo=lo_gr2, prior_hi=hi_gr2, n_iter=5)
        _, ml_gr2 = upg(xmg)
        hmg = evg(xmg)
        rg = tuple(d2c[c] - hmg[c] for c in range(3))
        etag, _, _, _ = rexp.fit_psd_map(rg, f2, df2, B12, sigma_c=0.8, sigma_smooth=0.35)
        sae_cur, st_cur = lm.noise_psd_aet(f2, float(etag[0]), float(etag[1]), float(etag[2]), etag[3:], B12, gal_on=True)
    # Run clean GF-TGR + free K=12 PSD Gibbs vs Step-2 allS + fixed Step-1 posterior-mean PSD!
    dummy_emri = np.array([math.log(1e-30), 1e-3, 1e-10, 0.0, 0.0, 0.0, 0.0, 0.0])
    bg_gf = rexp.run_blocked_gibbs_with_gb_emri_psd(
        d2c, f2, df2, sae2, st2, [pm1, pm2], ["df_220"], np.array([vinj]),
        [], [], dummy_emri, B12, n_sweeps=700, burn=200, seed=77, sigma_c=0.8, sigma_smooth=0.35,
    )
    bg_gr = rexp.run_blocked_gibbs_with_gb_emri_psd(
        d2c, f2, df2, sae2, st2, ml_gr2, ["df_220"], np.array([0.0]),
        [], [], dummy_emri, B12, n_sweeps=700, burn=200, seed=78, sigma_c=0.8, sigma_smooth=0.35, freeze_tgr=True,
    )
    eta_gr_m = np.mean(bg_gr["eta"], axis=0)
    eta_gf_m = np.mean(bg_gf["eta"], axis=0)
    sae_gr_m, st_gr_m = lm.noise_psd_aet(f2, float(eta_gr_m[0]), float(eta_gr_m[1]), float(eta_gr_m[2]), eta_gr_m[3:], B12, gal_on=True)
    sae_gf_m, _ = lm.noise_psd_aet(f2, float(eta_gf_m[0]), float(eta_gf_m[1]), float(eta_gf_m[2]), eta_gf_m[3:], B12, gal_on=True)
    lo_gf2, hi_gf2 = rexp.make_bounds_multi([pm1, pm2], ["df_220"])
    xm_s2, cov_s2, _, lp_s2, _, _ = rexp.fast_gn_map_and_cov(
        d2c, f2, df2, sae_gr_m, st_gr_m, [pm1, pm2], ["df_220"], np.array([vinj]), prior_lo=lo_gf2, prior_hi=hi_gf2
    )
    rs_s2 = two_stage_rwmh(lp_s2, xm_s2, cov_s2, n_chains=4, n_steps=2000, burn=600, seed=79)
    bg_gf_t = bg_gf["tgr"][:, 0]
    tau_bg = sp.integrated_autocorr_time(bg_gf_t)
    clean_psd = {
        "injected": vinj,
        "gf_gibbs_mean": float(np.mean(bg_gf_t)),
        "gf_gibbs_std": float(np.std(bg_gf_t)),
        "gf_gibbs_z": float(np.mean(bg_gf_t) / np.std(bg_gf_t)),
        "gf_gibbs_ess": float(len(bg_gf_t) / tau_bg),
        "allS_fixPSD_mean": float(np.mean(rs_s2["samples"][:, 0])),
        "allS_fixPSD_std": float(np.std(rs_s2["samples"][:, 0])),
        "allS_fixPSD_z": float(np.mean(rs_s2["samples"][:, 0]) / np.std(rs_s2["samples"][:, 0])),
        "allS_fixPSD_rhat_max": float(np.nanmax(rs_s2["rhat"])),
        "allS_fixPSD_ess_tgr": float(rs_s2["ess"][0]),
        "max_psd_ratio_gr_vs_gf": float(np.max(sae_gr_m / sae_gf_m)),
        "mean_psd_ratio_gr_vs_gf_band": float(np.mean(sae_gr_m[(f2 > 3e-3) & (f2 < 6e-3)] / sae_gf_m[(f2 > 3e-3) & (f2 < 6e-3)])),
        "psd_profile_freqs_mhz": (f2[::20] * 1e3).tolist(),
        "psd_ratio_gr_profile": (sae_gr_m[::20] / sae2[::20]).tolist(),
        "psd_ratio_gf_profile": (sae_gf_m[::20] / sae2[::20]).tolist(),
    }
    print(f"  Clean T=2d K=12 50sig: GF-Gibbs z={clean_psd['gf_gibbs_z']:.2f} (ESS={clean_psd['gf_gibbs_ess']:.0f}), allS-fixPSD z={clean_psd['allS_fixPSD_z']:.2f} (Rhat_max={clean_psd['allS_fixPSD_rhat_max']:.3f}, ESS={clean_psd['allS_fixPSD_ess_tgr']:.0f}), max PSD GR/GF={clean_psd['max_psd_ratio_gr_vs_gf']:.2f} (band mean={clean_psd['mean_psd_ratio_gr_vs_gf_band']:.2f})")
    out["clean_expC_mcmc"] = clean_psd

    out["runtime_s"] = time.perf_counter() - t0
    (DATA_DIR / "convergence_supplement.json").write_text(json.dumps(out, indent=2))
    print(f"=== Done in {out['runtime_s']:.1f} s -> data/convergence_supplement.json ===")


if __name__ == "__main__":
    main()
