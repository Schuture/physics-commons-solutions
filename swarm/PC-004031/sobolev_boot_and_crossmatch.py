#!/usr/bin/env python3
"""
Supplementary parametric bootstrap for the Ib-Ic Sobolev censoring LRT (using the
exact normalized left-censored bimodal alternative) and bias-free outer-ejecta
gamma-ray heating & cross-catalog correlation checks (Rodriguez+2023 x Liu+2016 x Taddia+2018).
"""
import argparse
import json
import os
import time
import numpy as np
import pandas as pd
from scipy import stats, optimize, special
import analyze_sesn_continuum as mod

INV_SQRT2PI = 1.0 / np.sqrt(2.0 * np.pi)


def fast_sobolev_lrt(w_det, e_det, n_ic, w_lim, gamma, sig_cap, init_p, n_grid=250):
    n_det = len(w_det)
    u_grid = np.linspace(-8.0, 6.0, n_grid)
    W_unit = 1.0 - np.exp(-10.0 ** (gamma * u_grid))
    med_e2 = float(np.median(e_det)) ** 2
    e2_det = e_det ** 2

    def nll_cont(params):
        mu, lsig, W_sat, lfrel = params
        sig = np.exp(lsig)
        frel = np.exp(lfrel)
        z_u = (u_grid - mu) / sig
        pu = np.exp(-0.5 * z_u * z_u)
        s_pu = float(np.sum(pu))
        if s_pu <= 0.0:
            return 1e12
        pu /= s_pu
        W_g = W_sat * W_unit
        sig_c = np.sqrt((frel * W_g) ** 2 + med_e2)
        p_cens = float(np.clip(np.sum(pu * special.ndtr((w_lim - W_g) / sig_c)), 1e-12, 1.0 - 1e-12))
        sig_i = np.sqrt((frel * W_g[None, :]) ** 2 + e2_det[:, None])
        z_i = (w_det[:, None] - W_g[None, :]) / sig_i
        dens_i = np.maximum(np.sum(pu[None, :] * (INV_SQRT2PI / sig_i) * np.exp(-0.5 * z_i * z_i), axis=1), 1e-300)
        return -(n_ic * np.log(p_cens) + float(np.sum(np.log(dens_i))))

    bnds = [(-5.5, 3.5), (np.log(0.10), np.log(sig_cap)), (30.0, 180.0), (np.log(0.02), np.log(0.55))]
    p0 = [
        float(np.clip(init_p[0], -5.0, 3.0)),
        float(np.clip(np.log(init_p[1]), np.log(0.12), np.log(sig_cap))),
        float(np.clip(init_p[2], 35.0, 160.0)),
        float(np.clip(np.log(init_p[3]), np.log(0.04), np.log(0.50))),
    ]
    res = optimize.minimize(nll_cont, p0, method="L-BFGS-B", bounds=bnds, options={"maxiter": 80})
    ll_cont = -float(res.fun)

    # Exact normalized left-censored bimodal alternative (same function as primary pipeline)
    ll_bim, _, _, _ = mod.fit_normalized_censored_bimodal(w_det, e_det, n_ic, w_lim=w_lim)
    return float(2.0 * (ll_bim - ll_cont))


def sobolev_parametric_bootstrap(w_ib, e_ib, n_ic, w_lim=15.0, gamma=1.0, sig_cap=1.0, B=300, seed=42):
    obs = mod.run_ib_ic_sobolev_test(w_ib, e_ib, n_ic, w_lim=w_lim, gamma=gamma, sig_cap=sig_cap, n_grid=700)
    mu, sig, W_sat, frel = obs["mu_u"], obs["sig_u"], obs["W_sat"], obs["f_rel"]
    n_tot = len(w_ib) + n_ic
    w_min_obs = float(w_ib.min())
    rng = np.random.default_rng(seed)
    null_lrt = np.empty(B)
    null_zero = 0
    for b in range(B):
        u_b = rng.normal(mu, sig, size=n_tot)
        W_b = W_sat * (1.0 - np.exp(-10.0 ** (gamma * u_b)))
        e_b = rng.choice(e_ib, size=n_tot, replace=True)
        sd_b = np.sqrt((frel * W_b) ** 2 + e_b ** 2)
        W_obs_b = rng.normal(W_b, sd_b)
        det = W_obs_b >= w_lim
        n_ic_b = int(np.sum(~det))
        w_det_b = W_obs_b[det]
        e_det_b = e_b[det]
        if len(w_det_b) < 4 or n_ic_b < 2:
            null_lrt[b] = 0.0
            continue
        if np.sum((w_det_b >= w_lim) & (w_det_b < w_min_obs)) == 0:
            null_zero += 1
        null_lrt[b] = fast_sobolev_lrt(w_det_b, e_det_b, n_ic_b, w_lim, gamma, sig_cap, (mu, sig, W_sat, frel))
    return {
        "n_ib": int(len(w_ib)),
        "n_ic": int(n_ic),
        "LRT_obs": float(obs["LRT_bim_vs_cont"]),
        "B": int(B),
        "null_median": float(np.median(null_lrt)),
        "null_q95": float(np.quantile(null_lrt, 0.95)),
        "null_max": float(np.max(null_lrt)),
        "p_LRT_boot": float((np.sum(null_lrt >= obs["LRT_bim_vs_cont"]) + 1) / (B + 1)),
        "p_zero_desert_mc": float((null_zero + 1) / (B + 1)),
        "p_zero_desert_analytic": float(obs["P_zero_desert"]),
    }


def norm_sn(s):
    return str(s).strip().upper().replace("SN", "").replace(" ", "")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--boot", type=int, default=300)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--out", default="sobolev_boot_crossmatch.json")
    args = ap.parse_args()
    t0_s = time.time()

    dd = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
    liu_v = pd.read_csv(os.path.join(dd, "liu2016_table3.csv"))
    liu_ew = pd.read_csv(os.path.join(dd, "liu2016_table4.csv"))
    liu_v["Type"] = liu_v["Type"].replace({"IB": "Ib", "IIB": "IIb"})
    liu_ew["Type"] = liu_ew["Type"].replace({"IB": "Ib", "IIB": "IIb"})
    rod = pd.read_csv(os.path.join(dd, "rodriguez2023_snsamp.csv"))
    t18 = pd.read_csv(os.path.join(dd, "taddia2018_table8.csv"))

    out = {"sobolev_bootstrap": {}, "crossmatch_correlations": {}, "gamma_heating_ratio": {}}

    # Aligned half_win=7.0 d phase matching for both Ib and Ic
    for ep in [0.0, 10.0]:
        pm_he = mod.phase_match_series(liu_ew, "ID", "Type", "Phase", "EWHeI5", "e_EWHeI5", t0=ep, half_win=7.0)
        ib = pm_he[pm_he["Type"] == "Ib"]
        pm_ic = mod.phase_match_series(liu_v[liu_v["Type"] == "Ic"], "ID", "Type", "Phase", "VHa", "e_VHa", t0=ep, half_win=7.0)
        n_ic = int(len(pm_ic))
        for sig_cap, gamma in [(1.0, 1.0), (1.0, 2.0), (1.5, 1.0)]:
            key = f"t{int(ep):+d}_sig{sig_cap:.1f}_gam{gamma:.1f}"
            res = sobolev_parametric_bootstrap(
                ib["val"].values, ib["err"].values, n_ic,
                w_lim=15.0, gamma=gamma, sig_cap=sig_cap, B=args.boot, seed=args.seed + int(ep)
            )
            out["sobolev_bootstrap"][key] = res
            print(f"{key:22s} (N_Ib={len(ib)}, N_Ic={n_ic}): LRT_obs={res['LRT_obs']:5.2f} (null med={res['null_median']:+5.2f}, q95={res['null_q95']:+5.2f}) | p_boot={res['p_LRT_boot']:.4f} | p0_MC={res['p_zero_desert_mc']:.4f} (analytic={res['p_zero_desert_analytic']:.5f})", flush=True)

    # Bias-free outer-ejecta gamma-ray heating ratios (Ic / Ib) — avoiding Arnett M_ej double-counting!
    rng = np.random.default_rng(args.seed)
    # 1) Paired Taddia+18 hydrodynamical models (same catalog, same SNe, bias-free Mej_hydro!)
    t18_h = t18[t18["Mej_hydro"].notna() & t18["MNi_hydro"].notna() & t18["Ni56_mix"].notna()].copy()
    t18_h["MNi_Mej_h"] = t18_h["MNi_hydro"] / t18_h["Mej_hydro"]
    t18_h["eps_outer_h"] = t18_h["MNi_Mej_h"] * t18_h["Ni56_mix"]
    ib_h_mnimej = t18_h[t18_h["Type"] == "Ib"]["MNi_Mej_h"].values
    ic_h_mnimej = t18_h[t18_h["Type"] == "Ic"]["MNi_Mej_h"].values
    ib_h_eps = t18_h[t18_h["Type"] == "Ib"]["eps_outer_h"].values
    ic_h_eps = t18_h[t18_h["Type"] == "Ic"]["eps_outer_h"].values
    _, p_mw_h_mnimej = stats.mannwhitneyu(ib_h_mnimej, ic_h_mnimej)
    _, p_mw_h_eps = stats.mannwhitneyu(ib_h_eps, ic_h_eps)

    # 2) Rodriguez+23 tail-calibrated unbiased M_Ni (with flat t_esc ratio 1.00x across Ib/Ic) x Taddia+18 f_mix
    rod["Type_clean"] = rod["Type"].replace({"Ic (BL)": "Ic-bl"})
    ib_r_mni = rod[rod["Type_clean"] == "Ib"]["MNi"].dropna().values
    ic_r_mni = rod[rod["Type_clean"] == "Ic"]["MNi"].dropna().values
    ib_m = t18[t18["Type"] == "Ib"]["Ni56_mix"].dropna().values
    ic_m = t18[t18["Type"] == "Ic"]["Ni56_mix"].dropna().values
    _, p_mw_r_mni = stats.mannwhitneyu(ib_r_mni, ic_r_mni)
    _, p_mw_mix = stats.mannwhitneyu(ib_m, ic_m)

    b_h_mnimej, b_h_eps, b_r_mni, b_mix, b_unb_prod = [], [], [], [], []
    for _ in range(5000):
        b_h_mnimej.append(np.median(rng.choice(ic_h_mnimej, len(ic_h_mnimej), replace=True)) / np.median(rng.choice(ib_h_mnimej, len(ib_h_mnimej), replace=True)))
        b_h_eps.append(np.median(rng.choice(ic_h_eps, len(ic_h_eps), replace=True)) / np.median(rng.choice(ib_h_eps, len(ib_h_eps), replace=True)))
        r_mni = np.median(rng.choice(ic_r_mni, len(ic_r_mni), replace=True)) / np.median(rng.choice(ib_r_mni, len(ib_r_mni), replace=True))
        r_mix = np.median(rng.choice(ic_m, len(ic_m), replace=True)) / np.median(rng.choice(ib_m, len(ib_m), replace=True))
        b_r_mni.append(r_mni); b_mix.append(r_mix); b_unb_prod.append(r_mni * r_mix)

    out["gamma_heating_ratio"] = {
        "t18_hydro_paired_N_Ib_Ic": [int(len(ib_h_eps)), int(len(ic_h_eps))],
        "t18_hydro_MNi_Mej_Ib_Ic_med": [float(np.median(ib_h_mnimej)), float(np.median(ic_h_mnimej))],
        "t18_hydro_MNi_Mej_ratio": float(np.median(ic_h_mnimej) / np.median(ib_h_mnimej)),
        "t18_hydro_MNi_Mej_ci95": [float(np.quantile(b_h_mnimej, 0.025)), float(np.quantile(b_h_mnimej, 0.975))],
        "t18_hydro_MNi_Mej_MW_p": float(p_mw_h_mnimej),
        "t18_hydro_paired_eps_outer_Ib_Ic_med": [float(np.median(ib_h_eps)), float(np.median(ic_h_eps))],
        "t18_hydro_paired_eps_outer_ratio": float(np.median(ic_h_eps) / np.median(ib_h_eps)),
        "t18_hydro_paired_eps_outer_ci95": [float(np.quantile(b_h_eps, 0.025)), float(np.quantile(b_h_eps, 0.975))],
        "t18_hydro_paired_eps_outer_MW_p": float(p_mw_h_eps),
        "rod_full_MNi_N_Ib_Ic": [int(len(ib_r_mni)), int(len(ic_r_mni))],
        "rod_full_MNi_Ib_Ic_med": [float(np.median(ib_r_mni)), float(np.median(ic_r_mni))],
        "rod_full_MNi_ratio": float(np.median(ic_r_mni) / np.median(ib_r_mni)),
        "rod_full_MNi_ci95": [float(np.quantile(b_r_mni, 0.025)), float(np.quantile(b_r_mni, 0.975))],
        "rod_full_MNi_MW_p": float(p_mw_r_mni),
        "t18_Ni56_mix_ratio": float(np.median(ic_m) / np.median(ib_m)),
        "t18_Ni56_mix_ci95": [float(np.quantile(b_mix, 0.025)), float(np.quantile(b_mix, 0.975))],
        "t18_Ni56_mix_MW_p": float(p_mw_mix),
        "unbiased_MNi_times_fmix_ratio": float((np.median(ic_r_mni) / np.median(ib_r_mni)) * (np.median(ic_m) / np.median(ib_m))),
        "unbiased_MNi_times_fmix_ci95": [float(np.quantile(b_unb_prod, 0.025)), float(np.quantile(b_unb_prod, 0.975))],
    }
    print("\nBias-free outer-ejecta gamma heating ratios (Ic / Ib):", json.dumps(out["gamma_heating_ratio"], indent=2))

    # Cross-catalog correlations (Rodriguez+2023 x Liu+2016 x Taddia+2018)
    rod["key"] = rod["SN"].map(norm_sn)
    t18["key"] = t18["SN"].map(norm_sn)
    for label, col, ecol, ep in [
        ("EWHeI5_t0", "EWHeI5", "e_EWHeI5", 0.0),
        ("EWHeI5_t10", "EWHeI5", "e_EWHeI5", 10.0),
        ("EWHa_t0", "EWHa", "e_EWHa", 0.0),
        ("EWHa_t10", "EWHa", "e_EWHa", 10.0),
    ]:
        pm = mod.phase_match_series(liu_ew, "ID", "Type", "Phase", col, ecol, t0=ep, half_win=7.0)
        pm["key"] = pm["SN"].map(norm_sn)
        jr = pm.merge(rod[["key", "Mej", "vpk", "MNi", "tLpk", "tesc", "l_vpk"]], on="key", how="inner")
        jrm = jr[jr["l_vpk"].isna() & jr["Mej"].notna()]
        jt = pm.merge(t18[["key", "Mej_hydro", "Ni56_mix"]], on="key", how="inner")
        entry = {"N_rod_all": int(len(jr)), "N_rod_exact": int(len(jrm)), "N_t18": int(len(jt)), "corrs": {}}
        for c in ["Mej", "MNi", "tLpk"]:
            if len(jrm) >= 6:
                rho, p = stats.spearmanr(jrm["val"], jrm[c])
                entry["corrs"][f"all_vs_{c}"] = {"N": int(len(jrm)), "rho": float(rho), "p": float(p)}
        j_ib = jrm[jrm["Type"] == "Ib"]
        if len(j_ib) >= 6:
            rho, p = stats.spearmanr(j_ib["val"], j_ib["MNi"] / j_ib["Mej"])
            entry["corrs"]["Ib_vs_MNi_over_Mej"] = {"N": int(len(j_ib)), "rho": float(rho), "p": float(p)}
        if len(jt) >= 6:
            rho, p = stats.spearmanr(jt["val"], jt["Ni56_mix"])
            entry["corrs"]["all_vs_Ni56_mix"] = {"N": int(len(jt)), "rho": float(rho), "p": float(p)}
        out["crossmatch_correlations"][label] = entry
        print(f"Crossmatch {label}: N_rod={len(jr)}(exact={len(jrm)}), N_t18={len(jt)} | {entry['corrs']}")

    out["runtime_sec"] = round(time.time() - t0_s, 2)
    with open(args.out, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE in {out['runtime_sec']}s -> {args.out}")


if __name__ == "__main__":
    main()
