#!/usr/bin/env python3
"""
Additional robustness checks for PC-004031:
  1. 5-parameter H-alpha unimodal M_H + log-normal additive floor model (21-point
     Gauss-Hermite floor quadrature x 250-point M_H quadrature) vs Gaussian floor.
  2. Independent empirical-threshold censoring bootstrap (B=150) for Rodriguez+2023
     N=176 censored log10(M_ej) and log10(v_pk).
  3. Subtype-pair (IIb+Ib, Ib+Ic) unimodality checks on exact log10(M_ej) and
     phase-matched v_FeII(+10 d).

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    python3 extra_robustness_checks.py --seed 42 --out extra_robustness_checks.json
"""
import argparse
import json
import os
import time
import numpy as np
import pandas as pd
from scipy import stats, optimize
import analyze_sesn_continuum as mod


def fit_cont_lognorm_floor(w, e, sig_cap=1.5, n_grid=250):
    w = np.asarray(w, dtype=float)
    e = np.asarray(e, dtype=float)
    z_gh, w_gh = np.polynomial.hermite.hermgauss(21)
    z_f = np.sqrt(2.0) * z_gh
    pz_f = w_gh / np.sqrt(np.pi)
    u_grid = np.linspace(-6.0, 5.0, n_grid)
    du = u_grid[1] - u_grid[0]
    W_unit = 1.0 - np.exp(-10.0 ** u_grid)

    def nll(params):
        mu, lsig, lW0, lsln, WHa = params
        sig, W0, sln = np.exp(lsig), np.exp(lW0), np.exp(lsln)
        if not (5.0 < W0 < 50.0 and 0.03 < sln < 0.80 and 60.0 < WHa < 260.0 and 0.1 < sig <= sig_cap):
            return 1e12
        pu = stats.norm.pdf(u_grid, mu, sig) * du
        s_pu = np.sum(pu)
        if s_pu <= 0:
            return 1e12
        pu /= s_pu
        W_fl = W0 * np.exp(sln * z_f)
        W_ha = WHa * W_unit
        sig_ha2 = (0.15 * W_ha) ** 2
        dens = np.zeros(len(w))
        for k in range(len(z_f)):
            W_tot = W_fl[k] + W_ha
            sd = np.sqrt(sig_ha2[None, :] + e[:, None] ** 2)
            dens += pz_f[k] * np.sum(pu[None, :] * stats.norm.pdf(w[:, None], W_tot[None, :], sd), axis=1)
        return -float(np.sum(np.log(np.maximum(dens, 1e-300))))

    best = (1e12, None)
    for init in [
        [-0.7, np.log(1.3), np.log(25.0), np.log(0.15), 140.0],
        [-0.9, np.log(1.2), np.log(20.0), np.log(0.25), 155.0],
        [-0.5, np.log(1.0), np.log(27.0), np.log(0.08), 145.0],
    ]:
        r = optimize.minimize(nll, init, method="Nelder-Mead", options={"maxiter": 2500})
        if r.fun < best[0]:
            best = (r.fun, r.x)
    mu, lsig, lW0, lsln, WHa = best[1]
    sln = float(np.exp(lsln))
    return {
        "ll_cont_lognorm_floor": -float(best[0]),
        "W0_floor": float(np.exp(lW0)),
        "sigma_ln_floor": sln,
        "sigma_dex_floor": float(sln / np.log(10.0)),
        "W_Ha_sat": float(WHa),
        "mu_u": float(mu),
        "sig_u": float(np.exp(lsig)),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--out", default="extra_robustness_checks.json")
    args = ap.parse_args()
    t0_s = time.time()

    dd = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
    liu_v = pd.read_csv(os.path.join(dd, "liu2016_table3.csv"))
    liu_ew = pd.read_csv(os.path.join(dd, "liu2016_table4.csv"))
    mod_v = pd.read_csv(os.path.join(dd, "modjaz2016_table3.csv"))
    mod_sn = pd.read_csv(os.path.join(dd, "modjaz2016_sne.csv"))
    mod_v = mod_v.merge(mod_sn[["SN", "Type"]], on="SN", how="left")
    liu_v["Type"] = liu_v["Type"].replace({"IB": "Ib", "IIB": "IIb"})
    liu_ew["Type"] = liu_ew["Type"].replace({"IB": "Ib", "IIB": "IIb"})
    rod = pd.read_csv(os.path.join(dd, "rodriguez2023_snsamp.csv"))
    rod["Type_clean"] = rod["Type"].replace({"Ic (BL)": "Ic-bl"})

    out = {
        "halpha_lognorm_floor": {},
        "rodriguez_indep_censoring_bootstrap": {},
        "subtype_pair_unimodality": {},
        "paired_longitudinal_0d_to_10d": {},
    }

    # 1. H-alpha Cont + Log-Normal Additive Floor (5 parameters)
    print("=== 1. H-alpha Cont + Log-Normal Additive Floor ===")
    for ep in [0.0, 10.0, 15.0]:
        pm = mod.phase_match_series(liu_ew, "ID", "Type", "Phase", "EWHa", "e_EWHa", t0=ep, half_win=7.0)
        w, e = pm["val"].values, pm["err"].values
        res_lnf = fit_cont_lognorm_floor(w, e)
        si_g = mod.run_iib_ib_ha_si_model(w, e, include_log_scans=False)
        res_lnf["N"] = int(len(w))
        res_lnf["ll_cont_gauss_floor"] = float(si_g["ll_cont_si_floor"])
        res_lnf["two_dLL_lognorm_vs_gauss_floor"] = float(2.0 * (res_lnf["ll_cont_lognorm_floor"] - si_g["ll_cont_si_floor"]))
        out["halpha_lognorm_floor"][f"t_{int(ep):+d}d"] = res_lnf
        print(f"  t={ep:+3.0f}d: Gauss={si_g['ll_cont_si_floor']:.2f} vs LogNorm={res_lnf['ll_cont_lognorm_floor']:.2f} (W0={res_lnf['W0_floor']:.1f}, s_dex={res_lnf['sigma_dex_floor']:.3f})")

    # 2. Independent empirical-threshold censoring bootstrap on Rodriguez+23 N=176
    print("\n=== 2. Independent Empirical-Threshold Censoring Bootstrap (Rodriguez+23) ===")
    for key, df_sub, col, lcol, ecol, off in [
        ("logMej_all", rod, "Mej", "l_Mej", "e_Mej", 0),
        ("logMej_normal", rod[rod["Type_clean"] != "Ic-bl"], "Mej", "l_Mej", "e_Mej", 1),
        ("logvpk_all", rod, "vpk", "l_vpk", None, 2),
        ("logvpk_normal", rod[rod["Type_clean"] != "Ic-bl"], "vpk", "l_vpk", None, 3),
    ]:
        sub = df_sub[df_sub[col].notna()].copy()
        y = np.log10(sub[col].values.astype(float))
        lim = sub[lcol].fillna("=").values
        if ecol:
            er = sub[ecol].values.astype(float)
            e = er / (sub[col].values.astype(float) * np.log(10.0))
            pos = np.isfinite(e) & (e > 0)
            e = np.where(pos, e, float(np.nanmedian(e[pos])))
        else:
            e = np.full(len(sub), 0.04)
        obs = mod.censored_gmm_1d(df_sub, col, lcol, ecol, True, B=0, seed=args.seed)
        m_lt, m_gt = (lim == "<"), (lim == ">")
        c_lt_emp, c_gt_emp = y[m_lt], y[m_gt]
        rng = np.random.default_rng(700 + args.seed + off)
        B = 150
        null_lrts = np.empty(B)
        n_lt_t, n_gt_t = int(m_lt.sum()), int(m_gt.sum())
        for b in range(B):
            yb = rng.normal(obs["mu1"], np.sqrt(obs["sd1"] ** 2 + e ** 2))
            y_sim = yb.copy()
            lim_sim = np.full(len(y), "=")
            idx_perm = rng.permutation(len(y))
            for idx in idx_perm[:n_lt_t]:
                c_th = float(rng.choice(c_lt_emp))
                y_sim[idx] = c_th if yb[idx] < c_th else yb[idx] + abs(float(rng.normal(0.0, 0.05)))
                lim_sim[idx] = "<"
            for idx in idx_perm[n_lt_t : n_lt_t + n_gt_t]:
                c_th = float(rng.choice(c_gt_emp))
                y_sim[idx] = c_th if yb[idx] > c_th else yb[idx] - abs(float(rng.normal(0.0, 0.05)))
                lim_sim[idx] = ">"
            tmp = pd.DataFrame({"v": 10.0 ** y_sim, "l": lim_sim})
            if ecol:
                tmp["ev"] = e * (10.0 ** y_sim) * np.log(10.0)
            res_b = mod.censored_gmm_1d(tmp, "v", "l", "ev" if ecol else None, True, B=0, seed=args.seed + b)
            null_lrts[b] = res_b["LRT_2v1"]
        p_ind = float((np.sum(null_lrts >= obs["LRT_2v1"]) + 1) / (B + 1.0))
        out["rodriguez_indep_censoring_bootstrap"][key] = {
            "N": int(len(y)),
            "B": int(B),
            "LRT_obs": float(obs["LRT_2v1"]),
            "p_boot_indep_threshold": p_ind,
            "null_median": float(np.median(null_lrts)),
            "null_q95": float(np.quantile(null_lrts, 0.95)),
        }
        print(f"  {key:14s}: LRT={obs['LRT_2v1']:5.2f} p_indep={p_ind:.3f} (q95={np.quantile(null_lrts,0.95):.2f})")

    # 3. Subtype-pair (IIb+Ib, Ib+Ic) unimodality on exact log10(M_ej) and v_FeII(+10 d)
    print("\n=== 3. Subtype-Pair Unimodality Checks (IIb+Ib and Ib+Ic) ===")
    rod_m = rod[rod["l_vpk"].isna() & rod["Mej"].notna()].copy()
    rod_m["logMej"] = np.log10(rod_m["Mej"])
    rod_m["e_logMej"] = rod_m["e_Mej"] / (rod_m["Mej"] * np.log(10.0))
    for name, tps, off in [("IIb_Ib", ["IIb", "Ib"], 0), ("Ib_Ic", ["Ib", "Ic"], 1)]:
        sub = rod_m[rod_m["Type_clean"].isin(tps)]
        res = mod.full_1d_modality_suite(sub["logMej"].values, sub["e_logMej"].values, B=1000, seed=args.seed + 300 + off, run_sn_boot=False)
        out["subtype_pair_unimodality"][f"rod_exact_logMej_{name}"] = res
        print(f"  logMej {name:6s} N={res['N']:2d}: dip p={res['p_dip']:.3f} HY p={res['p_hall_york']:.3f} LRT={res['LRT_2v1']:.2f}(p={res['p_LRT_2v1']:.3f}) dBIC={res['dBIC_2v1']:+.1f}")

    l_fe = liu_v[["ID", "Type", "Phase", "VFeII", "e_VFeII"]].rename(columns={"ID": "SN", "VFeII": "v", "e_VFeII": "ev"})
    l_fe["SN_key"] = l_fe["SN"].str.replace("SN", "", case=False).str.strip().str.lower()
    l_fe["v"] = np.abs(l_fe["v"])
    m_fe = mod_v[["SN", "Type", "Phase", "vabs", "E_vabs", "e_vabs"]].copy()
    m_fe["v"] = np.abs(m_fe["vabs"])
    m_fe["ev"] = 0.5 * (m_fe["E_vabs"].fillna(0.0) + m_fe["e_vabs"].fillna(0.0))
    m_fe["SN_key"] = m_fe["SN"].str.replace("sn", "", case=False).str.strip().str.lower()
    comb_fe = pd.concat([
        l_fe[l_fe["Type"].isin(["IIb", "Ib"])][["SN_key", "Type", "Phase", "v", "ev"]],
        m_fe[["SN_key", "Type", "Phase", "v", "ev"]],
        l_fe[(l_fe["Type"] == "Ic") & (~l_fe["SN_key"].isin(m_fe["SN_key"]))][["SN_key", "Type", "Phase", "v", "ev"]],
    ], ignore_index=True)
    pm10 = mod.phase_match_series(comb_fe, "SN_key", "Type", "Phase", "v", "ev", t0=10.0, half_win=7.0)
    pm10["logv"] = np.log10(pm10["val"])
    pm10["e_logv"] = pm10["err"] / (pm10["val"] * np.log(10.0))
    for name, tps, off in [("IIb_Ib", ["IIb", "Ib"], 2), ("Ib_Ic_no12gzk", ["Ib", "Ic"], 3)]:
        sub = pm10[pm10["Type"].isin(tps) & (pm10["SN"] != "ptf12gzk")]
        res = mod.full_1d_modality_suite(sub["logv"].values, sub["e_logv"].values, B=1000, seed=args.seed + 300 + off, run_sn_boot=False)
        out["subtype_pair_unimodality"][f"vFeII_t10_{name}"] = res
        print(f"  vFeII(+10d) {name:13s} N={res['N']:2d}: dip p={res['p_dip']:.3f} HY p={res['p_hall_york']:.3f} LRT={res['LRT_2v1']:.2f}(p={res['p_LRT_2v1']:.3f}) dBIC={res['dBIC_2v1']:+.1f}")

    # 4. Paired longitudinal 0 d -> +10 d sample-composition control (exact same SNe at both epochs)
    print("\n=== 4. Paired Longitudinal 0 d -> +10 d Control ===")
    pm0 = mod.phase_match_series(comb_fe, "SN_key", "Type", "Phase", "v", "ev", t0=0.0, half_win=7.0)
    pv = pm0.merge(pm10[["SN", "Type", "val", "err"]], on=["SN", "Type"], suffixes=("_0", "_10"))
    rec_by_t = {}
    for tp in ["IIb", "Ib", "Ic", "Ic-bl"]:
        g = pv[pv["Type"] == tp]
        rec_by_t[tp] = {
            "N": int(len(g)),
            "med_v0": float(g["val_0"].median()),
            "med_v10": float(g["val_10"].median()),
            "med_ratio_v10_over_v0": float((g["val_10"] / g["val_0"]).median()),
            "med_dv": float((g["val_10"] - g["val_0"]).median()),
        }
    pv_mod = {}
    for ep_tag, vc, ec, off in [("t_0d", "val_0", "err_0", 0), ("t_+10d", "val_10", "err_10", 1)]:
        lv_p = np.log10(pv[vc].values)
        elv_p = pv[ec].values / (pv[vc].values * np.log(10.0))
        pv_mod[ep_tag] = mod.full_1d_modality_suite(lv_p, elv_p, B=1000, seed=args.seed + 400 + off, run_sn_boot=True)
        print(f"  Paired vFeII {ep_tag:6s} N={len(pv)}: LRT21={pv_mod[ep_tag]['LRT_2v1']:.2f} dBIC={pv_mod[ep_tag]['dBIC_2v1']:+.1f} LRT_SN={pv_mod[ep_tag]['LRT_G2vSN']:+.2f}(p={pv_mod[ep_tag]['p_LRT_G2vSN']:.4f}) D={pv_mod[ep_tag]['Ashman_D']:.2f} trough={pv_mod[ep_tag]['trough_depth']:.2f}")

    ha0 = mod.phase_match_series(liu_ew, "ID", "Type", "Phase", "EWHa", "e_EWHa", t0=0.0, half_win=7.0)
    ha10 = mod.phase_match_series(liu_ew, "ID", "Type", "Phase", "EWHa", "e_EWHa", t0=10.0, half_win=7.0)
    pha = ha0.merge(ha10[["SN", "Type", "val", "err"]], on=["SN", "Type"], suffixes=("_0", "_10"))
    pha_mod = {}
    for ep_tag, vc, ec, off in [("t_0d", "val_0", "err_0", 2), ("t_+10d", "val_10", "err_10", 3)]:
        w_p, e_p = pha[vc].values, pha[ec].values
        lw_p, elw_p = np.log10(w_p), e_p / (w_p * np.log(10.0))
        ml_p = mod.full_1d_modality_suite(lw_p, elw_p, B=1000, seed=args.seed + 400 + off, run_sn_boot=False)
        si_p = mod.run_iib_ib_ha_si_model(w_p, e_p, include_log_scans=True, sn_names=pha["SN"].values)
        dm0 = si_p["gmm2_log_delta_method_scan"][0]
        dm10 = [x for x in si_p["gmm2_log_delta_method_scan"] if x["label"] == "0.10dex"][0]
        ex0 = si_p["gmm2_log_exact_quad_scan"][0]
        pha_mod[ep_tag] = {
            "N": int(len(w_p)),
            "log10_dip_p": ml_p["p_dip"],
            "log10_HY_p": ml_p["p_hall_york"],
            "log10_dBIC_2v1": ml_p["dBIC_2v1"],
            "ll_cont_si_floor": si_p["ll_cont_si_floor"],
            "ll_gmm2_lin": si_p["ll_gmm2"],
            "ll_gmm2_log_def": dm0["ll_w"],
            "ll_gmm2_log_010": dm10["ll_w"],
            "ll_ln2_exact_def": ex0["ll_w"],
        }
        print(f"  Paired EWHa  {ep_tag:6s} N={len(w_p)}: log10 dip p={ml_p['p_dip']:.4f} dBIC={ml_p['dBIC_2v1']:+.1f} | Cont={si_p['ll_cont_si_floor']:.2f}, GMM2_log(def/0.10)={dm0['ll_w']:.2f}/{dm10['ll_w']:.2f}, LN2_ex={ex0['ll_w']:.2f}")

    out["paired_longitudinal_0d_to_10d"] = {
        "vFeII": {"N_paired": int(len(pv)), "recession_by_type": rec_by_t, "modality": pv_mod},
        "EWHa": {"N_paired": int(len(pha)), "N_IIb": int((pha["Type"] == "IIb").sum()), "N_Ib": int((pha["Type"] == "Ib").sum()), "results": pha_mod},
    }

    out["runtime_sec"] = round(time.time() - t0_s, 2)
    with open(args.out, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE in {out['runtime_sec']}s -> {args.out}")


if __name__ == "__main__":
    main()
