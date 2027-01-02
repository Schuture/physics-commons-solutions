#!/usr/bin/env python3
"""
Fast companion verification script for PC-002783 (Round 2 Eddington-selection diagnostics):
  1. Self-consistent fixed-point iteration Omega_m,cut^(t+1) = Omega_m_hat^(t) for
     Models M1, M2(1.90), M3, M4(1.90, 1.95, 2.00), M4 with prior Gamma_ref~N(1.95,0.05^2),
     and low-z recalibrated M1, initialized from Omega_m,cut^(0) in {0.10, 0.30, 1.00, 2.50}.
  2. Non-parametric Efron-Petrosian (1992) truncation-aware Kendall tau test of redshift
     drift across Omega_m,cut in {0.30, 1.00, 2.50, No_cut} (raw flim, pure K-correction,
     and calibrated flim + 1.0*log10(1+z) with offsets -0.20, -0.30, -0.40).
  3. Exact coordinate cross-match (<5") reconciling Lusso+2020 Group 6 (N=542, 2.01 sigma)
     with Bisogni+2021 Eddington-selected N=1,231 (N=866 unique, 1.41 sigma).
  4. 5-fold quasar-grouped out-of-sample cross-validation (holding out unique quasars)
     and unique-quasar (deepest & arithmetic-mean) Omega_m,cut sweep across {0.10, 0.30, 1.00, 2.50}.

Usage:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 verify_fixedpoint_and_ep92.py --out results_fixedpoint_and_ep92.json
"""
import argparse, json, math, os, time
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
import reproduce_pc002783 as rp

HERE = os.path.dirname(os.path.abspath(__file__))


def to_xyz(ra_deg, dec_deg):
    r, d = np.deg2rad(ra_deg), np.deg2rad(dec_deg)
    return np.column_stack([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)])


def ep92_tau(x, y, y_min):
    num, var, used = 0.0, 0.0, 0
    for i in range(len(x)):
        if y[i] < y_min[i]:
            continue
        mask = (y >= y[i]) & (y_min <= y[i])
        ni = int(np.sum(mask))
        if ni <= 1:
            continue
        used += 1
        xj = x[mask]
        ri = np.sum(xj < x[i]) + 0.5 * (np.sum(xj == x[i]) + 1.0)
        num += ri - 0.5 * (ni + 1.0)
        var += (ni * ni - 1.0) / 12.0
    return (float(num / np.sqrt(var)) if var > 0 else float("nan")), int(used)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(HERE, "results_fixedpoint_and_ep92.json"))
    args = ap.parse_args()
    t0 = time.time()

    bis = rp.load_bisogni2021()
    lus = rp.load_lusso2020()
    bc = bis[(bis["Gamma"] >= 1.7) & (bis["Gamma"] <= 2.8) & (bis["z"] >= 0.7)].reset_index(drop=True)
    gl_w_c = np.ascontiguousarray(rp.COSMO.w)

    bnds1, bnds1f = rp.bounds_for_model(False, False, False), rp.bounds_for_model(False, False, True)
    bnds2, bnds2f = rp.bounds_for_model(False, True, False), rp.bounds_for_model(False, True, True)
    bnds3, bnds3f = rp.bounds_for_model(True, False, False), rp.bounds_for_model(True, False, True)
    bnds4, bnds4f = rp.bounds_for_model(True, True, False), rp.bounds_for_model(True, True, True)

    def fit_on_cut(model_tag, om_cut):
        if model_tag == "M1_lowz_recal":
            lz = bc[bc["z"] <= 1.2]
            l4_lz = rp.COSMO.log4piDL2(lz["z"].values, om_cut, 70.0)
            b_lz, _, _ = rp.ols_fit(np.column_stack([np.ones(len(lz)), lz["logF2500A"].values + l4_lz]), lz["logF2keV"].values + l4_lz)
            l4_all = rp.COSMO.log4piDL2(bc["z"].values, om_cut, 70.0)
            f_exp = b_lz[1] * (bc["logF2500A"].values + l4_all) + b_lz[0] - l4_all
            s = bc[(f_exp - bc["logF2keVlim"].values) > 0.6].reset_index(drop=True)
        else:
            s = rp.apply_bisogni_eddington_cut(bc, om_cut, 0.6)
        z, fuv, efuv, fx, efx, flim, gam = (
            s["z"].values, s["logF2500A"].values, s["e_FUV"].values,
            s["logF2keV"].values, s["e_FX"].values, s["logF2keVlim"].values, s["Gamma"].values,
        )
        if model_tag in ("M1", "M1_lowz_recal"):
            ll = rp.make_hier_loglike(z, fuv, efuv, fx, efx, flim, gam, False, False)
            r = rp.opt_bounded(lambda t: -ll(t), [max(0.1, min(2.4, om_cut)), 26.55, 0.58, np.log(0.25)], bnds1)
            r03 = rp.opt_bounded(lambda t: -ll(t, 0.30), r.x[1:], bnds1f)
            return int(len(s)), float(r.x[0]), float(np.sqrt(max(0.0, 2.0 * (r03.fun - r.fun))))
        if model_tag == "M2_1.90":
            ll = rp.make_hier_loglike(z, fuv, efuv, fx, efx, flim, gam, False, True)
            r = rp.opt_bounded(lambda t: -ll(t), [0.25, 26.55, 0.58, np.log(0.25), -0.7, 1.4], bnds2)
            r03 = rp.opt_bounded(lambda t: -ll(t, 0.30), r.x[1:], bnds2f)
            return int(len(s)), float(r.x[0]), float(np.sqrt(max(0.0, 2.0 * (r03.fun - r.fun))))
        if model_tag == "M3":
            ll = rp.make_hier_loglike(z, fuv, efuv, fx, efx, flim, gam, True, False)
            r = rp.opt_bounded(lambda t: -ll(t), [0.5, 26.55, 0.58, np.log(0.25), 0.1, np.log(0.32)], bnds3)
            r03 = rp.opt_bounded(lambda t: -ll(t, 0.30), r.x[1:], bnds3f)
            return int(len(s)), float(r.x[0]), float(np.sqrt(max(0.0, 2.0 * (r03.fun - r.fun))))

        zp1_3, pref_z = rp.precompute_gl_arrays(z)
        efx2, efuv2 = np.ascontiguousarray(efx ** 2), np.ascontiguousarray(efuv ** 2)
        fuv_c, fx_c, flim_c, gam_c, l1z_c = map(np.ascontiguousarray, (fuv, fx, flim, gam, np.log10(1.0 + z)))
        if model_tag == "M4_prior_N195_005":
            def _nll_pr(th, fix_Om=None):
                k = 0
                Om = fix_Om if fix_Om is not None else th[0]
                if fix_Om is None:
                    k = 1
                b0, g, lsig, c0, c1, de, lse, gr = th[k:k + 8]
                llv = rp._m4_ll_fast(Om, b0, g, math.exp(lsig), c0, c1, de, math.exp(lse), gr, 0.0, 0.0,
                                     fuv_c, efuv2, fx_c, efx2, flim_c, gam_c, l1z_c, zp1_3, pref_z, gl_w_c)
                return -float(llv - 0.5 * ((gr - 1.95) / 0.05) ** 2)
            r = rp.opt_bounded(_nll_pr, [0.22, 26.55, 0.58, np.log(0.25), -0.8, 1.5, 0.15, np.log(0.32), 1.95], bnds4 + [(1.5, 2.5)])
            r03 = rp.opt_bounded(lambda t: _nll_pr(t, 0.30), r.x[1:], bnds4f + [(1.5, 2.5)])
            return int(len(s)), float(r.x[0]), float(np.sqrt(max(0.0, 2.0 * (r03.fun - r.fun))))

        gr = float(model_tag.split("_")[1])
        def _nll4(th, fix_Om=None):
            k = 0
            Om = fix_Om if fix_Om is not None else th[0]
            if fix_Om is None:
                k = 1
            b0, g, lsig, c0, c1, de, lse = th[k:k + 7]
            return -float(rp._m4_ll_fast(Om, b0, g, math.exp(lsig), c0, c1, de, math.exp(lse), gr, 0.0, 0.0,
                                         fuv_c, efuv2, fx_c, efx2, flim_c, gam_c, l1z_c, zp1_3, pref_z, gl_w_c))
        r = rp.opt_bounded(_nll4, [0.25, 26.55, 0.58, np.log(0.25), -0.8, 1.5, 0.15, np.log(0.32)], bnds4)
        r03 = rp.opt_bounded(lambda t: _nll4(t, 0.30), r.x[1:], bnds4f)
        return int(len(s)), float(r.x[0]), float(np.sqrt(max(0.0, 2.0 * (r03.fun - r.fun))))

    # 1. Fixed-point iteration
    fp_out = {}
    for mtag in ["M1", "M1_lowz_recal", "M2_1.90", "M3", "M4_1.90", "M4_1.95", "M4_2.00", "M4_prior_N195_005"]:
        runs = []
        for om0 in [0.10, 0.30, 1.00, 2.50]:
            om = om0
            traj = [round(om, 4)]
            converged = False
            for _ in range(15):
                n_s, om_new, sig = fit_on_cut(mtag, om)
                traj.append(round(om_new, 4))
                if abs(om_new - om) < 2e-3:
                    om = om_new
                    converged = True
                    break
                om = om_new
            runs.append({
                "start_Om_cut": om0, "N_final": n_s, "Om_final": round(om, 4),
                "sigma_vs_03_final": round(sig, 2), "converged_strict": converged,
                "tail_min_max": [round(min(traj[-4:]), 4), round(max(traj[-4:]), 4)],
                "trajectory": traj[:10],
            })
        fp_out[mtag] = runs

    # 2. Non-parametric Efron-Petrosian (1992) tau test
    ep_rows = []
    for otag, omc in [("0.30", 0.30), ("1.00", 1.00), ("2.50", 2.50), ("No_cut", None)]:
        s = bc if omc is None else rp.apply_bisogni_eddington_cut(bc, omc, 0.6)
        z = s["z"].values
        l4d = rp.COSMO.log4piDL2(z, 0.30, 70.0)
        l1z = np.log10(1.0 + z)
        mu0 = 26.55 + 0.58 * (s["logF2500A"].values + l4d - 30.5) - l4d
        y = s["logF2keV"].values - mu0
        ymin_raw = s["logF2keVlim"].values - mu0
        kcorr195 = (-0.193 + 0.943 * l1z) * (s["Gamma"].values - 1.95)
        tau_untr, _ = ep92_tau(z, y, np.full_like(ymin_raw, -99.0))
        tau_raw, nu_raw = ep92_tau(z, y, ymin_raw)
        tau_k195, _ = ep92_tau(z, y - kcorr195, ymin_raw - kcorr195)
        cal_dict = {}
        for sh in [-0.20, -0.30, -0.40]:
            ymin_c = (s["logF2keVlim"].values + 1.0 * l1z + sh) - mu0
            tc, nuc = ep92_tau(z, y, ymin_c)
            cal_dict[f"shift_{sh:+.2f}"] = {"used": nuc, "frac_pct": round(100.0 * nuc / len(s), 1), "tau": round(tc, 2)}
        ep_rows.append({
            "Om_cut": otag, "N": int(len(s)), "untruncated_tau": round(tau_untr, 2),
            "ep92_raw_flim_tau": round(tau_raw, 2), "ep92_raw_used": nu_raw,
            "ep92_raw_plus_kcorr195_tau": round(tau_k195, 2),
            "ep92_cal_flim_plus1": cal_dict,
        })

    # 3. Exact coordinate cross-match (<5") reconciling Lusso+2020 Group 6 (N=542) with Bisogni+2021 Eddington-cut (N=1,231)
    lg6 = lus[(lus["Group"] == 6) & (lus["z"] >= 0.7)].reset_index(drop=True)
    be = rp.apply_bisogni_eddington_cut(bc, 0.30, 0.6)
    be_deep = be.sort_values("ExpTime", ascending=False).drop_duplicates("Name").reset_index(drop=True)
    d_pre, _ = cKDTree(to_xyz(bc["RA_deg"].values, bc["Dec_deg"].values)).query(to_xyz(lg6["RAJ2000"].values, lg6["DEJ2000"].values), k=1)
    m_pre = (np.rad2deg(2.0 * np.arcsin(np.clip(d_pre / 2.0, 0, 1))) * 3600.0) < 5.0
    d_ed, i_ed = cKDTree(to_xyz(be_deep["RA_deg"].values, be_deep["Dec_deg"].values)).query(to_xyz(lg6["RAJ2000"].values, lg6["DEJ2000"].values), k=1)
    m_ed = (np.rad2deg(2.0 * np.arcsin(np.clip(d_ed / 2.0, 0, 1))) * 3600.0) < 5.0
    lg_m = lg6[m_ed].reset_index(drop=True)
    be_m = be_deep.iloc[i_ed[m_ed]].reset_index(drop=True)
    lg_fail = lg6[~m_ed].reset_index(drop=True)
    be_only = be_deep[~be_deep["Name"].isin(set(be_m["Name"].values))].reset_index(drop=True)

    m1_all = rp.fit_simple_om(lg6["z"].values, lg6["logFUV"].values, lg6["e_logFUV"].values, lg6["logFX"].values, lg6["e_logFX"].values)
    m1_l486 = rp.fit_simple_om(lg_m["z"].values, lg_m["logFUV"].values, lg_m["e_logFUV"].values, lg_m["logFX"].values, lg_m["e_logFX"].values)
    m1_b486 = rp.fit_simple_om(be_m["z"].values, be_m["logF2500A"].values, be_m["e_FUV"].values, be_m["logF2keV"].values, be_m["e_FX"].values)
    m1_f56 = rp.fit_simple_om(lg_fail["z"].values, lg_fail["logFUV"].values, lg_fail["e_logFUV"].values, lg_fail["logFX"].values, lg_fail["e_logFX"].values)
    m1_b380 = rp.fit_simple_om(be_only["z"].values, be_only["logF2500A"].values, be_only["e_FUV"].values, be_only["logF2keV"].values, be_only["e_FX"].values)

    dfx = lg_m["logFX"].values - be_m["logF2keV"].values
    dfuv = lg_m["logFUV"].values - be_m["logF2500A"].values
    dg = lg_m["gammax"].values - be_m["Gamma"].values

    # 4. 5-fold quasar-grouped out-of-sample CV & unique-quasar (deepest & mean) Om_cut sweep
    def per_obs_ll(th, z, fuv, efuv, fx, efx, flim, gam, use_sel, use_pivot, gref=1.90):
        Om, b0, g, lsig = th[0], th[1], th[2], th[3]
        sig = math.exp(lsig)
        l4d = rp.COSMO.log4piDL2(z, Om, 70.0)
        mu = b0 + g * (fuv + l4d - 30.5) - l4d
        idx = 4
        if use_pivot:
            c0, c1 = th[idx], th[idx + 1]
            idx += 2
            mu = mu + (c0 + c1 * np.log10(1.0 + z)) * (gam - gref)
        var = sig ** 2 + efx ** 2 + (g * efuv) ** 2
        ll = -0.5 * np.log(2.0 * np.pi * var) - 0.5 * (fx - mu) ** 2 / var
        if use_sel:
            de, lse = th[idx], th[idx + 1]
            se = math.exp(lse)
            y0 = flim + de
            ll = ll + rp.log_ndtr((fx - y0) / se) - rp.log_ndtr((mu - y0) / np.sqrt(var + se ** 2))
        return ll

    def fit_cv_model(s, use_sel, use_pivot):
        z, fuv, efuv, fx, efx, flim, gam = (
            s["z"].values, s["logF2500A"].values, s["e_FUV"].values,
            s["logF2keV"].values, s["e_FX"].values, s["logF2keVlim"].values, s["Gamma"].values,
        )
        bnds = rp.bounds_for_model(use_sel, use_pivot, False)
        x0 = [0.35, 26.55, 0.58, np.log(0.25)] + ([-0.75, 1.45] if use_pivot else []) + ([0.15, np.log(0.30)] if use_sel else [])
        def _nll(t):
            v = -float(np.sum(per_obs_ll(t, z, fuv, efuv, fx, efx, flim, gam, use_sel, use_pivot)))
            return v if np.isfinite(v) else 1e12
        return rp.opt_bounded(_nll, x0, bnds)

    cv_rows = []
    for otag, omc in [("0.30", 0.30), ("1.00", 1.00), ("2.50", 2.50), ("No_cut", None)]:
        s = bc if omc is None else rp.apply_bisogni_eddington_cut(bc, omc, 0.6)
        rng_cv = np.random.default_rng(20270102)
        unames = np.sort(s["Name"].unique())
        perm = rng_cv.permutation(len(unames))
        fmap = {unames[idx]: int(k % 5) for k, idx in enumerate(perm)}
        folds = np.array([fmap[nm] for nm in s["Name"].values])
        oos = {m: 0.0 for m in ["M1", "M2", "M3", "M4"]}
        for k in range(5):
            tr = s.iloc[np.flatnonzero(folds != k)].reset_index(drop=True)
            te = s.iloc[np.flatnonzero(folds == k)].reset_index(drop=True)
            zt, ft, eft, yt, eyt, flt, gt = te["z"].values, te["logF2500A"].values, te["e_FUV"].values, te["logF2keV"].values, te["e_FX"].values, te["logF2keVlim"].values, te["Gamma"].values
            for m, (us, up) in [("M1", (False, False)), ("M2", (False, True)), ("M3", (True, False)), ("M4", (True, True))]:
                rf = fit_cv_model(tr, us, up)
                oos[m] += float(np.sum(per_obs_ll(rf.x, zt, ft, eft, yt, eyt, flt, gt, us, up)))
        vc = s["Name"].value_counts()
        cv_rows.append({
            "Om_cut": otag, "N_obs": int(len(s)), "N_uniq": int(len(unames)),
            "max_epochs_per_qso": int(vc.max()), "eff_multiplicity_sum_n2_over_n": round(float((vc ** 2).sum() / vc.sum()), 2),
            "OOS_LL_M1": round(oos["M1"], 2),
            "dOOS_M2_vs_M1": round(oos["M2"] - oos["M1"], 2),
            "dOOS_M3_vs_M1": round(oos["M3"] - oos["M1"], 2),
            "dOOS_M4_vs_M1": round(oos["M4"] - oos["M1"], 2),
            "dOOS_M4_vs_M2": round(oos["M4"] - oos["M2"], 2),
        })

    uniq_omc_rows = []
    for omc in [0.10, 0.30, 1.00, 2.50]:
        s = rp.apply_bisogni_eddington_cut(bc, omc, 0.6)
        sd = s.sort_values("ExpTime", ascending=False).drop_duplicates("Name").reset_index(drop=True)
        m1d = rp.fit_simple_om(sd["z"].values, sd["logF2500A"].values, sd["e_FUV"].values, sd["logF2keV"].values, sd["e_FX"].values)
        ll4d = rp.make_hier_loglike(sd["z"].values, sd["logF2500A"].values, sd["e_FUV"].values, sd["logF2keV"].values, sd["e_FX"].values, sd["logF2keVlim"].values, sd["Gamma"].values, True, True)
        r4d = rp.opt_bounded(lambda t: -ll4d(t), [0.2, 26.55, 0.58, np.log(0.25), -0.8, 1.5, 0.15, np.log(0.32)], bnds4)
        r4d03 = rp.opt_bounded(lambda t: -ll4d(t, 0.30), r4d.x[1:], bnds4f)
        agg = []
        for nm, grp in s.groupby("Name"):
            ng = len(grp)
            agg.append({
                "Name": nm, "z": grp["z"].iloc[0], "logF2500A": grp["logF2500A"].iloc[0], "e_FUV": grp["e_FUV"].iloc[0],
                "logF2keV": grp["logF2keV"].mean(), "e_FX": float(np.sqrt(np.sum(grp["e_FX"].values ** 2)) / ng),
                "logF2keVlim": grp["logF2keVlim"].min(), "Gamma": grp["Gamma"].mean(),
            })
        sm = pd.DataFrame(agg)
        m1m = rp.fit_simple_om(sm["z"].values, sm["logF2500A"].values, sm["e_FUV"].values, sm["logF2keV"].values, sm["e_FX"].values)
        ll4m = rp.make_hier_loglike(sm["z"].values, sm["logF2500A"].values, sm["e_FUV"].values, sm["logF2keV"].values, sm["e_FX"].values, sm["logF2keVlim"].values, sm["Gamma"].values, True, True)
        r4m = rp.opt_bounded(lambda t: -ll4m(t), [0.2, 26.55, 0.58, np.log(0.25), -0.8, 1.5, 0.15, np.log(0.32)], bnds4)
        r4m03 = rp.opt_bounded(lambda t: -ll4m(t, 0.30), r4m.x[1:], bnds4f)
        uniq_omc_rows.append({
            "Om_cut": f"{omc:.2f}", "N_uniq": int(len(sd)),
            "deepest_M1_Om": m1d["Om_fit"], "deepest_M1_sigma_03": m1d["sigma_vs_03"],
            "deepest_M4_190_Om": round(float(r4d.x[0]), 4), "deepest_M4_190_sigma_03": round(float(math.sqrt(max(0.0, 2.0 * (r4d03.fun - r4d.fun)))), 2),
            "mean_M1_Om": m1m["Om_fit"], "mean_M1_sigma_03": m1m["sigma_vs_03"],
            "mean_M4_190_Om": round(float(r4m.x[0]), 4), "mean_M4_190_sigma_03": round(float(math.sqrt(max(0.0, 2.0 * (r4m03.fun - r4m.fun)))), 2),
        })

    out = {
        "fixed_point_iteration_om_cut": fp_out,
        "efron_petrosian_1992_tau": ep_rows,
        "lusso_grp6_bisogni_edd_reconciliation": {
            "N_lusso_grp6_zge07": int(len(lg6)),
            "N_match_bisogni_precut": int(np.sum(m_pre)),
            "N_match_bisogni_edd03": int(np.sum(m_ed)),
            "N_in_precut_but_fail_edd03": int(np.sum(m_pre & ~m_ed)),
            "N_outside_precut_gamma_cut": int(np.sum(~m_pre)),
            "N_bisogni_edd03_uniq_not_in_grp6": int(len(be_only)),
            "all_grp6_542": {"M1_Om": m1_all["Om_fit"], "M1_sigma_03": m1_all["sigma_vs_03"]},
            "matched_486_lusso_cols": {"M1_Om": m1_l486["Om_fit"], "M1_sigma_03": m1_l486["sigma_vs_03"]},
            "matched_486_bisogni_deepest_cols": {"M1_Om": m1_b486["Om_fit"], "M1_sigma_03": m1_b486["sigma_vs_03"]},
            "unmatched_56_lusso_cols": {"M1_Om": m1_f56["Om_fit"], "M1_sigma_03": m1_f56["sigma_vs_03"], "z_med": round(float(lg_fail["z"].median()), 3), "mean_gammax": round(float(lg_fail["gammax"].mean()), 3)},
            "bisogni_only_380_uniq": {"M1_Om": m1_b380["Om_fit"], "M1_sigma_03": m1_b380["sigma_vs_03"], "z_med": round(float(be_only["z"].median()), 3)},
            "matched_486_col_diffs": {
                "dlogFX_mean": round(float(dfx.mean()), 4), "dlogFX_med": round(float(np.median(dfx)), 4), "dlogFX_std": round(float(dfx.std()), 4),
                "dlogFUV_mean": round(float(dfuv.mean()), 4), "dlogFUV_med": round(float(np.median(dfuv)), 4),
                "dGamma_mean": round(float(dg.mean()), 4), "dGamma_med": round(float(np.median(dg)), 4), "dGamma_std": round(float(dg.std()), 4),
            },
        },
        "quasar_grouped_5fold_oos_cv": cv_rows,
        "unique_quasar_om_cut_sweep": uniq_omc_rows,
        "runtime_s": round(time.time() - t0, 1),
    }
    with open(args.out, "w") as f:
        json.dump(out, f, indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
