#!/usr/bin/env python3
"""
Companion verification script for PC-002783:
  1. Quasar-clustered bootstrap (500 resamples by unique quasar Name) for Pillar 1
     Gamma_ref-free flux-limit and disjoint exposure-time diagnostics (pre-cut N=2,220 & Edd-cut N=1,231).
  2. Calibrated logF2keVlim (+1.0*log10(1+z)) evolution test at Omega_m=0.30 and
     composite prior Gamma_ref ~ N(1.95, 0.05^2) profile CI.
  3. Joint Pantheon+ + Bisogni+2021 flat wCDM (Omega_m, w) equation-of-state test
     across Gamma_ref on both pre-cut (N=2,220) and Eddington-selected (N=1,231) samples.
  4. Bisogni+2021 Sec. 3.4 deep stress tests: (k*delta_obs, Omega_m_cut) grid,
     3-stratum depth/Gamma audit, 3x 3-sigma clipping, calibrated flim+log10(1+z) across Om_cut,
     and Eddington-cut forward mocks (Om_true=0.30 & 1.00, N_mock=20 each).
  5. Converged 16,000-step emcee MCMC on the published Eddington-selected N=1,231 sample
     (fixed Gamma_ref=1.90 & 9-parameter Gamma_ref~N(1.95, 0.05^2), log-uniform & linear Om priors).

Usage:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 verify_extended_checks.py --out results_extended_checks.json
"""
import argparse, json, math, os, time
import numpy as np
import emcee
from scipy.special import ndtr
from scipy.stats import chi2
import reproduce_pc002783 as rp

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(HERE, "results_extended_checks.json"))
    args = ap.parse_args()
    t0 = time.time()

    bis = rp.load_bisogni2021()
    pp = rp.load_pantheon_plus()
    bc = bis[(bis["Gamma"] >= 1.7) & (bis["Gamma"] <= 2.8) & (bis["z"] >= 0.7)].reset_index(drop=True)
    z, fuv, efuv, fx, efx, flim, gam = (
        bc["z"].values, bc["logF2500A"].values, bc["e_FUV"].values,
        bc["logF2keV"].values, bc["e_FX"].values, bc["logF2keVlim"].values, bc["Gamma"].values,
    )
    l1z = np.log10(1.0 + z)
    zp1_3, pref_z = rp.precompute_gl_arrays(z)
    efx2, efuv2 = np.ascontiguousarray(efx ** 2), np.ascontiguousarray(efuv ** 2)
    fuv_c, fx_c, gam_c, l1z_c = map(np.ascontiguousarray, (fuv, fx, gam, l1z))
    flim_10 = np.ascontiguousarray(flim + 1.0 * l1z)
    gl_w_c = np.ascontiguousarray(rp.COSMO.w)
    bnds4 = rp.bounds_for_model(True, True, False)
    bnds4f = rp.bounds_for_model(True, True, True)

    out = {}

    # 1. Quasar-clustered bootstrap (500 resamples by unique quasar Name)
    rng = np.random.default_rng(20265555)
    uniq_names = bc["Name"].unique()
    name_to_idx = bc.groupby("Name").indices
    idx_list = [name_to_idx[n] for n in uniq_names]
    n_u = len(idx_list)
    clim_b, dax40_b, dax60_b = [], [], []
    for _ in range(500):
        draw = rng.integers(0, n_u, size=n_u)
        rows = np.concatenate([idx_list[i] for i in draw])
        sub = bc.iloc[rows]
        X = np.column_stack([np.ones(len(sub)), sub["logF2500A"].values, np.log10(1.0 + sub["z"].values), sub["logF2keVlim"].values])
        clim_b.append(float(np.linalg.lstsq(X, sub["logF2keV"].values, rcond=None)[0][3]))
        for cut_s, store in [(40000.0, dax40_b), (60000.0, dax60_b)]:
            m_hi = sub["ExpTime"].values >= cut_s
            if np.sum(m_hi) > 20 and np.sum(~m_hi) > 20:
                s1, s2 = sub.iloc[np.flatnonzero(~m_hi)], sub.iloc[np.flatnonzero(m_hi)]
                b1 = np.linalg.lstsq(np.column_stack([np.ones(len(s1)), s1["logLUV_03"] - 30.5, np.log10(1.0 + s1["z"])]), s1["logLX_03"].values, rcond=None)[0]
                b2 = np.linalg.lstsq(np.column_stack([np.ones(len(s2)), s2["logLUV_03"] - 30.5, np.log10(1.0 + s2["z"])]), s2["logLX_03"].values, rcond=None)[0]
                store.append(float(b1[2] - b2[2]))
    out["quasar_clustered_bootstrap_N500"] = {
        "n_unique_clusters": int(n_u),
        "c_lim_clean": {"point": 0.2110, "cluster_boot_se": round(float(np.std(clim_b)), 4), "cluster_sigma": round(0.2110 / float(np.std(clim_b)), 2)},
        "disjoint_cut_40ks": {"point": 0.5957, "cluster_boot_se": round(float(np.std(dax40_b)), 4), "cluster_sigma": round(0.5957 / float(np.std(dax40_b)), 2)},
        "disjoint_cut_60ks": {"point": 0.7201, "cluster_boot_se": round(float(np.std(dax60_b)), 4), "cluster_sigma": round(0.7201 / float(np.std(dax60_b)), 2)},
    }

    # 2. Calibrated flim+1.0*l1z: evolution at Om=0.30 & composite prior N(1.95, 0.05^2)
    ev10 = []
    for gr in [1.90, 1.95, 2.00, 2.06, 2.112]:
        def _nll_c(th, free_ev=False):
            b0, g, lsig, c0, c1, de, lse = th[:7]
            b1, g1 = (th[7], th[8]) if free_ev else (0.0, 0.0)
            return -float(rp._m4_ll_fast(0.30, b0, g, math.exp(lsig), c0, c1, de, math.exp(lse), gr, b1, g1,
                                         fuv_c, efuv2, fx_c, efx2, flim_10, gam_c, l1z_c, zp1_3, pref_z, gl_w_c))
        r0 = rp.opt_bounded(_nll_c, [26.55, 0.56, np.log(0.26), -0.9, 1.8, -0.2, np.log(0.23)], bnds4f)
        re = rp.opt_bounded(lambda t: _nll_c(t, True), list(r0.x) + [0.0, 0.0], bnds4f + [(-2.0, 2.0), (-2.0, 2.0)])
        dc = max(0.0, 2.0 * (r0.fun - re.fun))
        ev10.append({"Gamma_ref": gr, "b1": round(float(re.x[7]), 4), "g1": round(float(re.x[8]), 4),
                     "dchi2_df2": round(float(dc), 2), "p_value": float(f"{chi2.sf(dc, 2):.4g}")})

    def _nll_pr10(th, fix_Om=None):
        k = 0
        Om = fix_Om if fix_Om is not None else th[0]
        if fix_Om is None:
            k = 1
        b0, g, lsig, c0, c1, de, lse, gr = th[k:k + 8]
        ll = rp._m4_ll_fast(Om, b0, g, math.exp(lsig), c0, c1, de, math.exp(lse), gr, 0.0, 0.0,
                            fuv_c, efuv2, fx_c, efx2, flim_10, gam_c, l1z_c, zp1_3, pref_z, gl_w_c)
        return -float(ll - 0.5 * ((gr - 1.95) / 0.05) ** 2)
    rpr = rp.opt_bounded(_nll_pr10, [0.35, 26.55, 0.56, np.log(0.26), -0.9, 1.8, -0.2, np.log(0.23), 1.95], bnds4 + [(1.5, 2.5)])
    rpr03 = rp.opt_bounded(lambda t: _nll_pr10(t, 0.30), rpr.x[1:], bnds4f + [(1.5, 2.5)])
    ci_pr10 = rp.profile_om_ci68(lambda ov: rp.opt_bounded(lambda t: _nll_pr10(t, ov), rpr.x[1:], bnds4f + [(1.5, 2.5)]).fun, rpr.x[0], rpr.fun)
    out["calibrated_flim_plus1_evol_and_prior"] = {
        "evol_at_Om03": ev10,
        "prior_N195_005": {
            "Om_fit": round(float(rpr.x[0]), 4), "Gamma_ref_hat": round(float(rpr.x[8]), 4),
            "Om_ci68": ci_pr10, "dchi2_vs_03": round(float(max(0.0, 2.0 * (rpr03.fun - rpr.fun))), 3),
            "sigma_vs_03": round(float(np.sqrt(max(0.0, 2.0 * (rpr03.fun - rpr.fun)))), 2),
        },
    }

    # 3. Joint Pantheon+ + Bisogni+2021 flat wCDM (Om, w) test across Gamma_ref
    z_sn, mu_sn, emu_sn = pp["zHD"].values, pp["MU_SH0ES"].values, pp["MU_SH0ES_ERR_DIAG"].values
    nodes, weights = np.polynomial.legendre.leggauss(16)
    gl_t, gl_w = 0.5 * (nodes + 1.0), 0.5 * weights
    def dL_wcdm(z_a, Om, w):
        zp = z_a[:, None] * gl_t[None, :]
        E2 = Om * (1.0 + zp) ** 3 + (1.0 - Om) * (1.0 + zp) ** (3.0 * (1.0 + w))
        if np.any(E2 <= 1e-12):
            return np.full_like(z_a, -1.0)
        return (rp.C_KMS / 70.0) * (1.0 + z_a) * (z_a * ((1.0 / np.sqrt(E2)) @ gl_w))
    def nll_sn_w(th):
        dl = dL_wcdm(z_sn, th[0], th[1])
        if np.any(dl <= 0):
            return 1e12
        return float(0.5 * np.sum(((mu_sn - (5.0 * np.log10(dl) + 25.0 + th[2])) / emu_sn) ** 2))
    r_sn_lc = rp.opt_bounded(lambda t: nll_sn_w([t[0], -1.0, t[1]]), [0.35, -0.09], [(0.05, 0.95), (-2.0, 2.0)])
    r_sn_w = rp.opt_bounded(nll_sn_w, [0.30, -0.90, -0.09], [(0.05, 0.95), (-2.5, -0.2), (-2.0, 2.0)])
    wcdm_out = {
        "Pantheon_only": {
            "LCDM_Om": round(float(r_sn_lc.x[0]), 4), "wCDM_Om": round(float(r_sn_w.x[0]), 4),
            "wCDM_w": round(float(r_sn_w.x[1]), 3),
            "dchi2_w_ne_m1": round(float(max(0.0, 2.0 * (r_sn_lc.fun - r_sn_w.fun))), 2),
            "sigma_w_ne_m1": round(float(np.sqrt(max(0.0, 2.0 * (r_sn_lc.fun - r_sn_w.fun)))), 2),
        }
    }
    for tag, flim_use in [("raw_flim", flim), ("cal_flim_plus1", flim_10)]:
        rows_w = []
        for label, use_m4, gref in [("M1_raw", False, 1.90), ("M4_1.90", True, 1.90), ("M4_1.95", True, 1.95), ("M4_2.00", True, 2.00), ("M4_2.112", True, 2.112)]:
            if tag == "cal_flim_plus1" and not use_m4:
                continue
            dg = gam - gref
            def _nll_jw(th, fix_w=None):
                if fix_w is None:
                    Om, w, dm = th[0], th[1], th[2]
                    rest = th[3:]
                else:
                    Om, w, dm = th[0], fix_w, th[1]
                    rest = th[2:]
                dl_s = dL_wcdm(z_sn, Om, w)
                dl_q = dL_wcdm(z, Om, w)
                if np.any(dl_s <= 0) or np.any(dl_q <= 0):
                    return 1e12
                cs = 0.5 * np.sum(((mu_sn - (5.0 * np.log10(dl_s) + 25.0 + dm)) / emu_sn) ** 2)
                l4d = np.log10(4.0 * np.pi * (dl_q * rp.MPC_CM) ** 2) + 0.4 * dm
                b0, g, lsig = rest[:3]
                sig = math.exp(lsig)
                mu = b0 + g * (fuv + l4d - 30.5) - l4d
                if use_m4:
                    c0, c1, de, lse = rest[3:7]
                    se = math.exp(lse)
                    mu = mu + (c0 + c1 * l1z) * dg
                var = sig ** 2 + efx ** 2 + (g * efuv) ** 2
                ll = -0.5 * np.log(2.0 * np.pi * var) - 0.5 * (fx - mu) ** 2 / var
                if use_m4:
                    y0 = flim_use + de
                    ll = ll + rp.log_ndtr((fx - y0) / se) - rp.log_ndtr((mu - y0) / np.sqrt(var + se ** 2))
                v = float(cs - np.sum(ll))
                return v if np.isfinite(v) else 1e12
            ex_x = [-0.9, 1.8, 0.0, np.log(0.24)] if use_m4 else []
            ex_b = [(-3.0, 3.0), (-3.0, 5.0), (-2.0, 2.0), (np.log(0.02), np.log(1.8))] if use_m4 else []
            b_lc = [(0.05, 0.95), (-2.0, 2.0), (24.0, 29.0), (0.2, 1.0), (np.log(0.03), np.log(0.9))] + ex_b
            b_wc = [(0.05, 0.95), (-2.5, -0.2), (-2.0, 2.0), (24.0, 29.0), (0.2, 1.0), (np.log(0.03), np.log(0.9))] + ex_b
            rlc = rp.opt_bounded(lambda t: _nll_jw(t, -1.0), [0.35, -0.09, 26.55, 0.56, np.log(0.26)] + ex_x, b_lc)
            rwc = rp.opt_bounded(_nll_jw, [0.35, -1.0, -0.09, 26.55, 0.56, np.log(0.26)] + ex_x, b_wc)
            dc = max(0.0, 2.0 * (rlc.fun - rwc.fun))
            rows_w.append({
                "Model": label, "LCDM_Om": round(float(rlc.x[0]), 4),
                "wCDM_Om": round(float(rwc.x[0]), 4), "wCDM_w": round(float(rwc.x[1]), 3),
                "dchi2_w_ne_m1": round(float(dc), 2), "sigma_w_ne_m1": round(float(np.sqrt(dc)), 2),
            })
        wcdm_out[tag] = rows_w
    out["joint_pantheon_bisogni_wcdm"] = wcdm_out

    # 4. Quasar-clustered bootstrap (500 resamples) & flat wCDM on Bisogni+2021 Sec. 3.4 Eddington-selected sample (N=1,231)
    bc_edd = rp.apply_bisogni_eddington_cut(bc, om_cut=0.30, k_delta=0.6)
    rng_e = np.random.default_rng(20265556)
    unames_e = bc_edd["Name"].unique()
    n2i_e = bc_edd.groupby("Name").indices
    ilist_e = [n2i_e[n] for n in unames_e]
    n_ue = len(ilist_e)
    X_cl_e = np.column_stack([np.ones(len(bc_edd)), bc_edd["logF2500A"].values, np.log10(1.0 + bc_edd["z"].values), bc_edd["logF2keVlim"].values])
    clim_pt_e = float(np.linalg.lstsq(X_cl_e, bc_edd["logF2keV"].values, rcond=None)[0][3])
    dax_pts_e = {}
    for cut_s, ktag in [(40000.0, "40ks"), (60000.0, "60ks")]:
        mh = bc_edd["ExpTime"].values >= cut_s
        s1, s2 = bc_edd.iloc[np.flatnonzero(~mh)], bc_edd.iloc[np.flatnonzero(mh)]
        b1 = np.linalg.lstsq(np.column_stack([np.ones(len(s1)), s1["logLUV_03"] - 30.5, np.log10(1.0 + s1["z"])]), s1["logLX_03"].values, rcond=None)[0]
        b2 = np.linalg.lstsq(np.column_stack([np.ones(len(s2)), s2["logLUV_03"] - 30.5, np.log10(1.0 + s2["z"])]), s2["logLX_03"].values, rcond=None)[0]
        dax_pts_e[ktag] = float(b1[2] - b2[2])
    clim_be, dax40_be, dax60_be = [], [], []
    for _ in range(500):
        rows = np.concatenate([ilist_e[i] for i in rng_e.integers(0, n_ue, size=n_ue)])
        sub = bc_edd.iloc[rows]
        Xs = np.column_stack([np.ones(len(sub)), sub["logF2500A"].values, np.log10(1.0 + sub["z"].values), sub["logF2keVlim"].values])
        clim_be.append(float(np.linalg.lstsq(Xs, sub["logF2keV"].values, rcond=None)[0][3]))
        for cut_s, store in [(40000.0, dax40_be), (60000.0, dax60_be)]:
            mh = sub["ExpTime"].values >= cut_s
            if np.sum(mh) > 15 and np.sum(~mh) > 15:
                s1, s2 = sub.iloc[np.flatnonzero(~mh)], sub.iloc[np.flatnonzero(mh)]
                b1 = np.linalg.lstsq(np.column_stack([np.ones(len(s1)), s1["logLUV_03"] - 30.5, np.log10(1.0 + s1["z"])]), s1["logLX_03"].values, rcond=None)[0]
                b2 = np.linalg.lstsq(np.column_stack([np.ones(len(s2)), s2["logLUV_03"] - 30.5, np.log10(1.0 + s2["z"])]), s2["logLX_03"].values, rcond=None)[0]
                store.append(float(b1[2] - b2[2]))
    out["quasar_clustered_bootstrap_edd_N1231"] = {
        "N_obs": int(len(bc_edd)), "n_unique_clusters": int(n_ue),
        "c_lim_edd": {"point": round(clim_pt_e, 4), "cluster_boot_se": round(float(np.std(clim_be)), 4), "cluster_sigma": round(clim_pt_e / float(np.std(clim_be)), 2)},
        "disjoint_cut_40ks": {"point": round(dax_pts_e["40ks"], 4), "cluster_boot_se": round(float(np.std(dax40_be)), 4), "cluster_sigma": round(dax_pts_e["40ks"] / float(np.std(dax40_be)), 2)},
        "disjoint_cut_60ks": {"point": round(dax_pts_e["60ks"], 4), "cluster_boot_se": round(float(np.std(dax60_be)), 4), "cluster_sigma": round(dax_pts_e["60ks"] / float(np.std(dax60_be)), 2)},
    }

    ze, fuve, efuve, fxe, efxe, flime, game = (
        bc_edd["z"].values, bc_edd["logF2500A"].values, bc_edd["e_FUV"].values,
        bc_edd["logF2keV"].values, bc_edd["e_FX"].values, bc_edd["logF2keVlim"].values, bc_edd["Gamma"].values,
    )
    l1ze = np.log10(1.0 + ze)
    wcdm_edd = []
    for label, use_m4, gref in [("M1_edd", False, 1.90), ("M4_edd_1.90", True, 1.90), ("M4_edd_1.95", True, 1.95), ("M4_edd_2.00", True, 2.00), ("M4_edd_2.041", True, 2.041)]:
        dge = game - gref
        def _nll_jwe(th, fix_w=None):
            if fix_w is None:
                Om, w, dm, rest = th[0], th[1], th[2], th[3:]
            else:
                Om, w, dm, rest = th[0], fix_w, th[1], th[2:]
            dl_s, dl_q = dL_wcdm(z_sn, Om, w), dL_wcdm(ze, Om, w)
            if np.any(dl_s <= 0) or np.any(dl_q <= 0):
                return 1e12
            cs = 0.5 * np.sum(((mu_sn - (5.0 * np.log10(dl_s) + 25.0 + dm)) / emu_sn) ** 2)
            l4d = np.log10(4.0 * np.pi * (dl_q * rp.MPC_CM) ** 2) + 0.4 * dm
            b0, g, lsig = rest[:3]
            sig = math.exp(lsig)
            mu = b0 + g * (fuve + l4d - 30.5) - l4d
            if use_m4:
                c0, c1, de, lse = rest[3:7]
                se = math.exp(lse)
                mu = mu + (c0 + c1 * l1ze) * dge
            var = sig ** 2 + efxe ** 2 + (g * efuve) ** 2
            ll = -0.5 * np.log(2.0 * np.pi * var) - 0.5 * (fxe - mu) ** 2 / var
            if use_m4:
                y0 = flime + de
                ll = ll + rp.log_ndtr((fxe - y0) / se) - rp.log_ndtr((mu - y0) / np.sqrt(var + se ** 2))
            v = float(cs - np.sum(ll))
            return v if np.isfinite(v) else 1e12
        ex_x = [-0.8, 1.5, 0.17, np.log(0.32)] if use_m4 else []
        ex_b = [(-3.0, 3.0), (-3.0, 5.0), (-2.0, 2.0), (np.log(0.02), np.log(1.8))] if use_m4 else []
        b_lc = [(0.05, 0.95), (-2.0, 2.0), (24.0, 29.0), (0.2, 1.0), (np.log(0.03), np.log(0.9))] + ex_b
        b_wc = [(0.05, 0.95), (-2.5, -0.2), (-2.0, 2.0), (24.0, 29.0), (0.2, 1.0), (np.log(0.03), np.log(0.9))] + ex_b
        rlc = rp.opt_bounded(lambda t: _nll_jwe(t, -1.0), [0.35, -0.09, 26.55, 0.58, np.log(0.25)] + ex_x, b_lc)
        rwc = rp.opt_bounded(_nll_jwe, [0.35, -1.0, -0.09, 26.55, 0.58, np.log(0.25)] + ex_x, b_wc)
        dc = max(0.0, 2.0 * (rlc.fun - rwc.fun))
        wcdm_edd.append({
            "Model": label, "LCDM_Om": round(float(rlc.x[0]), 4),
            "wCDM_Om": round(float(rwc.x[0]), 4), "wCDM_w": round(float(rwc.x[1]), 3),
            "dchi2_w_ne_m1": round(float(dc), 2), "sigma_w_ne_m1": round(float(np.sqrt(dc)), 2),
        })
    out["joint_pantheon_bisogni_wcdm_edd_N1231"] = wcdm_edd

    # 5. (k*delta_obs, Omega_m_cut) grid, 3-stratum audit, 3x 3-sigma clipping & calibrated flim+log10(1+z) across Om_cut
    kd_grid = []
    for kd in [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]:
        row_kd = {"k_delta_obs": kd}
        for omc in [0.30, 1.00, 2.50]:
            sk = rp.apply_bisogni_eddington_cut(bc, omc, kd)
            m1k = rp.fit_simple_om(sk["z"].values, sk["logF2500A"].values, sk["e_FUV"].values, sk["logF2keV"].values, sk["e_FX"].values)
            row_kd[f"Om_cut_{omc:.1f}"] = {"N": int(len(sk)), "M1_Om": m1k["Om_fit"], "M1_sigma_03": m1k["sigma_vs_03"]}
        kd_grid.append(row_kd)
    out["eddington_kdelta_vs_omcut_grid"] = kd_grid

    l4d_03 = rp.COSMO.log4piDL2(bc["z"].values, 0.30, 70.0)
    l4d_25 = rp.COSMO.log4piDL2(bc["z"].values, 2.50, 70.0)
    m03_v = (0.642 * (bc["logF2500A"].values + l4d_03) + 6.965 - l4d_03) - bc["logF2keVlim"].values
    m25_v = (0.642 * (bc["logF2500A"].values + l4d_25) + 6.965 - l4d_25) - bc["logF2keVlim"].values
    strata_rows = []
    for slab, smask in [
        ("pass_Om03_N1231", m03_v > 0.6),
        ("added_Om03_to_25_N394", (m03_v <= 0.6) & (m25_v > 0.6)),
        ("fail_even_Om25_N595", m25_v <= 0.6),
    ]:
        ss = bc[smask]
        fx_fl = ss["logF2keV"] - ss["logF2keVlim"]
        res03 = ss["logLX_03"] - (26.55 + 0.58 * (ss["logLUV_03"] - 30.5))
        bs, ses, _ = rp.ols_fit(np.column_stack([np.ones(len(ss)), ss["logLUV_03"] - 30.5, np.log10(1.0 + ss["z"])]), ss["logLX_03"].values)
        strata_rows.append({
            "stratum": slab, "N": int(len(ss)), "z_med": round(float(ss["z"].median()), 3),
            "mean_Gamma": round(float(ss["Gamma"].mean()), 4), "med_ExpTime_ks": round(float(ss["ExpTime"].median() / 1e3), 1),
            "med_Cts": round(float(ss["Cts"].median()), 1), "med_fx_minus_flim": round(float(fx_fl.median()), 3),
            "frac_fx_lt_flim_pct": round(float(100.0 * np.mean(fx_fl < 0.0)), 1),
            "mean_resid_Om03": round(float(res03.mean()), 4), "gamma_ols": round(float(bs[1]), 4),
            "a_z": round(float(bs[2]), 4), "a_z_se": round(float(ses[2]), 4), "a_z_sigma": round(float(bs[2] / ses[2]), 2),
        })
    s_clip = bc_edd.copy()
    for _ in range(3):
        Xc = np.column_stack([np.ones(len(s_clip)), s_clip["logLUV_03"] - 30.5])
        bc_fit, _, _ = rp.ols_fit(Xc, s_clip["logLX_03"].values)
        rc = s_clip["logLX_03"].values - Xc @ bc_fit
        s_clip = s_clip[np.abs(rc) <= 3.0 * np.std(rc)].reset_index(drop=True)
    m1_cl = rp.fit_simple_om(s_clip["z"].values, s_clip["logF2500A"].values, s_clip["e_FUV"].values, s_clip["logF2keV"].values, s_clip["e_FX"].values)
    ll4_cl = rp.make_hier_loglike(s_clip["z"].values, s_clip["logF2500A"].values, s_clip["e_FUV"].values, s_clip["logF2keV"].values, s_clip["e_FX"].values, s_clip["logF2keVlim"].values, s_clip["Gamma"].values, True, True)
    r4_cl = rp.opt_bounded(lambda t: -ll4_cl(t), [0.15, 26.55, 0.58, np.log(0.25), -0.8, 1.5, 0.17, np.log(0.32)], bnds4)
    r4_cl03 = rp.opt_bounded(lambda t: -ll4_cl(t, 0.30), r4_cl.x[1:], bnds4f)
    cal_omc = []
    for otag, omc in [("0.30", 0.30), ("1.00", 1.00), ("2.50", 2.50), ("No_cut", None)]:
        sc = bc if omc is None else rp.apply_bisogni_eddington_cut(bc, omc, 0.6)
        zs, fuvs, efuvs, fxs, efxs, flims, gams = (
            sc["z"].values, sc["logF2500A"].values, sc["e_FUV"].values,
            sc["logF2keV"].values, sc["e_FX"].values, sc["logF2keVlim"].values, sc["Gamma"].values,
        )
        l1zs = np.ascontiguousarray(np.log10(1.0 + zs))
        zp1_3s, pref_zs = rp.precompute_gl_arrays(zs)
        efx2s, efuv2s = np.ascontiguousarray(efxs ** 2), np.ascontiguousarray(efuvs ** 2)
        fuvcs, fxcs, gamcs = map(np.ascontiguousarray, (fuvs, fxs, gams))
        fl_cal = np.ascontiguousarray(flims + 1.0 * l1zs)
        r_cal = {"Om_cut": otag, "N": int(len(sc))}
        for gr in [1.90, 1.95, 2.00]:
            def _n4c(th, fix_Om=None):
                k = 0
                Om = fix_Om if fix_Om is not None else th[0]
                if fix_Om is None:
                    k = 1
                b0, g, lsig, c0, c1, de, lse = th[k:k + 7]
                return -float(rp._m4_ll_fast(Om, b0, g, math.exp(lsig), c0, c1, de, math.exp(lse), gr, 0.0, 0.0,
                                             fuvcs, efuv2s, fxcs, efx2s, fl_cal, gamcs, l1zs, zp1_3s, pref_zs, gl_w_c))
            rc4 = rp.opt_bounded(_n4c, [0.2, 26.55, 0.58, np.log(0.25), -0.8, 1.5, -0.2, np.log(0.28)], bnds4)
            rc403 = rp.opt_bounded(lambda t: _n4c(t, 0.30), rc4.x[1:], bnds4f)
            r_cal[f"cal_gref_{gr}"] = {"Om": round(float(rc4.x[0]), 4), "sigma_03": round(float(np.sqrt(max(0.0, 2.0 * (rc403.fun - rc4.fun)))), 2)}
        cal_omc.append(r_cal)
    out["eddington_strata_clip_and_calflim"] = {
        "three_disjoint_strata": strata_rows,
        "iterative_3sigma_clip_N1231": {
            "N_after": int(len(s_clip)), "n_dropped": int(len(bc_edd) - len(s_clip)),
            "M1_Om": m1_cl["Om_fit"], "M1_sigma_03": m1_cl["sigma_vs_03"],
            "M4_190_Om": round(float(r4_cl.x[0]), 4), "M4_190_sigma_03": round(float(np.sqrt(max(0.0, 2.0 * (r4_cl03.fun - r4_cl.fun)))), 2),
        },
        "calibrated_flim_plus1_across_Om_cut": cal_omc,
    }

    # 5b. M2 (untruncated + Gamma_X-pivot) across Om_cut & all-z (z>0.48) across Om_cut
    bnds2, bnds2f = rp.bounds_for_model(False, True, False), rp.bounds_for_model(False, True, True)
    m2_omc = []
    for otag, omc in [("0.10", 0.10), ("0.30", 0.30), ("0.50", 0.50), ("0.70", 0.70), ("1.00", 1.00), ("1.50", 1.50), ("2.50", 2.50), ("No_cut", None)]:
        sc = bc if omc is None else rp.apply_bisogni_eddington_cut(bc, omc, 0.6)
        zs, fuvs, efuvs, fxs, efxs, flims, gams = (
            sc["z"].values, sc["logF2500A"].values, sc["e_FUV"].values,
            sc["logF2keV"].values, sc["e_FX"].values, sc["logF2keVlim"].values, sc["Gamma"].values,
        )
        ll1s = rp.make_hier_loglike(zs, fuvs, efuvs, fxs, efxs, flims, gams, False, False)
        r1s = rp.opt_bounded(lambda t: -ll1s(t), [0.8, 26.55, 0.58, np.log(0.25)], rp.bounds_for_model(False, False, False))
        bic1s = 2.0 * r1s.fun + 4.0 * np.log(len(sc))
        row_m2 = {"Om_cut": otag, "N": int(len(sc))}
        for gr in [1.90, 1.95, 2.00]:
            ll2s = rp.make_hier_loglike(zs, fuvs, efuvs, fxs, efxs, flims, gams - (gr - 1.90), False, True)
            r2s = rp.opt_bounded(lambda t: -ll2s(t), [0.3, 26.55, 0.58, np.log(0.25), -0.7, 1.4], bnds2)
            r2s03 = rp.opt_bounded(lambda t: -ll2s(t, 0.30), r2s.x[1:], bnds2f)
            row_m2[f"M2_{gr:.2f}"] = {
                "Om": round(float(r2s.x[0]), 4),
                "sigma_03": round(float(np.sqrt(max(0.0, 2.0 * (r2s03.fun - r2s.fun)))), 2),
                "dBIC_vs_M1": round(float((2.0 * r2s.fun + 6.0 * np.log(len(sc))) - bic1s), 1),
            }
        m2_omc.append(row_m2)
    bc_allz = bis[(bis["Gamma"] >= 1.7) & (bis["Gamma"] <= 2.8)].reset_index(drop=True)
    allz_omc = []
    for omc in [0.30, 1.00, 2.50]:
        sa = rp.apply_bisogni_eddington_cut(bc_allz, omc, 0.6)
        m1a = rp.fit_simple_om(sa["z"].values, sa["logF2500A"].values, sa["e_FUV"].values, sa["logF2keV"].values, sa["e_FX"].values)
        ll4a = rp.make_hier_loglike(sa["z"].values, sa["logF2500A"].values, sa["e_FUV"].values, sa["logF2keV"].values, sa["e_FX"].values, sa["logF2keVlim"].values, sa["Gamma"].values, True, True)
        r4a = rp.opt_bounded(lambda t: -ll4a(t), [0.4, 26.55, 0.58, np.log(0.25), -0.8, 1.5, 0.15, np.log(0.32)], bnds4)
        r4a03 = rp.opt_bounded(lambda t: -ll4a(t, 0.30), r4a.x[1:], bnds4f)
        allz_omc.append({
            "Om_cut": omc, "N": int(len(sa)), "N_uniq": int(sa["Name"].nunique()),
            "M1_Om": m1a["Om_fit"], "M1_sigma_03": m1a["sigma_vs_03"],
            "M4_190_Om": round(float(r4a.x[0]), 4),
            "M4_190_sigma_03": round(float(np.sqrt(max(0.0, 2.0 * (r4a03.fun - r4a.fun)))), 2),
        })
    out["m2_and_allz_across_omcut"] = {"M2_zge07": m2_omc, "allz_gt048": allz_omc}

    # 6. Forward mocks WITH Bisogni+2021 Sec. 3.4 Eddington cut at Om_cut in {0.30, 1.00, 2.50, None}
    rng_mk = np.random.default_rng(20270102)
    n_mk = 20
    mk_out = {}
    for om_true in [0.30, 1.00]:
        st_d = {omc: {"N": [], "m1_om": [], "m1_s03": [], "m1_str": [], "m4_om": [], "m4_s03": [], "m4_str": []} for omc in [0.30, 1.00, 2.50, None]}
        for _ in range(n_mk):
            n_par = 14000
            idx = rng_mk.integers(0, len(bc), size=n_par)
            zm, fuvm, flimm = bc["z"].values[idx], bc["logF2500A"].values[idx], bc["logF2keVlim"].values[idx]
            egm = np.clip(bc["e_Gam"].values[idx], 0.05, 0.80)
            efxm = np.clip(bc["e_FX"].values[idx], 0.02, 0.35)
            efuvm = np.clip(bc["e_FUV"].values[idx], 0.005, 0.15)
            l1zm = np.log10(1.0 + zm)
            l4dm = rp.COSMO.log4piDL2(zm, om_true, 70.0)
            fx_tr = 26.55 + 0.58 * (fuvm + l4dm - 30.5) - l4dm + rng_mk.normal(0.0, 0.25, n_par)
            gam_obs = rng_mk.normal(1.92, 0.18, n_par) + rng_mk.normal(0.0, egm)
            fx_obs = fx_tr + (-0.65 + 1.45 * l1zm) * (gam_obs - 1.90) + rng_mk.normal(0.0, efxm)
            keep = (rng_mk.random(n_par) < ndtr((fx_obs - (flimm + 0.30)) / 0.25)) & (gam_obs >= 1.7) & (gam_obs <= 2.8)
            ki = np.flatnonzero(keep)[:2220]
            zm_k, fuvm_k, efuvm_k, fx_k, efxm_k, flim_k, gam_k, l1z_k = zm[ki], fuvm[ki], efuvm[ki], fx_obs[ki], efxm[ki], flimm[ki], gam_obs[ki], l1zm[ki]
            for omc in [0.30, 1.00, 2.50, None]:
                if omc is None:
                    mc = np.ones(len(ki), dtype=bool)
                else:
                    l4dc = rp.COSMO.log4piDL2(zm_k, omc, 70.0)
                    mc = ((0.642 * (fuvm_k + l4dc) + 6.965 - l4dc) - flim_k) > 0.6
                zs, fs, efs, ys, eys, fls, gs, l1s = zm_k[mc], fuvm_k[mc], efuvm_k[mc], fx_k[mc], efxm_k[mc], flim_k[mc], gam_k[mc], l1z_k[mc]
                ll1 = rp.make_hier_loglike(zs, fs, efs, ys, eys, fls, gs, False, False)
                r1 = rp.opt_bounded(lambda t: -ll1(t), [1.0, 26.5, 0.56, np.log(0.25)], rp.bounds_for_model(False, False, False))
                r1_03 = rp.opt_bounded(lambda t: -ll1(t, 0.30), r1.x[1:], rp.bounds_for_model(False, False, True))
                r1_tr = rp.opt_bounded(lambda t: -ll1(t, om_true), r1.x[1:], rp.bounds_for_model(False, False, True))
                zp1_3m, pref_zm = rp.precompute_gl_arrays(zs)
                f_c, y_c, fl_c, g_c, l1_c = map(np.ascontiguousarray, (fs, ys, fls, gs, l1s))
                ey2, ef2 = np.ascontiguousarray(eys ** 2), np.ascontiguousarray(efs ** 2)
                def _n4m(th, fix_Om=None):
                    k = 0
                    Om = fix_Om if fix_Om is not None else th[0]
                    if fix_Om is None:
                        k = 1
                    b0, g, lsig, c0, c1, de, lse = th[k:k + 7]
                    return -float(rp._m4_ll_fast(Om, b0, g, math.exp(lsig), c0, c1, de, math.exp(lse), 1.90, 0.0, 0.0,
                                                 f_c, ef2, y_c, ey2, fl_c, g_c, l1_c, zp1_3m, pref_zm, gl_w_c))
                r4 = rp.opt_bounded(_n4m, [om_true, 26.55, 0.58, np.log(0.25), -0.65, 1.45, 0.30, np.log(0.25)], bnds4)
                r4_03 = rp.opt_bounded(lambda t: _n4m(t, 0.30), r4.x[1:], bnds4f)
                r4_tr = rp.opt_bounded(lambda t: _n4m(t, om_true), r4.x[1:], bnds4f)
                st = st_d[omc]
                st["N"].append(len(zs))
                st["m1_om"].append(float(r1.x[0]))
                st["m1_s03"].append(float(np.sqrt(max(0.0, 2.0 * (r1_03.fun - r1.fun)))))
                st["m1_str"].append(float(np.sqrt(max(0.0, 2.0 * (r1_tr.fun - r1.fun)))))
                st["m4_om"].append(float(r4.x[0]))
                st["m4_s03"].append(float(np.sqrt(max(0.0, 2.0 * (r4_03.fun - r4.fun)))))
                st["m4_str"].append(float(np.sqrt(max(0.0, 2.0 * (r4_tr.fun - r4.fun)))))
        rows_mk = []
        for omc in [0.30, 1.00, 2.50, None]:
            st = st_d[omc]
            rows_mk.append({
                "Om_cut": "No_cut" if omc is None else f"{omc:.2f}",
                "med_N": int(round(float(np.median(st["N"])))),
                "M1_Om_med": round(float(np.median(st["m1_om"])), 3),
                "M1_sig_vs_03_med": round(float(np.median(st["m1_s03"])), 2),
                "M1_sig_vs_true_med": round(float(np.median(st["m1_str"])), 2),
                "M1_frac_ge2s_true": round(float(np.mean(np.array(st["m1_str"]) >= 2.0)), 3),
                "M4_Om_med": round(float(np.median(st["m4_om"])), 3),
                "M4_sig_vs_03_med": round(float(np.median(st["m4_s03"])), 2),
                "M4_sig_vs_true_med": round(float(np.median(st["m4_str"])), 2),
                "M4_frac_ge2s_true": round(float(np.mean(np.array(st["m4_str"]) >= 2.0)), 3),
            })
        mk_out[f"Om_true_{om_true:.2f}"] = rows_mk
    out["eddington_cut_forward_mocks_N20"] = mk_out

    # 7. Converged 16,000-step emcee MCMC on published Eddington-selected N=1,231 sample (8p fixed 1.90 & 9p N(1.95, 0.05^2))
    t_mc_e = time.time()
    zp1_3e, pref_ze = rp.precompute_gl_arrays(ze)
    efx2e, efuv2e = np.ascontiguousarray(efxe ** 2), np.ascontiguousarray(efuve ** 2)
    fuvce, fxce, flimce, gamce, l1zce = map(np.ascontiguousarray, (fuve, fxe, flime, game, l1ze))
    def _nll4_e(th):
        Om, b0, g, lsig, c0, c1, de, lse = th
        return -float(rp._m4_ll_fast(Om, b0, g, math.exp(lsig), c0, c1, de, math.exp(lse), 1.90, 0.0, 0.0,
                                     fuvce, efuv2e, fxce, efx2e, flimce, gamce, l1zce, zp1_3e, pref_ze, gl_w_c))
    rf4e = rp.opt_bounded(_nll4_e, [0.15, 26.55, 0.58, np.log(0.25), -0.8, 1.5, 0.17, np.log(0.32)], bnds4)

    def run_edd_chain(ndim_c, prior_type, seed_val, mu_g=1.95, sig_g=0.05):
        nwalkers, max_steps = 32, 16000
        def log_post(th):
            log_om, b0, g, lsig, c0, c1, de, ls = th[:8]
            gref = th[8] if ndim_c == 9 else 1.90
            if not (-1.7 < log_om < 0.30103 and 24.0 < b0 < 29.0 and 0.2 < g < 1.0 and -3.5 < lsig < 0.0 and
                    -3.0 < c0 < 3.0 and -3.0 < c1 < 5.0 and -1.5 < de < 1.5 and -4.0 < ls < 0.5 and 1.5 < gref < 2.5):
                return -np.inf
            Om = 10.0 ** log_om
            ll = rp._m4_ll_fast(Om, b0, g, math.exp(lsig), c0, c1, de, math.exp(ls), gref, 0.0, 0.0,
                                fuvce, efuv2e, fxce, efx2e, flimce, gamce, l1zce, zp1_3e, pref_ze, gl_w_c)
            if not np.isfinite(ll):
                return -np.inf
            pr = (-0.5 * ((gref - mu_g) / sig_g) ** 2) if ndim_c == 9 else 0.0
            return ll + pr + (math.log(Om) if prior_type == "linear_Om" else 0.0)
        rng_c = np.random.default_rng(seed_val)
        c0_v = np.append(rf4e.x.copy(), mu_g) if ndim_c == 9 else rf4e.x.copy()
        c0_v[0] = np.log10(max(rf4e.x[0], 0.10))
        sig_init = [0.05, 0.02, 0.01, 0.02, 0.05, 0.1, 0.02, 0.02] + ([0.02] if ndim_c == 9 else [])
        p0 = c0_v[None, :] + rng_c.normal(0.0, sig_init, size=(nwalkers, ndim_c))
        p0[:, 0] = np.clip(p0[:, 0], -1.5, 0.2)
        sampler = emcee.EnsembleSampler(nwalkers, ndim_c, log_post, moves=[(emcee.moves.DEMove(), 0.7), (emcee.moves.DESnookerMove(), 0.3)])
        sampler._random = np.random.RandomState(seed_val)
        sampler.run_mcmc(p0, max_steps, progress=False)
        chain = sampler.get_chain()
        conv = []
        for nst in [8000, 16000]:
            burn = nst // 4
            sub_c = chain[burn:nst]
            flat = sub_c.reshape(-1, ndim_c)
            om_s = 10.0 ** flat[:, 0]
            half = sub_c.shape[0] // 2
            splits = np.concatenate([sub_c[:half], sub_c[half:2 * half]], axis=1)
            W_var = splits.var(axis=0, ddof=1).mean(axis=0)
            B_var = half * splits.mean(axis=0).var(axis=0, ddof=1)
            rhat = np.sqrt(((half - 1.0) / half * W_var + B_var / half) / np.maximum(W_var, 1e-12))
            q_om = np.percentile(om_s, [16, 50, 84])
            row_c = {
                "N_steps": nst, "burn": burn,
                "Om_med": round(float(q_om[1]), 4), "Om_lo": round(float(q_om[1] - q_om[0]), 4), "Om_hi": round(float(q_om[2] - q_om[1]), 4),
                "P_Om_le_030": round(float(np.mean(om_s <= 0.30)), 4),
                "Rhat_max": round(float(np.max(rhat)), 4),
            }
            if ndim_c == 9:
                q_gr = np.percentile(flat[:, 8], [16, 50, 84])
                row_c["Gamma_ref_med"] = round(float(q_gr[1]), 4)
                row_c["Gamma_ref_lo"] = round(float(q_gr[1] - q_gr[0]), 4)
                row_c["Gamma_ref_hi"] = round(float(q_gr[2] - q_gr[1]), 4)
            conv.append(row_c)
        tau = sampler.get_autocorr_time(quiet=True)
        return {"ndim": ndim_c, "prior_Om": prior_type, "accept_frac": round(float(np.mean(sampler.acceptance_fraction)), 3), "tau_max": round(float(np.max(tau)), 1), "convergence": conv}

    out["m4_mcmc_edd_N1231"] = {
        "fixed_190_log_uniform": run_edd_chain(8, "log_uniform_Om", 20270783),
        "fixed_190_linear": run_edd_chain(8, "linear_Om", 20270784),
        "prior_N195_005_log_uniform": run_edd_chain(9, "log_uniform_Om", 20270785),
        "prior_N195_005_linear": run_edd_chain(9, "linear_Om", 20270786),
        "runtime_s": round(time.time() - t_mc_e, 1),
    }
    out["runtime_s"] = round(time.time() - t0, 1)

    with open(args.out, "w") as f:
        json.dump(out, f, indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
