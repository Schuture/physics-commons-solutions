#!/usr/bin/env python3
"""
Fast (~30s) companion verification script for PC-002783:
  1. Quasar-clustered bootstrap (500 resamples by unique quasar Name) for Pillar 1
     Gamma_ref-free flux-limit and disjoint exposure-time diagnostics.
  2. Calibrated logF2keVlim (+1.0*log10(1+z)) evolution test at Omega_m=0.30 and
     composite prior Gamma_ref ~ N(1.95, 0.05^2) profile CI.
  3. Joint Pantheon+ + Bisogni+2021 flat wCDM (Omega_m, w) equation-of-state test
     across Gamma_ref under both raw logF2keVlim and calibrated logF2keVlim + log10(1+z).

Usage:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 verify_extended_checks.py --out results_extended_checks.json
"""
import argparse, json, math, os, time
import numpy as np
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
    out["runtime_s"] = round(time.time() - t0, 1)

    with open(args.out, "w") as f:
        json.dump(out, f, indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
