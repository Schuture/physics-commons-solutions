#!/usr/bin/env python3
"""
Supplementary robustness and out-of-sample sensitivity audits for PC-004031:
  1. H-alpha IIb-Ib Leave-One-Out Cross-Validation (LOO-CV) across all equal-parameter
     models (Cont+floor, GMM2_lin, GMM2_log default & >=0.10 dex, LN2_exact default &
     >=0.10 dex, plus unimodal GMM1_log) at t = 0, +10, +15 d, with per-SN audit.
  2. H-alpha Cont+floor relative-scatter (f_rel) sensitivity scan (0.00..0.25).
  3. Matched-effort bootstrap audit (n_init=12, max_iter=200, full multi-start
     Skew-Normal) for v_FeII(+10 d) and v_FeII(+15 d).
  4. v_FeII(+10 d, +15 d) width-floor check, volumetric Ic-BL weight sensitivity
     (w_BL = 0.02..0.25), and Liu+2016 vs Modjaz+2016 overlapping 17-Ic offset audit.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    python3 sensitivity_audits.py --seed 42 --out sensitivity_audits.json
"""
import argparse
import json
import os
import time
import numpy as np
import pandas as pd
from scipy import stats, optimize
import analyze_sesn_continuum as mod


def fit_cont_warm(w, e, init_p=None, sig_cap=1.5, f_rel=0.15, sSi_min=1.0, n_grid=600):
    w = np.asarray(w, dtype=float)
    e = np.asarray(e, dtype=float)
    u_grid = np.linspace(-6.0, 5.0, n_grid)
    du = u_grid[1] - u_grid[0]

    def nll(params):
        mu, lsig, W_Si, lsSi, W_Ha = params
        sig, sSi = np.exp(lsig), np.exp(lsSi)
        if not (5.0 < W_Si < 50.0 and sSi_min < sSi < 25.0 and 60.0 < W_Ha < 260.0 and 0.1 < sig <= sig_cap):
            return 1e12
        pu = stats.norm.pdf(u_grid, mu, sig) * du
        s_pu = np.sum(pu)
        if s_pu <= 0:
            return 1e12
        pu /= s_pu
        W_g = W_Si + W_Ha * (1.0 - np.exp(-10.0 ** u_grid))
        sig_i = np.sqrt(sSi ** 2 + (f_rel * (W_g[None, :] - W_Si)) ** 2 + e[:, None] ** 2)
        dens = np.clip(np.sum(pu[None, :] * stats.norm.pdf(w[:, None], W_g[None, :], sig_i), axis=1), 1e-300, None)
        return -float(np.sum(np.log(dens)))

    inits = []
    if init_p is not None:
        inits.append(list(init_p))
    inits.extend([
        [-0.5, np.log(0.9), 26.0, np.log(max(sSi_min * 1.5, 4.0)), 155.0],
        [0.0, np.log(1.2), 22.0, np.log(max(sSi_min * 1.5, 5.0)), 170.0],
        [-1.0, np.log(1.1), 28.0, np.log(max(sSi_min * 1.5, 3.0)), 140.0],
    ])
    best = (1e12, None)
    maxit = 1800 if init_p is not None else 4000
    for idx, p0 in enumerate(inits[: (2 if init_p is not None else len(inits))]):
        r = optimize.minimize(nll, p0, method="Nelder-Mead", options={"maxiter": maxit if idx == 0 else 2500})
        if r.fun < best[0]:
            best = (r.fun, r.x)
    return -float(best[0]), best[1]


def fit_ln2_exact_warm(w, e, sig_min, warm_res=None, n_grid=400):
    w = np.asarray(w, dtype=float)
    e = np.asarray(e, dtype=float)
    lw = np.log10(w)
    z_grid = np.linspace(-5.5, 5.5, n_grid)
    dz = z_grid[1] - z_grid[0]
    pz = stats.norm.pdf(z_grid) * dz
    pz /= np.sum(pz)

    def nll(params):
        logit_w, m1, m2, ls1, ls2 = params
        wt = 1.0 / (1.0 + np.exp(-np.clip(logit_w, -15.0, 15.0)))
        s1, s2 = np.exp(ls1), np.exp(ls2)
        if not (0.03 < wt < 0.97 and sig_min <= s1 <= 1.0 and sig_min <= s2 <= 1.0 and 0.3 < m1 < 3.0 and 0.3 < m2 < 3.0):
            return 1e12
        W1 = 10.0 ** (m1 + s1 * z_grid)
        W2 = 10.0 ** (m2 + s2 * z_grid)
        d1 = np.sum(pz[None, :] * stats.norm.pdf(w[:, None], W1[None, :], e[:, None]), axis=1)
        d2 = np.sum(pz[None, :] * stats.norm.pdf(w[:, None], W2[None, :], e[:, None]), axis=1)
        dens = np.maximum(wt * d1 + (1.0 - wt) * d2, 1e-300)
        return -float(np.sum(np.log(dens)))

    q1, q2 = np.quantile(lw, [0.25, 0.75])
    inits = []
    if warm_res is not None:
        wt0 = np.clip(warm_res["gmm2_weights"][0], 0.05, 0.95)
        inits.append([
            float(np.log(wt0 / (1.0 - wt0))),
            warm_res["gmm2_means"][0],
            warm_res["gmm2_means"][1],
            float(np.log(max(warm_res["gmm2_sds"][0], sig_min * 1.02))),
            float(np.log(max(warm_res["gmm2_sds"][1], sig_min * 1.02))),
        ])
    inits.extend([
        [0.0, q1, q2, np.log(max(sig_min * 1.15, 0.06)), np.log(max(sig_min * 1.15, 0.17))],
        [1.2, 1.55, 2.22, np.log(max(sig_min * 1.05, 0.28)), np.log(max(sig_min * 1.05, 0.05))],
    ])
    best = (1e12, None)
    for p0 in inits[:3]:
        r = optimize.minimize(nll, p0, method="Nelder-Mead", options={"maxiter": 1400})
        if r.fun < best[0]:
            best = (r.fun, r.x)
    lw_p, m1, m2, ls1, ls2 = best[1]
    wt = float(1.0 / (1.0 + np.exp(-lw_p)))
    s1, s2 = float(np.exp(ls1)), float(np.exp(ls2))
    return [wt, 1.0 - wt], [float(m1), float(m2)], [s1, s2]


def eval_cont_point(w_te, e_te, p, f_rel=0.15, n_grid=600):
    mu, lsig, W_Si, lsSi, W_Ha = p
    sig, sSi = np.exp(lsig), np.exp(lsSi)
    u_grid = np.linspace(-6.0, 5.0, n_grid)
    du = u_grid[1] - u_grid[0]
    pu = stats.norm.pdf(u_grid, mu, sig) * du
    pu /= np.sum(pu)
    W_g = W_Si + W_Ha * (1.0 - np.exp(-10.0 ** u_grid))
    sig_i = np.sqrt(sSi ** 2 + (f_rel * (W_g - W_Si)) ** 2 + e_te ** 2)
    return float(np.log(max(np.sum(pu * stats.norm.pdf(w_te, W_g, sig_i)), 1e-300)))


def eval_gmm_lin_point(w_te, e_te, ws, mus, vs):
    d = sum(wk * stats.norm.pdf(w_te, mk, np.sqrt(vk + e_te ** 2)) for wk, mk, vk in zip(ws, mus, vs))
    return float(np.log(max(d, 1e-300)))


def eval_gmm_log_point(w_te, e_te, ws, mus, vs):
    lw = np.log10(w_te)
    elw = e_te / (w_te * np.log(10.0))
    d = sum(wk * stats.norm.pdf(lw, mk, np.sqrt(vk + elw ** 2)) for wk, mk, vk in zip(ws, mus, vs))
    return float(np.log(max(d, 1e-300)) - np.log(w_te * np.log(10.0)))


def eval_ln2_exact_point(w_te, e_te, ws, mus, sds, n_grid=400):
    z = np.linspace(-5.5, 5.5, n_grid)
    dz = z[1] - z[0]
    pz = stats.norm.pdf(z) * dz
    pz /= np.sum(pz)
    d = 0.0
    for wk, mk, sk in zip(ws, mus, sds):
        Wg = 10.0 ** (mk + sk * z)
        d += wk * float(np.sum(pz * stats.norm.pdf(w_te, Wg, e_te)))
    return float(np.log(max(d, 1e-300)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--out", default="sensitivity_audits.json")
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

    out = {
        "halpha_loo_cv": {},
        "halpha_frel_sensitivity": {},
        "vFeII_matched_effort_bootstrap": {},
        "vFeII_width_floor_and_volumetric": {},
        "vFeII_t10_jackknife": {},
        "liu_vs_modjaz_Ic_overlap": {},
    }

    # 1. H-alpha LOO-CV across all models at t = 0, +10, +15 d
    print("=== 1. H-alpha Leave-One-Out Cross-Validation ===")
    for ep in [0.0, 10.0, 15.0]:
        pm = mod.phase_match_series(liu_ew, "ID", "Type", "Phase", "EWHa", "e_EWHa", t0=ep, half_win=7.0).sort_values("val").reset_index(drop=True)
        w, e = pm["val"].values, pm["err"].values
        sns, tps = pm["SN"].values, pm["Type"].values
        n = len(w)
        # Full fits for warm-starting
        full_cont = mod.run_iib_ib_ha_si_model(w, e, include_log_scans=True, sn_names=sns)
        p_full_cont = [full_cont["mu_u"], np.log(full_cont["sig_u"]), full_cont["W_SiII"], np.log(full_cont["sd_SiII"]), full_cont["W_Ha_sat"]]
        warm_ex_def = full_cont["gmm2_log_exact_quad_scan"][0]
        warm_ex_010 = [x for x in full_cont["gmm2_log_exact_quad_scan"] if x["label"] == "0.10dex"][0]

        scores = {k: np.empty(n) for k in ["cont_si_floor", "gmm1_log", "gmm2_lin", "gmm2_log_def", "gmm2_log_010", "ln2_exact_def", "ln2_exact_010"]}
        for i in range(n):
            m = np.arange(n) != i
            w_tr, e_tr = w[m], e[m]
            lw_tr = np.log10(w_tr)
            elw_tr = e_tr / (w_tr * np.log(10.0))
            var_tr = float(np.var(lw_tr))
            sdef_tr = float(np.sqrt(0.01 * var_tr))

            _, pc = fit_cont_warm(w_tr, e_tr, init_p=p_full_cont, sig_cap=1.5, f_rel=0.15, n_grid=600)
            scores["cont_si_floor"][i] = eval_cont_point(w[i], e[i], pc)

            _, w1l, m1l, v1l = mod.gmm1d_ed_fit(lw_tr, elw_tr, k=1)
            scores["gmm1_log"][i] = eval_gmm_log_point(w[i], e[i], w1l, m1l, v1l)

            _, w2, m2, v2 = mod.gmm1d_ed_fit(w_tr, e_tr, k=2, n_init=15)
            scores["gmm2_lin"][i] = eval_gmm_lin_point(w[i], e[i], w2, m2, v2)

            _, w2d, m2d, v2d = mod.gmm1d_ed_fit(lw_tr, elw_tr, k=2, n_init=15, min_var_frac=0.01)
            scores["gmm2_log_def"][i] = eval_gmm_log_point(w[i], e[i], w2d, m2d, v2d)

            _, w2x, m2x, v2x = mod.gmm1d_ed_fit(lw_tr, elw_tr, k=2, n_init=15, min_var_frac=(0.10 ** 2) / var_tr)
            scores["gmm2_log_010"][i] = eval_gmm_log_point(w[i], e[i], w2x, m2x, v2x)

            wed, med, sed = fit_ln2_exact_warm(w_tr, e_tr, sig_min=sdef_tr, warm_res=warm_ex_def, n_grid=400)
            scores["ln2_exact_def"][i] = eval_ln2_exact_point(w[i], e[i], wed, med, sed, n_grid=400)

            we1, me1, se1 = fit_ln2_exact_warm(w_tr, e_tr, sig_min=0.10, warm_res=warm_ex_010, n_grid=400)
            scores["ln2_exact_010"][i] = eval_ln2_exact_point(w[i], e[i], we1, me1, se1, n_grid=400)

        diff_def = scores["gmm2_log_def"] - scores["cont_si_floor"]
        imax = int(np.argmax(np.abs(diff_def)))
        totals = {k: float(np.sum(v)) for k, v in scores.items()}
        entry = {
            "N": int(n),
            "loo_log_pred_sum": totals,
            "max_single_sn_gmm2log_minus_cont": {
                "SN": str(sns[imax]),
                "Type": str(tps[imax]),
                "W": float(w[imax]),
                "err": float(e[imax]),
                "cont": float(scores["cont_si_floor"][imax]),
                "gmm2_log_def": float(scores["gmm2_log_def"][imax]),
                "gmm2_log_010": float(scores["gmm2_log_010"][imax]),
                "diff_def_minus_cont": float(diff_def[imax]),
            },
            "excl_max_sn_totals": {
                "cont_si_floor": float(totals["cont_si_floor"] - scores["cont_si_floor"][imax]),
                "gmm2_log_def": float(totals["gmm2_log_def"] - scores["gmm2_log_def"][imax]),
                "gmm2_log_010": float(totals["gmm2_log_010"] - scores["gmm2_log_010"][imax]),
            },
        }
        out["halpha_loo_cv"][f"t_{int(ep):+d}d"] = entry
        print(
            f"  t={ep:+3.0f}d (N={n}): cont={totals['cont_si_floor']:.2f} | gmm2_lin={totals['gmm2_lin']:.2f} | "
            f"gmm2_log(def/0.10)={totals['gmm2_log_def']:.2f}/{totals['gmm2_log_010']:.2f} | "
            f"ln2_ex(def/0.10)={totals['ln2_exact_def']:.2f}/{totals['ln2_exact_010']:.2f} | "
            f"gmm1_log={totals['gmm1_log']:.2f} | topSN={sns[imax]}({diff_def[imax]:+.2f})",
            flush=True,
        )

    # 2. H-alpha Cont+floor f_rel sensitivity scan
    print("\n=== 2. H-alpha Cont+floor f_rel sensitivity ===")
    for ep in [0.0, 10.0, 15.0]:
        pm = mod.phase_match_series(liu_ew, "ID", "Type", "Phase", "EWHa", "e_EWHa", t0=ep, half_win=7.0)
        w, e = pm["val"].values, pm["err"].values
        rows_f = []
        for frel in [0.0, 0.05, 0.10, 0.15, 0.20, 0.25]:
            ll_f, pf = fit_cont_warm(w, e, init_p=None, sig_cap=2.5, f_rel=frel, sSi_min=0.5, n_grid=600)
            rows_f.append({
                "f_rel": float(frel),
                "ll": float(ll_f),
                "W_SiII": float(pf[2]),
                "sd_SiII": float(np.exp(pf[3])),
                "W_Ha_sat": float(pf[4]),
                "sig_u": float(np.exp(pf[1])),
            })
        out["halpha_frel_sensitivity"][f"t_{int(ep):+d}d"] = rows_f
        print(f"  t={ep:+3.0f}d: " + ", ".join(f"f={r['f_rel']:.2f}:{r['ll']:.2f}" for r in rows_f), flush=True)

    # Build combined Fe II dataset identically to analyze_sesn_continuum.py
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

    # 3. Matched-effort bootstrap audit on v_FeII(+10 d, +15 d)
    print("\n=== 3. Matched-effort bootstrap audit on v_FeII(+10 d, +15 d) ===")
    for ep in [10.0, 15.0]:
        pm = mod.phase_match_series(comb_fe, "SN_key", "Type", "Phase", "v", "ev", t0=ep, half_win=7.0)
        lv = np.log10(pm["val"].values)
        elv = pm["err"].values / (pm["val"].values * np.log(10.0))
        ll1, _, m1, v1 = mod.gmm1d_ed_fit(lv, elv, k=1)
        ll2, w2, m2, v2 = mod.gmm1d_ed_fit(lv, elv, k=2, n_init=12, max_iter=200)
        llsn, snp = mod.fit_skewnorm_ed(lv, elv)
        lrt21_obs = float(2.0 * (ll2 - ll1))
        lrtsn_obs = float(2.0 * (ll2 - llsn))

        null21 = mod.gmm1d_ed_boot_lrt_batch(m1[0], v1[0], elv, B=1000, seed=args.seed + int(ep), n_init=12, max_iter=200)
        p21_m = float((np.sum(null21 >= lrt21_obs) + 1) / 1001.0)

        rng = np.random.default_rng(1000 + args.seed + int(ep))
        B_sn = 300
        a_sn, xi_sn, om_sn = snp
        Y_sn = stats.skewnorm.rvs(a_sn, loc=xi_sn, scale=om_sn, size=(B_sn, len(lv)), random_state=rng)
        X_sn = np.ascontiguousarray(Y_sn + rng.normal(0.0, elv[None, :], size=(B_sn, len(lv))), dtype=np.float64)
        e2_sn = np.ascontiguousarray(elv ** 2, dtype=np.float64)
        lrts_sn_m = mod._gmm1d_ed_boot_numba(X_sn, e2_sn, 12, 200, 0.01)
        null_sn = np.empty(B_sn)
        for b in range(B_sn):
            xb = X_sn[b]
            b_ll1, _, _, _ = mod.gmm1d_ed_fit(xb, elv, k=1)
            b_ll2 = b_ll1 + 0.5 * lrts_sn_m[b]
            b_llsn, _ = mod.fit_skewnorm_ed(xb, elv, fast_init=None)
            null_sn[b] = 2.0 * (b_ll2 - b_llsn)
        psn_m = float((np.sum(null_sn >= lrtsn_obs) + 1) / (B_sn + 1.0))

        out["vFeII_matched_effort_bootstrap"][f"t_{int(ep):+d}d"] = {
            "N": int(len(lv)),
            "LRT_2v1": lrt21_obs,
            "p_LRT_2v1_matched_B1000_ninit12": p21_m,
            "LRT_G2vSN": lrtsn_obs,
            "p_LRT_G2vSN_matched_B300_fullfit": psn_m,
            "null_sn_median": float(np.median(null_sn)),
            "null_sn_q95": float(np.quantile(null_sn, 0.95)),
        }
        print(f"  v_FeII t={ep:+.0f}d: LRT21={lrt21_obs:.2f} p={p21_m:.4f} | LRT_SN={lrtsn_obs:.2f} p_matched={psn_m:.4f} (q95={np.quantile(null_sn,0.95):+.2f})", flush=True)

        # 4. Width-floor and volumetric Ic-BL weight sensitivity
        wf_scan = []
        for smin in [0.05, 0.08, 0.10]:
            ll2s, w2s, m2s, v2s = mod.gmm1d_ed_fit(lv, elv, k=2, n_init=12, min_var_frac=(smin ** 2) / float(np.var(lv)))
            wf_scan.append({
                "sigma_min_dex": float(smin),
                "sds": [float(np.sqrt(v2s[0])), float(np.sqrt(v2s[1]))],
                "LRT_2v1": float(2.0 * (ll2s - ll1)),
                "LRT_G2vSN": float(2.0 * (ll2s - llsn)),
            })
        vol_scan = []
        for w_bl in [0.02, 0.04, 0.06, 0.08, 0.10, 0.15, 0.25]:
            is_b, nm, depth = mod.check_bimodality_gmm([1.0 - w_bl, w_bl], m2, v2)
            vol_scan.append({"w_BL": float(w_bl), "bimodal": bool(is_b), "n_modes": int(nm), "trough_depth": float(depth)})
        out["vFeII_width_floor_and_volumetric"][f"t_{int(ep):+d}d"] = {
            "baseline_sds": [float(np.sqrt(v2[0])), float(np.sqrt(v2[1]))],
            "width_floor_scan": wf_scan,
            "volumetric_weight_scan": vol_scan,
        }

    # 5. Leave-one-out jackknife on v_FeII(+10 d) ALL (single-object outlier check)
    pm10_jk = mod.phase_match_series(comb_fe, "SN_key", "Type", "Phase", "v", "ev", t0=10.0, half_win=7.0)
    lv_jk = np.log10(pm10_jk["val"].values)
    elv_jk = pm10_jk["err"].values / (pm10_jk["val"].values * np.log(10.0))
    jk_rows = []
    for i in range(len(lv_jk)):
        m = np.arange(len(lv_jk)) != i
        ll1_j, _, _, _ = mod.gmm1d_ed_fit(lv_jk[m], elv_jk[m], k=1)
        ll2_j, _, _, _ = mod.gmm1d_ed_fit(lv_jk[m], elv_jk[m], k=2, n_init=12)
        llsn_j, _ = mod.fit_skewnorm_ed(lv_jk[m], elv_jk[m])
        jk_rows.append({
            "dropped_SN": str(pm10_jk.iloc[i]["SN"]),
            "Type": str(pm10_jk.iloc[i]["Type"]),
            "LRT_2v1": float(2.0 * (ll2_j - ll1_j)),
            "LRT_G2vSN": float(2.0 * (ll2_j - llsn_j)),
        })
    min_jk = min(jk_rows, key=lambda r: r["LRT_G2vSN"])
    max_jk = max(jk_rows, key=lambda r: r["LRT_G2vSN"])
    gzk_jk = [r for r in jk_rows if r["dropped_SN"] == "ptf12gzk"][0]
    out["vFeII_t10_jackknife"] = {
        "N": int(len(lv_jk)),
        "min_LRT_G2vSN": min_jk,
        "max_LRT_G2vSN": max_jk,
        "drop_ptf12gzk": gzk_jk,
    }
    print(f"\n=== 4. v_FeII(+10 d) Jackknife (N={len(lv_jk)}) ===")
    print(f"  min LRT_G2vSN={min_jk['LRT_G2vSN']:.2f} (drop {min_jk['dropped_SN']}), max={max_jk['LRT_G2vSN']:.2f} (drop {max_jk['dropped_SN']}), drop PTF12gzk={gzk_jk['LRT_G2vSN']:.2f}")

    # 6. Liu+2016 vs Modjaz+2016 overlapping 17 SNe Ic velocity offset check
    print("\n=== 5. Liu+2016 vs Modjaz+2016 overlapping SNe Ic Fe II velocity check ===")
    l_ic = l_fe[(l_fe["Type"] == "Ic") & l_fe["v"].notna()]
    m_ic = m_fe[(m_fe["Type"] == "Ic") & m_fe["v"].notna()]
    for ep in [0.0, 10.0, 15.0]:
        pl = mod.phase_match_series(l_ic, "SN_key", "Type", "Phase", "v", "ev", t0=ep, half_win=7.0)
        pm = mod.phase_match_series(m_ic, "SN_key", "Type", "Phase", "v", "ev", t0=ep, half_win=7.0)
        mg = pl.merge(pm, on="SN", suffixes=("_liu", "_mod"))
        diff = mg["val_mod"].values - mg["val_liu"].values
        rel = diff / mg["val_liu"].values
        out["liu_vs_modjaz_Ic_overlap"][f"t_{int(ep):+d}d"] = {
            "N_matched": int(len(mg)),
            "median_diff_kms": float(np.median(diff)),
            "median_rel_pct": float(100.0 * np.median(rel)),
            "mad_kms": float(np.median(np.abs(diff - np.median(diff)))),
        }
        print(f"  t={ep:+3.0f}d matched N={len(mg)}: med(Mod-Liu)={np.median(diff):+.1f} km/s ({100*np.median(rel):+.2f}%)")

    out["runtime_sec"] = round(time.time() - t0_s, 2)
    with open(args.out, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE in {out['runtime_sec']}s -> {args.out}")


if __name__ == "__main__":
    main()
