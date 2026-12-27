#!/usr/bin/env python3
"""
Comprehensive, reproducible statistical & finite-size scaling analysis for PC-001860.
Reads all simulation JSONs from this script's directory and writes data/summary.json
so every number quoted in solution.md is programmatically verified against archived data.
"""
import json, os, math
import numpy as np
from scipy import optimize

ROOT = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(ROOT, "data")

def load_json(path):
    if not os.path.exists(path):
        return None
    with open(path) as f:
        return json.load(f)

def wls_powerlaw_fixed_sy(gdots, sigs, errs, sy, sy_err=0.0):
    """Fit log(sig - sy) = a + (1/beta) * log(gdot) via WLS with propagated stat + sy_err."""
    gdots = np.asarray(gdots, float)
    sigs = np.asarray(sigs, float)
    errs = np.maximum(np.asarray(errs, float), 1e-6)
    def fit_one(s0):
        ds = sigs - s0
        m = ds > 0
        if np.sum(m) < 2:
            return np.nan, np.nan, np.nan
        x = np.log(ds[m])
        y = np.log(gdots[m])
        w = (ds[m] / errs[m])**2
        W = np.sum(w)
        ym = np.sum(w * y) / W
        xm = np.sum(w * x) / W
        Syy = np.sum(w * (y - ym)**2)
        Sxy = np.sum(w * (x - xm) * (y - ym))
        if Syy <= 0 or Sxy <= 0:
            return np.nan, np.nan, np.nan
        n = Sxy / Syy
        xhat = xm + n * (y - ym)
        chi2 = np.sum(w * (x - xhat)**2)
        dof = max(1, len(y) - 2)
        chi2_red = chi2 / dof
        scale = max(1.0, chi2_red)
        n_err = math.sqrt(scale / Syy)
        beta = 1.0 / n
        beta_err = n_err / (n * n)
        return float(beta), float(beta_err), float(chi2_red)
    b0, b0_stat, chi2_r = fit_one(sy)
    if sy_err > 0 and not np.isnan(b0):
        bp, _, _ = fit_one(sy + sy_err)
        bm, _, _ = fit_one(sy - sy_err)
        b_sys = 0.5 * abs(bp - bm) if (not np.isnan(bp) and not np.isnan(bm)) else 0.0
    else:
        b_sys = 0.0
    btot = math.hypot(b0_stat, b_sys) if not np.isnan(b0) else np.nan
    return {"beta": b0, "stat": b0_stat, "sys": float(b_sys), "err": float(btot), "chi2_red": chi2_r}

def fit_hb_free(gdots, sigs, errs, sy_init=0.55):
    gdots = np.asarray(gdots, float)
    sigs = np.asarray(sigs, float)
    errs = np.maximum(np.asarray(errs, float), 1e-5)
    def resid(p):
        sy, logA, beta = p
        return (sigs - (sy + np.exp(logA) * (gdots**(1.0 / beta)))) / errs
    res = optimize.least_squares(resid, [sy_init, 0.0, 1.7],
                                 bounds=([0.0, -10.0, 0.5], [1.5, 10.0, 6.0]), max_nfev=3000)
    sy, logA, beta = res.x
    dof = max(1, len(gdots) - 3)
    chi2_red = float(np.sum(res.fun**2)) / dof
    cov = np.linalg.pinv(res.jac.T @ res.jac) * max(1.0, chi2_red)
    se = np.sqrt(np.maximum(0.0, np.diag(cov)))
    return {"sy": float(sy), "sy_err": float(se[0]), "A": float(np.exp(logA)),
            "beta": float(beta), "beta_err": float(se[2]), "chi2_red": chi2_red}

def fit_fss_collapse(rows, sy_fixed, sig_key="sigma", beta_init=1.6, nu_init=1.0):
    """Joint FSS collapse: (sigma(L, gdot) - sy) * L^{1/nu} = c0 + A * u^{1/beta} * (1 + (u_c/u)^r)^{-1/(beta*r)}."""
    Ls = np.array([r["L"] for r in rows], float)
    gs = np.array([r["gdot"] for r in rows], float)
    ss = np.array([r[sig_key] for r in rows], float)
    es = np.maximum(np.array([r["err"] for r in rows], float), 2e-4)
    def model(params):
        beta, nu, c0, logA, log_uc, log_r = params
        A, uc, r = np.exp(logA), np.exp(log_uc), np.exp(log_r)
        u = gs * (Ls**(beta / nu))
        g_u = c0 + A * (u**(1.0 / beta)) * (1.0 + (uc / u)**r)**(-1.0 / (beta * r))
        return sy_fixed + g_u * (Ls**(-1.0 / nu))
    def resid(params):
        return (ss - model(params)) / es
    p0 = [beta_init, nu_init, 0.0, -0.5, 0.0, 0.0]
    lo = [0.8, 0.3, -2.0, -6.0, -8.0, -1.5]
    hi = [4.5, 3.0,  2.0,  6.0,  8.0,  2.0]
    res = optimize.least_squares(resid, p0, bounds=(lo, hi), max_nfev=4000)
    dof = max(1, len(rows) - len(p0))
    chi2_red = float(np.sum(res.fun**2)) / dof
    cov = np.linalg.pinv(res.jac.T @ res.jac) * max(1.0, chi2_red)
    se = np.sqrt(np.maximum(0.0, np.diag(cov)))
    return {"beta": float(res.x[0]), "beta_err": float(se[0]),
            "nu": float(res.x[1]), "nu_err": float(se[1]),
            "beta_over_nu": float(res.x[0] / res.x[1]),
            "c0": float(res.x[2]), "chi2_red": chi2_red}

def combine_seeds(rows, val_key="sig_y", err_key="err"):
    ws = np.array([1.0 / max(r[err_key], 1e-5)**2 for r in rows])
    ms = np.array([r[val_key] for r in rows])
    m = float(np.sum(ws * ms) / np.sum(ws))
    e_int = float(1.0 / np.sqrt(np.sum(ws)))
    e_ext = float(np.std(ms, ddof=1) / np.sqrt(len(ms))) if len(ms) > 1 else 0.0
    return m, max(e_int, e_ext)

def extrap_sy_inf(Ls, means, errs, dim):
    Ls, means, errs = np.asarray(Ls, float), np.asarray(means, float), np.asarray(errs, float)
    if len(Ls) == 1:
        return float(means[0]), float(errs[0])
    inv_nu_list = [0.65, 0.90, 1.20] if dim == 2 else [1.1, 1.45, 1.9]
    w = 1.0 / errs**2
    W = np.sum(w)
    ym = np.sum(w * means) / W
    alts = []
    for inu in inv_nu_list:
        X = Ls**(-inu)
        xm = np.sum(w * X) / W
        den = np.sum(w * (X - xm)**2)
        if den > 0:
            slope = np.sum(w * (X - xm) * (means - ym)) / den
            alts.append(float(ym - slope * xm))
        else:
            alts.append(float(means[-1]))
    sy_inf = alts[1]
    sy_err = max(float(errs[-1]), 0.5 * (max(alts) - min(alts)))
    return sy_inf, sy_err

def local_betas(gs, ss, sy):
    ds = np.asarray(ss, float) - sy
    gs = np.asarray(gs, float)
    if np.any(ds <= 0):
        return []
    return [float(x) for x in (np.diff(np.log(gs)) / np.diff(np.log(ds)))]

summary = {}

# ============================================================================
# PILLAR 1: MEAN-FIELD LEVY EPM
# ============================================================================
print("================ PILLAR 1: MEAN-FIELD LEVY EPM ================")
cont = load_json(f"{ROOT}/mf_continuum_results.json")
disc = load_json(f"{DATA}/mf_discrete_results.json")
p1 = {"continuum": cont, "discrete": {}}
if disc:
    by_eta = {}
    for r in disc["mu1_sweep"]:
        by_eta.setdefault(r["eta"], []).append(r)
    for eta in sorted(by_eta):
        rows = sorted(by_eta[eta], key=lambda x: x["gdot"])
        gs = [r["Gamma"] for r in rows]
        ss = [r["sigma"] for r in rows]
        es = [r["err"] for r in rows]
        dms = [r["D_minus"] for r in rows]
        fb = fit_hb_free(gs, ss, es, sy_init=0.276)
        dm_slope = float(np.polyfit(np.log(gs), np.log(dms), 1)[0])
        p1["discrete"][f"eta_{eta:.2f}"] = {"free": fb, "D_minus_exp": dm_slope, "rows": rows}
        print(f"  Discrete MF (mu=1, A=0.3, N=1e5) eta={eta:.2f}: free beta={fb['beta']:.3f}+-{fb['beta_err']:.3f} "
              f"(sy={fb['sy']:.4f}+-{fb['sy_err']:.4f}, chi2={fb['chi2_red']:.2f}) | pred={1+eta:.2f} | D_minus exp={dm_slope:.3f}")
    p1["N_conv"] = disc["N_conv"]
    p1["dt_conv"] = disc["dt_conv"]
    for ext_k, sy0, pred in [("eta15_mu1_ext", 0.276, 2.5), ("eta15_mu05_ext", 0.35, 2.5)]:
        if ext_k in disc and disc[ext_k]:
            rows = sorted(disc[ext_k], key=lambda x: x["gdot"])
            gs = [r["Gamma"] for r in rows]
            ss = [r["sigma"] for r in rows]
            es = [r["err"] for r in rows]
            dms = [r["D_minus"] for r in rows]
            fb = fit_hb_free(gs, ss, es, sy_init=sy0)
            dm_slope = float(np.polyfit(np.log(gs), np.log(dms), 1)[0])
            p1["discrete"][ext_k] = {"free": fb, "D_minus_exp": dm_slope, "rows": rows}
            print(f"  Discrete MF ({ext_k}, N=1e5): free beta={fb['beta']:.3f}+-{fb['beta_err']:.3f} "
                  f"(sy={fb['sy']:.4f}+-{fb['sy_err']:.4f}, chi2={fb['chi2_red']:.2f}) | pred={pred:.2f} | D_minus exp={dm_slope:.3f}")
summary["pillar1"] = p1

# ============================================================================
# PILLAR 3a: CLEAN RENEWED-DISORDER 2D & 3D INSTANTANEOUS EPM
# ============================================================================
print("\n================ PILLAR 3a: RENEWED-DISORDER 2D & 3D EPM ================")
d3a = load_json(f"{DATA}/epm_dis_2d3d_results.json")
p3a = {}
if d3a:
    for dim, qs_sync_k, qs_async_k, flow_k, dt_k, fit_L, chk_L in [
        (2, "qs2d_sync", "qs2d_async", "flow2d", "dt2d", 256, 512),
        (3, "qs3d_sync", "qs3d_async", "flow3d", "dt3d", 32, 64),
    ]:
        print(f"\n--- {dim}D Renewed-Disorder Instantaneous EPM ---")
        out_d = {"qs_sync": {}, "qs_async": {}, "flow": {}, "dt_conv": d3a.get(dt_k, [])}
        # Synchronous QS
        by_L = {}
        for r in d3a[qs_sync_k]:
            by_L.setdefault(int(r["L"]), []).append(r)
        Ls, ms, es, xms, s2s, t2s = [], [], [], [], [], []
        for L in sorted(by_L):
            m, e = combine_seeds(by_L[L])
            xm = float(np.mean([r["xmin"] for r in by_L[L]]))
            s2 = float(np.mean([r["S2_S"] for r in by_L[L]]))
            t2 = float(np.mean([r["T2_T"] for r in by_L[L]]))
            Ls.append(L); ms.append(m); es.append(e); xms.append(xm); s2s.append(s2); t2s.append(t2)
            out_d["qs_sync"][str(L)] = {"sig_y": m, "err": e, "xmin": xm, "S2_S": s2, "T2_T": t2}
            print(f"  SYNC  L={L:3d}: sig_y={m:.6f}+-{e:.2e} xmin={xm:.4e} S2/S={s2:.2f} T2/T={t2:.2f}")
        sy_sync_inf, sy_sync_err = extrap_sy_inf(Ls, ms, es, dim)
        df_sync = float(np.polyfit(np.log(Ls), np.log(s2s), 1)[0]) if len(Ls) >= 2 else np.nan
        z_sync  = float(np.polyfit(np.log(Ls), np.log(t2s), 1)[0]) if len(Ls) >= 2 else np.nan
        phix_sync = float(-np.polyfit(np.log(Ls), np.log(xms), 1)[0]) if len(Ls) >= 2 else np.nan
        th_sync = dim / phix_sync - 1.0 if phix_sync > 0 else np.nan
        out_d["qs_sync"]["extrap"] = {"sy_inf": sy_sync_inf, "sy_err": sy_sync_err,
                                      "d_f": df_sync, "z": z_sync, "theta": th_sync}
        print(f"  => SYNC extrap: sy_inf={sy_sync_inf:.6f}+-{sy_sync_err:.2e} | d_f={df_sync:.3f}, z={z_sync:.3f}, theta={th_sync:.3f}")

        # Asynchronous QS per eta
        by_eta_qs = {}
        for r in d3a[qs_async_k]:
            by_eta_qs.setdefault(r["eta"], {}).setdefault(int(r["L"]), []).append(r)
        sy_async_map = {}
        for eta in sorted(by_eta_qs):
            Ls_a, ms_a, es_a, xms_a, s2s_a, t2s_a = [], [], [], [], [], []
            out_d["qs_async"][f"eta_{eta:.2f}"] = {}
            for L in sorted(by_eta_qs[eta]):
                m, e = combine_seeds(by_eta_qs[eta][L])
                xm = float(np.mean([r["xmin"] for r in by_eta_qs[eta][L]]))
                s2 = float(np.mean([r["S2_S"] for r in by_eta_qs[eta][L]]))
                t2 = float(np.mean([r["T2_T"] for r in by_eta_qs[eta][L]]))
                Ls_a.append(L); ms_a.append(m); es_a.append(e); xms_a.append(xm); s2s_a.append(s2); t2s_a.append(t2)
                out_d["qs_async"][f"eta_{eta:.2f}"][str(L)] = {"sig_y": m, "err": e, "xmin": xm, "S2_S": s2, "T2_T": t2}
            sy_a, sy_ae = extrap_sy_inf(Ls_a, ms_a, es_a, dim)
            df_a = float(np.polyfit(np.log(Ls_a), np.log(s2s_a), 1)[0]) if len(Ls_a) >= 2 else np.nan
            phix_a = float(-np.polyfit(np.log(Ls_a), np.log(xms_a), 1)[0]) if len(Ls_a) >= 2 else np.nan
            th_a = dim / phix_a - 1.0 if phix_a > 0 else np.nan
            sy_async_map[eta] = (sy_a, sy_ae, ms_a[-1], es_a[-1])
            out_d["qs_async"][f"eta_{eta:.2f}"]["extrap"] = {"sy_inf": sy_a, "sy_err": sy_ae,
                                                             "shift_vs_sync": sy_a - sy_sync_inf,
                                                             "d_f": df_a, "theta": th_a}
            print(f"  ASYNC eta={eta:.2f}: sy_inf={sy_a:.6f}+-{sy_ae:.2e} (NM shift vs sync={sy_a-sy_sync_inf:+.5f}) | "
                  f"L_max={int(Ls_a[-1])} sy={ms_a[-1]:.6f} | d_f={df_a:.3f}, theta={th_a:.3f}")

        # Flow curves per eta
        by_eta_fl = {}
        for r in d3a[flow_k]:
            by_eta_fl.setdefault(r["eta"], []).append(r)
        beta0_async = None
        for eta in sorted(by_eta_fl):
            rows = by_eta_fl[eta]
            sy_a, sy_ae, sy_Lmax, sy_Lmax_e = sy_async_map[eta]
            # Fit on L = fit_L across gdot <= 3.1e-2 (AND also gdot <= 1e-1)
            r_fit = sorted([r for r in rows if int(r["L"]) == fit_L and r["gdot"] <= 3.1e-2], key=lambda x: x["gdot"])
            r_all = sorted([r for r in rows if int(r["L"]) == fit_L], key=lambda x: x["gdot"])
            r_chk = sorted([r for r in rows if int(r["L"]) == chk_L], key=lambda x: x["gdot"])
            # 1) Exact model-matched async Sigma_y(L=fit_L) and extrapolated Sigma_y(inf)
            fit_async_inf = wls_powerlaw_fixed_sy([r["gdot"] for r in r_fit], [r["sigma"] for r in r_fit],
                                                  [r["err"] for r in r_fit], sy_a, sy_ae)
            fit_async_all = wls_powerlaw_fixed_sy([r["gdot"] for r in r_all], [r["sigma"] for r in r_all],
                                                  [r["err"] for r in r_all], sy_a, sy_ae)
            # 2) Deliberate contrast: what happens if you mistakenly subtract SYNC Sigma_y!
            fit_wrong_sync = wls_powerlaw_fixed_sy([r["gdot"] for r in r_fit], [r["sigma"] for r in r_fit],
                                                   [r["err"] for r in r_fit], sy_sync_inf, sy_sync_err)
            # 3) Free 3-param HB fit on r_all
            fit_free = fit_hb_free([r["gdot"] for r in r_all], [r["sigma"] for r in r_all],
                                   [r["err"] for r in r_all], sy_init=sy_a)
            # 4) Joint FSS collapse across all L <= fit_L (and 3-size all-L collapse in 3D)
            r_fss = [r for r in rows if int(r["L"]) <= fit_L and r["gdot"] <= 3.1e-2]
            fss = fit_fss_collapse(r_fss, sy_fixed=sy_a, beta_init=fit_async_inf["beta"] if not np.isnan(fit_async_inf["beta"]) else 1.5,
                                   nu_init=1.1 if dim == 2 else 0.7)
            fss_all_L = fit_fss_collapse(rows, sy_fixed=sy_a, beta_init=fit_async_all["beta"] if not np.isnan(fit_async_all["beta"]) else 1.5,
                                         nu_init=0.7) if dim == 3 else {}
            loc = local_betas([r["gdot"] for r in r_all], [r["sigma"] for r in r_all], sy_a)
            if eta == 0.0:
                beta0_async = fit_async_inf["beta"]
            db = fit_async_inf["beta"] - beta0_async if beta0_async is not None else 0.0
            chk_info = {}
            if r_chk:
                fc = wls_powerlaw_fixed_sy([r["gdot"] for r in r_chk], [r["sigma"] for r in r_chk],
                                           [r["err"] for r in r_chk], sy_a, sy_ae)
                r_chk_low = [r for r in r_chk if r["gdot"] <= 3.1e-2]
                fc_low = wls_powerlaw_fixed_sy([r["gdot"] for r in r_chk_low], [r["sigma"] for r in r_chk_low],
                                               [r["err"] for r in r_chk_low], sy_a, sy_ae) if len(r_chk_low) >= 2 else {}
                fc_free = fit_hb_free([r["gdot"] for r in r_chk], [r["sigma"] for r in r_chk],
                                      [r["err"] for r in r_chk], sy_init=sy_a) if len(r_chk) >= 4 else {}
                m_fit = {r["gdot"]: (r["sigma"], r["err"]) for r in r_all}
                diffs = {f"{r['gdot']:.0e}": float(r["sigma"] - m_fit[r["gdot"]][0]) for r in r_chk if r["gdot"] in m_fit}
                chk_info = {"L": chk_L, "n_rates": len(r_chk), "gdots": [r["gdot"] for r in r_chk],
                            "fit": fc, "fit_low": fc_low, "fit_free": fc_free, "dsig_vs_fitL": diffs}
            out_d["flow"][f"eta_{eta:.2f}"] = {
                "fit_async_low": fit_async_inf, "fit_async_all": fit_async_all,
                "fit_wrong_sync": fit_wrong_sync, "fit_free": fit_free, "fss": fss,
                "fss_all_L": fss_all_L, "local_betas": loc, "check_next_L": chk_info
            }
            print(f"  FLOW eta={eta:.2f} (L={fit_L}): beta(async,<=3e-2)={fit_async_inf['beta']:.3f}+-{fit_async_inf['err']:.3f} "
                  f"(dB={db:+.3f}, chi2={fit_async_inf['chi2_red']:.2f}) | all={fit_async_all['beta']:.3f}+-{fit_async_all['err']:.3f} | "
                  f"free={fit_free['beta']:.3f}+-{fit_free['beta_err']:.3f} (sy={fit_free['sy']:.4f}) | "
                  f"FSS: beta={fss['beta']:.3f}+-{fss['beta_err']:.3f}, nu={fss['nu']:.3f}+-{fss['nu_err']:.3f}, chi2={fss['chi2_red']:.2f} | "
                  f"[wrong sync beta={fit_wrong_sync['beta']:.3f}]")
            print(f"    loc_beta={np.round(loc, 3)}")
            if chk_info:
                print(f"    CHECK L={chk_L}: beta={chk_info['fit']['beta']:.3f}+-{chk_info['fit']['err']:.3f} | dsig={chk_info['dsig_vs_fitL']}")
        if out_d["dt_conv"]:
            print(f"  dt convergence ({dim}D):")
            for r in out_d["dt_conv"]:
                print(f"    eta={r['eta']:.2f} dt={r['dt']:.4f} sig={r['sigma']:.6f}+-{r['err']:.2e}")
        p3a[f"{dim}D"] = out_d
summary["pillar3a"] = p3a

# ============================================================================
# PILLAR 3b: VARIATIONAL 2D DYNAMIC-PROPAGATOR CONTINUOUS-POTENTIAL EPM
# ============================================================================
print("\n================ PILLAR 3b: VARIATIONAL 2D DYNAMIC-PROPAGATOR EPM ================")
d3b = load_json(f"{DATA}/epm2d_contdyn_results.json")
p3b = {}
if d3b:
    # 1. Quasistatic Sigma_y(L) + avalanche d_f, z scaling across modes 0, 1, 2, 3, 4
    print("\n--- Quasistatic Sigma_y(L) & Avalanche Scaling (d_f, z) ---")
    qs_groups = {}
    for r in d3b["qs_cont"]:
        key = (int(r["mode"]), int(r["smooth"]), float(r["D_T"]), float(r["tauV"]), float(r["cT"]), float(r["Gam"]))
        qs_groups.setdefault(key, []).append(r)
    sy_cont = {}
    p3b["qs"] = {}
    for k in sorted(qs_groups):
        rs = sorted(qs_groups[k], key=lambda x: x["L"])
        Ls = [r["L"] for r in rs]
        ms = [r["sig_y"] for r in rs]
        es = [r["err"] for r in rs]
        s2s = [r["S2_S"] for r in rs]
        t2s = [r["T2_T"] for r in rs]
        sy_inf, sy_err = extrap_sy_inf(Ls, ms, es, 2)
        df = float(np.polyfit(np.log(Ls), np.log(s2s), 1)[0]) if len(Ls) >= 2 else np.nan
        z  = float(np.polyfit(np.log(Ls), np.log(t2s), 1)[0]) if len(Ls) >= 2 else np.nan
        klabel = f"m{k[0]}_sm{k[1]}_DT{k[2]:g}_tV{k[3]:g}_cT{k[4]:g}_G{k[5]:g}"
        p3b["qs"][klabel] = {"Ls": Ls, "sig_y": ms, "err": es, "S2_S": s2s, "T2_T": t2s,
                             "sy_inf": sy_inf, "sy_err": sy_err, "d_f": df, "z": z}
        if k[0] == 0:
            sy_cont[k[1]] = (sy_inf, sy_err, ms[-1], es[-1])
        print(f"  {klabel}: Ls={Ls} sig_y={[round(v,5) for v in ms]} -> sy_inf={sy_inf:.5f}+-{sy_err:.2e} | "
              f"S2/S={[round(v,1) for v in s2s]} (d_f={df:.3f}) | T2/T={[round(v,1) for v in t2s]} (z={z:.3f})")

    # 2. Mode 0 (Inst) & Mode 2 (Diffusive D_T=0.5) FSS + L=256 check for smooth=0 & 1
    p3b["fss_modes"] = {}
    for label, rows, sig_key in [
        ("mode0_inst", d3b["mode0"], "sig_el"),
        ("mode1_kv_tot", d3b["mode1"], "sig_tot"),
        ("mode1_kv_el", d3b["mode1"], "sig_el"),
        ("mode2_diff_DT0.5", d3b["mode2_fss"], "sig_el"),
    ]:
        print(f"\n--- {label} ---")
        p3b["fss_modes"][label] = {}
        for sm in [0, 1]:
            sy_inf, sy_err, _, _ = sy_cont.get(sm, (0.375 if sm == 0 else 0.336, 0.001, 0.375, 0.001))
            rsm = [r for r in rows if int(r["smooth"]) == sm]
            if not rsm:
                continue
            r128_low = sorted([r for r in rsm if int(r["L"]) == 128 and r["gdot"] <= 3.1e-2], key=lambda x: x["gdot"])
            r128_all = sorted([r for r in rsm if int(r["L"]) == 128], key=lambda x: x["gdot"])
            r256 = sorted([r for r in rsm if int(r["L"]) == 256], key=lambda x: x["gdot"])
            f_low = wls_powerlaw_fixed_sy([r["gdot"] for r in r128_low], [r[sig_key] for r in r128_low],
                                          [r["err"] for r in r128_low], sy_inf, sy_err)
            f_all = wls_powerlaw_fixed_sy([r["gdot"] for r in r128_all], [r[sig_key] for r in r128_all],
                                          [r["err"] for r in r128_all], sy_inf, sy_err)
            f_free = fit_hb_free([r["gdot"] for r in r128_all], [r[sig_key] for r in r128_all],
                                 [r["err"] for r in r128_all], sy_init=sy_inf)
            r_fss = [r for r in rsm if int(r["L"]) <= 128 and r["gdot"] <= 3.1e-2]
            fss = fit_fss_collapse(r_fss, sy_fixed=sy_inf, sig_key=sig_key,
                                   beta_init=f_low["beta"] if not np.isnan(f_low["beta"]) else 1.5, nu_init=1.0) if len(set(r["L"] for r in r_fss)) >= 2 else {}
            loc = local_betas([r["gdot"] for r in r128_all], [r[sig_key] for r in r128_all], sy_inf)
            chk = {}
            if r256:
                f256 = wls_powerlaw_fixed_sy([r["gdot"] for r in r256], [r[sig_key] for r in r256],
                                             [r["err"] for r in r256], sy_inf, sy_err)
                m128 = {r["gdot"]: r[sig_key] for r in r128_all}
                diffs = {f"{r['gdot']:.0e}": float(r[sig_key] - m128[r["gdot"]]) for r in r256 if r["gdot"] in m128}
                chk = {"fit": f256, "dsig_vs_128": diffs}
            p3b["fss_modes"][label][f"sm{sm}"] = {
                "sy_inf": sy_inf, "fit_low": f_low, "fit_all": f_all, "fit_free": f_free,
                "fss": fss, "local_betas": loc, "check_256": chk
            }
            print(f"  sm={sm} (L=128, sy={sy_inf:.5f}): beta(<=3e-2)={f_low['beta']:.3f}+-{f_low['err']:.3f} (chi2={f_low['chi2_red']:.2f}) | "
                  f"all={f_all['beta']:.3f}+-{f_all['err']:.3f} | free={f_free['beta']:.3f}+-{f_free['beta_err']:.3f} (sy={f_free['sy']:.4f})")
            if fss:
                print(f"    FSS: beta={fss['beta']:.3f}+-{fss['beta_err']:.3f}, nu={fss['nu']:.3f}+-{fss['nu_err']:.3f}, chi2={fss['chi2_red']:.2f}")
            print(f"    loc_beta={np.round(loc, 3)}")
            if chk:
                print(f"    CHECK L=256: beta={chk['fit']['beta']:.3f}+-{chk['fit']['err']:.3f} | dsig={chk['dsig_vs_128']}")

    # 3. Parameter sweeps at L=64 (full) and L=128 (size-convergence check): Mode 2 (D_T), Mode 3 (Gamma / ell_M), Mode 4 (tau_V / ell_V)
    p3b["param_sweeps"] = {}
    for label, rows, pkey, sig_key in [
        ("mode2_DT", d3b["mode2_DT"], "D_T", "sig_el"),
        ("mode3_Gam", d3b["mode3"], "Gam", "sig_el"),
        ("mode4_tauV_el", d3b["mode4"], "tauV", "sig_el"),
        ("mode4_tauV_tot", d3b["mode4"], "tauV", "sig_tot"),
    ]:
        print(f"\n--- {label} ---")
        p3b["param_sweeps"][label] = {}
        buckets = {}
        for r in rows:
            buckets.setdefault((int(r["smooth"]), float(r[pkey]), int(r["L"])), []).append(r)
        for (sm, pval, L) in sorted(buckets):
            rs = sorted(buckets[(sm, pval, L)], key=lambda x: x["gdot"])
            gs = [r["gdot"] for r in rs]
            ss = [r[sig_key] for r in rs]
            es = [r["err"] for r in rs]
            mono = bool(np.all(np.diff(ss) >= -2 * np.maximum(es[:-1], es[1:])))
            sy_ref = sy_cont.get(sm, (0.375 if sm == 0 else 0.336, 0.001, 0.375, 0.001))[0]
            fb = fit_hb_free(gs, ss, es, sy_init=min(ss) - 0.005) if (mono and len(gs) >= 4) else None
            p3b["param_sweeps"][label][f"sm{sm}_{pkey}{pval:g}_L{L}"] = {
                "L": L, "gdots": gs, "sig": ss, "err": es, "mono": mono, "min_sig": float(min(ss)),
                "free": fb, "diss_pl_ratio": [float(r["diss_pl"] / (r["gdot"] * r["sig_el"])) for r in rs]
            }
            fstr = f"free beta={fb['beta']:.3f}+-{fb['beta_err']:.3f} (sy={fb['sy']:.4f})" if fb else f"NON-MONO min={min(ss):.5f}"
            print(f"  sm={sm} {pkey}={pval:<6g} L={L:3d}: mono={str(mono):5s} | {fstr} | sig={[round(v,4) for v in ss]}")

    # 4. dt convergence
    print("\n--- Pillar 3b dt-halving convergence (L=128, gdot=1e-2) ---")
    p3b["dt_conv"] = d3b["dt_conv"]
    for r in d3b["dt_conv"]:
        print(f"  sm={int(r['smooth'])} mode={int(r['mode'])} dt={r['dt']:.4f} sig_el={r['sig_el']:.6f} sig_tot={r['sig_tot']:.6f} +- {r['err']:.2e}")
summary["pillar3b"] = p3b

with open(f"{DATA}/summary.json", "w") as f:
    json.dump(summary, f, indent=2)
print(f"\nSaved verified summary to {DATA}/summary.json")
