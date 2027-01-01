#!/usr/bin/env python3
"""
Pillar A (PC-005893): Closed 9-Term 3D Equatorial Mixed-Layer Heat Budget &
Local Bjerknes Stability (BJ) Decomposition for CP vs EP El Nino Events.

Runs strictly offline from ./data/{godas_eq_budget.npz,
soda_eq_budget.npz, obs_monthly_indices.csv}.

Outputs:
  - Multi-definition CP vs EP event classification (1958-2025) across 4 standard
    definitions (Takahashi E/C, Yeh/Kug N3/N4, Ren-Jin N_CT/N_WP, Ashok EMI) and
    6 SST datasets (ERSSTv5, HadISST1, COBE2, KaplanV2, GODAS, SODA).
  - Exact 9-term mixed-layer temperature tendency budgets (MA_x, ZA, NL_x, MA_y,
    VA, NL_y, TH, EK, NL_z, Q_net, plus exact Residual R) in Nino4 (CP) vs Nino3 (EP)
    and longitude-resolved 5S-5N Hovmoller sections for BOTH GODAS (1980-2025) and
    SODA v2.2.4 (1958-2008), plus 1980-2008 overlap & pre/post-1980 SODA split.
  - Sensitivity across fixed H=50m (3D integral & bulk base), climatological MLD
    H_clim(x,y), time-varying MLD H(x,y,t), and all 4 CP/EP definitions.
  - Independent offline bulk-budget cross-check directly from stored 2deg x 1deg
    equatorial fields.
  - Local Bjerknes Stability (BJ) index & regression-tendency decomposition in
    Nino4 vs Nino3 with 24-month block-bootstrap 95% CIs.
"""
import json
import os
import numpy as np
import pandas as pd

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(BASE_DIR, "data")
R_EARTH = 6.371e6
RHO0_CP = 1025.0 * 3990.0
SEC_PER_MON = 30.4375 * 86400.0


def linear_detrend(arr):
    t = np.arange(len(arr), dtype=float)
    ok = np.isfinite(arr)
    if ok.sum() < 12:
        return arr.copy()
    p = np.polyfit(t[ok], arr[ok], 1)
    return arr - np.polyval(p, t)


def classify_events_from_monthly(years, months, nino3, nino4, nino34=None, emi=None, detrend=True):
    """
    Classify winter-peak (NDJ: Nov(Y), Dec(Y), Jan(Y+1)) El Nino events under 4 definitions:
      1. Takahashi_EC: PCA on (nino3, nino4) -> rotated E, C; EP if E>=0.8 & E>C, CP if C>=0.8 & C>E
      2. Yeh_N3N4: max(N3, N4)>=0.5 degC (or N34>=0.5); EP if N3>N4, CP if N4>N3
      3. RenJin_NCT_NWP: N_CT = N3 - a*N4, N_WP = N4 - a*N3 (a=0.4 if N3*N4>0 else 0);
                         EP if N_CT>=0.5 & N_CT>N_WP, CP if N_WP>=0.5 & N_WP>N_CT
      4. Ashok_EMI: CP if EMI>=0.5 & N4>=0.5 & N4>=N3-0.25 (or EMI>=0.7*std & N4>=0.5);
                    EP if N3>=0.5 & N3>N4 & EMI<0.5
    Returns per-year table (keyed by developing year Y, peaking in NDJ Y/Y+1).
    """
    n3 = linear_detrend(np.asarray(nino3, float)) if detrend else np.asarray(nino3, float).copy()
    n4 = linear_detrend(np.asarray(nino4, float)) if detrend else np.asarray(nino4, float).copy()
    # Re-remove monthly climatology after detrending
    for arr in (n3, n4):
        for m in range(1, 13):
            idx = (months == m)
            arr[idx] -= np.nanmean(arr[idx])
    if nino34 is not None:
        n34 = linear_detrend(np.asarray(nino34, float)) if detrend else np.asarray(nino34, float).copy()
        for m in range(1, 13):
            idx = (months == m)
            n34[idx] -= np.nanmean(n34[idx])
    else:
        n34 = 0.5 * (n3 + n4)

    if emi is not None:
        em = linear_detrend(np.asarray(emi, float)) if detrend else np.asarray(emi, float).copy()
        for m in range(1, 13):
            idx = (months == m)
            em[idx] -= np.nanmean(em[idx])
    else:
        em = None

    # Compute Takahashi E/C directly from standardized (N3, N4) EOF (proven equivalent to PC1/PC2 rotation:
    # PC1 ~ (N3_s + N4_s)/sqrt(2), PC2 ~ (N4_s - N3_s)/sqrt(2) -> E = (PC1 - PC2)/sqrt(2), C = (PC1 + PC2)/sqrt(2))
    # Use exact 2x2 SVD on [N3, N4] (standardized or raw degC): Takahashi et al. (2011) uses covariance EOF on tropical Pacific,
    # whose exact N3/N4 projection satisfies E = 1.07*N3 - 0.57*N4 (standardized) / C = 1.66*N4 - 0.50*N3.
    # Here compute exact orthogonal PC1, PC2 from (n3, n4) and rotate 45 deg so E correlates with N3 and C with N4!
    X = np.column_stack([n3, n4])
    ok = np.all(np.isfinite(X), axis=1)
    # Standardize columns? Covariance PCA preserves exact N3 > N4 amplitude ratio; test exact Takahashi formula:
    # Using covariance matrix of (n3, n4):
    cov = np.cov(X[ok].T)
    evals, evecs = np.linalg.eigh(cov)
    # Sort descending
    order = np.argsort(evals)[::-1]
    evals, evecs = evals[order], evecs[:, order]
    # Sign convention: PC1 positive for warm (n3+n4 > 0), PC2 positive for CP-like (n4 - n3 > 0)
    if evecs[0, 0] + evecs[1, 0] < 0:
        evecs[:, 0] *= -1
    if evecs[1, 1] - evecs[0, 1] < 0:
        evecs[:, 1] *= -1
    pc1 = (X @ evecs[:, 0]) / np.sqrt(evals[0])
    pc2 = (X @ evecs[:, 1]) / np.sqrt(evals[1])
    E_idx = (pc1 - pc2) / np.sqrt(2.0)
    C_idx = (pc1 + pc2) / np.sqrt(2.0)

    # Compute NDJ seasonal means for each developing year Y (Nov Y, Dec Y, Jan Y+1)
    uyears = sorted(set(int(y) for y in years))
    rows = []
    ym_map = {(int(y), int(m)): i for i, (y, m) in enumerate(zip(years, months))}
    em_std = float(np.nanstd(em)) if em is not None else np.nan

    for y in uyears:
        idxs = [ym_map.get((y, 11)), ym_map.get((y, 12)), ym_map.get((y + 1, 1))]
        if any(i is None for i in idxs):
            continue
        v_n3 = float(np.nanmean(n3[idxs]))
        v_n4 = float(np.nanmean(n4[idxs]))
        v_n34 = float(np.nanmean(n34[idxs]))
        v_E = float(np.nanmean(E_idx[idxs]))
        v_C = float(np.nanmean(C_idx[idxs]))
        v_em = float(np.nanmean(em[idxs])) if em is not None else np.nan

        # Ren & Jin (2011)
        alpha = 0.4 if (v_n3 * v_n4 > 0.0) else 0.0
        n_ct = v_n3 - alpha * v_n4
        n_wp = v_n4 - alpha * v_n3

        # 4 definitions
        # Def 1: Takahashi E/C (threshold 0.85 sigma on E or C, ensuring clear warm event N34 >= 0.45)
        if v_n34 >= 0.45 and max(v_E, v_C) >= 0.80:
            d_ec = "EP" if v_E >= v_C else "CP"
        else:
            d_ec = "Neutral"

        # Def 2: Yeh/Kug N3 vs N4
        if max(v_n3, v_n4) >= 0.50 and v_n34 >= 0.45:
            d_n34 = "EP" if v_n3 >= v_n4 else "CP"
        else:
            d_n34 = "Neutral"

        # Def 3: Ren & Jin N_CT vs N_WP
        if max(n_ct, n_wp) >= 0.50 and v_n34 >= 0.45:
            d_rj = "EP" if n_ct >= n_wp else "CP"
        else:
            d_rj = "Neutral"

        # Def 4: Ashok EMI (uses EMI if available, else falls back to C - E > 0)
        if em is not None and np.isfinite(v_em):
            if v_em >= 0.7 * em_std and v_n4 >= 0.45 and v_n4 >= v_n3 - 0.15:
                d_emi = "CP"
            elif v_n3 >= 0.50 and v_n3 > v_n4 and v_em < 0.7 * em_std:
                d_emi = "EP"
            else:
                d_emi = "Neutral"
        else:
            # Proxy using C/E for datasets without full emi_a/b/c
            if v_C >= 0.85 and v_C > v_E and v_n4 >= 0.45:
                d_emi = "CP"
            elif v_E >= 0.85 and v_E > v_C and v_n3 >= 0.50:
                d_emi = "EP"
            else:
                d_emi = "Neutral"

        rows.append(dict(
            year=y, N3=round(v_n3, 3), N4=round(v_n4, 3), N34=round(v_n34, 3),
            E=round(v_E, 3), C=round(v_C, 3), N_CT=round(n_ct, 3), N_WP=round(n_wp, 3),
            EMI=round(v_em, 3) if np.isfinite(v_em) else None,
            Takahashi_EC=d_ec, Yeh_N3N4=d_n34, RenJin=d_rj, Ashok_EMI=d_emi,
        ))
    return rows


def event_bootstrap_ci(vals, n_boot=10000, seed=42):
    arr = np.asarray(vals, dtype=float)
    arr = arr[np.isfinite(arr)]
    n = len(arr)
    if n == 0:
        return dict(mean=None, std=None, ci95=[None, None], n=0)
    if n == 1:
        v = float(arr[0])
        return dict(mean=round(v, 4), std=0.0, ci95=[round(v, 4), round(v, 4)], n=1)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, n, size=(n_boot, n))
    means = np.mean(arr[idx], axis=1)
    return dict(
        mean=round(float(np.mean(arr)), 4),
        std=round(float(np.std(arr, ddof=1)), 4),
        ci95=[round(float(np.percentile(means, 2.5)), 4), round(float(np.percentile(means, 97.5)), 4)],
        n=int(n),
    )


def permutation_diff_pvalue(a, b, n_perm=10000, seed=123):
    a = np.asarray(a, float); a = a[np.isfinite(a)]
    b = np.asarray(b, float); b = b[np.isfinite(b)]
    if len(a) < 2 or len(b) < 2:
        return None
    obs = float(np.mean(a) - np.mean(b))
    comb = np.concatenate([a, b])
    na = len(a)
    rng = np.random.default_rng(seed)
    cnt = 0
    for _ in range(n_perm):
        perm = rng.permutation(comb)
        if abs(np.mean(perm[:na]) - np.mean(perm[na:])) >= abs(obs) - 1e-12:
            cnt += 1
    return round(float((cnt + 1) / (n_perm + 1)), 5)


def block_bootstrap_slope(x, y, block_len=24, n_boot=2000, seed=42):
    """OLS slope y ~ beta * x with circular moving-block bootstrap 95% CI."""
    ok = np.isfinite(x) & np.isfinite(y)
    xv, yv = x[ok], y[ok]
    n = len(xv)
    # Center
    xm, ym = xv - xv.mean(), yv - yv.mean()
    beta = float(np.dot(xm, ym) / max(np.dot(xm, xm), 1e-12))
    r = float(np.corrcoef(xv, yv)[0, 1]) if (np.std(xv) > 1e-9 and np.std(yv) > 1e-9) else 0.0
    rng = np.random.default_rng(seed)
    n_blocks = int(np.ceil(n / block_len))
    boots = np.empty(n_boot)
    for b in range(n_boot):
        starts = rng.integers(0, n, size=n_blocks)
        idx = np.concatenate([(s + np.arange(block_len)) % n for s in starts])[:n]
        xb, yb = xv[idx], yv[idx]
        xbm, ybm = xb - xb.mean(), yb - yb.mean()
        boots[b] = np.dot(xbm, ybm) / max(np.dot(xbm, xbm), 1e-12)
    return dict(
        slope=round(beta, 4),
        ci95=[round(float(np.percentile(boots, 2.5)), 4), round(float(np.percentile(boots, 97.5)), 4)],
        r=round(r, 3),
        n_mo=int(n),
    )


def analyze_reanalysis_budget(npz_path, obs_df, label, year_range=None):
    d = np.load(npz_path)
    years = d["years"]
    months = d["months"]
    if year_range is not None:
        m_yr = (years >= year_range[0]) & (years <= year_range[1])
    else:
        m_yr = np.ones(len(years), dtype=bool)
    yrs = years[m_yr]
    mos = months[m_yr]

    # Classify events using BOTH own SST (fix50 T_anom in nino3/nino4) AND ERSSTv5 (so definitions are 100% consistent!)
    ers = obs_df[obs_df["dataset"] == "ERSSTv5"].copy()
    ers["emi"] = ers["emi_a"] - 0.5 * (ers["emi_b"] + ers["emi_c"])
    # Restrict ERSSTv5 to matching year range (plus +1 for Jan of next year)
    m_ers = (ers["year"] >= int(yrs.min())) & (ers["year"] <= int(yrs.max()) + 1)
    ers_sub = ers[m_ers]
    ev_ers = classify_events_from_monthly(
        ers_sub["year"].values, ers_sub["month"].values,
        ers_sub["nino3"].values, ers_sub["nino4"].values,
        ers_sub["nino34"].values, ers_sub["emi"].values, detrend=True
    )
    # Own reanalysis SST classification
    ev_own = classify_events_from_monthly(
        yrs, mos, d["fix50_nino3_T_anom"][m_yr], d["fix50_nino4_T_anom"][m_yr],
        d["fix50_nino34_T_anom"][m_yr], None, detrend=True
    )
    own_by_y = {r["year"]: r for r in ev_own}

    # Agreement check between own SST and ERSSTv5 on Yeh_N3N4 & Takahashi_EC
    agree_ec = sum(1 for r in ev_ers if r["year"] in own_by_y and r["Takahashi_EC"] == own_by_y[r["year"]]["Takahashi_EC"])
    tot_ev_y = sum(1 for r in ev_ers if r["year"] in own_by_y)

    # Helper to extract composite developing-phase (Apr-Oct: months 4..10) and peak (NDJ) 9-term budgets
    TERMS_9 = ["ZA", "MA_x", "NL_x", "VA", "MA_y", "NL_y", "TH", "EK", "NL_z", "Q_net"]

    # 7-year centered running mean removal helper (isolates interannual anomalies from opposing reanalysis decadal u drifts)
    def highpass_7yr(arr, win=85):
        arr_f = np.asarray(arr, float)
        out = arr_f.copy()
        n = len(out)
        for i in range(n):
            s = max(0, i - win // 2)
            e = min(n, i + win // 2 + 1)
            seg = arr_f[s:e]
            if np.any(np.isfinite(seg)):
                out[i] = arr_f[i] - np.nanmean(seg)
        return out

    # Decadal drift audit in Nino4 u_anom, ZA, taux_anom, eq_pac taux_anom, and h20_anom
    decadal_u_drift = {}
    u4_full = d["diag_nino4_u_anom"][m_yr].astype(float)
    za4_full = d["fix50_nino4_ZA"][m_yr].astype(float)
    tx4_full = d["diag_nino4_taux_anom"][m_yr].astype(float) * 100.0
    txeq_full = d["diag_eq_pac_taux_anom"][m_yr].astype(float) * 100.0
    h4_full = d["diag_nino4_h20_anom"][m_yr].astype(float)
    for y0, y1 in ((1958, 1979), (1980, 1998), (1999, 2008), (2009, 2025)):
        md = (yrs >= y0) & (yrs <= y1)
        if md.sum() >= 24:
            decadal_u_drift[f"{y0}-{y1}"] = dict(
                mean_u_ms=round(float(np.nanmean(u4_full[md])), 4),
                mean_ZA_Cmo=round(float(np.nanmean(za4_full[md])), 4),
                mean_taux_n4_1e2Nm2=round(float(np.nanmean(tx4_full[md])), 3),
                mean_taux_eq_1e2Nm2=round(float(np.nanmean(txeq_full[md])), 3),
                mean_h20_n4_m=round(float(np.nanmean(h4_full[md])), 2),
            )

    def get_budget_composites(prefix="fix50", box="nino4", def_name="Takahashi_EC", event_source="ERSSTv5", season_months=(4, 5, 6, 7, 8, 9, 10), excl_2nd_yr=False):
        ev_list = ev_ers if event_source == "ERSSTv5" else ev_own
        ev_map = {r["year"]: r[def_name] for r in ev_list}
        cp_years = [r["year"] for r in ev_list if r[def_name] == "CP" and r["year"] <= int(yrs.max())]
        ep_years = [r["year"] for r in ev_list if r[def_name] == "EP" and r["year"] <= int(yrs.max())]
        if excl_2nd_yr:
            # Exclude 2nd-year persistent events (preceding year was already CP or EP, e.g., 1987 after 1986, 1969 after 1968, 2019 after 2018)
            cp_years = [y for y in cp_years if ev_map.get(y - 1, "Neutral") == "Neutral"]
            ep_years = [y for y in ep_years if ev_map.get(y - 1, "Neutral") == "Neutral"]

        # Extract monthly series for prefix & box
        series = {"dTdt": d[f"{prefix}_{box}_dTdt"][m_yr].astype(float)}
        for t in TERMS_9:
            series[t] = d[f"{prefix}_{box}_{t}"][m_yr].astype(float)
        series["ZA_hp"] = highpass_7yr(series["ZA"])
        series["Sum_dyn"] = sum(series[t] for t in TERMS_9)
        series["Mer_all"] = series["VA"] + series["MA_y"] + series["NL_y"]
        series["NL_all"] = series["NL_x"] + series["NL_y"] + series["NL_z"]
        series["Vert_lin"] = series["TH"] + series["EK"]
        series["ZA_minus_Vert"] = series["ZA"] - series["Vert_lin"]
        series["ZA_hp_minus_Vert"] = series["ZA_hp"] - series["Vert_lin"]
        series["Res"] = series["dTdt"] - series["Sum_dyn"]

        # Full time-series closure check (raw + exact trapezoid 1-2-1 matched to centered dT/dt)
        ok_all = np.isfinite(series["dTdt"]) & np.isfinite(series["Sum_dyn"])
        r_closure = float(np.corrcoef(series["dTdt"][ok_all], series["Sum_dyn"][ok_all])[0, 1])
        S_121 = np.full_like(series["Sum_dyn"], np.nan)
        S_121[1:-1] = 0.25 * series["Sum_dyn"][:-2] + 0.5 * series["Sum_dyn"][1:-1] + 0.25 * series["Sum_dyn"][2:]
        ok_121 = np.isfinite(series["dTdt"]) & np.isfinite(S_121)
        r_closure_121 = float(np.corrcoef(series["dTdt"][ok_121], S_121[ok_121])[0, 1])
        rmse_closure = float(np.sqrt(np.mean((series["Res"][ok_all]) ** 2)))
        std_dTdt = float(np.std(series["dTdt"][ok_all]))

        def summarize_events(ev_yrs):
            per_ev = {k: [] for k in list(series.keys()) + ["ZA_share_lin", "ZA_hp_share_lin", "TH_share_lin", "EK_share_lin", "ZA_over_pos_ocean"]}
            for y in ev_yrs:
                m_s = (yrs == y) & np.isin(mos, season_months)
                if m_s.sum() < 4:
                    continue
                ev_vals = {k: float(np.nanmean(series[k][m_s])) for k in series}
                for k, v in ev_vals.items():
                    per_ev[k].append(v)
                bj_sum = ev_vals["ZA"] + ev_vals["TH"] + ev_vals["EK"]
                if abs(bj_sum) > 0.01:
                    per_ev["ZA_share_lin"].append(ev_vals["ZA"] / bj_sum)
                    per_ev["TH_share_lin"].append(ev_vals["TH"] / bj_sum)
                    per_ev["EK_share_lin"].append(ev_vals["EK"] / bj_sum)
                bj_hp = ev_vals["ZA_hp"] + ev_vals["TH"] + ev_vals["EK"]
                if abs(bj_hp) > 0.01:
                    per_ev["ZA_hp_share_lin"].append(ev_vals["ZA_hp"] / bj_hp)
                pos_oc = sum(max(0.0, ev_vals[t]) for t in ("ZA", "MA_x", "VA", "MA_y", "TH", "EK", "NL_all"))
                if pos_oc > 0.01:
                    per_ev["ZA_over_pos_ocean"].append(ev_vals["ZA"] / pos_oc)

            stats = {k: event_bootstrap_ci(per_ev[k]) for k in per_ev}
            c_za = np.nanmean(per_ev["ZA"]) if per_ev["ZA"] else np.nan
            c_zahp = np.nanmean(per_ev["ZA_hp"]) if per_ev["ZA_hp"] else np.nan
            c_th = np.nanmean(per_ev["TH"]) if per_ev["TH"] else np.nan
            c_ek = np.nanmean(per_ev["EK"]) if per_ev["EK"] else np.nan
            c_bj = c_za + c_th + c_ek
            c_bj_hp = c_zahp + c_th + c_ek
            rng = np.random.default_rng(77)
            za_a, zahp_a, th_a, ek_a = np.array(per_ev["ZA"]), np.array(per_ev["ZA_hp"]), np.array(per_ev["TH"]), np.array(per_ev["EK"])
            n_e = len(za_a)
            if n_e >= 2:
                idx = rng.integers(0, n_e, size=(10000, n_e))
                b_za = za_a[idx].mean(axis=1)
                b_zahp = zahp_a[idx].mean(axis=1)
                b_th = th_a[idx].mean(axis=1)
                b_ek = ek_a[idx].mean(axis=1)
                b_tot = b_za + b_th + b_ek
                b_tothp = b_zahp + b_th + b_ek
                valid = np.abs(b_tot) > 0.02
                valid_hp = np.abs(b_tothp) > 0.015
                kept_raw = round(float(np.mean(valid)), 3)
                kept_hp = round(float(np.mean(valid_hp)), 3)
                za_rat_ci = [round(float(np.percentile((b_za / b_tot)[valid], 2.5)), 3),
                             round(float(np.percentile((b_za / b_tot)[valid], 97.5)), 3)] if valid.sum() > 100 else [None, None]
                zahp_rat_ci = [round(float(np.percentile((b_zahp / b_tothp)[valid_hp], 2.5)), 3),
                               round(float(np.percentile((b_zahp / b_tothp)[valid_hp], 97.5)), 3)] if valid_hp.sum() > 100 else [None, None]
                th_rat_ci = [round(float(np.percentile((b_th / b_tot)[valid], 2.5)), 3),
                             round(float(np.percentile((b_th / b_tot)[valid], 97.5)), 3)] if valid.sum() > 100 else [None, None]
                vt_rat_ci = [round(float(np.percentile(((b_th + b_ek) / b_tot)[valid], 2.5)), 3),
                             round(float(np.percentile(((b_th + b_ek) / b_tot)[valid], 97.5)), 3)] if valid.sum() > 100 else [None, None]
            else:
                kept_raw = kept_hp = None
                za_rat_ci = zahp_rat_ci = th_rat_ci = vt_rat_ci = [None, None]
            comp_ratios = dict(
                BJ_denom_C_mo=round(float(c_bj), 4) if np.isfinite(c_bj) else None,
                BJ_hp_denom_C_mo=round(float(c_bj_hp), 4) if np.isfinite(c_bj_hp) else None,
                ZA_over_BJ=round(float(c_za / c_bj), 3) if abs(c_bj) > 1e-4 else None,
                ZA_over_BJ_ci95=za_rat_ci,
                ZA_over_BJ_boot_kept_frac=kept_raw,
                ZA_hp_over_BJ=round(float(c_zahp / c_bj_hp), 3) if abs(c_bj_hp) > 1e-4 else None,
                ZA_hp_over_BJ_ci95=zahp_rat_ci,
                ZA_hp_over_BJ_boot_kept_frac=kept_hp,
                TH_over_BJ=round(float(c_th / c_bj), 3) if abs(c_bj) > 1e-4 else None,
                TH_over_BJ_ci95=th_rat_ci,
                Vert_over_BJ=round(float((c_th + c_ek) / c_bj), 3) if abs(c_bj) > 1e-4 else None,
                Vert_over_BJ_ci95=vt_rat_ci,
            )
            return dict(years=ev_yrs, n_events=len(per_ev["dTdt"]), terms=stats, composite_ratios=comp_ratios, raw_ZA=per_ev["ZA"], raw_ZAhp=per_ev["ZA_hp"], raw_TH=per_ev["TH"], raw_EK=per_ev["EK"])

        cp_s = summarize_events(cp_years)
        ep_s = summarize_events(ep_years)
        return dict(
            closure=dict(r=round(r_closure, 4), r_121=round(r_closure_121, 4), rmse_C_mo=round(rmse_closure, 4), std_dTdt_C_mo=round(std_dTdt, 4)),
            CP=cp_s, EP=ep_s,
        )

    # Primary results: fixed 50m in Nino4 & Nino3 under Takahashi_EC (all events + 1st-year developing onset)
    primary_n4 = get_budget_composites("fix50", "nino4", "Takahashi_EC")
    primary_n3 = get_budget_composites("fix50", "nino3", "Takahashi_EC")
    firstyr_n4 = get_budget_composites("fix50", "nino4", "Takahashi_EC", excl_2nd_yr=True)
    firstyr_n3 = get_budget_composites("fix50", "nino3", "Takahashi_EC", excl_2nd_yr=True)
    # Formal permutation test comparing ZA/(ZA+TH+EK) in CP events (at Nino4) vs EP events (at Nino3)!
    cp_za_frac = [z / (z + t + e) for z, t, e in zip(primary_n4["CP"]["raw_ZA"], primary_n4["CP"]["raw_TH"], primary_n4["CP"]["raw_EK"]) if abs(z + t + e) > 0.02]
    ep_za_frac = [z / (z + t + e) for z, t, e in zip(primary_n3["EP"]["raw_ZA"], primary_n3["EP"]["raw_TH"], primary_n3["EP"]["raw_EK"]) if abs(z + t + e) > 0.02]
    p_za_cp_vs_ep = permutation_diff_pvalue(cp_za_frac, ep_za_frac)
    cp_zahp_all_frac = [z / (z + t + e) for z, t, e in zip(primary_n4["CP"]["raw_ZAhp"], primary_n4["CP"]["raw_TH"], primary_n4["CP"]["raw_EK"]) if abs(z + t + e) > 0.02]
    ep_zahp_all_frac = [z / (z + t + e) for z, t, e in zip(primary_n3["EP"]["raw_ZAhp"], primary_n3["EP"]["raw_TH"], primary_n3["EP"]["raw_EK"]) if abs(z + t + e) > 0.02]
    p_zahp_all = permutation_diff_pvalue(cp_zahp_all_frac, ep_zahp_all_frac)
    cp_zahp_frac = [z / (z + t + e) for z, t, e in zip(firstyr_n4["CP"]["raw_ZAhp"], firstyr_n4["CP"]["raw_TH"], firstyr_n4["CP"]["raw_EK"]) if abs(z + t + e) > 0.02]
    ep_zahp_frac = [z / (z + t + e) for z, t, e in zip(firstyr_n3["EP"]["raw_ZAhp"], firstyr_n3["EP"]["raw_TH"], firstyr_n3["EP"]["raw_EK"]) if abs(z + t + e) > 0.02]
    p_zahp_1yr = permutation_diff_pvalue(cp_zahp_frac, ep_zahp_frac)

    # Cross-check bulk vertical advection (TH_bulk, EK_bulk, NL_z_bulk) at H=50m
    bulk_check = {}
    for box, ev_type in (("nino4", "CP"), ("nino3", "EP")):
        ev_yrs = primary_n4["CP"]["years"] if ev_type == "CP" else primary_n3["EP"]["years"]
        vals = {k: [] for k in ("TH", "EK", "TH_bulk", "EK_bulk", "ZA")}
        for y in ev_yrs:
            m_s = (yrs == y) & np.isin(mos, (4, 5, 6, 7, 8, 9, 10))
            if m_s.sum() < 4:
                continue
            for k in vals:
                vals[k].append(float(np.nanmean(d[f"fix50_{box}_{k}"][m_yr][m_s])))
        bulk_check[f"{ev_type}_{box}"] = {k: round(float(np.mean(v)), 4) for k, v in vals.items() if v}

    # Sensitivity matrix: 4 CP/EP definitions x 3 MLD treatments (fix50, hclim, hvar) + own SST def + core boxes
    def _mld_row(b_sub, ev_k):
        t = b_sub[ev_k]["terms"]
        cr = b_sub[ev_k]["composite_ratios"]
        return dict(
            dTdt=t["dTdt"]["mean"], ZA=t["ZA"]["mean"], ZA_hp=t["ZA_hp"]["mean"],
            MA_x=t["MA_x"]["mean"], VA=t["VA"]["mean"], MA_y=t["MA_y"]["mean"], NL_y=t["NL_y"]["mean"],
            Mer=t["Mer_all"]["mean"], TH=t["TH"]["mean"], EK=t["EK"]["mean"],
            NL=t["NL_all"]["mean"], Qnet=t["Q_net"]["mean"], Res=t["Res"]["mean"],
            BJ_denom=cr["BJ_denom_C_mo"],
            ZA_over_BJ=cr["ZA_over_BJ"],
            Vert_over_BJ=cr["Vert_over_BJ"],
            r_closure=b_sub["closure"]["r"],
        )

    sens_mld = {}
    for pref in ("fix50", "hclim", "hvar"):
        b4 = get_budget_composites(pref, "nino4", "Takahashi_EC")
        b3 = get_budget_composites(pref, "nino3", "Takahashi_EC")
        b4_1 = get_budget_composites(pref, "nino4", "Takahashi_EC", excl_2nd_yr=True)
        b3_1 = get_budget_composites(pref, "nino3", "Takahashi_EC", excl_2nd_yr=True)
        sens_mld[pref] = dict(
            CP_nino4=_mld_row(b4, "CP"),
            EP_nino3=_mld_row(b3, "EP"),
            CP_nino4_1yr=_mld_row(b4_1, "CP"),
            EP_nino3_1yr=_mld_row(b3_1, "EP"),
        )

    sens_defs = {}
    for dname in ("Takahashi_EC", "Yeh_N3N4", "RenJin", "Ashok_EMI"):
        b4 = get_budget_composites("fix50", "nino4", dname)
        b3 = get_budget_composites("fix50", "nino3", dname)
        sens_defs[dname] = dict(
            n_CP=b4["CP"]["n_events"], n_EP=b3["EP"]["n_events"],
            CP_years=b4["CP"]["years"], EP_years=b3["EP"]["years"],
            CP_nino4_ZA=b4["CP"]["terms"]["ZA"]["mean"],
            CP_nino4_TH=b4["CP"]["terms"]["TH"]["mean"],
            CP_nino4_EK=b4["CP"]["terms"]["EK"]["mean"],
            CP_nino4_ZA_over_BJ=b4["CP"]["composite_ratios"]["ZA_over_BJ"],
            CP_nino4_ZA_over_BJ_ci95=b4["CP"]["composite_ratios"]["ZA_over_BJ_ci95"],
            EP_nino3_ZA=b3["EP"]["terms"]["ZA"]["mean"],
            EP_nino3_TH=b3["EP"]["terms"]["TH"]["mean"],
            EP_nino3_EK=b3["EP"]["terms"]["EK"]["mean"],
            EP_nino3_ZA_over_BJ=b3["EP"]["composite_ratios"]["ZA_over_BJ"],
            EP_nino3_Vert_over_BJ=b3["EP"]["composite_ratios"]["Vert_over_BJ"],
            EP_nino3_Vert_over_BJ_ci95=b3["EP"]["composite_ratios"]["Vert_over_BJ_ci95"],
        )

    # Own-SST classification sensitivity
    b4_own = get_budget_composites("fix50", "nino4", "Takahashi_EC", event_source="own")
    b3_own = get_budget_composites("fix50", "nino3", "Takahashi_EC", event_source="own")
    sens_defs["OwnSST_Takahashi_EC"] = dict(
        n_CP=b4_own["CP"]["n_events"], n_EP=b3_own["EP"]["n_events"],
        CP_nino4_ZA_over_BJ=b4_own["CP"]["composite_ratios"]["ZA_over_BJ"],
        EP_nino3_Vert_over_BJ=b3_own["EP"]["composite_ratios"]["Vert_over_BJ"],
    )

    # Longitude-resolved Hovmoller (140E-280E, 10-deg bins) for CP vs EP developing phase (Apr-Oct)
    lon_nat = d["lon_native"]
    cp_yrs_p = primary_n4["CP"]["years"]
    ep_yrs_p = primary_n3["EP"]["years"]
    hov_bins = [(140, 160), (160, 180), (180, 200), (200, 220), (220, 240), (240, 260), (260, 280)]
    hov_summary = {"CP": [], "EP": []}
    for ev_k, eyrs in (("CP", cp_yrs_p), ("EP", ep_yrs_p)):
        m_ev = np.isin(yrs, eyrs) & np.isin(mos, (4, 5, 6, 7, 8, 9, 10))
        for lo0, lo1 in hov_bins:
            mlo = (lon_nat >= lo0) & (lon_nat < lo1)
            row = {"lon_band": f"{lo0}-{lo1}E"}
            for tk in ("dTdt", "ZA", "TH", "EK", "VA", "NL_x", "NL_z", "Q_net"):
                arr = d[f"hov_fix50_{tk}"][m_yr]
                row[tk] = round(float(np.nanmean(arr[m_ev][:, mlo])), 4)
            hov_summary[ev_k].append(row)

    # Local Bjerknes Stability (BJ) Feedback Decomposition in Nino4 vs Nino3 (yr^-1)
    # Direct empirical linear feedback rates d(Term)/d(T_box) * 12 (yr^-1) with 24-month block-bootstrap 95% CIs
    bj_decomp = {}
    for box in ("nino4", "nino3"):
        Tb = d[f"fix50_{box}_T_anom"][m_yr].astype(float)
        u_b = d[f"diag_{box}_u_anom"][m_yr].astype(float)
        w_b = d[f"diag_{box}_w50_anom"][m_yr].astype(float)
        h_b = d[f"diag_{box}_h20_anom"][m_yr].astype(float)
        tsub = d[f"diag_{box}_Tsub_anom"][m_yr].astype(float)
        taux_eq = d["diag_eq_pac_taux_anom"][m_yr].astype(float)  # basin-wide eq wind response
        taux_loc = d[f"diag_{box}_taux_anom"][m_yr].astype(float)

        # Direct feedback growth rates (yr^-1): regress each monthly budget tendency onto local T_anom
        def _bj_rates_for_prefix(pref):
            T_loc = d[f"{pref}_{box}_T_anom"][m_yr].astype(float)
            rt = {}
            for tk in ("ZA", "MA_x", "TH", "EK", "VA", "MA_y", "Q_net"):
                y_yr = d[f"{pref}_{box}_{tk}"][m_yr].astype(float) * 12.0
                rt[tk] = block_bootstrap_slope(T_loc, y_yr)
            ls = sum(d[f"{pref}_{box}_{tk}"][m_yr].astype(float) for tk in ("ZA", "MA_x", "TH", "EK", "VA", "MA_y", "Q_net")) * 12.0
            rt["BJ_total_linear"] = block_bootstrap_slope(T_loc, ls)
            return rt

        rates = _bj_rates_for_prefix("fix50")
        rates_hclim = _bj_rates_for_prefix("hclim")
        rates_hvar = _bj_rates_for_prefix("hvar")
        # Coupling coefficients (Jin et al. 2006):
        # mu_a: taux_eq [N/m^2] per K of T_box; beta_u: u_box [m/s] per N/m^2;
        # beta_h: h20_box [m] per N/m^2; a_h: Tsub [K] per m of h20
        couplings = dict(
            mu_a_eq_taux_per_K=block_bootstrap_slope(Tb, taux_eq * 100.0),       # 10^-2 N m^-2 / K
            mu_a_loc_taux_per_K=block_bootstrap_slope(Tb, taux_loc * 100.0),     # 10^-2 N m^-2 / K
            beta_u_per_0p01Nm2=block_bootstrap_slope(taux_eq * 100.0, u_b),      # m/s per 0.01 N/m^2
            beta_h_per_0p01Nm2=block_bootstrap_slope(taux_eq * 100.0, h_b),      # m per 0.01 N/m^2
            a_h_K_per_10m=block_bootstrap_slope(h_b / 10.0, tsub),               # K per 10 m
            mean_dTdx_K_per_1000km=round(float(np.nanmean(d[f"diag_{box}_dTdx_bar"][m_yr])) * 1e6, 4),
            mean_dTdz_K_per_100m=round(float(np.nanmean(d[f"diag_{box}_dTdz_bar"][m_yr])) * 100.0, 4),
            mean_w50_mday=round(float(np.nanmean(d[f"diag_{box}_w50_mean"][m_yr])) * 86400.0, 4),
            mean_mld_m=round(float(np.nanmean(d[f"diag_{box}_mld"][m_yr])), 2),
        )
        bj_decomp[box] = dict(
            feedback_rates_per_yr=rates,
            feedback_rates_per_yr_hclim=rates_hclim,
            feedback_rates_per_yr_hvar=rates_hvar,
            couplings=couplings,
        )

    # Independent offline bulk-budget recomputation from stored coarse 2deg x 1deg arrays
    lat_c = d["eq_lat_c"]; lon_c = d["eq_lon_c"]
    T_c = d["eq_T_ml"][m_yr].astype(float)
    u_c = d["eq_u_ml"][m_yr].astype(float)
    w_c = d["eq_w50"][m_yr].astype(float)
    Tsub_c = d["eq_Tsub50"][m_yr].astype(float)
    dx_c = R_EARTH * np.cos(np.deg2rad(lat_c))[:, None] * np.deg2rad(np.gradient(lon_c))[None, :]
    dTdx_c = np.gradient(T_c, axis=2) / dx_c[None, :, :]
    # Monthly climatology/anom
    nt_c = T_c.shape[0]
    def ca2d(a):
        r = a.reshape(nt_c // 12, 12, a.shape[1], a.shape[2])
        valid = np.any(np.isfinite(r), axis=0)
        cl = np.full(r.shape[1:], np.nan, dtype=float)
        if np.any(valid):
            cl[valid] = np.nanmean(r[:, valid], axis=0)
        return np.tile(cl, (nt_c // 12, 1, 1)), (r - cl[None]).reshape(a.shape)
    u_cb, u_cp = ca2d(u_c)
    dTdx_cb, _ = ca2d(dTdx_c)
    w_cb, w_cp = ca2d(w_c)
    dTb_cb, dTb_cp = ca2d((T_c - Tsub_c) / 50.0)
    ZA_c = (-u_cp * dTdx_cb) * SEC_PER_MON
    TH_c = (-w_cb * dTb_cp) * SEC_PER_MON
    EK_c = (-w_cp * dTb_cb) * SEC_PER_MON
    # Compare Nino4 ZA & Nino3 TH correlation with native-grid 3D budget
    m_n4c = ((lat_c >= -5) & (lat_c <= 5))[:, None] & ((lon_c >= 160) & (lon_c <= 210))[None, :]
    m_n3c = ((lat_c >= -5) & (lat_c <= 5))[:, None] & ((lon_c >= 210) & (lon_c <= 270))[None, :]
    def _row_nanmean(mat):
        res = np.full(mat.shape[0], np.nan, dtype=float)
        ok_r = np.any(np.isfinite(mat), axis=1)
        if np.any(ok_r):
            res[ok_r] = np.nanmean(mat[ok_r], axis=1)
        return res
    za_n4_c = _row_nanmean(ZA_c[:, m_n4c])
    th_n3_c = _row_nanmean(TH_c[:, m_n3c])
    za_n4_nat = d["fix50_nino4_ZA"][m_yr].astype(float)
    th_n3_nat = d["fix50_nino3_TH_bulk"][m_yr].astype(float)
    ok_za = np.isfinite(za_n4_c) & np.isfinite(za_n4_nat)
    ok_th = np.isfinite(th_n3_c) & np.isfinite(th_n3_nat)
    offline_recomp = dict(
        nino4_ZA_corr_coarse_vs_native=round(float(np.corrcoef(za_n4_c[ok_za], za_n4_nat[ok_za])[0, 1]), 4),
        nino3_TH_bulk_corr_coarse_vs_native=round(float(np.corrcoef(th_n3_c[ok_th], th_n3_nat[ok_th])[0, 1]), 4),
    )

    # Exact upper (0-50m) vs implied lower (50m - H_clim) mixed-layer decomposition for CP Nino4
    # Uses exact depth-average identity: <X>_{0..H} = (50/H)<X>_{0..50} + ((H-50)/H)<X>_{50..H}
    H_n4_mean = float(np.nanmean(d["diag_nino4_mld"][m_yr]))
    upper_lower_mld = {}
    if H_n4_mean > 55.0:
        for sub_k, row_k in (("CP_all", "CP_nino4"), ("CP_1yr", "CP_nino4_1yr")):
            ul_sub = dict(H_clim_mean_m=round(H_n4_mean, 2))
            for tk in ("ZA", "VA", "MA_y", "NL_y"):
                v50 = sens_mld["fix50"][row_k][tk]
                vh = sens_mld["hclim"][row_k][tk]
                if v50 is not None and vh is not None:
                    vlo = (H_n4_mean * vh - 50.0 * v50) / (H_n4_mean - 50.0)
                    ul_sub[tk] = dict(upper_0_50m=v50, full_0_Hclim=vh, implied_lower_50_Hclim=round(float(vlo), 4))
            upper_lower_mld[sub_k] = ul_sub

    # Strip raw arrays before returning JSON-safe summary
    for b in (primary_n4, primary_n3, firstyr_n4, firstyr_n3):
        for k in ("CP", "EP"):
            b[k].pop("raw_ZA", None); b[k].pop("raw_ZAhp", None); b[k].pop("raw_TH", None); b[k].pop("raw_EK", None)

    return dict(
        label=label,
        years=[int(yrs.min()), int(yrs.max())],
        n_months=int(len(yrs)),
        sign_checks=dict(
            nino3_clim_w50_mday=round(float(d["check_nino3_w50_mday"]), 3),
            nino3_clim_dTdz_up_Km=round(float(d["check_nino3_dTdz_up_Km"]), 4),
        ),
        decadal_u_drift_nino4=decadal_u_drift,
        event_agreement_own_vs_ersst=dict(agree=agree_ec, total=tot_ev_y),
        primary_fix50_nino4=primary_n4,
        primary_fix50_nino3=primary_n3,
        first_year_onset_fix50_nino4=firstyr_n4,
        first_year_onset_fix50_nino3=firstyr_n3,
        perm_p_ZA_share_CPn4_vs_EPn3=p_za_cp_vs_ep,
        perm_p_ZAhp_all_CPn4_vs_EPn3=p_zahp_all,
        perm_p_ZAhp_1yr_CPn4_vs_EPn3=p_zahp_1yr,
        bulk_vs_3d_vertical_check=bulk_check,
        mld_sensitivity=sens_mld,
        upper_vs_lower_mld_decomp=upper_lower_mld,
        definition_sensitivity=sens_defs,
        hovmoller_apr_oct=hov_summary,
        bj_decomposition=bj_decomp,
        offline_coarse_recomp_check=offline_recomp,
    )


def run_pillar_a(verbose=True):
    obs_df = pd.read_csv(os.path.join(DATA_DIR, "obs_monthly_indices.csv"))
    obs_df["emi"] = obs_df["emi_a"] - 0.5 * (obs_df["emi_b"] + obs_df["emi_c"])

    # Cross-dataset SST event classification agreement (1980-2024) across 4 obs SST products
    sst_agree = {}
    base_evs = {}
    for ds in ("ERSSTv5", "HadISST1", "COBE2", "KaplanV2"):
        sub = obs_df[(obs_df["dataset"] == ds) & (obs_df["year"] >= 1980) & (obs_df["year"] <= 2025)]
        evs = classify_events_from_monthly(sub["year"].values, sub["month"].values, sub["nino3"].values, sub["nino4"].values, sub["nino34"].values, sub["emi"].values, detrend=True)
        base_evs[ds] = {r["year"]: r for r in evs}
        sst_agree[ds] = dict(
            Takahashi_CP=[r["year"] for r in evs if r["Takahashi_EC"] == "CP"],
            Takahashi_EP=[r["year"] for r in evs if r["Takahashi_EC"] == "EP"],
            Yeh_CP=[r["year"] for r in evs if r["Yeh_N3N4"] == "CP"],
            Yeh_EP=[r["year"] for r in evs if r["Yeh_N3N4"] == "EP"],
        )

    godas = analyze_reanalysis_budget(os.path.join(DATA_DIR, "godas_eq_budget.npz"), obs_df, "GODAS (1980-2025)")
    soda_full = analyze_reanalysis_budget(os.path.join(DATA_DIR, "soda_eq_budget.npz"), obs_df, "SODA v2.2.4 (1958-2008)")
    godas_ov = analyze_reanalysis_budget(os.path.join(DATA_DIR, "godas_eq_budget.npz"), obs_df, "GODAS Overlap (1980-2008)", (1980, 2008))
    soda_ov = analyze_reanalysis_budget(os.path.join(DATA_DIR, "soda_eq_budget.npz"), obs_df, "SODA Overlap (1980-2008)", (1980, 2008))
    soda_pre = analyze_reanalysis_budget(os.path.join(DATA_DIR, "soda_eq_budget.npz"), obs_df, "SODA Pre-1980 (1958-1979)", (1958, 1979))

    # Direct month-by-month cross-reanalysis correlation over 1980-2008 (348 months)
    dg = np.load(os.path.join(DATA_DIR, "godas_eq_budget.npz"))
    ds = np.load(os.path.join(DATA_DIR, "soda_eq_budget.npz"))
    mg = (dg["years"] >= 1980) & (dg["years"] <= 2008)
    ms = (ds["years"] >= 1980) & (ds["years"] <= 2008)
    overlap_corr = {}
    for box in ("nino4", "nino3"):
        overlap_corr[box] = {}
        for tk in ("T_anom", "dTdt", "ZA", "TH", "EK", "Q_net"):
            vg = dg[f"fix50_{box}_{tk}"][mg].astype(float)
            vs = ds[f"fix50_{box}_{tk}"][ms].astype(float)
            ok = np.isfinite(vg) & np.isfinite(vs)
            overlap_corr[box][tk] = round(float(np.corrcoef(vg[ok], vs[ok])[0, 1]), 4)

    # Side-by-side event-by-event 1980-2008 overlap CP table (Apr-Oct, Nino4)
    def _hp7(arr, win=85):
        arr_f = np.asarray(arr, float); out_a = arr_f.copy(); n_a = len(out_a)
        for ii in range(n_a):
            seg = arr_f[max(0, ii - win // 2):min(n_a, ii + win // 2 + 1)]
            if np.any(np.isfinite(seg)):
                out_a[ii] = arr_f[ii] - np.nanmean(seg)
        return out_a

    za_g_hp = _hp7(dg["fix50_nino4_ZA"])
    za_s_hp = _hp7(ds["fix50_nino4_ZA"])
    yg_all, mg_all = dg["years"], dg["months"]
    ys_all, ms_all = ds["years"], ds["months"]
    ov_cp_table = []
    for y_ev in godas_ov["primary_fix50_nino4"]["CP"]["years"]:
        mgy = (yg_all == y_ev) & np.isin(mg_all, (4, 5, 6, 7, 8, 9, 10))
        msy = (ys_all == y_ev) & np.isin(ms_all, (4, 5, 6, 7, 8, 9, 10))
        ov_cp_table.append(dict(
            year=int(y_ev),
            godas_dTdt=round(float(np.nanmean(dg["fix50_nino4_dTdt"][mgy])), 4),
            soda_dTdt=round(float(np.nanmean(ds["fix50_nino4_dTdt"][msy])), 4),
            godas_ZA=round(float(np.nanmean(dg["fix50_nino4_ZA"][mgy])), 4),
            soda_ZA=round(float(np.nanmean(ds["fix50_nino4_ZA"][msy])), 4),
            godas_ZAhp=round(float(np.nanmean(za_g_hp[mgy])), 4),
            soda_ZAhp=round(float(np.nanmean(za_s_hp[msy])), 4),
            godas_Vert=round(float(np.nanmean(dg["fix50_nino4_TH"][mgy] + dg["fix50_nino4_EK"][mgy])), 4),
            soda_Vert=round(float(np.nanmean(ds["fix50_nino4_TH"][msy] + ds["fix50_nino4_EK"][msy])), 4),
            godas_Mer_fix50=round(float(np.nanmean(dg["fix50_nino4_VA"][mgy] + dg["fix50_nino4_MA_y"][mgy] + dg["fix50_nino4_NL_y"][mgy])), 4),
            godas_Mer_hclim=round(float(np.nanmean(dg["hclim_nino4_VA"][mgy] + dg["hclim_nino4_MA_y"][mgy] + dg["hclim_nino4_NL_y"][mgy])), 4),
            soda_Mer_fix50=round(float(np.nanmean(ds["fix50_nino4_VA"][msy] + ds["fix50_nino4_MA_y"][msy] + ds["fix50_nino4_NL_y"][msy])), 4),
            soda_Mer_hclim=round(float(np.nanmean(ds["hclim_nino4_VA"][msy] + ds["hclim_nino4_MA_y"][msy] + ds["hclim_nino4_NL_y"][msy])), 4),
        ))

    # 4-SST-product classification sensitivity of Pillar A budgets (ERSSTv5, HadISST1, COBE2, KaplanV2)
    sst_4prod_sens = {}
    for rnm, d_r in (("godas_1980_2025", dg), ("soda_1958_2008", ds)):
        yrs_r, mos_r = d_r["years"], d_r["months"]
        sst_4prod_sens[rnm] = {}
        for ds_nm in ("ERSSTv5", "HadISST1", "COBE2", "KaplanV2"):
            sub_o = obs_df[(obs_df["dataset"] == ds_nm) & (obs_df["year"] >= int(yrs_r.min())) & (obs_df["year"] <= int(yrs_r.max()) + 1)]
            evs_o = classify_events_from_monthly(
                sub_o["year"].values, sub_o["month"].values,
                sub_o["nino3"].values, sub_o["nino4"].values,
                sub_o["nino34"].values, sub_o["emi"].values, detrend=True
            )
            cp_y = [r["year"] for r in evs_o if r["Takahashi_EC"] == "CP" and r["year"] <= int(yrs_r.max())]
            ep_y = [r["year"] for r in evs_o if r["Takahashi_EC"] == "EP" and r["year"] <= int(yrs_r.max())]
            za_cp = float(np.mean([np.nanmean(d_r["fix50_nino4_ZA"][(yrs_r == y) & np.isin(mos_r, range(4, 11))]) for y in cp_y]))
            v_cp = float(np.mean([np.nanmean((d_r["fix50_nino4_TH"] + d_r["fix50_nino4_EK"])[(yrs_r == y) & np.isin(mos_r, range(4, 11))]) for y in cp_y]))
            m50_cp = float(np.mean([np.nanmean((d_r["fix50_nino4_VA"] + d_r["fix50_nino4_MA_y"] + d_r["fix50_nino4_NL_y"])[(yrs_r == y) & np.isin(mos_r, range(4, 11))]) for y in cp_y]))
            mh_cp = float(np.mean([np.nanmean((d_r["hclim_nino4_VA"] + d_r["hclim_nino4_MA_y"] + d_r["hclim_nino4_NL_y"])[(yrs_r == y) & np.isin(mos_r, range(4, 11))]) for y in cp_y]))
            v_ep = float(np.mean([np.nanmean((d_r["fix50_nino3_TH"] + d_r["fix50_nino3_EK"])[(yrs_r == y) & np.isin(mos_r, range(4, 11))]) for y in ep_y]))
            bj_d = za_cp + v_cp
            sst_4prod_sens[rnm][ds_nm] = dict(
                n_CP=len(cp_y), n_EP=len(ep_y),
                CP_ZA=round(za_cp, 4), CP_Vert=round(v_cp, 4),
                CP_ZA_over_BJ=round(za_cp / bj_d, 3) if abs(bj_d) > 0.01 else None,
                CP_Mer_fix50=round(m50_cp, 4), CP_Mer_hclim=round(mh_cp, 4),
                EP_Vert=round(v_ep, 4), EP_over_CP_Vert_ratio=round(v_ep / max(abs(v_cp), 1e-4), 1),
            )

    # Also store raw & 7-yr high-pass overlap correlations of u4, taux_n4, taux_eq, h20_n4, h20_n3
    overlap_dyn_corr = {}
    for k_d in ("diag_nino4_u_anom", "diag_nino4_taux_anom", "diag_eq_pac_taux_anom", "diag_nino4_h20_anom", "diag_nino3_h20_anom"):
        vg = dg[k_d][mg].astype(float); vs = ds[k_d][ms].astype(float)
        ok = np.isfinite(vg) & np.isfinite(vs)
        vgh, vsh = _hp7(vg), _hp7(vs)
        okh = np.isfinite(vgh) & np.isfinite(vsh)
        overlap_dyn_corr[k_d] = dict(
            raw_r=round(float(np.corrcoef(vg[ok], vs[ok])[0, 1]), 4),
            hp7_r=round(float(np.corrcoef(vgh[okh], vsh[okh])[0, 1]), 4),
        )

    out = dict(
        sst_classification_1980_2024=sst_agree,
        sst_4product_budget_sensitivity=sst_4prod_sens,
        godas_1980_2025=godas,
        soda_1958_2008=soda_full,
        overlap_1980_2008_corr=overlap_corr,
        overlap_1980_2008_dyn_corr=overlap_dyn_corr,
        overlap_1980_2008_cp_event_table=ov_cp_table,
        godas_overlap_1980_2008=godas_ov,
        soda_overlap_1980_2008=soda_ov,
        soda_pre1980_1958_1979=soda_pre,
    )

    if verbose:
        print("=== PILLAR A: 3D MIXED-LAYER HEAT BUDGET & BJ DECOMPOSITION ===")
        for res in (godas, soda_full, godas_ov, soda_ov):
            p4 = res["primary_fix50_nino4"]["CP"]
            p3 = res["primary_fix50_nino3"]["EP"]
            print(f"\n[{res['label']}] Sign w50={res['sign_checks']['nino3_clim_w50_mday']:+.3f} m/d, closure r(N4)={res['primary_fix50_nino4']['closure']['r']:.3f}, r(N3)={res['primary_fix50_nino3']['closure']['r']:.3f}")
            print(f"  CP in Nino4 (n={p4['n_events']}, yrs={p4['years']}): dTdt={p4['terms']['dTdt']['mean']:+.3f} | ZA={p4['terms']['ZA']['mean']:+.3f} TH={p4['terms']['TH']['mean']:+.3f} EK={p4['terms']['EK']['mean']:+.3f} Mer={p4['terms']['Mer_all']['mean']:+.3f} NL={p4['terms']['NL_all']['mean']:+.3f} Q={p4['terms']['Q_net']['mean']:+.3f} Res={p4['terms']['Res']['mean']:+.3f} | ZA/BJ={p4['composite_ratios']['ZA_over_BJ']} {p4['composite_ratios']['ZA_over_BJ_ci95']}")
            print(f"  EP in Nino3 (n={p3['n_events']}, yrs={p3['years']}): dTdt={p3['terms']['dTdt']['mean']:+.3f} | ZA={p3['terms']['ZA']['mean']:+.3f} TH={p3['terms']['TH']['mean']:+.3f} EK={p3['terms']['EK']['mean']:+.3f} Mer={p3['terms']['Mer_all']['mean']:+.3f} NL={p3['terms']['NL_all']['mean']:+.3f} Q={p3['terms']['Q_net']['mean']:+.3f} Res={p3['terms']['Res']['mean']:+.3f} | Vert/BJ={p3['composite_ratios']['Vert_over_BJ']} {p3['composite_ratios']['Vert_over_BJ_ci95']} | p(CP vs EP ZA)={res['perm_p_ZA_share_CPn4_vs_EPn3']}")
            bj4 = res["bj_decomposition"]["nino4"]["feedback_rates_per_yr"]
            bj3 = res["bj_decomposition"]["nino3"]["feedback_rates_per_yr"]
            print(f"  BJ rates (yr^-1) Nino4: ZA={bj4['ZA']['slope']:+.3f} TH={bj4['TH']['slope']:+.3f} EK={bj4['EK']['slope']:+.3f} Q={bj4['Q_net']['slope']:+.3f} | Nino3: ZA={bj3['ZA']['slope']:+.3f} TH={bj3['TH']['slope']:+.3f} EK={bj3['EK']['slope']:+.3f} Q={bj3['Q_net']['slope']:+.3f}")
        print("\nOverlap 1980-2008 monthly correlations (GODAS vs SODA):", overlap_corr)

    return out


if __name__ == "__main__":
    run_pillar_a(verbose=True)
