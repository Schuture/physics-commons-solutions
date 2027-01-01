#!/usr/bin/env python3
"""
Cross-Mission (N=129) Meta-Analysis, Statistical Power / MDE Bounds, and
Synthetic Injection Validation of the Amplitude-Matched Control Estimator (PC-007907).

Reads amplitude_control_results.json and within_interval_and_edge_results.json
(and optionally cached 1-s PSP E1 CDFs in .tmp/PC-007907/psp_solo) and outputs
meta_and_power_results.json:
  1. Inverse-variance fixed-effect and DerSimonian-Laird random-effects pooling of
     dimensionless fractional excess (obs - pred)/obs across Wind (N=61),
     Solar Orbiter (N=29), and PSP E1 (N=39) (N_tot=129), yielding Cochran's Q, I^2,
     95% upper bounds on universal multiplicative enhancement R_BD = obs/pred, and
     80%-power Minimum Detectable Excess (MDE_80%).
  2. Exact synthetic switchback + turbulence injection benchmark (Cases S0 null 1.00x,
     S1 +50% 1.50x, S2 +100% 2.00x) validating zero bias of the |db|^3-scaled Ref=QQ
     estimator, upper-tail bias of unscaled coarse quantile bins under the null, and
     upper-bin attenuation of Ref=ALL under injected excesses.
  3. 1-s native-cadence PSP E1 audits (2018 Nov 1-10, 863,961 rows):
     (a) 12-cell Parker-spiral linear-scaling-validated check of Hernandez et al. (2021),
     (b) Short boundary-layer lag sweep (tau in {2, 3, 5, 9, 15, 30} s, ell ~ 0.7-10 Mm)
         testing 40-bin |db|-matched BD non-collinear excess, BD total eps_cyl, and
         matched-|db| inward Elsasser ratio |dz_in|/|db| (BD vs QQ).
  4. Symbolic cubic-elasticity anatomy identity (g(r_v, s) = (1 + r_v^2) r_v s),
     Bayesian evidence (BF_01) on the 129-interval meta-analysis, 219-interval radial
     power-law scaling and interval-level partial correlations controlling for turbulent
     fluctuation energy dE, and 15-cut Wind 42-SB selection-sensitivity audit (Bourouaine 2026).
"""
import json
import os
import re
import sys
import time
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)


def download_psp_e1_archives():
    """Download PSP E1 (2018 Nov 1-10) MAG + SPC CDFs from official mission archives."""
    import requests
    from psp_solo_analysis import CACHE_DIR
    os.makedirs(CACHE_DIR, exist_ok=True)
    sess = requests.Session()
    sess.headers.update({"User-Agent": "Mozilla/5.0 (Heliophysics Research)"})

    def list_cdfs(base_url):
        r = sess.get(base_url, timeout=30)
        r.raise_for_status()
        return {dt: base_url + fn for fn, dt in sorted(re.findall(r'href="([^"]+_(\d{8})_v\d+\.cdf)"', r.text, flags=re.I))}

    def fetch(url, dest):
        if os.path.exists(dest) and os.path.getsize(dest) > 5000:
            return True
        for attempt in range(4):
            try:
                r = sess.get(url, timeout=90, stream=True)
                if r.status_code == 200:
                    tmp = dest + ".part"
                    sz = 0
                    with open(tmp, "wb") as f:
                        for ch in r.iter_content(chunk_size=131072):
                            if ch:
                                f.write(ch); sz += len(ch)
                    if sz > 5000:
                        os.replace(tmp, dest); return True
                    if os.path.exists(tmp): os.remove(tmp)
            except Exception:
                time.sleep(1.5 * (attempt + 1))
        return False

    mag_map = list_cdfs("https://research.ssl.berkeley.edu/data/psp/data/sci/fields/l2/mag_RTN_4_Sa_per_Cyc/2018/11/")
    spc_map = list_cdfs("https://sweap.cfa.harvard.edu/pub/data/sci/sweap/spc/L3/2018/11/")
    tasks = []
    for d in [f"201811{i:02d}" for i in range(1, 11)]:
        if d in mag_map: tasks.append((mag_map[d], os.path.join(CACHE_DIR, f"psp_mag_{d}.cdf")))
        if d in spc_map: tasks.append((spc_map[d], os.path.join(CACHE_DIR, f"psp_spc_{d}.cdf")))
    with ThreadPoolExecutor(max_workers=2) as ex:
        ok = list(ex.map(lambda a: fetch(a[0], a[1]), tasks))
    print(f"Downloaded/verified {sum(ok)}/{len(tasks)} PSP E1 archive files.", flush=True)


def inv_var_meta(items):
    """Fixed-effect and DerSimonian-Laird random-effects meta-analysis."""
    names = [x[0] for x in items]
    ests = np.array([x[1] for x in items], dtype=float)
    ses = np.array([x[2] for x in items], dtype=float)
    ws = 1.0 / (ses ** 2)
    fe = float(np.sum(ws * ests) / np.sum(ws))
    fe_se = float(1.0 / np.sqrt(np.sum(ws)))
    Q = float(np.sum(ws * (ests - fe) ** 2))
    k = len(items)
    c = float(np.sum(ws) - np.sum(ws ** 2) / np.sum(ws))
    tau2 = max(0.0, (Q - (k - 1)) / max(c, 1e-30))
    I2 = float(max(0.0, (Q - (k - 1)) / max(Q, 1e-12)))
    ws_re = 1.0 / (ses ** 2 + tau2)
    re = float(np.sum(ws_re * ests) / np.sum(ws_re))
    re_se = float(1.0 / np.sqrt(np.sum(ws_re)))

    f_lo, f_hi = fe - 1.96 * fe_se, fe + 1.96 * fe_se
    r_pt = float(1.0 / (1.0 - fe)) if fe < 1.0 else None
    r_hi = float(1.0 / (1.0 - f_hi)) if f_hi < 1.0 else None
    mde_80 = float(2.8016 * fe_se)  # (z_0.975 + z_0.80) * SE

    return dict(
        per_mission={names[i]: dict(frac_excess=float(ests[i]), se=float(ses[i])) for i in range(k)},
        fe_frac_excess=fe,
        fe_se=fe_se,
        fe_ci95=[float(f_lo), float(f_hi)],
        re_frac_excess=re,
        re_se=re_se,
        re_ci95=[float(re - 1.96 * re_se), float(re + 1.96 * re_se)],
        cochran_Q=Q,
        I2=I2,
        point_R_BD=r_pt,
        upper95_R_BD=r_hi,
        mde_80pct_frac_excess=mde_80,
    )


def run_cross_mission_meta():
    amp = json.load(open(os.path.join(SCRIPT_DIR, "amplitude_control_results.json")))
    wi = json.load(open(os.path.join(SCRIPT_DIR, "within_interval_and_edge_results.json")))

    specs = [
        ("40q_db_QQ_lp", lambda m: (
            amp["missions"][m]["zc_0.25"]["db_40q"]["pred_with_ci"]["QQ"]["bd_eps_nc_obs_supp"]["point"],
            amp["missions"][m]["zc_0.25"]["db_40q"]["pred_with_ci"]["QQ"]["bd_eps_nc_excess_lp"]["point"],
            amp["missions"][m]["zc_0.25"]["db_40q"]["pred_with_ci"]["QQ"]["bd_eps_nc_excess_lp"]["ci95"],
        )),
        ("40q_db_QQ_v3", lambda m: (
            amp["missions"][m]["zc_0.25"]["db_40q"]["pred_with_ci"]["QQ"]["bd_eps_nc_obs_supp"]["point"],
            amp["missions"][m]["zc_0.25"]["db_40q"]["pred_with_ci"]["QQ"]["bd_eps_nc_excess_v3"]["point"],
            amp["missions"][m]["zc_0.25"]["db_40q"]["pred_with_ci"]["QQ"]["bd_eps_nc_excess_v3"]["ci95"],
        )),
        ("40q_db_ALL_lp", lambda m: (
            amp["missions"][m]["zc_0.25"]["db_40q"]["pred_with_ci"]["ALL"]["bd_eps_nc_obs_supp"]["point"],
            amp["missions"][m]["zc_0.25"]["db_40q"]["pred_with_ci"]["ALL"]["bd_eps_nc_excess_lp"]["point"],
            amp["missions"][m]["zc_0.25"]["db_40q"]["pred_with_ci"]["ALL"]["bd_eps_nc_excess_lp"]["ci95"],
        )),
        ("40q_db_ALL_v3", lambda m: (
            amp["missions"][m]["zc_0.25"]["db_40q"]["pred_with_ci"]["ALL"]["bd_eps_nc_obs_supp"]["point"],
            amp["missions"][m]["zc_0.25"]["db_40q"]["pred_with_ci"]["ALL"]["bd_eps_nc_excess_v3"]["point"],
            amp["missions"][m]["zc_0.25"]["db_40q"]["pred_with_ci"]["ALL"]["bd_eps_nc_excess_v3"]["ci95"],
        )),
        ("dimless_VA0_QQ_v3", lambda m: (
            wi["within_interval_and_norm_control"][m]["dimless_db_over_VA0_40q"]["BD_ref_QQ"]["obs"]["point"],
            wi["within_interval_and_norm_control"][m]["dimless_db_over_VA0_40q"]["BD_ref_QQ"]["ex_v3"]["point"],
            wi["within_interval_and_norm_control"][m]["dimless_db_over_VA0_40q"]["BD_ref_QQ"]["ex_v3"]["ci95"],
        )),
        ("dimless_VA0_ALL_v3", lambda m: (
            wi["within_interval_and_norm_control"][m]["dimless_db_over_VA0_40q"]["BD_ref_ALL"]["obs"]["point"],
            wi["within_interval_and_norm_control"][m]["dimless_db_over_VA0_40q"]["BD_ref_ALL"]["ex_v3"]["point"],
            wi["within_interval_and_norm_control"][m]["dimless_db_over_VA0_40q"]["BD_ref_ALL"]["ex_v3"]["ci95"],
        )),
        ("within_interval_kNN_v3", lambda m: (
            wi["within_interval_and_norm_control"][m]["within_interval_knn5_cal10pct"]["BD"]["pooled_equal_lag"]["obs"],
            wi["within_interval_and_norm_control"][m]["within_interval_knn5_cal10pct"]["BD"]["pooled_equal_lag"]["excess_v3"]["point"],
            wi["within_interval_and_norm_control"][m]["within_interval_knn5_cal10pct"]["BD"]["pooled_equal_lag"]["excess_v3"]["ci95"],
        )),
        ("joint_db_dv_QQ_env", lambda m: (
            wi["within_interval_and_norm_control"][m]["dv_and_joint_db_dv_controls"]["joint_db20q_dv5q"]["QQ"]["obs"]["point"],
            wi["within_interval_and_norm_control"][m]["dv_and_joint_db_dv_controls"]["joint_db20q_dv5q"]["QQ"]["ex_env"]["point"],
            wi["within_interval_and_norm_control"][m]["dv_and_joint_db_dv_controls"]["joint_db20q_dv5q"]["QQ"]["ex_env"]["ci95"],
        )),
        ("joint_db_dv_ALL_env", lambda m: (
            wi["within_interval_and_norm_control"][m]["dv_and_joint_db_dv_controls"]["joint_db20q_dv5q"]["ALL"]["obs"]["point"],
            wi["within_interval_and_norm_control"][m]["dv_and_joint_db_dv_controls"]["joint_db20q_dv5q"]["ALL"]["ex_env"]["point"],
            wi["within_interval_and_norm_control"][m]["dv_and_joint_db_dv_controls"]["joint_db20q_dv5q"]["ALL"]["ex_env"]["ci95"],
        )),
    ]

    out = {}
    for label, getter in specs:
        items = []
        for m in ["WIND", "SOLO", "PSP_E1"]:
            obs, ex, ci = getter(m)
            f_ex = ex / obs
            f_se = (ci[1] - ci[0]) / (2.0 * 1.96 * obs)
            items.append((m, f_ex, f_se))
        out[label] = inv_var_meta(items)
    return out


def run_synthetic_injection_benchmark(n_pairs=250000, seed=2026):
    """
    Synthetic benchmark mimicking observed switchback pair statistics:
      - QQ: 78% of pairs, heavy-tailed lognormal |db| (median ~20 km/s)
      - BD: 12% of pairs, ~3.0x larger median |db| (~60 km/s)
      - SS: 10% of pairs, ~1.1x median |db| (~22 km/s)
      - True non-collinear flux per pair: Y_nc = -c_0 * R_cls * |db|^3 * (1 + noise)
        with constant lp = 1e4 km so eps_nc = -0.5 * mean(Y_nc) / lp * 1e6.
    Tests R_BD_true in {1.00 (null), 1.50 (+50%), 2.00 (+100%)} across:
      - 20q unscaled (lp-rate) vs 40q unscaled vs 40q cubic |db|^3-scaled (Ref=QQ & Ref=ALL).
    """
    rng = np.random.default_rng(seed)
    n_qq = int(0.78 * n_pairs)
    n_bd = int(0.12 * n_pairs)
    n_ss = n_pairs - n_qq - n_bd
    cls = np.concatenate([np.zeros(n_qq, int), np.ones(n_bd, int), np.full(n_ss, 2, int)])

    db_qq = rng.lognormal(mean=np.log(20.0), sigma=0.65, size=n_qq)
    db_bd = rng.lognormal(mean=np.log(60.0), sigma=0.50, size=n_bd)
    db_ss = rng.lognormal(mean=np.log(22.0), sigma=0.60, size=n_ss)
    db = np.concatenate([db_qq, db_bd, db_ss])
    lp = np.full(n_pairs, 1.0e4)
    noise = rng.normal(0.0, 0.4, size=n_pairs)
    c0 = 0.05  # dimensionless efficiency

    results = {
        "median_db_ratio_BD_over_QQ": float(np.median(db_bd) / np.median(db_qq)),
        "pair_fractions": dict(QQ=n_qq / n_pairs, BD=n_bd / n_pairs, SS=n_ss / n_pairs),
        "cases": {},
    }

    for cname, r_true in [("S0_null_1p00x", 1.00), ("S1_excess_1p50x", 1.50), ("S2_excess_2p00x", 2.00)]:
        r_vec = np.where(cls == 1, r_true, 1.0)
        # Y_nc < 0 corresponds to positive eps_nc = -0.5 * sum(Y_nc)/sum(lp) * 1e6
        Yn = -c0 * r_vec * (db ** 3) * (1.0 + noise)

        # Raw pair-weighted BD share
        eps_cls = [float(-0.5 * np.sum(Yn[cls == k]) / np.sum(lp[cls == k]) * 1e6) for k in range(3)]
        f_cls = [n_qq / n_pairs, n_bd / n_pairs, n_ss / n_pairs]
        pw_tot = sum(f_cls[k] * eps_cls[k] for k in range(3))
        raw_bd_share = float(f_cls[1] * eps_cls[1] / pw_tot)

        case_out = dict(R_true=r_true, raw_bd_share=raw_bd_share, raw_bd_eps=eps_cls[1], raw_qq_eps=eps_cls[0], schemes={})
        for sname, nb in [("20q", 20), ("40q", 40)]:
            ed = np.percentile(db, np.linspace(0, 100, nb + 1))
            ed[0], ed[-1] = -1.0, np.inf
            bidx = np.clip(np.searchsorted(ed, db, side="right") - 1, 0, nb - 1)
            db3 = db ** 3

            for rname, rmask in [("QQ", cls == 0), ("ALL", np.ones(n_pairs, bool))]:
                m_bd = cls == 1
                Yn_r = np.bincount(bidx[rmask], weights=Yn[rmask], minlength=nb)
                lp_r = np.bincount(bidx[rmask], weights=lp[rmask], minlength=nb)
                d3_r = np.bincount(bidx[rmask], weights=db3[rmask], minlength=nb)
                cnt_r = np.bincount(bidx[rmask], minlength=nb)

                Yn_b = np.bincount(bidx[m_bd], weights=Yn[m_bd], minlength=nb)
                lp_b = np.bincount(bidx[m_bd], weights=lp[m_bd], minlength=nb)
                d3_b = np.bincount(bidx[m_bd], weights=db3[m_bd], minlength=nb)

                ok = (cnt_r >= 5) & (lp_r > 0) & (d3_r > 0)
                lps = float(np.sum(lp_b[ok]))
                obs = float(-0.5 * np.sum(Yn_b[ok]) / lps * 1e6)
                pred_lp = float(-0.5 * np.sum((Yn_r[ok] / lp_r[ok]) * lp_b[ok]) / lps * 1e6)
                pred_v3 = float(-0.5 * np.sum((Yn_r[ok] / d3_r[ok]) * d3_b[ok]) / lps * 1e6)
                # Within-bin |db|^3 ratio weighted by BD pair count
                w_b = np.bincount(bidx[m_bd], minlength=nb)
                db3_rat = float(np.sum(d3_b[ok]) / np.sum((d3_r[ok] / cnt_r[ok]) * w_b[ok]))

                case_out["schemes"][f"{sname}_{rname}"] = dict(
                    within_bin_db3_ratio=db3_rat,
                    obs=obs,
                    pred_lp=pred_lp,
                    pred_v3=pred_v3,
                    recovered_R_lp=float(obs / pred_lp),
                    recovered_R_v3=float(obs / pred_v3),
                    pred_bd_share_v3_obsden=float(f_cls[1] * pred_v3 / pw_tot),
                )
        results["cases"][cname] = case_out
    return results


def run_hernandez_1s_scaling_audit():
    """
    1-s native-cadence PSP E1 (2018 Nov 1-10) replication check of Hernandez et al. (2021):
      - Nominal Parker-spiral switchback parameter z_Parker (plus z_rad),
      - Spatial-lag ranges ell in [1,15] Mm, [3,30] Mm, [5,60] Mm,
      - Moving windows: 1h (step 0.5h), 2h (1h), 3h (1h), 6h (1h),
      - Strict linear-scaling-validated selection (same-sign Y_L, log-log slope
        gamma in [0.7, 1.3], R^2 >= 0.80), comparing raw vs Theorem-3 sin^2(theta_vB)-corrected r_s.
    Returns None if PSP E1 CDF files are not cached in .tmp/PC-007907/psp_solo.
    """
    from psp_solo_analysis import load_psp_spc_day, MU0, MP, CACHE_DIR
    if not os.path.exists(os.path.join(CACHE_DIR, "psp_mag_20181101.cdf")):
        return None
    dfs = [load_psp_spc_day(f"201811{d:02d}", dt_sec=1) for d in range(1, 11)]
    full = pd.concat([x for x in dfs if x is not None]).sort_index()

    t_sec = (full.index - pd.Timestamp("2018-11-06 00:00:00")).total_seconds().values
    r_au = 0.166 + 0.070 * (t_sec / (5.0 * 86400.0)) ** 2
    r_km = r_au * 1.496e8
    omega_sun = 2.865e-6
    VR_med = full["VR"].rolling("6h", center=True, min_periods=600).median().fillna(320.0).values
    tan_phi = omega_sun * r_km / np.maximum(VR_med, 150.0)
    cos_p = 1.0 / np.sqrt(1.0 + tan_phi ** 2)
    sin_p = tan_phi / np.sqrt(1.0 + tan_phi ** 2)
    B = full[["BR", "BT", "BN"]].values
    Bmag = np.linalg.norm(B, axis=1) + 1e-12
    full["z_parker"] = 0.5 * (1.0 - np.clip((-cos_p * B[:, 0] + sin_p * B[:, 1]) / Bmag, -1.0, 1.0))
    full["z_rad"] = 0.5 * (1.0 - np.clip(-B[:, 0] / Bmag, -1.0, 1.0))

    ell_grid = np.geomspace(1e3, 1e5, 21)
    out = {}
    for dur_h, step_h in [(1.0, 0.5), (2.0, 1.0), (3.0, 1.0), (6.0, 1.0)]:
        for e0, e1 in [(1e3, 1.5e4), (3e3, 3e4), (5e3, 6e4)]:
            t0, tend = full.index[0].floor("h"), full.index[-1]
            rows = []
            while t0 + pd.Timedelta(hours=dur_h) <= tend:
                sub = full.loc[(full.index >= t0) & (full.index < t0 + pd.Timedelta(hours=dur_h))]
                t0 += pd.Timedelta(hours=step_h)
                cols = ["BR", "BT", "BN", "VR", "VT", "VN", "n"]
                if len(sub) < 0.70 * dur_h * 3600 or float(sub[cols].notna().all(axis=1).mean()) < 0.70:
                    continue
                d = sub.interpolate(limit=10).dropna(subset=cols)
                if len(d) < 500: continue
                Bv = d[["BR", "BT", "BN"]].values
                Vv = d[["VR", "VT", "VN"]].values
                Vsc = d[["Vsc_R", "Vsc_T", "Vsc_N"]].fillna(0.0).values
                n0 = float(np.mean(d["n"].values))
                conv = 1e-9 / np.sqrt(MU0 * MP * n0 * 1e6) / 1e3
                bv = Bv * conv
                Vrel = np.mean(Vv - Vsc, axis=0)
                Vrel_mag = float(np.linalg.norm(Vrel))
                l_hat = -Vrel / Vrel_mag
                Bm = np.linalg.norm(Bv, axis=1) + 1e-12
                sin2 = float(np.mean(1.0 - np.clip((Bv @ (-l_hat)) / Bm, -1, 1) ** 2))
                zp, zr = float(d["z_parker"].mean()), float(d["z_rad"].mean())
                ells, YLs = [], []
                for ell_t in ell_grid:
                    if ell_t < e0 or ell_t > e1: continue
                    st = int(round(ell_t / Vrel_mag))
                    if st < 2 or st >= len(Bv) // 3: continue
                    dV, db = Vv[st:] - Vv[:-st], bv[st:] - bv[:-st]
                    Yt = (np.sum(dV ** 2, axis=1) + np.sum(db ** 2, axis=1))[:, None] * dV - 2.0 * np.sum(dV * db, axis=1)[:, None] * db
                    ells.append(Vrel_mag * st); YLs.append(float(np.mean(Yt @ l_hat)))
                if len(ells) < 5: continue
                ells, YLs = np.array(ells), np.array(YLs)
                all_neg, all_pos = bool(np.all(YLs < 0)), bool(np.all(YLs > 0))
                gamma, r2 = np.nan, np.nan
                if all_neg or all_pos:
                    lx, ly = np.log10(ells), np.log10(np.abs(YLs))
                    slope, intercept = np.polyfit(lx, ly, 1)
                    yhat = slope * lx + intercept
                    gamma = float(slope)
                    r2 = float(1.0 - np.sum((ly - yhat) ** 2) / max(np.sum((ly - np.mean(ly)) ** 2), 1e-30))
                eps_fit = float(-0.75 * np.sum(ells * YLs) / np.sum(ells ** 2) * 1e6)
                rows.append(dict(zp=zp, zr=zr, sin2=sin2, eps_fit=eps_fit, eps_fit_c=eps_fit / (1.5 * sin2),
                                 all_neg=all_neg, all_pos=all_pos, gamma=gamma, r2=r2))
            df = pd.DataFrame(rows)
            pos = df["eps_fit"] > 0
            val_pos = df["all_neg"] & (df["gamma"] >= 0.7) & (df["gamma"] <= 1.3) & (df["r2"] >= 0.80)
            val_any = (df["all_neg"] | df["all_pos"]) & (df["gamma"] >= 0.7) & (df["gamma"] <= 1.3) & (df["r2"] >= 0.80)

            def _sr(x, y):
                if len(x) < 6: return [None, None]
                r, p = spearmanr(x, y)
                return [float(r), float(p)]

            key = f"dur{dur_h:.0f}h_step{step_h:g}h_ell_{int(e0/1e3)}_{int(e1/1e3)}Mm"
            out[key] = dict(
                n_total=int(len(df)), n_pos=int(pos.sum()), n_val_pos=int(val_pos.sum()), n_val_any=int(val_any.sum()),
                r_all_pos_zparker=_sr(df.loc[pos, "zp"], df.loc[pos, "eps_fit"]),
                r_all_pos_zparker_corr=_sr(df.loc[pos, "zp"], df.loc[pos, "eps_fit_c"]),
                r_val_pos_zparker=_sr(df.loc[val_pos, "zp"], df.loc[val_pos, "eps_fit"]),
                r_val_pos_zparker_corr=_sr(df.loc[val_pos, "zp"], df.loc[val_pos, "eps_fit_c"]),
                r_val_pos_zrad=_sr(df.loc[val_pos, "zr"], df.loc[val_pos, "eps_fit"]),
                r_val_pos_sin2=_sr(df.loc[val_pos, "zp"], df.loc[val_pos, "sin2"]),
                r_val_abs_zparker=_sr(df.loc[val_any, "zp"], np.abs(df.loc[val_any, "eps_fit"])),
                r_val_abs_zparker_corr=_sr(df.loc[val_any, "zp"], np.abs(df.loc[val_any, "eps_fit_c"])),
            )
    return out, full


def run_psp_1s_boundary_layer_audit(full, n_boot=1000, seed=42):
    """
    1-s native-cadence PSP E1 boundary-layer lag sweep (tau in {2, 3, 5, 9, 15, 30} s, ell ~ 0.7-10 Mm):
    tests 40-bin |db|-matched BD non-collinear excess, BD total eps_cyl, and matched-|db|
    inward Elsasser departure |dz_in|/|db| (BD vs QQ) with 1,000 interval bootstraps.
    """
    from psp_solo_analysis import MU0, MP
    lags = [2, 3, 5, 9, 15, 30]
    ints = []
    t_day0 = full.index[0].floor("D")
    for day_off in range(10):
        td = t_day0 + pd.Timedelta(days=day_off)
        for h0 in [0, 6, 12, 18]:
            sub = full.loc[(full.index >= td + pd.Timedelta(hours=h0)) & (full.index < td + pd.Timedelta(hours=h0 + 6))]
            cols = ["BR", "BT", "BN", "VR", "VT", "VN", "n"]
            if len(sub) < 1000 or float(sub[cols].notna().all(axis=1).mean()) < 0.70:
                continue
            d = sub.interpolate(limit=10).dropna(subset=cols)
            if len(d) < 0.70 * len(sub) or len(d) < 1000:
                continue
            B = d[["BR", "BT", "BN"]].values
            V = d[["VR", "VT", "VN"]].values
            Vsc = d[["Vsc_R", "Vsc_T", "Vsc_N"]].fillna(0.0).values
            n0 = float(np.mean(d["n"].values))
            conv = 1e-9 / np.sqrt(MU0 * MP * n0 * 1e6) / 1e3
            b = B * conv
            Vrel = np.mean(V - Vsc, axis=0)
            Vrel_mag = float(np.linalg.norm(Vrel))
            B_med = np.median(B, axis=0)
            B_bg = B_med / (np.linalg.norm(B_med) + 1e-12)
            sigma_out = -1.0 if B_bg[0] > 0 else +1.0
            z_arr = 0.5 * (1.0 - np.clip((B @ B_bg) / (np.linalg.norm(B, axis=1) + 1e-12), -1, 1))
            pl = {}
            for tau in lags:
                st = tau
                ell_vec = -Vrel * tau
                ell_mag = Vrel_mag * tau
                dV, db = V[st:] - V[:-st], b[st:] - b[:-st]
                B_mid = 0.5 * (B[st:] + B[:-st])
                Bm = np.linalg.norm(B_mid, axis=1)
                vb = Bm > 1e-6
                e_B = np.zeros_like(B_mid)
                e_B[vb] = B_mid[vb] / Bm[vb, None]
                lp_vec = ell_vec[None, :] - (e_B @ ell_vec)[:, None] * e_B
                lp_mag = np.linalg.norm(lp_vec, axis=1)
                vlp = vb & (lp_mag > 1e-3 * ell_mag)
                e_lp = lp_vec[vlp] / lp_mag[vlp, None]
                e_Bv = e_B[vlp]
                dVv, dbv, lpv = dV[vlp], db[vlp], lp_mag[vlp]
                db2 = np.sum(dbv ** 2, axis=1)
                dv2 = np.sum(dVv ** 2, axis=1)
                dvdb = np.sum(dVv * dbv, axis=1)
                c_col = dvdb / (db2 + 1e-30)
                Y_res = (c_col * (dv2 - db2))[:, None] * dbv
                Y_nc = (dv2 + db2)[:, None] * (dVv - c_col[:, None] * dbv)
                Y_tot = Y_res + Y_nc
                def pce(v):
                    return np.sum((v - np.sum(v * e_Bv, axis=1)[:, None] * e_Bv) * e_lp, axis=1)
                dz_in = np.linalg.norm(dVv - sigma_out * dbv, axis=1)
                dbm = np.sqrt(db2)
                pl[tau] = dict(
                    Yt=pce(Y_tot), Yn=pce(Y_nc), lp=lpv, db=dbm,
                    dv_over_db=np.sqrt(dv2) / np.maximum(dbm, 1e-6),
                    zin_over_db=dz_in / np.maximum(dbm, 1e-6),
                    z1=z_arr[:-st][vlp], z2=z_arr[st:][vlp],
                )
            ints.append(pl)

    N = len(ints)
    out = {"n_intervals": N, "by_lag": {}}
    for tau in lags:
        arr = np.concatenate([pl[tau]["db"] for pl in ints])
        ed = np.percentile(arr, np.linspace(0, 100, 41))
        ed[0], ed[-1] = -1.0, np.inf
        S_Yn = np.zeros((N, 3, 40)); S_Yt = np.zeros((N, 3, 40)); S_lp = np.zeros((N, 3, 40))
        S_cnt = np.zeros((N, 3, 40)); S_db3 = np.zeros((N, 3, 40)); S_zin = np.zeros((N, 3, 40))
        qq_dvdb_all, bd_dvdb_all = [], []
        for i, pl in enumerate(ints):
            d = pl[tau]
            b = np.clip(np.searchsorted(ed, d["db"], side="right") - 1, 0, 39)
            s1, s2 = d["z1"] > 0.25, d["z2"] > 0.25
            m_qq = (~s1) & (~s2); m_bd = s1 ^ s2
            if np.any(m_qq): qq_dvdb_all.append(float(np.median(d["dv_over_db"][m_qq])))
            if np.any(m_bd): bd_dvdb_all.append(float(np.median(d["dv_over_db"][m_bd])))
            for cls_i, m in enumerate([m_qq, m_bd, np.ones_like(s1, bool)]):
                if not np.any(m): continue
                bm = b[m]
                S_Yn[i, cls_i] = np.bincount(bm, weights=d["Yn"][m], minlength=40)
                S_Yt[i, cls_i] = np.bincount(bm, weights=d["Yt"][m], minlength=40)
                S_lp[i, cls_i] = np.bincount(bm, weights=d["lp"][m], minlength=40)
                S_cnt[i, cls_i] = np.bincount(bm, minlength=40)
                S_db3[i, cls_i] = np.bincount(bm, weights=(d["db"][m] ** 3), minlength=40)
                S_zin[i, cls_i] = np.bincount(bm, weights=d["zin_over_db"][m], minlength=40)

        def ev(w):
            Yn, Yt, lp, cnt, db3, zin = [np.tensordot(w, X, 1) for X in [S_Yn, S_Yt, S_lp, S_cnt, S_db3, S_zin]]
            ok = (cnt[0] >= 5) & (lp[0] > 0) & (db3[0] > 0)
            lps = float(np.sum(lp[1, ok]))
            obs_nc = float(-0.5 * np.sum(Yn[1, ok]) / lps * 1e6)
            obs_tot = float(-0.5 * np.sum(Yt[1, ok]) / lps * 1e6)
            qq_tot = float(-0.5 * np.sum(Yt[0]) / max(float(np.sum(lp[0])), 1e-30) * 1e6)
            pred_lp = float(-0.5 * np.sum((Yn[0, ok] / lp[0, ok]) * lp[1, ok]) / lps * 1e6)
            pred_v3 = float(-0.5 * np.sum((Yn[0, ok] / db3[0, ok]) * db3[1, ok]) / lps * 1e6)
            f_bd = float(np.sum(cnt[1]) / np.sum(cnt[2]))
            c1 = max(float(np.sum(cnt[1, ok])), 1.0)
            zin_bd = float(np.sum(zin[1, ok]) / c1)
            zin_qq = float(np.sum((zin[0, ok] / cnt[0, ok]) * cnt[1, ok]) / c1)
            return f_bd, obs_tot, obs_nc, obs_nc - pred_lp, obs_nc - pred_v3, zin_bd, zin_qq, zin_bd - zin_qq, qq_tot

        pt = ev(np.ones(N))
        rng = np.random.default_rng(seed)
        b_tot, b_qtot, b_el, b_ev, b_zd = [], [], [], [], []
        for _ in range(n_boot):
            r = ev(np.bincount(rng.integers(0, N, size=N), minlength=N).astype(float))
            b_tot.append(r[1]); b_el.append(r[3]); b_ev.append(r[4]); b_zd.append(r[7]); b_qtot.append(r[8])
        _ci = lambda a: [float(np.percentile(a, 2.5)), float(np.percentile(a, 97.5))]
        out["by_lag"][str(tau)] = dict(
            f_BD=pt[0],
            qq_eps_cyl=dict(point=pt[8], ci95=_ci(b_qtot)),
            bd_eps_cyl=dict(point=pt[1], ci95=_ci(b_tot)),
            bd_eps_nc=pt[2],
            ex_nc_lp=dict(point=pt[3], ci95=_ci(b_el)),
            ex_nc_v3=dict(point=pt[4], ci95=_ci(b_ev)),
            med_dv_over_db_QQ=float(np.median(qq_dvdb_all)),
            med_dv_over_db_BD=float(np.median(bd_dvdb_all)),
            matched_zin_over_db_BD=pt[5],
            matched_zin_over_db_QQ=pt[6],
            matched_zin_over_db_diff=dict(point=pt[7], ci95=_ci(b_zd)),
        )
    return out


def run_cubic_elasticity_and_bayes_audit(meta):
    """
    Symbolic cubic-elasticity identity for |Y_noncol|/|db|^3 = (1 + r_v^2) r_v s,
    evaluated on matched-|db| Wind/SolO/PSP E1 anatomy, plus exact normal-likelihood
    and half-normal Bayes factors BF_01 on the 129-interval cross-mission meta-analysis.
    """
    import sympy as sp
    from scipy.stats import norm

    rv, s = sp.symbols("r_v s", positive=True)
    g = (1 + rv ** 2) * rv * s
    el_rv = sp.simplify(sp.diff(sp.log(g), rv) * rv)
    el_s = sp.simplify(sp.diff(sp.log(g), s) * s)
    assert sp.simplify(el_rv - (1 + 3 * rv ** 2) / (1 + rv ** 2)) == 0
    assert sp.simplify(el_s - 1) == 0

    # Exact 3D isotropic non-Alfvenic counterexample to Theorem 2B standalone-law interpretation:
    # For isotropic unit vector b_hat on S^2 independent of dv, <b_hat_i b_hat_j> = (1/3) delta_ij.
    th, ph = sp.symbols("theta phi", real=True)
    bhat = sp.Matrix([sp.sin(th) * sp.cos(ph), sp.sin(th) * sp.sin(ph), sp.cos(th)])
    dv_vec = sp.Matrix([rv, 0, 0])  # without loss of generality align x along dv, |db|=1
    dv_dot_b = (dv_vec.T * bhat)[0]
    Y_res_s = dv_dot_b * (rv ** 2 - 1) * bhat
    Y_nc_s = (rv ** 2 + 1) * (dv_vec - dv_dot_b * bhat)
    Y_tot_s = Y_res_s + Y_nc_s
    avg_S2 = lambda expr: sp.simplify(sp.integrate(sp.integrate(expr * sp.sin(th), (th, 0, sp.pi)), (ph, 0, 2 * sp.pi)) / (4 * sp.pi))
    Y_tot_avg = avg_S2(Y_tot_s[0])
    Y_res_avg = avg_S2(Y_res_s[0])
    Y_nc_avg = avg_S2(Y_nc_s[0])
    ratio_nc_tot = sp.simplify(Y_nc_avg / Y_tot_avg)
    ratio_res_tot = sp.simplify(Y_res_avg / Y_tot_avg)
    assert sp.simplify(ratio_nc_tot - 2 * (1 + rv ** 2) / (1 + 3 * rv ** 2)) == 0
    assert sp.simplify(ratio_res_tot - (rv ** 2 - 1) / (1 + 3 * rv ** 2)) == 0

    # Numerical check at r_v = 0.2 (strongly magnetically dominated, sigma_r = -0.923)
    rng_iso = np.random.default_rng(42)
    N_iso = 200000
    u = rng_iso.normal(size=(N_iso, 3))
    u /= np.linalg.norm(u, axis=1, keepdims=True)
    rv_num = 0.2
    dv_num = np.tile([rv_num, 0.0, 0.0], (N_iso, 1))
    dvb = np.sum(dv_num * u, axis=1)
    Yr_x = dvb * (rv_num ** 2 - 1.0) * u[:, 0]
    Yn_x = (rv_num ** 2 + 1.0) * (dv_num[:, 0] - dvb * u[:, 0])
    Yt_x = Yr_x + Yn_x
    num_ratio_nc = float(np.mean(Yn_x) / np.mean(Yt_x))
    exact_ratio_nc = float(2.0 * (1.0 + rv_num ** 2) / (1.0 + 3.0 * rv_num ** 2))
    iso_counterexample = dict(
        symbolic_Y_nc_over_Y_tot=str(ratio_nc_tot),
        symbolic_Y_res_over_Y_tot=str(ratio_res_tot),
        limit_rv_to_0_Y_nc_over_Y_tot=2.0,
        limit_rv_to_inf_Y_nc_over_Y_tot=float(2.0 / 3.0),
        mc_check_rv_0p2=dict(exact_Y_nc_over_Y_tot=exact_ratio_nc, mc_Y_nc_over_Y_tot=num_ratio_nc, rel_err=abs(num_ratio_nc - exact_ratio_nc) / exact_ratio_nc),
    )

    # Exact 3D Switchback-Turbulence Superposition Covariance Identity (Theorem 2C):
    # Superpose an ideal one-way Alfvenic switchback (dv_S = sig * db_S) onto arbitrary 3D
    # ambient fluctuations (dv_t, db_t). Prove exact pointwise identity symbolically in SymPy
    # and verify on synthetic 3D independent (Case E1) and correlated-inward (Case E2) ensembles.
    sig = sp.Symbol("sigma", real=True)
    dbS = sp.Matrix(sp.symbols("dbSx dbSy dbSz", real=True))
    dvt = sp.Matrix(sp.symbols("dvtx dvty dvtz", real=True))
    dbt = sp.Matrix(sp.symbols("dbtx dbty dbtz", real=True))
    dvS = sig * dbS
    dzt_out = dvt + sig * dbt
    dzt_in = dvt - sig * dbt

    def _Ytot_sym(dv, db):
        return (dv.dot(dv) + db.dot(db)) * dv - 2 * (dv.dot(db)) * db

    dY_exact = _Ytot_sym(dvS + dvt, dbS + dbt) - _Ytot_sym(dvt, dbt)
    dY_formula = (
        2 * dbS.dot(dbS) * dzt_in
        + 2 * sig * (dbS.dot(dzt_out)) * dzt_in
        + sig * dzt_in.dot(dzt_in) * dbS
    )
    for sval in (+1, -1):
        diff_sym = sp.simplify((dY_exact - dY_formula).subs(sig, sval))
        assert all(diff_sym[k] == 0 for k in range(3))

    # Numerical 3D vector superposition benchmarks (N = 200,000 paired symmetric +/- edges):
    # Using exact antipodal +/- db_S pairs guarantees <db_S> = 0 and <dz_t^in> = 0 exactly.
    rng_s = np.random.default_rng(7907)
    N_half = 100000
    sig_val = -1.0
    # Ambient turbulent fluctuations with nonzero net ambient cascade flux (z_in correlated with |z_out|^2)
    dzt_out_0 = rng_s.normal(0.0, 1.0, size=(N_half, 3))
    dzt_in_0 = rng_s.normal(0.0, 0.25, size=(N_half, 3))
    dzt_in_0[:, 0] -= 0.08 * np.sum(dzt_out_0 ** 2, axis=1)
    dzt_in_0 -= np.mean(dzt_in_0, axis=0, keepdims=True)
    # Pair with identical ambient sample on leading (+db_S) and trailing (-db_S) edges
    dzt_out_p = np.vstack([dzt_out_0, dzt_out_0])
    dzt_in_p = np.vstack([dzt_in_0, dzt_in_0])
    dvt_p = 0.5 * (dzt_out_p + dzt_in_p)
    dbt_p = 0.5 * sig_val * (dzt_out_p - dzt_in_p)
    # Large switchback boundary jumps: +3.0 along x (lead) and -3.0 along x (trail)
    dbS_half = np.zeros((N_half, 3))
    dbS_half[:, 0] = 3.0 + rng_s.normal(0.0, 0.3, size=N_half)
    dbS_half[:, 1] = rng_s.normal(0.0, 0.5, size=N_half)
    dbS_p = np.vstack([dbS_half, -dbS_half])
    dvS_p = sig_val * dbS_p

    def _Y_decomp_np(dv, db):
        dv2 = np.sum(dv ** 2, axis=1)
        db2 = np.sum(db ** 2, axis=1)
        dvdb = np.sum(dv * db, axis=1)
        c = dvdb / (db2 + 1e-30)
        Yr = (c * (dv2 - db2))[:, None] * db
        Yn = (dv2 + db2)[:, None] * (dv - c[:, None] * db)
        return Yr + Yn, Yr, Yn

    Yt_amb, _, Yn_amb = _Y_decomp_np(dvt_p, dbt_p)
    Yt_sup, _, Yn_sup = _Y_decomp_np(dvS_p + dvt_p, dbS_p + dbt_p)
    dY_num = Yt_sup - Yt_amb
    t1 = 2.0 * np.sum(dbS_p ** 2, axis=1)[:, None] * dzt_in_p
    t2 = 2.0 * sig_val * np.sum(dbS_p * dzt_out_p, axis=1)[:, None] * dzt_in_p
    t3 = sig_val * np.sum(dzt_in_p ** 2, axis=1)[:, None] * dbS_p
    max_pt_err = float(np.max(np.abs(dY_num - (t1 + t2 + t3))))

    # Case E1 (statistically independent): exact cancellation of net dY_x, opposite-sign lead/trail, large |Y_nc| burst
    e1_net_dYx = float(np.mean(dY_num[:, 0]))
    e1_lead_dYx = float(np.mean(dY_num[:N_half, 0]))
    e1_trail_dYx = float(np.mean(dY_num[N_half:, 0]))
    e1_ync_rms_ratio = float(np.mean(np.linalg.norm(Yn_sup, axis=1)) / np.mean(np.linalg.norm(Yn_amb, axis=1)))

    # Case E2 (asymmetric inward-wave modulation: +40% |dz_t^in| on leading edge vs -40% on trailing edge)
    dzt_in_e2 = np.vstack([1.4 * dzt_in_0, 0.6 * dzt_in_0])
    dzt_in_e2 -= np.mean(dzt_in_e2, axis=0, keepdims=True)
    dvt_e2 = 0.5 * (dzt_out_p + dzt_in_e2)
    dbt_e2 = 0.5 * sig_val * (dzt_out_p - dzt_in_e2)
    Yt_amb2, _, _ = _Y_decomp_np(dvt_e2, dbt_e2)
    Yt_sup2, _, _ = _Y_decomp_np(dvS_p + dvt_e2, dbS_p + dbt_e2)
    dY2 = Yt_sup2 - Yt_amb2
    t1_2 = 2.0 * np.sum(dbS_p ** 2, axis=1)[:, None] * dzt_in_e2
    t2_2 = 2.0 * sig_val * np.sum(dbS_p * dzt_out_p, axis=1)[:, None] * dzt_in_e2
    t3_2 = sig_val * np.sum(dzt_in_e2 ** 2, axis=1)[:, None] * dbS_p
    e2_cov_err = float(np.max(np.abs(np.mean(dY2, axis=0) - np.mean(t1_2 + t2_2 + t3_2, axis=0))))

    # Asymptotic B -> infinity check of symmetric (+/- B) Y_noncol under independent ideal SB superposition:
    # Proves the O(B^2) term is purely 2*B^2*dz_t_perp^in (zero ensemble mean), so <Y_noncol> remains O(B^0) ~ 1x ambient!
    B_sym = sp.Symbol("B", positive=True)
    e_sym = sp.Matrix([1, 0, 0])
    dv_B = sp.Integer(-1) * B_sym * e_sym + dvt
    db_B = B_sym * e_sym + dbt
    Yn_B = (dv_B.dot(dv_B) + db_B.dot(db_B)) * (dv_B - (dv_B.dot(db_B) / db_B.dot(db_B)) * db_B)
    Yn_B_sym_x = sp.Rational(1, 2) * (Yn_B[0] + Yn_B[0].subs(B_sym, -B_sym))
    Yn_B_sym_y = sp.Rational(1, 2) * (Yn_B[1] + Yn_B[1].subs(B_sym, -B_sym))
    lead_x = sp.simplify(sp.series(Yn_B_sym_x, B_sym, sp.oo, 1).removeO())
    lead_y = sp.simplify(sp.series(Yn_B_sym_y, B_sym, sp.oo, 1).removeO())
    assert sp.Poly(lead_x, B_sym).degree() == 0  # purely O(B^0), no B^2 growth!
    assert sp.simplify(sp.Poly(lead_y, B_sym).coeff_monomial(B_sym ** 2) - 2 * (dvt[1] + dbt[1])) == 0  # 2*B^2*dz_in_y -> mean 0!

    def _avg_sym_B(Bval, axis):
        evec = np.zeros(3); evec[axis] = 1.0
        vals = []
        for sgn in (+1.0, -1.0):
            Yt_b, Yr_b, Yn_b = _Y_decomp_np(sig_val * sgn * Bval * evec + dvt_p[:N_half], sgn * Bval * evec + dbt_p[:N_half])
            vals.append((float(np.mean(Yt_b[:, 0])), float(np.mean(Yr_b[:, 0])), float(np.mean(Yn_b[:, 0]))))
        return dict(Y_tot=0.5*(vals[0][0]+vals[1][0]), Y_res=0.5*(vals[0][1]+vals[1][1]), Y_nc=0.5*(vals[0][2]+vals[1][2]))

    b0 = _avg_sym_B(0.0, 0)
    b3_x, b100_x = _avg_sym_B(3.0, 0), _avg_sym_B(100.0, 0)
    b3_y, b100_y = _avg_sym_B(3.0, 1), _avg_sym_B(100.0, 1)

    superposition_identity = dict(
        symbolic_pointwise_verified=True,
        max_pointwise_numerical_err=max_pt_err,
        case_E1_independent=dict(
            ambient_mean_Yt_x=float(np.mean(Yt_amb[:, 0])),
            net_delta_Yt_x=e1_net_dYx,
            lead_edge_delta_Yt_x=e1_lead_dYx,
            trail_edge_delta_Yt_x=e1_trail_dYx,
            pointwise_abs_Ync_surge_ratio=e1_ync_rms_ratio,
        ),
        case_E2_asymmetric_inward_edge=dict(
            net_delta_Yt_x=float(np.mean(dY2[:, 0])),
            term1_inward_advection_x=float(np.mean(t1_2[:, 0])),
            term2_cross_coupling_x=float(np.mean(t2_2[:, 0])),
            term3_inward_modulation_x=float(np.mean(t3_2[:, 0])),
            max_covariance_identity_err=e2_cov_err,
        ),
        large_B_asymptotic_Ync_independence_limit=dict(
            symbolic_OB2_coeff_parallel_e="0",
            symbolic_OB2_coeff_perp_e="2*(dv_perp + db_perp) = 2*dz_in_perp (zero ensemble mean)",
            ambient_B0=b0,
            B3_parallel_ell=b3_x,
            B100_parallel_ell=b100_x,
            B3_perp_ell=b3_y,
            B100_perp_ell=b100_y,
            Ync_ratio_B100_over_B0_parallel=float(b100_x["Y_nc"] / b0["Y_nc"]),
            Ync_ratio_B100_over_B0_perp=float(b100_y["Y_nc"] / b0["Y_nc"]),
        ),
    )

    amp = json.load(open(os.path.join(SCRIPT_DIR, "amplitude_control_results.json")))
    anatomy_elasticity = {
        "symbolic_g": str(g),
        "symbolic_elasticity_rv": str(el_rv),
        "symbolic_elasticity_s": str(el_s),
        "missions": {},
    }
    for m, lk in [("WIND", "WIND_tau600s"), ("SOLO", "SOLO_tau240s"), ("PSP_E1", "PSP_E1_tau60s")]:
        an = amp["missions"][m]["zc_0.25"]["db_40q"]["anatomy_with_ci"]
        rq, rb = float(an["matched_dv_over_db_QQ"]["point"]), float(an["matched_dv_over_db_BD"]["point"])
        sq, sb = float(an["matched_sin_vb_QQ"]["point"]), float(an["matched_sin_vb_BD"]["point"])
        gq = (1.0 + rq ** 2) * rq * sq
        gb = (1.0 + rb ** 2) * rb * sb
        el = (1.0 + 3.0 * rq ** 2) / (1.0 + rq ** 2)
        d_rv_pct = el * (rb - rq) / rq
        d_s_pct = (sb - sq) / sq
        let_rat = float(amp["let_amplitude_matched"][lk]["modes"]["20log_db_x_4th"]["matched_abs_ratio"]["point"])
        anatomy_elasticity["missions"][m] = dict(
            r_v_QQ=rq, r_v_BD=rb, elasticity_rv=float(el),
            linear_dln_g_from_rv=float(d_rv_pct),
            s_QQ=sq, s_BD=sb, linear_dln_g_from_s=float(d_s_pct),
            exact_ratio_gBD_over_gQQ=float(gb / gq),
            matched_LET_abs_ratio=let_rat,
        )

    trapz_fn = getattr(np, "trapezoid", np.trapz)
    bayes_factors = {}
    for key in ["40q_db_QQ_v3", "dimless_VA0_QQ_v3", "within_interval_kNN_v3"]:
        fe, se = float(meta[key]["fe_frac_excess"]), float(meta[key]["fe_se"])
        pts = {}
        for R in [1.25, 1.5, 2.0, 3.0]:
            f_alt = 1.0 - 1.0 / R
            pts[f"R_{R:.2f}x"] = float(norm.pdf(fe, 0.0, se) / norm.pdf(fe, f_alt, se))
        hns = {}
        for sig0 in [0.25, 0.50, 0.75]:
            grid = np.linspace(0.0, 6.0 * sig0, 20001)
            prior = 2.0 * norm.pdf(grid, 0.0, sig0)
            m1 = float(trapz_fn(norm.pdf(fe, grid, se) * prior, grid))
            m0 = float(norm.pdf(fe, 0.0, se))
            hns[f"HalfNormal_{sig0:.2f}"] = float(m0 / m1)
        bayes_factors[key] = dict(fe_frac_excess=fe, fe_se=se, BF01_point_alt=pts, BF01_halfnormal=hns)

    lomo_and_power = {}
    N_m = {"WIND": 61, "SOLO": 29, "PSP_E1": 39}
    for key in ["40q_db_QQ_v3", "40q_db_QQ_lp", "dimless_VA0_QQ_v3", "within_interval_kNN_v3"]:
        pm = meta[key]["per_mission"]
        se_all = float(meta[key]["fe_se"])
        lomo = {}
        for drop in ["WIND", "SOLO", "PSP_E1"]:
            kept = [m for m in ["WIND", "SOLO", "PSP_E1"] if m != drop]
            ests = np.array([pm[m]["frac_excess"] for m in kept], dtype=float)
            ses = np.array([pm[m]["se"] for m in kept], dtype=float)
            ws = 1.0 / (ses ** 2)
            fe = float(np.sum(ws * ests) / np.sum(ws))
            se = float(1.0 / np.sqrt(np.sum(ws)))
            lo, hi = fe - 1.96 * se, fe + 1.96 * se
            lomo[f"drop_{drop}"] = dict(
                n_intervals=int(sum(N_m[m] for m in kept)),
                fe_frac_excess=fe, fe_se=se, fe_ci95=[float(lo), float(hi)],
                upper95_R_BD=(float(1.0 / (1.0 - hi)) if hi < 1.0 else None),
                significant_95=bool(lo > 0.0 or hi < 0.0),
            )
        n_req = {
            f"R_{R:.2f}x": int(np.ceil(129.0 * (2.8016 * se_all / (1.0 - 1.0 / R)) ** 2))
            for R in [1.25, 1.50, 2.00]
        }
        lomo_and_power[key] = dict(leave_one_mission_out=lomo, n_req_80pct_power_alpha05=n_req)

    return dict(
        cubic_elasticity_anatomy=anatomy_elasticity,
        theorem2b_isotropic_nonalfvenic_counterexample=iso_counterexample,
        switchback_turbulence_superposition_identity=superposition_identity,
        meta_N129_bayes_factors=bayes_factors,
        meta_N129_lomo_and_power_forecast=lomo_and_power,
    )


def run_219_interval_and_wind_selection_audit(seed=42):
    """
    219-interval radial scaling power laws (13.3 R_sun to 1.0 au), interval-level partial
    Spearman correlations of (eps_cyl, eps_res, eps_noncol) with <z> controlling for
    (r_au, VA0, V0, sin^2(theta_vB)) with and without turbulent fluctuation energy dE,
    and 15-cut Wind 42-SB selection-sensitivity audit (Bourouaine 2026 check).
    """
    R_AU_KM = 1.495978707e8
    dw = pd.read_csv(os.path.join(SCRIPT_DIR, "wind_intervals_summary.csv"))
    dp = pd.read_csv(os.path.join(SCRIPT_DIR, "psp_solo_intervals_summary.csv"))
    dw_std = pd.DataFrame({
        "mission": "WIND", "r_au": 1.0, "V0": dw["V0"], "VA0": dw["VA0"], "MA": dw["V0"] / dw["VA0"],
        "sc": dw["sc"].abs(), "sr": dw["sr"], "z_mean": dw["z_mean"], "z_frac_025": dw["z_frac_025"],
        "frac_loc_rev": dw["frac_loc_rev"],
        "sin2": dw["sin2_th_vB_mean"], "eps_tot": dw["eps_cyl_e_rinf"], "eps_res": dw["eps_col_rinf"],
        "eps_nc": dw["eps_orth_rinf"], "H_exp": dw["H_exp_proxy"],
        "dE_proxy": dw["H_exp_proxy"] * (R_AU_KM / np.maximum(dw["V0"], 1.0)),
    })
    dp_std = pd.DataFrame({
        "mission": dp["mission"], "r_au": dp["r_au"], "V0": dp["V0"], "VA0": dp["VA0"], "MA": dp["MA"],
        "sc": dp["sc_rect"].abs(), "sr": dp["sr"], "z_mean": dp["z_mean"], "z_frac_025": dp["z_frac_025"],
        "frac_loc_rev": dp["frac_loc_rev"],
        "sin2": dp["sin2_th_vB"], "eps_tot": dp["eps_cyl_e_rinf"], "eps_res": dp["eps_col_rinf"],
        "eps_nc": dp["eps_orth_rinf"], "H_exp": dp["H_exp"],
        "dE_proxy": dp["H_exp"] * (dp["r_au"] * R_AU_KM / np.maximum(dp["V0"], 1.0)),
    })
    dall = pd.concat([dp_std, dw_std], ignore_index=True)
    rng = np.random.default_rng(seed)

    radial_scaling = {}
    for col, key in [("eps_nc", "eps_noncol_pos"), ("eps_tot", "abs_eps_cyl"), ("H_exp", "H_exp_pos")]:
        if col == "eps_tot":
            sub = dall[dall[col].abs() > 0]
            y = np.log10(sub[col].abs().values)
        else:
            sub = dall[dall[col] > 0]
            y = np.log10(sub[col].values)
        x = np.log10(sub["r_au"].values)
        slope, intercept = np.polyfit(x, y, 1)
        r2 = float(1.0 - np.sum((y - (slope * x + intercept)) ** 2) / np.sum((y - y.mean()) ** 2))
        bs = [float(np.polyfit(x[idx], y[idx], 1)[0]) for idx in rng.integers(0, len(x), size=(2000, len(x)))]
        radial_scaling[key] = dict(
            n=int(len(x)), slope=float(slope),
            ci95=[float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))],
            intercept_1au_log10=float(intercept), r2=r2,
        )

    def partial_sr(df, xcol, ycol, zcols):
        d = df[[xcol, ycol] + zcols].dropna()
        rk = d.rank(method="average").values
        X, Y = rk[:, 0], rk[:, 1]
        Z = np.column_stack([np.ones(len(d)), rk[:, 2:]])
        rx = X - Z @ np.linalg.lstsq(Z, X, rcond=None)[0]
        ry = Y - Z @ np.linalg.lstsq(Z, Y, rcond=None)[0]
        r, p = spearmanr(rx, ry)
        return [float(r), float(p)]

    partial_corrs = {}
    groups = [
        ("ALL_219", dall, ["r_au", "VA0", "V0", "sin2"]),
        ("SUPER_MA_159", dall[dall["MA"] >= 1.8], ["r_au", "VA0", "V0", "sin2"]),
        ("WIND_61", dall[dall["mission"] == "WIND"], ["VA0", "V0", "sin2"]),
        ("SOLO_29", dall[dall["mission"] == "SOLO_2022"], ["r_au", "VA0", "V0", "sin2"]),
        ("PSP_E1_39", dall[dall["mission"] == "PSP_E1_SPC"], ["r_au", "VA0", "V0", "sin2"]),
        ("PSP_PERI_90", dall[dall["mission"].str.startswith("PSP_E") & (dall["mission"] != "PSP_E1_SPC")], ["r_au", "VA0", "V0", "sin2"]),
    ]
    for gname, sub, base_ctrls in groups:
        gd = {"n": int(len(sub))}
        for ec in ["eps_tot", "eps_res", "eps_nc"]:
            rr, rp = spearmanr(sub["z_mean"], sub[ec])
            gd[ec] = dict(
                raw=[float(rr), float(rp)],
                partial_no_dE=partial_sr(sub, "z_mean", ec, base_ctrls),
                partial_with_dE=partial_sr(sub, "z_mean", ec, base_ctrls + ["dE_proxy"]),
                frac_loc_rev_partial_with_dE=partial_sr(sub, "frac_loc_rev", ec, base_ctrls + ["dE_proxy"]),
            )
        partial_corrs[gname] = gd

    # 10,000-permutation non-parametric p-values for ALL_219 energy-controlled partial correlations
    rng_perm = np.random.default_rng(seed + 1)
    perm_all219 = {}
    for xcol in ["z_mean", "frac_loc_rev"]:
        for ec in ["eps_tot", "eps_nc"]:
            d_p = dall[[xcol, ec, "r_au", "VA0", "V0", "sin2", "dE_proxy"]].dropna()
            rk = d_p.rank(method="average").values
            Z = np.column_stack([np.ones(len(d_p)), rk[:, 2:]])
            rx = rk[:, 0] - Z @ np.linalg.lstsq(Z, rk[:, 0], rcond=None)[0]
            ry = rk[:, 1] - Z @ np.linalg.lstsq(Z, rk[:, 1], rcond=None)[0]
            rx = (rx - rx.mean()) / np.linalg.norm(rx)
            ry = (ry - ry.mean()) / np.linalg.norm(ry)
            r_obs = float(rx @ ry)
            cnt = 0
            for _ in range(10000):
                if abs(float(rx @ rng_perm.permutation(ry))) >= abs(r_obs):
                    cnt += 1
            perm_all219[f"{xcol}_vs_{ec}"] = dict(r_partial_lin=r_obs, perm_p_10k=float((cnt + 1) / 10001.0))
    partial_corrs["ALL_219_perm10k_with_dE"] = perm_all219

    dw["year"] = dw["date"].astype(str).str[:4]
    sb = dw[dw["cls"] == "SB"].copy()
    cuts = [
        ("ALL_SB", sb),
        ("Year_2017", sb[sb["year"] == "2017"]),
        ("Year_2018", sb[sb["year"] == "2018"]),
        ("Year_2019", sb[sb["year"] == "2019"]),
        ("Cn_CB_CV_lt_0p10", sb[(sb["Cn"] < 0.10) & (sb["CB"] < 0.10) & (sb["CV"] < 0.10)]),
        ("Cn_CB_CV_lt_0p08", sb[(sb["Cn"] < 0.08) & (sb["CB"] < 0.08) & (sb["CV"] < 0.08)]),
        ("abs_sc_ge_0p70", sb[sb["sc"].abs() >= 0.70]),
        ("abs_sc_ge_0p80", sb[sb["sc"].abs() >= 0.80]),
        ("sr_le_m0p45", sb[sb["sr"] <= -0.45]),
        ("sr_gt_m0p45", sb[sb["sr"] > -0.45]),
        ("dphi_max_ge_60deg", sb[sb["dphi_max"] >= 60.0]),
        ("dphi_max_ge_90deg", sb[sb["dphi_max"] >= 90.0]),
        ("z_frac_025_ge_0p10", sb[sb["z_frac_025"] >= 0.10]),
        ("skew_b_pos_steep_lead", sb[sb["skew_b"] > 0]),
        ("skew_b_neg_steep_trail", sb[sb["skew_b"] < 0]),
    ]
    wind_sel = {}
    for cname, sub in cuts:
        n = int(len(sub))
        vb = sub["eps_cyl_l_r0p2"].values
        vt = sub["eps_cyl_e_rinf"].values
        vnc = sub["eps_orth_rinf"].values
        bs = np.mean(rng.choice(vb, size=(2000, n), replace=True), axis=1)
        wind_sel[cname] = dict(
            n=n,
            eps_cyl_l_r0p2_mean=float(np.mean(vb)),
            eps_cyl_l_r0p2_ci95=[float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))],
            eps_cyl_l_r0p2_median=float(np.median(vb)),
            eps_cyl_l_r0p2_frac_neg=float(np.mean(vb < 0)),
            eps_cyl_e_rinf_mean=float(np.mean(vt)),
            eps_noncol_rinf_mean=float(np.mean(vnc)),
        )

    return dict(
        radial_power_law_N219=radial_scaling,
        interval_partial_correlations_N219=partial_corrs,
        wind_42_SB_selection_sensitivity=wind_sel,
    )


def main():
    if "--download" in sys.argv:
        download_psp_e1_archives()
    meta = run_cross_mission_meta()
    synth = run_synthetic_injection_benchmark()
    an_bf = run_cubic_elasticity_and_bayes_audit(meta)
    int219 = run_219_interval_and_wind_selection_audit()
    h1s_pair = run_hernandez_1s_scaling_audit()
    out_path = os.path.join(SCRIPT_DIR, "meta_and_power_results.json")
    out = dict(
        cross_mission_meta_N129=meta,
        synthetic_injection_benchmark=synth,
        cubic_elasticity_anatomy=an_bf["cubic_elasticity_anatomy"],
        theorem2b_isotropic_nonalfvenic_counterexample=an_bf["theorem2b_isotropic_nonalfvenic_counterexample"],
        switchback_turbulence_superposition_identity=an_bf["switchback_turbulence_superposition_identity"],
        meta_N129_bayes_factors=an_bf["meta_N129_bayes_factors"],
        meta_N129_lomo_and_power_forecast=an_bf["meta_N129_lomo_and_power_forecast"],
        radial_power_law_N219=int219["radial_power_law_N219"],
        interval_partial_correlations_N219=int219["interval_partial_correlations_N219"],
        wind_42_SB_selection_sensitivity=int219["wind_42_SB_selection_sensitivity"],
    )
    h1s, bnd1s = None, None
    if h1s_pair is not None:
        h1s, full_1s = h1s_pair
        bnd1s = run_psp_1s_boundary_layer_audit(full_1s)
        out["hernandez_1s_parker_scaling_audit"] = h1s
        out["psp_1s_boundary_layer_audit"] = bnd1s
    elif os.path.exists(out_path):
        prev = json.load(open(out_path))
        for k in ["hernandez_1s_parker_scaling_audit", "psp_1s_boundary_layer_audit"]:
            if k in prev:
                out[k] = prev[k]
        print("Note: PSP E1 1-s CDFs not cached; preserved existing 1-s audit entries (pass --download to regenerate).", flush=True)

    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)

    print("=== 1. CROSS-MISSION (N=129) META-ANALYSIS ===")
    for k, v in meta.items():
        print(f"  {k:24s}: fe={v['fe_frac_excess']*100:+6.1f}% [{v['fe_ci95'][0]*100:+6.1f}%, {v['fe_ci95'][1]*100:+6.1f}%] "
              f"| Q={v['cochran_Q']:.2f} I2={v['I2']*100:4.1f}% | max_R_BD={v['upper95_R_BD']:.2f}x | MDE_80%={v['mde_80pct_frac_excess']*100:.1f}%")

    print("\n=== 2. SYNTHETIC INJECTION VALIDATION (BD/QQ median |db| = %.2fx) ===" % synth["median_db_ratio_BD_over_QQ"])
    for cname, cv in synth["cases"].items():
        print(f"  {cname} (raw BD share = {cv['raw_bd_share']*100:.1f}% from 12.0% of pairs):")
        for sk, sv in cv["schemes"].items():
            print(f"    {sk:10s}: db3_rat={sv['within_bin_db3_ratio']:.3f} | rec_R_lp={sv['recovered_R_lp']:.3f}x | rec_R_v3={sv['recovered_R_v3']:.3f}x | pred_sh_v3={sv['pred_bd_share_v3_obsden']*100:.1f}%")

    print("\n=== 3. CUBIC-ELASTICITY ANATOMY & BAYES FACTORS (N=129) ===")
    for m, mv in an_bf["cubic_elasticity_anatomy"]["missions"].items():
        print(f"  {m:6s}: el={mv['elasticity_rv']:.2f}, dln_g_rv={mv['linear_dln_g_from_rv']*100:+.1f}%, dln_g_s={mv['linear_dln_g_from_s']*100:+.1f}%, exact g_BD/g_QQ={mv['exact_ratio_gBD_over_gQQ']:.3f}x vs LET={mv['matched_LET_abs_ratio']:.2f}x")
    for k, bv in an_bf["meta_N129_bayes_factors"].items():
        print(f"  BF01[{k:22s}]: { {p: round(v,2) for p,v in bv['BF01_point_alt'].items()} } | HN: { {p: round(v,2) for p,v in bv['BF01_halfnormal'].items()} }")

    print("\n=== 4. 219-INTERVAL RADIAL SCALING & PARTIAL CORRELATIONS ===")
    for k, rv in int219["radial_power_law_N219"].items():
        print(f"  {k:16s} (N={rv['n']:3d}): slope={rv['slope']:+.2f} [{rv['ci95'][0]:+.2f}, {rv['ci95'][1]:+.2f}] R2={rv['r2']:.3f}")
    for g, gv in int219["interval_partial_correlations_N219"].items():
        if g == "ALL_219_perm10k_with_dE":
            print("  ALL_219 10k-perm with dE:", {k: (round(v["r_partial_lin"], 3), round(v["perm_p_10k"], 3)) for k, v in gv.items()})
            continue
        e_nc = gv["eps_nc"]; e_t = gv["eps_tot"]
        print(f"  {g:13s} (N={gv['n']:3d}): eps_tot no_dE={e_t['partial_no_dE'][0]:+.3f}(p={e_t['partial_no_dE'][1]:.2g}) +dE={e_t['partial_with_dE'][0]:+.3f}(p={e_t['partial_with_dE'][1]:.2g}) rev={e_t['frac_loc_rev_partial_with_dE'][0]:+.3f} "
              f"| eps_nc no_dE={e_nc['partial_no_dE'][0]:+.3f}(p={e_nc['partial_no_dE'][1]:.2g}) +dE={e_nc['partial_with_dE'][0]:+.3f}(p={e_nc['partial_with_dE'][1]:.2g}) rev={e_nc['frac_loc_rev_partial_with_dE'][0]:+.3f}")
    print("\n=== 4b. SWITCHBACK-TURBULENCE SUPERPOSITION COVARIANCE IDENTITY ===")
    sp_id = an_bf["switchback_turbulence_superposition_identity"]
    print("  max pointwise err:", sp_id["max_pointwise_numerical_err"])
    print("  Case E1 (independent):", sp_id["case_E1_independent"])
    print("  Case E2 (asym inward):", sp_id["case_E2_asymmetric_inward_edge"])

    print("\n=== 5. WIND 42-SB SELECTION SENSITIVITY (BOUROUAINE 2026) ===")
    for ck, cv in int219["wind_42_SB_selection_sensitivity"].items():
        print(f"  {ck:24s} (N={cv['n']:2d}): cyl_l_r02={cv['eps_cyl_l_r0p2_mean']:+7.0f} [{cv['eps_cyl_l_r0p2_ci95'][0]:+7.0f}, {cv['eps_cyl_l_r0p2_ci95'][1]:+7.0f}] f<0={cv['eps_cyl_l_r0p2_frac_neg']*100:4.1f}% | cyl_rinf={cv['eps_cyl_e_rinf_mean']:+6.0f}")

    if h1s is not None:
        print("\n=== 6. 1-s PARKER-SPIRAL LINEAR-SCALING-VALIDATED PSP E1 AUDIT ===")
        for k, v in h1s.items():
            print(f"  {k:28s}: N_pos={v['n_pos']:3d} N_val={v['n_val_pos']:2d} | all_pos={v['r_all_pos_zparker'][0]:+.3f}->{v['r_all_pos_zparker_corr'][0]:+.3f} | val_pos={v['r_val_pos_zparker'][0]:+.3f}(p={v['r_val_pos_zparker'][1]:.2g}) | val_abs={v['r_val_abs_zparker'][0]:+.3f}")
    if bnd1s is not None:
        print("\n=== 7. 1-s PSP E1 BOUNDARY-LAYER LAG SWEEP (tau = 2-30 s, N=%d) ===" % bnd1s["n_intervals"])
        for tk, lv in bnd1s["by_lag"].items():
            print(f"  tau={int(tk):2d}s: tot={lv['bd_eps_cyl']['point']:+9.0f} {np.round(lv['bd_eps_cyl']['ci95'],0).tolist()} "
                  f"| ex_v3={lv['ex_nc_v3']['point']:+9.0f} {np.round(lv['ex_nc_v3']['ci95'],0).tolist()} "
                  f"| |dz_in|/|db| BD={lv['matched_zin_over_db_BD']:.3f} QQ={lv['matched_zin_over_db_QQ']:.3f} diff={lv['matched_zin_over_db_diff']['point']:+.3f} {np.round(lv['matched_zin_over_db_diff']['ci95'],3).tolist()}")
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
