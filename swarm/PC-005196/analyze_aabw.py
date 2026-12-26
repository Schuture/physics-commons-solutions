#!/usr/bin/env python3
"""Offline reproducible analysis & figure generation for PC-005196:
Forcing thresholds, collapse floor, and hysteresis of the Antarctic Bottom Water
(AABW) abyssal overturning cell in the UKESM1.2 TerraFIRMA overshoot ensemble
(+ SOFIA EC-Earth3 and CanESM5-1 cross-checks).

Reproduce (1 core, offline, ~15 s):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    python3 submission/PC-005196/analyze_aabw.py
"""
import argparse
import json
import os
import numpy as np
from scipy.optimize import curve_fit
from scipy.stats import pearsonr, spearmanr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


# ---------------------------------------------------------------------------
# UNESCO 1980 (Fofonoff & Millard 1983) seawater equation of state
# ---------------------------------------------------------------------------
def sigma0_eos80(T, S):
    """Surface-referenced potential density anomaly sigma_0 [kg m^-3] at p=0."""
    rw = (999.842594 + 6.793952e-2 * T - 9.095290e-3 * T**2
          + 1.001685e-4 * T**3 - 1.120083e-6 * T**4 + 6.536332e-9 * T**5)
    A = (8.24493e-1 - 4.0899e-3 * T + 7.6438e-5 * T**2
         - 8.2467e-7 * T**3 + 5.3875e-9 * T**4)
    B = -5.72466e-3 + 1.0227e-4 * T - 1.6546e-6 * T**2
    C = 4.8314e-4
    return (rw + A * S + B * (S**1.5) + C * (S**2)) - 1000.0


def sigma_p_eos80(T, S, p_dbar):
    """UNESCO 1980 in-situ density anomaly [kg m^-3] at pressure p_dbar (potential T)."""
    rho0 = sigma0_eos80(T, S) + 1000.0
    p = p_dbar / 10.0  # bar
    # Secant bulk modulus K(S, T, p) [bar] (Fofonoff & Millard 1983)
    kw = (19652.21 + 148.4206 * T - 2.327105 * T**2
          + 1.360477e-2 * T**3 - 5.155288e-5 * T**4)
    k0 = (kw
          + (54.6746 - 0.603459 * T + 1.09987e-2 * T**2 - 6.1670e-5 * T**3) * S
          + (7.944e-2 + 1.6483e-2 * T - 5.3009e-4 * T**2) * (S**1.5))
    aw = 3.239908 + 1.43713e-3 * T + 1.16092e-4 * T**2 - 5.77905e-7 * T**3
    bw = 8.50935e-5 - 6.12293e-6 * T + 5.2787e-8 * T**2
    A1 = (aw + (2.2838e-3 - 1.0981e-5 * T - 1.6078e-6 * T**2) * S
          + 1.91075e-4 * (S**1.5))
    B1 = bw + (-9.9348e-7 + 2.0816e-8 * T + 9.1697e-10 * T**2) * S
    K = k0 + A1 * p + B1 * (p**2)
    return (rho0 / (1.0 - p / K)) - 1000.0


def verify_eos80():
    # Exact Fofonoff & Millard (1983), UNESCO Tech. Papers Mar. Sci. 44 check values
    assert abs(sigma0_eos80(5.0, 35.0) - 27.67547) < 1e-5
    assert abs(sigma0_eos80(0.0, 35.0) - 28.10633) < 1e-5
    assert abs(sigma0_eos80(25.0, 35.0) - 23.34306) < 1e-5
    assert abs(sigma_p_eos80(5.0, 35.0, 10000.0) - 69.48914) < 1e-5
    assert abs(sigma_p_eos80(25.0, 35.0, 10000.0) - 62.53817) < 1e-5


def block_bootstrap_mean_ci(x, L=20, B=4000, seed=5196):
    """Circular moving-block bootstrap (exact equal observation weights 1/n)."""
    x = np.asarray(x, dtype=np.float64)
    x = x[np.isfinite(x)]
    n = len(x)
    if n < 3:
        return float(np.mean(x)) if n else np.nan, np.nan, np.nan
    Lb = min(L, max(1, n // 2))
    rng = np.random.default_rng(seed)
    n_blk = int(np.ceil(n / Lb))
    means = np.empty(B)
    offsets = np.arange(Lb)
    for b in range(B):
        starts = rng.integers(0, n, size=n_blk)
        idx = (starts[:, None] + offsets[None, :]).ravel()[:n] % n
        means[b] = np.mean(x[idx])
    return float(np.mean(x)), float(np.percentile(means, 2.5)), float(np.percentile(means, 97.5))


def block_bootstrap_diff_ci(x, y, L=20, B=4000, seed=5197):
    """Circular moving-block bootstrap for mean(x) - mean(y)."""
    x = np.asarray(x, dtype=np.float64); x = x[np.isfinite(x)]
    y = np.asarray(y, dtype=np.float64); y = y[np.isfinite(y)]
    nx, ny = len(x), len(y)
    Lx = min(L, max(1, nx // 2))
    Ly = min(L, max(1, ny // 2))
    nbx = int(np.ceil(nx / Lx))
    nby = int(np.ceil(ny / Ly))
    rng = np.random.default_rng(seed + 200)
    diffs = np.empty(B)
    ox, oy = np.arange(Lx), np.arange(Ly)
    for b in range(B):
        ix = (rng.integers(0, nx, size=nbx)[:, None] + ox[None, :]).ravel()[:nx] % nx
        iy = (rng.integers(0, ny, size=nby)[:, None] + oy[None, :]).ravel()[:ny] % ny
        diffs[b] = np.mean(x[ix]) - np.mean(y[iy])
    return float(np.mean(x) - np.mean(y)), float(np.percentile(diffs, 2.5)), float(np.percentile(diffs, 97.5))


def rolling_mean(x, w):
    if w <= 1 or len(x) < w:
        return x.copy()
    out = np.full_like(x, np.nan, dtype=np.float64)
    half = w // 2
    for i in range(len(x)):
        lo = max(0, i - half)
        hi = min(len(x), i + w - half)
        vals = x[lo:hi]
        if np.any(np.isfinite(vals)):
            out[i] = np.nanmean(vals)
    return out


def peak_xcorr_lag(x, y, max_lag=65, smooth=5):
    xs = rolling_mean(x, smooth)
    ys = rolling_mean(y, smooth)
    ok = np.isfinite(xs) & np.isfinite(ys)
    xs, ys = xs[ok], ys[ok]
    best = (-2.0, 0)
    for lag in range(0, min(max_lag + 1, len(xs) - 10)):
        a = xs[:len(xs) - lag] if lag > 0 else xs
        b = ys[lag:]
        r = float(np.corrcoef(a, b)[0, 1])
        if r > best[0]:
            best = (r, lag)
    return best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default="submission/PC-005196/data")
    ap.add_argument("--out-dir", default="submission/PC-005196")
    args = ap.parse_args()

    verify_eos80()
    s1_dir = os.path.join(args.data_dir, "stage1")
    s2_dir = os.path.join(args.data_dir, "stage2")
    fig_dir = os.path.join(args.out_dir, "figures")
    os.makedirs(fig_dir, exist_ok=True)

    # Load all Stage 1 runs
    s1_exps = [
        "esm-piControl", "esm-hist", "esm-up2p0",
        "esm-up2p0-gwl2p0", "esm-up2p0-gwl3p0", "esm-up2p0-gwl4p0",
        "esm-up2p0-gwl5p0", "esm-up2p0-gwl6p0",
        "esm-up2p0-gwl2p0-50y-dn1p0", "esm-up2p0-gwl2p0-50y-dn2p0",
        "esm-up2p0-gwl3p0-50y-dn2p0",
        "esm-up2p0-gwl4p0-50y-dn1p0", "esm-up2p0-gwl4p0-50y-dn2p0",
        "esm-up2p0-gwl4p0-50y-dn2p0-gwl2p0",
    ]
    s2_exps = [e for e in s1_exps if os.path.exists(os.path.join(s2_dir, f"{e}_r1i1p1f1.npz"))]
    s1 = {e: np.load(os.path.join(s1_dir, f"{e}_r1i1p1f1.npz")) for e in s1_exps}
    s2 = {e: np.load(os.path.join(s2_dir, f"{e}_r1i1p1f1.npz")) for e in s2_exps}

    pic1, pic2 = s1["esm-piControl"], s2["esm-piControl"]
    T0 = float(np.mean(pic1["tas_tas_glo"]))
    OFFSET_EFF = 1.55  # Naughten et al. (2026) fresh-bias adjustment [C]

    # 1. piControl summary & drifts
    pic_stats = {}
    y_pic = pic1["msftyz_years"]
    pic_keys = [
        "glo_aabw_80_60_z1000", "glo_aabw_80_60_z1500", "glo_aabw_80_60_z2000",
        "glo_aabw_60_40_z2000", "glo_aabw_50_30_z2000", "glo_aabw_50_30_z2500",
        "glo_aabw_30S_z2000", "glo_aabw_32S_z2500", "glo_aabw_40S_z2500",
        "glo_aabw_30_0_z2500", "glo_aabw_30_0_z3000", "glo_aabw_30S_z2000_jja",
        "glo_aabw_80_60_z1500_jja", "atl_aabw_30S_z2500", "ip_aabw_30S_z2500",
        "amoc_26p5N_z500", "glo_deacon_65_40_up",
    ]
    for k in pic_keys:
        v = pic1[f"msftyz_{k}"]
        ok = np.isfinite(v)
        sl = float(np.polyfit(y_pic[ok], v[ok], 1)[0] * 100.0)
        b100 = [float(np.nanmean(v[i:i+100])) for i in range(0, len(v), 100)]
        pic_stats[k] = {
            "mean": float(np.nanmean(v)), "sd": float(np.nanstd(v)),
            "min": float(np.nanmin(v)), "max": float(np.nanmax(v)),
            "trend_per_cen": sl,
            "block100_min": min(b100), "block100_max": max(b100),
        }
    pic_stats["tas_glo"] = {
        "mean": T0, "sd": float(np.std(pic1["tas_tas_glo"])),
        "trend_per_cen": float(np.polyfit(pic1["tas_years"], pic1["tas_tas_glo"], 1)[0] * 100.0),
    }
    pic_stats["thetaoga"] = {
        "mean": float(np.mean(pic1["thetaoga_val"])),
        "trend_per_cen": float(np.polyfit(pic1["thetaoga_years"], pic1["thetaoga_val"], 1)[0] * 100.0),
    }
    pic_stats["soga"] = {
        "mean": float(np.mean(pic1["soga_val"])),
        "trend_per_cen": float(np.polyfit(pic1["soga_years"], pic1["soga_val"], 1)[0] * 100.0),
    }
    for k in ["friver_aa60", "fsitherm_aa60", "fsitherm_aa60_neg", "tob_ross_cavity", "sob_ross_cavity",
              "tob_fris_cavity", "sob_fris_cavity", "tob_ross_shelf", "sob_ross_shelf",
              "tob_fris_shelf", "sob_fris_shelf", "tob_abyss_so", "sob_abyss_so",
              "tob_abyss_aabw", "sob_abyss_aabw", "bolus_bolus_30S_z2000", "bolus_bolus_50_30_z2000"]:
        pic_stats[k] = {"mean": float(np.nanmean(pic2[k])), "sd": float(np.nanstd(pic2[k]))}
    pic_rs_s0 = sigma0_eos80(pic2["tob_ross_shelf"], pic2["sob_ross_shelf"])
    pic_ab_s0 = sigma0_eos80(pic2["tob_abyss_so"], pic2["sob_abyss_so"])
    pic_rs_s2 = sigma_p_eos80(pic2["tob_ross_shelf"], pic2["sob_ross_shelf"], 2000.0)
    pic_ab_s2 = sigma_p_eos80(pic2["tob_abyss_so"], pic2["sob_abyss_so"], 2000.0)
    pic_stats["ds0_ross_shelf_minus_abyss"] = {"mean": float(np.nanmean(pic_rs_s0 - pic_ab_s0)), "sd": float(np.nanstd(pic_rs_s0 - pic_ab_s0))}
    pic_stats["ds2_ross_shelf_minus_abyss"] = {"mean": float(np.nanmean(pic_rs_s2 - pic_ab_s2)), "sd": float(np.nanstd(pic_rs_s2 - pic_ab_s2))}

    # Helper to build aligned dict for any Stage 1+2 experiment
    def get_joined(exp):
        d1 = s1[exp]
        d = {
            "y": d1["msftyz_years"],
            "dT": d1["tas_tas_glo"] - T0,
            "a80": d1["msftyz_glo_aabw_80_60_z1500"],
            "a80_jja": d1["msftyz_glo_aabw_80_60_z1500_jja"],
            "a60": d1["msftyz_glo_aabw_60_40_z2000"],
            "a50": d1["msftyz_glo_aabw_50_30_z2000"],
            "a30": d1["msftyz_glo_aabw_30S_z2000"],
            "a30_jja": d1["msftyz_glo_aabw_30S_z2000_jja"],
            "a32_z25": d1["msftyz_glo_aabw_32S_z2500"],
            "a30_0_z3": d1["msftyz_glo_aabw_30_0_z3000"],
            "atl": d1["msftyz_atl_aabw_30S_z2500"],
            "ip": d1["msftyz_ip_aabw_30S_z2500"],
            "amoc": d1["msftyz_amoc_26p5N_z500"],
            "deac": d1["msftyz_glo_deacon_65_40_up"],
            "soga": d1["soga_val"],
            "thetaoga": d1["thetaoga_val"],
        }
        if exp in s2:
            d2 = s2[exp]
            yy = np.intersect1d(np.intersect1d(d["y"], d2["tob_years"]),
                                np.intersect1d(d2["friver_years"], d2["fsitherm_years"]))
            i1 = np.searchsorted(d["y"], yy)
            it = np.searchsorted(d2["tob_years"], yy)
            ifr = np.searchsorted(d2["friver_years"], yy)
            ifs = np.searchsorted(d2["fsitherm_years"], yy)
            out = {k: v[i1] for k, v in d.items()}
            out["friv"] = d2["friver_aa60"][ifr]
            out["friv_ross"] = d2["friver_ross_shelf"][ifr]
            out["friv_fris"] = d2["friver_fris_shelf"][ifr]
            out["fsi_net"] = d2["fsitherm_aa60"][ifs]
            out["brine"] = d2["fsitherm_aa60_neg"][ifs]
            for nm in ["ross_cavity", "fris_cavity", "ross_shelf", "fris_shelf", "abyss_so", "abyss_aabw"]:
                out[f"T_{nm}"] = d2[f"tob_{nm}"][it]
                out[f"S_{nm}"] = d2[f"sob_{nm}"][it]
                out[f"s0_{nm}"] = sigma0_eos80(d2[f"tob_{nm}"][it], d2[f"sob_{nm}"][it])
                out[f"s2_{nm}"] = sigma_p_eos80(d2[f"tob_{nm}"][it], d2[f"sob_{nm}"][it], 2000.0)
            out["ds0_rs"] = out["s0_ross_shelf"] - out["s0_abyss_so"]
            out["ds2_rs"] = out["s2_ross_shelf"] - out["s2_abyss_so"]
            out["ds0_rc"] = out["s0_ross_cavity"] - out["s0_abyss_so"]
            out["ds0_fs"] = out["s0_fris_shelf"] - out["s0_abyss_so"]
            out["ds0_fc"] = out["s0_fris_cavity"] - out["s0_abyss_so"]
            out["ds0_rs_aa"] = out["s0_ross_shelf"] - out["s0_abyss_aabw"]
            if "bolus_years" in d2:
                yb = d2["bolus_years"]
                bm = np.isin(yy, yb)
                arr_b = np.full(len(yy), np.nan)
                arr_b[bm] = d2["bolus_bolus_30S_z2000"][np.searchsorted(yb, yy[bm])]
                out["bolus_30S"] = arr_b
                arr_b5 = np.full(len(yy), np.nan)
                arr_b5[bm] = d2["bolus_bolus_50_30_z2000"][np.searchsorted(yb, yy[bm])]
                out["bolus_50_30"] = arr_b5
            return out
        return d

    # 2. Branch summary table (all 13 non-control runs)
    branch_summary = {}
    for exp in s1_exps[1:]:
        d = get_joined(exp)
        rec = {
            "yr_start": int(d["y"][0]), "yr_end": int(d["y"][-1]), "n_yr": int(len(d["y"])),
            "dT_start10": float(np.mean(d["dT"][:10])), "dT_end10": float(np.mean(d["dT"][-10:])),
            "a30_start10": float(np.mean(d["a30"][:10])), "a30_end10": float(np.mean(d["a30"][-10:])),
            "a30_end20": float(np.mean(d["a30"][-20:])),
            "a30_end10_pct_of_pic": float(100.0 * (np.mean(d["a30"][-10:]) / pic_stats["glo_aabw_30S_z2000"]["mean"] - 1.0)),
            "a50_start10": float(np.mean(d["a50"][:10])), "a50_end10": float(np.mean(d["a50"][-10:])),
            "a80_start10": float(np.mean(d["a80"][:10])), "a80_end10": float(np.mean(d["a80"][-10:])),
            "a30_jja_end10": float(np.nanmean(d["a30_jja"][-10:])),
            "atl_end10": float(np.mean(d["atl"][-10:])), "ip_end10": float(np.mean(d["ip"][-10:])),
            "amoc_start10": float(np.mean(d["amoc"][:10])), "amoc_end10": float(np.mean(d["amoc"][-10:])),
            "deac_end10": float(np.mean(d["deac"][-10:])),
            "soga_start": float(d["soga"][0]), "soga_end": float(d["soga"][-1]),
            "thetaoga_start": float(d["thetaoga"][0]), "thetaoga_end": float(d["thetaoga"][-1]),
        }
        if exp in s2:
            rec["friv_start10"] = float(np.nanmean(d["friv"][:10]))
            rec["friv_end10"] = float(np.nanmean(d["friv"][-10:]))
            rec["brine_end10"] = float(np.nanmean(d["brine"][-10:]))
            rec["T_rc_end10"] = float(np.nanmean(d["T_ross_cavity"][-10:]))
            rec["T_fc_end10"] = float(np.nanmean(d["T_fris_cavity"][-10:]))
            rec["T_ab_end10"] = float(np.nanmean(d["T_abyss_so"][-10:]))
            rec["S_ab_end10"] = float(np.nanmean(d["S_abyss_so"][-10:]))
            rec["ds0_rs_end10"] = float(np.nanmean(d["ds0_rs"][-10:]))
            if "bolus_30S" in d:
                rec["bolus_30S_end20"] = float(np.nanmean(d["bolus_30S"][-20:]))
                rec["bolus_30S_last100"] = float(np.nanmean(d["bolus_30S"][-100:]))
                rec["bolus_50_30_end20"] = float(np.nanmean(d["bolus_50_30"][-20:]))
        branch_summary[exp] = rec

    # 3. Exponential relaxation fits on zero-emission stabilization branches (gwl2..6)
    stab_fits = {}
    for metric in ["a30", "a50", "atl", "ip"]:
        stab_fits[metric] = {}
        pic_m = pic_stats[{"a30": "glo_aabw_30S_z2000", "a50": "glo_aabw_50_30_z2000", "atl": "atl_aabw_30S_z2500", "ip": "ip_aabw_30S_z2500"}[metric]]["mean"]
        for exp in ["esm-up2p0-gwl2p0", "esm-up2p0-gwl3p0", "esm-up2p0-gwl4p0", "esm-up2p0-gwl5p0", "esm-up2p0-gwl6p0"]:
            d = get_joined(exp)
            t = (d["y"] - d["y"][0]).astype(np.float64)
            v = d[metric]
            try:
                popt, pcov = curve_fit(lambda x, ainf, da, tau: ainf + da * np.exp(-x / tau),
                                       t, v, p0=[-2.7 if metric == "a30" else v[-20:].mean(), v[0] - v[-20:].mean(), 70.0],
                                       bounds=([-15.0, -25.0, 5.0], [0.0, 5.0, 1500.0]), maxfev=10000)
                perr = np.sqrt(np.diag(pcov))
                pred = popt[0] + popt[1] * np.exp(-t / popt[2])
                r2 = float(1.0 - np.sum((v - pred)**2) / np.sum((v - np.mean(v))**2))
                stab_fits[metric][exp] = {
                    "A_inf": float(popt[0]), "A_inf_se": float(perr[0]),
                    "dA": float(popt[1]), "tau_yr": float(popt[2]), "tau_se": float(perr[2]),
                    "R2": r2, "loss_pct_vs_pic": float(100.0 * (popt[0] / pic_m - 1.0)),
                    "last100_mean": float(np.mean(v[-100:])),
                    "last100_ci": list(block_bootstrap_mean_ci(v[-100:], L=20, B=4000, seed=100 + len(exp))[1:]),
                }
            except Exception as e:
                stab_fits[metric][exp] = {"err": str(e)}

    # 4. Propagation lags (80-60S -> 30S, 50-30S)
    lags = {}
    for exp in ["esm-up2p0", "esm-up2p0-gwl2p0-50y-dn2p0"]:
        d = get_joined(exp)
        r30, l30 = peak_xcorr_lag(d["a80"], d["a30"], max_lag=65, smooth=5)
        r50, l50 = peak_xcorr_lag(d["a80"], d["a50"], max_lag=65, smooth=5)
        r60, l60 = peak_xcorr_lag(d["a80"], d["a60"], max_lag=65, smooth=5)
        lags[exp] = {"lag_60_40": [l60, r60], "lag_50_30": [l50, r50], "lag_30S": [l30, r30]}

    # 5. Matched-dT hysteresis gaps with block-bootstrap 95% CIs (L=20 yr, B=4000)
    hyst_dT = {}
    d_up = get_joined("esm-up2p0")
    d_2d = get_joined("esm-up2p0-gwl2p0-50y-dn2p0")
    d_4d = get_joined("esm-up2p0-gwl4p0-50y-dn2p0")
    d_4d1 = get_joined("esm-up2p0-gwl4p0-50y-dn1p0")
    for tc in [-0.5, 0.0, 0.5, 1.0, 1.5, 2.0]:
        hw = 0.25
        row = {}
        for nm, dd in [("up2p0", d_up), ("2dn2", d_2d), ("4dn2", d_4d), ("4dn1", d_4d1)]:
            m = np.abs(dd["dT"] - tc) <= hw
            if np.sum(m) >= 5:
                mu, lo, hi = block_bootstrap_mean_ci(dd["a30"][m], L=10, B=4000, seed=int(1000 + tc * 100))
                mu8, lo8, hi8 = block_bootstrap_mean_ci(dd["a80"][m], L=10, B=4000, seed=int(2000 + tc * 100))
                row[nm] = {"n": int(np.sum(m)), "a30": [mu, lo, hi], "a80": [mu8, lo8, hi8],
                           "atl": float(np.mean(dd["atl"][m])), "ip": float(np.mean(dd["ip"][m])),
                           "amoc": float(np.mean(dd["amoc"][m]))}
        if "up2p0" in row and "4dn2" in row:
            m1 = np.abs(d_up["dT"] - tc) <= hw
            m2 = np.abs(d_4d["dT"] - tc) <= hw
            df, dlo, dhi = block_bootstrap_diff_ci(d_4d["a30"][m2], d_up["a30"][m1], L=10, B=4000, seed=int(3000 + tc * 100))
            row["gap_4dn2_minus_up2p0_a30"] = [df, dlo, dhi]
        hyst_dT[f"{tc:+.1f}"] = row

    # Also test block-length sensitivity L=5, 10, 20 on dT=+1.0 C matched gap
    l_sens = {}
    m1_1 = np.abs(d_up["dT"] - 1.0) <= 0.25
    m2_1 = np.abs(d_4d["dT"] - 1.0) <= 0.25
    for Ltest in [5, 10, 20]:
        l_sens[f"L={Ltest}"] = list(block_bootstrap_diff_ci(d_4d["a30"][m2_1], d_up["a30"][m1_1], L=Ltest, B=4000, seed=4000 + Ltest))
    hyst_dT["block_len_sensitivity_dT1p0_4dn2_minus_up"] = l_sens

    # 6. Crossing timings (a80_5 = -2.5 Sv, ds0_rs = 0, ds2_rs = 0, Ross/FRIS cavity tob = -1.9 C)
    def first_crossing(yy, arr, thresh, direction="up", smooth=5):
        s = rolling_mean(arr, smooth)
        for i in range(1, len(yy)):
            if not (np.isfinite(s[i - 1]) and np.isfinite(s[i])):
                continue
            if direction == "up" and s[i - 1] <= thresh and s[i] > thresh:
                return int(yy[i]), float(s[i])
            if direction == "down" and s[i - 1] >= thresh and s[i] < thresh:
                return int(yy[i]), float(s[i])
        return None

    crossings = {}
    for exp in ["esm-up2p0", "esm-up2p0-gwl2p0", "esm-up2p0-gwl2p0-50y-dn2p0",
                "esm-up2p0-gwl3p0", "esm-up2p0-gwl4p0", "esm-up2p0-gwl4p0-50y-dn1p0",
                "esm-up2p0-gwl4p0-50y-dn2p0", "esm-up2p0-gwl6p0"]:
        d = get_joined(exp)
        rec = {}
        for thr in [-2.0, -2.5, -3.0]:
            dirn = "down" if "dn2p0" in exp else "up"
            c = first_crossing(d["y"], d["a80"], thr, dirn, smooth=5)
            if c:
                idx = int(np.searchsorted(d["y"], c[0]))
                rec[f"a80_5_{thr:.1f}"] = {
                    "yr": c[0], "dT": float(d["dT"][idx]),
                    "ds0_rs": float(rolling_mean(d["ds0_rs"], 5)[idx]),
                    "ds2_rs": float(rolling_mean(d["ds2_rs"], 5)[idx]),
                    "S_rs": float(d["S_ross_shelf"][idx]),
                    "S_fs": float(d["S_fris_shelf"][idx]),
                    "friv": float(rolling_mean(d["friv"], 5)[idx]),
                    "brine": float(rolling_mean(d["brine"], 5)[idx]),
                }
        rc_tip = first_crossing(d["y"], d["T_ross_cavity"], -1.9, "down" if "dn" in exp else "up", smooth=5)
        fc_tip = first_crossing(d["y"], d["T_fris_cavity"], -1.9, "down" if "dn" in exp else "up", smooth=5)
        if rc_tip:
            idx = int(np.searchsorted(d["y"], rc_tip[0]))
            rec["ross_cav_m1p9"] = {"yr": rc_tip[0], "dT": float(d["dT"][idx]), "S_rc": float(d["S_ross_cavity"][idx])}
        if fc_tip:
            idx = int(np.searchsorted(d["y"], fc_tip[0]))
            rec["fris_cav_m1p9"] = {"yr": fc_tip[0], "dT": float(d["dT"][idx]), "S_fc": float(d["S_fris_cavity"][idx])}
        crossings[exp] = rec

    # 7. Universal density-coordinate collapse test across ALL 10 Stage 2 v2 forced branches
    forced_s2 = [e for e in s2_exps if e != "esm-piControl"]
    cool_set = {"esm-up2p0-gwl2p0-50y-dn2p0", "esm-up2p0-gwl3p0-50y-dn2p0", "esm-up2p0-gwl4p0-50y-dn2p0"}
    pool_keys = ["dT", "friv", "brine", "S_ross_shelf", "ds0_rs", "ds2_rs", "ds0_rc", "ds0_fs", "ds0_fc", "ds0_rs_aa", "a80", "a30", "s0_ross_shelf", "s0_abyss_so", "T_ross_shelf", "S_abyss_so", "T_abyss_so"]
    pool = {k: [] for k in pool_keys}
    pool_cool = []
    for e in forced_s2:
        d = get_joined(e)
        for k in pool_keys:
            pool[k].append(d[k])
        pool_cool.append(np.full(len(d["y"]), e in cool_set, dtype=bool))
    for k in pool_keys:
        pool[k] = np.concatenate(pool[k])
    pool_cool = np.concatenate(pool_cool)
    ok = np.isfinite(pool["a80"]) & np.isfinite(pool["ds0_rs"]) & np.isfinite(pool["ds0_fc"]) & np.isfinite(pool["dT"])

    # Also test spike-masked friver!
    friv_clean = []
    for e in forced_s2:
        fr = get_joined(e)["friv"]
        med = np.array([np.median(fr[max(0, i-3):min(len(fr), i+4)]) for i in range(len(fr))])
        mad = np.median(np.abs(fr - med)) + 1e-9
        fc = np.where((fr - med) > max(10.0, 6.0 * mad), np.nan, fr)
        friv_clean.append(fc)
    friv_clean = np.concatenate(friv_clean)

    # Compare non-cool vs cool RMS gap across equal-count quantile/physical bins!
    def collapse_rms(x, edges, y):
        sq_diffs = []
        tot_w = 0
        bins_out = []
        for lo, hi in zip(edges[:-1], edges[1:]):
            m = ok & np.isfinite(x) & (x >= lo) & (x < hi)
            mu = m & (~pool_cool)
            mc = m & pool_cool
            nu, nc = int(np.sum(mu)), int(np.sum(mc))
            val_u = float(np.mean(y[mu])) if nu >= 3 else np.nan
            val_c = float(np.mean(y[mc])) if nc >= 3 else np.nan
            if nu >= 5 and nc >= 5:
                w = min(nu, nc)
                sq_diffs.append(w * (val_u - val_c)**2)
                tot_w += w
            if nu + nc >= 5:
                bins_out.append({"lo": float(lo), "hi": float(hi), "n_noncool": nu, "n_cool": nc,
                                 "mean_noncool": val_u, "mean_cool": val_c})
        rms = float(np.sqrt(np.sum(sq_diffs) / tot_w)) if tot_w > 0 else np.nan
        return rms, tot_w, bins_out

    collapse_metrics = {}
    cand_edges = {
        "dT": [-1.0, 0.0, 0.5, 1.0, 1.5, 2.0, 3.0, 4.5, 7.2],
        "ds0_rs": [-0.45, -0.25, -0.15, -0.05, 0.0, 0.05, 0.10, 0.25],
        "ds2_rs": [-0.45, -0.25, -0.15, -0.05, 0.0, 0.05, 0.10, 0.25],
        "ds0_rc": [-0.65, -0.40, -0.25, -0.15, -0.05, 0.0, 0.05, 0.10, 0.25],
        "ds0_fs": [-0.70, -0.40, -0.25, -0.15, -0.05, 0.0, 0.05, 0.10, 0.25],
        "S_ross_shelf": [34.10, 34.30, 34.45, 34.52, 34.58, 34.65, 34.80],
        "friv": [0.0, 12.0, 18.0, 25.0, 40.0, 60.0, 160.0],
        "brine": [-600.0, -540.0, -500.0, -450.0, -350.0, -250.0, -50.0],
    }
    for k, edges in cand_edges.items():
        rms, tw, bouts = collapse_rms(pool[k], edges, pool["a80"])
        rp = float(pearsonr(pool[k][ok], pool["a80"][ok])[0])
        rs = float(spearmanr(pool[k][ok], pool["a80"][ok])[0])
        # Sigmoid R^2 fit a80 ~ a_col + (a_act - a_col) / (1 + exp(-(x-x0)/w))
        xk, yk = pool[k][ok], pool["a80"][ok]
        try:
            xstd = np.std(xk)
            p0 = [-1.4, -6.0, np.median(xk), xstd * 0.3]
            if rp < 0:
                p0 = [-6.0, -1.4, np.median(xk), xstd * 0.3]
            popt, _ = curve_fit(lambda x, a1, a2, x0, w: a1 + (a2 - a1) / (1.0 + np.exp(-np.clip((x - x0) / w, -40, 40))),
                                xk, yk, p0=p0, maxfev=15000)
            pred = popt[0] + (popt[1] - popt[0]) / (1.0 + np.exp(-np.clip((xk - popt[2]) / popt[3], -40, 40)))
            sig_r2 = float(1.0 - np.sum((yk - pred)**2) / np.sum((yk - np.mean(yk))**2))
            sig_p = [float(z) for z in popt]
        except Exception:
            sig_r2, sig_p = np.nan, []
        collapse_metrics[k] = {"rms_gap_Sv": rms, "n_matched_w": int(tw), "pearson_r": rp, "spearman_rho": rs, "sigmoid_R2": sig_r2, "sigmoid_params": sig_p, "bins": bouts}

    # Spike-masked friver check
    ok_fc = ok & np.isfinite(friv_clean)
    friv_spike_check = {
        "n_spikes_removed": int(np.sum(ok & ~np.isfinite(friv_clean))),
        "pearson_raw": float(pearsonr(pool["friv"][ok], pool["a80"][ok])[0]),
        "pearson_clean": float(pearsonr(friv_clean[ok_fc], pool["a80"][ok_fc])[0]),
    }

    # 8. Exact EOS-80 linearized decomposition of ds0_rs change (up2p0 start->end, gwl2p0 start->end, 4dn2 start->end)
    eos_decomp = {}
    T_rs0 = float(np.nanmean(pic2["tob_ross_shelf"]))
    S_rs0 = float(np.nanmean(pic2["sob_ross_shelf"]))
    T_ab0 = float(np.nanmean(pic2["tob_abyss_so"]))
    S_ab0 = float(np.nanmean(pic2["sob_abyss_so"]))
    alpha_rs = -(sigma0_eos80(T_rs0 + 0.05, S_rs0) - sigma0_eos80(T_rs0 - 0.05, S_rs0)) / 0.1
    beta_rs = (sigma0_eos80(T_rs0, S_rs0 + 0.01) - sigma0_eos80(T_rs0, S_rs0 - 0.01)) / 0.02
    alpha_ab = -(sigma0_eos80(T_ab0 + 0.05, S_ab0) - sigma0_eos80(T_ab0 - 0.05, S_ab0)) / 0.1
    beta_ab = (sigma0_eos80(T_ab0, S_ab0 + 0.01) - sigma0_eos80(T_ab0, S_ab0 - 0.01)) / 0.02
    eos_decomp["coeffs"] = {"alpha_rs": float(alpha_rs), "beta_rs": float(beta_rs),
                            "beta_over_alpha_rs": float(beta_rs / alpha_rs),
                            "alpha_ab": float(alpha_ab), "beta_ab": float(beta_ab)}
    for exp in ["esm-up2p0", "esm-up2p0-gwl2p0", "esm-up2p0-gwl2p0-50y-dn2p0", "esm-up2p0-gwl4p0", "esm-up2p0-gwl4p0-50y-dn2p0", "esm-up2p0-gwl6p0"]:
        d = get_joined(exp)
        dTrs = float(np.nanmean(d["T_ross_shelf"][-10:]) - T_rs0)
        dSrs = float(np.nanmean(d["S_ross_shelf"][-10:]) - S_rs0)
        dTab = float(np.nanmean(d["T_abyss_so"][-10:]) - T_ab0)
        dSab = float(np.nanmean(d["S_abyss_so"][-10:]) - S_ab0)
        exact_ds = float(np.nanmean(d["ds0_rs"][-10:]) - np.nanmean(pic_rs_s0 - pic_ab_s0))
        exact_s_rs = float(np.nanmean(d["s0_ross_shelf"][-10:]) - np.nanmean(pic_rs_s0))
        exact_s_ab = float(np.nanmean(d["s0_abyss_so"][-10:]) - np.nanmean(pic_ab_s0))
        eos_decomp[exp] = {
            "exact_dds0": exact_ds,
            "exact_ds_rs": exact_s_rs,
            "exact_ds_ab": exact_s_ab,
            "dT_rs": dTrs, "dS_rs": dSrs, "dT_ab": dTab, "dS_ab": dSab,
            "lin_shelf_haline": float(beta_rs * dSrs),
            "lin_shelf_thermal": float(-alpha_rs * dTrs),
            "lin_abyss_haline": float(-beta_ab * dSab),
            "lin_abyss_thermal": float(+alpha_ab * dTab),
        }

    # 9. SOFIA multi-model cross-check
    sofia_ece3 = json.load(open(os.path.join(args.data_dir, "sofia_ece3_antwater_r2.json")))
    sofia_can = json.load(open(os.path.join(args.data_dir, "sofia_canesm51.json")))
    sofia_summary = {
        "EC-Earth3_antwater_r2": {
            "forcing": "0.10 Sv uniform Antarctic surface meltwater, fixed piControl CO2 (100 yr)",
            "glo_50_30_start10": float(np.mean(sofia_ece3["glo_50_30_z2000"][:10])),
            "glo_50_30_end10": float(np.mean(sofia_ece3["glo_50_30_z2000"][-10:])),
            "glo_30S_start10": float(np.mean(sofia_ece3["glo_30S_z2000"][:10])),
            "glo_30S_end10": float(np.mean(sofia_ece3["glo_30S_z2000"][-10:])),
            "pct_change_30S": float(100.0 * (np.mean(sofia_ece3["glo_30S_z2000"][-10:]) / np.mean(sofia_ece3["glo_30S_z2000"][:10]) - 1.0)),
            "amoc_start10": float(np.mean(sofia_ece3["amoc_26p5N"][:10])),
            "amoc_end10": float(np.mean(sofia_ece3["amoc_26p5N"][-10:])),
        },
        "CanESM5-1": {},
    }
    for k, v in sofia_can.items():
        sofia_summary["CanESM5-1"][k] = {
            "yr_start": int(v["years"][0]), "yr_end": int(v["years"][-1]),
            "glo_60_30_start5": float(np.mean(v["glo_60_30_z2000"][:5])),
            "glo_60_30_end5": float(np.mean(v["glo_60_30_z2000"][-5:])),
            "glo_30S_start5": float(np.mean(v["glo_30S_z2000"][:5])),
            "glo_30S_end5": float(np.mean(v["glo_30S_z2000"][-5:])),
            "pct_change_30S": float(100.0 * (np.mean(v["glo_30S_z2000"][-5:]) / np.mean(v["glo_30S_z2000"][:5]) - 1.0)),
            "amoc_start5": float(np.mean(v["amoc_26p5N"][:5])),
            "amoc_end5": float(np.mean(v["amoc_26p5N"][-5:])),
        }

    # 10. Save JSON & text tables
    summary = {
        "T0_piControl_C": T0,
        "naughten2026_fresh_bias_offset_C": OFFSET_EFF,
        "piControl": pic_stats,
        "branches": branch_summary,
        "stabilization_fits": stab_fits,
        "propagation_lags": lags,
        "hysteresis_at_matched_dT": hyst_dT,
        "crossings": crossings,
        "density_collapse": collapse_metrics,
        "friver_spike_check": friv_spike_check,
        "eos80_decomposition": eos_decomp,
        "sofia_crosscheck": sofia_summary,
    }
    with open(os.path.join(args.out_dir, "results_summary.json"), "w") as fp:
        json.dump(summary, fp, indent=2)

    lines = []
    lines.append("PC-005196 SUMMARY TABLES (UKESM1.2 TerraFIRMA + SOFIA cross-check)")
    lines.append(f"piControl (2100-2899, 800 yr): T0={T0:.3f} C (sd={pic_stats['tas_glo']['sd']:.3f}, trend={pic_stats['tas_glo']['trend_per_cen']:+.3f} C/cen)")
    for k in ["glo_aabw_80_60_z1500", "glo_aabw_50_30_z2000", "glo_aabw_30S_z2000", "atl_aabw_30S_z2500", "ip_aabw_30S_z2500", "amoc_26p5N_z500", "glo_deacon_65_40_up"]:
        st = pic_stats[k]
        lines.append(f"  {k:24s}: mean={st['mean']:6.2f} sd={st['sd']:4.2f} trend={st['trend_per_cen']:+5.2f} Sv/cen  blk100=[{st['block100_min']:.2f}, {st['block100_max']:.2f}]")
    lines.append("\nBRANCH SUMMARY (first 10 yr -> last 10 yr):")
    lines.append(f"{'exp':34s} {'yrs':10s} {'dT0':>5s} {'dTe':>5s} {'30Si':>6s} {'30Se':>6s} {'%chg':>6s} {'80e':>6s} {'AMOCe':>6s} {'frive':>6s} {'abTe':>5s} {'abSe':>6s}")
    for e, r in branch_summary.items():
        fr = f"{r['friv_end10']:6.1f}" if "friv_end10" in r else "     -"
        at = f"{r['T_ab_end10']:5.2f}" if "T_ab_end10" in r else "    -"
        as_ = f"{r['S_ab_end10']:6.3f}" if "S_ab_end10" in r else "     -"
        lines.append(f"{e:34s} {r['yr_start']}-{r['yr_end']:<4d} {r['dT_start10']:+5.2f} {r['dT_end10']:+5.2f} {r['a30_start10']:6.2f} {r['a30_end10']:6.2f} {r['a30_end10_pct_of_pic']:+5.1f}% {r['a80_end10']:6.2f} {r['amoc_end10']:6.2f} {fr} {at} {as_}")
    lines.append("\nZERO-EMISSION STABILIZATION EXPONENTIAL FITS (30S AABW):")
    for e, r in stab_fits["a30"].items():
        if "A_inf" in r:
            lines.append(f"  {e:20s}: A_inf={r['A_inf']:6.2f}+/-{r['A_inf_se']:.2f} Sv ({r['loss_pct_vs_pic']:+.1f}%), tau={r['tau_yr']:5.1f}+/-{r['tau_se']:.1f} yr, R2={r['R2']:.3f}, last100={r['last100_mean']:.2f} [{r['last100_ci'][0]:.2f},{r['last100_ci'][1]:.2f}]")
    lines.append("\nDENSITY-COLLAPSE VS GMST PREDICTOR COMPARISON (80-60S sinking, n=%d yr across 10 runs):" % int(np.sum(ok)))
    for k, r in collapse_metrics.items():
        lines.append(f"  {k:14s}: RMS_gap(noncool-cool)={r['rms_gap_Sv']:5.2f} Sv (w={r['n_matched_w']:3d}) | r={r['pearson_r']:+.3f} rho={r['spearman_rho']:+.3f} | sigmoid_R2={r['sigmoid_R2']:.3f}")
    lines.append("\nMATCHED-dT HYSTERESIS GAPS (30S AABW [Sv], block-bootstrap L=10 yr 95% CI):")
    for tc, row in hyst_dT.items():
        if tc.startswith("block_len"):
            continue
        s = f"  dT={tc}C:"
        for nm in ["up2p0", "2dn2", "4dn2"]:
            if nm in row:
                v = row[nm]["a30"]
                s += f" {nm}={v[0]:6.2f}[{v[1]:.2f},{v[2]:.2f}](n={row[nm]['n']})"
        if "gap_4dn2_minus_up2p0_a30" in row:
            g = row["gap_4dn2_minus_up2p0_a30"]
            s += f" | 4dn2-up={g[0]:+5.2f}[{g[1]:+.2f},{g[2]:+.2f}]"
        lines.append(s)
    lines.append("\nKEY CROSSINGS (5-yr running mean):")
    for e, rec in crossings.items():
        for ck in ["a80_5_-2.5", "ross_cav_m1p9", "fris_cav_m1p9"]:
            if ck in rec:
                v = rec[ck]
                lines.append(f"  {e:28s} {ck:14s}: yr={v['yr']} dT={v['dT']:+.2f} C" + (f" ds0_rs={v['ds0_rs']:+.3f} ds2_rs={v['ds2_rs']:+.3f} S_rs={v['S_rs']:.3f} friv={v['friv']:.1f}" if "ds0_rs" in v else f" S_cav={v.get('S_rc', v.get('S_fc', np.nan)):.3f}"))
    lines.append("\nSOFIA MULTI-MODEL CROSS-CHECK:")
    er = sofia_summary["EC-Earth3_antwater_r2"]
    lines.append(f"  EC-Earth3 antwater r2 (0.10 Sv pure surface, 100 yr): 30S {er['glo_30S_start10']:.2f} -> {er['glo_30S_end10']:.2f} Sv ({er['pct_change_30S']:+.1f}%), 50-30S {er['glo_50_30_start10']:.2f} -> {er['glo_50_30_end10']:.2f} Sv, AMOC {er['amoc_start10']:.2f} -> {er['amoc_end10']:.2f} Sv")
    for k, r in sofia_summary["CanESM5-1"].items():
        lines.append(f"  CanESM5-1 {k:26s} ({r['yr_start']}-{r['yr_end']}): 30S {r['glo_30S_start5']:.2f} -> {r['glo_30S_end5']:.2f} Sv ({r['pct_change_30S']:+.1f}%), AMOC {r['amoc_start5']:.2f} -> {r['amoc_end5']:.2f} Sv")
    txt = "\n".join(lines) + "\n"
    with open(os.path.join(args.out_dir, "summary_tables.txt"), "w") as fp:
        fp.write(txt)
    print(txt)

    # -----------------------------------------------------------------------
    # Figures (4 clean, crisp, publication-grade panels)
    # -----------------------------------------------------------------------
    plt.rcParams.update({"font.size": 9.5, "axes.grid": True, "grid.alpha": 0.25})

    # Fig 1: AABW (30S & 80-60S) + AMOC + dT timelines
    fig, axs = plt.subplots(4, 1, figsize=(10.5, 10.5), sharex=True)
    plot_exps = [
        ("esm-up2p0", "Up8 (+8 GtC/yr)", "#111111", "-"),
        ("esm-up2p0-gwl2p0", "ZE-2 (~+2 °C)", "#1f77b4", "-"),
        ("esm-up2p0-gwl3p0", "ZE-3 (~+3 °C)", "#17becf", "-"),
        ("esm-up2p0-gwl4p0", "ZE-4 (~+4 °C)", "#ff7f0e", "-"),
        ("esm-up2p0-gwl6p0", "ZE-6 (~+6 °C)", "#d62728", "-"),
        ("esm-up2p0-gwl2p0-50y-dn2p0", "ZE-2 50y −8 GtC/yr", "#2ca02c", "--"),
        ("esm-up2p0-gwl4p0-50y-dn1p0", "Dn4-4 (50y −4 GtC/yr)", "#9467bd", "--"),
        ("esm-up2p0-gwl4p0-50y-dn2p0", "ZE-4 50y −8 GtC/yr", "#8c564b", "--"),
        ("esm-up2p0-gwl4p0-50y-dn2p0-gwl2p0", "4→2 °C hold", "#e377c2", ":"),
    ]
    for exp, lbl, col, ls in plot_exps:
        d = get_joined(exp)
        axs[0].plot(d["y"], rolling_mean(d["dT"], 5), color=col, ls=ls, lw=1.6, label=lbl)
        axs[1].plot(d["y"], rolling_mean(d["a80"], 5), color=col, ls=ls, lw=1.6)
        axs[2].plot(d["y"], rolling_mean(d["a30"], 5), color=col, ls=ls, lw=1.6)
        axs[3].plot(d["y"], rolling_mean(d["amoc"], 5), color=col, ls=ls, lw=1.6)
    for ax, key in [(axs[1], "glo_aabw_80_60_z1500"), (axs[2], "glo_aabw_30S_z2000"), (axs[3], "amoc_26p5N_z500")]:
        m, s = pic_stats[key]["mean"], pic_stats[key]["sd"]
        ax.axhline(m, color="k", lw=0.8, ls=":")
        ax.axhspan(m - s, m + s, color="gray", alpha=0.14)
    axs[0].axhline(0, color="k", lw=0.8, ls=":")
    axs[0].set_ylabel("ΔGMST (°C vs PI)")
    axs[1].set_ylabel("AABW 80–60°S\nz ≥ 1.5 km (Sv)")
    axs[2].set_ylabel("AABW 30°S\nz ≥ 2 km (Sv)")
    axs[3].set_ylabel("AMOC 26.5°N\nz ≥ 0.5 km (Sv)")
    axs[3].set_xlabel("Model year (5-yr running mean)")
    axs[0].legend(ncol=3, fontsize=7.8, loc="upper right")
    axs[0].set_title("UKESM1.2 TerraFIRMA Overshoot Ensemble: Basin-Scale AABW Collapse Floor & AMOC Decoupling")
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig1_aabw_timelines.png"), dpi=160)
    plt.close(fig)

    # Fig 2: Hysteresis in dGMST vs collapse onto Δσ_0(Ross shelf - abyss_SO)
    fig, axs = plt.subplots(1, 2, figsize=(11.5, 4.8))
    h_exps = [
        ("esm-up2p0", "Up8 ramp-up", "#111111", "-"),
        ("esm-up2p0-gwl2p0", "ZE-2 hold", "#1f77b4", "-"),
        ("esm-up2p0-gwl4p0", "ZE-4 hold", "#ff7f0e", "-"),
        ("esm-up2p0-gwl2p0-50y-dn2p0", "ZE-2 → −8 GtC/yr", "#2ca02c", "--"),
        ("esm-up2p0-gwl4p0-50y-dn2p0", "ZE-4 → −8 GtC/yr", "#d62728", "--"),
        ("esm-up2p0-gwl4p0-50y-dn1p0", "ZE-4 → −4 GtC/yr", "#9467bd", "-."),
        ("esm-up2p0-gwl4p0-50y-dn2p0-gwl2p0", "4→2 °C hold", "#e377c2", ":"),
    ]
    for exp, lbl, col, ls in h_exps:
        d = get_joined(exp)
        axs[0].plot(rolling_mean(d["dT"], 11), rolling_mean(d["a80"], 11), color=col, ls=ls, lw=1.7, label=lbl)
        axs[1].plot(rolling_mean(d["ds0_rs"], 11), rolling_mean(d["a80"], 11), color=col, ls=ls, lw=1.7, label=lbl)
    # Overlay binned means non-cool vs cool on panel 2
    for grp, col_m, mk, gl in [("noncool", "#1f77b4", "o", "Binned non-cooling"), ("cool", "#d62728", "s", "Binned −8 GtC/yr cooling")]:
        xs, ys = [], []
        for b in collapse_metrics["ds0_rs"]["bins"]:
            v = b[f"mean_{grp}"]
            if np.isfinite(v):
                xs.append(0.5 * (b["lo"] + b["hi"]))
                ys.append(v)
        axs[1].plot(xs, ys, color=col_m, marker=mk, ms=6, ls="none", zorder=10, label=gl)
    axs[1].axvline(0.0, color="k", ls=":", lw=1.0)
    axs[0].axhline(pic_stats["glo_aabw_80_60_z1500"]["mean"], color="k", ls=":", lw=0.8)
    axs[1].axhline(pic_stats["glo_aabw_80_60_z1500"]["mean"], color="k", ls=":", lw=0.8)
    axs[0].set_xlabel("Simulated ΔGMST (°C vs PI; +1.55 °C bias offset → eff.)")
    axs[0].set_ylabel("High-latitude AABW 80–60°S, z ≥ 1.5 km (Sv)")
    axs[0].set_title(f"a) Apparent hysteresis vs ΔGMST\n(RMS non-cool/cool gap = {collapse_metrics['dT']['rms_gap_Sv']:.2f} Sv)")
    axs[1].set_xlabel("Δσ₀ = σ₀(Ross shelf bottom) − σ₀(SO abyss) (kg m⁻³)")
    axs[1].set_ylabel("High-latitude AABW 80–60°S, z ≥ 1.5 km (Sv)")
    axs[1].set_title(f"b) Collapse onto Δσ₀ ≈ 0 across 10 branches\n(RMS gap = {collapse_metrics['ds0_rs']['rms_gap_Sv']:.2f} Sv, sigmoid R² = {collapse_metrics['ds0_rs']['sigmoid_R2']:.2f})")
    axs[0].legend(fontsize=7.6, loc="lower right")
    axs[1].legend(fontsize=7.3, loc="lower left")
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig2_hysteresis_gmst_vs_density.png"), dpi=160)
    plt.close(fig)

    # Fig 3: Vertical & latitude streamfunction profiles (not a Deacon/AMOC artifact!)
    lev = pic1["lev"]; rlat = pic1["rlat"]
    fig, axs = plt.subplots(1, 2, figsize=(11.0, 4.8))
    prof_cfg = [
        ("esm-piControl", "piControl (800 yr)", "#111111", "-", None),
        ("esm-up2p0-gwl2p0", "ZE-2 end (+2.0 °C)", "#1f77b4", "-", -20),
        ("esm-up2p0-gwl2p0-50y-dn2p0", "ZE-2 → −8 GtC/yr end (−0.8 °C)", "#2ca02c", "--", -20),
        ("esm-up2p0-gwl4p0", "ZE-4 end (+5.0 °C)", "#ff7f0e", "-", -20),
        ("esm-up2p0-gwl4p0-50y-dn2p0", "ZE-4 → −8 GtC/yr end (−0.7 °C)", "#d62728", "--", -20),
        ("esm-up2p0-gwl6p0", "ZE-6 end (+7.0 °C)", "#9467bd", ":", -20),
    ]
    for exp, lbl, col, ls, sl in prof_cfg:
        with np.errstate(all="ignore"):
            p30 = np.nanmean(s1[exp]["msftyz_prof_30S"], axis=0) if sl is None else np.nanmean(s1[exp]["msftyz_prof_30S"][sl:], axis=0)
            pz3 = np.nanmean(s1[exp]["msftyz_glo_z3000"], axis=0) if sl is None else np.nanmean(s1[exp]["msftyz_glo_z3000"][sl:], axis=0)
        axs[0].plot(p30, lev, color=col, ls=ls, lw=1.7, label=lbl)
        axs[1].plot(rlat, pz3, color=col, ls=ls, lw=1.7, label=lbl)
    axs[0].invert_yaxis(); axs[0].axvline(0, color="k", lw=0.7)
    axs[0].set_ylim(5500, 0); axs[0].set_xlabel("Global msftyz at 30°S (Sv)"); axs[0].set_ylabel("Depth (m)")
    axs[0].set_title("a) Vertical overturning profile at 30°S")
    axs[1].axhline(0, color="k", lw=0.7); axs[1].set_xlim(-72, 50)
    axs[1].set_xlabel("Grid latitude (°)"); axs[1].set_ylabel("Global msftyz at z = 3,047 m (Sv)")
    axs[1].set_title("b) Basin-scale abyssal cell at z = 3,047 m")
    axs[1].legend(fontsize=7.4, loc="upper right")
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig3_streamfunction_profiles.png"), dpi=160)
    plt.close(fig)

    # Fig 4: Physical drivers (friver, brine, abyssal T/S) + SOFIA cross-check
    fig, axs = plt.subplots(2, 2, figsize=(11.0, 7.6))
    for exp, lbl, col, ls in [
        ("esm-up2p0", "Up8", "#111111", "-"),
        ("esm-up2p0-gwl2p0", "ZE-2", "#1f77b4", "-"),
        ("esm-up2p0-gwl2p0-50y-dn2p0", "ZE-2→dn8", "#2ca02c", "--"),
        ("esm-up2p0-gwl4p0", "ZE-4", "#ff7f0e", "-"),
        ("esm-up2p0-gwl4p0-50y-dn2p0", "ZE-4→dn8", "#d62728", "--"),
        ("esm-up2p0-gwl4p0-50y-dn1p0", "ZE-4→dn4", "#9467bd", "-."),
        ("esm-up2p0-gwl6p0", "ZE-6", "#8c564b", ":"),
    ]:
        d = get_joined(exp)
        axs[0, 0].plot(d["y"], rolling_mean(d["friv"], 5), color=col, ls=ls, lw=1.5, label=lbl)
        axs[0, 1].plot(d["y"], rolling_mean(-d["brine"], 5), color=col, ls=ls, lw=1.5, label=lbl)
        axs[1, 0].plot(d["y"], rolling_mean(d["T_abyss_so"], 5), color=col, ls=ls, lw=1.5, label=lbl)
    axs[0, 0].axhline(pic_stats["friver_aa60"]["mean"], color="k", ls=":", lw=0.8)
    axs[0, 1].axhline(-pic_stats["fsitherm_aa60_neg"]["mean"], color="k", ls=":", lw=0.8)
    axs[1, 0].axhline(pic_stats["tob_abyss_so"]["mean"], color="k", ls=":", lw=0.8)
    axs[0, 0].set_ylabel("Antarctic friver (<60°S, mSv)")
    axs[0, 1].set_ylabel("Brine rejection |fsitherm⁻| (<60°S, mSv)")
    axs[1, 0].set_ylabel("SO abyss bottom T (60–30°S, °C)")
    axs[0, 0].set_title("a) Antarctic runoff/meltwater flux (friver)")
    axs[0, 1].set_title("b) Sea-ice brine rejection (monthly <0 flux)")
    axs[1, 0].set_title("c) Abyssal Southern Ocean warming")
    axs[0, 0].legend(fontsize=7.3, ncol=2)
    axs[1, 0].set_xlabel("Model year")

    # Panel d: SOFIA EC-Earth3 antwater r2 & CanESM5-1 30S AABW normalized to start
    t_e = np.array(sofia_ece3["years"]) - sofia_ece3["years"][0]
    a_e = np.array(sofia_ece3["glo_30S_z2000"])
    axs[1, 1].plot(t_e, rolling_mean(a_e / np.mean(a_e[:5]), 5), color="#1f77b4", lw=1.8, label="EC-Earth3 antwater (0.10 Sv, fixed CO₂)")
    for k, lbl, col in [("sofia-hist-antwater-70-05", "CanESM5-1 hist-antw 70-05", "#2ca02c"),
                        ("sofia-ssp126-ismip6-water", "CanESM5-1 SSP1-2.6 (0.015 Sv)", "#ff7f0e"),
                        ("sofia-ssp585-ismip6-water", "CanESM5-1 SSP5-8.5 (≤0.196 Sv)", "#d62728")]:
        d = sofia_can[k]
        tt = np.array(d["years"]) - d["years"][0]
        aa = np.array(d["glo_30S_z2000"])
        axs[1, 1].plot(tt, rolling_mean(aa / np.mean(aa[:5]), 5), color=col, lw=1.6, label=lbl)
    # Overlay UKESM1.2 ZE-2 (~+0.011 Sv friver + 2C) for direct comparison
    d2 = get_joined("esm-up2p0-gwl2p0")
    t2 = d2["y"][:100] - d2["y"][0]
    a2 = d2["a30"][:100]
    axs[1, 1].plot(t2, rolling_mean(a2 / pic_stats["glo_aabw_30S_z2000"]["mean"], 5), color="#111111", ls="--", lw=1.8, label="UKESM1.2 ZE-2 (+2 °C, +0.011 Sv friver)")
    axs[1, 1].set_xlabel("Years from branch start")
    axs[1, 1].set_ylabel("30°S AABW / initial (1 = baseline)")
    axs[1, 1].set_ylim(0.24, 1.32)
    axs[1, 1].set_title("d) Multi-model meltwater comparison (SOFIA)")
    axs[1, 1].legend(fontsize=6.5, loc="upper right", ncol=1, framealpha=0.88)
    fig.tight_layout()
    fig.savefig(os.path.join(fig_dir, "fig4_mechanisms_and_sofia.png"), dpi=160)
    plt.close(fig)

    print("Saved results_summary.json, summary_tables.txt, and 4 figures successfully.")


if __name__ == "__main__":
    main()
