#!/usr/bin/env python3
"""
Analyze all 3D/2D DKG and DDNLS time-series files from Batch 1, Batch 2, and Batch 2b
for PC-015866 Part (i), computing:
  - Ensemble geometric-mean m2(t), P(t), compactness zeta(t), kurtosis m4/m2^2
  - Sliding-window effective exponents alpha_eff(t) with realization-level SE,
    bootstrap 95% CIs, and z-scores vs candidate exponents (1/7, 2/11, 1/4, 2/5)
  - Constrained log-correction fit m2(t) = A * t^(1/7) * (ln t)^(4/7) vs pure power laws
  - Separate reporting of W35_h035_8e6 with all seeds, excluding the delayed-escape
    seed r1, and r1 shifted by escape time t_esc = 6.5e5
  - Same-realization dt / integrator convergence (seed=10000, L=37) and box-size check
  - Realization-count convergence for W30_h030 at t=1e6
  - Late-time radial profile fits (exponential vs Gaussian)
  - 3D DDNLS Y4 cross-check diagnostics

Usage:
    python3 analyze_part1.py --base ./.tmp/PC-015866 --out submission/PC-015866/part1_summary.json
"""
import argparse
import glob
import json
import os
import numpy as np


CANDIDATES = {
    "weak_1/7": 1.0 / 7.0,
    "GMS_2/11": 2.0 / 11.0,
    "strong_1/4": 1.0 / 4.0,
    "PS_2/5": 2.0 / 5.0,
}


def load_run(path):
    lines = open(path).read().splitlines()
    meta = next((l for l in reversed(lines) if l.startswith("# elapsed")), "")
    hdr = lines[0] if lines and lines[0].startswith("#") else ""
    profs = [list(map(float, l.split()[1:])) for l in lines if l.startswith("#prof")]
    data_lines = [l for l in lines if l.strip() and not l.startswith("#")]
    if not data_lines:
        return None, hdr, meta, None
    data = np.array([[float(x) for x in l.split()] for l in data_lines])
    return data, hdr, meta, (np.array(profs) if profs else None)


def fit_window(ts, lm2s, lPs, lo, hi, rng_seed=0, n_boot=2000):
    m = (ts >= lo) & (ts <= hi)
    if m.sum() < 3:
        return None
    lt = np.log10(ts[m])
    n = lm2s.shape[0]
    am = np.array([np.polyfit(lt, lm2s[i, m], 1)[0] for i in range(n)])
    ap = np.array([np.polyfit(lt, lPs[i, m], 1)[0] for i in range(n)])
    # Also compute mean-curve slope and RMS residual vs pure power law and t^(1/7)*(ln t)^(4/7)
    mean_lm2 = lm2s[:, m].mean(axis=0)
    ln_t = np.log(ts[m])
    ln_m2 = mean_lm2 * np.log(10.0)
    p_free = np.polyfit(ln_t, ln_m2, 1)
    rms_free = float(np.sqrt(np.mean((ln_m2 - (p_free[0] * ln_t + p_free[1])) ** 2)))
    log_pred = (1.0 / 7.0) * ln_t + (4.0 / 7.0) * np.log(ln_t)
    c_log = float(np.mean(ln_m2 - log_pred))
    rms_log17 = float(np.sqrt(np.mean((ln_m2 - (log_pred + c_log)) ** 2)))
    rms_pure = {}
    for k, v in CANDIDATES.items():
        cv = float(np.mean(ln_m2 - v * ln_t))
        rms_pure[k] = float(np.sqrt(np.mean((ln_m2 - (v * ln_t + cv)) ** 2)))
    t_geom = float(np.sqrt(ts[m][0] * ts[m][-1]))
    out = {
        "t_lo": float(ts[m][0]),
        "t_hi": float(ts[m][-1]),
        "t_geom": t_geom,
        "n_pts": int(m.sum()),
        "n_real": int(n),
        "m2_lo": float(10.0 ** lm2s[:, m][:, 0].mean()),
        "m2_hi": float(10.0 ** lm2s[:, m][:, -1].mean()),
        "P_hi": float(10.0 ** lPs[:, m][:, -1].mean()),
        "alpha_m2": float(am.mean()),
        "alpha_m2_median": float(np.median(am)),
        "alpha_m2_se": float(am.std(ddof=1) / np.sqrt(n)) if n > 1 else None,
        "alpha_P": float(ap.mean()),
        "alpha_P_se": float(ap.std(ddof=1) / np.sqrt(n)) if n > 1 else None,
        "alpha_log17_at_tgeom": float(1.0 / 7.0 + 4.0 / (7.0 * np.log(t_geom))),
        "rms_lnm2_free": rms_free,
        "rms_lnm2_log17": rms_log17,
        "rms_lnm2_pure": rms_pure,
        "per_real_alpha_m2": [float(x) for x in am],
    }
    if n >= 4:
        rng = np.random.default_rng(rng_seed)
        boots = am[rng.integers(0, n, size=(n_boot, n))].mean(axis=1)
        out["alpha_m2_ci95"] = [float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))]
    if n > 1 and out["alpha_m2_se"] > 0:
        out["z_scores"] = {k: float((out["alpha_m2"] - v) / out["alpha_m2_se"]) for k, v in CANDIDATES.items()}
    return out


def fit_radial_profile(prof_out):
    if not prof_out:
        return None
    rs = np.array([p["r"] for p in prof_out], dtype=float)
    ns = np.array([p["mean_n"] for p in prof_out], dtype=float)
    m = (rs >= 2) & (ns > 1e-12)
    if m.sum() < 4:
        return None
    rf, lnf = rs[m], np.log(ns[m])
    pe = np.polyfit(rf, lnf, 1)
    rms_exp = float(np.sqrt(np.mean((lnf - np.polyval(pe, rf)) ** 2)))
    pg = np.polyfit(rf * rf, lnf, 1)
    rms_gau = float(np.sqrt(np.mean((lnf - np.polyval(pg, rf * rf)) ** 2)))
    return {
        "r_fit_range": [int(rf[0]), int(rf[-1])],
        "xi_exp": float(-1.0 / pe[0]) if pe[0] < 0 else None,
        "rms_ln_exp": rms_exp,
        "sigma_gau": float(np.sqrt(-0.5 / pg[0])) if pg[0] < 0 else None,
        "rms_ln_gau": rms_gau,
    }


def summarize_group(label, files, windows, dim=3, allow_incomplete=False, t_cap=None):
    files = sorted(set(files))
    entries = []
    for f in files:
        d, h, m, p = load_run(f)
        if d is None:
            continue
        if (not allow_incomplete) and (not m):
            continue
        if t_cap is not None:
            d = d[d[:, 0] <= t_cap * 1.0001]
        if len(d) < 5:
            continue
        entries.append((d, h, m, p, os.path.basename(f)))
    if not entries:
        return None
    # Align to common minimum t_end across files (handling identical grids directly)
    t_end_common = min(e[0][-1, 0] for e in entries)
    aligned = []
    for d, h, m, p, fn in entries:
        sub = d[d[:, 0] <= t_end_common * 1.0001]
        aligned.append((sub, h, m, p, fn))
    minlen = min(len(e[0]) for e in aligned)
    ts = aligned[0][0][:minlen, 0]
    lm2s = np.array([np.log10(np.maximum(e[0][:minlen, 1], 1e-30)) for e in aligned])
    lPs = np.array([np.log10(np.maximum(e[0][:minlen, 2], 1e-30)) for e in aligned])
    m4s = np.array([e[0][:minlen, 3] for e in aligned])
    m2lin = np.array([e[0][:minlen, 1] for e in aligned])
    dEs = np.array([e[0][:minlen, 4] for e in aligned])
    h0s = np.array([e[0][:minlen, 5] for e in aligned])
    ems = np.array([e[0][:minlen, 7] for e in aligned])
    mean_lm2 = lm2s.mean(axis=0)
    mean_lP = lPs.mean(axis=0)
    idx_out = np.unique(np.linspace(0, minlen - 1, min(30, minlen), dtype=int))
    curve = []
    for k in idx_out:
        m2v = float(10.0 ** mean_lm2[k])
        Pv = float(10.0 ** mean_lP[k])
        zeta = float(Pv / (m2v ** (0.5 * dim))) if m2v > 0 else None
        m2a = float(m2lin[:, k].mean())
        kurt = float(m4s[:, k].mean() / (m2a * m2a)) if m2a > 0 else None
        curve.append({
            "t": float(ts[k]), "m2_geom": m2v, "P_geom": Pv,
            "m2_arith": m2a, "zeta": zeta, "kurtosis": kurt,
            "h0_mean": float(h0s[:, k].mean()), "max_dE": float(dEs[:, k].max()),
            "max_edge": float(ems[:, k].max()),
        })
    win_res = {}
    for lo, hi in windows:
        if ts[-1] >= hi * 0.99:
            fw = fit_window(ts, lm2s, lPs, lo, hi)
            if fw is not None:
                win_res[f"{lo:.1e}-{hi:.1e}"] = fw
    # Also always add [1e6, t_end] and [3e5, t_end] if past 1.2e6 / 5e5
    for lo_dyn in [3e5, 1e6]:
        if ts[-1] > lo_dyn * 1.3:
            key = f"{lo_dyn:.1e}-end"
            fw = fit_window(ts, lm2s, lPs, lo_dyn, ts[-1])
            if fw is not None:
                win_res[key] = fw
    profs = [e[3] for e in aligned if e[3] is not None]
    prof_out = None
    if profs:
        plen = min(len(p) for p in profs)
        rs = profs[0][:plen, 0]
        ns = np.mean([p[:plen, 1] for p in profs], axis=0)
        prof_out = [{"r": int(rs[i]), "mean_n": float(ns[i])} for i in range(plen)]
    per_run = []
    for i, (sub, h, m, p, fn) in enumerate(aligned):
        per_run.append({
            "file": fn,
            "complete": bool(m),
            "t_file_end": float(entries[i][0][-1, 0]),
            "m2_at_common_end": float(sub[minlen - 1, 1]),
            "P_at_common_end": float(sub[minlen - 1, 2]),
            "h0_at_common_end": float(sub[minlen - 1, 5]),
            "max_rel_dE": float(sub[:minlen, 4].max()),
            "edge_max_at_common_end": float(sub[minlen - 1, 7]),
            "wall": int(sub[minlen - 1, 8]) if sub.shape[1] > 8 else None,
        })
    return {
        "label": label,
        "n_real": len(aligned),
        "all_complete": all(bool(e[2]) for e in aligned),
        "header_sample": aligned[0][1],
        "t_end": float(ts[-1]),
        "max_rel_dE_overall": float(dEs.max()),
        "final_max_rel_dE": float(dEs[:, -1].max()),
        "final_max_edge": float(ems[:, -1].max()),
        "final_m2_geom": float(10.0 ** mean_lm2[-1]),
        "final_P_geom": float(10.0 ** mean_lP[-1]),
        "final_h0_mean": float(h0s[:, -1].mean()),
        "final_zeta": float((10.0 ** mean_lP[-1]) / ((10.0 ** mean_lm2[-1]) ** (0.5 * dim))),
        "final_kurtosis": float(m4s[:, -1].mean() / (m2lin[:, -1].mean() ** 2)),
        "per_run": per_run,
        "windows": win_res,
        "curve": curve,
        "radial_profile": prof_out,
        "radial_profile_fits": fit_radial_profile(prof_out),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default="./.tmp/PC-015866")
    ap.add_argument("--out", default="submission/PC-015866/part1_summary.json")
    ap.add_argument("--allow-incomplete", action="store_true")
    args = ap.parse_args()
    b = args.base
    ai = args.allow_incomplete
    wins = [
        (1e2, 1e3), (1e3, 1e4), (1e4, 1e5), (1e5, 3.162e5), (3.162e5, 1e6),
        (1e5, 1e6), (3e5, 1e6), (1e6, 2e6), (1e6, 3e6), (1e6, 4e6),
        (1e6, 5e6), (1e6, 8e6), (1e6, 1e7), (2e6, 4e6), (2e6, 8e6), (3e6, 1e7),
    ]
    w30_all_1e6 = glob.glob(f"{b}/b1/W30_h030_r*.dat") + glob.glob(f"{b}/b2b/W30_h030_r[0-9]*.dat")
    groups = [
        ("b1_W30_h030_1e6", glob.glob(f"{b}/b1/W30_h030_r*.dat"), 3, False, None),
        ("W30_h030_all_1e6", w30_all_1e6, 3, False, 1e6),
        ("b1_W30_h015_1e6", glob.glob(f"{b}/b1/W30_h015_r*.dat"), 3, False, None),
        ("b1_W35_h040_1e6", glob.glob(f"{b}/b1/W35_h040_r*.dat"), 3, False, None),
        ("b1_W30_L3h025_1e6", glob.glob(f"{b}/b1/W30_L3h025_r*.dat"), 3, False, None),
        ("b1_W30_h150_ST_1e6", glob.glob(f"{b}/b1/W30_h150_r*.dat"), 3, False, None),
        ("b1_lin_W25_1e6", glob.glob(f"{b}/b1/lin_W25_r*.dat"), 3, False, None),
        ("b1_lin_W30_1e6", glob.glob(f"{b}/b1/lin_W30_r*.dat"), 3, False, None),
        ("b1_lin_W35_1e6", glob.glob(f"{b}/b1/lin_W35_r*.dat"), 3, False, None),
        ("b1_W30_h030_aba_1e6", glob.glob(f"{b}/b1/W30_h030_aba_r*.dat"), 3, False, None),
        ("b1_d2_W10_h005_1e6", glob.glob(f"{b}/b1/d2_W10_h005_r*.dat"), 2, False, None),
        ("b2_W30_h030_4e6", glob.glob(f"{b}/b2/W30_h030_4e6_r*.dat"), 3, ai, None),
        ("b2_W35_h035_all", glob.glob(f"{b}/b2/W35_h035_8e6_r*.dat"), 3, ai, None),
        ("b2_W35_h035_no_jump", [f"{b}/b2/W35_h035_8e6_r0.dat", f"{b}/b2/W35_h035_8e6_r2.dat"], 3, ai, None),
        ("b2_W35_h035_r1_jump", [f"{b}/b2/W35_h035_8e6_r1.dat"], 3, ai, None),
        ("b2_W30_L3h025_long", glob.glob(f"{b}/b2/W30_L3h025_3e6_r*.dat"), 3, ai, None),
        ("b2_W40_h030_all", glob.glob(f"{b}/b2/W40_h030_1e7_r*.dat"), 3, ai, None),
        ("b2_W40_h030_r0_long", [f"{b}/b2/W40_h030_1e7_r0.dat"], 3, ai, None),
        ("b2_W30_h030_aba_long", glob.glob(f"{b}/b2/W30_h030_aba_2e6_r*.dat"), 3, ai, None),
        ("b2_W30_sig4_long", glob.glob(f"{b}/b2/W30_sig4_5e6_r*.dat"), 3, ai, None),
        ("b2b_W30_h030_L49_1e6", glob.glob(f"{b}/b2b/W30_h030_L49_1e6.dat"), 3, False, None),
        ("b2b_W30_h030_s2_025_1e6", glob.glob(f"{b}/b2b/W30_h030_s2_025_1e6.dat"), 3, ai, None),
        ("b2b_W30_h030_s2_050_1e6", glob.glob(f"{b}/b2b/W30_h030_s2_050_1e6.dat"), 3, ai, None),
    ]
    summary = {"candidates": CANDIDATES, "groups": {}}
    for label, files, dim, allow_inc, t_cap in groups:
        if not files:
            continue
        res = summarize_group(label, files, wins, dim=dim, allow_incomplete=allow_inc, t_cap=t_cap)
        if res is not None:
            summary["groups"][label] = res
            last_w = list(res["windows"].items())[-1] if res["windows"] else (None, None)
            wstr = f"{last_w[0]}: {last_w[1]['alpha_m2']:.4f}" + (f"±{last_w[1]['alpha_m2_se']:.4f}" if last_w[1]["alpha_m2_se"] else "") if last_w[0] else "-"
            cflag = "DONE" if res["all_complete"] else "PART"
            print(f"{label:25s} {cflag} n={res['n_real']:2d} t={res['t_end']:.2e} m2={res['final_m2_geom']:6.2f} P={res['final_P_geom']:6.1f} dE={res['max_rel_dE_overall']:.1e} em={res['final_max_edge']:.1e} | {wstr}")

    # Shifted analysis for W35_h035_8e6_r1 (delayed escape around t_esc ~ 6.5e5)
    r1_path = f"{b}/b2/W35_h035_8e6_r1.dat"
    if os.path.exists(r1_path):
        d1, _, _, _ = load_run(r1_path)
        if d1 is not None and d1[-1, 0] > 2e6:
            shifted = {}
            for t_esc in [6.0e5, 6.5e5, 7.0e5]:
                m = d1[:, 0] >= 1.2e6
                sl = float(np.polyfit(np.log10(d1[m, 0] - t_esc), np.log10(d1[m, 1]), 1)[0])
                shifted[f"t_esc_{t_esc:.1e}"] = sl
            summary["W35_r1_delayed_escape"] = {
                "last_trapped_t": float(d1[d1[:, 5] > 0.5][-1, 0]),
                "first_escaped_t": float(d1[(d1[:, 0] > 5e5) & (d1[:, 5] < 0.05)][0, 0]),
                "t_end": float(d1[-1, 0]),
                "shifted_slopes_from_1.2e6": shifted,
            }

    # Same-realization dt / integrator convergence (seed=10000, L=37)
    conv_runs = [
        ("saba2c_dt0.25", f"{b}/b2b/W30_h030_s2_025_1e6.dat"),
        ("saba2c_dt0.40", f"{b}/b1/W30_h030_r0.dat"),
        ("saba2c_dt0.50", f"{b}/b2b/W30_h030_s2_050_1e6.dat"),
        ("aba864_dt0.70", f"{b}/b1/W30_h030_aba_r0.dat"),
    ]
    conv_out = {}
    for nm, path in conv_runs:
        if os.path.exists(path):
            d, _, meta, _ = load_run(path)
            if d is not None and len(d) > 5:
                ckpts = {}
                for t0 in [1e2, 1e3, 1e4, 1e5, 3e5, 5e5, 1e6]:
                    idx = int(np.argmin(np.abs(d[:, 0] - t0)))
                    if abs(d[idx, 0] - t0) / t0 < 0.15:
                        ckpts[f"{t0:.0e}"] = float(d[idx, 1])
                conv_out[nm] = {
                    "complete": bool(meta), "t_end": float(d[-1, 0]),
                    "max_rel_dE": float(d[:, 4].max()),
                    "edge_max_end": float(d[-1, 7]),
                    "checkpoints_m2": ckpts,
                }
    summary["same_realization_convergence_L37_seed10000"] = conv_out

    # Realization-count convergence for W30_h030 at t=1e6
    rc_files = sorted(glob.glob(f"{b}/b1/W30_h030_r*.dat")) + sorted(glob.glob(f"{b}/b2b/W30_h030_r[0-9]*.dat"))
    rc_done = []
    for f in rc_files:
        d, _, m, _ = load_run(f)
        if d is not None and m:
            rc_done.append(d[d[:, 0] <= 1e6 * 1.0001])
    if len(rc_done) >= 4:
        rc_out = {}
        ml = min(len(d) for d in rc_done)
        ts = rc_done[0][:ml, 0]
        lm2 = np.array([np.log10(d[:ml, 1] + 1e-30) for d in rc_done])
        lP = np.array([np.log10(d[:ml, 2] + 1e-30) for d in rc_done])
        for n_sub in [4, 8, len(rc_done)]:
            if n_sub <= len(rc_done):
                fw = fit_window(ts, lm2[:n_sub], lP[:n_sub], 3.162e5, 1e6)
                rc_out[f"n={n_sub}"] = {
                    "m2_1e6": float(10.0 ** lm2[:n_sub, -1].mean()),
                    "alpha_3.16e5_1e6": fw["alpha_m2"],
                    "se": fw["alpha_m2_se"],
                }
        summary["realization_convergence_W30_h030_1e6"] = rc_out

    # DDNLS Y4 cross-check
    dd_files = sorted(glob.glob(f"{b}/b2b/ddnls_W30_b3_y4_r*.dat"))
    dd_done = [load_run(f) for f in dd_files]
    dd_done = [x for x in dd_done if x[0] is not None and x[2]]
    if dd_done:
        minlen = min(len(x[0]) for x in dd_done)
        ts = dd_done[0][0][:minlen, 0]
        lm2 = np.mean([np.log10(x[0][:minlen, 1] + 1e-30) for x in dd_done], axis=0)
        lP = np.mean([np.log10(x[0][:minlen, 2] + 1e-30) for x in dd_done], axis=0)
        summary["ddnls_W30_b3_y4"] = {
            "n_real": len(dd_done), "t_end": float(ts[-1]),
            "final_m2_geom": float(10.0 ** lm2[-1]), "final_P_geom": float(10.0 ** lP[-1]),
            "max_dH": float(max(x[0][:minlen, 3].max() for x in dd_done)),
            "max_dS": float(max(x[0][:minlen, 4].max() for x in dd_done)),
            "slope_1e3_1e4": float(np.polyfit(np.log10(ts[ts >= 1e3]), lm2[ts >= 1e3], 1)[0]),
            "per_run_m2_end": [float(x[0][minlen - 1, 1]) for x in dd_done],
        }
        print(f"ddnls_W30_b3_y4           DONE n={len(dd_done):2d} t={ts[-1]:.2e} m2={10**lm2[-1]:6.2f} P={10**lP[-1]:6.1f} dH={summary['ddnls_W30_b3_y4']['max_dH']:.1e} dS={summary['ddnls_W30_b3_y4']['max_dS']:.1e} | a[1e3,1e4]={summary['ddnls_W30_b3_y4']['slope_1e3_1e4']:.4f}")

    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    with open(args.out, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"Wrote {args.out}")


if __name__ == "__main__":
    main()
