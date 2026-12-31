#!/usr/bin/env python3
"""Reproduce all auxiliary diagnostic checks reported in solution.md from data/ and results_summary.json.

Usage (from this submission directory):
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 verify_auxiliary_checks.py \
        --data-dir data --out-dir .
"""
import argparse
import glob
import json
import os
import sys
import numpy as np
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analyze_enso_amoc as A


def greedy_peak_events(anom, thresh, positive=True, min_sep=9):
    """Greedy peak-separation event counter (peaks sorted by magnitude, excluding +/- min_sep mo)."""
    x = np.asarray(anom, dtype=np.float64)
    hits = np.where(((x > thresh) if positive else (x < -abs(thresh))) & np.isfinite(x))[0]
    if len(hits) == 0:
        return []
    order = hits[np.argsort(-x[hits] if positive else x[hits])]
    selected = []
    for idx in order:
        if all(abs(idx - s) > min_sep for s in selected):
            selected.append(int(idx))
    selected.sort()
    return [(i, float(x[i])) for i in selected]


def anomalies_detrend_first(x):
    """Linear detrend first, then remove 12-month climatology (order-sensitivity check)."""
    x, _ = A.make_full_years(x)
    t = np.arange(len(x), dtype=np.float64)
    ok = np.isfinite(x)
    c = np.polyfit(t[ok], x[ok], 1)
    xd = x - np.polyval(c, t)
    x2 = xd.reshape(-1, 12)
    clim = np.nanmean(x2, axis=0)
    a = (x2 - clim).ravel()
    return a - np.nanmean(a)


def spring_lag1_r(anom):
    """Mean calendar-month lag-1 correlation across Mar->Apr, Apr->May, May->Jun (0-indexed 2->3, 3->4, 4->5)."""
    a2 = anom.reshape(-1, 12)
    corrs = [float(np.corrcoef(a2[:, m], a2[:, m + 1])[0, 1]) for m in (2, 3, 4)]
    return float(np.mean(corrs)), corrs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", required=True)
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args()
    D, O = args.data_dir, args.out_dir
    with open(os.path.join(O, "results_summary.json")) as f:
        r = json.load(f)

    print("=== 1. DATA INTEGRITY & SOURCE_URLS COMPLETENESS CHECK ===")
    npz_paths = sorted(glob.glob(os.path.join(D, "*.npz")))
    urls_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "source_urls.json")
    if os.path.exists(urls_path):
        with open(urls_path) as f:
            urls = json.load(f)
        present = {os.path.basename(p) for p in npz_paths}
        missing = [k for k in urls if (k.replace("/", "__") + ".npz") not in present]
        print(f"  source_urls.json keys: {len(urls)}, missing in data/: {len(missing)} {missing}")
    nan_issues = []
    time_issues = []
    for p in npz_paths:
        bn_p = os.path.basename(p)
        d = np.load(p, allow_pickle=False)
        if "time_yr" in d.files:
            dt = np.diff(d["time_yr"])
            med_dt = float(np.median(dt))
            if not np.all(dt > 0) or float(np.max(dt)) > 1.5 * med_dt or float(np.min(dt)) < 0.5 * med_dt:
                time_issues.append(bn_p)
        for k in d.files:
            if k.startswith("box_") or k in ("26p5N", "35N", "45N", "eq", "pac_pr_lat"):
                arr = d[k]
                if arr.dtype.kind in ("f", "i") and np.any(~np.isfinite(arr)):
                    nan_issues.append((bn_p, k, int(np.sum(~np.isfinite(arr)))))
    tot_mb = sum(os.path.getsize(p) for p in npz_paths) / 1e6
    max_mb = max((os.path.getsize(p) for p in npz_paths), default=0) / 1e6
    sst_tp_ok = 0
    for p in npz_paths:
        bn = os.path.basename(p)
        if bn.endswith("__tos.npz") or bn.endswith("__ts.npz"):
            tp_arr = A.get_tp_array(np.load(p, allow_pickle=False))
            assert tp_arr.ndim == 3 and np.any(np.isfinite(tp_arr)), f"Invalid tp in {bn}"
            sst_tp_ok += 1
    print(f"  Total .npz files: {len(npz_paths)} ({tot_mb:.2f} MB, max file {max_mb:.2f} MB), NaN issues: {len(nan_issues)}, time-axis issues: {len(time_issues)}, SST tp grids decoded: {sst_tp_ok}")
    if os.path.exists(urls_path):
        assert len(missing) == 0, f"Missing {len(missing)} .npz files from data/: {missing}"
    assert len(nan_issues) == 0, f"Found NaNs in primary arrays: {nan_issues}"
    assert len(time_issues) == 0, f"Found irregular/non-monotonic time axes: {time_issues}"
    assert sst_tp_ok == 13, f"Expected 13 SST files with valid tp grids, found {sst_tp_ok}"

    print("\n=== 2. DESEASONALIZED Amon/ts vs Omon/tos CROSS-CHECK ===")
    for mod, kts, ktos in [("MM", "MM/u03-hos/ts", "MM/u03-hos/tos_chk"), ("LL", "LL/u03-hos/ts", "LL/u03-hos/tos")]:
        a, b = A.load_npz(D, kts), A.load_npz(D, ktos)
        n = min(len(a["time_yr"]), len(b["time_yr"]))
        for bn in ("nino12", "nino3", "nino34", "nino4"):
            xa, _, sca = A.anomalies(np.asarray(a[f"box_{bn}"][:n], float), "lin")
            ya, _, scb = A.anomalies(np.asarray(b[f"box_{bn}"][:n], float), "lin")
            ra = float(np.corrcoef(xa, ya)[0, 1])
            print(f"  {mod} {bn:6s}: n={n:4d} r_anom={ra:.5f} seas_ts={sca:.3f}C seas_tos={scb:.3f}C")

    print("\n=== 3. piControl ANNUAL-MEAN DRIFTS (per century) ===")
    for mc, sv in [("MM", "ts"), ("LL", "tos"), ("ECE", "tos")]:
        ds = A.load_npz(D, f"{mc}/piCtrl/{sv}")
        for bn in ("glob", "nino3"):
            x = A.annual_mean(np.asarray(ds[f"box_{bn}"], float))
            slope = float(np.polyfit(np.arange(len(x), dtype=float) / 100.0, x, 1)[0])
            print(f"  {mc:3s} piCtrl {bn:6s}: {slope:+.3f} C/cent")
        am = A.load_npz(D, f"{mc}/piCtrl/msftyz")
        if am is not None:
            x = A.annual_mean(np.asarray(am["26p5N"], float))
            slope = float(np.polyfit(np.arange(len(x), dtype=float) / 100.0, x, 1)[0])
            print(f"  {mc:3s} piCtrl AMOC  : {slope:+.3f} Sv/cent")

    print("\n=== 4. MULTIPLE-TESTING (BONFERRONI / HOLM / BH-FDR) SUMMARY (Niño-3 & Niño-3.4) ===")
    primary_wins = {"u03-y31_100", "u03-y51_100", "r50-full"}
    rows = []
    for mc in ("MM", "LL", "ECE"):
        for wn, w in r["models"][mc]["windows"].items():
            if wn == "piCtrl":
                continue
            for idx in ("nino3", "nino34"):
                d = w["indices"][idx]
                rows.append((d["p_vs_ctrl_null"], mc, wn, idx, d["ratio"], d["ratio_ci95"]))
    rows.sort()
    n_all = len(rows)
    n_prim = sum(1 for row in rows if row[2] in primary_wins)
    n_u03 = sum(1 for row in rows if row[2] == "u03-y31_100")
    print(f"  Test families: u03-y31_100={n_u03}, primary={n_prim}, all={n_all}")
    for fam_name, fam_rows in [
        ("u03-y31_100 (m=6)", [x for x in rows if x[2] == "u03-y31_100"]),
        ("primary (m=18)", [x for x in rows if x[2] in primary_wins]),
        ("all non-piCtrl (m=42)", rows),
    ]:
        fam_rows = sorted(fam_rows)
        m = len(fam_rows)
        pvals = np.array([x[0] for x in fam_rows], dtype=float)
        holm = np.minimum(1.0, np.maximum.accumulate(pvals * np.arange(m, 0, -1)))
        bh = np.minimum(1.0, np.minimum.accumulate((pvals * m / np.arange(1, m + 1))[::-1])[::-1])
        print(f"  [{fam_name}]")
        for i in range(min(5, m)):
            p, mc, wn, idx, rat, ci = fam_rows[i]
            print(f"    {mc:3s} {wn:12s} {idx:6s}: r={rat:.3f} [{ci[0]:.2f},{ci[1]:.2f}] p={p:.5f} | bonf={min(1.0, p*m):.4f} holm={holm[i]:.4f} bh={bh[i]:.4f}")

    print("\n=== 5. EXTREME-EVENT SENSITIVITY, SKEWNESS & DJF NEAR-MISSES ===")
    # MM DJF & >2 sigma_own & La Nina
    mm_ctrl_n3, _, _ = A.anomalies(A.load_npz(D, "MM/piCtrl/ts")["box_nino3"], "lin")
    mm_r50_n3, _, _ = A.anomalies(A.load_npz(D, "MM/u03-r50/ts")["box_nino3"], "lin")
    mm_u03_n3, _, _ = A.anomalies(A.load_npz(D, "MM/u03-hos/ts")["box_nino3"][360:1200], "lin")
    djf_c = A.djf_mean(mm_ctrl_n3)
    djf_r = A.djf_mean(mm_r50_n3)
    print(f"  MM DJF > +1.5C: piCtrl={np.sum(djf_c > 1.5)}/{len(djf_c)} ({np.sum(djf_c > 1.5)*100/len(djf_c):.1f}/c), r50={np.sum(djf_r > 1.5)}/{len(djf_r)} ({np.sum(djf_r > 1.5)*100/len(djf_r):.1f}/c)")
    print(f"  MM DJF > +2.0C: piCtrl={np.sum(djf_c > 2.0)}/{len(djf_c)} ({np.sum(djf_c > 2.0)*100/len(djf_c):.1f}/c), r50={np.sum(djf_r > 2.0)}/{len(djf_r)} ({np.sum(djf_r > 2.0)*100/len(djf_r):.1f}/c)")
    near = sorted(djf_r[(djf_r >= 1.9) & (djf_r <= 2.0)])
    print(f"  MM r50 DJF near-misses [1.9, 2.0]C: {[round(float(v), 3) for v in near]}")

    # MM > 2 sigma_own
    kc_so = r["models"]["MM"]["windows"]["piCtrl"]["events"]["nino3"]["el_gt_2p0sO"]["count"]
    kr_so = r["models"]["MM"]["windows"]["r50-full"]["events"]["nino3"]["el_gt_2p0sO"]["count"]
    p_so = stats.binomtest(kr_so, kr_so + kc_so, p=100.0 / 600.0).pvalue
    rr_so = (kr_so / 100.0) / (kc_so / 500.0)
    print(f"  MM r50 > +2.0 sigma_own: {kr_so}/100y vs {kc_so}/500y, RR={rr_so:.2f}, exact_p={p_so:.3f}")
    for wn in ("piCtrl", "u03-y31_100", "r50-full"):
        w = r["models"]["MM"]["windows"][wn]
        print(f"  MM {wn:12s}: skew={w['indices']['nino3']['skew']:+.3f}, La<-2C={w['events']['nino3']['la_lt_m2p0C']['per_100yr']:.1f}/c")

    # LL u03-y51_100 > +1.5C
    kc_ll = r["models"]["LL"]["windows"]["piCtrl"]["events"]["nino3"]["el_gt_1p5C"]["count"]
    ks_ll = r["models"]["LL"]["windows"]["u03-y51_100"]["events"]["nino3"]["el_gt_1p5C"]["count"]
    p_ll = stats.binomtest(ks_ll, ks_ll + kc_ll, p=50.0 / 550.0).pvalue
    print(f"  LL u03-y51_100 > +1.5C: {ks_ll}/50y ({ks_ll*2:.1f}/c) vs {kc_ll}/500y ({kc_ll/5:.1f}/c), exact_p={p_ll:.3f}")

    # ECE u03-y31_100 near-threshold 1.997 C event & detrend-first sensitivity
    ece_u03_raw = np.asarray(A.load_npz(D, "ECE/u03-hos/tos")["box_nino3"][360:1200], float)
    ece_a_cl, _, _ = A.anomalies(ece_u03_raw, "lin")
    ece_a_dc = anomalies_detrend_first(ece_u03_raw)
    ev_cl = A.distinct_events(ece_a_cl, 1.9, True, 9)
    ev_dc = A.distinct_events(ece_a_dc, 1.9, True, 9)
    print(f"  ECE u03-y31_100 peaks > 1.9C (clim->detrend): {[(i, round(v, 3)) for i, v in ev_cl]} (n>2C={sum(v>2.0 for _,v in ev_cl)})")
    print(f"  ECE u03-y31_100 peaks > 1.9C (detrend->clim): {[(i, round(v, 3)) for i, v in ev_dc]} (n>2C={sum(v>2.0 for _,v in ev_dc)})")
    print(f"  ECE Niño-3 skew: piCtrl={r['models']['ECE']['windows']['piCtrl']['indices']['nino3']['skew']:+.3f}, u03-y31_100={r['models']['ECE']['windows']['u03-y31_100']['indices']['nino3']['skew']:+.3f}")

    # Event separation sensitivity (min_sep = 6, 9, 12) across all primary/control windows + greedy in LL piCtrl
    ll_ctrl_n3, _, _ = A.anomalies(A.load_npz(D, "LL/piCtrl/tos")["box_nino3"], "lin")
    print("  LL piCtrl > +2.0C sequential min_sep=6/9/12:", [len(A.distinct_events(ll_ctrl_n3, 2.0, True, ms)) for ms in (6, 9, 12)])
    print("  LL piCtrl > +2.0C greedy     min_sep=6/9/12:", [len(greedy_peak_events(ll_ctrl_n3, 2.0, True, ms)) for ms in (6, 9, 12)])
    all_sep_specs = [
        ("MM", "ts", [("piCtrl", "piCtrl", slice(None)), ("g01-y31_100", "g01-hos", slice(360, 1200)), ("u03-y1_30", "u03-hos", slice(0, 360)), ("u03-y31_100", "u03-hos", slice(360, 1200)), ("u03-y51_100", "u03-hos", slice(600, 1200)), ("r50-full", "u03-r50", slice(0, 1200)), ("r50-y1_50", "u03-r50", slice(0, 600)), ("r50-y51_100", "u03-r50", slice(600, 1200))]),
        ("LL", "tos", [("piCtrl", "piCtrl", slice(None)), ("g01-y31_99", "g01-hos", slice(360, 1188)), ("u03-y1_30", "u03-hos", slice(0, 360)), ("u03-y31_100", "u03-hos", slice(360, 1200)), ("u03-y51_100", "u03-hos", slice(600, 1200)), ("r50-full", "u03-r50", slice(0, 792)), ("r50-y1_33", "u03-r50", slice(0, 396)), ("r50-y34_66", "u03-r50", slice(396, 792))]),
        ("ECE", "tos", [("piCtrl", "piCtrl", slice(None)), ("g01-y1_50", "g01-hos", slice(0, 600)), ("u03-y1_30", "u03-hos", slice(0, 360)), ("u03-y31_100", "u03-hos", slice(360, 1200)), ("u03-y51_100", "u03-hos", slice(600, 1200)), ("r50-full", "u03-r50", slice(0, 1200)), ("r50-y1_50", "u03-r50", slice(0, 600)), ("r50-y51_100", "u03-r50", slice(600, 1200))]),
    ]
    n_var = 0
    for mc, sv, wlist in all_sep_specs:
        for wn, exp, sl in wlist:
            aa, _, _ = A.anomalies(A.load_npz(D, f"{mc}/{exp}/{sv}")["box_nino3"][sl], "lin")
            cs = [len(A.distinct_events(aa, 2.0, True, ms)) for ms in (6, 9, 12)]
            if len(set(cs)) > 1:
                n_var += 1
                print(f"  [VARIES] {mc} {wn}: {cs}")
    print(f"  Sequential distinct_events (> +2.0C) min_sep=6/9/12 invariance across all 24 windows: {24 - n_var}/24 invariant")

    print("\n=== 6. BOREAL-SPRING SEASONAL COLLAPSE & r(MAM) PERSISTENCE ===")
    mm_ctrl_n34 = np.asarray(A.load_npz(D, "MM/piCtrl/ts")["box_nino34"], float)
    sc_100 = [A.anomalies(mm_ctrl_n34[y*12:(y+100)*12], "lin")[2] for y in range(0, 500, 100)]
    print(f"  MM piCtrl 100-yr N3.4 seas_amp blocks: {[round(v, 3) for v in sc_100]} (range [{min(sc_100):.2f}, {max(sc_100):.2f}])")
    for mc, sv in [("MM", "ts"), ("LL", "tos"), ("ECE", "tos")]:
        c_clim = np.array(r["models"][mc]["windows"]["piCtrl"]["seasonal"]["nino34"]["clim_12"])
        u_clim = np.array(r["models"][mc]["windows"]["u03-y51_100"]["seasonal"]["nino34"]["clim_12"])
        d = u_clim - c_clim
        ac3, _, _ = A.anomalies(A.load_npz(D, f"{mc}/piCtrl/{sv}")["box_nino3"], "lin")
        au3, _, _ = A.anomalies(A.load_npz(D, f"{mc}/u03-hos/{sv}")["box_nino3"][600:1200], "lin")
        rc3, _ = spring_lag1_r(ac3)
        ru3, _ = spring_lag1_r(au3)
        ac34, _, _ = A.anomalies(A.load_npz(D, f"{mc}/piCtrl/{sv}")["box_nino34"], "lin")
        au34, _, _ = A.anomalies(A.load_npz(D, f"{mc}/u03-hos/{sv}")["box_nino34"][600:1200], "lin")
        rc34, _ = spring_lag1_r(ac34)
        ru34, _ = spring_lag1_r(au34)
        print(f"  {mc:3s}: dSST Mar={d[2]:+.2f} Apr={d[3]:+.2f} Aug-Oct=[{d[7]:+.2f},{d[8]:+.2f},{d[9]:+.2f}] | r(MAM) N3: {rc3:.3f}->{ru3:.3f}, N3.4: {rc34:.3f}->{ru34:.3f}")

    print("\n=== 7. MM u03-hos 20-YR DECADAL BREAKDOWN ===")
    mm_u03_ts = A.load_npz(D, "MM/u03-hos/ts")
    mm_u03_am = A.load_npz(D, "MM/u03-hos/msftyz")
    for y0 in range(0, 100, 20):
        sl = slice(y0 * 12, (y0 + 20) * 12)
        am_m = float(np.nanmean(mm_u03_am["26p5N"][sl]))
        a3, _, _ = A.anomalies(mm_u03_ts["box_nino3"][sl], "lin")
        _, _, sc34 = A.anomalies(mm_u03_ts["box_nino34"][sl], "lin")
        print(f"  y{y0+1:2d}-{y0+20:3d}: AMOC={am_m:5.2f} Sv, N3_std={np.nanstd(a3, ddof=1):.3f}C, N3.4_seas={sc34:.2f}C")

    print("\n=== 8. ECE AR(1) NIÑO-3.4 & SPNA SUB-WINDOWS ===")
    ac34 = r["models"]["ECE"]["windows"]["piCtrl"]["ar1"]["nino34"]
    au34 = r["models"]["ECE"]["windows"]["u03-y31_100"]["ar1"]["nino34"]
    pf = np.sqrt((1.0 - ac34["r1"]**2) / (1.0 - au34["r1"]**2))
    print(f"  ECE N3.4 AR(1) u03-y31_100: tau {ac34['tau_mo']:.1f} -> {au34['tau_mo']:.1f} mo, pers_fac={pf:.3f}")
    ece_u = A.load_npz(D, "ECE/u03-hos/tos")["box_spna"]
    ece_r = A.load_npz(D, "ECE/u03-r50/tos")["box_spna"]
    print(f"  ECE SPNA y81-100: u03-hos={np.nanmean(ece_u[960:1200]):.2f}C, u03-r50={np.nanmean(ece_r[960:1200]):.2f}C")

    print("\n=== 9. MEAN-STATE SHIFTS, MECHANISM REGRESSIONS & LL D20 (Sec. 3.4) ===")
    for mc, wns in [("MM", ["piCtrl", "u03-y31_100", "u03-y51_100", "r50-full"]),
                    ("LL", ["piCtrl", "u03-y51_100", "r50-full"]),
                    ("ECE", ["piCtrl", "u03-y31_100", "u03-y51_100", "r50-y51_100"])]:
        wc = r["models"][mc]["windows"]["piCtrl"]
        msc, mc0 = wc["mean_state"], wc["mechanisms"]
        for wn in wns:
            w = r["models"][mc]["windows"][wn]
            ms, m = w["mean_state"], w["mechanisms"]
            d_eq = ms["sst_eq_pac"] - msc["sst_eq_pac"]
            d_we = ms["sst_grad_we"] - msc["sst_grad_we"]
            d_itcz = m.get("itcz_pac_lat_deg", np.nan) - mc0.get("itcz_pac_lat_deg", np.nan)
            d_zt = m.get("zos_tilt_we_m_mean", np.nan) - mc0.get("zos_tilt_we_m_mean", np.nan)
            r_zn = m.get("reg_zos_e_on_nino3", {}).get("slope", np.nan)
            r_nz = m.get("reg_nino3_on_zos_e", {}).get("slope", np.nan)
            r_pr = m.get("reg_pr_nino3_on_nino3", {}).get("slope", np.nan)
            r_sw = m.get("reg_sfcWind_ep_c_on_nino3", {}).get("slope", np.nan)
            r_tu = m.get("reg_tauuo_ep_c_on_nino3_ann", {}).get("slope", np.nan)
            print(f"  {mc:3s} {wn:12s}: dEqPac={d_eq:+.2f} d(W-E)={d_we:+.2f} dITCZ={d_itcz:+.2f} dZosT={d_zt:+.4f} zosE/N3={r_zn:.4f} N3/zosE={r_nz:.2f} pr/N3={r_pr:+.3f} swC/N3={r_sw:+.3f} tauC/N3={r_tu:+.4f}")
    for wn in ("u03-y51_100", "r50-full"):
        m = r["models"]["LL"]["windows"][wn]["mechanisms"]
        print(f"  LL {wn:12s} D20: d20_e={m['d20_e_m_mean']:.1f}m strat={m['strat_nino3_C']:.2f}C d(D20_e)/d(N3)={m['reg_d20_e_on_nino3_ann']['slope']:+.2f} m/C")

    print("\n=== 10. SST tp COMPACT SVD VARIANCE RETENTION CHECK ===")
    retained_vals = []
    for p in npz_paths:
        bn = os.path.basename(p)
        if not (bn.endswith("__tos.npz") or bn.endswith("__ts.npz")):
            continue
        d = np.load(p, allow_pickle=False)
        if "tp_Us_q" in d.files:
            Us = d["tp_Us_q"].T.astype(np.float64) * float(d["tp_Us_scale"])
            frac = float(np.sum(Us ** 2) / float(d["tp_total_ss"]))
            retained_vals.append(frac)
            assert frac > 0.90, f"Low SVD retention in {bn}: {frac:.4f}"
    if retained_vals:
        print(f"  Compact rank-40 SVD SST files: {len(retained_vals)}, retained gridded variance range: {100*min(retained_vals):.2f}% - {100*max(retained_vals):.2f}%")


if __name__ == "__main__":
    main()
