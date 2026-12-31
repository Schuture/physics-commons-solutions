#!/usr/bin/env python3
"""Final merged statistical analyzer for PC-003907:
Merges main2d + saved2d4k (2D harmonic N=1024, 4096), saved3d + extra3d (3D harmonic N=1000, 4000),
hertz2d (2D Hertzian alpha=2.5 N=1024), and spring_bias_2d4k (halo-free Stage-2 catalog).
Computes bootstrap (2000 resamples) power-law fits with 95% CIs, ensemble-averaged radial profiles
(Shimada xi1,xi2,xi3 & Richard xi_pi), hybridization subspace projections, Kapteijns Eq.(15-16)
checks, anharmonicity universality, contact-breaking dU(s) breakdown, and convergence diagnostics."""
import csv, json, math, os, sys
import numpy as np
from scipy import stats

WORKDIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, WORKDIR)
import analyze_all as aa

def read_dedup(paths, key_fn):
    out = []
    seen = set()
    for p in paths:
        if not os.path.exists(p): continue
        for r in aa.read_csv(p):
            k = key_fn(r)
            if k in seen: continue
            seen.add(k)
            out.append(r)
    return out

def analyze_spring_bias(path):
    rows = aa.read_csv(path)
    if not rows: return None
    pts = sorted({float(r["pt"]) for r in rows}, reverse=True)
    tbl = []
    for pt in pts:
        sub_q = [r for r in rows if float(r["pt"]) == pt and r["kind"] == "quartic"]
        sub_c = [r for r in rows if float(r["pt"]) == pt and r["kind"] == "cubic"]
        if not sub_q and not sub_c: continue
        dz = float(np.median(aa.col(sub_q + sub_c, "dz_iso")))
        wmin = float(np.median(aa.col(sub_q + sub_c, "w_min")))
        rec = dict(pt=pt, dz_iso=dz, w_min=wmin,
                   n_q=len(sub_q), n_c=len(sub_c))
        for tag, sub in [("q", sub_q), ("c", sub_c)]:
            if sub:
                rec[f"n_seeds_{tag}"] = len({int(r["seed"]) for r in sub})
                rec[f"w_{tag}_raw"] = float(np.nanmedian(aa.col(sub, "w_raw")))
                rec[f"w_{tag}_mean"] = float(np.nanmean(aa.col(sub, "w_raw")))
                rec[f"w_{tag}_unb"] = float(np.nanmedian(aa.col(sub, "w_unb")))
                rec[f"Ne_{tag}_raw"] = float(np.nanmedian(aa.col(sub, "Ne_raw")))
                rec[f"xi1_{tag}_raw"] = float(np.nanmedian(aa.col(sub, "xi1_raw")))
                rec[f"ov_unb_{tag}"] = float(np.nanmedian(aa.col(sub, "ov_unb")))
                rec[f"n_spr_{tag}"] = float(np.nanmedian(aa.col(sub, "n_springs")))
                rec[f"ok_unb_{tag}"] = float(np.nanmean(aa.col(sub, "ok_unb")))
                rec[f"n_spr0_{tag}"] = int(np.sum(aa.col(sub, "n_springs") == 0))
                rec[f"n_ovunb99_{tag}"] = int(np.sum(aa.col(sub, "ov_unb") >= 0.99))
                ovh0 = aa.col(sub, "ov_h0")
                if np.any(np.isfinite(ovh0)):
                    rec[f"ov_h0_{tag}"] = float(np.nanmedian(ovh0))
        tbl.append(rec)
    # Fits in unjamming window dz_iso <= 0.35
    dz_a = np.array([r["dz_iso"] for r in tbl])
    m = dz_a <= 0.35
    fits = {}
    for fk in ["w_min", "w_q_raw", "w_q_mean", "w_q_unb", "w_c_raw", "w_c_mean", "w_c_unb", "Ne_q_raw", "Ne_c_raw", "xi1_q_raw", "xi1_c_raw"]:
        y = np.array([r.get(fk, np.nan) for r in tbl])
        if np.sum(m & np.isfinite(y) & (y > 0)) >= 3:
            fits[f"{fk}_vs_dz"] = aa.boot_fit(dz_a[m], y[m])
    # Also broader fit dz_iso <= 1.0
    m2 = dz_a <= 1.0
    for fk in ["w_q_raw", "w_q_unb", "w_c_raw", "w_c_unb", "w_min", "xi1_q_raw", "xi1_c_raw"]:
        y = np.array([r.get(fk, np.nan) for r in tbl])
        if np.sum(m2 & np.isfinite(y) & (y > 0)) >= 3:
            fits[f"{fk}_vs_dz_le1"] = aa.boot_fit(dz_a[m2], y[m2])
    return dict(table=tbl, fits=fits)


def analyze_hybrid_parent(path):
    """Analyze deduplicated parent-link and within-packing control test CSV."""
    rows = aa.read_csv(path)
    if not rows:
        return None

    def _arr(sub, k):
        return aa.col(sub, k)

    def _wilc_gt(a, b):
        m = np.isfinite(a) & np.isfinite(b)
        n = int(np.sum(m))
        if n < 3:
            return None, n
        if np.allclose(a[m], b[m]):
            return 1.0, n
        return float(stats.wilcoxon(a[m], b[m], alternative="greater").pvalue), n

    def _binom_gt(k, n, p0):
        if n <= 0:
            return None
        return float(stats.binomtest(int(k), int(n), p0, alternative="greater").pvalue)

    def _med(a):
        v = a[np.isfinite(a)]
        return float(np.median(v)) if len(v) else None

    def _iqr(a):
        v = a[np.isfinite(a)]
        return [float(np.percentile(v, 25)), float(np.percentile(v, 75))] if len(v) else [None, None]

    def _summarize_bin(sub):
        n = len(sub)
        ov = _arr(sub, "ov_own")
        o3 = _arr(sub, "ctrl_other3_med")
        o6 = _arr(sub, "ctrl_other6_med")
        fn = _arr(sub, "ctrl_freq_near_ov")
        sw = _arr(sub, "ctrl_swap_ov_med")
        dp = _arr(sub, "ctrl_dip_ov_med")
        s6 = _arr(sub, "sub6")
        s12 = _arr(sub, "sub12")
        sw_s6 = _arr(sub, "ctrl_swap_sub6_med")
        dp_s6 = _arr(sub, "ctrl_dip_sub6_med")
        r3 = _arr(sub, "rank3")
        r6 = _arr(sub, "rank6")
        r12 = _arr(sub, "rank12")
        ner = _arr(sub, "Ne_ratio")
        c80 = _arr(sub, "core80_cos_own")
        c80_fn = _arr(sub, "core80_cos_freqnear")
        c80_sw = _arr(sub, "core80_cos_swap_med")
        c80_dp = _arr(sub, "core80_cos_dip_med")
        e80 = _arr(sub, "core80_enrich_own")
        e80_fn = _arr(sub, "core80_enrich_freqnear")
        e80_sw = _arr(sub, "core80_enrich_swap_med")
        npw = _arr(sub, "nonpw16_ov_own")
        npw_fn = _arr(sub, "nonpw16_ov_freqnear")
        npw_sw = _arr(sub, "nonpw16_ov_swap_med")
        npw_dp = _arr(sub, "nonpw16_ov_dip_med")
        pw16 = _arr(sub, "psi_pw16_wt")

        p_o6, _ = _wilc_gt(ov, o6)
        p_fn, _ = _wilc_gt(ov, fn)
        p_sw, n_sw = _wilc_gt(ov, sw)
        p_dp, n_dp = _wilc_gt(ov, dp)
        p_c80_fn, _ = _wilc_gt(c80, c80_fn)
        p_c80_sw, n_c80_sw = _wilc_gt(c80, c80_sw)
        p_npw_fn, _ = _wilc_gt(npw, npw_fn)
        p_npw_sw, n_npw_sw = _wilc_gt(npw, npw_sw)
        k1_3 = int(np.sum(r3 == 1))
        k1_6 = int(np.sum(r6 == 1))
        k1_12 = int(np.sum(r12 == 1))
        return dict(
            n=n,
            ov_own=_med(ov), ov_own_iqr=_iqr(ov),
            ctrl_other3_med=_med(o3),
            ctrl_other6_med=_med(o6), p_wilc_other6=p_o6,
            ctrl_freq_near_ov=_med(fn), p_wilc_freq_near=p_fn,
            ctrl_swap_ov_med=_med(sw), n_swap=n_sw, p_wilc_swap=p_sw,
            ctrl_dip_ov_med=_med(dp), n_dip=n_dp, p_wilc_dip=p_dp,
            top1_in_3=k1_3, top1_in_3_frac=k1_3 / n,
            top1_in_6=k1_6, top1_in_6_frac=k1_6 / n, p_binom_in6=_binom_gt(k1_6, n, 1.0 / 6.0),
            top1_in_12=k1_12, top1_in_12_frac=k1_12 / n, p_binom_in12=_binom_gt(k1_12, n, 1.0 / 12.0),
            Ne_ratio=_med(ner),
            sub6=_med(s6), ctrl_swap_sub6_med=_med(sw_s6), ctrl_dip_sub6_med=_med(dp_s6),
            sub12=_med(s12), psi_pw16_wt=_med(pw16),
            core80_cos_own=_med(c80),
            core80_cos_freqnear=_med(c80_fn), p_wilc_core80_fn=p_c80_fn,
            core80_cos_swap_med=_med(c80_sw), n_c80_swap=n_c80_sw, p_wilc_core80_sw=p_c80_sw,
            core80_cos_dip_med=_med(c80_dp),
            core80_enrich_own=_med(e80), core80_enrich_freqnear=_med(e80_fn), core80_enrich_swap_med=_med(e80_sw),
            nonpw16_ov_own=_med(npw),
            nonpw16_ov_freqnear=_med(npw_fn), p_wilc_nonpw16_fn=p_npw_fn,
            nonpw16_ov_swap_med=_med(npw_sw), n_npw16_swap=n_npw_sw, p_wilc_nonpw16_sw=p_npw_sw,
            nonpw16_ov_dip_med=_med(npw_dp),
        )

    out = {}
    edges = [(0.0, 0.5), (0.5, 0.8), (0.8, 1.0), (1.0, 100.0)]
    for scope_name, scope_rows in [
        ("main2d", [r for r in rows if r["source"] == "main2d"]),
        ("archive4k", [r for r in rows if r["source"] == "archive4k"]),
        ("pooled", rows),
    ]:
        pks = {(r["source"], int(r["N"]), int(r["seed"]), float(r["p_target"])) for r in scope_rows}
        sc = dict(n_packings=len(pks), n_rows=len(scope_rows), kinds={})
        for kind in ("quartic", "cubic", "phm"):
            krows = [r for r in scope_rows if r["kind"] == kind and r["w_over_wph1"] not in ("", "nan")]
            raw80 = [r for r in krows if 0.80 <= float(r["w_over_wph1"]) < 1.00]
            sh80 = [r for r in raw80 if int(r["cluster_size"]) > 1]
            hi_oth = [r for r in sh80 if float(r["best_seed_ov"]) > float(r["ov_own"]) + 1e-12]
            dup80 = [r for r in raw80 if int(r["is_first_discovery"]) == 0]
            dup_gen = [r for r in dup80 if float(r["ov_own"]) >= 0.30]
            dup_cap = [r for r in dup80 if float(r["ov_own"]) < 0.30]
            sharing80 = dict(
                n_raw=len(raw80), n_shared=len(sh80), n_higher_other=len(hi_oth),
                n_unshared=sum(int(r["is_unshared"]) == 1 for r in raw80),
                n_first_discovery=sum(int(r["is_first_discovery"]) == 1 for r in raw80),
                n_duplicates=len(dup80),
                n_dup_genuine_ov_ge_030=len(dup_gen),
                n_dup_basin_capture_ov_lt_030=len(dup_cap),
            )
            subsets = {}
            for sname, sfn in [
                ("first_discovery", lambda r: int(r["is_first_discovery"]) == 1),
                ("unshared", lambda r: int(r["is_unshared"]) == 1),
                ("m12_first_discovery", lambda r: int(r["is_first_discovery"]) == 1 and int(r["mode_idx"]) in (1, 2)),
                ("m0_only", lambda r: int(r["mode_idx"]) == 0),
            ]:
                blist = []
                for lo, hi in edges:
                    sub = [r for r in krows if sfn(r) and lo <= float(r["w_over_wph1"]) < hi]
                    if len(sub) >= 3:
                        rec = dict(w_lo=lo, w_hi=hi)
                        rec.update(_summarize_bin(sub))
                        blist.append(rec)
                subsets[sname] = blist

            # Pressure and N breakdown in [0.80, 1.00) for first_discovery
            fd80 = [r for r in raw80 if int(r["is_first_discovery"]) == 1]
            by_p = {}
            for plbl, pfn in [
                ("p_1e-2", lambda p: abs(p - 1e-2) < 1e-9),
                ("p_1e-3_to_3e-3", lambda p: 9e-4 <= p <= 3.5e-3),
                ("p_le_3e-4", lambda p: p <= 3.5e-4),
            ]:
                sub = [r for r in fd80 if pfn(float(r["p_target"]))]
                if len(sub) >= 3:
                    by_p[plbl] = _summarize_bin(sub)
            by_N = {}
            for Nv in sorted({int(r["N"]) for r in fd80}):
                sub = [r for r in fd80 if int(r["N"]) == Nv]
                if len(sub) >= 3:
                    by_N[str(Nv)] = _summarize_bin(sub)

            # Independent-unit (packing-level & chain-level) significance + chain-cluster bootstrap 95% CI
            indep80 = {}
            if len(fd80) >= 3:
                by_pk80, by_ch80 = {}, {}
                for r in fd80:
                    by_pk80.setdefault((r["source"], int(r["N"]), int(r["seed"]), float(r["p_target"])), []).append(r)
                    by_ch80.setdefault((r["source"], int(r["N"]), int(r["seed"])), []).append(r)
                pk_ov = np.array([np.median([float(x["ov_own"]) for x in rs]) for rs in by_pk80.values()])
                pk_fn = np.array([np.median([float(x["ctrl_freq_near_ov"]) for x in rs]) for rs in by_pk80.values()])
                pk_sw = np.array([np.median([float(x["ctrl_swap_ov_med"]) for x in rs if x["ctrl_swap_ov_med"] not in ("", "nan")])
                                  if any(x["ctrl_swap_ov_med"] not in ("", "nan") for x in rs) else np.nan for rs in by_pk80.values()])
                ch_keys = sorted(by_ch80.keys())
                ch_ov = np.array([np.median([float(x["ov_own"]) for x in by_ch80[k]]) for k in ch_keys])
                ch_fn = np.array([np.median([float(x["ctrl_freq_near_ov"]) for x in by_ch80[k]]) for k in ch_keys])
                ch_sw = np.array([np.median([float(x["ctrl_swap_ov_med"]) for x in by_ch80[k] if x["ctrl_swap_ov_med"] not in ("", "nan")])
                                  if any(x["ctrl_swap_ov_med"] not in ("", "nan") for x in by_ch80[k]) else np.nan for k in ch_keys])
                p_pk_fn, _ = _wilc_gt(pk_ov, pk_fn)
                p_pk_sw, n_pk_sw = _wilc_gt(pk_ov, pk_sw)
                p_ch_fn, _ = _wilc_gt(ch_ov, ch_fn)
                p_ch_sw, n_ch_sw = _wilc_gt(ch_ov, ch_sw)
                rng_b = np.random.default_rng(0)
                df_fn, df_sw = [], []
                for _ in range(2000):
                    draw = rng_b.choice(len(ch_keys), size=len(ch_keys), replace=True)
                    rs_b = [r for idx in draw for r in by_ch80[ch_keys[idx]]]
                    df_fn.append(float(np.median([float(r["ov_own"]) - float(r["ctrl_freq_near_ov"]) for r in rs_b])))
                    sw_b = [float(r["ov_own"]) - float(r["ctrl_swap_ov_med"]) for r in rs_b if r["ctrl_swap_ov_med"] not in ("", "nan")]
                    if sw_b:
                        df_sw.append(float(np.median(sw_b)))
                msc = np.isfinite(ch_sw)
                indep80 = dict(
                    n_packings=len(pk_ov), pk_ov_med=float(np.median(pk_ov)),
                    pk_fn_med=float(np.median(pk_fn)), p_pk_fn=p_pk_fn,
                    pk_sw_med=_med(pk_sw), n_pk_sw=n_pk_sw, p_pk_sw=p_pk_sw,
                    n_chains=len(ch_ov), ch_ov_med=float(np.median(ch_ov)),
                    ch_fn_med=float(np.median(ch_fn)), p_ch_fn=p_ch_fn,
                    n_ch_gt_fn=int(np.sum(ch_ov > ch_fn)),
                    ch_sw_med=_med(ch_sw), n_ch_sw=n_ch_sw, p_ch_sw=p_ch_sw,
                    n_ch_gt_sw=int(np.sum(ch_ov[msc] > ch_sw[msc])) if np.any(msc) else 0,
                    boot_ci95_ov_minus_fn=[float(x) for x in np.percentile(df_fn, [2.5, 97.5])],
                    boot_ci95_ov_minus_sw=[float(x) for x in np.percentile(df_sw, [2.5, 97.5])] if df_sw else [None, None],
                )

            sc["kinds"][kind] = dict(sharing_80_100=sharing80, subsets=subsets,
                                     by_pressure_80_100=by_p, by_N_80_100=by_N,
                                     independent_units_80_100=indep80)
        out[scope_name] = sc
    return out


def analyze_hybrid_parent_m6(path):
    """Analyze extended m=0..5 phonon-band & exact within-packing r!-permutation CSV."""
    rows = aa.read_csv(path)
    if not rows:
        return None

    def _wilc_gt(a, b):
        m = np.isfinite(a) & np.isfinite(b)
        n = int(np.sum(m))
        if n < 3:
            return None, n
        if np.allclose(a[m], b[m]):
            return 1.0, n
        return float(stats.wilcoxon(a[m], b[m], alternative="greater").pvalue), n

    def _med(a):
        v = a[np.isfinite(a)]
        return float(np.median(v)) if len(v) else None

    pks_all = {(r["source"], int(r["N"]), int(r["seed"]), float(r["p_target"])) for r in rows}
    out = dict(n_packings=len(pks_all), n_rows=len(rows), kinds={})
    edges = [(0.0, 0.5), (0.5, 0.8), (0.8, 1.0), (1.0, 1.4), (1.4, 100.0)]
    for kind in ("quartic", "cubic", "phm"):
        krows = [r for r in rows if r["kind"] == kind and r["w_over_wph1"] not in ("", "nan")]
        fd = [r for r in krows if int(r["is_first_discovery"]) == 1]
        bins = []
        for lo, hi in edges:
            sub = [r for r in fd if lo <= float(r["w_over_wph1"]) < hi]
            if len(sub) < 3:
                continue
            ov = aa.col(sub, "ov_own")
            o6 = aa.col(sub, "ctrl_other6_med")
            fn = aa.col(sub, "ctrl_freq_near_ov")
            sw = aa.col(sub, "ctrl_swap_ov_med")
            swm = aa.col(sub, "ctrl_swap_ov_max")
            r12 = aa.col(sub, "rank12")
            s6 = aa.col(sub, "sub6")
            sw_s6 = aa.col(sub, "ctrl_swap_sub6_med")
            s12 = aa.col(sub, "sub12")
            c80 = aa.col(sub, "core80_cos_own")
            c80_sw = aa.col(sub, "core80_cos_swap_med")
            npw = aa.col(sub, "nonpw16_ov_own")
            npw_sw = aa.col(sub, "nonpw16_ov_swap_med")
            pw16 = aa.col(sub, "psi_pw16_wt")
            p_fn, _ = _wilc_gt(ov, fn)
            p_sw, n_sw = _wilc_gt(ov, sw)
            k1 = int(np.sum(r12 == 1))
            pb12 = float(stats.binomtest(k1, len(sub), 1.0 / 12.0, alternative="greater").pvalue)
            m_swm = np.isfinite(swm)
            bins.append(dict(
                w_lo=lo, w_hi=hi, n=len(sub),
                n_m_ge_3=sum(int(r["mode_idx"]) >= 3 for r in sub),
                ov_own=_med(ov), ctrl_other6_med=_med(o6),
                ctrl_freq_near_ov=_med(fn), p_wilc_freq_near=p_fn,
                ctrl_swap_ov_med=_med(sw), n_swap=n_sw, p_wilc_swap=p_sw,
                n_gt_swap_max=int(np.sum(ov[m_swm] > swm[m_swm])),
                n_swap_max=int(np.sum(m_swm)),
                top1_in_12=k1, top1_in_12_frac=k1 / len(sub), p_binom_in12=pb12,
                sub6=_med(s6), ctrl_swap_sub6_med=_med(sw_s6), sub12=_med(s12),
                psi_pw16_wt=_med(pw16),
                core80_cos_own=_med(c80), core80_cos_swap_med=_med(c80_sw),
                nonpw16_ov_own=_med(npw), nonpw16_ov_swap_med=_med(npw_sw),
            ))
        by_pk = {}
        for r in krows:
            k = (r["source"], int(r["N"]), int(r["seed"]), float(r["p_target"]))
            if k not in by_pk:
                by_pk[k] = r
        perm = {}
        for r_min in (2, 3, 4):
            pks = [r for r in by_pk.values() if int(r["n_uniq_clusters"]) >= r_min]
            if not pks:
                continue
            dsum = aa.col(pks, "perm_diag_sum")
            nmean = aa.col(pks, "perm_null_mean")
            moff = aa.col(pks, "perm_max_offdiag")
            idb = aa.col(pks, "perm_id_unique_best")
            pw_d, _ = _wilc_gt(dsum, nmean)
            null_rate = float(np.mean([1.0 / math.factorial(int(r["n_uniq_clusters"])) for r in pks]))
            n_best = int(np.sum(idb == 1))
            perm[f"r_ge_{r_min}"] = dict(
                n_packings=len(pks),
                diag_sum_med=_med(dsum), null_mean_med=_med(nmean), max_offdiag_med=_med(moff),
                p_wilc_diag_gt_null=pw_d,
                n_id_unique_best=n_best, frac_id_unique_best=n_best / len(pks),
                null_unique_best_rate=null_rate,
            )
        out["kinds"][kind] = dict(bins=bins, perm_test=perm)
        # Chain-level independent-unit test for [1.00, 1.40) above first phonon band
        fd100 = [r for r in fd if 1.00 <= float(r["w_over_wph1"]) < 1.40]
        if len(fd100) >= 3:
            by_ch100 = {}
            for r in fd100:
                by_ch100.setdefault((r["source"], int(r["N"]), int(r["seed"])), []).append(r)
            ck = sorted(by_ch100.keys())
            ch_ov = np.array([np.median([float(x["ov_own"]) for x in by_ch100[k]]) for k in ck])
            ch_fn = np.array([np.median([float(x["ctrl_freq_near_ov"]) for x in by_ch100[k]]) for k in ck])
            ch_sw = np.array([np.median([float(x["ctrl_swap_ov_med"]) for x in by_ch100[k] if x["ctrl_swap_ov_med"] not in ("", "nan")])
                              if any(x["ctrl_swap_ov_med"] not in ("", "nan") for x in by_ch100[k]) else np.nan for k in ck])
            p_cf, _ = _wilc_gt(ch_ov, ch_fn)
            p_cs, n_cs = _wilc_gt(ch_ov, ch_sw)
            msc = np.isfinite(ch_sw)
            rng_b = np.random.default_rng(0)
            df_fn, df_sw = [], []
            for _ in range(2000):
                draw = rng_b.choice(len(ck), size=len(ck), replace=True)
                rs_b = [r for idx in draw for r in by_ch100[ck[idx]]]
                df_fn.append(float(np.median([float(r["ov_own"]) - float(r["ctrl_freq_near_ov"]) for r in rs_b])))
                sw_b = [float(r["ov_own"]) - float(r["ctrl_swap_ov_med"]) for r in rs_b if r["ctrl_swap_ov_med"] not in ("", "nan")]
                if sw_b:
                    df_sw.append(float(np.median(sw_b)))
            out["kinds"][kind]["chain_level_100_140"] = dict(
                n_chains=len(ch_ov), ch_ov_med=float(np.median(ch_ov)),
                ch_fn_med=float(np.median(ch_fn)), p_ch_fn=p_cf, n_ch_gt_fn=int(np.sum(ch_ov > ch_fn)),
                ch_sw_med=_med(ch_sw), n_ch_sw=n_cs, p_ch_sw=p_cs,
                n_ch_gt_sw=int(np.sum(ch_ov[msc] > ch_sw[msc])) if np.any(msc) else 0,
                boot_ci95_ov_minus_fn=[float(x) for x in np.percentile(df_fn, [2.5, 97.5])],
                boot_ci95_ov_minus_sw=[float(x) for x in np.percentile(df_sw, [2.5, 97.5])] if df_sw else [None, None],
            )
    return out

def run_merged(data_dir):
    out = {}
    specs = [
        ("2D_Harmonic", ["main2d", "saved2d4k"], 2, 2.0),
        ("3D_Harmonic", ["saved3d", "extra3d"], 3, 2.0),
        ("2D_Hertzian", ["hertz2d", "hertz2d_b"], 2, 2.5),
    ]
    for label, snames, dim, alpha in specs:
        pack = read_dedup([os.path.join(data_dir, f"{s}_pack.csv") for s in snames],
                          lambda r: (int(r["N"]), int(r["seed"]), float(r["p_target"])))
        modes = read_dedup([os.path.join(data_dir, f"{s}_modes.csv") for s in snames],
                           lambda r: (int(r["N"]), int(r["seed"]), float(r["p_target"]), int(r["mode_idx"]), r["kind"]))
        dips = read_dedup([os.path.join(data_dir, f"{s}_dipoles.csv") for s in snames],
                          lambda r: (int(r["N"]), int(r["seed"]), float(r["p_target"]), int(r["dip_idx"])))
        prof_files = [os.path.join(data_dir, f"{s}_profiles.npz") for s in snames if os.path.exists(os.path.join(data_dir, f"{s}_profiles.npz"))]
        if not pack:
            continue
        Ns = sorted({int(r["N"]) for r in pack})
        ps = sorted({float(r["p_target"]) for r in pack}, reverse=True)
        # Merge profiles across prof_files per (N, pbuf, kind)
        prof_merged = {}
        for pf in prof_files:
            d = np.load(pf)
            for k in d.files:
                if k.endswith("__n"):
                    base = k[:-3]
                    if base not in prof_merged:
                        prof_merged[base] = dict(n=int(d[k][0]), **{kk: d[f"{base}__{kk}"].copy() for kk in ("sum_avgE","sum_avgEn","sum_avgN2","sum_cnt_valid","sum_sE","sum_cnt")})
                    else:
                        prof_merged[base]["n"] += int(d[k][0])
                        for kk in ("sum_avgE","sum_avgEn","sum_avgN2","sum_cnt_valid","sum_sE","sum_cnt"):
                            prof_merged[base][kk] += d[f"{base}__{kk}"]

        def ens_lens(N_val, pbuf, pkind, L_med):
            key = f"N{N_val}_{pbuf}_{pkind}".replace("-", "m").replace("+", "p").replace(".", "d")
            if key not in prof_merged or prof_merged[key]["n"] == 0:
                return {}
            pr = prof_merged[key]
            n_modes = pr["n"]
            rbins = np.arange(0.0, 60.5, 0.5)
            rmid = 0.5 * (rbins[:-1] + rbins[1:])
            rmax = 0.45 * L_med
            valid = (pr["sum_cnt_valid"] > 0) & (rmid <= rmax)
            if not np.any(valid): return {}
            avgEn = np.zeros_like(rmid); avgEn[valid] = pr["sum_avgEn"][valid] / pr["sum_cnt_valid"][valid]
            avgN2 = np.zeros_like(rmid); avgN2[valid] = pr["sum_avgN2"][valid] / pr["sum_cnt_valid"][valid]
            xi1 = np.nan; saw_neg = False
            for i in np.where(valid)[0]:
                if avgEn[i] < 0: saw_neg = True
                elif saw_neg:
                    if i > 0 and avgEn[i-1] < 0:
                        t = -avgEn[i-1] / (avgEn[i] - avgEn[i-1])
                        xi1 = float(rmid[i-1] + t * (rmid[i] - rmid[i-1]))
                    else: xi1 = float(rmid[i])
                    break
            lam = np.cumsum(pr["sum_sE"]) / n_modes
            rm_idx = np.where(rmid <= rmax)[0]
            lam_sub = lam[rm_idx]; rm_sub = rmid[rm_idx]
            xi2 = xi3 = np.nan
            if np.any(lam_sub < 0):
                imin = int(np.argmin(lam_sub))
                xi2 = float(rm_sub[imin])
                after = np.where((np.arange(len(lam_sub)) > imin) & (lam_sub >= 0))[0]
                if len(after) > 0:
                    ia = after[0]
                    if ia > 0 and lam_sub[ia-1] < 0:
                        t = -lam_sub[ia-1] / (lam_sub[ia] - lam_sub[ia-1])
                        xi3 = float(rm_sub[ia-1] + t * (rm_sub[ia] - rm_sub[ia-1]))
                    else: xi3 = float(rm_sub[ia])
            # Cap xi3 if hit box boundary (mark via flag)
            xi3_hit_box = bool(np.isnan(xi3) and np.any(lam_sub < 0))
            mask_pi = valid & (rmid <= 0.38 * L_med)
            xi_pi = np.nan
            if np.any(mask_pi):
                ip = np.where(mask_pi)[0]
                rpow = avgN2[ip] * (rmid[ip] ** (2.0 * (dim - 1)))
                xi_pi = float(rmid[ip[int(np.argmax(rpow))]])
            return dict(n_modes=n_modes, xi1_ens=xi1, xi2_ens=xi2, xi3_ens=xi3, xi3_hit_box=xi3_hit_box, xi_pi_ens=xi_pi)

        tables, fits = {}, {}
        for N in Ns:
            rows_N = []
            for pt in ps:
                pbuf = f"{pt:.0e}"
                pk_sub = [r for r in pack if int(r["N"]) == N and float(r["p_target"]) == pt]
                if not pk_sub: continue
                pk_pd = [r for r in pk_sub if int(r["is_pd"]) == 1]
                L_med = float(np.median(aa.col(pk_pd if pk_pd else pk_sub, "L")))
                dz_med = float(np.median(aa.col(pk_pd, "dz_iso"))) if pk_pd else np.nan
                p_med = float(np.median(aa.col(pk_pd, "p"))) if pk_pd else np.nan
                k_eff = float(np.median(aa.col(pk_pd, "mean_k_eff"))) if pk_pd else np.nan
                w_sc = np.sqrt(k_eff) if k_eff > 0 else 1.0
                rec = dict(
                    N=N, p_target=pt, p=p_med, dz_iso=dz_med, L=L_med,
                    n_pack=len(pk_sub), n_pd=len(pk_pd),
                    frac_conv=float(np.mean(aa.col(pk_sub, "conv"))),
                    max_f_med=float(np.median(aa.col(pk_pd, "max_f"))) if pk_pd else np.nan,
                    eig_res0_med=float(np.median(aa.col(pk_pd, "eig_res0"))) if pk_pd else np.nan,
                    mu=float(np.median(aa.col(pk_pd, "mu"))) if pk_pd else np.nan,
                    mean_k_eff=k_eff,
                    w_ph1=float(np.median(aa.col(pk_pd, "w_ph1"))) if pk_pd else np.nan,
                    w_min_norm=float(np.median(aa.col(pk_pd, "w_min"))) / w_sc if pk_pd else np.nan,
                )
                for kind in ("harm", "quartic", "cubic", "phm"):
                    ms_all = [r for r in modes if int(r["N"])==N and float(r["p_target"])==pt and int(r["mode_idx"])==0 and r["kind"]==kind]
                    ms = [r for r in ms_all if int(r["ok"])==1]
                    rec[f"ok_{kind}0"] = len(ms) / len(ms_all) if ms_all else np.nan
                    if ms:
                        rec[f"w_{kind}0_norm"] = float(np.median(aa.col(ms, "omega"))) / w_sc
                        rec[f"Ne_{kind}0"] = float(np.median(aa.col(ms, "Ne")))
                        rec[f"Ne_{kind}0_mean"] = float(np.mean(aa.col(ms, "Ne")))
                        rec[f"ovh_{kind}0"] = float(np.median(aa.col(ms, "ov_h")))
                        rec[f"ovh_{kind}0_iqr"] = [float(np.percentile(aa.col(ms, "ov_h"), 25)), float(np.percentile(aa.col(ms, "ov_h"), 75))]
                        rec[f"sub_{kind}0"] = float(np.median(aa.col(ms, "sub_proj")))
                        rec[f"dw2_{kind}0"] = float(np.median(aa.col(ms, "dw2_rel")))
                        rec[f"xi1_{kind}0"] = float(np.median(aa.col(ms, "xi1")))
                        rec[f"xi2_{kind}0"] = float(np.median(aa.col(ms, "xi2")))
                        rec[f"xi3_{kind}0"] = float(np.median(aa.col(ms, "xi3")))
                        rec[f"fperp2_{kind}0"] = float(np.median(aa.col(ms, "f_perp2")))
                        rec[f"fnegE_{kind}0"] = float(np.median(aa.col(ms, "f_neg_E")))
                        rec[f"chiNe_{kind}0"] = float(np.median(aa.col(ms, "chi_Ne"))) / k_eff
                        rec[f"eqres_{kind}0"] = float(np.median(aa.col(ms, "eq_res")))
                        spm = aa.col(ms, "spm_ratio")
                        rec[f"spm_{kind}0"] = float(np.nanmedian(spm))
                        rec[f"frac_spm_gt3_{kind}0"] = float(np.nanmean(spm > 3.0))
                        if kind in ("cubic", "phm"):
                            rec[f"ovq_{kind}0"] = float(np.nanmedian(aa.col(ms, "ov_q")))
                        if kind == "quartic":
                            # Kapteijns Eq. (15)-(16) prefactors: f(L) ~ dw2 / w4^2, g(L) ~ (1 - ovh) / w4^4
                            w4 = aa.col(ms, "omega") / w_sc
                            dw2 = aa.col(ms, "dw2_rel")
                            ovh = aa.col(ms, "ov_h")
                            rec["kap_f"] = float(np.nanmedian(dw2 / np.maximum(w4**2, 1e-30)))
                            rec["kap_g"] = float(np.nanmedian((1.0 - ovh) / np.maximum(w4**4, 1e-30)))
                            rec["kap_f_L2"] = rec["kap_f"] / (L_med**2)
                            rec["kap_g_L4"] = rec["kap_g"] / (L_med**4)
                        if kind == "cubic":
                            sc = aa.col(ms, "s_c"); sbp = aa.col(ms, "s_break_pos"); sbpm = aa.col(ms, "s_bp_med")
                            rec["s_c0"] = float(np.nanmedian(sc))
                            rec["s_bp0"] = float(np.nanmedian(sbp))
                            rec["s_bp_med0"] = float(np.nanmedian(sbpm))
                            rec["sc_over_sbp0"] = float(np.nanmedian(sc / sbp))
                            rec["sc_over_sbpmed0"] = float(np.nanmedian(sc / sbpm))
                            rec["sval_over_sc0"] = float(np.nanmedian(aa.col(ms, "s_valid_over_sc")))
                            rec["sval_over_sbp0"] = float(np.nanmedian(aa.col(ms, "s_valid_over_sbp")))
                            rec["n_open_sc0"] = float(np.nanmedian(aa.col(ms, "n_open_at_sc")))
                            rec["n_new_sc0"] = float(np.nanmedian(aa.col(ms, "n_new_at_sc")))
                            rec["dU_err_sc0"] = float(np.nanmedian(aa.col(ms, "dU_rel_err_at_sc")))
                            rec["dU_err_hsc0"] = float(np.nanmedian(aa.col(ms, "dU_rel_err_at_half_sc")))
                            rec["dU_sbp_V3_0"] = float(np.nanmedian(aa.col(ms, "dU_at_sbp_over_V3")))
                # Matched w3/w4
                qmap = {(int(r["seed"]), int(r["mode_idx"])): r for r in modes if int(r["N"])==N and float(r["p_target"])==pt and r["kind"]=="quartic" and int(r["ok"])==1}
                cmap = {(int(r["seed"]), int(r["mode_idx"])): r for r in modes if int(r["N"])==N and float(r["p_target"])==pt and r["kind"]=="cubic" and int(r["ok"])==1}
                r34 = [float(cmap[k]["omega"]) / float(qmap[k]["omega"]) for k in qmap if k in cmap and float(cmap[k]["ov_q"]) > 0.9]
                rec["w3_over_w4"] = float(np.median(r34)) if r34 else np.nan
                rec["w3_over_w4_sq"] = float(np.median([x*x for x in r34])) if r34 else np.nan

                for pkind in ("harm0", "quar0", "cubi0", "phm0", "dip"):
                    el = ens_lens(N, pbuf, pkind, L_med)
                    for ek, ev in el.items():
                        rec[f"{ek}_{pkind}"] = ev

                ds = [r for r in dips if int(r["N"])==N and float(r["p_target"])==pt]
                if ds:
                    rec["n_dip"] = len(ds)
                    rec["w_dip_norm"] = float(np.nanmedian(aa.col(ds, "w_dip"))) / w_sc
                    k1c = aa.col(ds, "w_dip_k1")
                    rec["w_dip_k1_norm"] = float(np.nanmedian(k1c)) / w_sc if np.any(np.isfinite(k1c)) else np.nan
                    rec["Ne_dip"] = float(np.nanmedian(aa.col(ds, "Ne_dip")))
                    rec["xi1_dip"] = float(np.nanmedian(aa.col(ds, "xi1_dip")))
                    okq = aa.col(ds, "ok_q") == 1
                    rec["dip_ok_q"] = float(np.mean(okq))
                    if np.any(okq):
                        sub = [r for r, ok in zip(ds, okq) if ok]
                        rec["w_dip_q_norm"] = float(np.nanmedian(aa.col(sub, "w_q"))) / w_sc
                        rec["Ne_dip_q"] = float(np.nanmedian(aa.col(sub, "Ne_q")))
                        rec["chiNe_dip_q"] = float(np.nanmedian(aa.col(sub, "chiNe_q"))) / k_eff
                        rec["xi1_dip_q"] = float(np.nanmedian(aa.col(sub, "xi1_q")))
                        newq = [r for r in sub if int(r["is_new_q"])==1]
                        nohq = [r for r in sub if r.get("ov_q_q0","") not in ("","nan") and float(r["ov_q_q0"]) < 0.9]
                        rec["frac_halo_q0"] = 1.0 - len(nohq)/len(sub)
                        rec["frac_new_q"] = len(newq)/len(sub)
                        rec["w_dip_q_new_norm"] = float(np.nanmedian(aa.col(newq, "w_q"))) / w_sc if newq else np.nan
                        rec["w_dip_q_nohalo_norm"] = float(np.nanmedian(aa.col(nohq, "w_q"))) / w_sc if nohq else np.nan
                        rec["ov_qc_dip"] = float(np.nanmedian(aa.col(sub, "ov_qc")))
                        rec["ov_qp_dip"] = float(np.nanmedian(aa.col(sub, "ov_qp")))
                    okc = aa.col(ds, "ok_c") == 1
                    if np.any(okc):
                        subc = [r for r, ok in zip(ds, okc) if ok]
                        rec["w_dip_c_norm"] = float(np.nanmedian(aa.col(subc, "w_c"))) / w_sc
                        rec["spm_dip_c"] = float(np.nanmedian(aa.col(subc, "spm_c")))
                        rec["chi_neg_frac_q"] = 0.0
                rows_N.append(rec)
            tables[str(N)] = rows_N
            dz_a = np.array([r["dz_iso"] for r in rows_N])
            p_a = np.array([r["p"] for r in rows_N])
            dz_cut = 0.35 if dim == 2 else 0.85
            mu_mask = np.isfinite(dz_a) & (dz_a > 0) & (dz_a <= dz_cut)
            fN = {}
            def tf(name, x, y, mask=mu_mask):
                if np.sum(mask & np.isfinite(x) & np.isfinite(y) & (x>0) & (y>0)) >= 3:
                    fN[name] = aa.boot_fit(x[mask], y[mask])
            tf("dz_vs_p", p_a, dz_a)
            tf("mu_vs_dz", dz_a, np.array([r["mu"] for r in rows_N]))
            for fld in ["w_dip_norm","w_dip_k1_norm","w_dip_q_norm","w_dip_q_nohalo_norm","w_harm0_norm","w_quartic0_norm","w_cubic0_norm","w_phm0_norm",
                        "Ne_harm0","Ne_quartic0","Ne_cubic0","Ne_phm0","Ne_dip_q","Ne_dip",
                        "xi1_ens_harm0","xi1_ens_quar0","xi1_ens_cubi0","xi1_ens_phm0","xi1_ens_dip",
                        "xi2_ens_harm0","xi2_ens_quar0","xi2_ens_cubi0",
                        "xi3_ens_harm0","xi3_ens_quar0","xi3_ens_cubi0",
                        "xi_pi_ens_quar0","xi_pi_ens_cubi0",
                        "s_c0","s_bp0","s_bp_med0","chiNe_quartic0","spm_cubic0"]:
                yv = np.array([r.get(fld, np.nan) for r in rows_N])
                tf(f"{fld}_vs_dz", dz_a, yv)
                if "xi" in fld or "Ne" in fld:
                    tf(f"{fld}_vs_p", p_a, yv)
            fits[str(N)] = fN

        # Hybridization bins (p <= 1e-2, all modes m=0,1,2)
        hyb_edges = [0.0, 0.5, 0.8, 1.0, 1.25, 1.6, 2.5, 100.0]
        hyb_bins = {}
        hmap = {(int(r["N"]), int(r["seed"]), float(r["p_target"]), int(r["mode_idx"])): float(r["Ne"])
                for r in modes if r["kind"]=="harm" and int(r["ok"])==1}
        for kind in ("quartic", "cubic", "phm"):
            sub = [r for r in modes if r["kind"]==kind and int(r["ok"])==1 and float(r["p_target"])<=1e-2]
            if not sub: continue
            wr = aa.col(sub, "w_over_wph1"); ovh = aa.col(sub, "ov_h"); subp = aa.col(sub, "sub_proj")
            ner = np.array([float(r["Ne"]) / hmap.get((int(r["N"]),int(r["seed"]),float(r["p_target"]),int(r["mode_idx"])), np.nan) for r in sub])
            bl = []
            for lo, hi in zip(hyb_edges[:-1], hyb_edges[1:]):
                bm = (wr >= lo) & (wr < hi)
                if np.sum(bm) < 4: continue
                bl.append(dict(w_lo=lo, w_hi=hi, n=int(np.sum(bm)),
                               ov_h=float(np.median(ovh[bm])),
                               ov_h_iqr=[float(np.percentile(ovh[bm],25)), float(np.percentile(ovh[bm],75))],
                               sub_proj=float(np.median(subp[bm])),
                               Ne_ratio=float(np.nanmedian(ner[bm]))))
            hyb_bins[kind] = bl

        # Exact sharing audit of shipped CSVs in [0.80, 1.00)
        hyb_sharing = {}
        for kind in ("quartic", "cubic", "phm"):
            sub = [r for r in modes if r["kind"] == kind and int(r["ok"]) == 1 and float(r["p_target"]) <= 1e-2]
            bin80 = [r for r in sub if 0.80 <= float(r["w_over_wph1"]) < 1.00]
            if not bin80:
                continue
            by_pk = {}
            for r in sub:
                by_pk.setdefault((int(r["N"]), int(r["seed"]), float(r["p_target"])), []).append(r)
            n_sh = n_hi = 0
            non_sh_sub, oth_diff_sub = [], []
            for r in bin80:
                k = (int(r["N"]), int(r["seed"]), float(r["p_target"]))
                m = int(r["mode_idx"]); w = float(r["omega"]); Ne = float(r["Ne"]); ov_h = float(r["ov_h"])
                others = [o for o in by_pk[k] if int(o["mode_idx"]) != m]
                same = [o for o in others if abs(float(o["omega"]) - w) / max(w, 1e-30) < 1e-4 and abs(float(o["Ne"]) - Ne) / max(Ne, 1e-30) < 1e-3]
                diff = [o for o in others if o not in same]
                if same:
                    n_sh += 1
                    if any(float(o["ov_h"]) > ov_h for o in same):
                        n_hi += 1
                else:
                    non_sh_sub.append(float(r["sub_proj"]))
                for o in diff:
                    oth_diff_sub.append(float(o["sub_proj"]))
            hyb_sharing[kind] = dict(
                n_bin=len(bin80), n_shared=n_sh, n_higher_other=n_hi,
                n_non_shared=len(non_sh_sub),
                non_shared_sub6_med=float(np.median(non_sh_sub)) if non_sh_sub else np.nan,
                other_diff_sub6_med=float(np.median(oth_diff_sub)) if oth_diff_sub else np.nan,
                n_other_diff=len(oth_diff_sub),
            )

        out[label] = dict(dim=dim, alpha=alpha, Ns=Ns, pressures=ps, tables=tables, fits=fits,
                          hyb_bins=hyb_bins, hyb_sharing_80_100=hyb_sharing)

    sb_path = os.path.join(data_dir, "spring_bias_2d4k.csv")
    if os.path.exists(sb_path):
        out["SpringBias_2D_4096"] = analyze_spring_bias(sb_path)
    hp_path = os.path.join(data_dir, "hybrid_parent_test.csv")
    if os.path.exists(hp_path):
        out["HybridParentTest_2D"] = analyze_hybrid_parent(hp_path)
    hp6_path = os.path.join(data_dir, "hybrid_parent_m6.csv")
    if os.path.exists(hp6_path):
        out["HybridParentTest_m6_2D"] = analyze_hybrid_parent_m6(hp6_path)
    return out

def pretty(out):
    for label, s in out.items():
        if label == "SpringBias_2D_4096":
            print(f"\n==================== {label} ====================")
            print("pt       dz_iso  w_min    n_q  w_q_raw  w_q_unb  Ne_q   xi1_q  ov_unb  n_c  w_c_raw  w_c_unb  Ne_c   xi1_c  ov_unb_c")
            for r in s["table"]:
                def g(k, f="{:.3g}"): v=r.get(k,np.nan); return (f.format(v) if np.isfinite(v) else "-").ljust(8)
                print(f"{r['pt']:<8.0e} {r['dz_iso']:<7.4f} {g('w_min','{:.2e}')} {r['n_q']:<4d} {g('w_q_raw','{:.2e}')} {g('w_q_unb','{:.2e}')} {g('Ne_q_raw','{:.1f}')} {g('xi1_q_raw','{:.2f}')} {g('ov_unb_q','{:.3f}')} {r['n_c']:<4d} {g('w_c_raw','{:.2e}')} {g('w_c_unb','{:.2e}')} {g('Ne_c_raw','{:.1f}')} {g('xi1_c_raw','{:.2f}')} {g('ov_unb_c','{:.3f}')}")
            for fk, fv in s["fits"].items():
                print(f"  {fk:<24s}: {fv['slope']:+.3f} ± {fv['se']:.3f} CI={fv['ci95'][0]:+.3f}..{fv['ci95'][1]:+.3f} R2={fv['r2']:.4f} (n={fv['n']})")
            continue
        if label == "HybridParentTest_2D":
            print(f"\n==================== {label} ====================")
            for sc_name in ("main2d", "archive4k", "pooled"):
                if sc_name not in s:
                    continue
                sc = s[sc_name]
                print(f"\n--- Scope={sc_name} ({sc['n_packings']} PD packings, p<=1e-2) ---")
                for kind in ("quartic", "cubic", "phm"):
                    kd = sc["kinds"][kind]
                    sh = kd["sharing_80_100"]
                    print(f"  {kind} [0.80,1.00) raw={sh['n_raw']} shared={sh['n_shared']} (higher_other={sh['n_higher_other']}) unshared={sh['n_unshared']} first_disc={sh['n_first_discovery']} dup_gen={sh['n_dup_genuine_ov_ge_030']} dup_cap={sh['n_dup_basin_capture_ov_lt_030']}")
                    for subname in ("first_discovery", "unshared", "m12_first_discovery"):
                        for b in kd["subsets"][subname]:
                            if abs(b["w_lo"] - 0.8) < 1e-9:
                                print(f"    [{subname:19s}] n={b['n']:2d}: ov={b['ov_own']:.3f} vs o6={b['ctrl_other6_med']:.3f} fn={b['ctrl_freq_near_ov']:.3f}(p={b['p_wilc_freq_near']:.1e}) sw={b['ctrl_swap_ov_med']:.3f}(p={b['p_wilc_swap']:.1e}) dip={b['ctrl_dip_ov_med']:.3f}(p={b['p_wilc_dip']:.1e}) | top1_12={b['top1_in_12']}/{b['n']}({100*b['top1_in_12_frac']:.0f}%,p={b['p_binom_in12']:.1e}) | sub6={b['sub6']:.3f}(sw={b['ctrl_swap_sub6_med']:.3f}) sub12={b['sub12']:.3f} | c80={b['core80_cos_own']:.3f} vs {b['core80_cos_swap_med']:.3f} | npw16={b['nonpw16_ov_own']:.3f} vs {b['nonpw16_ov_swap_med']:.3f}")
            continue
        if label == "HybridParentTest_m6_2D":
            print(f"\n==================== {label} ({s['n_packings']} PD packings, m=0..5) ====================")
            for kind in ("quartic", "cubic", "phm"):
                kd = s["kinds"][kind]
                print(f"  {kind}:")
                for b in kd["bins"]:
                    if b["w_lo"] >= 0.8:
                        print(f"    [{b['w_lo']:.2f},{b['w_hi']:.2f}) n={b['n']:2d}(m>=3:{b['n_m_ge_3']:2d}): ov={b['ov_own']:.3f} vs fn={b['ctrl_freq_near_ov']:.3f}(p={b['p_wilc_freq_near']:.1e}) sw={b['ctrl_swap_ov_med']:.3f}(p={b['p_wilc_swap']:.1e}) [>sw_max:{b['n_gt_swap_max']}/{b['n_swap_max']}] top1_12={b['top1_in_12']}/{b['n']}({100*b['top1_in_12_frac']:.0f}%) sub6={b['sub6']:.3f}(sw={b['ctrl_swap_sub6_med']:.3f}) c80={b['core80_cos_own']:.3f}({b['core80_cos_swap_med']:.3f}) npw16={b['nonpw16_ov_own']:.3f}({b['nonpw16_ov_swap_med']:.3f})")
                for pk, pv in kd["perm_test"].items():
                    print(f"    perm {pk}: n={pv['n_packings']:2d} diag={pv['diag_sum_med']:.3f} vs null={pv['null_mean_med']:.3f}(p={pv['p_wilc_diag_gt_null']:.1e}) unique_best={pv['n_id_unique_best']}/{pv['n_packings']}({100*pv['frac_id_unique_best']:.1f}% vs null {100*pv['null_unique_best_rate']:.1f}%)")
            continue
        print(f"\n==================== {label} (d={s['dim']}, alpha={s['alpha']}) ====================")
        for Ns, rows in s["tables"].items():
            print(f"\n--- N={Ns} ---")
            print("pt       dz_iso  pd/tot w_h0_n   w_q0_n   w_c0_n   w_dip_n  w_k1_n   ovh_q0  ovh_c0  ovq_c0  ovq_p0  sub_q0  w3/w4  Ne_h0   Ne_q0   xi1e_h  xi1e_q  xi1e_c  xi3e_q  xipie_q spm_c0  chiNe_q sc/sbp  sc/sbpm dUerr_sc")
            for r in rows:
                def g(k, f="{:.3g}"): v=r.get(k,np.nan); return (f.format(v) if np.isfinite(v) else "-").ljust(7)
                print(f"{r['p_target']:<8.0e} {r['dz_iso']:<7.4f} {r['n_pd']:>2d}/{r['n_pack']:<3d} "
                      f"{g('w_harm0_norm','{:.2e}')} {g('w_quartic0_norm','{:.2e}')} {g('w_cubic0_norm','{:.2e}')} "
                      f"{g('w_dip_norm','{:.2e}')} {g('w_dip_k1_norm','{:.2e}')} "
                      f"{g('ovh_quartic0','{:.4f}')} {g('ovh_cubic0','{:.4f}')} {g('ovq_cubic0','{:.4f}')} {g('ovq_phm0','{:.4f}')} {g('sub_quartic0','{:.4f}')} {g('w3_over_w4','{:.3f}')} "
                      f"{g('Ne_harm0','{:.1f}')} {g('Ne_quartic0','{:.1f}')} "
                      f"{g('xi1_ens_harm0','{:.2f}')} {g('xi1_ens_quar0','{:.2f}')} {g('xi1_ens_cubi0','{:.2f}')} {g('xi3_ens_quar0','{:.2f}')} {g('xi_pi_ens_quar0','{:.2f}')} "
                      f"{g('spm_cubic0','{:.3f}')} {g('chiNe_quartic0','{:.2f}')} {g('sc_over_sbp0','{:.1f}')} {g('sc_over_sbpmed0','{:.2f}')} {g('dU_err_sc0','{:.1f}')}")
            print(f"Fits (N={Ns}):")
            for fk, fv in s["fits"][Ns].items():
                print(f"  {fk:<28s}: {fv['slope']:+.3f} ± {fv['se']:.3f} CI=[{fv['ci95'][0]:+.3f},{fv['ci95'][1]:+.3f}] R2={fv['r2']:.4f} (n={fv['n']})")
        for kind in ("quartic", "cubic", "phm"):
            if kind in s["hyb_bins"]:
                print(f"Hybridization ({kind}, p<=1e-2):")
                for b in s["hyb_bins"][kind]:
                    print(f"  w2/wph1 [{b['w_lo']:.2f},{b['w_hi']:.2f}): n={b['n']:<4d} ov_h={b['ov_h']:.4f} IQR={b['ov_h_iqr'][0]:.3f}..{b['ov_h_iqr'][1]:.3f} sub={b['sub_proj']:.4f} Ne/Ne2={b['Ne_ratio']:.3f}")

if __name__ == "__main__":
    dd = sys.argv[1] if len(sys.argv) > 1 else os.path.join(WORKDIR, "data")
    out = run_merged(dd)
    pretty(out)
    with open(os.path.join(dd, "final_summary.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {os.path.join(dd, 'final_summary.json')}")
