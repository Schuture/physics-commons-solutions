#!/usr/bin/env python3
"""Reproducible Suite-1 Monte Carlo bootstrap for crossover f_PBH,crit uncertainties.
Resamples the 32 raw Suite-1 trajectory CSVs with replacement (n_boot=50, seed=2026),
recomputes empirical per-channel j CDFs and beta_low, and solves R_E3 = R_E2 via brentq.
"""
import argparse
import csv
import glob
import os
import re
import sys
import numpy as np
from scipy.interpolate import RegularGridInterpolator

sys.path.insert(0, os.path.dirname(__file__))
import analyze_kernels as ak
import merger_rate as mr


def load_raw_s1(raw_dir, yt_lo=1.5, yt_hi=4.01):
    raw = {}
    for p in sorted(glob.glob(os.path.join(raw_dir, "s1_q*_mu*.csv"))):
        m = re.search(r"s1_q([0-9eE.+-]+)_mu([0-9eE.+-]+)\.csv$", os.path.basename(p))
        if not m:
            continue
        q, mu3 = float(m.group(1)), float(m.group(2))
        d = ak.read_csv_dict(p)
        m_yt = (d["yt"] >= yt_lo) & (d["yt"] < yt_hi)
        raw[(q, mu3)] = {k: v[m_yt] for k, v in d.items()}
    return raw


def build_recs_from_raw(raw, rng=None):
    recs = {}
    for (q, mu3), d in raw.items():
        n_tot = len(d["outcome"])
        if rng is not None:
            idx = rng.integers(0, n_tot, size=n_tot)
            outc = d["outcome"][idx]
            jf_all = d["j_fin"][idx]
            er_all = d["E_ratio"][idx]
            ej_all = d["ej_idx"][idx].astype(int)
        else:
            outc, jf_all, er_all, ej_all = d["outcome"], d["j_fin"], d["E_ratio"], d["ej_idx"].astype(int)
        esc = outc == 0
        jf, er, ej = jf_all[esc], er_all[esc], ej_all[esc]

        def stats_for(j_arr, r_arr):
            js = np.sort(np.clip(j_arr, 1e-12, 1.0))
            rp = np.sort(r_arr[r_arr > 0])
            jq = np.maximum.accumulate(np.clip(np.quantile(js, ak.J_CDF_P), 1e-12, 1.0))
            b10, _, _, _ = ak.fit_beta_low(js, 0.10, 15)
            return {
                "j_quants": jq, "beta_low": 1.0 if not np.isfinite(b10) else b10,
                "er_quants_7": np.quantile(rp, [0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95]),
                "er_med": float(np.median(rp)),
            }

        pooled = stats_for(jf, er)
        ch_stats = {}
        for c in (0, 1, 2):
            mk = (ej == c)
            mc = ((ej == 0) | (ej == 1)) if (abs(q - 1.0) < 1e-6 and c in (0, 1)) else mk
            if int(mk.sum()) >= 10:
                rk = er[mk]; rkp = rk[rk > 0]
                med_e = float(np.median(rkp)) if len(rkp) > 0 else 1.0
                st_j = stats_for(jf[mc], er[mc]) if int(mc.sum()) >= 20 else pooled
                ch_stats[c] = {"j_quants": st_j["j_quants"], "beta_low": st_j["beta_low"], "er_med": med_e}
            else:
                ch_stats[c] = {"j_quants": pooled["j_quants"], "beta_low": pooled["beta_low"], "er_med": 1.0}
        p0, p1, p2 = float(np.mean(ej == 0)), float(np.mean(ej == 1)), float(np.mean(ej == 2))
        if abs(q - 1.0) < 1e-6:
            p0 = p1 = 0.5 * (p0 + p1)
        recs[(q, mu3)] = {"f_esc": len(jf) / n_tot, "p": (p0, p1, p2), "pooled": pooled, "ch": ch_stats}
    return recs


def build_cache(mg, wt, psi, avm, recs):
    qs = np.array(sorted({k[0] for k in recs}))
    mus = np.array(sorted({k[1] for k in recs}))
    lqs, lmus = np.log10(qs), np.log10(mus)

    def mk(fn):
        arr = np.full((len(qs), len(mus)), np.nan)
        for i, q in enumerate(qs):
            for j, mu in enumerate(mus):
                if (q, mu) in recs:
                    arr[i, j] = fn(recs[(q, mu)])
        for i in range(len(qs)):
            vj = np.where(~np.isnan(arr[i]))[0]
            for j in range(len(mus)):
                if np.isnan(arr[i, j]):
                    arr[i, j] = np.interp(lmus[j], lmus[vj], arr[i, vj])
        return RegularGridInterpolator((lqs, lmus), arr, bounds_error=False, fill_value=None)

    n = len(mg)
    dn_n = (avm / mg) * psi * wt
    ii_l, jj_l, kk_l = [], [], []
    for i in range(n):
        for j in range(i, n):
            for k in range(n):
                ii_l.append(i); jj_l.append(j); kk_l.append(k)
    ii, jj, kk = np.array(ii_l), np.array(jj_l), np.array(kk_l)
    ma, mb, mc = mg[ii], mg[jj], mg[kk]
    sym = np.where(ii == jj, 1.0, 2.0)
    q = mb / ma; M12 = ma + mb; mu3 = mc / M12
    w_trip = sym * dn_n[ii] * dn_n[jj] * dn_n[kk]
    pts = np.column_stack([
        np.clip(np.log10(np.maximum(q, 1.0)), lqs[0], lqs[-1]),
        np.clip(np.log10(np.maximum(mu3, 1e-10)), lmus[0], lmus[-1]),
    ])
    p0 = np.maximum(0.0, mk(lambda r: r["p"][0])(pts))
    p1 = np.maximum(0.0, mk(lambda r: r["p"][1])(pts))
    p2 = np.maximum(0.0, mk(lambda r: r["p"][2])(pts))
    ps = np.maximum(p0 + p1 + p2, 1e-30)
    p0, p1, p2 = p0 / ps, p1 / ps, p2 / ps
    eq_m = np.abs(q - 1.0) < 1e-6
    p01 = 0.5 * (p0[eq_m] + p1[eq_m]); p0[eq_m] = p01; p1[eq_m] = p01
    f_esc = np.clip(mk(lambda r: r["f_esc"])(pts), 0.0, 1.0)
    r_q7 = np.column_stack([10.0 ** mk(lambda r, m=m: np.log10(max(1e-6, r["pooled"]["er_quants_7"][m])))(pts) for m in range(7)])
    med_all = np.maximum(1e-6, r_q7[:, 3])
    qw7 = np.array([0.075, 0.10, 0.20, 0.25, 0.20, 0.10, 0.075])

    channels = []
    for ch, (i1, i2, pch) in enumerate(((jj, kk, p0), (ii, kk, p1), (ii, jj, p2))):
        jq = np.column_stack([10.0 ** mk(lambda r, c=ch, m=m: np.log10(r["ch"][c]["j_quants"][m]))(pts) for m in range(len(ak.J_CDF_P))])
        bc = np.clip(mk(lambda r, c=ch: r["ch"][c]["beta_low"])(pts), 0.5, 2.5)
        rm = 10.0 ** mk(lambda r, c=ch: np.log10(max(1e-6, r["ch"][c]["er_med"])))(pts)
        rs = r_q7 * (rm / med_all)[:, None]
        lk = mr._precompute_cdf_lookup(jq, ak.J_CDF_P, p_lo_idx=3)
        channels.append((i1, i2, pch, None, rs, qw7, lk, bc))

    ma_si, mb_si, mc_si, avm_si = ma * mr.Msun, mb * mr.Msun, mc * mr.Msun, avm * mr.Msun
    M12_si = ma_si + mb_si; M123_si = M12_si + mc_si
    ln_n0 = np.log(mr.rho_DM0 / avm_si)
    ln_Ax0 = np.log(4.0 * np.pi / 3.0) + ln_n0 + 0.75 * np.log(mr.C_X4 * mr.G * ma_si * mb_si * M12_si / mr.rho_R0)
    ln_ny9_0 = (
        np.log(3.0) + 5.0 * np.log(mr.c) + np.log(mr.G)
        + 3.0 * np.log(ma_si * mb_si) + 7.0 * np.log(mr.C_J * mc_si / M12_si)
        + 7.0 * ln_Ax0 + 2.0 * np.log(M123_si / avm_si)
        - np.log(1360.0 * M12_si * 20.0 * mr.t_eq_RD)
    )
    ln_ny_avg0 = ln_ny9_0 / 9.0 + np.log(mr.AVG_SIN79)
    return {
        "n": n, "w_trap": wt, "w_trip": w_trip, "f_esc": f_esc, "f_tr": np.zeros_like(f_esc),
        "mu3": mu3, "ln_Emin0": (36.0 / 37.0) * ln_ny_avg0,
        "ln_dn_pref0": np.log(0.5) + ln_n0 + np.log(0.75) + ln_Ax0 + ln_ny_avg0,
        "j_tau12_0": np.zeros_like(f_esc), "channels": channels,
        "E_ref0_mat": np.array([[mr.E_ref_for_binary(mg[i], mg[j], mr.t0) for j in range(n)] for i in range(n)]),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--s1-dir", required=True)
    ap.add_argument("--out-csv", required=True)
    ap.add_argument("--n-boot", type=int, default=50)
    ap.add_argument("--seed", type=int, default=2026)
    args = ap.parse_args()

    raw = load_raw_s1(args.s1_dir)
    sigs = [0.05, 0.3, 0.6, 1.0, 1.5, 2.0]
    grids = {s: mr.build_mass_grid("lognormal", m_c=10.0, sigma=s, n_pts=28) for s in sigs}
    ts0, ts100 = mr.cosmic_time_s(0.0), mr.cosmic_time_s(100.0)

    base_recs = build_recs_from_raw(raw, rng=None)
    base = {}
    for s in sigs:
        mg, wt, psi, avm, m2r = grids[s]
        c = build_cache(mg, wt, psi, avm, base_recs)
        base[(s, 0.0)], _, _ = mr.solve_f_crit(lambda fp, c=c: mr.eval_RE3_total_from_cache(c, ts0, fp), lambda fp: mr._eval_R2_total(mg, wt, psi, avm, m2r, ts0, fp, True), n_bracket=13)
        if s >= 0.6:
            base[(s, 100.0)], _, _ = mr.solve_f_crit(lambda fp, c=c: mr.eval_RE3_total_from_cache(c, ts100, fp), lambda fp: mr._eval_R2_total(mg, wt, psi, avm, m2r, ts100, fp, True), n_bracket=13)

    rng = np.random.default_rng(args.seed)
    draws = {k: [] for k in base}
    for _ in range(args.n_boot):
        brecs = build_recs_from_raw(raw, rng=rng)
        for s in sigs:
            mg, wt, psi, avm, m2r = grids[s]
            c = build_cache(mg, wt, psi, avm, brecs)
            fc0, _, _ = mr.solve_f_crit(lambda fp, c=c: mr.eval_RE3_total_from_cache(c, ts0, fp), lambda fp: mr._eval_R2_total(mg, wt, psi, avm, m2r, ts0, fp, True), n_bracket=13)
            draws[(s, 0.0)].append(fc0)
            if s >= 0.6:
                fc1, _, _ = mr.solve_f_crit(lambda fp, c=c: mr.eval_RE3_total_from_cache(c, ts100, fp), lambda fp: mr._eval_R2_total(mg, wt, psi, avm, m2r, ts100, fp, True), n_bracket=13)
                draws[(s, 100.0)].append(fc1)

    rows = []
    for (s, z), arr_l in sorted(draws.items(), key=lambda kv: (kv[0][1], kv[0][0])):
        arr = np.asarray(arr_l, dtype=float)
        rows.append({
            "sigma": f"{s:.2f}", "z": f"{z:.1f}", "f_crit_base": f"{base[(s, z)]:.5f}",
            "boot_median": f"{np.nanmedian(arr):.5f}", "boot_sd": f"{np.nanstd(arr, ddof=1):.5f}",
            "boot_p16": f"{np.nanpercentile(arr, 16):.5f}", "boot_p84": f"{np.nanpercentile(arr, 84):.5f}",
            "n_boot": args.n_boot, "seed": args.seed,
        })
    with open(args.out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)
    print(f"Wrote {len(rows)} bootstrap rows to {args.out_csv}")


if __name__ == "__main__":
    main()
