#!/usr/bin/env python3
"""Rigorous statistical analysis for PC-011574 (tapered polydisperse soft spheres).

Computes:
- Inherent structure moduli K, G, p, sound speeds c_T, c_L, c_D, omega_D, omega_0 = 2*pi*c_T/L.
- Participation-ratio filtering F_<(omega) and F_>(omega) with eps sweep (0.2..inf).
- Unbinned doubly-truncated MLE s_hat on [wmin, wmax] and left-uncensored MLE on [0, wmax].
- Bootstrap SE / 95% CI resampling INDEPENDENT parents (pid).
- KS goodness-of-fit statistic and exact log-likelihood comparison: s=4 vs s=3+2/m vs s_free.
- Local logarithmic slope s_eff(omega) = d ln F_> / d ln omega - 1.
- Pair-gap, pair-stiffness, pair-stress p(|sigma_ij^xy|) and particle-stress p(|sigma_i^xy|) exponents.
"""
import argparse, json, math, os, struct, glob
import numpy as np
import pandas as pd
from scipy import optimize, stats

POT_M = {"m2": 2.0, "poly": 2.0, "m3": 3.0, "m4": 4.0, "m6": 6.0, "minf": np.inf}


def mle_powerlaw_trunc(w, wmin, wmax):
    """Exact unbinned MLE for pdf p(w) ~ w^s on [wmin, wmax], s > -0.99."""
    x = w[(w >= wmin) & (w <= wmax)]
    n = len(x)
    if n < 20:
        return np.nan, np.nan, np.nan, n
    lx = np.log(x)
    s_lx = float(np.mean(lx))
    la, lb = math.log(wmin), math.log(wmax)
    r = lb - la  # > 0

    def mean_log_expected(s):
        a = s + 1.0
        if abs(a * r) < 1e-6:
            return 0.5 * (la + lb) + a * r * r / 12.0
        # E[ln X] = (lb*exp(a*r) - la)/(exp(a*r)-1) - 1/a
        z = a * r
        if z > 50:
            return lb - 1.0 / a
        elif z < -50:
            return la - 1.0 / a
        em = math.expm1(z)
        return (lb * math.exp(z) - la) / em - 1.0 / a

    # Solve mean_log_expected(s) = s_lx (strictly increasing in s!)
    lo, hi = -0.98, 25.0
    if mean_log_expected(lo) > s_lx or mean_log_expected(hi) < s_lx:
        return np.nan, np.nan, np.nan, n
    s_hat = optimize.brentq(lambda s: mean_log_expected(s) - s_lx, lo, hi, xtol=1e-10)

    def ll(s):
        a = s + 1.0
        z = a * r
        if abs(z) < 1e-6:
            logZ = la + math.log(r) + 0.5 * z
        elif z > 50:
            logZ = a * lb - math.log(a)
        elif z < -50:
            logZ = a * la + math.log(-math.expm1(z)) - math.log(-a) if a < 0 else a * lb - math.log(a)
        else:
            logZ = math.log(abs(math.expm1(z)) / abs(a)) + a * la
        return n * (s * s_lx - logZ)

    def cdf(vals, s):
        a = s + 1.0
        if abs(a * r) < 1e-6:
            return (np.log(vals) - la) / r
        if a > 0:
            u = (vals / wmax) ** a
            umin = (wmin / wmax) ** a
            return (u - umin) / (1.0 - umin)
        else:
            u = (vals / wmin) ** a
            umax = (wmax / wmin) ** a
            return (u - 1.0) / (umax - 1.0)

    xs = np.sort(x)
    emp = np.arange(1, n + 1) / n
    emp_prev = np.arange(0, n) / n
    fc = cdf(xs, s_hat)
    ks = float(np.max(np.maximum(np.abs(emp - fc), np.abs(emp_prev - fc))))
    return float(s_hat), float(ll(s_hat)), ks, n


def ll_at_s(w, wmin, wmax, s):
    x = w[(w >= wmin) & (w <= wmax)]
    n = len(x)
    if n < 5:
        return np.nan
    lx = float(np.mean(np.log(x)))
    la, lb = math.log(wmin), math.log(wmax)
    r = lb - la
    a = s + 1.0
    z = a * r
    if abs(z) < 1e-6:
        logZ = la + math.log(r) + 0.5 * z
    elif z > 50:
        logZ = a * lb - math.log(a)
    elif a < 0 and z < -50:
        logZ = a * la - math.log(-a)
    else:
        logZ = math.log(abs(math.expm1(z)) / abs(a)) + a * la
    return n * (s * lx - logZ)


def mle_powerlaw_left0(w, wmax):
    """Exact unbinned MLE for pdf p(w) ~ w^s on [0, wmax]."""
    x = w[(w > 0) & (w <= wmax)]
    n = len(x)
    if n < 20:
        return np.nan, n
    denom = float(np.sum(np.log(wmax / x)))
    if denom <= 0:
        return np.nan, n
    return float(n / denom - 1.0), n


def bootstrap_mle_by_parent(df_modes, pid_list, wmin, wmax, s_ghet, n_boot=400, seed=0):
    rng = np.random.default_rng(seed)
    # Pre-group log(w) and w by pid for fast bootstrap
    groups = {}
    for pid, g in df_modes.groupby("pid"):
        arr = g["omega"].to_numpy()
        arr = arr[(arr >= wmin) & (arr <= wmax)]
        if len(arr) > 0:
            groups[pid] = np.log(arr)
    pids = np.array(pid_list)
    n_p = len(pids)
    la, lb = math.log(wmin), math.log(wmax)
    r = lb - la

    def fit_from_stats(n, s_lx):
        if n < 20:
            return np.nan
        def mean_log_exp(s):
            a = s + 1.0
            z = a * r
            if abs(z) < 1e-6:
                return 0.5 * (la + lb) + a * r * r / 12.0
            if z > 50: return lb - 1.0 / a
            if z < -50: return la - 1.0 / a
            return (lb * math.exp(z) - la) / math.expm1(z) - 1.0 / a
        if mean_log_exp(-0.95) > s_lx or mean_log_exp(25.0) < s_lx:
            return np.nan
        return optimize.brentq(lambda s: mean_log_exp(s) - s_lx, -0.95, 25.0, xtol=1e-7)

    p_n = np.array([len(groups[p]) if p in groups else 0 for p in pids], dtype=np.int64)
    p_sum = np.array([float(groups[p].sum()) if p in groups else 0.0 for p in pids], dtype=np.float64)
    samples = []
    for _ in range(n_boot):
        idx = rng.integers(0, n_p, size=n_p)
        nn = int(p_n[idx].sum())
        if nn < 20:
            continue
        slx = float(p_sum[idx].sum()) / nn
        sh = fit_from_stats(nn, slx)
        if np.isfinite(sh):
            samples.append(sh)
    arr = np.array(samples)
    if len(arr) == 0:
        return {"se": np.nan, "ci95": [np.nan, np.nan]}
    return {
        "se": float(np.std(arr, ddof=1)),
        "ci95": [float(np.percentile(arr, 2.5)), float(np.percentile(arr, 97.5))],
        "p_ge_4": float(np.mean(arr >= 4.0)),
        "p_le_ghet": float(np.mean(arr <= s_ghet)) if np.isfinite(s_ghet) else np.nan,
    }


def read_pairs_bin(path):
    with open(path, "rb") as f:
        np_bytes = f.read(8)
        if len(np_bytes) < 8:
            return None
        n_p = struct.unpack("Q", np_bytes)[0]
        gap = np.frombuffer(f.read(n_p * 8), dtype=np.float64)
        sxy = np.frombuffer(f.read(n_p * 8), dtype=np.float64)
        stiff = np.frombuffer(f.read(n_p * 8), dtype=np.float64)
        n_pt = struct.unpack("Q", f.read(8))[0]
        psxy = np.frombuffer(f.read(n_pt * 8), dtype=np.float64)
    return gap, sxy, stiff, psxy


def analyze_prefix(prefix, pot, N, rho=1.0, eps_list=(0.2, 0.5, 1.0, 2.0, 5.0, 10.0, 1e9)):
    is_df = pd.read_csv(prefix + "_is.csv")
    md_df = pd.read_csv(prefix + "_modes.csv")
    kept = is_df[(is_df["conv"] == 1) & (is_df["saddle"] == 0)]
    n_is = len(kept)
    if n_is == 0:
        return None
    pids = sorted(kept["pid"].unique().tolist())

    K = float(kept["K"].mean())
    G = float(kept["G"].mean())
    p = float(kept["p"].mean())
    Z = float(kept["Z"].mean())
    Z_act = float(kept["Z_act"].mean())
    e_per_n = float(kept["e_per_n"].mean())
    fnorm_max = float(kept["fnorm"].max())
    L = (N / rho) ** (1.0 / 3.0)
    cT = math.sqrt(max(G, 1e-12) / rho)
    cL = math.sqrt(max(K + 4.0 * G / 3.0, 1e-12) / rho)
    cD = (3.0 / (cL ** -3 + 2.0 * cT ** -3)) ** (1.0 / 3.0)
    wD = (6.0 * math.pi ** 2 * rho) ** (1.0 / 3.0) * cD
    w0 = 2.0 * math.pi * cT / L

    m_val = POT_M.get(pot, np.nan)
    s_ghet = 3.0 + 2.0 / m_val if np.isfinite(m_val) else 3.0

    # Check mode coverage: max of per-IS max computed omega
    k_max_per_is = md_df.groupby(["pid", "qid"])["omega"].max()
    w_complete = float(k_max_per_is.min()) if len(k_max_per_is) > 0 else np.nan

    res = {
        "prefix": os.path.basename(prefix),
        "pot": pot,
        "m": None if not np.isfinite(m_val) else m_val,
        "s_ghet": s_ghet,
        "N": N,
        "n_parents": len(pids),
        "n_is_total": int(len(is_df)),
        "n_is_kept": n_is,
        "n_saddle": int((is_df["saddle"] == 1).sum()),
        "n_nonconv": int((is_df["conv"] == 0).sum()),
        "fnorm_max": fnorm_max,
        "e_per_n": e_per_n,
        "p": p, "K": K, "G": G, "p_over_K": p / K, "Z": Z, "Z_act": Z_act,
        "cT": cT, "cL": cL, "cD": cD, "wD": wD, "w0": w0, "w0_over_wD": w0 / wD,
        "w_complete": w_complete, "w_complete_over_w0": w_complete / w0,
        "total_norm_modes": int(3 * (N - 1) * n_is),
    }

    # Ultralocal fraction and properties (eps = 1.0, PR < 2/N)
    ul_mask = md_df["pr"] < 2.0 / N
    res["f_ul_below_w0"] = float(((md_df["omega"] < w0) & ul_mask).sum()) / res["total_norm_modes"]
    res["f_ul_in_k"] = float(ul_mask.sum()) / res["total_norm_modes"]
    res["f_gen_below_w0"] = float(((md_df["omega"] < w0) & (~ul_mask)).sum()) / res["total_norm_modes"]
    if ul_mask.sum() > 0:
        ul = md_df[ul_mask]
        res["ul_median_w1"] = float(ul["w1"].median())
        res["ul_median_z_top"] = float(ul["z_top"].median())
        res["ul_median_kmax_top"] = float(ul["kmax_top"].median())
        res["gen_median_kmax_top"] = float(md_df[~ul_mask]["kmax_top"].median())
        res["gen_median_z_top"] = float(md_df[~ul_mask]["z_top"].median())

    # Fits across epsilon thresholds and frequency windows
    fits = {}
    for eps in eps_list:
        tag = "unfiltered" if eps > 1e8 else f"eps_{eps:g}"
        sub = md_df[md_df["pr"] > (1.0 + eps) / N] if eps < 1e8 else md_df
        w_arr = sub["omega"].to_numpy()
        # Windows relative to w0 (primary) and fixed in w/wD
        eps_fits = {}
        for wtag, lo, hi in [
            ("0.05w0_0.70w0", 0.05 * w0, 0.70 * w0),
            ("0.15w0_0.70w0", 0.15 * w0, 0.70 * w0),
            ("0.20w0_0.80w0", 0.20 * w0, 0.80 * w0),
            ("0.25w0_0.75w0", 0.25 * w0, 0.75 * w0),
            ("0.30w0_0.85w0", 0.30 * w0, 0.85 * w0),
            ("0.02wD_0.07wD", 0.02 * wD, 0.07 * wD),
            ("0.03wD_0.08wD", 0.03 * wD, 0.08 * wD),
            ("0.04wD_0.10wD", 0.04 * wD, 0.10 * wD),
        ]:
            if hi > w_complete * 0.999:
                continue
            sh, ll_opt, ks, n_m = mle_powerlaw_trunc(w_arr, lo, hi)
            if not np.isfinite(sh):
                continue
            ll4 = ll_at_s(w_arr, lo, hi, 4.0)
            llg = ll_at_s(w_arr, lo, hi, s_ghet)
            d_entry = {
                "n_modes": n_m, "s_mle": sh, "ks": ks,
                "ll_opt": ll_opt, "ll_s4": ll4, "ll_ghet": llg,
                "d2ll_vs_s4": 2.0 * (ll_opt - ll4),
                "d2ll_vs_ghet": 2.0 * (ll_opt - llg),
                "d_ll_ghet_minus_s4": llg - ll4,
            }
            if tag in ("eps_1", "unfiltered", "eps_5") and wtag in ("0.20w0_0.80w0", "0.15w0_0.70w0", "0.25w0_0.75w0", "0.03wD_0.08wD"):
                bt = bootstrap_mle_by_parent(sub, pids, lo, hi, s_ghet, n_boot=400, seed=42)
                d_entry.update(bt)
            eps_fits[wtag] = d_entry
        # Left-uncensored MLE [0, 0.70 w0] and [0, 0.50 w0]
        for frac in (0.40, 0.55, 0.70, 0.85):
            hi = frac * w0
            if hi <= w_complete * 0.999:
                s0, n0 = mle_powerlaw_left0(w_arr, hi)
                eps_fits[f"left0_{frac:.2f}w0"] = {"n_modes": n0, "s_mle0": s0}
        fits[tag] = eps_fits
    res["fits"] = fits

    # Also test removing top-2-particle modes explicitly: w1 + w2 < 0.5
    sub2 = md_df[(md_df["w1"] + md_df["w2"]) < 0.5]
    w2a = sub2["omega"].to_numpy()
    sh2, _, ks2, n2 = mle_powerlaw_trunc(w2a, 0.20 * w0, 0.80 * w0)
    bt2 = bootstrap_mle_by_parent(sub2, pids, 0.20 * w0, 0.80 * w0, s_ghet, n_boot=300, seed=7)
    res["filter_top2_lt_0.5_0.20_0.80w0"] = {"n_modes": n2, "s_mle": sh2, "ks": ks2, **bt2}

    # Cumulative DOS profile F_>(omega) on log grid (eps=1)
    sub1 = md_df[md_df["pr"] > 2.0 / N]["omega"].to_numpy()
    sub1_s = np.sort(sub1)
    sub_all_s = np.sort(md_df["omega"].to_numpy())
    sub_ul_s = np.sort(md_df[ul_mask]["omega"].to_numpy())
    wgrid = np.geomspace(0.005 * wD, min(0.18 * wD, w_complete * 0.98), 40)
    F_gen = np.searchsorted(sub1_s, wgrid) / res["total_norm_modes"]
    F_tot = np.searchsorted(sub_all_s, wgrid) / res["total_norm_modes"]
    F_ul = np.searchsorted(sub_ul_s, wgrid) / res["total_norm_modes"]
    res["cdf_grid"] = {
        "w_over_wD": (wgrid / wD).tolist(),
        "w_over_w0": (wgrid / w0).tolist(),
        "F_gen": F_gen.tolist(),
        "F_tot": F_tot.tolist(),
        "F_ul": F_ul.tolist(),
    }

    # Pair & particle stress power-law exponents p(sigma) ~ sigma^{-alpha} for small sigma
    pb_path = prefix + "_pairs.bin"
    if os.path.exists(pb_path):
        pdata = read_pairs_bin(pb_path)
        if pdata is not None:
            gap, sxy, stiff, psxy = pdata
            res["n_pairs_stats"] = int(len(gap))
            res["frac_gap_lt_0.02"] = float(np.mean(gap < 0.02))
            res["frac_gap_lt_0.05"] = float(np.mean(gap < 0.05))
            res["frac_stiff_neg"] = float(np.mean(stiff < 0.0))
            # Scale stress by G (matching Lerner-Bouchbinder)
            s_pair = sxy / G
            s_part = np.abs(psxy) / G
            res["alpha_ghet"] = (1.0 - 1.0 / m_val) if np.isfinite(m_val) else 1.0
            # MLE for pdf p(x) ~ x^{-alpha} on [lo, hi] (note s = -alpha!)
            for label, arr in [("pair_sxy_over_G", s_pair), ("part_sxy_over_G", s_part)]:
                for lo, hi in [(1e-7, 1e-4), (1e-6, 1e-3), (1e-5, 1e-2), (1e-4, 1e-2)]:
                    s_neg, _, ks_s, ns = mle_powerlaw_trunc(arr, lo, hi)
                    if np.isfinite(s_neg):
                        res[f"{label}_alpha_{lo:.0e}_{hi:.0e}"] = {"alpha": -s_neg, "n": ns, "ks": ks_s}
            # Pair gap exponent
            res["frac_pair_sxy_lt_1e-4G"] = float(np.mean(s_pair < 1e-4))
            res["frac_pair_sxy_lt_1e-3G"] = float(np.mean(s_pair < 1e-3))
            res["frac_part_sxy_lt_1e-3G"] = float(np.mean(s_part < 1e-3))
            res["frac_part_sxy_lt_1e-4G"] = float(np.mean(s_part < 1e-4))
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("manifest", help="JSON list of {prefix, pot, N, rho}")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    items = json.load(open(args.manifest))
    out = []
    for it in items:
        r = analyze_prefix(it["prefix"], it["pot"], it["N"], it.get("rho", 1.0))
        if r is not None:
            r["label"] = it.get("label", it["prefix"])
            r["Tp"] = it.get("Tp", None)
            r["kappa"] = it.get("kappa", None)
            out.append(r)
            f1 = r["fits"].get("eps_1", {}).get("0.20w0_0.80w0", {})
            fu = r["fits"].get("unfiltered", {}).get("0.20w0_0.80w0", {})
            print(f"{r['label']:28s} N={r['N']:4d} IS={r['n_is_kept']:4d} "
                  f"p={r['p']:.3f} K={r['K']:.2f} G={r['G']:.2f} w0/wD={r['w0_over_wD']:.3f} "
                  f"f_ul={r['f_ul_below_w0']:.2e} | "
                  f"s(unfilt)={fu.get('s_mle', np.nan):.3f}+-{fu.get('se', np.nan):.3f} | "
                  f"s(eps1)={f1.get('s_mle', np.nan):.3f}+-{f1.get('se', np.nan):.3f} "
                  f"(GHET={r['s_ghet']:.2f}, n={f1.get('n_modes',0)}, KS={f1.get('ks',np.nan):.3f})")
    json.dump(out, open(args.out, "w"), indent=2)


if __name__ == "__main__":
    main()
