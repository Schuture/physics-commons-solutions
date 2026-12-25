import json, time
import numpy as np
import scipy.spatial.distance as ssd
import sys; import os; _HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, _HERE)
from vr_gaps import build_vr_complex, gaps_hodge, gaps_dense, sample_s1, sample_s2, sample_t2_dist

def summarize(vals):
    arr = np.array([v for v in vals if v is not None and not np.isnan(v)], float)
    if len(arr) == 0:
        return {"n": 0}
    q25, med, q75 = np.percentile(arr, [25, 50, 75])
    return {
        "n": int(len(arr)),
        "min": float(arr.min()),
        "q25": float(q25),
        "median": float(med),
        "q75": float(q75),
        "max": float(arr.max()),
        "mean": float(arr.mean()),
    }

def fit_power_law(Ns, ys):
    Ns = np.array(Ns, float); ys = np.array(ys, float)
    mask = np.isfinite(ys) & (ys > 0)
    Ns, ys = Ns[mask], ys[mask]
    if len(Ns) < 3:
        return None
    lx, ly = np.log(Ns), np.log(ys)
    slope, intercept = np.polyfit(lx, ly, 1)
    resid = ly - (slope * lx + intercept)
    se = float(np.sqrt(np.sum(resid**2) / max(1, len(Ns) - 2) / np.sum((lx - lx.mean())**2)))
    r2 = float(1.0 - np.sum(resid**2) / np.sum((ly - ly.mean())**2)) if np.var(ly) > 0 else 1.0
    return {"slope": float(slope), "se": se, "r2": r2, "intercept": float(intercept), "n_pts": int(len(Ns))}

def run_suite(name, sampler, k, Ns, mu_fn, n_seeds, seed_base, dense_check_first=True):
    t_start = time.time()
    rng = np.random.default_rng(seed_base)
    records = []
    print(f"\n=== {name} (k={k}, seeds={n_seeds}) ===")
    for N in Ns:
        mui, muj = mu_fn(N)
        t0 = time.time()
        rows = []
        skipped = 0
        for sd in range(n_seeds):
            D = sampler(rng, N)
            Si = build_vr_complex(D, mui, k + 1)
            Sj = build_vr_complex(D, muj, k + 1)
            if len(Sj[k]) > 2200 or (min(len(Sj[k]), len(Sj[k+1])) > 2200):
                skipped += 1
                continue
            g = gaps_hodge(Si, Sj, k=k)
            if dense_check_first and sd == 0 and N == Ns[0]:
                gd = gaps_dense(Si, Sj, k=k)
                assert gd["betti_pers"] == g["betti_pers"], (name, N, gd["betti_pers"], g["betti_pers"])
                for key in ["lam_dki", "lam_dkpj", "lam_pp"]:
                    if not (np.isnan(gd[key]) and np.isnan(g[key])):
                        assert abs(gd[key] - g[key]) < 1e-9, (name, N, key, gd[key], g[key])
            rows.append({
                "seed": sd,
                "mui": float(mui),
                "muj": float(muj),
                "S_km1_i": len(Si[k-1]),
                "S_k_i": len(Si[k]),
                "S_k_j": len(Sj[k]),
                "S_kp1_j": len(Sj[k+1]),
                "betti_j": g["betti_j"],
                "betti_pers": g["betti_pers"],
                "n_betw": g["n_betw"],
                "lam_dki": None if np.isnan(g["lam_dki"]) else g["lam_dki"],
                "lam_dkpj": None if np.isnan(g["lam_dkpj"]) else g["lam_dkpj"],
                "lam_pp": g["lam_pp"],
            })
        dt = time.time() - t0
        l1s = [r["lam_dki"] for r in rows]
        l2s = [r["lam_dkpj"] for r in rows]
        lpps_all = [r["lam_pp"] for r in rows]
        lpps_pers = [r["lam_pp"] for r in rows if r["betti_pers"] > 0 and r["n_betw"] > 0]
        bps = [r["betti_pers"] for r in rows]
        frac_pers = sum(1 for b in bps if b > 0) / max(1, len(bps))
        s1, s2, sp_all, sp_p = summarize(l1s), summarize(l2s), summarize(lpps_all), summarize(lpps_pers)
        rec = {
            "N": N, "mui": float(mui), "muj": float(muj), "n_ok": len(rows), "n_skip": skipped,
            "frac_pers": frac_pers,
            "betti_pers_counts": {str(b): bps.count(b) for b in sorted(set(bps))},
            "lam_dki": s1, "lam_dkpj": s2,
            "lam_pp_all": sp_all, "lam_pp_nontriv": sp_p,
            "lam_dki_direct": summarize([v/np.sqrt(N) for v in l1s if v is not None]),
            "lam_dkpj_direct": summarize([v/np.sqrt(N) for v in l2s if v is not None]),
            "lam_dki_compact": summarize([v/np.sqrt((N+1)*(k+1)) for v in l1s if v is not None]),
            "lam_dkpj_compact": summarize([v/np.sqrt((N+1)*(k+2)) for v in l2s if v is not None]),
            "mean_Sk_j": float(np.mean([r["S_k_j"] for r in rows])) if rows else 0.0,
            "mean_Skp1_j": float(np.mean([r["S_kp1_j"] for r in rows])) if rows else 0.0,
            "rows": rows,
        }
        records.append(rec)
        pp_str = f"med={sp_p['median']:.4e} [{sp_p['q25']:.3e},{sp_p['q75']:.3e}] min={sp_p['min']:.3e} (n={sp_p['n']})" if sp_p["n"] > 0 else "all 1.0"
        d1_str = f"{s1['median']:.4f} (min {s1['min']:.4f})" if s1["n"] else "nan"
        d2_str = f"{s2['median']:.4f} (min {s2['min']:.4f})" if s2["n"] else "nan"
        print(f"  N={N:3d} ({mui:.3f},{muj:.3f}) {dt:5.2f}s |Skj|={rec['mean_Sk_j']:6.1f} |Sk+1j|={rec['mean_Skp1_j']:7.1f} pers={frac_pers:.2f} | d{k}i={d1_str} | d{k+1}j={d2_str} | PP_nt: {pp_str}")

    # Fits on medians (all N, and dropping first N to check convergence!)
    fits = {}
    for label, getter in [
        ("lam_dki_med", lambda r: r["lam_dki"].get("median", np.nan)),
        ("lam_dkpj_med", lambda r: r["lam_dkpj"].get("median", np.nan)),
        ("lam_dki_min", lambda r: r["lam_dki"].get("min", np.nan)),
        ("lam_dkpj_min", lambda r: r["lam_dkpj"].get("min", np.nan)),
        ("lam_pp_nontriv_med", lambda r: r["lam_pp_nontriv"].get("median", np.nan)),
        ("lam_pp_nontriv_min", lambda r: r["lam_pp_nontriv"].get("min", np.nan)),
    ]:
        xs = [r["N"] for r in records]
        ys = [getter(r) for r in records]
        fits[label + "_all"] = fit_power_law(xs, ys)
        fits[label + "_hi"] = fit_power_law(xs[1:], ys[1:])
        fits[label + "_no_last"] = fit_power_law(xs[:-1], ys[:-1])
    print(f"  Slopes (all | drop-first | drop-last): "
          f"d{k}i={_fs(fits['lam_dki_med_all'])}/{_fs(fits['lam_dki_med_hi'])}/{_fs(fits['lam_dki_med_no_last'])}  "
          f"d{k+1}j={_fs(fits['lam_dkpj_med_all'])}/{_fs(fits['lam_dkpj_med_hi'])}/{_fs(fits['lam_dkpj_med_no_last'])}  "
          f"PP_nt={_fs(fits['lam_pp_nontriv_med_all'])}/{_fs(fits['lam_pp_nontriv_med_hi'])}/{_fs(fits['lam_pp_nontriv_med_no_last'])}")
    print(f"  Total time: {time.time() - t_start:.1f}s")
    return {"name": name, "k": k, "Ns": Ns, "records": records, "fits": fits}

def _fs(f):
    return "n/a" if f is None else f"{f['slope']:+.3f}±{f['se']:.3f}"

def s1_D(rng, N):
    return ssd.squareform(ssd.pdist(sample_s1(rng, N)))

def s2_D(rng, N):
    return ssd.squareform(ssd.pdist(sample_s2(rng, N)))

def t2_D(rng, N):
    return sample_t2_dist(rng, N)

if __name__ == "__main__":
    results = {}
    # 1. S^1 (k=1)
    # 1a. Fixed physical persistent (0.7, 1.2)
    results["S1_k1_fixed_0.7_1.2"] = run_suite(
        "S1 k=1 fixed physical (0.7, 1.2)", s1_D, 1, [24, 32, 40, 48, 60, 72, 84],
        lambda N: (0.7, 1.2), 25, 1001)
    # 1b. Fixed physical persistent (0.5, 1.0) -> ratio 0.5, smaller density so up to N=100!
    results["S1_k1_fixed_0.5_1.0"] = run_suite(
        "S1 k=1 fixed physical (0.5, 1.0)", s1_D, 1, [32, 48, 64, 80, 96, 112],
        lambda N: (0.5, 1.0), 25, 1002)
    # 1c. Adaptive connectivity mu_i vs fixed macroscopic mu_j=1.0 (predict PP ~ (log N / N)^3!)
    results["S1_k1_adapt_fixed_1.0"] = run_suite(
        "S1 k=1 adaptive mu_i=2sin(2lnN/N) vs fixed mu_j=1.0", s1_D, 1, [24, 36, 48, 64, 80, 96, 112],
        lambda N: (2*np.sin(2.0*np.log(N)/N), 1.0), 25, 1003)
    # 1d. Adaptive both (ratio ~ 2)
    results["S1_k1_adapt_both"] = run_suite(
        "S1 k=1 adaptive both (2lnN/N, 4lnN/N)", s1_D, 1, [24, 36, 48, 64, 96, 128],
        lambda N: (2*np.sin(2.0*np.log(N)/N), 2*np.sin(4.0*np.log(N)/N)), 25, 1004)
    # 1e. Near-death critical: mu_j = 1.72 (just below sqrt(3)=1.7321)
    results["S1_k1_neardeath_1.72"] = run_suite(
        "S1 k=1 near-death (0.7, 1.72)", s1_D, 1, [24, 32, 40, 48, 60],
        lambda N: (0.7, 1.72), 20, 1005)
    # 1f. Past-death: mu_j = 1.74 (beta_1=0 expected)
    results["S1_k1_pastdeath_1.74"] = run_suite(
        "S1 k=1 past-death (0.7, 1.74)", s1_D, 1, [24, 32, 40, 48],
        lambda N: (0.7, 1.74), 15, 1006)

    # Save checkpoint after S1
    with open(os.path.join(_HERE, "data", "random_results.json"), "w") as f:
        json.dump(results, f)

    # 2. S^2 (k=1 and k=2)
    results["S2_k1_fixed_0.8_1.2"] = run_suite(
        "S2 k=1 fixed (0.8, 1.2) [trivial H1]", s2_D, 1, [16, 24, 32, 40, 48, 60],
        lambda N: (0.8, 1.2), 20, 2001)
    results["S2_k2_fixed_1.1_1.45"] = run_suite(
        "S2 k=2 fixed physical (1.1, 1.45) [H2 void]", s2_D, 2, [16, 20, 24, 28, 32, 36, 40],
        lambda N: (1.1, 1.45), 20, 2002)
    results["S2_k2_fixed_1.0_1.50"] = run_suite(
        "S2 k=2 fixed wider (1.0, 1.50) [H2 void]", s2_D, 2, [16, 20, 24, 28, 32, 36],
        lambda N: (1.0, 1.50), 20, 2003)
    results["S2_k2_neardeath_1.62"] = run_suite(
        "S2 k=2 near-death (1.15, 1.62) [sqrt(8/3)=1.633]", s2_D, 2, [16, 20, 24, 28, 32],
        lambda N: (1.15, 1.62), 15, 2004)

    with open(os.path.join(_HERE, "data", "random_results.json"), "w") as f:
        json.dump(results, f)

    # 3. T^2 flat torus [0,1)^2 (k=1 and k=2)
    results["T2_k1_fixed_0.20_0.30"] = run_suite(
        "T2 k=1 fixed physical (0.20, 0.30) [H1 beta=2]", t2_D, 1, [24, 32, 40, 48, 60, 72, 84],
        lambda N: (0.20, 0.30), 20, 3001)
    results["T2_k1_adapt_fixed_0.30"] = run_suite(
        "T2 k=1 adaptive mu_i=0.8sqrt(lnN/N) vs fixed 0.30", t2_D, 1, [24, 36, 48, 64, 80, 96],
        lambda N: (0.8*np.sqrt(np.log(N)/N), 0.30), 20, 3002)
    results["T2_k1_neardeath_0.33"] = run_suite(
        "T2 k=1 near-death (0.20, 0.33)", t2_D, 1, [24, 36, 48, 60],
        lambda N: (0.20, 0.33), 20, 3003)
    results["T2_k2_fixed_0.24_0.31"] = run_suite(
        "T2 k=2 fixed physical (0.24, 0.31) [H2 beta=1]", t2_D, 2, [24, 30, 36, 42, 48],
        lambda N: (0.24, 0.31), 15, 3004)

    with open(os.path.join(_HERE, "data", "random_results.json"), "w") as f:
        json.dump(results, f)
    print("\nALL BENCHMARKS COMPLETE -> data/random_results.json")
