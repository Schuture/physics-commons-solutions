import json, time
import numpy as np
import scipy.spatial.distance as ssd
import sys; import os; _HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, _HERE)
from vr_gaps import build_vr_complex, gaps_hodge, gaps_dense, sample_s1, sample_s2, sample_t2_dist
from run_random_benchmarks import summarize, fit_power_law, _fs

def fibonacci_sphere(N, jitter=0.0, rng=None):
    # Golden-angle quasi-uniform points on unit S^2
    i = np.arange(N, dtype=float)
    z = 1.0 - 2.0 * (i + 0.5) / N
    r = np.sqrt(np.maximum(0.0, 1.0 - z * z))
    phi = np.pi * (3.0 - np.sqrt(5.0)) * i
    X = np.column_stack([r * np.cos(phi), r * np.sin(phi), z])
    if jitter > 0.0 and rng is not None:
        X = X + rng.normal(scale=jitter / np.sqrt(N), size=X.shape)
        X /= np.linalg.norm(X, axis=1, keepdims=True)
    return X

def s1_birth_mu(pts):
    # Exact birth threshold of H_1 on S^1 = max consecutive chord length
    th = np.sort(np.arctan2(pts[:, 1], pts[:, 0]))
    gaps = np.diff(np.append(th, th[0] + 2 * np.pi))
    max_gap = float(gaps.max())
    return 2.0 * np.sin(0.5 * max_gap) + 1e-9

def run_custom(name, builder_fn, k, Ns, n_seeds, seed_base, dense_check_first=True):
    t_start = time.time()
    rng = np.random.default_rng(seed_base)
    records = []
    print(f"\n=== {name} (k={k}, seeds={n_seeds}) ===")
    for N in Ns:
        t0 = time.time()
        rows = []
        skipped = 0
        while len(rows) + skipped < n_seeds:
            D, mui, muj = builder_fn(rng, N)
            if mui > muj + 1e-12:
                skipped += 1
                continue
            Si = build_vr_complex(D, mui, k + 1)
            Sj = build_vr_complex(D, muj, k + 1)
            if len(Sj[k]) > 2400 or (min(len(Sj[k]), len(Sj[k+1])) > 2400):
                skipped += 1
                continue
            g = gaps_hodge(Si, Sj, k=k, eigh_max=2400)
            if dense_check_first and len(rows) == 0 and N == Ns[0]:
                gd = gaps_dense(Si, Sj, k=k)
                assert gd["betti_pers"] == g["betti_pers"], (name, N, gd["betti_pers"], g["betti_pers"])
                for key in ["lam_dki", "lam_dkpj", "lam_pp"]:
                    if not (np.isnan(gd[key]) and np.isnan(g[key])):
                        assert abs(gd[key] - g[key]) < 1e-9, (name, N, key, gd[key], g[key])
            rows.append({
                "seed": len(rows), "mui": float(mui), "muj": float(muj),
                "S_k_i": len(Si[k]), "S_k_j": len(Sj[k]), "S_kp1_j": len(Sj[k+1]),
                "betti_j": g["betti_j"], "betti_pers": g["betti_pers"], "n_betw": g["n_betw"],
                "lam_dki": None if np.isnan(g["lam_dki"]) else g["lam_dki"],
                "lam_dkpj": None if np.isnan(g["lam_dkpj"]) else g["lam_dkpj"],
                "lam_pp": g["lam_pp"],
            })
        dt = time.time() - t0
        l1s = [r["lam_dki"] for r in rows]
        l2s = [r["lam_dkpj"] for r in rows]
        lpps_p = [r["lam_pp"] for r in rows if r["betti_pers"] > 0 and r["n_betw"] > 0]
        bps = [r["betti_pers"] for r in rows]
        fp = sum(1 for b in bps if b > 0) / max(1, len(bps))
        s1, s2, sp = summarize(l1s), summarize(l2s), summarize(lpps_p)
        mui_med = float(np.median([r["mui"] for r in rows])) if rows else np.nan
        muj_med = float(np.median([r["muj"] for r in rows])) if rows else np.nan
        rec = {
            "N": N, "mui_med": mui_med, "muj_med": muj_med, "n_ok": len(rows), "n_skip": skipped,
            "frac_pers": fp, "betti_pers_counts": {str(b): bps.count(b) for b in sorted(set(bps))},
            "lam_dki": s1, "lam_dkpj": s2, "lam_pp_nontriv": sp,
            "lam_pp_all": summarize([r["lam_pp"] for r in rows]),
            "lam_dki_direct": summarize([v/np.sqrt(N) for v in l1s if v is not None]),
            "lam_dkpj_direct": summarize([v/np.sqrt(N) for v in l2s if v is not None]),
            "lam_dki_compact": summarize([v/np.sqrt((N+1)*(k+1)) for v in l1s if v is not None]),
            "lam_dkpj_compact": summarize([v/np.sqrt((N+1)*(k+2)) for v in l2s if v is not None]),
            "mean_Sk_j": float(np.mean([r["S_k_j"] for r in rows])) if rows else 0.0,
            "mean_Skp1_j": float(np.mean([r["S_kp1_j"] for r in rows])) if rows else 0.0,
            "rows": rows,
        }
        records.append(rec)
        pp_str = f"med={sp['median']:.4e} [{sp['q25']:.3e},{sp['q75']:.3e}] min={sp['min']:.3e} (n={sp['n']})" if sp["n"] > 0 else "all 1.0"
        d1_str = f"{s1['median']:.4f} (min {s1['min']:.4f})" if s1["n"] else "nan"
        d2_str = f"{s2['median']:.4f} (min {s2['min']:.4f})" if s2["n"] else "nan"
        print(f"  N={N:3d} ({mui_med:.3f},{muj_med:.3f}) {dt:5.2f}s |Skj|={rec['mean_Sk_j']:6.1f} |Sk+1j|={rec['mean_Skp1_j']:7.1f} pers={fp:.2f} | d{k}i={d1_str} | d{k+1}j={d2_str} | PP_nt: {pp_str}")
    fits = {}
    for label, getter in [
        ("lam_dki_med", lambda r: r["lam_dki"].get("median", np.nan)),
        ("lam_dkpj_med", lambda r: r["lam_dkpj"].get("median", np.nan)),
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

if __name__ == "__main__":
    out = {}
    # 1. S^1 random: TRUE birth threshold (mu_i = max consecutive chord) vs fixed macroscopic mu_j = 1.0!
    def s1_birth_fn(rng, N):
        pts = sample_s1(rng, N)
        return ssd.squareform(ssd.pdist(pts)), s1_birth_mu(pts), 1.0
    out["S1_k1_birth_vs_1.0"] = run_custom(
        "S1 k=1 random birth-threshold vs fixed mu_j=1.0", s1_birth_fn, 1,
        [32, 48, 64, 80, 96, 112], 25, 4001)

    # 2. S^1 random: birth threshold vs 2 * birth threshold
    def s1_birth_2x_fn(rng, N):
        pts = sample_s1(rng, N)
        mb = s1_birth_mu(pts)
        return ssd.squareform(ssd.pdist(pts)), mb, min(1.5, 2.0 * mb)
    out["S1_k1_birth_vs_2xbirth"] = run_custom(
        "S1 k=1 random birth-threshold vs min(1.5, 2*birth)", s1_birth_2x_fn, 1,
        [24, 32, 48, 64, 96, 128], 25, 4002)

    # 3. S^2 Fibonacci sphere (quasi-uniform, exact deterministic jitter=0) k=2 TRUE H_2 void!
    def s2_fib_fixed(rng, N):
        X = fibonacci_sphere(N, jitter=0.0)
        return ssd.squareform(ssd.pdist(X)), 1.05, 1.45
    out["S2_fib_k2_1.05_1.45"] = run_custom(
        "S2 Fibonacci k=2 fixed (1.05, 1.45) [H2 beta=1]", s2_fib_fixed, 2,
        [16, 20, 24, 28, 32, 36, 40, 44], 1, 4003)

    # 4. S^2 Fibonacci sphere k=2 fixed (1.20, 1.50) -> compare vs 1 - sqrt(1 - (1.2/1.5)^8) = 0.0877!
    def s2_fib_fixed2(rng, N):
        X = fibonacci_sphere(N, jitter=0.0)
        return ssd.squareform(ssd.pdist(X)), 1.20, 1.50
    out["S2_fib_k2_1.20_1.50"] = run_custom(
        "S2 Fibonacci k=2 fixed (1.20, 1.50) [H2 beta=1]", s2_fib_fixed2, 2,
        [16, 20, 24, 28, 32, 36, 40], 1, 4004)

    # 5. S^2 Fibonacci + jitter k=2 scale-separated (mu_i = 3.2/sqrt(N) vs fixed mu_j=1.45) -> test N^{-4}?!
    def s2_fib_sep(rng, N):
        X = fibonacci_sphere(N, jitter=0.15, rng=rng)
        return ssd.squareform(ssd.pdist(X)), max(0.85, 4.2 / np.sqrt(N)), 1.45
    out["S2_fib_k2_adapt_vs_1.45"] = run_custom(
        "S2 jittered-Fibonacci k=2 adapt 4.2/sqrt(N) vs 1.45", s2_fib_sep, 2,
        [20, 24, 28, 32, 36, 40], 5, 4005)

    # 6. S^2 random i.i.d. k=2 at HIGHER density (1.30, 1.55) / (1.35, 1.58)
    def s2_rand_k2(rng, N):
        X = sample_s2(rng, N)
        return ssd.squareform(ssd.pdist(X)), 1.35, 1.58
    out["S2_rand_k2_1.35_1.58"] = run_custom(
        "S2 random i.i.d. k=2 (1.35, 1.58) [H2 void]", s2_rand_k2, 2,
        [20, 24, 28, 32, 36], 15, 4006)

    # 7. T^2 k=1 push beyond N=84 -> N=100, 120! (Verify d2j upward turn & PP_nt -> 0.1042!)
    def t2_fixed_hi(rng, N):
        return sample_t2_dist(rng, N), 0.20, 0.30
    out["T2_k1_fixed_0.20_0.30_hi"] = run_custom(
        "T2 k=1 fixed (0.20, 0.30) extended [N=72..112]", t2_fixed_hi, 1,
        [72, 84, 96, 112], 15, 4007)

    # 8. T^2 k=1 jittered regular grid (to test clean H1 and H2 persistence!)
    # 9. T^2 k=2 random i.i.d. at (0.27, 0.33)? Check quickly!
    # Also save!
    with open(os.path.join(_HERE, "data", "followup_results.json"), "w") as f:
        json.dump(out, f)
    print("\nALL FOLLOWUP BENCHMARKS COMPLETE -> data/followup_results.json")
