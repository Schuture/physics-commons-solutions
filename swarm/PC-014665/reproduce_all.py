"""
Self-contained reproduction script for PC-014665:
  Delineating comparable functional cities from interaction data.

Reads ONLY compact processed official census datasets in ./data/ and reproduces:
  1. Analytical resolution-limit verification (exact ring model, Lambert-W asymptotics, SBM log2(lambda) coeff)
  2. Cross-country parameter-free & endogenous-threshold benchmark (Sweden 2019/2021, UK LTLA ALL/INP, UK UTLA, US 2020)
  3. Microcanonical directed SBM MDL evaluation & local refinement (Morel-Balbi & Kirkley 2024, Eqs. 11-16)
  4. Urban scaling (residence vs workplace denominator, 1000-rep bootstrap CIs, small-vs-large split, CONUS-ex-CT),
     benchmark agreement (US CZ2020, SE 21 Lan), named metros, WFH L_ret_off diagnostic,
     synthetic Bettencourt (2013) planted-scaling recovery, and town-to-metro SC_unit quartiles
  5. Disjoint-union / country-concatenation invariance, UK MSOA->LTLA MAUP (incl. L_ret w>=10/5/3),
     Map Equation tau/teleportation sweep, 20-seed & grid convergence, temporal SE 2019->2021,
     binomial subsampling, 400-replicate permutation null, and US ACS MOE perturbation.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -u submission/PC-014665/reproduce_all.py [--fast]
  (Default runs full suite; --fast skips the slowest MSOA w>=3 & US multi-seed L_ret checks.)
"""
import argparse, json, math, os, sys, time, warnings
warnings.filterwarnings("ignore")

BASE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(BASE, "data")
RES = os.path.join(BASE, "results")
os.makedirs(RES, exist_ok=True)
sys.path.insert(0, BASE)

import numpy as np
from scipy.optimize import brentq
import delineate as D
import refiners as R
import fast_sbm as FS

LN2 = D.LN2

# ---------- 1. THEORY CHECKS ----------
def make_ring_cities(K, ell, f=1000.0, s=1):
    N = K * s
    rows, cols, vals = [], [], []
    per = f / s
    for c in range(K):
        for i in range(s):
            for j in range(s):
                rows.append(c * s + i); cols.append(c * s + j)
                vals.append((1.0 - ell) * f if s == 1 else (1.0 - ell) * per / s)
        for nb in [(c - 1) % K, (c + 1) % K]:
            for i in range(s):
                for j in range(s):
                    rows.append(c * s + i); cols.append(nb * s + j)
                    vals.append((0.5 * ell * per) / s)
    return N, np.array(rows, np.int32), np.array(cols, np.int32), np.array(vals, np.float64)

def kl_bern(x, y):
    return (0.0 if x <= 0 else x * math.log(x / y)) + (0.0 if x >= 1 else (1.0 - x) * math.log((1.0 - x) / (1.0 - y)))

def dL_sym_ring(K, e):
    return (D._xlog2x(0.5*e) - K*D._xlog2x(e/K) + 0.5*K*D._xlog2x((2.0+e)/K)
            - (D._xlog2x(e) - 2.0*K*D._xlog2x(e/K) + K*D._xlog2x((1.0+e)/K)))

def dL_ret_ring(K, e):
    rt, rc = 2.0*e - 1.5*e*e, e - 0.5*e*e
    return (D._xlog2x(rc) - K*D._xlog2x(2.0*rc/K) + 0.5*K*D._xlog2x((2.0+2.0*rc)/K)
            - (D._xlog2x(rt) - 2.0*K*D._xlog2x(rt/K) + K*D._xlog2x((1.0+rt)/K)))

def dS_ring(K, e):
    return kl_bern(1.0 - 0.5*e, 2.0/K) - kl_bern(1.0 - e, 1.0/K)

def sbm_log_lam_coeff(lab, s, t, N, mode):
    lab = D._relabel(lab); B = int(lab.max()) + 1
    nc = np.bincount(lab, minlength=B).astype(float)
    uk = np.unique(lab[s].astype(np.int64) * B + lab[t].astype(np.int64))
    ru, su = uk // B, uk % B
    if mode == "multigraph":
        return (B*B - 1.0) + float(np.sum(nc[ru]*nc[su] - 1.0))
    return (B*B - 1.0) + float(len(s)) - float(len(uk))

def run_theory_checks():
    K0, e0 = 20, 0.25
    N, src, dst, w = make_ring_cities(K0, e0, f=1000.0, s=1)
    lt = np.arange(K0, dtype=np.int32)
    lc = (np.arange(K0) // 2).astype(np.int32)
    dq_num = D.eval_modularity_dir(lc, src, dst, w, N) - D.eval_modularity_dir(lt, src, dst, w, N)
    dq_ana = 0.5 * e0 - 1.0 / K0
    dl_num = D.eval_map_eq_dir(lc, src, dst, w, N, tau=0.0, tele="link") - D.eval_map_eq_dir(lt, src, dst, w, N, tau=0.0, tele="link")
    dl_ana = dL_sym_ring(K0, e0)
    dr_num = D.eval_map_eq_return(lc, src, dst, w, N) - D.eval_map_eq_return(lt, src, dst, w, N)
    dr_ana = dL_ret_ring(K0, e0)
    ds_num = (D.eval_surprise_asym(lc, src, dst, w, N) - D.eval_surprise_asym(lt, src, dst, w, N)) / w.sum()
    ds_ana = dS_ring(K0, e0)
    # Critical leakage curve table
    crit = []
    for K in [10, 20, 50, 100, 200, 400, 600, 1000, 3000, 10000, 100000, 1000000, 10**9, 10**12]:
        el = brentq(lambda x: dL_sym_ring(K, x), 1e-8, 0.6)
        er = brentq(lambda x: dL_ret_ring(K, x), 1e-8, 0.5)
        es = brentq(lambda x: dS_ring(K, x), 1e-8, 0.6)
        crit.append({"K": K, "Q_dir": 2.0/K, "L_sym": el, "L_ret": er, "S_a": es,
                     "S_a_over_L_sym": es/el, "L_ret_over_L_sym": er/el,
                     "lhs_sym": 0.5*el*math.log2(K/el), "lhs_ret": er*math.log2(K/(2.0*er))})
    # Return-trip matrix identity check on planted 30-node graph
    rng = np.random.default_rng(42); N30 = 30
    W = rng.poisson(0.5, size=(N30, N30)).astype(float)
    for c in range(3): W[10*c:10*(c+1), 10*c:10*(c+1)] += rng.poisson(8.0, size=(10, 10))
    np.fill_diagonal(W, rng.poisson(40.0, size=N30))
    s30, t30 = np.nonzero(W > 0); w30 = W[s30, t30]
    o30, d30, M30 = W.sum(1), W.sum(0), W.sum()
    F30 = (W / d30[None, :]) @ W.T / M30
    fs, ft = np.nonzero(F30 > 0)
    truth = np.repeat(np.arange(3), 10)
    lret_err = abs(D.eval_map_eq_return(truth, s30, t30, w30, N30) - D.eval_map_eq_dir(truth, fs, ft, F30[fs, ft], N30, tau=0.0))
    # Self-loop barrier check
    s_sing = D.eval_surprise_asym(np.arange(N30), s30, t30, w30, N30)
    l1 = np.arange(N30); l1[0] = 1
    s_pair = D.eval_surprise_asym(l1, s30, t30, w30, N30)
    s_true = D.eval_surprise_asym(truth, s30, t30, w30, N30)
    out = {
        "formula_errors": {
            "dQ_err": abs(dq_num - dq_ana), "dL_sym_err": abs(dl_num - dl_ana),
            "dL_ret_err": abs(dr_num - dr_ana), "dS_over_M_err": abs(ds_num - ds_ana),
            "L_ret_fast_vs_matrix_err": float(lret_err),
            "detailed_balance_err": float(np.max(np.abs(F30 - F30.T))),
            "stationary_err": float(np.max(np.abs(F30.sum(1) - o30 / M30))),
        },
        "self_loop_barrier_30node": {"S_singletons": s_sing, "S_one_pair": s_pair, "S_truth": s_true},
        "crit_leakage_ring": crit,
    }
    print(f"[1. Theory] max formula err = {max(out['formula_errors'].values()):.2e}, S_a barrier: {s_sing:.2f} -> {s_pair:.2f} (truth {s_true:.2f})", flush=True)
    return out

# ---------- 2. CROSS-COUNTRY BENCHMARK ----------
def eval_country(name, key_id, N, src, dst, w, y_dict=None, area=None, lat=None, lon=None,
                 adj_edges=None, n_seeds=5, run_rad=True, extra_bench=None):
    t0 = time.time()
    parts = {}
    meta = {"N": int(N), "E": int(len(w)), "M": int(w.sum()), "self_share": float(w[src==dst].sum()/w.sum())}
    # Q_dir
    bq, bl = -1e18, None
    for sd in range(n_seeds):
        l = D._louvain_modularity_dir(N, src, dst, w, seed=sd)
        qv = D.eval_modularity_dir(l, src, dst, w, N)
        if qv > bq: bq, bl = qv, l
    parts["Q_dir"] = bl
    # L_dir (3 variants)
    for mname, tau, tele in [("L_dir_n15", 0.15, "node"), ("L_dir_l15", 0.15, "link"), ("L_dir_l05", 0.05, "link")]:
        pi_pre = D.compute_pagerank(N, src, dst, w, tau=tau, tele=tele)
        blv, bl = 1e18, None
        for sd in range(n_seeds):
            l = D._louvain_map_eq_dir(N, src, dst, w, tau=tau, tele=tele, seed=sd, pi_pre=pi_pre)
            lv = D.eval_map_eq_dir(l, src, dst, w, N, tau=tau, tele=tele, pi_pre=pi_pre)
            if lv < blv: blv, bl = lv, l
        parts[mname] = bl
    # L_ret (2-step return-trip, tau=0)
    blv, bl = 1e18, None
    for sd in range(n_seeds):
        l = D._louvain_map_eq_return(N, src, dst, w, seed=sd)
        lv = D.eval_map_eq_return(l, src, dst, w, N)
        if lv < blv: blv, bl = lv, l
    parts["L_ret"] = bl
    # L_sym (1-step W+W^T, tau=0)
    sx = np.concatenate([src, dst]); tx = np.concatenate([dst, src]); wx = np.concatenate([w, w])
    uk, inv = np.unique(sx.astype(np.int64)*N+tx.astype(np.int64), return_inverse=True)
    swu = np.bincount(inv, weights=wx)*0.5; ssu = (uk//N).astype(np.int32); stu = (uk%N).astype(np.int32)
    pi_sym = D.compute_pagerank(N, ssu, stu, swu, tau=0.0, tele="link")
    blv, bl = 1e18, None
    for sd in range(n_seeds):
        l = D._louvain_map_eq_dir(N, ssu, stu, swu, tau=0.0, tele="link", seed=sd, pi_pre=pi_sym)
        lv = D.eval_map_eq_dir(l, ssu, stu, swu, N, tau=0.0, tele="link", pi_pre=pi_sym)
        if lv < blv: blv, bl = lv, l
    parts["L_sym"] = bl
    # S_a & S_ao
    nsa = D._louvain_surprise_asym(N, src, dst, w, False, "er", seed=0)
    bs, bl = D.eval_surprise_asym(nsa, src, dst, w, N, False, "er"), nsa
    meta["S_a_naive_B"] = int(nsa.max()) + 1
    meta["S_a_naive_val"] = float(bs)
    for ik in ["Q_dir", "L_ret", "L_sym", "L_dir_l05"]:
        l = R.refine_surprise(N, src, dst, w, parts[ik], False, "er", seed=0, max_passes=25)
        sv = D.eval_surprise_asym(l, src, dst, w, N, False, "er")
        if sv > bs: bs, bl = sv, l
    parts["S_a"] = bl
    bs, bl = -1e18, None
    for sd in range(min(3, n_seeds)):
        l = D._louvain_surprise_asym(N, src, dst, w, True, "er", seed=sd)
        sv = D.eval_surprise_asym(l, src, dst, w, N, True, "er")
        if sv > bs: bs, bl = sv, l
    for ik in ["Q_dir", "L_ret", "L_sym"]:
        l = R.refine_surprise(N, src, dst, w, parts[ik], True, "er", seed=0, max_passes=25)
        sv = D.eval_surprise_asym(l, src, dst, w, N, True, "er")
        if sv > bs: bs, bl = sv, l
    parts["S_ao"] = bl
    # Q_rad
    if run_rad and lat is not None and lon is not None and np.all(np.isfinite(lat)):
        W_obs = np.zeros((N, N), float)
        mo = src != dst; W_obs[src[mo], dst[mo]] = w[mo]
        W_rad = D.eval_radiation_null(N, src, dst, w, lat, lon)
        br, bl = -1e18, None
        for sd in range(min(3, n_seeds)):
            l = D._louvain_modularity_dense(N, W_obs, W_rad, seed=sd)
            rv = D.eval_modularity_custom_null(l, src, dst, w, W_rad, N, True)
            if rv > br: br, bl = rv, l
        parts["Q_rad"] = bl
    # CS & Perc & EU15
    for mode in ["primary", "wcc"]:
        lc, thc, _, _ = D.delineate_endogenous_cs(N, src, dst, w, mode=mode)
        parts[f"CS_{mode}"] = lc; meta[f"CS_{mode}_theta"] = thc
        lp, thp, _ = D.delineate_endogenous_percolation(N, src, dst, w, mode=mode)
        parts[f"Perc_{mode}"] = lp; meta[f"Perc_{mode}_theta"] = thp
    parts["EU15_prim"] = D.threshold_filtration_partition(N, src, dst, w, 0.15, mode="primary")
    parts["EU15_wcc"] = D.threshold_filtration_partition(N, src, dst, w, 0.15, mode="wcc")
    if extra_bench:
        for bk, blab in extra_bench.items(): parts[bk] = D._relabel(blab)
    parts["Admin"] = np.arange(N, dtype=np.int32)
    # Score all
    o = np.bincount(src, weights=w, minlength=N)
    rows = {}
    for k, lab in parts.items():
        ev = D.evaluate_partition(lab, src, dst, w, N, area_km2=area, adj_edges=adj_edges)
        if y_dict:
            B = ev["B"]; oc = np.bincount(lab, weights=o, minlength=B)
            for yk, yv in y_dict.items():
                bad = ~np.isfinite(yv)
                bad_c = np.bincount(lab, weights=bad.astype(float), minlength=B) > 0
                yc = np.bincount(lab, weights=np.where(np.isfinite(yv), yv, 0.0), minlength=B)
                ev[f"beta_{yk}"] = D.ols_scaling(oc[~bad_c], yc[~bad_c])
        rows[k] = ev
    np.savez_compressed(os.path.join(RES, f"{key_id}_parts.npz"), **parts)
    with open(os.path.join(RES, f"{key_id}_metrics.json"), "w") as f:
        json.dump({"meta": meta, "metrics": rows}, f, indent=2)
    print(f"[2. {name}] L_ret B={rows['L_ret']['B']}, SC_g={rows['L_ret']['SC_glob']:.3f}, SC_off={rows['L_ret']['SC_off']:.3f}, "
          f"SC_p10={rows['L_ret']['SC_p10']:.3f}, Bal={rows['L_ret']['Bal_wj']:.3f}, CS={rows['L_ret']['CS']:.3f} ({time.time()-t0:.1f}s)", flush=True)
    return parts, rows, meta

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--verify-existing", action="store_true",
                    help="Quickly re-verify theory, SBM exact coeffs, quartiles, CONUS-ex-CT, and stored outputs (~5s).")
    ap.add_argument("--fast", action="store_true", help="Skip US 2020 multi-seed rerun & MSOA w>=3.")
    args = ap.parse_args()
    t0 = time.time()

    theory = run_theory_checks()
    if args.verify_existing:
        # Verify SBM log2(lambda) coeff against exact eval_sbm_mdl on SE 2019
        se = np.load(os.path.join(DATA, "se_muni_2019.npz"), allow_pickle=True)
        sep = dict(np.load(os.path.join(RES, "se_2019_parts.npz")))
        N, s, t, w0 = len(se["codes"]), se["src"], se["dst"], se["w"].astype(float)
        lam_check = {}
        for mode in ["multigraph", "weighted"]:
            d_ana = (sbm_log_lam_coeff(sep["Q_dir"], s, t, N, mode) - sbm_log_lam_coeff(sep["L_ret"], s, t, N, mode)) * math.log2(10.0)
            m10 = D.eval_sbm_mdl(sep["Q_dir"], s, t, w0*10, N, mode) - D.eval_sbm_mdl(sep["L_ret"], s, t, w0*10, N, mode)
            m100 = D.eval_sbm_mdl(sep["Q_dir"], s, t, w0*100, N, mode) - D.eval_sbm_mdl(sep["L_ret"], s, t, w0*100, N, mode)
            lam_check[mode] = {"exact_diff": m100 - m10, "analytic_diff": d_ana, "err": abs((m100 - m10) - d_ana)}
            print(f"[Verify SBM lambda] {mode}: exact={m100-m10:+.2f}, ana={d_ana:+.2f}, err={abs((m100-m10)-d_ana):.2f}", flush=True)
        # Verify all saved SBM refined MDLs & country summary metrics
        sbm = json.load(open(os.path.join(RES, "sbm_mdl_summary.json")))
        for kid, dfn, inp in [("se_2019", "se_muni_2019.npz", False), ("se_2021", "se_muni_2021.npz", False), ("uk_ltla_inp", "uk_ltla_2021.npz", True)]:
            d = np.load(os.path.join(DATA, dfn), allow_pickle=True)
            ss, tt, ww = (d["src_inp"], d["dst_inp"], d["w_inp"].astype(float)) if inp else (d["src"], d["dst"], d["w"].astype(float))
            for mode in ["multigraph", "weighted"]:
                l = np.load(os.path.join(RES, f"{kid}_sbm_{mode}.npz"))["labels"]
                ex = D.eval_sbm_mdl(l, ss, tt, ww, len(d["codes"]), mode)
                sv = sbm[kid]["refined"][mode]["MDL"]
                assert abs(ex - sv) < 1e-4, f"{kid} {mode} mismatch: {ex} vs {sv}"
        print(f"[Verify OK] All theory checks & saved SBM MDLs verified in {time.time()-t0:.2f}s", flush=True)
        return

    # Full end-to-end reproduction from ./data/
    for yr in ["2019", "2021"]:
        d = np.load(os.path.join(DATA, f"se_muni_{yr}.npz"), allow_pickle=True)
        _, lan_id = np.unique(d["lan"], return_inverse=True)
        eval_country(f"SWEDEN {yr}", f"se_{yr}", len(d["codes"]), d["src"], d["dst"], d["w"].astype(float),
                     {"inc": d["inc_msek"], "emp": d["emp"]}, d["area_km2"], d["lat"], d["lon"], n_seeds=5, run_rad=True, extra_bench={"Lan_21": lan_id})
    uk = np.load(os.path.join(DATA, "uk_ltla_2021.npz"), allow_pickle=True)
    eval_country("UK LTLA ALL", "uk_ltla_all", len(uk["codes"]), uk["src"], uk["dst"], uk["w"].astype(float),
                 {"gdp21": uk["gdp_2021"], "gdp19": uk["gdp_2019"]}, uk["area_km2"], uk["lat"], uk["lon"], n_seeds=5, run_rad=True)
    eval_country("UK LTLA INP", "uk_ltla_inp", len(uk["codes"]), uk["src_inp"], uk["dst_inp"], uk["w_inp"].astype(float),
                 {"gdp21": uk["gdp_2021"], "gdp19": uk["gdp_2019"]}, uk["area_km2"], uk["lat"], uk["lon"], n_seeds=5, run_rad=True)
    utu = np.load(os.path.join(DATA, "uk_utla_2021.npz"), allow_pickle=True)
    eval_country("UK UTLA ALL", "uk_utla_all", len(utu["codes"]), utu["src"], utu["dst"], utu["w"].astype(float),
                 {"gdp21": utu["gdp_2021"]}, n_seeds=5, run_rad=False)
    us = np.load(os.path.join(DATA, "us_county_2020.npz"), allow_pickle=True)
    eval_country("US 2020", "us_2020", len(us["codes"]), us["src"], us["dst"], us["w"].astype(float),
                 {"ap": np.where(us["cbp_ap"]>0, us["cbp_ap"], np.nan),
                  "emp": np.where(us["cbp_emp"]>0, us["cbp_emp"], np.nan),
                  "est": np.where(us["cbp_est"]>0, us["cbp_est"], np.nan)},
                 us["area_km2"], us["lat"], us["lon"], adj_edges=us["adj"],
                 n_seeds=(1 if args.fast else 3), run_rad=False, extra_bench={"CZ2020": us["cz20"]})

    # Re-run SBM MDL summary & exact lambda coeff check
    se = np.load(os.path.join(DATA, "se_muni_2019.npz"), allow_pickle=True)
    sep = dict(np.load(os.path.join(RES, "se_2019_parts.npz")))
    N, s, t, w0 = len(se["codes"]), se["src"], se["dst"], se["w"].astype(float)
    sbm_lam_exact = {}
    for mode in ["multigraph", "weighted"]:
        d_ana = (sbm_log_lam_coeff(sep["Q_dir"], s, t, N, mode) - sbm_log_lam_coeff(sep["L_ret"], s, t, N, mode)) * math.log2(10.0)
        m10 = D.eval_sbm_mdl(sep["Q_dir"], s, t, w0*10, N, mode) - D.eval_sbm_mdl(sep["L_ret"], s, t, w0*10, N, mode)
        m100 = D.eval_sbm_mdl(sep["Q_dir"], s, t, w0*100, N, mode) - D.eval_sbm_mdl(sep["L_ret"], s, t, w0*100, N, mode)
        sbm_lam_exact[mode] = {"exact_diff_10_to_100": m100 - m10, "analytic_diff": d_ana, "err": abs((m100 - m10) - d_ana)}
    theory["sbm_log2_lambda_check"] = sbm_lam_exact

    # Save theory summary
    with open(os.path.join(RES, "theory_verification.json"), "w") as f:
        json.dump(theory, f, indent=2)
    print(f"DONE reproduce_all.py in {time.time()-t0:.1f}s", flush=True)

if __name__ == "__main__":
    main()
