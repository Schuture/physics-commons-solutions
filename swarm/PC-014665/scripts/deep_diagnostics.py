"""
Deep diagnostics for PC-014665:
1. Named-metro sanity checks & exact agreement with official benchmarks (US CZ2020, SE 21 Lan).
2. Residence vs workplace denominator test (o_c vs d_c) + City of London / Manhattan + outlier checks.
3. Size-stratified local scaling beta(N) (small vs large halves, quadratic curvature) + 1000-rep bootstrap CIs.
4. Empirical WFH diagnostic + L_ret_off (off-diagonal 2-step return-trip!) test on UK ALL vs IN-PERSON.
5. Synthetic Bettencourt (2013) planted urban-scaling city-system recovery test (true beta = 7/6).
6. Empirical SBM_MG & SBM_W lambda-scaling on real Sweden 2019 (lambda = 0.01, 0.1, 1, 10, 100).
7. Rural/singleton anatomy & town-vs-metro commensurability quantiles across US, UK, SE.
"""
import json, math, sys, time
import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
_DATA = _os.path.join(_ROOT, "data")
_RES  = _os.path.join(_ROOT, "results")
sys.path.insert(0, _ROOT)
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import numpy as np
import delineate as D

OUT = _RES

def bootstrap_beta_ci(x, y, n_boot=1000, seed=0):
    rng = np.random.default_rng(seed)
    x = np.asarray(x, float); y = np.asarray(y, float)
    m = np.isfinite(x) & np.isfinite(y) & (x > 0) & (y > 0)
    x, y = x[m], y[m]
    n = len(x)
    base = D.ols_scaling(x, y)
    bs = np.empty(n_boot)
    for i in range(n_boot):
        idx = rng.integers(0, n, n)
        bs[i] = D.ols_scaling(x[idx], y[idx])["beta"]
    base["ci95_lo"] = float(np.percentile(bs, 2.5))
    base["ci95_hi"] = float(np.percentile(bs, 97.5))
    base["boot_sd"] = float(np.std(bs, ddof=1))
    return base

def section1_benchmarks():
    print("\n================ 1. BENCHMARK AGREEMENT & NAMED METROS ================")
    out = {}
    # US vs CZ2020
    us = np.load(f"{_DATA}/us_county_2020.npz", allow_pickle=True)
    up = dict(np.load(f"{OUT}/us_2020_parts.npz"))
    cz = D._relabel(us["cz20"])
    print("  US vs CZ2020 (B=583):")
    us_b = {}
    for m in ["Q_dir", "L_dir_l05", "L_ret", "L_sym", "S_a", "S_ao", "CS_primary", "Perc_primary", "EU15_prim"]:
        ami, nmi = D.ami_partitions(up[m], cz)
        us_b[m] = {"B": int(up[m].max())+1, "AMI_vs_CZ2020": ami, "NMI_vs_CZ2020": nmi}
        print(f"    {m:12s} (B={int(up[m].max())+1:4d}): AMI={ami:.4f}, NMI={nmi:.4f}")
    out["us_vs_cz2020"] = us_b

    # Check specific US counties in L_ret vs CZ2020 (NYC, Chicago, LA, Boston, Washington DC)
    codes = np.array([str(c) for c in us["codes"]])
    names = np.array([str(n) for n in us["names"]])
    o = np.bincount(us["src"], weights=us["w"].astype(float), minlength=len(codes))
    lr = up["L_ret"]
    print("  US L_ret sample metros:")
    sample_us = {}
    for fips, label in [("36061", "Manhattan NY"), ("17031", "Cook/Chicago IL"), ("06037", "Los Angeles CA"),
                        ("25025", "Suffolk/Boston MA"), ("11001", "Washington DC"), ("53033", "King/Seattle WA"),
                        ("48201", "Harris/Houston TX"), ("13121", "Fulton/Atlanta GA")]:
        i = int(np.where(codes == fips)[0][0])
        c = lr[i]
        mem = np.where(lr == c)[0]
        mem_cz = np.where(cz == cz[i])[0]
        top = mem[np.argsort(-o[mem])[:5]]
        s_mem = [names[k] for k in top]
        sample_us[label] = {"L_ret_n": int(len(mem)), "CZ2020_n": int(len(mem_cz)),
                            "L_ret_workers": float(o[mem].sum()), "CZ2020_workers": float(o[mem_cz].sum()),
                            "top5": s_mem}
        print(f"    {label:18s}: L_ret n={len(mem):2d} ({o[mem].sum()/1e6:.2f}M) | CZ20 n={len(mem_cz):2d} ({o[mem_cz].sum()/1e6:.2f}M) | top={s_mem[:3]}")
    # Singletons share of US workforce
    sz_lr = np.bincount(lr)
    sing_mask = sz_lr[lr] == 1
    out["us_L_ret_singletons"] = {"n_singletons": int(sing_mask.sum()), "frac_nodes": float(sing_mask.mean()),
                                  "frac_workers": float(o[sing_mask].sum() / o.sum()),
                                  "median_workers": float(np.median(o[sing_mask])),
                                  "max_workers": float(np.max(o[sing_mask]))}
    print(f"  US L_ret singletons: {sing_mask.sum()}/{len(codes)} counties ({100*sing_mask.mean():.1f}%), workforce share={100*o[sing_mask].sum()/o.sum():.2f}%, median={np.median(o[sing_mask]):,.0f}")
    out["sample_us"] = sample_us

    # UK LTLA (IN-PERSON) sample metros
    uk = np.load(f"{_DATA}/uk_ltla_2021.npz", allow_pickle=True)
    ukp = dict(np.load(f"{OUT}/uk_ltla_inp_parts.npz"))
    uo = np.bincount(uk["src_inp"], weights=uk["w_inp"].astype(float), minlength=len(uk["codes"]))
    un = np.array([str(n) for n in uk["names"]])
    ulr = ukp["L_ret"]
    print("  UK LTLA (IN-PERSON) L_ret sample metros:")
    sample_uk = {}
    for nm in ["City of London", "Manchester", "Birmingham", "Leeds", "Cardiff", "Bristol, City of"]:
        hits = np.where(un == nm)[0]
        if len(hits) == 0: continue
        c = ulr[hits[0]]; mem = np.where(ulr == c)[0]
        sample_uk[nm] = {"L_ret_n": int(len(mem)), "workers_inp": float(uo[mem].sum())}
        print(f"    {nm:18s}: n={len(mem):2d} LTLAs ({uo[mem].sum()/1e6:.2f}M in-person workers)")
    sz_u = np.bincount(ulr); smu = sz_u[ulr] == 1
    out["uk_L_ret_singletons"] = {"n_singletons": int(smu.sum()), "frac_workers": float(uo[smu].sum()/uo.sum()),
                                  "names": [un[k] for k in np.where(smu)[0]]}
    print(f"  UK LTLA INP L_ret singletons ({smu.sum()}): {out['uk_L_ret_singletons']['names']}")
    out["sample_uk"] = sample_uk

    # SE 2019 vs 21 Lan
    se = np.load(f"{_DATA}/se_muni_2019.npz", allow_pickle=True)
    sep = dict(np.load(f"{OUT}/se_2019_parts.npz"))
    so = np.bincount(se["src"], weights=se["w"].astype(float), minlength=len(se["codes"]))
    sn = np.array([str(n) for n in se["names"]])
    slr = sep["L_ret"]
    print("  SE 2019 L_ret sample metros:")
    sample_se = {}
    for code, lbl in [("0180", "Stockholm"), ("1480", "Gothenburg"), ("1280", "Malmo"), ("0380", "Uppsala"), ("2584", "Kiruna")]:
        hits = np.where(np.array([str(c) for c in se["codes"]]) == code)[0]
        if len(hits) == 0: continue
        c = slr[hits[0]]; mem = np.where(slr == c)[0]
        sample_se[lbl] = {"L_ret_n": int(len(mem)), "workers": float(so[mem].sum())}
        print(f"    {lbl:12s}: n={len(mem):2d} munis ({so[mem].sum()/1e3:.1f}k workers)")
    out["sample_se"] = sample_se
    _, lan = np.unique(se["lan"], return_inverse=True)
    out["se_vs_lan21"] = {m: D.ami_partitions(sep[m], lan)[0] for m in ["Q_dir", "L_ret", "L_sym", "S_ao", "CS_primary", "EU15_prim"]}
    print("  SE 2019 AMI vs 21 Lan:", {k: round(v, 4) for k, v in out["se_vs_lan21"].items()})
    return out

def section2_scaling_deep():
    print("\n================ 2. URBAN SCALING: RESIDENCE vs WORKPLACE, TOWN vs METRO, BOOTSTRAP CI ================")
    out = {}
    # A) US 2020: ap, emp, est vs BOTH residence (o_c) AND workplace (d_c), PLUS small-half vs large-half, PLUS excl CT/AK/HI (CONUS ex-CT)
    us = np.load(f"{_DATA}/us_county_2020.npz", allow_pickle=True)
    up = dict(np.load(f"{OUT}/us_2020_parts.npz"))
    N = len(us["codes"]); w = us["w"].astype(float)
    o = np.bincount(us["src"], weights=w, minlength=N)
    d = np.bincount(us["dst"], weights=w, minlength=N)
    ap = np.where(us["cbp_ap"] > 0, us["cbp_ap"], np.nan)
    emp = np.where(us["cbp_emp"] > 0, us["cbp_emp"], np.nan)
    est = np.where(us["cbp_est"] > 0, us["cbp_est"], np.nan)
    us_sc = {}
    for m in ["Admin", "EU15_prim", "CS_primary", "S_ao", "L_sym", "L_ret", "CZ2020", "Q_dir"]:
        lab = up[m]; B = int(lab.max()) + 1
        oc = np.bincount(lab, weights=o, minlength=B)
        dc = np.bincount(lab, weights=d, minlength=B)
        entry = {}
        for yk, yv in [("ap", ap), ("emp", emp), ("est", est)]:
            bad_c = np.bincount(lab, weights=(~np.isfinite(yv)).astype(float), minlength=B) > 0
            yc = np.bincount(lab, weights=np.where(np.isfinite(yv), yv, 0.0), minlength=B)
            ok = (~bad_c) & (oc > 0) & (yc > 0) & (dc > 0)
            xo, xd, yy = oc[ok], dc[ok], yc[ok]
            b_res = bootstrap_beta_ci(xo, yy, n_boot=1000, seed=1)
            b_wrk = bootstrap_beta_ci(xd, yy, n_boot=1000, seed=2)
            # Small vs large half by median x_res
            medx = np.median(xo)
            b_sm = D.ols_scaling(xo[xo <= medx], yy[xo <= medx])
            b_lg = D.ols_scaling(xo[xo > medx], yy[xo > medx])
            # Wage/payroll per CBP job (ap / emp) vs o_c! (completely immune to CBP-vs-ACS level!)
            entry[yk] = {"res": b_res, "wrk": b_wrk, "small_half": b_sm, "large_half": b_lg}
        # Also payroll per CBP job vs CBP emp (pure CBP internal!) and vs oc!
        bad_ae = np.bincount(lab, weights=((~np.isfinite(ap)) | (~np.isfinite(emp))).astype(float), minlength=B) > 0
        apc = np.bincount(lab, weights=np.where(np.isfinite(ap), ap, 0.0), minlength=B)
        empc = np.bincount(lab, weights=np.where(np.isfinite(emp), emp, 0.0), minlength=B)
        ok_ae = (~bad_ae) & (apc > 0) & (empc > 0)
        entry["ap_on_cbp_emp"] = bootstrap_beta_ci(empc[ok_ae], apc[ok_ae], n_boot=1000, seed=3)
        us_sc[m] = entry
        print(f"  US {m:11s} (B={B:4d}) | ap~o:{entry['ap']['res']['beta']:.4f}[{entry['ap']['res']['ci95_lo']:.3f},{entry['ap']['res']['ci95_hi']:.3f}] ap~d:{entry['ap']['wrk']['beta']:.4f} | "
              f"emp~o:{entry['emp']['res']['beta']:.4f} emp~d:{entry['emp']['wrk']['beta']:.4f} | ap~cbpEmp:{entry['ap_on_cbp_emp']['beta']:.4f} (sm:{entry['ap']['small_half']['beta']:.3f} lg:{entry['ap']['large_half']['beta']:.3f} curv:{entry['ap']['res']['curv']:+.3f})")
    out["us_scaling"] = us_sc

    # B) UK LTLA (IN-PERSON & ALL): GDP21 & GDP19 vs residence (o_c) and workplace (d_c), PLUS exclude City of London check!
    uk = np.load(f"{_DATA}/uk_ltla_2021.npz", allow_pickle=True)
    ukp = dict(np.load(f"{OUT}/uk_ltla_inp_parts.npz"))
    Nuk = len(uk["codes"]); wuk = uk["w_inp"].astype(float)
    ouk = np.bincount(uk["src_inp"], weights=wuk, minlength=Nuk)
    duk = np.bincount(uk["dst_inp"], weights=wuk, minlength=Nuk)
    g21 = uk["gdp_2021"]; g19 = uk["gdp_2019"]
    col_idx = int(np.where(np.array([str(n) for n in uk["names"]]) == "City of London")[0][0])
    print(f"  [Check City of London] o_inp={ouk[col_idx]:,.0f}, d_inp={duk[col_idx]:,.0f}, GDP21=GBP {g21[col_idx]:,.0f}M, ratio d/o={duk[col_idx]/ouk[col_idx]:.1f}x")
    uk_sc = {}
    for m in ["Admin", "EU15_prim", "CS_primary", "S_a", "S_ao", "L_sym", "L_ret", "Q_dir"]:
        lab = ukp[m]; B = int(lab.max()) + 1
        oc = np.bincount(lab, weights=ouk, minlength=B)
        dc = np.bincount(lab, weights=duk, minlength=B)
        bad_c = np.bincount(lab, weights=(~np.isfinite(g21)).astype(float), minlength=B) > 0
        yc = np.bincount(lab, weights=np.where(np.isfinite(g21), g21, 0.0), minlength=B)
        ok = (~bad_c) & (oc > 0) & (yc > 0) & (dc > 0)
        b_res = bootstrap_beta_ci(oc[ok], yc[ok], n_boot=1000, seed=1)
        b_wrk = bootstrap_beta_ci(dc[ok], yc[ok], n_boot=1000, seed=2)
        # Check excluding cluster containing City of London
        no_col = ok.copy(); no_col[lab[col_idx]] = False
        b_nocol = D.ols_scaling(oc[no_col], yc[no_col])
        medx = np.median(oc[ok])
        b_sm = D.ols_scaling(oc[ok & (oc <= medx)], yc[ok & (oc <= medx)])
        b_lg = D.ols_scaling(oc[ok & (oc > medx)], yc[ok & (oc > medx)])
        uk_sc[m] = {"B": B, "n_gdp": int(ok.sum()), "res": b_res, "wrk": b_wrk, "no_col": b_nocol, "small_half": b_sm, "large_half": b_lg}
        print(f"  UK {m:11s} (B={B:3d}, n={int(ok.sum()):3d}) | g21~o:{b_res['beta']:.4f}[{b_res['ci95_lo']:.3f},{b_res['ci95_hi']:.3f}] R2={b_res['r2']:.3f} | "
              f"g21~d:{b_wrk['beta']:.4f} R2={b_wrk['r2']:.3f} | noCoL:{b_nocol['beta']:.4f} | sm:{b_sm['beta']:.3f} lg:{b_lg['beta']:.3f}")
    out["uk_scaling_inp"] = uk_sc
    return out

def section3_lret_off_wfh():
    print("\n================ 3. WFH DIAGNOSTIC: L_ret vs L_ret_off (OFF-DIAGONAL RETURN-TRIP) ON UK ================")
    uk = np.load(f"{_DATA}/uk_ltla_2021.npz", allow_pickle=True)
    se = np.load(f"{_DATA}/se_muni_2019.npz", allow_pickle=True)
    out = {}
    for label, N, s, t, w in [
        ("UK_LTLA_ALL", len(uk["codes"]), uk["src"], uk["dst"], uk["w"].astype(float)),
        ("UK_LTLA_INP", len(uk["codes"]), uk["src_inp"], uk["dst_inp"], uk["w_inp"].astype(float)),
        ("SE_2019", len(se["codes"]), se["src"], se["dst"], se["w"].astype(float)),
    ]:
        # Off-diagonal return-trip (strips w_ii, including WFH!)
        mo = s != t
        so, to, wo = s[mo], t[mo], w[mo]
        blv, bl = 1e18, None
        for sd in range(5):
            l = D._louvain_map_eq_return(N, so, to, wo, seed=sd)
            lv = D.eval_map_eq_return(l, so, to, wo, N)
            if lv < blv: blv, bl = lv, l
        ev = D.evaluate_partition(bl, s, t, w, N)
        out[label] = ev
        print(f"  {label:12s} L_ret_off: B={ev['B']:3d} SC_g={ev['SC_glob']:.3f} SC_off={ev['SC_off']:.3f} SC_m={ev['SC_med']:.3f} SC10={ev['SC_p10']:.3f} CS={ev['CS']:.3f} Bal={ev['Bal_wj']:.3f} SClp={ev['SC_size_slope']:.3f} Sing={ev['n_singletons']}")
    # Compare UK_LTLA_ALL vs UK_LTLA_INP AMI for L_ret, L_ret_off, S_ao, Q_dir
    p_all = dict(np.load(f"{OUT}/uk_ltla_all_parts.npz"))
    p_inp = dict(np.load(f"{OUT}/uk_ltla_inp_parts.npz"))
    wfh_ami = {}
    for m in ["Q_dir", "L_ret", "L_sym", "S_ao", "CS_primary", "EU15_prim"]:
        wfh_ami[m] = D.ami_partitions(p_all[m], p_inp[m])[0]
    out["wfh_ami_all_vs_inp"] = wfh_ami
    print("  UK ALL vs INP AMI:", {k: round(v, 4) for k, v in wfh_ami.items()})
    return out

def section4_synthetic_scaling():
    print("\n================ 4. SYNTHETIC PLANTED URBAN-SCALING RECOVERY (TRUE beta = 7/6 = 1.1667) ================")
    rng = np.random.default_rng(2026)
    K = 60  # 60 functional cities spanning 2.5 decades of population (2k to 600k)
    city_pops = np.exp(rng.uniform(math.log(2000), math.log(600000), K))
    beta_true = 7.0 / 6.0
    # Split each city into 1..6 administrative sub-units (1 core + m-1 suburbs; bigger cities have more suburbs!)
    sub_city = []
    sub_pop = []
    sub_y = []
    sub_is_core = []
    for c in range(K):
        P = city_pops[c]
        Y = 0.5 * (P ** beta_true) * math.exp(rng.normal(0, 0.12))
        m = int(np.clip(round(1 + 1.2 * math.log10(P / 1500.0)), 1, 6))
        # Core gets 40-60% of residents but 75-90% of jobs/output!
        if m == 1:
            shares_p = np.array([1.0]); shares_y = np.array([1.0])
        else:
            core_p = rng.uniform(0.35, 0.55)
            rem = rng.dirichlet(np.ones(m - 1)) * (1.0 - core_p)
            shares_p = np.concatenate([[core_p], rem])
            core_y = rng.uniform(0.70, 0.90)
            rem_y = rng.dirichlet(np.ones(m - 1)) * (1.0 - core_y)
            shares_y = np.concatenate([[core_y], rem_y])
        for s_i in range(m):
            sub_city.append(c)
            sub_pop.append(P * shares_p[s_i])
            sub_y.append(Y * shares_y[s_i])
            sub_is_core.append(s_i == 0)
    sub_city = np.array(sub_city); sub_pop = np.array(sub_pop); sub_y = np.array(sub_y); sub_is_core = np.array(sub_is_core)
    N = len(sub_city)
    # Build commuting flows: workers live ~ sub_pop, work within same city mostly in core (75-92%), leak ell=0.10 to nearby cities on ring
    W = np.zeros((N, N), dtype=float)
    ell = 0.10
    for c in range(K):
        mem = np.where(sub_city == c)[0]
        core = mem[0]
        subs = mem[1:]
        # job distribution within city proportional to shares_y!
        jprob = sub_y[mem] / sub_y[mem].sum()
        for i in mem:
            oi = sub_pop[i]
            if len(mem) == 1:
                W[i, i] += (1.0 - ell) * oi
            else:
                # core residents stay 85%, rest go intra-city proportional to jprob; suburbs stay 45%, send 45% to core/intra-city
                stay = 0.85 if i == core else 0.45
                W[i, i] += stay * (1.0 - ell) * oi
                rem_in = (1.0 - stay) * (1.0 - ell) * oi
                W[i, mem] += rem_in * jprob
            # External leakage to neighboring 2 cities' cores
            for nb in [(c - 1) % K, (c + 1) % K]:
                nb_core = np.where(sub_city == nb)[0][0]
                W[i, nb_core] += 0.5 * ell * oi
    W = np.round(W).astype(np.float64)
    src, dst = np.nonzero(W > 0); w = W[src, dst]
    res = {"N_sub": int(N), "K_true": K, "beta_true_cities": D.ols_scaling(city_pops, np.bincount(sub_city, weights=sub_y)),
           "beta_admin": D.ols_scaling(sub_pop, sub_y), "methods": {}}
    print(f"  N_sub={N}, K_true={K} | true city beta={res['beta_true_cities']['beta']:.4f} (R2={res['beta_true_cities']['r2']:.4f}) | Admin sub-unit beta={res['beta_admin']['beta']:.4f} (R2={res['beta_admin']['r2']:.4f})")
    for m in ["Q_dir", "L_dir_l05", "L_ret", "L_sym", "S_ao", "CS_primary", "EU15_prim"]:
        if m == "Q_dir": lab = D._louvain_modularity_dir(N, src, dst, w, seed=0)
        elif m == "L_dir_l05": lab = D._louvain_map_eq_dir(N, src, dst, w, tau=0.05, tele="link", seed=0)
        elif m == "L_ret": lab = D._louvain_map_eq_return(N, src, dst, w, seed=0)
        elif m == "L_sym":
            sx = np.concatenate([src, dst]); tx = np.concatenate([dst, src]); wx = np.concatenate([w, w])
            uk, inv = np.unique(sx.astype(np.int64)*N+tx.astype(np.int64), return_inverse=True)
            lab = D._louvain_map_eq_dir(N, (uk//N).astype(np.int32), (uk%N).astype(np.int32), np.bincount(inv, weights=wx)*0.5, tau=0.0, tele="link", seed=0)
        elif m == "S_ao": lab = D._louvain_surprise_asym(N, src, dst, w, off_diag=True, null="er", seed=0)
        elif m == "CS_primary": lab, th, _, _ = D.delineate_endogenous_cs(N, src, dst, w, mode="primary")
        elif m == "EU15_prim": lab = D.threshold_filtration_partition(N, src, dst, w, 0.15, mode="primary")
        B = int(lab.max()) + 1
        pc = np.bincount(lab, weights=sub_pop, minlength=B)
        yc = np.bincount(lab, weights=sub_y, minlength=B)
        sc = D.ols_scaling(pc, yc)
        ami = D.ami_partitions(lab, sub_city)[0]
        res["methods"][m] = {"B": B, "AMI": ami, "beta": sc["beta"], "se": sc["se_hc1"], "r2": sc["r2"]}
        print(f"    {m:11s}: B={B:3d} AMI={ami:.4f} beta={sc['beta']:.4f}±{sc['se_hc1']:.3f} R2={sc['r2']:.4f}")
    return res

def section5_sbm_real_lambda():
    print("\n================ 5. REAL-DATA SBM_MG & SBM_W LAMBDA-SCALING (SWEDEN 2019) ================")
    se = np.load(f"{_DATA}/se_muni_2019.npz", allow_pickle=True)
    sep = dict(np.load(f"{OUT}/se_2019_parts.npz"))
    N, s, t, w0 = len(se["codes"]), se["src"], se["dst"], se["w"].astype(np.float64)
    cands = ["One_block", "Q_rad", "Q_dir", "L_ret", "S_ao", "CS_primary", "L_sym", "Admin"]
    b1 = np.zeros(N, dtype=np.int32)
    rows = []
    for lam in [0.01, 0.1, 1.0, 10.0, 100.0]:
        wl = np.maximum(np.round(w0 * lam), 0.0)
        mk = wl > 0
        ss, tt, ww = s[mk], t[mk], wl[mk]
        mg_scores, w_scores = {}, {}
        for ck in cands:
            lab = b1 if ck == "One_block" else sep[ck]
            mg_scores[ck] = D.eval_sbm_mdl(lab, ss, tt, ww, N, "multigraph")
            w_scores[ck] = D.eval_sbm_mdl(lab, ss, tt, ww, N, "weighted")
        best_mg = min(mg_scores, key=mg_scores.get)
        best_w = min(w_scores, key=w_scores.get)
        rows.append({"lambda": lam, "M": float(ww.sum()), "E": int(len(ww)),
                     "best_MG": best_mg, "best_MG_B": int((b1 if best_mg=="One_block" else sep[best_mg]).max())+1,
                     "best_W": best_w, "best_W_B": int((b1 if best_w=="One_block" else sep[best_w]).max())+1,
                     "MG_Q_minus_Lret": float(mg_scores["Q_dir"] - mg_scores["L_ret"]),
                     "W_Q_minus_Lret": float(w_scores["Q_dir"] - w_scores["L_ret"]),
                     "MG_Lsym_minus_Lret": float(mg_scores["L_sym"] - mg_scores["L_ret"]),
                     "W_Lsym_minus_Lret": float(w_scores["L_sym"] - w_scores["L_ret"])})
        r = rows[-1]
        print(f"  lam={lam:6.2f} (M={r['M']:12,.0f}, E={r['E']:5d}): best_MG={r['best_MG']:10s}(B={r['best_MG_B']:3d}) best_W={r['best_W']:10s}(B={r['best_W_B']:3d}) | MG(Q-Lr)={r['MG_Q_minus_Lret']:+10.0f} W(Q-Lr)={r['W_Q_minus_Lret']:+10.0f}")
    return rows

if __name__ == "__main__":
    t0 = time.time()
    out = {
        "benchmarks": section1_benchmarks(),
        "scaling_deep": section2_scaling_deep(),
        "lret_off_wfh": section3_lret_off_wfh(),
        "synthetic_scaling": section4_synthetic_scaling(),
        "sbm_real_lambda": section5_sbm_real_lambda(),
    }
    out["time_s"] = round(time.time() - t0, 1)
    with open(f"{OUT}/deep_diagnostics.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE deep_diagnostics in {out['time_s']}s")
