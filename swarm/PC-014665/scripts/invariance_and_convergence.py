"""
Comprehensive robustness, invariance, spatial-aggregation (MAUP), temporal (2019 vs 2021),
seed/grid/teleportation convergence, and null-model benchmark tests for PC-014665.
"""
import json, math, os, sys, time
import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
_DATA = _os.path.join(_ROOT, "data")
_RES  = _os.path.join(_ROOT, "results")
sys.path.insert(0, _ROOT)
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import numpy as np
import delineate as D
import refiners as R

OUT = _RES
os.makedirs(OUT, exist_ok=True)

def concat_graphs(graphs):
    """Build block-diagonal disjoint union of list of (N, src, dst, w, lat, lon)."""
    off = 0
    ss, tt, ww, la, lo = [], [], [], [], []
    slices = []
    for N, s, t, w, lat, lon in graphs:
        ss.append(s + off); tt.append(t + off); ww.append(w)
        la.append(lat); lo.append(lon)
        slices.append((off, off + N))
        off += N
    return off, np.concatenate(ss), np.concatenate(tt), np.concatenate(ww), np.concatenate(la), np.concatenate(lo), slices

def test_disjoint_union_invariance():
    print("\n================ 1. DISJOINT-UNION / COUNTRY-CONCATENATION INVARIANCE ================", flush=True)
    se = np.load(f"{_DATA}/se_muni_2019.npz", allow_pickle=True)
    uk = np.load(f"{_DATA}/uk_ltla_2021.npz", allow_pickle=True)
    us = np.load(f"{_DATA}/us_county_2020.npz", allow_pickle=True)
    se_g = (len(se["codes"]), se["src"], se["dst"], se["w"].astype(np.float64), se["lat"], se["lon"])
    uk_g = (len(uk["codes"]), uk["src_inp"], uk["dst_inp"], uk["w_inp"].astype(np.float64), uk["lat"], uk["lon"])
    us_g = (len(us["codes"]), us["src"], us["dst"], us["w"].astype(np.float64), us["lat"], us["lon"])

    # Baseline SE partition for each method
    se_p = dict(np.load(f"{OUT}/se_2019_parts.npz"))
    uk_p = dict(np.load(f"{OUT}/uk_ltla_inp_parts.npz"))

    # A) K identical copies of SE (K=1, 2, 4, 8) with zero cross-copy flow AND with 2% ring bridge!
    out = {"copies_zero_bridge": {}, "copies_2pct_bridge": {}, "se_plus_uk": {}, "se_plus_uk_plus_us": {}}
    methods = ["Q_dir", "L_dir_l05", "L_ret", "L_sym", "S_ao", "CS_primary", "EU15_prim"]
    def run_m(m, N, s, t, w, lat=None, lon=None):
        if m == "Q_dir":
            return D._louvain_modularity_dir(N, s, t, w, seed=0)
        elif m == "L_dir_l05":
            return D._louvain_map_eq_dir(N, s, t, w, tau=0.05, tele="link", seed=0)
        elif m == "L_ret":
            return D._louvain_map_eq_return(N, s, t, w, seed=0)
        elif m == "L_sym":
            ss = np.concatenate([s, t]); tt = np.concatenate([t, s]); ww = np.concatenate([w, w])
            uk_, inv = np.unique(ss.astype(np.int64) * N + tt.astype(np.int64), return_inverse=True)
            return D._louvain_map_eq_dir(N, (uk_ // N).astype(np.int32), (uk_ % N).astype(np.int32),
                                         np.bincount(inv, weights=ww) * 0.5, tau=0.0, tele="link", seed=0)
        elif m == "S_ao":
            return D._louvain_surprise_asym(N, s, t, w, off_diag=True, null="er", seed=0)
        elif m == "CS_primary":
            lab, th, _, _ = D.delineate_endogenous_cs(N, s, t, w, mode="primary")
            return lab
        elif m == "EU15_prim":
            return D.threshold_filtration_partition(N, s, t, w, 0.15, mode="primary")

    N_se = se_g[0]
    for K in [2, 4, 8]:
        N_k, s_k, t_k, w_k, la_k, lo_k, sl = concat_graphs([se_g] * K)
        # Disjoint union test (zero bridge)
        row = {}
        for m in methods:
            lab_k = run_m(m, N_k, s_k, t_k, w_k)
            sub0 = D._relabel(lab_k[sl[0][0]:sl[0][1]])
            b_base = int(D._relabel(se_p[m]).max()) + 1
            b_sub = int(sub0.max()) + 1
            ami, _ = D.ami_partitions(se_p[m], sub0)
            row[m] = {"B_base": b_base, "B_in_K": b_sub, "AMI": ami}
        out["copies_zero_bridge"][str(K)] = row
        print(f"  {K}xSE (bridge=0): " + " | ".join(f"{m}: B={row[m]['B_in_K']}(/{row[m]['B_base']}) AMI={row[m]['AMI']:.3f}" for m in methods), flush=True)

    # B) Real union SE 2019 + UK LTLA IN-PERSON (with zero cross-border flow)
    N_su, s_su, t_su, w_su, la_su, lo_su, sl_su = concat_graphs([se_g, uk_g])
    for m in methods:
        lab = run_m(m, N_su, s_su, t_su, w_su)
        sub_se = D._relabel(lab[sl_su[0][0]:sl_su[0][1]])
        sub_uk = D._relabel(lab[sl_su[1][0]:sl_su[1][1]])
        ami_se, _ = D.ami_partitions(se_p[m], sub_se)
        ami_uk, _ = D.ami_partitions(uk_p[m], sub_uk)
        out["se_plus_uk"][m] = {
            "SE_B_base": int(se_p[m].max()) + 1, "SE_B_union": int(sub_se.max()) + 1, "SE_AMI": ami_se,
            "UK_B_base": int(uk_p[m].max()) + 1, "UK_B_union": int(sub_uk.max()) + 1, "UK_AMI": ami_uk,
        }
    print("  SE+UK union: " + " | ".join(f"{m}: SE {out['se_plus_uk'][m]['SE_B_base']}->{out['se_plus_uk'][m]['SE_B_union']}({out['se_plus_uk'][m]['SE_AMI']:.3f}), UK {out['se_plus_uk'][m]['UK_B_base']}->{out['se_plus_uk'][m]['UK_B_union']}({out['se_plus_uk'][m]['UK_AMI']:.3f})" for m in methods), flush=True)

    # C) Real union SE 2019 + UK LTLA IN-PERSON + US 2020 (N=3765, M=173.7M!)
    us_p = dict(np.load(f"{OUT}/us_2020_parts.npz"))
    N_3, s_3, t_3, w_3, la_3, lo_3, sl_3 = concat_graphs([se_g, uk_g, us_g])
    for m in ["Q_dir", "L_ret", "L_sym", "S_ao", "CS_primary", "EU15_prim"]:
        lab = run_m(m, N_3, s_3, t_3, w_3)
        sub_se = D._relabel(lab[sl_3[0][0]:sl_3[0][1]])
        sub_uk = D._relabel(lab[sl_3[1][0]:sl_3[1][1]])
        sub_us = D._relabel(lab[sl_3[2][0]:sl_3[2][1]])
        out["se_plus_uk_plus_us"][m] = {
            "SE_B_base": int(se_p[m].max()) + 1, "SE_B_u3": int(sub_se.max()) + 1, "SE_AMI": D.ami_partitions(se_p[m], sub_se)[0],
            "UK_B_base": int(uk_p[m].max()) + 1, "UK_B_u3": int(sub_uk.max()) + 1, "UK_AMI": D.ami_partitions(uk_p[m], sub_uk)[0],
            "US_B_base": int(us_p[m].max()) + 1, "US_B_u3": int(sub_us.max()) + 1, "US_AMI": D.ami_partitions(us_p[m], sub_us)[0],
        }
    print("  SE+UK+US union:")
    for m, rv in out["se_plus_uk_plus_us"].items():
        print(f"    {m:11s}: SE {rv['SE_B_base']}->{rv['SE_B_u3']} (AMI={rv['SE_AMI']:.3f}) | UK {rv['UK_B_base']}->{rv['UK_B_u3']} (AMI={rv['UK_AMI']:.3f}) | US {rv['US_B_base']}->{rv['US_B_u3']} (AMI={rv['US_AMI']:.3f})", flush=True)

    # D) Check 2% weak cross-country bridge between 2 and 4 copies of SE (realistic international border!)
    for K in [2, 4, 8]:
        N_k, s_k, t_k, w_k, _, _, sl = concat_graphs([se_g] * K)
        # Connect copy c's capital (Stockholm index for '0180') to copy c+1's capital with 1% of its flow (each way)
        st_idx = int(np.where(se["codes"] == "0180")[0][0])
        bs, bt, bw = [], [], []
        o_st = float(w_k[s_k == st_idx].sum())
        br_w = 0.01 * o_st
        for c in range(K):
            u = sl[c][0] + st_idx
            v = sl[(c + 1) % K][0] + st_idx
            bs.extend([u, v]); bt.extend([v, u]); bw.extend([br_w, br_w])
        sb = np.concatenate([s_k, np.array(bs, np.int32)])
        tb = np.concatenate([t_k, np.array(bt, np.int32)])
        wb = np.concatenate([w_k, np.array(bw, np.float64)])
        row = {}
        for m in ["Q_dir", "L_ret", "L_sym", "S_ao", "CS_primary", "EU15_prim"]:
            lab_k = run_m(m, N_k, sb, tb, wb)
            sub0 = D._relabel(lab_k[sl[0][0]:sl[0][1]])
            # Count how many copies share copy 0's capital cluster!
            cap_labs = [lab_k[sl[c][0] + st_idx] for c in range(K)]
            n_cap_merged = sum(1 for x in cap_labs if x == cap_labs[0])
            row[m] = {"B_in_K": int(sub0.max()) + 1, "B_base": int(se_p[m].max()) + 1,
                      "AMI": D.ami_partitions(se_p[m], sub0)[0], "capitals_merged": n_cap_merged}
        out["copies_2pct_bridge"][str(K)] = row
        print(f"  {K}xSE (1% cap bridge): " + " | ".join(f"{m}: B={row[m]['B_in_K']} AMI={row[m]['AMI']:.3f} capM={row[m]['capitals_merged']}/{K}" for m in row), flush=True)
    return out

def test_spatial_aggregation_uk():
    print("\n================ 2. UK SPATIAL AGGREGATION (MSOA -> LTLA -> UTLA) ================", flush=True)
    msoa = np.load(f"{_DATA}/uk_msoa_2021.npz", allow_pickle=True)
    ltla = np.load(f"{_DATA}/uk_ltla_2021.npz", allow_pickle=True)
    utla = np.load(f"{_DATA}/uk_utla_2021.npz", allow_pickle=True)
    m2l = msoa["ltla_idx"]  # exact 7264 -> 331 mapping!
    ltla_p = dict(np.load(f"{OUT}/uk_ltla_inp_parts.npz"))
    ltla_pa = dict(np.load(f"{OUT}/uk_ltla_all_parts.npz"))

    res = {}
    for label, use_inp in [("inperson", True), ("all", False)]:
        N = len(msoa["codes"])
        s, t, w = (msoa["src_inp"], msoa["dst_inp"], msoa["w_inp"].astype(np.float64)) if use_inp else (msoa["src"], msoa["dst"], msoa["w"].astype(np.float64))
        ref_p = ltla_p if use_inp else ltla_pa
        res[label] = {}
        print(f"  --- UK MSOA ({label}, N={N}, E={len(w):,}, M={int(w.sum()):,}, self={w[s==t].sum()/w.sum():.4f}) ---", flush=True)
        for m in ["Q_dir", "L_ret", "CS_primary", "EU15_prim"]:
            t0 = time.time()
            if m == "Q_dir":
                lab = D._louvain_modularity_dir(N, s, t, w, seed=0)
            elif m == "L_ret":
                lab = D._louvain_map_eq_return(N, s, t, w, seed=0)
            elif m == "CS_primary":
                lab, th, _, _ = D.delineate_endogenous_cs(N, s, t, w, mode="primary", grid=np.linspace(0.02, 0.30, 29))
                print(f"    MSOA CS_primary theta*={th:.3f}", flush=True)
            elif m == "EU15_prim":
                lab = D.threshold_filtration_partition(N, s, t, w, 0.15, mode="primary")
            ev = D.evaluate_partition(lab, s, t, w, N)
            # Project LTLA partition down to MSOA to compute exact MSOA-level AMI between MSOA delineation & LTLA delineation!
            ltla_proj = ref_p[m][m2l]
            ami, nmi = D.ami_partitions(lab, ltla_proj)
            # Also compute majority-projected MSOA->LTLA cluster agreement
            res[label][m] = {"B_msoa": ev["B"], "B_ltla": int(ref_p[m].max()) + 1, "AMI_vs_LTLA": ami, "NMI_vs_LTLA": nmi,
                             "SC_glob": ev["SC_glob"], "SC_off": ev["SC_off"], "SC_med": ev["SC_med"], "CS": ev["CS"], "Q_dir": ev["Q_dir"], "time_s": round(time.time()-t0, 1)}
            print(f"    {m:11s}: B_msoa={ev['B']:4d} (LTLA={int(ref_p[m].max())+1:3d}) | SC_g={ev['SC_glob']:.3f} SC_off={ev['SC_off']:.3f} SC_m={ev['SC_med']:.3f} CS={ev['CS']:.3f} | AMI_vs_LTLA={ami:.3f} ({time.time()-t0:.1f}s)", flush=True)
    return res

def test_tau_and_tele_sensitivity():
    print("\n================ 3. MAP EQUATION TELEPORTATION (tau, node vs link) CONVERGENCE ================", flush=True)
    res = {}
    for key_id, path, inp in [("se_2019", f"{_DATA}/se_muni_2019.npz", False),
                              ("uk_ltla_inp", f"{_DATA}/uk_ltla_2021.npz", True)]:
        d = np.load(path, allow_pickle=True)
        N = len(d["codes"])
        s, t, w = (d["src_inp"], d["dst_inp"], d["w_inp"].astype(np.float64)) if inp else (d["src"], d["dst"], d["w"].astype(np.float64))
        rows = []
        print(f"  --- {key_id} ---")
        for tele in ["link", "node"]:
            for tau in [0.001, 0.01, 0.05, 0.10, 0.15, 0.30, 0.50]:
                pi_pre = D.compute_pagerank(N, s, t, w, tau=tau, tele=tele)
                lab = D._louvain_map_eq_dir(N, s, t, w, tau=tau, tele=tele, seed=0, pi_pre=pi_pre)
                ev = D.evaluate_partition(lab, s, t, w, N)
                lv = D.eval_map_eq_dir(lab, s, t, w, N, tau=tau, tele=tele, pi_pre=pi_pre)
                rows.append({"tele": tele, "tau": tau, "B": ev["B"], "L": lv, "SC_glob": ev["SC_glob"], "SC_med": ev["SC_med"], "CS": ev["CS"]})
                print(f"    tele={tele:4s} tau={tau:5.3f}: B={ev['B']:3d} L={lv:.4f} SC_g={ev['SC_glob']:.3f} SC_m={ev['SC_med']:.3f} CS={ev['CS']:.3f}", flush=True)
        res[key_id] = rows
    return res

def test_seed_and_grid_convergence():
    print("\n================ 4. SEED (1,3,5,10,20) & THRESHOLD-GRID CONVERGENCE ================", flush=True)
    res = {"seeds": {}, "grid": {}, "temporal_se": {}, "sample_noise": {}}
    se19 = np.load(f"{_DATA}/se_muni_2019.npz", allow_pickle=True)
    se21 = np.load(f"{_DATA}/se_muni_2021.npz", allow_pickle=True)
    N, s, t, w = len(se19["codes"]), se19["src"], se19["dst"], se19["w"].astype(np.float64)

    # Seed convergence for Q_dir, L_ret, L_sym, S_ao
    for m in ["Q_dir", "L_ret", "L_sym", "S_ao"]:
        labs, vals = [], []
        for sd in range(20):
            if m == "Q_dir":
                l = D._louvain_modularity_dir(N, s, t, w, seed=sd); v = D.eval_modularity_dir(l, s, t, w, N)
            elif m == "L_ret":
                l = D._louvain_map_eq_return(N, s, t, w, seed=sd); v = -D.eval_map_eq_return(l, s, t, w, N)
            elif m == "L_sym":
                ss = np.concatenate([s, t]); tt = np.concatenate([t, s]); ww = np.concatenate([w, w])
                uk, inv = np.unique(ss.astype(np.int64)*N+tt.astype(np.int64), return_inverse=True)
                swu = np.bincount(inv, weights=ww)*0.5; ssu = (uk//N).astype(np.int32); stu = (uk%N).astype(np.int32)
                l = D._louvain_map_eq_dir(N, ssu, stu, swu, tau=0.0, tele="link", seed=sd)
                v = -D.eval_map_eq_dir(l, ssu, stu, swu, N, tau=0.0, tele="link")
            elif m == "S_ao":
                l = D._louvain_surprise_asym(N, s, t, w, off_diag=True, null="er", seed=sd)
                v = D.eval_surprise_asym(l, s, t, w, N, off_diag=True, null="er")
            labs.append(l); vals.append(v)
        conv = []
        for nsd in [1, 3, 5, 10, 20]:
            bi = int(np.argmax(vals[:nsd]))
            conv.append({"n_seeds": nsd, "best_val": float(vals[bi]), "best_B": int(labs[bi].max()) + 1})
        # Pairwise AMI across first 10 seeds
        amis = [D.ami_partitions(labs[i], labs[j])[0] for i in range(10) for j in range(i+1, 10)]
        res["seeds"][m] = {"convergence": conv, "pairwise_AMI_mean": float(np.mean(amis)), "pairwise_AMI_min": float(np.min(amis)),
                           "val_std_20": float(np.std(vals)), "B_range": [int(min(l.max()+1 for l in labs)), int(max(l.max()+1 for l in labs))]}
        print(f"  SE19 seeds {m:6s}: B={res['seeds'][m]['B_range']}, AMI_mean={np.mean(amis):.4f} (min={np.min(amis):.4f}), best@1/5/10/20={[c['best_val'] for c in [conv[0],conv[2],conv[3],conv[4]]]}", flush=True)

    # CS_primary threshold-grid convergence on SE19 & UK LTLA
    for kid, path, inp in [("se_2019", f"{_DATA}/se_muni_2019.npz", False),
                           ("uk_ltla_inp", f"{_DATA}/uk_ltla_2021.npz", True),
                           ("us_2020", f"{_DATA}/us_county_2020.npz", False)]:
        d = np.load(path, allow_pickle=True)
        Nk = len(d["codes"])
        sk, tk, wk = (d["src_inp"], d["dst_inp"], d["w_inp"].astype(np.float64)) if inp else (d["src"], d["dst"], d["w"].astype(np.float64))
        grows = []
        for dth in [0.02, 0.01, 0.005, 0.002, 0.001]:
            grid = np.arange(0.01, 0.45 + 1e-9, dth)
            lc, thc, csv, _ = D.delineate_endogenous_cs(Nk, sk, tk, wk, mode="primary", grid=grid)
            grows.append({"dtheta": dth, "n_grid": int(len(grid)), "theta_star": float(thc), "B": int(lc.max()) + 1, "CS": float(csv)})
        res["grid"][kid] = grows
        print(f"  Grid {kid:11s}: " + " | ".join(f"dt={r['dtheta']}: th*={r['theta_star']:.3f} B={r['B']} CS={r['CS']:.4f}" for r in grows), flush=True)

    # Temporal stability: Sweden 2019 vs 2021
    p19 = dict(np.load(f"{OUT}/se_2019_parts.npz"))
    p21 = dict(np.load(f"{OUT}/se_2021_parts.npz"))
    for m in ["Q_dir", "L_ret", "L_sym", "S_ao", "CS_primary", "EU15_prim", "Q_rad"]:
        if m in p19 and m in p21:
            ami, nmi = D.ami_partitions(p19[m], p21[m])
            res["temporal_se"][m] = {"B19": int(p19[m].max())+1, "B21": int(p21[m].max())+1, "AMI": ami, "NMI": nmi}
    print("  SE 2019 vs 2021: " + " | ".join(f"{m}:{v['B19']}->{v['B21']}({v['AMI']:.3f})" for m, v in res["temporal_se"].items()), flush=True)

    # Finite-sample binomial subsampling stability (1%, 5%, 10%, 50%, 100% of workers on SE 2019)
    rng = np.random.default_rng(123)
    ref_parts = dict(np.load(f"{OUT}/se_2019_parts.npz"))
    for frac in [0.01, 0.05, 0.10, 0.50]:
        amis_m = {m: [] for m in ["Q_dir", "L_ret", "L_sym", "S_ao", "CS_primary"]}
        bs_m = {m: [] for m in amis_m}
        for rep in range(5):
            ws = rng.binomial(w.astype(np.int64), frac).astype(np.float64)
            mk = ws > 0
            ss, tt, ww = s[mk], t[mk], ws[mk]
            for m in amis_m:
                if m == "Q_dir": l = D._louvain_modularity_dir(N, ss, tt, ww, seed=rep)
                elif m == "L_ret": l = D._louvain_map_eq_return(N, ss, tt, ww, seed=rep)
                elif m == "L_sym":
                    sx = np.concatenate([ss, tt]); tx = np.concatenate([tt, ss]); wx = np.concatenate([ww, ww])
                    uk, inv = np.unique(sx.astype(np.int64)*N+tx.astype(np.int64), return_inverse=True)
                    l = D._louvain_map_eq_dir(N, (uk//N).astype(np.int32), (uk%N).astype(np.int32), np.bincount(inv, weights=wx)*0.5, tau=0.0, tele="link", seed=rep)
                elif m == "S_ao": l = D._louvain_surprise_asym(N, ss, tt, ww, off_diag=True, null="er", seed=rep)
                elif m == "CS_primary": l, _, _, _ = D.delineate_endogenous_cs(N, ss, tt, ww, mode="primary")
                amis_m[m].append(D.ami_partitions(ref_parts[m], l)[0])
                bs_m[m].append(int(l.max()) + 1)
        res["sample_noise"][str(frac)] = {m: {"AMI_mean": float(np.mean(amis_m[m])), "B_mean": float(np.mean(bs_m[m]))} for m in amis_m}
        print(f"  Subsample {int(frac*100):3d}%: " + " | ".join(f"{m}: B={np.mean(bs_m[m]):.1f} AMI={np.mean(amis_m[m]):.3f}" for m in amis_m), flush=True)
    return res

def test_us_moe_and_null_benchmarks():
    print("\n================ 5. US ACS MARGIN-OF-ERROR & NULL-MODEL CONVERGENCE ================", flush=True)
    res = {"null_se": {}, "us_moe": {}, "beta_bootstrap": {}}
    # A) Null-model convergence on Sweden 2019: R = 50, 100, 200, 400 randomized configuration-model flow graphs (preserving self-loops, randomizing off-diag)
    se = np.load(f"{_DATA}/se_muni_2019.npz", allow_pickle=True)
    N, s, t, w = len(se["codes"]), se["src"], se["dst"], se["w"].astype(np.float64)
    p_se = dict(np.load(f"{OUT}/se_2019_parts.npz"))
    o = np.bincount(s, weights=w, minlength=N); d = np.bincount(t, weights=w, minlength=N)
    sw = np.zeros(N); ms = s == t; np.add.at(sw, s[ms], w[ms])
    o_off = o - sw; d_off = d - sw; M_off = o_off.sum(); M = w.sum()
    # Expected Q_dir and SC_off under random partition of same sizes as each method!
    rng = np.random.default_rng(7)
    for m in ["Q_dir", "L_ret", "L_sym", "S_ao", "CS_primary", "EU15_prim", "Lan_21"]:
        lab = p_se[m]
        real_ev = D.evaluate_partition(lab, s, t, w, N)
        # Randomize node labels keeping cluster sizes fixed
        q_null, sc_null, cs_null = [], [], []
        for r in range(400):
            perm = rng.permutation(N)
            rlab = lab[perm]
            # Fast Q, SC_off, CS
            ev_r = D.evaluate_partition(rlab, s, t, w, N) if r < 400 else None
            q_null.append(ev_r["Q_dir"]); sc_null.append(ev_r["SC_off"]); cs_null.append(ev_r["CS"])
        q_null, sc_null, cs_null = np.array(q_null), np.array(sc_null), np.array(cs_null)
        res["null_se"][m] = {
            "real_Q": real_ev["Q_dir"], "real_SC_off": real_ev["SC_off"], "real_CS": real_ev["CS"],
            "conv": {str(R): {"null_SC_off_mean": float(sc_null[:R].mean()), "null_SC_off_sd": float(sc_null[:R].std(ddof=1)),
                              "null_Q_mean": float(q_null[:R].mean()), "null_CS_mean": float(cs_null[:R].mean()),
                              "z_SC_off": float((real_ev["SC_off"] - sc_null[:R].mean()) / max(sc_null[:R].std(ddof=1), 1e-12))}
                     for R in [50, 100, 200, 400]}
        }
        c400 = res["null_se"][m]["conv"]["400"]
        print(f"  Null SE19 {m:11s}: SC_off={real_ev['SC_off']:.3f} vs null={c400['null_SC_off_mean']:.4f}±{c400['null_SC_off_sd']:.4f} (z={c400['z_SC_off']:.1f}) | CS={real_ev['CS']:.3f} vs null={c400['null_CS_mean']:.4f}", flush=True)

    # B) US ACS Margin-of-Error perturbation (90% MOE => sd = MOE / 1.64485)
    us = np.load(f"{_DATA}/us_county_2020.npz", allow_pickle=True)
    Nu, su, tu, wu, moe = len(us["codes"]), us["src"], us["dst"], us["w"].astype(np.float64), us["moe"].astype(np.float64)
    sd_u = moe / 1.6448536
    p_us = dict(np.load(f"{OUT}/us_2020_parts.npz"))
    for m in ["Q_dir", "L_ret", "CS_primary", "EU15_prim"]:
        amis, bs = [], []
        for rep in range(5):
            wp = np.maximum(np.round(wu + rng.normal(0.0, sd_u)), 0.0)
            mk = wp > 0
            if m == "Q_dir": l = D._louvain_modularity_dir(Nu, su[mk], tu[mk], wp[mk], seed=rep)
            elif m == "L_ret": l = D._louvain_map_eq_return(Nu, su[mk], tu[mk], wp[mk], seed=rep)
            elif m == "CS_primary": l, _, _, _ = D.delineate_endogenous_cs(Nu, su[mk], tu[mk], wp[mk], mode="primary", grid=np.linspace(0.04, 0.25, 43))
            elif m == "EU15_prim": l = D.threshold_filtration_partition(Nu, su[mk], tu[mk], wp[mk], 0.15, mode="primary")
            amis.append(D.ami_partitions(p_us[m], l)[0]); bs.append(int(l.max()) + 1)
        res["us_moe"][m] = {"B_base": int(p_us[m].max())+1, "B_mean": float(np.mean(bs)), "B_std": float(np.std(bs)), "AMI_mean": float(np.mean(amis)), "AMI_min": float(np.min(amis))}
        print(f"  US MOE {m:11s}: B={int(p_us[m].max())+1} -> {np.mean(bs):.1f}±{np.std(bs):.1f}, AMI={np.mean(amis):.4f} (min={np.min(amis):.4f})", flush=True)
    return res

if __name__ == "__main__":
    t0 = time.time()
    r1 = test_disjoint_union_invariance()
    r2 = test_spatial_aggregation_uk()
    r3 = test_tau_and_tele_sensitivity()
    r4 = test_seed_and_grid_convergence()
    r5 = test_us_moe_and_null_benchmarks()
    all_res = {"disjoint_union": r1, "uk_maup": r2, "tau_sens": r3, "seed_grid_temp_samp": r4, "null_moe": r5, "total_time_s": round(time.time()-t0, 1)}
    with open(f"{OUT}/invariance_convergence.json", "w") as f:
        json.dump(all_res, f, indent=2)
    print(f"\nDONE ALL in {time.time()-t0:.1f}s")
