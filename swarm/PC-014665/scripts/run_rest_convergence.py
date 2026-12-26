import json, math, os, sys, time, warnings
warnings.filterwarnings("ignore")
import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
_DATA = _os.path.join(_ROOT, "data")
_RES  = _os.path.join(_ROOT, "results")
sys.path.insert(0, _ROOT)
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import numpy as np
import delineate as D
import invariance_and_convergence as IC

OUT = _RES
t0 = time.time()

# Quick check of UK MSOA weight truncation (disclosure-protection threshold)
msoa = np.load(f"{_DATA}/uk_msoa_2021.npz", allow_pickle=True)
ltla_p = dict(np.load(f"{OUT}/uk_ltla_inp_parts.npz"))
ltla_pa = dict(np.load(f"{OUT}/uk_ltla_all_parts.npz"))
m2l = msoa["ltla_idx"]
N_m = len(msoa["codes"])
sm, tm, wm = msoa["src_inp"], msoa["dst_inp"], msoa["w_inp"].astype(np.float64)
print("=== MSOA IN-PERSON WEIGHT STATS ===", flush=True)
for thr in [1, 2, 3, 5, 10]:
    mk = wm >= thr
    print(f"  w>={thr:2d}: E={mk.sum():9,d} ({100*mk.mean():.1f}%), M={wm[mk].sum():12,.0f} ({100*wm[mk].sum()/wm.sum():.1f}%)", flush=True)

# 1. Section 1: Disjoint-union invariance (exact JSON save)
r1 = IC.test_disjoint_union_invariance()

# 2. Section 2: UK MSOA -> LTLA -> UTLA (Q_dir, CS_primary, EU15_prim on FULL w>=1; L_ret on w>=5 and w>=3, + note)
print("\n================ 2. UK SPATIAL AGGREGATION (MSOA -> LTLA -> UTLA) ================", flush=True)
r2 = {"inperson": {}, "all": {}, "lret_msoa_trunc": {}}
for label, use_inp in [("inperson", True), ("all", False)]:
    s, t, w = (msoa["src_inp"], msoa["dst_inp"], msoa["w_inp"].astype(np.float64)) if use_inp else (msoa["src"], msoa["dst"], msoa["w"].astype(np.float64))
    ref_p = ltla_p if use_inp else ltla_pa
    print(f"  --- UK MSOA ({label}, N={N_m}, E={len(w):,}, M={int(w.sum()):,}, self={w[s==t].sum()/w.sum():.4f}) ---", flush=True)
    for m in ["Q_dir", "CS_primary", "EU15_prim"]:
        ts = time.time()
        if m == "Q_dir":
            lab = D._louvain_modularity_dir(N_m, s, t, w, seed=0)
        elif m == "CS_primary":
            lab, th, _, _ = D.delineate_endogenous_cs(N_m, s, t, w, mode="primary", grid=np.linspace(0.02, 0.30, 29))
            print(f"    MSOA {label} CS_primary theta*={th:.3f}", flush=True)
        elif m == "EU15_prim":
            lab = D.threshold_filtration_partition(N_m, s, t, w, 0.15, mode="primary")
        ev = D.evaluate_partition(lab, s, t, w, N_m)
        ami, nmi = D.ami_partitions(lab, ref_p[m][m2l])
        r2[label][m] = {"B_msoa": ev["B"], "B_ltla": int(ref_p[m].max())+1, "AMI_vs_LTLA": ami, "NMI_vs_LTLA": nmi,
                        "SC_glob": ev["SC_glob"], "SC_off": ev["SC_off"], "SC_med": ev["SC_med"], "CS": ev["CS"], "Q_dir": ev["Q_dir"], "time_s": round(time.time()-ts, 1)}
        print(f"    {m:11s}: B_msoa={ev['B']:4d} (LTLA={int(ref_p[m].max())+1:3d}) SC_g={ev['SC_glob']:.3f} SC_off={ev['SC_off']:.3f} SC_m={ev['SC_med']:.3f} CS={ev['CS']:.3f} AMI_vs_LTLA={ami:.3f} ({time.time()-ts:.1f}s)", flush=True)

# L_ret on UK MSOA IN-PERSON at w>=10, w>=5 (fast convergence check!)
# Also evaluate against FULL w>=1 matrix!
for thr in [10, 5]:
    mk = wm >= thr
    ts = time.time()
    lab = D._louvain_map_eq_return(N_m, sm[mk], tm[mk], wm[mk], seed=0, max_passes=15)
    ev = D.evaluate_partition(lab, sm, tm, wm, N_m)
    ami, nmi = D.ami_partitions(lab, ltla_p["L_ret"][m2l])
    r2["lret_msoa_trunc"][f"w>={thr}"] = {"E_kept": int(mk.sum()), "M_frac": float(wm[mk].sum()/wm.sum()),
                                          "B_msoa": ev["B"], "B_ltla": int(ltla_p["L_ret"].max())+1,
                                          "AMI_vs_LTLA": ami, "NMI_vs_LTLA": nmi,
                                          "SC_glob": ev["SC_glob"], "SC_off": ev["SC_off"], "SC_med": ev["SC_med"],
                                          "CS": ev["CS"], "Q_dir": ev["Q_dir"], "time_s": round(time.time()-ts, 1)}
    print(f"    L_ret(w>={thr:2d}): B_msoa={ev['B']:4d} (LTLA={int(ltla_p['L_ret'].max())+1:3d}) SC_g={ev['SC_glob']:.3f} SC_off={ev['SC_off']:.3f} SC_m={ev['SC_med']:.3f} CS={ev['CS']:.3f} AMI_vs_LTLA={ami:.3f} ({time.time()-ts:.1f}s)", flush=True)
# Check AMI between w>=10 and w>=5 on MSOA if saved (skip extra arrays, compare B & metrics)

# Also check UK LTLA vs UTLA agreement directly (Q_dir, L_ret, CS_primary, EU15_prim)
# Map LTLA -> UTLA isn't loaded here; report B, SC_g, SC_off, CS, b_gdp21 side by side (already saved!)

# 3. Sections 3, 4, 5
r3 = IC.test_tau_and_tele_sensitivity()
r4 = IC.test_seed_and_grid_convergence()
r5 = IC.test_us_moe_and_null_benchmarks()

# 4. Also check 1000-rep Sweden 2019 & UK LTLA INP cross-country comparison + UK MSOA w>=5 -> L_ret runtime ok
all_res = {"disjoint_union": r1, "uk_maup": r2, "tau_sens": r3, "seed_grid_temp_samp": r4, "null_moe": r5, "total_time_s": round(time.time()-t0, 1)}
with open(f"{OUT}/invariance_convergence.json", "w") as f:
    json.dump(all_res, f, indent=2)
print(f"\nALL CONVERGENCE & INVARIANCE TESTS DONE in {all_res['total_time_s']}s", flush=True)
