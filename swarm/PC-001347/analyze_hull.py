#!/usr/bin/env python3
"""Comprehensive convex-hull, reduced-cost, EOS, and phase-diagram analyzer for KA2D (PC-001347)."""
import json, sys, os
import numpy as np
from scipy.optimize import linprog

TARGET_X = np.array([5.0 / 11.0, 3.0 / 11.0, 3.0 / 11.0], dtype=np.float64)
TARGET_RHO = 1.19
TARGET_A = 1.0 / TARGET_RHO

def load_all(paths):
    recs = []
    for p in paths:
        if not os.path.exists(p): continue
        with open(p) as f:
            for line in f:
                line = line.strip()
                if not line: continue
                try:
                    r = json.loads(line)
                except Exception:
                    continue
                n = r["n"]
                c = r["comp"]
                a = r["a_per_n"]
                e = r["e_per_n"]
                if not (np.isfinite(a) and np.isfinite(e) and 0.25 < a < 3.0 and e < 0.0):
                    continue
                r["x"] = [c[0] / n, c[1] / n, c[2] / n]
                recs.append(r)
    return recs

def lp_hull(recs, target_x=TARGET_X, target_a=TARGET_A, allow_void=False):
    m = len(recs)
    c_obj = np.array([r["e_per_n"] for r in recs], dtype=np.float64)
    if allow_void:
        A_eq = np.vstack([
            np.ones(m),
            np.array([r["x"][0] for r in recs]),
            np.array([r["x"][1] for r in recs]),
        ])
        b_eq = np.array([1.0, target_x[0], target_x[1]], dtype=np.float64)
        A_ub = np.array([[r["a_per_n"] for r in recs]])
        b_ub = np.array([target_a], dtype=np.float64)
        res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
        if not res.success: return None
        y_eq = res.eqlin.marginals
        y_a = float(res.ineqlin.marginals[0])
        mu3 = float(y_eq[0]); mu1 = float(y_eq[0] + y_eq[1]); mu2 = float(y_eq[0] + y_eq[2])
        P_star = -y_a
        a_solid = float(np.dot(A_ub[0], res.x))
        rc = c_obj - (y_eq @ A_eq + y_a * A_ub[0])
    else:
        A_eq = np.vstack([
            np.ones(m),
            np.array([r["x"][0] for r in recs]),
            np.array([r["x"][1] for r in recs]),
            np.array([r["a_per_n"] for r in recs]),
        ])
        b_eq = np.array([1.0, target_x[0], target_x[1], target_a], dtype=np.float64)
        res = linprog(c_obj, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
        if not res.success: return None
        y_eq = res.eqlin.marginals
        mu3 = float(y_eq[0]); mu1 = float(y_eq[0] + y_eq[1]); mu2 = float(y_eq[0] + y_eq[2])
        P_star = float(-y_eq[3])
        a_solid = target_a
        rc = c_obj - (y_eq @ A_eq)

    active = np.where(res.x > 1e-8)[0]
    phases = []
    for idx in active:
        phases.append({"fraction": float(res.x[idx]), "idx": int(idx), "record": recs[idx]})
    return {
        "e_hull": float(res.fun),
        "P_star": P_star,
        "mu": [mu1, mu2, mu3],
        "a_solid": a_solid,
        "vac_frac": float(1.0 - a_solid / target_a),
        "min_rc": float(np.min(rc)),
        "phases": phases,
        "rc": rc,
    }

def best_per_comp(recs):
    """Best (lowest e_per_n at P_ext==0 or overall) per reduced stoichiometry."""
    import math
    best = {}
    for r in recs:
        c = r["comp"]
        g = math.gcd(math.gcd(c[0], c[1]), c[2])
        key = (c[0]//g, c[1]//g, c[2]//g)
        if key not in best or r["e_per_n"] < best[key]["e_per_n"]:
            best[key] = r
    return best

def main():
    paths = sys.argv[1:]
    recs = load_all(paths)
    print(f"Total valid records: {len(recs)}")
    if not recs: return

    # 1. Print best energy per stoichiometry (top 30 and all 5:3:3!)
    bpc = best_per_comp(recs)
    print(f"Unique reduced stoichiometries: {len(bpc)}")

    # 2. Exact hulls
    for name, allow_void, flt in [
        ("ALL_VOID_FREE", False, lambda r: True),
        ("ALL_VOID_ALLOWED", True, lambda r: True),
        ("PURE_PLUS_BINARY_VOID_FREE", False, lambda r: sum(v > 0 for v in r["comp"]) <= 2),
        ("PURE_PLUS_BINARY_VOID_ALLOWED", True, lambda r: sum(v > 0 for v in r["comp"]) <= 2),
    ]:
        sub = [r for r in recs if flt(r)]
        if not sub: continue
        res = lp_hull(sub, allow_void=allow_void)
        print(f"\n=== {name} ({len(sub)} records) ===")
        if res is None:
            print("  INFEASIBLE")
            continue
        print(f"  e_hull={res['e_hull']:.12f}  P*={res['P_star']:.8f}  mu={[round(x,6) for x in res['mu']]}  "
              f"a_solid={res['a_solid']:.8f}  vac_frac={res['vac_frac']:.6f}  min_rc={res['min_rc']:.2e}")
        for p in res["phases"]:
            r = p["record"]
            print(f"    f={p['fraction']:.8f}  comp={str(r['comp']):12s} n={r['n']:2d} mode={r['mode']:3s} "
                  f"P_ext={r['P_ext']:6.3f} P_int={r['P_int']:8.5f} e/N={r['e_per_n']:.10f} a/N={r['a_per_n']:.8f} rho={r['rho']:.6f}")
        if name == "ALL_VOID_FREE":
            # Show top 15 reduced stoichiometries closest to the supporting hyperplane (lowest grand potential excess!)
            rc = res["rc"]
            import math
            best_rc = {}
            for i, r in enumerate(sub):
                c = r["comp"]
                g = math.gcd(math.gcd(c[0], c[1]), c[2])
                key = (c[0]//g, c[1]//g, c[2]//g)
                if key not in best_rc or rc[i] < best_rc[key][0]:
                    best_rc[key] = (float(rc[i]), r)
            print("\n  Top 20 stoichiometries by distance above void-free hull hyperplane (reduced cost = e + P*a - mu.x):")
            for key, (val, r) in sorted(best_rc.items(), key=lambda kv: kv[1][0])[:20]:
                print(f"    {str(list(key)):12s} best_n={r['n']:2d}  d_omega={val:+.6f}  e/N={r['e_per_n']:.6f}  a/N={r['a_per_n']:.6f}  P_int={r['P_int']:7.4f}")

    # 3. Also show 5:3:3 records sorted by e_per_n (at any density near 1.19, and exact A/SQ)
    s533 = [r for r in recs if abs(r["x"][0]-TARGET_X[0])<1e-9 and abs(r["x"][1]-TARGET_X[1])<1e-9]
    print(f"\n=== ALL 5:3:3 RECORDS ({len(s533)}) — top 15 by e/N ===")
    for r in sorted(s533, key=lambda x: x["e_per_n"])[:15]:
        print(f"  n={r['n']:2d} mode={r['mode']:3s} P_ext={r['P_ext']:5.2f} P_int={r['P_int']:8.5f} e/N={r['e_per_n']:.10f} rho={r['rho']:.6f} cell={[round(v,4) for v in r['cell']]}")

    # 4. Also check e_hull(rho) across densities rho = 1.00 .. 1.40!
    print("\n=== e_hull(rho) for 5:3:3 ===")
    for rho in [0.95, 1.00, 1.05, 1.10, 1.15, 1.18, 1.19, 1.20, 1.22, 1.24, 1.26, 1.28, 1.30, 1.35]:
        r_vf = lp_hull(recs, target_a=1.0/rho, allow_void=False)
        r_va = lp_hull(recs, target_a=1.0/rho, allow_void=True)
        vf_s = f"{r_vf['e_hull']:.6f} (P*={r_vf['P_star']:+6.3f})" if r_vf else "INFEAS"
        va_s = f"{r_va['e_hull']:.6f} (vac={r_va['vac_frac']:.4f})" if r_va else "INFEAS"
        print(f"  rho={rho:4.2f}: void_free={vf_s:24s} | void_allow={va_s}")

    # 5. Also check stability of [1,1,1] vs binaries! (P=0 convex hull at x=(1/3,1/3,1/3))
    r111 = lp_hull(recs, target_x=np.array([1/3,1/3,1/3]), target_a=1.0, allow_void=True)
    if r111:
        print(f"\n=== x=(1/3,1/3,1/3) P=0 HULL ===")
        print(f"  e={r111['e_hull']:.10f}, a_solid={r111['a_solid']:.6f}")
        for p in r111["phases"]:
            r = p["record"]
            print(f"    f={p['fraction']:.6f} comp={r['comp']} n={r['n']} e/N={r['e_per_n']:.10f} a/N={r['a_per_n']:.6f}")

if __name__ == "__main__":
    main()
