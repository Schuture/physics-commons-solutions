"""Comprehensive analysis & convergence table generator for PC-002468."""
import glob, json, math, os
import numpy as np

def fit_pl(xs, ys):
    xs = np.asarray(xs, float); ys = np.asarray(ys, float)
    m = (xs > 0) & (ys > 0)
    sl, ic = np.polyfit(np.log(xs[m]), np.log(ys[m]), 1)
    # Standard error of slope
    if np.sum(m) > 2:
        lx, ly = np.log(xs[m]), np.log(ys[m])
        pred = sl * lx + ic
        s2 = np.sum((ly - pred)**2) / (len(lx) - 2)
        se = math.sqrt(s2 / np.sum((lx - lx.mean())**2))
    else:
        se = float('nan')
    return float(math.exp(ic)), float(sl), float(se)

def main():
    print("=" * 72)
    print("1. EXP 2: KINK/WIGGLE DAMPING RATE SCALING")
    print("=" * 72)
    for fn, key, ykey, xkey in [
        ("exp2_Ia.json", "Ia", "rate_s_avg", "kw"),
        ("exp2_Ia_big.json", "Ia_big", "rate_s_avg", "kw"),
        ("exp2_Ib.json", "Ib", "rate_s_avg", "kw"),
        ("exp2_Ic.json", "Ic_sin", "rate_s_avg", "kw"),
        ("exp2_linear_sin.json", "sin_Aonly_lin", "rate_s_A", "kw"),
    ]:
        path = f".tmp/PC-002468/{fn}"
        if not os.path.exists(path):
            print(f"  [missing {path}]")
            continue
        rows = [r for r in json.load(open(path)) if (key in ("Ia_big",) or r.get("family") == key)]
        if key == "Ia" and os.path.exists(".tmp/PC-002468/exp2_Ia_big.json"):
            rows += json.load(open(".tmp/PC-002468/exp2_Ia_big.json"))
        if key == "Ia_big":
            continue
        rows = sorted(rows, key=lambda r: (r[xkey], r.get("subdiv", 1)))
        print(f"\n--- {key} ---")
        for r in rows:
            print(f"  kw={r[xkey]:3d} sub={r.get('subdiv',1):2d} N={r['N_seg']:3d} aw={r['a_w']:.4f} "
                  f"G={r['Gamma']:7.3f} ex={r['Gamma_excess']:+7.3f} rate_s={r[ykey]:7.3f} rate_chi={r.get('rate_chi_avg',0):6.3f} isect={r.get('n_isect',-1)}")
        # Fit on kw >= 16 (and highest subdiv per kw)
        best = {}
        for r in rows:
            if r[xkey] >= 8 and r[ykey] > 0:
                best[r[xkey]] = r
        brows = [best[k] for k in sorted(best) if k >= 16]
        if len(brows) >= 3:
            A, p, se = fit_pl([r[xkey] for r in brows], [r[ykey] for r in brows])
            print(f"  Power-law fit (kw>={brows[0][xkey]}..{brows[-1][xkey]}): rate_s = {A:.4f} * kw^({p:.4f} +- {se:.4f})")
            # Local exponents
            for i in range(len(brows)-1):
                k1, k2 = brows[i][xkey], brows[i+1][xkey]
                y1, y2 = brows[i][ykey], brows[i+1][ykey]
                print(f"    local slope [{k1}->{k2}]: {math.log(y2/y1)/math.log(k2/k1):.4f}")
        if key == "Ia":
            brows_ex = [r for r in brows if r["Gamma_excess"] > 0]
            if len(brows_ex) >= 3:
                Ae, pe, see = fit_pl([r[xkey] for r in brows_ex], [r["Gamma_excess"] for r in brows_ex])
                print(f"  Gamma_excess fit (kw>={brows_ex[0][xkey]}..{brows_ex[-1][xkey]}): G_ex = {Ae:.4f} * kw^({pe:.4f} +- {see:.4f})")

    if os.path.exists(".tmp/PC-002468/exp2_Id.json"):
        print("\n--- Id (discretization convergence at fixed Nk) ---")
        for r in json.load(open(".tmp/PC-002468/exp2_Id.json")):
            print(f"  Nk={r['Nk']:2d} sub={r['subdiv']} (N={r['N_seg']:3d}): G={r['Gamma']:7.3f} rate_s={r['rate_s_avg']:7.3f} rate_chi={r['rate_chi_avg']:6.3f}")

    if os.path.exists(".tmp/PC-002468/exp2_both_vs_one.json"):
        print("\n--- A-only vs B-only vs Both ---")
        for r in json.load(open(".tmp/PC-002468/exp2_both_vs_one.json")):
            print(f"  {r['family']:14s} Nk={r['Nk']:2d}: G={r['Gamma']:7.3f} ex={r['Gamma_excess']:+6.2f} rateA={r['rate_s_A']:6.2f} rateB={r['rate_s_B']:6.2f}")

    print("\n" + "=" * 72)
    print("2. EXP 3: FULL EVOLUTIONS (chi = 0 -> 0.7)")
    print("=" * 72)
    runs = sorted(glob.glob(".tmp/PC-002468/runs/*.json"))
    for p in runs:
        d = json.load(open(p))
        gwb = f"{d['gwb_ratio_est']:.4f}" if d['gwb_ratio_est'] is not None else "n/a"
        print(f"\n=== {d['job']} (N={d['N_seg']}, chi={d['chi_reached']:.3f}, dchi_e={d['dchi_early']:.4f}, gwb={gwb}, t={d['wall_s']:.1f}s) ===")
        ns = np.array(d["ns_spec"])
        for ck, s in d["snapshots"].items():
            ks = s["kink_stats"]
            Pn = np.array(s["Pn"])
            nPn = ns * Pn
            imax = int(np.argmax(nPn[2:]) + 2)
            print(f"  chi={ck}: G={s['Gamma']:6.2f} nc={s['n_cusps']:3d} Qmax={s['Q_max']:5.2f} Qtot={s['Q_tot']:6.2f} c%={s['cusp_pct_ub']:5.2f} "
                  f"med={ks['median_deg']:5.2f} max={ks['max_deg']:5.1f} >30={100*ks['frac_gt_30deg']:4.1f}% "
                  f"sumT2={ks['sum_theta2']:5.2f} peak_n={int(ns[imax]):4d} peak_nPn={nPn[imax]:5.2f}")
        isects = [h["n_isect"] for h in d["history_slim"] if h["n_isect"] >= 0]
        if isects:
            n_hit = sum(1 for x in isects if x > 0)
            print(f"  isect checks: {n_hit}/{len(isects)} nonzero, max={max(isects)}")

if __name__ == "__main__":
    main()
