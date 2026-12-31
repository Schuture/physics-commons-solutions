#!/usr/bin/env python3
"""Comprehensive, bias-free FSS analysis for 2D Voronoi, Vertex, and Fiber2D strain stiffening.

Key Kc-free estimator of f:
  If sigma(dg) - sigma_c = Kc * dg + B * dg^(1+f), then K(dg) = Kc + B*(1+f)*dg^f, so
      Delta(dg) := K(dg) - (sigma(dg) - sigma_c)/dg = B * f * dg^f
  cancels Kc EXACTLY with zero free parameters and zero noise amplification!
  Also computes 3-param fit K(dg) = Kc + A*dg^f, dK/ddg ~ dg^(f-1), Kc(W), std(gc(W)),
  RV(Kc), psi_c(W), dGamma(dg, W), and FSS collapse residuals.
"""
import sys
import numpy as np
from collections import defaultdict
from scipy.optimize import curve_fit, minimize

def boot_stat(arr, func=np.mean, nboot=2000, seed=0):
    arr = np.asarray(arr, dtype=float)
    arr = arr[np.isfinite(arr)]
    if len(arr) == 0:
        return np.nan, np.nan
    rng = np.random.default_rng(seed)
    val = func(arr)
    if len(arr) == 1:
        return float(val), np.nan
    idx = rng.integers(0, len(arr), size=(nboot, len(arr)))
    vals = np.array([func(arr[i]) for i in idx])
    return float(val), float(np.std(vals, ddof=1))

def load_data(kind, files):
    samples = defaultdict(list)
    curves = defaultdict(lambda: defaultdict(list))
    seen_s = set()
    for fn in files:
        with open(fn) as f:
            for line in f:
                if line.startswith('#') or not line.strip():
                    continue
                p = line.strip().split(',')
                if p[0] == 'SAMPLE':
                    if p[-1] in ('ALREADY_RIGID', 'NOT_FOUND'):
                        continue
                    if kind == 'voronoi':
                        N = int(p[1]); seed = int(p[5])
                        if (N, seed) in seen_s: continue
                        seen_s.add((N, seed))
                        psi_c = float(p[18]) if len(p) > 18 else np.nan
                        samples[N].append({
                            'seed': seed, 'p0': float(p[2]), 'gc': float(p[6]),
                            'Kc': float(p[7]), 'Kc2': float(p[8]), 'sig_c': float(p[9]),
                            'E_c': float(p[10]), 'dG_c': float(p[11]), 'E0N': float(p[12]),
                            'q0': float(p[13]), 'flips_pre': int(p[14]),
                            'bok': int(p[15]), 'pcv': int(p[16]), 'psi_c': psi_c, 'rho': 1.0,
                        })
                    elif kind == 'fiber':
                        W = int(p[1]); N = W * W; seed = int(p[3])
                        if (N, seed) in seen_s: continue
                        seen_s.add((N, seed))
                        rho = float(p[7])
                        samples[N].append({
                            'seed': seed, 'gc': float(p[4]), 'Kc': float(p[5]) / rho,
                            'sig_c': 1e-9 / rho, 'dG_c': float(p[6]), 'psi_c': np.nan, 'rho': rho,
                        })
                elif p[0] == 'CURVE':
                    if kind == 'voronoi':
                        N = int(p[1]); seed = int(p[5])
                        psi = float(p[18]) if len(p) > 18 else np.nan
                        curves[N][seed].append({
                            'dg': float(p[6]), 'gamma': float(p[7]), 'sig': float(p[8]),
                            'K': float(p[9]), 'dG': float(p[10]), 'E': float(p[11]),
                            'fl_s': int(p[14]), 'fl_p': int(p[15]),
                            'ok': bool(int(p[16])) and bool(int(p[17])), 'psi': psi,
                        })
                    elif kind == 'fiber':
                        W = int(p[1]); N = W * W; seed = int(p[3])
                        scv = bool(int(p[8])) if len(p) > 8 else True
                        pcv = bool(int(p[9])) if len(p) > 9 else True
                        curves[N][seed].append({
                            'dg': float(p[4]), 'gamma': float(p[4]), 'sig': float(p[5]),
                            'K': float(p[6]), 'dG': float(p[7]), 'E': 0.0,
                            'fl_s': 0, 'fl_p': 0, 'ok': scv and pcv, 'psi': np.nan,
                        })
    return samples, curves

def fit_3param(dgs, Ks):
    # K(dg) = Kc + A * dg^f
    def mod(x, Kc, A, f):
        return Kc + A * np.power(x, f)
    p0 = [max(0.0, Ks[0] - (Ks[1]-Ks[0])), (Ks[-1]-Ks[0]) / max(1e-12, dgs[-1]**0.9), 0.9]
    try:
        popt, pcov = curve_fit(mod, dgs, Ks, p0=p0, bounds=([0.0, 0.0, 0.05], [np.inf, np.inf, 2.5]), maxfev=10000)
        return popt, np.sqrt(np.diag(pcov))
    except Exception:
        return [np.nan]*3, [np.nan]*3

def analyze(kind, files, no_flip_filter=True):
    samples, curves = load_data(kind, files)
    Ns = sorted(samples.keys())
    print(f"=== {kind.upper()} FSS ANALYSIS (sizes={Ns}) ===")
    print(f"{'N':>5} {'W':>4} {'n':>4} {'gc±se':>17} {'std(gc)±se':>17} {'Kc_fit±se':>17} {'Kc_raw':>8} {'RV(Kc)':>7} {'psi_c':>6} {'dG(1e-3)':>9}")
    Ws, gs_list, gs_se, kf_list, kf_se, rv_list = [], [], [], [], [], []
    all_N_data = {}

    for N in Ns:
        S_list = samples[N]
        W = np.sqrt(N)
        S_map = {s['seed']: s for s in S_list}
        gcs = np.array([s['gc'] for s in S_list])
        gm, gse = boot_stat(gcs, np.mean)
        gs, gsse = boot_stat(gcs, lambda x: np.std(x, ddof=1) if len(x)>1 else np.nan)
        psis = [s['psi_c'] for s in S_list if np.isfinite(s['psi_c'])]
        psim = np.mean(psis) if psis else np.nan

        # Per-sample unbiased Kc_fit on [1e-4, min(0.015, 0.8*first_flip)] & Delta(dg) = K - (sig-sig_c)/dg
        Kcs_fit, Kcs_raw = [], []
        by_dg_Delta = defaultdict(list)
        by_dg_Delta_all = defaultdict(list)
        by_dg_K = defaultdict(list)
        by_dg_dG = defaultdict(list)
        by_dg_dK = defaultdict(list) # finite-diff slope (K_{i+1}-K_i)/(dg_{i+1}-dg_i)
        by_dg_psi = defaultdict(list)
        f_indiv_1 = [] # [3e-4, 1.5e-2]
        f_indiv_2 = [] # [2e-3, 4e-2]
        first_flips = []

        for seed, rows in curves[N].items():
            if seed not in S_map: continue
            s = S_map[seed]
            rho = s['rho']
            sig_c = s['sig_c']
            rows = sorted(rows, key=lambda r: r['dg'])
            fl_dg = np.inf
            for r in rows:
                if r['fl_s'] > 0 or r['fl_p'] > 0:
                    fl_dg = r['dg']; break
            first_flips.append(fl_dg)
            # Fit Kc on clean pre-flip window
            hi_fit = min(0.015, 0.8 * fl_dg)
            pts = [(r['dg'], r['K']/rho) for r in rows if r['ok'] and 1e-4 <= r['dg'] <= hi_fit]
            if len(pts) >= 5:
                popt, _ = fit_3param(np.array([p[0] for p in pts]), np.array([p[1] for p in pts]))
                if np.isfinite(popt[0]):
                    Kcs_fit.append(popt[0])
            Kcs_raw.append(s['Kc'])

            # Populate curves (both pre-flip clean and all-sample)
            clean_pts = []
            for r in rows:
                if not r['ok']: continue
                dg = r['dg']; K = r['K']/rho; sig = r['sig']/rho
                Delta = K - (sig - sig_c) / dg
                by_dg_Delta_all[dg].append(Delta)
                by_dg_K[dg].append(K)
                by_dg_dG[dg].append(r['dG'])
                if np.isfinite(r['psi']): by_dg_psi[dg].append(r['psi'])
                if (not no_flip_filter) or dg < fl_dg * 0.99:
                    by_dg_Delta[dg].append(Delta)
                    clean_pts.append((dg, Delta, K))
            # Per-sample f from Delta(dg) = K - (sig-sig_c)/dg
            for lst, lo, hi in [(f_indiv_1, 3e-4, 1.5e-2), (f_indiv_2, 2e-3, 4e-2)]:
                sub = [(d, dl) for (d, dl, _) in clean_pts if lo <= d <= hi and dl > 0]
                if len(sub) >= 5:
                    sl = np.polyfit(np.log([a[0] for a in sub]), np.log([a[1] for a in sub]), 1)[0]
                    lst.append(sl)
            for i in range(len(clean_pts) - 1):
                d1, _, k1 = clean_pts[i]; d2, _, k2 = clean_pts[i+1]
                dm = np.sqrt(d1 * d2)
                by_dg_dK[d1].append((k2 - k1) / (d2 - d1))

        kf, kfse = boot_stat(Kcs_fit, np.mean)
        kr = np.mean(Kcs_raw) if Kcs_raw else np.nan
        rv = np.var(Kcs_fit, ddof=1) / (kf * kf) if len(Kcs_fit) > 1 and kf > 0 else np.nan
        # pick dg closest to 1e-3
        dgs_all = sorted(by_dg_dG.keys())
        dg_1m3 = min(dgs_all, key=lambda x: abs(x - 1e-3)) if dgs_all else np.nan
        dG1m3 = np.median(by_dg_dG[dg_1m3]) if np.isfinite(dg_1m3) else np.nan

        print(f"{N:5d} {W:4.0f} {len(S_list):4d} {gm:8.5f}±{gse:7.5f} {gs:8.5f}±{gsse:7.5f} {kf:8.5f}±{kfse:7.5f} {kr:8.5f} {rv:7.4f} {psim:6.3f} {dG1m3:9.3e}")
        Ws.append(W); gs_list.append(gs); gs_se.append(gsse); kf_list.append(kf); kf_se.append(kfse); rv_list.append(rv)
        all_N_data[N] = (by_dg_Delta, by_dg_Delta_all, by_dg_K, by_dg_dG, by_dg_dK, by_dg_psi, f_indiv_1, f_indiv_2, first_flips, Kcs_fit)

    if len(Ns) >= 3:
        logW = np.log(Ws)
        if np.all(np.isfinite(gs_list)) and np.all(np.array(gs_list) > 0):
            w = 1.0 / np.maximum(1e-6, np.array(gs_se) / np.array(gs_list))
            p, c = np.polyfit(logW, np.log(gs_list), 1, w=w, cov=True)
            print(f"\nScaling: std(gc) ~ W^({p[0]:.3f} ± {np.sqrt(c[0,0]):.3f})  [CLT/Harris: -1.000; 2D fiber nu=1.4: -0.714]")
        if np.all(np.isfinite(kf_list)) and np.all(np.array(kf_list) > 0):
            wk = 1.0 / np.maximum(1e-6, np.array(kf_se) / np.array(kf_list))
            pk, ck = np.polyfit(logW, np.log(kf_list), 1, w=wk, cov=True)
            invW = 1.0 / np.array(Ws)
            pl, cl = np.polyfit(invW, kf_list, 1, w=1.0/np.maximum(1e-6, kf_se), cov=True)
            print(f"Scaling: Kc_fit ~ W^({pk[0]:.3f} ± {np.sqrt(ck[0,0]):.3f}) | linear-in-1/W: Kc_inf = {pl[1]:.5f} ± {np.sqrt(cl[1,1]):.5f}, slope={pl[0]:.5f}")
        if np.all(np.isfinite(rv_list)) and np.all(np.array(rv_list) > 0):
            pr, cr = np.polyfit(logW, np.log(rv_list), 1, cov=True)
            print(f"Scaling: RV(Kc) ~ W^({pr[0]:.3f} ± {np.sqrt(cr[0,0]):.3f})  [strong SA: -2.0; 2D fiber weak SA -f/nu: -0.57]")

    print("\n=== UNBIASED Kc-FREE EXPONENT f FROM Delta(dg) = K - (sig-sig_c)/dg ===")
    print(f"{'N':>5} {'f_ind[3e-4,1.5e-2]':>20} {'f_ind[2e-3,4e-2]':>20} {'f_med[3e-4,1e-2]':>20} {'f_med[2e-3,5e-2]':>20} {'med_1st_fl':>10}")
    for N in Ns:
        by_dg_Delta, by_dg_Delta_all, by_dg_K, by_dg_dG, by_dg_dK, by_dg_psi, fi1, fi2, ffl, _ = all_N_data[N]
        m1, s1 = boot_stat(fi1, np.mean)
        m2, s2 = boot_stat(fi2, np.mean)
        dgs = np.array(sorted(by_dg_Delta.keys()))
        medD = np.array([np.median(by_dg_Delta[d]) if len(by_dg_Delta[d])>=3 else np.nan for d in dgs])
        def sl_win(lo, hi):
            mk = (dgs >= lo) & (dgs <= hi) & np.isfinite(medD) & (medD > 0)
            if mk.sum() < 4: return np.nan, np.nan
            p, c = np.polyfit(np.log(dgs[mk]), np.log(medD[mk]), 1, cov=True)
            return p[0], np.sqrt(c[0,0])
        a1, e1 = sl_win(3e-4, 1e-2)
        a2, e2 = sl_win(2e-3, 5e-2)
        ffm = np.median(ffl) if ffl else np.nan
        print(f"{N:5d} {m1:9.4f}±{s1:8.4f} {m2:9.4f}±{s2:8.4f} {a1:9.4f}±{e1:8.4f} {a2:9.4f}±{e2:8.4f} {ffm:10.4f}")

    # Local slope of median Delta(dg) and median dK/ddg across N
    print("\n=== LOCAL SLOPE f_eff(dg) OF CLEAN med(K - (sig-sig_c)/dg) ===")
    dgs_ref = sorted(all_N_data[Ns[-1]][0].keys())
    hdr = f"{'dg':>10}" + "".join(f"  N={N:<7d}" for N in Ns) + f"  | med_dG(N={Ns[-1]})"
    print(hdr)
    for i in range(1, len(dgs_ref) - 1):
        d = dgs_ref[i]; dm = dgs_ref[i-1]; dp = dgs_ref[i+1]
        row = f"{d:10.3e}"
        for N in Ns:
            bD = all_N_data[N][0]
            if dm in bD and dp in bD and len(bD[dm]) >= 3 and len(bD[dp]) >= 3:
                y1, y2 = np.median(bD[dm]), np.median(bD[dp])
                sl = (np.log(y2) - np.log(y1)) / (np.log(dp) - np.log(dm)) if (y1 > 0 and y2 > 0) else np.nan
                row += f"  {sl:9.4f}"
            else:
                row += f"  {'nan':>9}"
        bG = all_N_data[Ns[-1]][3]
        dg_val = np.median(bG[d]) if d in bG and len(bG[d]) > 0 else np.nan
        row += f"  | {dg_val:10.3e}"
        print(row)

    print("\n=== NON-AFFINITY med(dGamma) ACROSS N (ALL SAMPLES) ===")
    hdr = f"{'dg':>10}" + "".join(f"  N={N:<7d}" for N in Ns)
    print(hdr)
    for d in dgs_ref[::3]:
        row = f"{d:10.3e}"
        for N in Ns:
            bG = all_N_data[N][3]
            val = np.median(bG[d]) if d in bG and len(bG[d]) > 0 else np.nan
            row += f"  {val:9.3e}"
        print(row)

if __name__ == '__main__':
    kind = sys.argv[1]
    nof = True
    files = []
    for a in sys.argv[2:]:
        if a == '--all': nof = False
        else: files.append(a)
    analyze(kind, files, no_flip_filter=nof)
