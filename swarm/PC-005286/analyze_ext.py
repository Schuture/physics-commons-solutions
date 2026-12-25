#!/usr/bin/env python3
"""Analyze voronoi_ext outputs: S(k) hyperuniformity, C_na(r), TWOSTEP (kappa_A -> 0+), BACK (lambda), HYST."""
import sys
import numpy as np
from collections import defaultdict

def analyze_ext(files):
    sk = defaultdict(lambda: defaultdict(list)) # tag -> (N, kbin) -> [sk]
    cna = defaultdict(lambda: defaultdict(list)) # tag -> (N, r) -> [c]
    nastat = defaultdict(list) # (tag, N) -> [(dG, ipr, ipr*N)]
    twostep = defaultdict(lambda: defaultdict(list)) # N -> ka -> list of dicts
    back = defaultdict(lambda: defaultdict(lambda: defaultdict(list))) # N -> ka -> bd -> [(sig, K, dG)]
    hyst = defaultdict(list)
    base = {}

    for fn in files:
        with open(fn) as f:
            for line in f:
                if line.startswith('#') or not line.strip(): continue
                p = line.strip().split(',')
                if p[0] == 'SK':
                    tag, N, seed, k, s = p[1], int(p[2]), int(p[3]), float(p[4]), float(p[5])
                    kb = round(k, 2)
                    sk[(tag, N)][kb].append((k, s))
                elif p[0] == 'NA_STAT':
                    tag, N = p[1], int(p[2])
                    nastat[(tag, N)].append((float(p[4]), float(p[5]), float(p[6])))
                elif p[0] == 'CNA':
                    tag, N, r, c = p[1], int(p[2]), float(p[4]), float(p[5])
                    cna[(tag, N)][r].append(c)
                elif p[0] == 'BASE':
                    base[(int(p[1]), int(p[3]))] = (float(p[4]), float(p[5]))
                elif p[0] == 'TWOSTEP':
                    N = int(p[1]); ka = float(p[4])
                    twostep[N][ka].append({
                        'u_med': float(p[5]), 'u_rms': float(p[6]),
                        'E_stiff': float(p[7]), 'E_soft': float(p[8]),
                        'sig': float(p[9]), 'Kc': float(p[10]),
                        'dGc': float(p[11]), 'Kc_rat': float(p[12]),
                        'conv': int(p[13]), 'pcv': int(p[14]),
                    })
                elif p[0] == 'BACK':
                    N = int(p[1]); ka = float(p[4]); bd = float(p[5])
                    if int(p[9]):
                        back[N][ka][bd].append((float(p[6]), float(p[7]), float(p[8])))
                elif p[0] == 'HYST':
                    hyst[(int(p[1]), int(p[3]))].append((float(p[4]), float(p[5]), float(p[6]), int(p[7]), int(p[8])))

    if sk:
        print("=== STATIC STRUCTURE FACTOR S(k) (Poisson = 1.0, hyperuniform -> 0 as k->0) ===")
        for (tag, N) in sorted(sk.keys()):
            kbs = sorted(sk[(tag, N)].keys())[:10]
            parts = []
            for kb in kbs:
                arr = sk[(tag, N)][kb]
                parts.append(f"k={np.mean([a[0] for a in arr]):.2f}:{np.mean([a[1] for a in arr]):.4f}")
            print(f"  {tag:4s} N={N:4d}: " + "  ".join(parts))

    if nastat:
        print("\n=== NON-AFFINE DISPLACEMENT STATS (IPR*N = 1 extended, = N localized) ===")
        for (tag, N) in sorted(nastat.keys()):
            arr = np.array(nastat[(tag, N)])
            print(f"  {tag:12s} N={N:4d} (n={len(arr)}): dG_med={np.median(arr[:,0]):.3e}  IPR_med={np.median(arr[:,1]):.4f}  (IPR*N)_med={np.median(arr[:,2]):.2f}")

    if cna:
        print("\n=== NON-AFFINE CORRELATION C_na(r) ===")
        for (tag, N) in sorted(cna.keys()):
            rs = sorted(cna[(tag, N)].keys())
            parts = [f"{r:.1f}:{np.mean(cna[(tag, N)][r]):+.3f}" for r in rs[:16]]
            print(f"  {tag:12s} N={N:4d}: " + " ".join(parts))

    if twostep:
        print("\n=== TWO-STEP PROTOCOL AT gamma_c (cf. Zhang-Bouchbinder-Lerner 2025 Eqs. 1-4, B3) ===")
        print("Predictions: u*~ka^(1/3), E_st~ka^(4/3), E_sf~ka^1, sig~ka^(2/3), dG~ka^(-2/3), Kc/Kc0 -> 1/3")
        for N in sorted(twostep.keys()):
            kas = sorted(twostep[N].keys())
            print(f"  N={N}:")
            print(f"    {'ka':>9} {'n':>2} {'u_med':>10} {'E_stiff':>10} {'E_soft':>10} {'sig_c':>10} {'Kc_rat':>8} {'dG_c':>10}")
            vals = {}
            for ka in kas:
                L = [d for d in twostep[N][ka] if d['conv'] and d['pcv']]
                if not L: L = twostep[N][ka]
                um = np.median([d['u_med'] for d in L])
                es = np.median([d['E_stiff'] for d in L])
                eo = np.median([d['E_soft'] for d in L])
                sg = np.median([d['sig'] for d in L])
                kr = np.median([d['Kc_rat'] for d in L])
                dg = np.median([d['dGc'] for d in L])
                vals[ka] = (um, es, eo, sg, kr, dg)
                print(f"    {ka:9.1e} {len(L):2d} {um:10.3e} {es:10.3e} {eo:10.3e} {sg:10.3e} {kr:8.4f} {dg:10.3e}")
            # Fit power laws on ka <= 1e-4
            sub_k = np.array([k for k in kas if k <= 1e-4 and vals[k][0] > 0])
            if len(sub_k) >= 3:
                lk = np.log(sub_k)
                names = ['u_med (1/3)', 'E_stiff (4/3)', 'E_soft (1)', 'sig_c (2/3)', 'Kc_rat (0)', 'dG_c (-2/3)']
                print("    Fitted exponents (ka <= 1e-4):")
                for j, nm in enumerate(names):
                    y = np.array([vals[k][j] for k in sub_k])
                    if np.all(y > 0):
                        p, c = np.polyfit(lk, np.log(y), 1, cov=True)
                        print(f"      {nm:16s}: {p[0]:+.4f} ± {np.sqrt(c[0,0]):.4f}")

    if back:
        print("\n=== SUBCRITICAL BACK-STRAINING K(gc - bd, ka) ~ ka * bd^(-lambda) ===")
        for N in sorted(back.keys()):
            for ka in sorted(back[N].keys()):
                if ka < 1e-8 or ka > 1e-3: continue
                bds = np.array(sorted(back[N][ka].keys()))
                Ks = np.array([np.median([x[1] for x in back[N][ka][b]]) for b in bds])
                dGs = np.array([np.median([x[2] for x in back[N][ka][b]]) for b in bds])
                mk = (bds >= 3e-3) & (bds <= 0.15) & (Ks > 0)
                if mk.sum() >= 3:
                    slK, cK = np.polyfit(np.log(bds[mk]), np.log(Ks[mk]), 1, cov=True)
                    slG, cG = np.polyfit(np.log(bds[mk]), np.log(dGs[mk]), 1, cov=True)
                    line = " ".join(f"{b:.0e}:{k:.2e}" for b, k in zip(bds, Ks))
                    print(f"  N={N} ka={ka:.0e}: lam_K={-slK[0]:.3f}±{np.sqrt(cK[0,0]):.3f} lam_dG={-slG[0]:.3f}±{np.sqrt(cG[0,0]):.3f} | {line}")

    if hyst:
        print("\n=== HYSTERESIS / REVERSIBILITY CHECK ACROSS gamma_c ===")
        for (N, s) in sorted(hyst.keys()):
            parts = " ".join(f"{t:+.4f}:sig={sg:.2e}/E={en:.1e}(fl={fl})" for t, sg, en, fl, cv in hyst[(N, s)])
            print(f"  N={N} seed={s}: {parts}")

if __name__ == '__main__':
    analyze_ext(sys.argv[1:])
