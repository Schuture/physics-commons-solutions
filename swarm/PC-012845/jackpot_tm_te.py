#!/usr/bin/env python3
"""
Focused optimization of the jackpot thin binary Si/air TM & TE and TiO2/air TE
Huygens resonators (K=1, 2, 3 layers, total h < lambda_0, p < lambda_min):
  1. First confirm exact convergence (M=10..36) of the astonishing single-layer
     Si TM 1-bar grating (d=0.2758, p=0.7542, ff=0.6617 -> DBP ~ 3.96 rad!).
  2. Optimize K=1 Si TM 1-bar (test if a single layer beats Tucker 100% or even Miller!).
  3. Sweep air-gap g (0.04..0.42) on the EXACT sweet-spot band [0.92, 1.12] for K=2 and K=3
     Si TM 1-bar stacks (plus lateral shift = 0 and 0.5*p!), then polish strictly!
  4. Optimize K=2 Si TE (starting from Si_TE_K2_unif: 7.122 rad, rip=0.133, Tmin=0.798!)
     with slight chirp/2-bar freedom to drop rip from 0.133 -> <=0.098 at DBP >= 6.8 rad!
  5. Optimize K=2 TiO2 TE (starting from 6.049 rad, Tmin=0.830, rip=0.203!) to rip <= 0.098!
  6. Also test K=3 Si TE with slight gap/chirp directly targeting [0.83, 1.07] (where K=2 worked!).
"""
import json
import time
import numpy as np
from scipy.optimize import minimize
import sys
sys.path.insert(0, "submission/PC-012845")
from rcwa2d import sweep_spectrum, evaluate_band_metrics
from cascade_and_1bar import build_k_layer_stack


def verify_exact(label, K, n_max, pol, p, d_si, ff, g, shift, f1, f2, M_check=20, nf=401):
    htot = float(np.sum(d_si) + np.sum(g))
    lays = build_k_layer_stack(p, d_si, ff, g, shift, n_max)
    ws = np.linspace(2.0 * np.pi * f1, 2.0 * np.pi * f2, nf)
    spec = sweep_spectrum(lays, p, M_check, ws, pol=pol)
    sb = evaluate_band_metrics(spec, htot, 0.80, 0.10)
    ftav = float((spec["phi"][-1] - spec["phi"][0]) / (ws[-1] - ws[0]))
    frip = float(np.max(np.abs(spec["tau"] - ftav)) / max(ftav, 1e-9))
    fTm = float(np.min(spec["T"]))
    fdbp = float((ftav - htot) * (ws[-1] - ws[0]))
    return fdbp, fTm, frip, sb, htot, lays


def polish_strict(label, K, n_max, pol, p0, d0, ff0, g0, sh0, f1, f2,
                  h_max=0.96, sym_layers=True, vary_shift=False,
                  M_opt=12, M_ver=20, maxiter=250):
    """Strictly optimize (p, d, ff, g, [sh]) for maximal DBP over [f1, f2] with T>=0.80, rip<=0.10."""
    p_max = 0.97 / f2
    ws = np.linspace(2.0 * np.pi * f1, 2.0 * np.pi * f2, 121)
    dw = float(ws[-1] - ws[0])
    m_d = (K + 1) // 2 if sym_layers else K
    m_g = K // 2 if sym_layers else max(0, K - 1)

    def inv_sig(v, lo, hi):
        t = np.clip((v - lo) / (hi - lo), 1e-3, 1 - 1e-3)
        return float(np.log(t / (1 - t)))

    def unpack(x):
        o = 0
        p = 0.45 + (p_max - 0.45) / (1.0 + np.exp(-np.clip(x[o], -10, 10))); o += 1
        dr = np.exp(np.clip(x[o:o + m_d], -2.5, 1.0)); o += m_d
        fr = 0.15 + 0.77 / (1.0 + np.exp(-np.clip(x[o:o + m_d], -10, 10))); o += m_d
        gr = np.exp(np.clip(x[o:o + m_g], -4.0, 0.5)) if m_g > 0 else np.array([]); o += m_g
        if vary_shift:
            sr = x[o:o + m_d]; o += m_d
        else:
            sr = np.array(sh0[:m_d])
        if sym_layers:
            d_si = np.concatenate([dr[:-1], [dr[-1]], dr[:-1][::-1]]) if K % 2 == 1 else np.concatenate([dr, dr[::-1]])
            ff = np.concatenate([fr[:-1], [fr[-1]], fr[:-1][::-1]]) if K % 2 == 1 else np.concatenate([fr, fr[::-1]])
            if K == 1:
                g = np.array([])
            elif K % 2 == 0:
                g = np.concatenate([gr[:-1], [gr[-1]], gr[:-1][::-1]])
            else:
                g = np.concatenate([gr, gr[::-1]])
            sh = np.concatenate([sr[:-1], [sr[-1]], sr[:-1][::-1]]) if K % 2 == 1 else np.concatenate([sr, sr[::-1]])
        else:
            d_si, ff, g, sh = dr, fr, gr, sr
        htot = float(np.sum(d_si) + np.sum(g))
        if htot > h_max:
            sc = h_max / htot
            d_si = d_si * sc
            g = g * sc
            htot = h_max
        return float(p), d_si, ff, g, sh, htot

    x0 = [inv_sig(min(p0, 0.99 * p_max), 0.45, p_max)]
    x0 += [np.log(d0[i]) for i in range(m_d)]
    x0 += [inv_sig(ff0[i], 0.15, 0.92) for i in range(m_d)]
    x0 += [np.log(max(0.02, g0[i])) for i in range(m_g)]
    if vary_shift:
        x0 += list(sh0[:m_d])
    x0 = np.array(x0, dtype=np.float64)

    def cost(x):
        p, d_si, ff, g, sh, htot = unpack(x)
        lays = build_k_layer_stack(p, d_si, ff, g, sh, n_max)
        spec = sweep_spectrum(lays, p, M_opt, ws, pol=pol)
        T = spec["T"]; minT = float(np.min(T))
        t_v = np.maximum(0.0, 0.805 - T)
        if minT < 0.40:
            return 80.0 + 200.0 * float(np.mean(t_v**2)) + 150.0 * (0.805 - minT)**2
        phi = spec["phi"]; tau = spec["tau"]
        tav = float((phi[-1] - phi[0]) / dw)
        dbp = (tav - htot) * dw
        r_v = np.maximum(0.0, np.abs(tau - tav) / max(tav, 1e-6) - 0.097)
        pen = 160.0 * float(np.mean(t_v**2)) + 320.0 * float(np.max(t_v)**2)
        pen += 120.0 * float(np.mean(r_v**2)) + 300.0 * float(np.max(r_v)**2)
        return -dbp + pen

    res = minimize(cost, x0, method="Nelder-Mead", options={"maxiter": maxiter, "xatol": 1e-3, "fatol": 1e-3})
    p, d_si, ff, g, sh, htot = unpack(res.x)
    # Check wider window to extract best strictly feasible subband at M_ver!
    f_w1 = max(0.55, f1 - 0.06)
    f_w2 = min(0.985 / p, f2 + 0.06)
    fdbp, fTm, frip, sb, htot, lays = verify_exact(label, K, n_max, pol, p, d_si, ff, g, sh, f1, f2, M_check=M_ver, nf=401)
    _, _, _, sb_w, _, _ = verify_exact(label, K, n_max, pol, p, d_si, ff, g, sh, f_w1, f_w2, M_check=M_ver, nf=501)
    best_sb = sb_w if sb_w["dbp_ex"] > sb["dbp_ex"] else sb
    tk = 2 * np.pi * htot * (n_max - 1)
    ml = (np.pi / np.sqrt(3)) * htot * (n_max**2 - 1)
    print(f"  [{label:16s}] h={htot:.4f} p={p:.4f} | FULL: DBP={fdbp:6.3f} Tmin={fTm:.3f} rip={frip:.3f} ok={(fTm>=0.80 and frip<=0.10)} "
          f"| SUB: DBP={best_sb['dbp_ex']:6.3f} [{best_sb.get('w1',0)/(2*np.pi):.3f},{best_sb.get('w2',0)/(2*np.pi):.3f}] "
          f"Tmin={best_sb.get('T_min',0):.3f} rip={best_sb.get('ripple',0):.3f} | /Tuck={best_sb['dbp_ex']/tk:.2f} /Mill={best_sb['dbp_ex']/ml:.2f}", flush=True)
    return {
        "label": label, "K": K, "n_max": n_max, "pol": pol, "p": float(p), "h": float(htot),
        "d_si": d_si.tolist(), "ff": ff.tolist(), "d_gap": g.tolist(), "shift": sh.tolist(),
        "f1": float(f1), "f2": float(f2), "M_ver": M_ver,
        "full_dbp": fdbp, "full_Tmin": fTm, "full_rip": frip,
        "full_feas": bool(fTm >= 0.80 and frip <= 0.10),
        "subband": best_sb, "layers": lays,
    }


def main():
    t0 = time.time()
    print("=== 1. Convergence Check on Single-Layer Si TM 1-bar Jackpot ===")
    p0, d0, ff0 = 0.7542, 0.2758, 0.6617
    lays1 = build_k_layer_stack(p0, [d0], [ff0], [], [0.5], 3.5)
    ws = np.linspace(2 * np.pi * 0.92, 2 * np.pi * 1.12, 301)
    for M in [8, 12, 16, 20, 26, 32, 40]:
        spec = sweep_spectrum(lays1, p0, M, ws, pol="TM")
        sb = evaluate_band_metrics(spec, d0, 0.80, 0.10)
        print(f"  M={M:2d}: SUB DBP={sb['dbp_ex']:.4f} [{sb.get('w1',0)/(2*np.pi):.3f},{sb.get('w2',0)/(2*np.pi):.3f}] "
              f"Tmin={sb.get('T_min',0):.4f} rip={sb.get('ripple',0):.4f} | full_Tmin={spec['T'].min():.4f}", flush=True)

    print("\n=== 2. Air-gap Scan for Si TM K=2 and K=3 on EXACT [0.92, 1.12] ===")
    hits_tm2 = []
    for g in [0.04, 0.08, 0.12, 0.16, 0.20, 0.25, 0.30, 0.35, 0.40]:
        if 2 * d0 + g > 0.98: continue
        for sh2 in [0.5, 0.0]:
            fdbp, fTm, frip, sb, htot, _ = verify_exact("tm2", 2, 3.5, "TM", p0, [d0, d0], [ff0, ff0], [g], [0.5, sh2], 0.92, 1.12, M_check=14, nf=201)
            hits_tm2.append((sb["dbp_ex"], fdbp, fTm, frip, g, sh2, htot))
            print(f"  TM K=2 g={g:.2f} sh2={sh2:.1f} h={htot:.3f}: FULL={fdbp:6.3f} Tmin={fTm:.3f} rip={frip:.3f} | SUB={sb['dbp_ex']:6.3f}", flush=True)
    hits_tm3 = []
    for g in [0.02, 0.04, 0.06, 0.08, 0.10]:
        if 3 * d0 + 2 * g > 1.05: continue
        for sh2 in [0.5, 0.0]:
            fdbp, fTm, frip, sb, htot, _ = verify_exact("tm3", 3, 3.5, "TM", p0, [d0]*3, [ff0]*3, [g, g], [0.5, sh2, 0.5], 0.92, 1.12, M_check=14, nf=201)
            hits_tm3.append((sb["dbp_ex"], fdbp, fTm, frip, g, sh2, htot))
            print(f"  TM K=3 g={g:.2f} sh2={sh2:.1f} h={htot:.3f}: FULL={fdbp:6.3f} Tmin={fTm:.3f} rip={frip:.3f} | SUB={sb['dbp_ex']:6.3f}", flush=True)

    print("\n=== 3. Air-gap Scan for Si TE K=2 and K=3 on [0.82, 1.10] ===")
    pe, de, ffe = 0.6259, 0.2057, 0.4230
    for K, gs in [(2, [0.16, 0.22, 0.26, 0.32, 0.38, 0.46]), (3, [0.08, 0.12, 0.16, 0.20])]:
        for g in gs:
            if K * de + (K - 1) * g > 0.99: continue
            for sh2 in [0.5, 0.0]:
                sh = [0.5] * K
                if K >= 2: sh[1] = sh2
                fdbp, fTm, frip, sb, htot, _ = verify_exact(f"te{K}", K, 3.5, "TE", pe, [de]*K, [ffe]*K, [g]*(K-1), sh, 0.82, 1.10, M_check=12, nf=201)
                print(f"  TE K={K} g={g:.2f} sh2={sh2:.1f} h={htot:.3f}: FULL={fdbp:6.3f} Tmin={fTm:.3f} rip={frip:.3f} | SUB={sb['dbp_ex']:6.3f}", flush=True)

    print("\n=== 4. Strict Optimization of Champions (M_opt=12, M_ver=20) ===")
    winners = []
    # 1. Single-layer Si TM K=1!
    winners.append(polish_strict("Si_TM_K1_opt", 1, 3.5, "TM", 0.7542, [0.2758], [0.6617], [], [0.5], 0.91, 1.13, h_max=0.40, M_opt=12, M_ver=20, maxiter=180))
    # 2. Two-layer Si TM K=2! (pick best gap from scan)
    hits_tm2.sort(reverse=True)
    bg2, bsh2 = hits_tm2[0][4], hits_tm2[0][5]
    winners.append(polish_strict("Si_TM_K2_opt", 2, 3.5, "TM", 0.7542, [0.2758, 0.2758], [0.6617, 0.6617], [bg2], [0.5, bsh2], 0.92, 1.12, h_max=0.96, sym_layers=True, vary_shift=False, M_opt=12, M_ver=20, maxiter=200))
    winners.append(polish_strict("Si_TM_K2_shift", 2, 3.5, "TM", 0.7542, [0.2758, 0.2758], [0.6617, 0.6617], [0.25], [0.5, 0.0], 0.92, 1.12, h_max=0.96, sym_layers=False, vary_shift=True, M_opt=12, M_ver=20, maxiter=200))
    # 3. Three-layer Si TM K=3!
    if hits_tm3:
        hits_tm3.sort(reverse=True)
        bg3, bsh3 = hits_tm3[0][4], hits_tm3[0][5]
        winners.append(polish_strict("Si_TM_K3_opt", 3, 3.5, "TM", 0.7542, [0.2758]*3, [0.6617]*3, [bg3]*2, [0.5, bsh3, 0.5], 0.92, 1.12, h_max=0.97, sym_layers=True, vary_shift=False, M_opt=12, M_ver=20, maxiter=200))
    # 4. Two-layer Si TE K=2 (polish the 7.12 rad design!)
    winners.append(polish_strict("Si_TE_K2_opt", 2, 3.5, "TE", 0.6259, [0.2057, 0.2057], [0.4230, 0.4230], [0.2463], [0.5, 0.5], 0.80, 1.15, h_max=0.95, sym_layers=False, vary_shift=True, M_opt=12, M_ver=20, maxiter=220))
    winners.append(polish_strict("Si_TE_K2_sym", 2, 3.5, "TE", 0.6259, [0.2057, 0.2057], [0.4230, 0.4230], [0.2463], [0.5, 0.5], 0.81, 1.14, h_max=0.95, sym_layers=True, vary_shift=False, M_opt=12, M_ver=20, maxiter=180))
    # 5. Three-layer Si TE K=3!
    winners.append(polish_strict("Si_TE_K3_opt", 3, 3.5, "TE", 0.6259, [0.195]*3, [0.423]*3, [0.175]*2, [0.5, 0.5, 0.5], 0.84, 1.10, h_max=0.96, sym_layers=True, vary_shift=False, M_opt=12, M_ver=20, maxiter=200))
    # 6. Two-layer TiO2 TE K=2!
    winners.append(polish_strict("TiO2_TE_K2_opt", 2, 2.4, "TE", 0.7235, [0.3326, 0.3326], [0.3623, 0.3623], [0.2948], [0.5, 0.5], 0.82, 1.18, h_max=0.96, sym_layers=False, vary_shift=True, M_opt=12, M_ver=20, maxiter=220))
    # 7. Single-layer TiO2 TE K=1!
    winners.append(polish_strict("TiO2_TE_K1_opt", 1, 2.4, "TE", 0.778, [0.344], [0.35], [], [0.5], 0.89, 1.12, h_max=0.50, M_opt=12, M_ver=20, maxiter=160))

    with open("submission/PC-012845/jackpot_winners.json", "w") as f:
        json.dump({"winners": winners, "tm2_scan": hits_tm2, "tm3_scan": hits_tm3}, f, indent=2)
    print(f"\nDone in {time.time() - t0:.1f}s. Saved submission/PC-012845/jackpot_winners.json")


if __name__ == "__main__":
    main()
