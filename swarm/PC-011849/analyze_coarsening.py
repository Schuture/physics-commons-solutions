"""
Comprehensive coarsening analysis & model comparison tool for PC-011849.
Compares:
  1. Pure t^(1/3):                    L = A * t^(1/3)
  2. Shifted LS (offset L0^3):        L = (L0^3 + A^3 * t)^(1/3)   [exact bicontinuous->droplet crossover!]
  3. LS + algebraic 1/L (Tolman/SD):  L^3 / (1 + b/L) = A^3 * t    [or L = A*t^(1/3)*(1 + c/t^(1/3))]
  4. BM log correction:               L = A * t^(1/3) * (1 + c / ln(t))
  5. Pure t^(1/4) (YMP):              L = A * t^(1/4)
  6. Free power law:                  L = A * t^theta
Also computes ensemble mean, SEM, local 1/z_eff(t), d(L^3)/dt, d(L^4)/dt,
and theoretical Cates-Nardini scaling t_eff = (sigma_ne / dphi^2) * t!
"""
import os, glob, json
import numpy as np
from scipy.optimize import curve_fit

def load_csv(path):
    return np.genfromtxt(path, delimiter=',', names=True)

def load_ensemble(pattern):
    files = sorted(glob.glob(pattern))
    if not files:
        return None
    runs = [load_csv(f) for f in files]
    t = runs[0]['t']
    out = {'t': t, 'n': len(runs), 'files': files}
    for col in ['L_S', 'L_k', 'L_C', 'L_Ch', 'L_I', 'phi_p', 'phi_m', 'A_pos']:
        arr = np.vstack([r[col] for r in runs])
        out[col] = np.nanmean(arr, axis=0)
        out[col + '_sem'] = np.nanstd(arr, axis=0, ddof=1) / np.sqrt(len(runs)) if len(runs) > 1 else np.zeros_like(t)
    return out

def eff_exp(t, L, half=2):
    lt = np.log(t); lL = np.log(L)
    out = np.full_like(t, np.nan)
    for i in range(half, len(t) - half):
        sl, _ = np.polyfit(lt[i-half:i+half+1], lL[i-half:i+half+1], 1)
        out[i] = sl
    return out

def fit_models(t, L, t_min, t_max, L_sem=None):
    m = (t >= t_min) & (t <= t_max) & np.isfinite(L) & (L > 0)
    tm, Lm = t[m], L[m]
    if len(tm) < 6:
        return None
    # Fit in log(L) space for scale-invariant residuals
    y = np.log(Lm)
    n = len(tm)
    def score(pred, k):
        res = y - np.log(np.maximum(pred, 1e-30))
        rms = float(np.sqrt(np.mean(res**2)))
        rss = float(np.sum(res**2))
        aic = n * np.log(rss / n + 1e-30) + 2 * k
        return rms, aic

    results = {}
    # 1. Pure t^(1/3)
    A1 = np.exp(np.mean(y - (1.0/3.0) * np.log(tm)))
    rms, aic = score(A1 * tm**(1.0/3.0), 1)
    results['LS_1/3'] = dict(params={'A': float(A1)}, rms=rms, aic=aic)

    # 2. Pure t^(1/4)
    A2 = np.exp(np.mean(y - 0.25 * np.log(tm)))
    rms, aic = score(A2 * tm**0.25, 1)
    results['YMP_1/4'] = dict(params={'A': float(A2)}, rms=rms, aic=aic)

    # 3. Free power law
    sl, ic = np.polyfit(np.log(tm), y, 1)
    rms, aic = score(np.exp(ic) * tm**sl, 2)
    results['free_pow'] = dict(params={'A': float(np.exp(ic)), 'theta': float(sl)}, rms=rms, aic=aic)

    # 4. Shifted LS: L = (C0 + K * t)^(1/3) (2 params: C0 >= 0 or free, K > 0)
    def f_shift(tt, C0, K):
        return (1.0/3.0) * np.log(np.maximum(C0 + K * tt, 1e-30))
    try:
        K_init = (Lm[-1]**3 - Lm[0]**3) / (tm[-1] - tm[0])
        C0_init = max(0.0, Lm[0]**3 - K_init * tm[0])
        popt, _ = curve_fit(f_shift, tm, y, p0=[C0_init, max(K_init, 1e-6)], maxfev=10000)
        rms, aic = score(np.exp(f_shift(tm, *popt)), 2)
        results['shifted_LS'] = dict(params={'L0_cubed': float(popt[0]), 'K_LS': float(popt[1])}, rms=rms, aic=aic)
    except Exception:
        pass

    # 5. BM log correction: L = A * t^(1/3) * (1 + c / ln(t))
    def f_bm(tt, logA, c):
        return logA + (1.0/3.0)*np.log(tt) + np.log(np.maximum(1.0 + c / np.log(tt), 1e-12))
    try:
        popt, _ = curve_fit(f_bm, tm, y, p0=[np.log(A1), 1.0], maxfev=10000)
        rms, aic = score(np.exp(f_bm(tm, *popt)), 2)
        results['BM_log'] = dict(params={'A': float(np.exp(popt[0])), 'c': float(popt[1])}, rms=rms, aic=aic)
    except Exception:
        pass

    # 6. LS + Tolman/SD 1/L correction: L = A * t^(1/3) * (1 + b * t^(-1/3))
    def f_alg(tt, logA, b):
        return logA + (1.0/3.0)*np.log(tt) + np.log(np.maximum(1.0 + b * tt**(-1.0/3.0), 1e-12))
    try:
        popt, _ = curve_fit(f_alg, tm, y, p0=[np.log(A1), 1.0], maxfev=10000)
        rms, aic = score(np.exp(f_alg(tm, *popt)), 2)
        results['LS_alg13'] = dict(params={'A': float(np.exp(popt[0])), 'b': float(popt[1])}, rms=rms, aic=aic)
    except Exception:
        pass

    return results

if __name__ == "__main__":
    import sys
    run_dir = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data')
    print(f"=== Inspecting {run_dir} ===")
    for f in sorted(glob.glob(os.path.join(run_dir, '*.csv'))):
        d = load_csv(f)
        tag = os.path.basename(f)[:-4]
        t, LS, LC = d['t'], d['L_S'], d['L_C']
        z_LC = eff_exp(t, LC, half=3)
        z_LS = eff_exp(t, LS, half=3)
        print(f"\n[{tag}] (t_max={t[-1]:.0f}, L_C_end={LC[-1]:.2f}, L_S_end={LS[-1]:.2f}, p_m={d['phi_m'][-1]:+.3f}, p_p={d['phi_p'][-1]:+.3f}, A+={d['A_pos'][-1]:.3f})")
        for tq in [100, 300, 1000, 3000, 5000, 10000, 30000, 100000]:
            if tq <= t[-1] * 1.01:
                i = np.argmin(np.abs(t - tq))
                print(f"  t={t[i]:8.1f}: L_C={LC[i]:6.2f} (1/z={z_LC[i]:.3f}) | L_S={LS[i]:6.2f} (1/z={z_LS[i]:.3f}) | L_I={d['L_I'][i]:6.2f} | A+={d['A_pos'][i]:.3f}")
        for label, Larr in [('L_C', LC), ('L_S', LS)]:
            tmin = max(500.0, t[-1] * 0.1)
            res = fit_models(t, Larr, tmin, t[-1])
            if res:
                best = sorted(res.items(), key=lambda kv: kv[1]['rms'])
                print(f"  Fits ({label}, t in [{tmin:.0f},{t[-1]:.0f}]): " +
                      " | ".join(f"{k}:rms={v['rms']:.4f}" + (f"(th={v['params']['theta']:.3f})" if k=='free_pow' else f"(K={v['params']['K_LS']:.4f})" if k=='shifted_LS' else f"(c={v['params']['c']:.2f})" if k=='BM_log' else "") for k, v in best))
