#!/usr/bin/env python3
"""
1. Extend the ultra-clean 1-bar binary grating scan across d in [0.22, 0.95] (TE & TM, n=3.5 & 2.4).
2. Cascade K = 2, 3, 4 thin binary Si Huygens gratings (total h < 0.96 lam0) with thin air gaps
   and optimize (p, d_k, ff_k, gap_k, shift_k) using Nelder-Mead / Powell directly on the verified
   NumPy RCWA2D solver!
"""
import json
import time
import numpy as np
from scipy.optimize import minimize
import sys
sys.path.insert(0, "submission/PC-012845")
from rcwa2d import sweep_spectrum, evaluate_band_metrics


def scan_1bar_full(n_max, pol, ds, ps, fills, M=10):
    eps_hi = n_max**2
    hits = []
    for d in ds:
        for p in ps:
            f_hi = min(1.30, 0.96 / p)
            f_lo = 0.62
            if f_hi - f_lo < 0.15:
                continue
            fs = np.linspace(f_lo, f_hi, 181)
            ws = 2.0 * np.pi * fs
            for ff in fills:
                b = [0.0, 0.5 * (1.0 - ff) * p, 0.5 * (1.0 + ff) * p, p]
                lay = [{"d": d, "breaks": b, "eps": [1.0, eps_hi, 1.0]}]
                spec = sweep_spectrum(lay, p, M=M, omegas=ws, pol=pol)
                band = evaluate_band_metrics(spec, d, T_min=0.80, rho=0.10)
                if band["dbp_ex"] > 1.8:
                    fc = 0.5 * (band["w1"] + band["w2"]) / (2.0 * np.pi)
                    dr = d * fc
                    pr = p * fc
                    if dr < 0.99 and pr * (band["w2"] / (2.0 * np.pi * fc)) < 0.99:
                        tk = 2.0 * np.pi * dr * (n_max - 1.0)
                        ml = (np.pi / np.sqrt(3.0)) * dr * (n_max**2 - 1.0)
                        hits.append({
                            "d": float(dr), "p": float(pr), "ff": float(ff), "pol": pol, "n_max": n_max,
                            "dbp_ex": band["dbp_ex"], "dw_over_w0": float(band["dw"] / (2.0 * np.pi * fc)),
                            "f1": float(band["w1"] / (2.0 * np.pi * fc)), "f2": float(band["w2"] / (2.0 * np.pi * fc)),
                            "T_min": band["T_min"], "ripple": band["ripple"],
                            "ratio_tucker": float(band["dbp_ex"] / tk), "ratio_miller": float(band["dbp_ex"] / ml),
                            "tucker": float(tk), "miller": float(ml),
                        })
    hits.sort(key=lambda h: -h["dbp_ex"])
    return hits


def build_k_layer_stack(p, d_si, ff, d_gap, shift, n_max):
    """Build K-layer binary grating stack separated by air gaps. Total thickness = sum(d_si) + sum(d_gap)."""
    eps_hi = n_max**2
    layers = []
    K = len(d_si)
    for k in range(K):
        f = float(np.clip(ff[k], 0.05, 0.95))
        s = float(shift[k] % 1.0)
        a0 = (s - 0.5 * f) % 1.0
        a1 = (s + 0.5 * f) % 1.0
        if a0 < a1:
            b = [0.0, a0 * p, a1 * p, p]; e = [1.0, eps_hi, 1.0]
        else:
            b = [0.0, a1 * p, a0 * p, p]; e = [eps_hi, 1.0, eps_hi]
        nb = [b[0]]; ne = []
        for idx in range(len(e)):
            if b[idx + 1] - nb[-1] > 1e-4 * p:
                nb.append(b[idx + 1]); ne.append(e[idx])
        if len(ne) == 0:
            nb, ne = [0.0, p], [eps_hi]
        nb[-1] = p
        layers.append({"d": float(d_si[k]), "breaks": nb, "eps": ne})
        if k < K - 1 and d_gap[k] > 1e-4:
            layers.append({"d": float(d_gap[k]), "breaks": [0.0, p], "eps": [1.0]})
    return layers


def opt_cascade(K, n_max, pol, p0, d0, ff0, g0, f_lo, f_hi, h_max=0.95,
                z_sym=True, M_opt=10, n_f=141, maxiter=400, seed=0):
    """Optimize K cascaded 1-bar binary dielectric gratings strictly keeping h <= h_max and p < 0.97/f_hi."""
    p_max = 0.97 / f_hi
    ws = np.linspace(2.0 * np.pi * f_lo, 2.0 * np.pi * f_hi, n_f)
    dw = float(ws[-1] - ws[0])

    # Parameterize: p, d_si (K or ceil(K/2)), ff (K or ceil(K/2)), d_gap (K-1 or floor(K/2)), shifts (optional)
    m_d = (K + 1) // 2 if z_sym else K
    m_g = K // 2 if z_sym else K - 1
    rng = np.random.default_rng(seed)

    def unpack(x):
        p = 0.35 + (p_max - 0.35) / (1.0 + np.exp(-np.clip(x[0], -10, 10)))
        o = 1
        d_raw = np.exp(np.clip(x[o:o + m_d], -3.0, 2.0)); o += m_d
        ff_raw = 0.12 + 0.80 / (1.0 + np.exp(-np.clip(x[o:o + m_d], -10, 10))); o += m_d
        g_raw = np.exp(np.clip(x[o:o + m_g], -5.0, 1.5)) if m_g > 0 else np.array([]); o += m_g
        sh_raw = x[o:o + m_d] if not z_sym else np.full(m_d, 0.5)
        if z_sym:
            d_si = np.concatenate([d_raw[:-1], [d_raw[-1]], d_raw[:-1][::-1]]) if K % 2 == 1 else np.concatenate([d_raw, d_raw[::-1]])
            ff = np.concatenate([ff_raw[:-1], [ff_raw[-1]], ff_raw[:-1][::-1]]) if K % 2 == 1 else np.concatenate([ff_raw, ff_raw[::-1]])
            if K == 1:
                g = np.array([])
            elif K % 2 == 0:
                g = np.concatenate([g_raw[:-1], [g_raw[-1]], g_raw[:-1][::-1]])
            else:
                g = np.concatenate([g_raw, g_raw[::-1]])
            sh = np.full(K, 0.5)
        else:
            d_si, ff, g, sh = d_raw, ff_raw, g_raw, sh_raw
        # Scale d_si and g proportionally so total h = sum(d_si) + sum(g) <= h_max (target = h_max!)
        htot = float(np.sum(d_si) + np.sum(g))
        if htot > h_max:
            sc = h_max / htot
            d_si = d_si * sc
            g = g * sc
            htot = h_max
        return float(p), d_si, ff, g, sh, htot

    def inv_sig(v, lo, hi):
        t = np.clip((v - lo) / (hi - lo), 1e-3, 1 - 1e-3)
        return float(np.log(t / (1 - t)))

    x0_list = [inv_sig(min(p0, 0.99 * p_max), 0.35, p_max)]
    x0_list.extend([np.log(d) for d in d0[:m_d]])
    x0_list.extend([inv_sig(f, 0.12, 0.92) for f in ff0[:m_d]])
    x0_list.extend([np.log(max(1e-3, g)) for g in g0[:m_g]])
    if not z_sym:
        x0_list.extend([0.5] * m_d)
    x0 = np.array(x0_list, dtype=np.float64)

    def cost(x):
        p, d_si, ff, g, sh, htot = unpack(x)
        lays = build_k_layer_stack(p, d_si, ff, g, sh, n_max)
        spec = sweep_spectrum(lays, p, M_opt, ws, pol=pol)
        T = spec["T"]
        minT = float(np.min(T))
        t_v = np.maximum(0.0, 0.808 - T)
        if minT < 0.25:
            return 80.0 + 200.0 * float(np.mean(t_v**2)) + 150.0 * (0.808 - minT)**2
        phi = spec["phi"]; tau = spec["tau"]
        tav = float((phi[-1] - phi[0]) / dw)
        dbp = (tav - htot) * dw
        r_v = np.maximum(0.0, np.abs(tau - tav) / max(tav, 1e-6) - 0.095)
        pen = 100.0 * float(np.mean(t_v**2)) + 200.0 * float(np.max(t_v)**2)
        pen += 80.0 * float(np.mean(r_v**2)) + 180.0 * float(np.max(r_v)**2)
        return -dbp + pen

    # Evaluate initial + optimize
    best_x = x0.copy()
    best_c = cost(x0)
    res = minimize(cost, x0, method="Nelder-Mead", options={"maxiter": maxiter, "xatol": 1e-3, "fatol": 1e-3})
    if res.fun < best_c:
        best_c, best_x = res.fun, res.x
    p, d_si, ff, g, sh, htot = unpack(best_x)
    lays = build_k_layer_stack(p, d_si, ff, g, sh, n_max)
    ws_v = np.linspace(2.0 * np.pi * f_lo, 2.0 * np.pi * f_hi, 401)
    spec = sweep_spectrum(lays, p, M_opt + 6, ws_v, pol=pol)
    sb = evaluate_band_metrics(spec, htot, 0.80, 0.10)
    ftav = float((spec["phi"][-1] - spec["phi"][0]) / (ws_v[-1] - ws_v[0]))
    frip = float(np.max(np.abs(spec["tau"] - ftav)) / max(ftav, 1e-9))
    fTmin = float(np.min(spec["T"]))
    fdbp = float((ftav - htot) * (ws_v[-1] - ws_v[0]))
    return {
        "K": K, "n_max": n_max, "pol": pol, "z_sym": z_sym, "p": p, "h": htot,
        "d_si": d_si.tolist(), "ff": ff.tolist(), "d_gap": g.tolist(), "shift": sh.tolist(),
        "f_lo": f_lo, "f_hi": f_hi, "M_ver": M_opt + 6,
        "full_dbp": fdbp, "full_Tmin": fTmin, "full_rip": frip,
        "full_feas": bool(fTmin >= 0.80 and frip <= 0.10),
        "subband": sb, "layers": lays,
    }


def main():
    t0 = time.time()
    print("=== 1. Full-thickness 1-bar Binary Grating Scan (M=10) ===")
    all_1bar = {}
    for nm in [3.5, 2.4]:
        for pol in ["TE", "TM"]:
            ds = np.linspace(0.24, 0.92, 13)
            ps = [0.48, 0.56, 0.64, 0.72, 0.80]
            fills = [0.25, 0.35, 0.45, 0.55, 0.65, 0.75, 0.85]
            hits = scan_1bar_full(nm, pol, ds, ps, fills, M=10)
            all_1bar[f"n{nm}_{pol}"] = hits[:20]
            print(f"\n  n={nm} {pol}: {len(hits)} hits (DBP>1.8). Top 6:")
            for h in hits[:6]:
                print(f"    d={h['d']:.3f} p={h['p']:.3f} ff={h['ff']:.2f} | DBP={h['dbp_ex']:6.3f} rad "
                      f"(dw/w0={h['dw_over_w0']:.3f}, Tmin={h['T_min']:.3f}, rip={h['ripple']:.3f}) "
                      f"| /Tuck={h['ratio_tucker']:.2f} /Mill={h['ratio_miller']:.2f}", flush=True)

    print("\n=== 2. Cascaded K-layer Thin Huygens Binary Gratings (h <= 0.95 lam0) ===")
    casc_res = []
    # Seed from our already-found awesome thin Si Huygens gratings!
    configs = [
        # (label, K, n_max, pol, p0, d0, ff0, g0, f_lo, f_hi, h_max, z_sym)
        ("Si_TM_K2_a", 2, 3.5, "TM", 0.76, [0.26, 0.26], [0.60, 0.60], [0.10], 0.98, 1.18, 0.95, True),
        ("Si_TM_K2_b", 2, 3.5, "TM", 0.76, [0.28, 0.28], [0.65, 0.65], [0.20], 0.86, 1.12, 0.95, True),
        ("Si_TM_K2_c", 2, 3.5, "TM", 0.70, [0.26, 0.26], [0.60, 0.72], [0.12], 0.95, 1.18, 0.95, False),
        ("Si_TM_K3_a", 3, 3.5, "TM", 0.76, [0.24, 0.24, 0.24], [0.60, 0.60, 0.60], [0.08, 0.08], 0.94, 1.16, 0.95, True),
        ("Si_TM_K3_b", 3, 3.5, "TM", 0.70, [0.22, 0.24, 0.22], [0.65, 0.70, 0.65], [0.10, 0.10], 0.90, 1.16, 0.95, True),
        ("Si_TM_K3_c", 3, 3.5, "TM", 0.64, [0.24, 0.24, 0.24], [0.60, 0.70, 0.65], [0.09, 0.09], 0.94, 1.22, 0.95, False),
        ("Si_TM_K4_a", 4, 3.5, "TM", 0.64, [0.18, 0.18, 0.18, 0.18], [0.60, 0.65, 0.65, 0.60], [0.06, 0.06, 0.06], 0.94, 1.20, 0.95, True),
        ("Si_TE_K2_a", 2, 3.5, "TE", 0.64, [0.22, 0.22], [0.40, 0.40], [0.14], 0.80, 1.15, 0.95, True),
        ("Si_TE_K3_a", 3, 3.5, "TE", 0.64, [0.20, 0.20, 0.20], [0.40, 0.45, 0.40], [0.10, 0.10], 0.80, 1.15, 0.95, True),
        ("Si_TE_K4_a", 4, 3.5, "TE", 0.58, [0.16, 0.16, 0.16, 0.16], [0.42, 0.48, 0.48, 0.42], [0.08, 0.08, 0.08], 0.86, 1.24, 0.95, True),
        ("TiO2_TE_K2", 2, 2.4, "TE", 0.68, [0.32, 0.32], [0.35, 0.35], [0.15], 0.80, 1.20, 0.95, True),
    ]
    for label, K, nm, pol, p0, d0, ff0, g0, flo, fhi, hmax, zsym in configs:
        r = opt_cascade(K, nm, pol, p0, d0, ff0, g0, flo, fhi, h_max=hmax, z_sym=zsym,
                        M_opt=10, n_f=101, maxiter=250)
        r["label"] = label
        casc_res.append(r)
        sb = r["subband"]
        tk = 2 * np.pi * r["h"] * (nm - 1)
        ml = (np.pi / np.sqrt(3)) * r["h"] * (nm**2 - 1)
        print(f"  {label:11s} h={r['h']:.3f} p={r['p']:.3f} | FULL: DBP={r['full_dbp']:6.3f} Tmin={r['full_Tmin']:.3f} rip={r['full_rip']:.3f} ok={r['full_feas']} "
              f"| SUB: DBP={sb['dbp_ex']:6.3f} dw={sb.get('dw',0)/(2*np.pi):.3f} | /Tuck={sb['dbp_ex']/tk:.2f} /Mill={sb['dbp_ex']/ml:.2f}", flush=True)

    with open("submission/PC-012845/cascade_and_1bar.json", "w") as f:
        json.dump({"scan_1bar": all_1bar, "cascades": casc_res}, f, indent=2)
    print(f"\nDone in {time.time() - t0:.1f}s. Saved submission/PC-012845/cascade_and_1bar.json")


if __name__ == "__main__":
    main()
