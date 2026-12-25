#!/usr/bin/env python3
"""
Fast focused optimization & polish of the winning K=1, 2, 3, 4 cascaded
1-bar binary air/dielectric Huygens gratings (total h < lambda_0, p < lambda_min):
  - First runs fast 1D/2D physics scans over air-gap g and scale for K=2, 3, 4
    (zero wasted iterations in Fano minefields!).
  - Then polishes the top candidates strictly enforcing T_min >= 0.805, rip <= 0.097
    at M=12..16 and checks strictly on 401 freqs at M=18!
  - All lengths strictly rescaled so band center lambda_0 = 1, h < 1, p < lam_min.
"""
import json
import time
import numpy as np
from scipy.optimize import minimize
import sys
sys.path.insert(0, "submission/PC-012845")
from rcwa2d import sweep_spectrum, evaluate_band_metrics
from cascade_and_1bar import build_k_layer_stack


def quick_eval(K, n_max, pol, p, d_si, ff, g, f_lo, f_hi, M=10, n_f=141):
    htot = float(np.sum(d_si) + np.sum(g))
    lays = build_k_layer_stack(p, d_si, ff, g, [0.5] * K, n_max)
    ws = np.linspace(2.0 * np.pi * f_lo, 2.0 * np.pi * f_hi, n_f)
    spec = sweep_spectrum(lays, p, M, ws, pol=pol)
    sb = evaluate_band_metrics(spec, htot, 0.80, 0.10)
    ftav = float((spec["phi"][-1] - spec["phi"][0]) / (ws[-1] - ws[0]))
    frip = float(np.max(np.abs(spec["tau"] - ftav)) / max(ftav, 1e-9))
    fTmin = float(np.min(spec["T"]))
    fdbp = float((ftav - htot) * (ws[-1] - ws[0]))
    return fdbp, fTmin, frip, sb, htot, lays


def polish_sym_k(label, K, n_max, pol, p0, d0, ff0, g0, f_lo, f_hi,
                 h_max=0.96, allow_chirp=True, M_opt=10, M_pol=14, maxiter1=160, maxiter2=120):
    """Polish z-symmetric K-layer 1-bar binary grating with fixed h <= h_max."""
    p_max = 0.97 / f_hi
    ws = np.linspace(2.0 * np.pi * f_lo, 2.0 * np.pi * f_hi, 111)
    dw = float(ws[-1] - ws[0])
    # Symmetry: if not allow_chirp, all d equal, all ff equal, all g equal (only 4 vars!)
    if allow_chirp:
        m_d = (K + 1) // 2
        m_g = max(0, K // 2)
    else:
        m_d = 1
        m_g = 1 if K > 1 else 0

    def inv_sig(v, lo, hi):
        t = np.clip((v - lo) / (hi - lo), 1e-3, 1 - 1e-3)
        return float(np.log(t / (1 - t)))

    def unpack(x):
        p = 0.40 + (p_max - 0.40) / (1.0 + np.exp(-np.clip(x[0], -10, 10)))
        o = 1
        dr = np.exp(np.clip(x[o:o + m_d], -2.5, 1.5)); o += m_d
        fr = 0.12 + 0.80 / (1.0 + np.exp(-np.clip(x[o:o + m_d], -10, 10))); o += m_d
        gr = np.exp(np.clip(x[o:o + m_g], -3.5, 1.0)) if m_g > 0 else np.array([])
        if not allow_chirp:
            d_si = np.full(K, dr[0])
            ff = np.full(K, fr[0])
            g = np.full(K - 1, gr[0]) if K > 1 else np.array([])
        else:
            d_si = np.concatenate([dr[:-1], [dr[-1]], dr[:-1][::-1]]) if K % 2 == 1 else np.concatenate([dr, dr[::-1]])
            ff = np.concatenate([fr[:-1], [fr[-1]], fr[:-1][::-1]]) if K % 2 == 1 else np.concatenate([fr, fr[::-1]])
            if K == 1:
                g = np.array([])
            elif K % 2 == 0:
                g = np.concatenate([gr[:-1], [gr[-1]], gr[:-1][::-1]])
            else:
                g = np.concatenate([gr, gr[::-1]])
        htot = float(np.sum(d_si) + np.sum(g))
        if htot > h_max:
            sc = h_max / htot
            d_si = d_si * sc
            g = g * sc
            htot = h_max
        return float(p), d_si, ff, g, htot

    # Also allow optimizing band edges [f1, f2] via slight shift/shrink? Keep fixed first, then extract best subband!
    x0 = [inv_sig(min(p0, 0.99 * p_max), 0.40, p_max)]
    x0 += [np.log(d0[i]) for i in range(m_d)]
    x0 += [inv_sig(ff0[i], 0.12, 0.92) for i in range(m_d)]
    x0 += [np.log(max(0.03, g0[i])) for i in range(m_g)]
    x0 = np.array(x0, dtype=np.float64)

    def make_cost(M_c, T_t=0.808, r_t=0.095):
        def cost(x):
            p, d_si, ff, g, htot = unpack(x)
            lays = build_k_layer_stack(p, d_si, ff, g, [0.5] * K, n_max)
            spec = sweep_spectrum(lays, p, M_c, ws, pol=pol)
            T = spec["T"]; minT = float(np.min(T))
            t_v = np.maximum(0.0, T_t - T)
            if minT < 0.35:
                return 60.0 + 180.0 * float(np.mean(t_v**2)) + 120.0 * (T_t - minT)**2
            phi = spec["phi"]; tau = spec["tau"]
            tav = float((phi[-1] - phi[0]) / dw)
            dbp = (tav - htot) * dw
            r_arr = np.abs(tau - tav) / max(tav, 1e-6)
            r_v = np.maximum(0.0, r_arr - r_t)
            pen = 120.0 * float(np.mean(t_v**2)) + 260.0 * float(np.max(t_v)**2)
            pen += 90.0 * float(np.mean(r_v**2)) + 240.0 * float(np.max(r_v)**2)
            return -dbp + pen
        return cost

    r1 = minimize(make_cost(M_opt, 0.812, 0.093), x0, method="Nelder-Mead",
                  options={"maxiter": maxiter1, "xatol": 2e-3, "fatol": 2e-3})
    r2 = minimize(make_cost(M_pol, 0.805, 0.097), r1.x, method="Nelder-Mead",
                  options={"maxiter": maxiter2, "xatol": 8e-4, "fatol": 8e-4})

    # Verify at M_pol+4 on 401 freqs over slightly wider window to grab maximal feasible subband!
    p, d_si, ff, g, htot = unpack(r2.x)
    lays = build_k_layer_stack(p, d_si, ff, g, [0.5] * K, n_max)
    f_wlo = max(0.55, f_lo - 0.08)
    f_whi = min(0.985 / p, f_hi + 0.08)
    ws_v = np.linspace(2.0 * np.pi * f_wlo, 2.0 * np.pi * f_whi, 501)
    M_v = M_pol + 4
    spec = sweep_spectrum(lays, p, M_v, ws_v, pol=pol)
    sb = evaluate_band_metrics(spec, htot, 0.80, 0.10)
    # Also evaluate original fixed window
    ws_f = np.linspace(2.0 * np.pi * f_lo, 2.0 * np.pi * f_hi, 301)
    spec_f = sweep_spectrum(lays, p, M_v, ws_f, pol=pol)
    ftav = float((spec_f["phi"][-1] - spec_f["phi"][0]) / dw)
    frip = float(np.max(np.abs(spec_f["tau"] - ftav)) / max(ftav, 1e-9))
    fTmin = float(np.min(spec_f["T"]))
    fdbp = float((ftav - htot) * dw)
    tk = 2 * np.pi * htot * (n_max - 1)
    ml = (np.pi / np.sqrt(3)) * htot * (n_max**2 - 1)
    print(f"  [{label:14s}] h={htot:.4f} p={p:.4f} | FULL: DBP={fdbp:6.3f} Tmin={fTmin:.3f} rip={frip:.3f} "
          f"| SUB: DBP={sb['dbp_ex']:6.3f} f=[{sb.get('w1',0)/(2*np.pi):.3f},{sb.get('w2',0)/(2*np.pi):.3f}] "
          f"Tmin={sb.get('T_min',0):.3f} rip={sb.get('ripple',0):.3f} | /Tuck={sb['dbp_ex']/tk:.2f} /Mill={sb['dbp_ex']/ml:.2f}", flush=True)
    return {
        "label": label, "K": K, "n_max": n_max, "pol": pol, "p": p, "h": htot,
        "d_si": d_si.tolist(), "ff": ff.tolist(), "d_gap": g.tolist(), "layers": lays,
        "f_lo": f_lo, "f_hi": f_hi, "M_ver": M_v,
        "full_dbp": fdbp, "full_Tmin": fTmin, "full_rip": frip,
        "full_feas": bool(fTmin >= 0.80 and frip <= 0.10),
        "subband": sb,
        "allow_chirp": allow_chirp,
    }


def main():
    t0 = time.time()
    print("=== 1. Fast Gap/Scale Scan for K=2, 3, 4 Cascades (M=10) ===")
    # A. Si TE: base element p=0.626, d_si=0.206, ff=0.423 (gave 7.12 rad at K=2, g=0.246!)
    print("  -- Si TE K=3 gap scan (d_si=0.18..0.22, p=0.626, ff=0.423) --")
    best_te3 = []
    for d1 in [0.16, 0.18, 0.20]:
        for g1 in [0.14, 0.18, 0.21, 0.24]:
            if 3 * d1 + 2 * g1 > 0.99:
                continue
            for ff in [0.40, 0.44]:
                sc = d1 / 0.206
                # scale p too? test unscaled and mildly scaled!
                for pm in [0.626, 0.626 * (0.5 + 0.5 * sc)]:
                    flo, fhi = 0.78, min(1.25, 0.96 / pm)
                    fdbp, fTm, frip, sb, htot, _ = quick_eval(3, 3.5, "TE", pm, [d1]*3, [ff]*3, [g1]*2, flo, fhi, M=10)
                    if sb["dbp_ex"] > 5.0 or (fTm > 0.65 and frip < 0.6):
                        best_te3.append((sb["dbp_ex"], fdbp, fTm, frip, d1, g1, ff, pm, htot, sb.get("w1",0)/(2*np.pi), sb.get("w2",0)/(2*np.pi)))
    best_te3.sort(reverse=True)
    for rec in best_te3[:6]:
        print(f"    d={rec[4]:.2f} g={rec[5]:.2f} ff={rec[6]:.2f} p={rec[7]:.3f} h={rec[8]:.3f} -> SUB={rec[0]:.2f} [{rec[9]:.3f},{rec[10]:.3f}] FULL={rec[1]:.2f} Tmin={rec[2]:.3f} rip={rec[3]:.3f}", flush=True)

    # B. Si TE K=4 gap scan (d_si=0.14..0.17, p=0.58..0.68, ff=0.40..0.48)
    print("  -- Si TE K=4 gap scan --")
    best_te4 = []
    for d1 in [0.13, 0.145, 0.16]:
        for g1 in [0.10, 0.13, 0.16]:
            if 4 * d1 + 3 * g1 > 0.99:
                continue
            for ff in [0.40, 0.45]:
                for pm in [0.60, 0.66]:
                    flo, fhi = 0.85, min(1.30, 0.96 / pm)
                    fdbp, fTm, frip, sb, htot, _ = quick_eval(4, 3.5, "TE", pm, [d1]*4, [ff]*4, [g1]*3, flo, fhi, M=10)
                    if sb["dbp_ex"] > 5.0 or (fTm > 0.65 and frip < 0.6):
                        best_te4.append((sb["dbp_ex"], fdbp, fTm, frip, d1, g1, ff, pm, htot, sb.get("w1",0)/(2*np.pi), sb.get("w2",0)/(2*np.pi)))
    best_te4.sort(reverse=True)
    for rec in best_te4[:6]:
        print(f"    d={rec[4]:.3f} g={rec[5]:.2f} ff={rec[6]:.2f} p={rec[7]:.3f} h={rec[8]:.3f} -> SUB={rec[0]:.2f} [{rec[9]:.3f},{rec[10]:.3f}] FULL={rec[1]:.2f} Tmin={rec[2]:.3f} rip={rec[3]:.3f}", flush=True)

    # C. Si TM K=2 and K=3 gap scan (base p=0.64..0.77, d=0.22..0.28, ff=0.60..0.75)
    print("  -- Si TM K=2,3 gap scan --")
    best_tm = []
    for K, ds_l, gs_l in [(2, [0.25, 0.275], [0.20, 0.28, 0.36, 0.42]),
                          (3, [0.19, 0.22, 0.25], [0.12, 0.16, 0.20])]:
        for d1 in ds_l:
            for g1 in gs_l:
                if K * d1 + (K - 1) * g1 > 0.99:
                    continue
                for ff in [0.64, 0.72]:
                    for pm in [0.64, 0.72, 0.77]:
                        flo, fhi = 0.84, min(1.22, 0.96 / pm)
                        if fhi - flo < 0.12:
                            continue
                        fdbp, fTm, frip, sb, htot, _ = quick_eval(K, 3.5, "TM", pm, [d1]*K, [ff]*K, [g1]*(K-1), flo, fhi, M=10)
                        if sb["dbp_ex"] > 5.0 or (fTm > 0.65 and frip < 0.6):
                            best_tm.append((sb["dbp_ex"], K, fdbp, fTm, frip, d1, g1, ff, pm, htot, sb.get("w1",0)/(2*np.pi), sb.get("w2",0)/(2*np.pi)))
    best_tm.sort(reverse=True)
    for rec in best_tm[:8]:
        print(f"    K={rec[1]} d={rec[5]:.3f} g={rec[6]:.2f} ff={rec[7]:.2f} p={rec[8]:.3f} h={rec[9]:.3f} -> SUB={rec[0]:.2f} [{rec[10]:.3f},{rec[11]:.3f}] FULL={rec[2]:.2f} Tmin={rec[3]:.3f} rip={rec[4]:.3f}", flush=True)

    # D. TiO2 TE K=3 scan (base p=0.72, d=0.25..0.32, ff=0.35)
    print("  -- TiO2 TE K=3 gap scan --")
    best_ti = []
    for d1 in [0.22, 0.25, 0.28]:
        for g1 in [0.08, 0.12, 0.16]:
            if 3 * d1 + 2 * g1 > 0.99:
                continue
            for ff in [0.35, 0.42]:
                for pm in [0.68, 0.74]:
                    flo, fhi = 0.78, min(1.25, 0.96 / pm)
                    fdbp, fTm, frip, sb, htot, _ = quick_eval(3, 2.4, "TE", pm, [d1]*3, [ff]*3, [g1]*2, flo, fhi, M=10)
                    if sb["dbp_ex"] > 3.5 or (fTm > 0.70 and frip < 0.5):
                        best_ti.append((sb["dbp_ex"], fdbp, fTm, frip, d1, g1, ff, pm, htot, sb.get("w1",0)/(2*np.pi), sb.get("w2",0)/(2*np.pi)))
    best_ti.sort(reverse=True)
    for rec in best_ti[:5]:
        print(f"    d={rec[4]:.2f} g={rec[5]:.2f} ff={rec[6]:.2f} p={rec[7]:.3f} h={rec[8]:.3f} -> SUB={rec[0]:.2f} [{rec[9]:.3f},{rec[10]:.3f}] FULL={rec[1]:.2f} Tmin={rec[2]:.3f} rip={rec[3]:.3f}", flush=True)

    print("\n=== 2. Polishing Winners Strictly (T>=0.805, rip<=0.097) ===")
    polished = []
    # 1. Known winners from task-219
    polished.append(polish_sym_k("Si_TE_K2_unif", 2, 3.5, "TE", 0.6258, [0.2058]*2, [0.4231]*2, [0.2459], 0.80, 1.15, h_max=0.95, allow_chirp=False))
    polished.append(polish_sym_k("Si_TE_K2_wide", 2, 3.5, "TE", 0.6258, [0.2058]*2, [0.4231]*2, [0.2459], 0.76, 1.18, h_max=0.95, allow_chirp=False))
    polished.append(polish_sym_k("Si_TM_K2_unif", 2, 3.5, "TM", 0.7677, [0.2697]*2, [0.6394]*2, [0.4041], 0.86, 1.12, h_max=0.96, allow_chirp=False))
    polished.append(polish_sym_k("TiO2_TE_K2_un", 2, 2.4, "TE", 0.7222, [0.3255]*2, [0.3645]*2, [0.2990], 0.80, 1.20, h_max=0.96, allow_chirp=False))
    polished.append(polish_sym_k("TiO2_TE_K2_ch", 2, 2.4, "TE", 0.7222, [0.3255]*2, [0.3645]*2, [0.2990], 0.80, 1.20, h_max=0.96, allow_chirp=True))

    # 2. Polish top K=3, K=4 TE seeds found above
    if best_te3:
        b = best_te3[0]
        polished.append(polish_sym_k("Si_TE_K3_unif", 3, 3.5, "TE", b[7], [b[4]]*3, [b[6]]*3, [b[5]]*2, b[9], b[10], h_max=0.96, allow_chirp=False))
        polished.append(polish_sym_k("Si_TE_K3_chirp", 3, 3.5, "TE", b[7], [b[4]]*3, [b[6]]*3, [b[5]]*2, max(0.78, b[9]-0.03), min(1.22, b[10]+0.03), h_max=0.96, allow_chirp=True))
    if best_te4:
        b = best_te4[0]
        polished.append(polish_sym_k("Si_TE_K4_unif", 4, 3.5, "TE", b[7], [b[4]]*4, [b[6]]*4, [b[5]]*3, b[9], b[10], h_max=0.96, allow_chirp=False))
        polished.append(polish_sym_k("Si_TE_K4_chirp", 4, 3.5, "TE", b[7], [b[4]]*4, [b[6]]*4, [b[5]]*3, max(0.82, b[9]-0.02), min(1.26, b[10]+0.02), h_max=0.96, allow_chirp=True))
    if best_tm:
        # polish best K=3 if present, else best K=2
        b_tm3 = [r for r in best_tm if r[1] == 3]
        if b_tm3:
            b = b_tm3[0]
            polished.append(polish_sym_k("Si_TM_K3_unif", 3, 3.5, "TM", b[8], [b[5]]*3, [b[7]]*3, [b[6]]*2, b[10], b[11], h_max=0.96, allow_chirp=False))
            polished.append(polish_sym_k("Si_TM_K3_chirp", 3, 3.5, "TM", b[8], [b[5]]*3, [b[7]]*3, [b[6]]*2, max(0.82, b[10]-0.02), min(1.22, b[11]+0.02), h_max=0.96, allow_chirp=True))
        b = best_tm[0]
        if b[1] == 2:
            polished.append(polish_sym_k("Si_TM_K2_best", 2, 3.5, "TM", b[8], [b[5]]*2, [b[7]]*2, [b[6]], b[10], b[11], h_max=0.96, allow_chirp=False))
    if best_ti:
        b = best_ti[0]
        polished.append(polish_sym_k("TiO2_TE_K3_un", 3, 2.4, "TE", b[7], [b[4]]*3, [b[6]]*3, [b[5]]*2, b[9], b[10], h_max=0.96, allow_chirp=False))

    with open("submission/PC-012845/polished_cascades.json", "w") as f:
        json.dump({"polished": polished, "best_te3": best_te3[:10], "best_te4": best_te4[:10],
                   "best_tm": best_tm[:10], "best_ti": best_ti[:10]}, f, indent=2)
    print(f"\nDone in {time.time() - t0:.1f}s. Saved submission/PC-012845/polished_cascades.json")


if __name__ == "__main__":
    main()
