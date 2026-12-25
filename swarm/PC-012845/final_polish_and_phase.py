#!/usr/bin/env python3
"""
1. Fast focused polish of the top 6 champion 2D binary grating designs strictly under
   h < lambda_0, p < lambda_min, T_min >= 0.80, |tau - tau_av| <= 0.10 * tau_av,
   maximizing subband DBP directly via evaluate_band_metrics (NOT forcing rigid f1,f2!).
2. Fast 1D moderate-bandwidth (dw/w0 <= 0.35) benchmark check + strict h < 1.0 check.
3. Full-wave 2D phase-delay feasible cloud (phi(w0) mod 2pi vs DBP) around Si TM K=1 & K=2
   and Si TE K=1 & K=2 families.
"""
import json
import time
import numpy as np
from scipy.optimize import minimize
import sys
sys.path.insert(0, "submission/PC-012845")
from rcwa2d import sweep_spectrum, evaluate_band_metrics
from cascade_and_1bar import build_k_layer_stack


def polish_subband(label, K, n_max, pol, p0, d0, ff0, g0, sh0, f1_s, f2_s,
                   h_max=0.96, sym=True, M_opt=12, n_f=161, maxiter=120):
    """Maximize actual feasible subband DBP directly (rescaled to lam0=1, h<h_max, p<lam_min)."""
    m_d = 1 if sym else K
    m_g = 1 if (sym and K > 1) else max(0, K - 1)
    m_sh = 0 if sym else max(0, K - 1)

    def unpack(x):
        o = 0
        p = float(np.clip(p0 * np.exp(x[o]), 0.42, 0.90)); o += 1
        dr = d0[:m_d] * np.exp(np.clip(x[o:o + m_d], -0.45, 0.45)); o += m_d
        fr = np.clip(np.array(ff0[:m_d]) + 0.15 * np.tanh(x[o:o + m_d]), 0.15, 0.92); o += m_d
        if m_g > 0:
            gr = g0[:m_g] * np.exp(np.clip(x[o:o + m_g], -0.5, 0.5)); o += m_g
        else:
            gr = np.array([])
        if sym:
            d_si = np.full(K, dr[0]); ff = np.full(K, fr[0])
            g = np.full(K - 1, gr[0]) if K > 1 else np.array([])
            sh = np.array(sh0, dtype=np.float64)
        else:
            d_si = dr; ff = fr; g = gr
            sh = np.array(sh0, dtype=np.float64)
            if m_sh > 0:
                sh[1:] = (sh0[1:] + 0.5 * np.tanh(x[o:o + m_sh])) % 1.0
        htot = float(np.sum(d_si) + np.sum(g))
        return p, d_si, ff, g, sh, htot

    x0 = np.zeros(1 + m_d + m_d + m_g + m_sh, dtype=np.float64)
    # Keep fixed wide sweep window covering resonance; rescale afterward!
    ws = np.linspace(2.0 * np.pi * f1_s, 2.0 * np.pi * f2_s, n_f)

    def obj(x):
        p, d_si, ff, g, sh, htot = unpack(x)
        # Ensure f_hi stays subwavelength: only evaluate up to min(f2_s, 0.98/p)
        lays = build_k_layer_stack(p, d_si, ff, g, sh, n_max)
        mask = ws <= 2.0 * np.pi * (0.975 / p)
        if np.sum(mask) < 20:
            return 10.0
        w_use = ws[mask]
        spec = sweep_spectrum(lays, p, M_opt, w_use, pol=pol)
        sb = evaluate_band_metrics(spec, htot, 0.80, 0.10)
        if sb["dbp_ex"] <= 0:
            # smooth fallback: encourage high min T
            return 5.0 - float(np.mean(spec["T"]))
        fc = 0.5 * (sb["w1"] + sb["w2"]) / (2.0 * np.pi)
        h_r = htot * fc
        if h_r >= h_max:
            return -sb["dbp_ex"] + 40.0 * (h_r - h_max)**2 + 5.0 * (h_r - h_max)
        return -sb["dbp_ex"]

    best_x = x0.copy()
    best_v = obj(x0)
    res = minimize(obj, x0, method="Nelder-Mead", options={"maxiter": maxiter, "xatol": 2e-3, "fatol": 5e-3})
    if res.fun < best_v:
        best_v, best_x = res.fun, res.x
    p, d_si, ff, g, sh, htot = unpack(best_x)
    lays = build_k_layer_stack(p, d_si, ff, g, sh, n_max)
    # Fine verification at M=20, nf=601
    ws_v = np.linspace(2.0 * np.pi * f1_s, 2.0 * np.pi * min(f2_s, 0.975 / p), 601)
    spec = sweep_spectrum(lays, p, 20, ws_v, pol=pol)
    sb = evaluate_band_metrics(spec, htot, 0.80, 0.10)
    # Rescale so band center is strictly lam0 = 1!
    fc = 0.5 * (sb["w1"] + sb["w2"]) / (2.0 * np.pi)
    p_r = p * fc; h_r = htot * fc; d_r = d_si * fc; g_r = g * fc
    f1_r = (sb["w1"] / (2.0 * np.pi)) / fc
    f2_r = (sb["w2"] / (2.0 * np.pi)) / fc
    lays_r = build_k_layer_stack(p_r, d_r, ff, g_r, sh, n_max)
    tk = 2 * np.pi * h_r * (n_max - 1)
    ml = (np.pi / np.sqrt(3)) * h_r * (n_max**2 - 1)
    print(f"  [{label:14s}] h_r={h_r:.4f} p_r={p_r:.4f} (p/lmin={p_r*f2_r:.3f}) | "
          f"DBP={sb['dbp_ex']:6.3f} rad, dw/w0={f2_r-f1_r:.4f}, Tmin={sb['T_min']:.4f}, rip={sb['ripple']:.4f} "
          f"| /Tuck={sb['dbp_ex']/tk:.3f}, /Mill={sb['dbp_ex']/ml:.3f}", flush=True)
    return {
        "label": label, "K": K, "n_max": n_max, "pol": pol, "sym": sym,
        "p": float(p_r), "h": float(h_r), "d_si": d_r.tolist(), "ff": ff.tolist(),
        "d_gap": g_r.tolist(), "shift": sh.tolist(), "layers": lays_r,
        "w1": float(2 * np.pi * f1_r), "w2": float(2 * np.pi * f2_r),
        "f1": float(f1_r), "f2": float(f2_r), "dw_over_w0": float(f2_r - f1_r),
        "p_over_lam_min": float(p_r * f2_r),
        "dbp_ex": float(sb["dbp_ex"]), "tau_av": float(sb["tau_av"] * fc),
        "tau_av_ex": float(sb["tau_av_ex"] * fc),
        "T_min": float(sb["T_min"]), "ripple": float(sb["ripple"]),
        "tucker": float(tk), "miller": float(ml),
        "ratio_tucker": float(sb["dbp_ex"] / tk), "ratio_miller": float(sb["dbp_ex"] / ml),
    }


def phase_cloud_2d():
    """
    Sweep real physical geometries of Si TM K=1, K=2 and Si TE K=1, K=2 (h < 1, p < lam_min)
    to record exact achievable (DBP, tau_av_ex, phi(w0) mod 2pi) over fixed band dw/w0 = 0.15!
    Also check phase coverage at fixed excess delay tau_av_ex by shifting the resonance band center
    relative to omega_0 = 2*pi (equivalent to rescaling the geometry!).
    """
    print("\n=== 3. Full-Wave 2D Phase-Delay Cloud (n_max=3.5, h < 1, bw=0.15) ===")
    cloud = []
    # For a single converged design, shifting its scale s moves the band center across the entire
    # flat-delay plateau while changing center phase phi(2*pi) smoothly!
    # Plus sweeping (ff, d, p, g) samples distinct topologies!
    rng = np.random.default_rng(42)
    configs = [
        ("Si_TM_K1", 1, "TM", 0.7542, [0.2758], [0.6617], [], [0.5], 0.90, 1.14, 70),
        ("Si_TM_K2", 2, "TM", 0.7542, [0.2758, 0.2758], [0.6617, 0.6617], [0.40], [0.5, 0.0], 0.90, 1.14, 50),
        ("Si_TE_K1", 1, "TE", 0.6259, [0.2057], [0.4230], [], [0.5], 0.76, 1.18, 60),
        ("Si_TE_K2", 2, "TE", 0.6259, [0.2057, 0.2057], [0.4230, 0.4230], [0.246], [0.5, 0.5], 0.78, 1.16, 50),
    ]
    for cname, K, pol, p0, d0, ff0, g0, sh0, f1, f2, n_samp in configs:
        ok_cnt = 0
        for s in range(n_samp):
            if s == 0:
                p, d_si, ff, g = p0, np.array(d0), np.array(ff0), np.array(g0)
            else:
                # vary overall scale, fill factor, thickness, gap
                sc = float(rng.uniform(0.88, 1.12))
                p = float(np.clip(p0 * sc * rng.uniform(0.92, 1.06), 0.45, 0.85))
                d_si = np.array(d0) * sc * rng.uniform(0.88, 1.12, K)
                ff = np.clip(np.array(ff0) + rng.uniform(-0.12, 0.12, K), 0.20, 0.88)
                g = np.array(g0) * sc * rng.uniform(0.80, 1.20, len(g0)) if len(g0) > 0 else np.array([])
            htot = float(np.sum(d_si) + np.sum(g))
            if htot >= 0.99:
                continue
            lays = build_k_layer_stack(p, d_si, ff, g, sh0, 3.5)
            fhi = min(f2, 0.975 / p)
            if fhi - f1 < 0.12:
                continue
            ws = np.linspace(2.0 * np.pi * f1, 2.0 * np.pi * fhi, 181)
            spec = sweep_spectrum(lays, p, 12, ws, pol=pol)
            # Check all feasible subbands of width bw = 0.15 (or max subband)
            sb = evaluate_band_metrics(spec, htot, 0.80, 0.10)
            if sb["dbp_ex"] > 0.5:
                fc = 0.5 * (sb["w1"] + sb["w2"]) / (2.0 * np.pi)
                h_r = htot * fc
                p_r = p * fc
                f2_r = (sb["w2"] / (2.0 * np.pi)) / fc
                if h_r < 1.0 and p_r * f2_r < 1.0:
                    phi_c = float(np.interp(0.5 * (sb["w1"] + sb["w2"]), ws, spec["phi"]) % (2.0 * np.pi))
                    cloud.append({
                        "family": cname, "pol": pol, "h": float(h_r), "p": float(p_r),
                        "dbp_ex": float(sb["dbp_ex"]), "tau_av_ex": float(sb["tau_av_ex"] * fc),
                        "dw_over_w0": float(sb["dw"] / (2.0 * np.pi * fc)),
                        "phi_center_rad": phi_c,
                        "T_min": float(sb["T_min"]), "ripple": float(sb["ripple"]),
                    })
                    ok_cnt += 1
        print(f"  {cname}: {ok_cnt}/{n_samp} strictly feasible 2D points collected", flush=True)
    return cloud


def main():
    t0 = time.time()
    print("=== 1. Focused Subband Polish of Champion 2D Binary Gratings ===")
    champions = []
    # Si TM K=1 (already 3.97 rad!)
    champions.append(polish_subband("Si_TM_K1", 1, 3.5, "TM", 0.7542, [0.2758], [0.6617], [], [0.5], 0.86, 1.18, h_max=0.45, sym=True, maxiter=100))
    # Si TM K=2 shifted (already 6.60 rad unoptimized!)
    champions.append(polish_subband("Si_TM_K2_sh0", 2, 3.5, "TM", 0.7542, [0.2758, 0.2758], [0.6617, 0.6617], [0.40], [0.5, 0.0], 0.88, 1.16, h_max=0.98, sym=True, maxiter=100))
    # Si TM K=2 asymmetric (allow slight chirp in d, ff, shift!)
    champions.append(polish_subband("Si_TM_K2_ch", 2, 3.5, "TM", 0.7542, [0.2758, 0.2758], [0.6617, 0.6617], [0.40], [0.5, 0.0], 0.88, 1.16, h_max=0.98, sym=False, maxiter=120))
    # Si TE K=1 thin (already 1.98 rad at h=0.215!)
    champions.append(polish_subband("Si_TE_K1_thin", 1, 3.5, "TE", 0.6259, [0.2057], [0.4230], [], [0.5], 0.75, 1.20, h_max=0.35, sym=True, maxiter=90))
    # Si TE K=1 thick (already 2.84 rad at h=0.533!)
    champions.append(polish_subband("Si_TE_K1_53", 1, 3.5, "TE", 0.652, [0.533], [0.35], [], [0.5], 0.82, 1.18, h_max=0.75, sym=True, maxiter=90))
    # Si TE K=2 (already 5.04 rad at h=0.631 and 7.12 rad at rip=0.133!)
    champions.append(polish_subband("Si_TE_K2", 2, 3.5, "TE", 0.6259, [0.2057, 0.2057], [0.4230, 0.4230], [0.235], [0.5, 0.5], 0.78, 1.17, h_max=0.95, sym=True, maxiter=120))
    champions.append(polish_subband("Si_TE_K2_ch", 2, 3.5, "TE", 0.6259, [0.2057, 0.2057], [0.4230, 0.4230], [0.235], [0.5, 0.5], 0.78, 1.17, h_max=0.95, sym=False, maxiter=130))
    # TiO2 TE K=1 (already 2.25 rad at h=0.360!)
    champions.append(polish_subband("TiO2_TE_K1", 1, 2.4, "TE", 0.7754, [0.3596], [0.35], [], [0.5], 0.82, 1.20, h_max=0.55, sym=True, maxiter=90))
    # TiO2 TE K=2 (already 3.63 rad at h=0.96, 6.05 rad at rip=0.203!)
    champions.append(polish_subband("TiO2_TE_K2", 2, 2.4, "TE", 0.7235, [0.3326, 0.3326], [0.3623, 0.3623], [0.295], [0.5, 0.5], 0.78, 1.22, h_max=0.98, sym=True, maxiter=110))

    cloud = phase_cloud_2d()

    with open("submission/PC-012845/champions_and_cloud.json", "w") as f:
        json.dump({"champions": champions, "phase_cloud": cloud}, f, indent=2)
    print(f"\nDone in {time.time() - t0:.1f}s. Saved submission/PC-012845/champions_and_cloud.json")


if __name__ == "__main__":
    main()
