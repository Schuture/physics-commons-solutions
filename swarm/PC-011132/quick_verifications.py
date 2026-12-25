#!/usr/bin/env python3
"""
Targeted sanity checks closing every remaining numerical detail for PC-011132:
1. Check exact peak location nu_s of sxx and rxx at wct=5.0 (diagnosing 8.316 vs 8.50!).
2. Verify Obraztsov identity alpha_xy -> s_f/b monotonically via adaptive quad for Gamma -> 0.
3. Verify zero-B Mott limit as Gamma -> 0 (0.8, 0.1, 0.01 meV).
4. Verify exact 2D SCS period crossover using chi_f_GC = g_s/(24 pi m*) and alpha_GC = 0.4:
   FFT of oscillatory magnetization / b_eff vs 1/B at T=0.2 K (-> 55.8 T) vs T=15 K (-> 139.5 T).
5. Check non-parabolic flat-band-edge limit (subtracting smooth Drude slope d sigma/dE = 0)
   to test whether removing the Drude offset enables +/-4000 uV/K (spoiler: Hall-entropy term still positive!).
6. Check n_b convergence of W21_D2_sym_a0.3_g0_sc at B=2.5 T.
7. Check finite-QSH-edge shunt with G_edge(0) = 50 uS (V_S suppressed 30x at B=0).
"""
import json
import os
import numpy as np
from scipy import integrate, optimize
import solve_wte2_thermopower as sw

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
os.makedirs(OUT_DIR, exist_ok=True)


def main():
    F_d1, m_d1 = 55.8, 0.22
    n_d1 = sw.n_from_F(F_d1, g_s=2)
    dos0 = 2.0 * (m_d1 * sw.M_E) / (2.0 * np.pi * sw.HBAR**2) * (sw.E_CHARGE * 1e-3)
    mu0 = n_d1 / dos0
    out = {}

    # 1. Diagnose nu_s = 8.316 vs 8.50!
    B_diag = np.linspace(55.8 / 9.0, 55.8 / 8.0, 101)
    hwc_mid = sw.hbar_wc_mev(6.5, m_d1)
    G_v = hwc_mid / 10.0  # wct = 5.0
    diag = []
    for nu_s in [8.0, 8.2, 8.3, 8.4, 8.5, 8.6, 8.7, 8.8, 9.0]:
        B = F_d1 / nu_s
        r = sw.spinon_transport(n_d1, 2.0, B, B, m_d1, G_v, g_s=2, g_star=0.0, n_max=180, n_E=401, W_kBT=20.0)
        diag.append({"nu_s": nu_s, "B_T": round(B, 4), "mu_over_hwc": round(r["mu_meV"] / r["hwc_meV"], 4),
                     "sxx": round(r["sxx"], 3), "sxy": round(r["sxy"], 3),
                     "rxx": round(r["rxx"], 5), "axx": round(r["axx"], 3),
                     "Sxx_uVK": round(r["Sxx_uVK"], 3), "Sxy_uVK": round(r["Sxy_uVK"], 3)})
    out["ll_peak_diagnostic_wct5"] = diag

    # 2. Adaptive quad Obraztsov check (Gamma -> 0)
    ob = []
    B_ob = 7.0
    hwc_ob = sw.hbar_wc_mev(B_ob, m_d1)
    deg_ob = B_ob / sw.PHI_0
    kT = sw.KB_MEV_K * 2.0
    mu_ob = sw.solve_mu_spinon(n_d1, 2.0, B_ob, B_ob, m_d1, 0.002, g_s=2, g_star=0.0, n_max=120, n_E=401, W_kBT=20.0)
    # Clean exact entropy & alpha_xy at mu_ob
    nn = np.arange(100, dtype=np.float64)
    xi = (hwc_ob * (nn + 0.5) - mu_ob) / kT
    s_clean_over_deg = 2.0 * float(np.sum(np.logaddexp(0.0, -xi) + xi / (np.exp(np.clip(xi, -500, 500)) + 1.0)))
    pts = [float(hwc_ob * (k + 0.5)) for k in range(20) if abs(hwc_ob * (k + 0.5) - mu_ob) < 20 * kT]
    for G in [0.8, 0.2, 0.05, 0.01, 0.002]:
        mu_g = sw.solve_mu_spinon(n_d1, 2.0, B_ob, B_ob, m_d1, G, g_s=2, g_star=0.0, n_max=120, n_E=201, W_kBT=20.0)
        def integrand_axy(E):
            x = (E - mu_g) / kT
            if abs(x) > 30: return 0.0
            df = 1.0 / (4.0 * kT * np.cosh(0.5 * x)**2)
            _, sxy0 = sw.spin_resolved_sigma0(np.array([E]), B_ob, B_ob, m_d1, G, g_s=2, g_star=0.0, n_max=120)
            return float(df * x * sxy0[0])
        def integrand_s(E):
            x = (E - mu_g) / kT
            if abs(x) > 30: return 0.0
            s1 = np.logaddexp(0.0, -x) + x / (np.exp(np.clip(x, -500, 500)) + 1.0)
            En = hwc_ob * (nn + 0.5)
            dos_e = 2.0 * (deg_ob / np.pi) * float(np.sum(G / ((E - En)**2 + G**2)))
            return dos_e * s1 / deg_ob
        axy_q, _ = integrate.quad(integrand_axy, mu_g - 20 * kT, mu_g + 20 * kT,
                                  points=[p for p in pts if abs(p - mu_g) < 20 * kT], limit=400, epsabs=1e-6)
        s_q, _ = integrate.quad(integrand_s, mu_g - 20 * kT, mu_g + 20 * kT,
                                points=[p for p in pts if abs(p - mu_g) < 20 * kT], limit=400, epsabs=1e-6)
        ob.append({"Gamma_meV": G, "mu_meV": round(mu_g, 5), "axy_quad": round(axy_q, 6),
                   "s_over_deg_quad": round(s_q, 6), "diff": round(axy_q - s_q, 6),
                   "rel_diff": round((axy_q - s_q) / s_q, 6) if s_q > 0 else 0.0})
    out["obraztsov_adaptive_quad"] = ob

    # 3. Zero-B Mott limit as Gamma -> 0
    mott_pred = (np.pi**2 / 3.0) * (kT / mu0) * sw.KB_OVER_E_UV_K
    mott_rows = []
    for G in [0.8, 0.1, 0.01]:
        r0 = sw.spinon_transport(n_d1, 2.0, 0.0, 0.0, m_d1, G, g_s=2, g_star=0.0, n_max=100, n_E=401, W_kBT=20.0)
        mott_rows.append({"Gamma_meV": G, "mu_meV": round(r0["mu_meV"], 5),
                          "Sxx_uVK": round(r0["Sxx_uVK"], 6), "Mott_clean_uVK": round(mott_pred, 6),
                          "rel_err": round((r0["Sxx_uVK"] - mott_pred) / mott_pred, 6)})
    out["zeroB_Mott_convergence"] = mott_rows

    # 4. Exact 2D SCS period crossover using chi_f_GC = g_s / (24 pi m*) and alpha_GC = 0.4!
    #    Low T pinned: F_meas = F_true = 55.8 T (period 2 pi / S_F).
    #    High T unpinned (b ~ alpha_GC * B): F_meas = F_true / alpha_GC = 139.5 T (period 2 pi alpha_GC / S_F).
    chi_f_GC = (1.0 / 12.0) * dos0 * (sw.HBAR_E_OVER_ME_MEV_T / m_d1)**2
    alpha_GC = 0.4
    chi_h_GC = chi_f_GC * alpha_GC / (1.0 - alpha_GC)
    crossover = []
    for T_k, B_lo, B_hi, N_pts in [(0.2, 3.0, 25.0, 201), (2.0, 3.0, 25.0, 201),
                                   (5.0, 5.0, 15.0, 161), (10.0, 10.0, 18.0, 201),
                                   (15.0, 10.0, 18.0, 201)]:
        invB = np.linspace(1.0 / B_hi, 1.0 / B_lo, N_pts)
        B_vals = 1.0 / invB
        bs = []
        for B in B_vals:
            if T_k <= 2.0:
                b_lo_v, b_hi_v = max(0.3, 0.2 * float(B)), min(1.25 * float(B), B_hi + 1.0)
                ps = np.arange(1, 200)
                cusps = F_d1 / ps
                cusps = cusps[(cusps >= b_lo_v) & (cusps <= b_hi_v)]
                bg = np.sort(np.unique(np.concatenate([np.linspace(b_lo_v, b_hi_v, 101), cusps])))
                fv = np.array([
                    sw.spinon_helmholtz_clean_mev_m2(n_d1, T_k, float(bv), float(B), m_d1, g_s=2, g_star=0.0, n_max=120)
                    + 0.5 * chi_h_GC * (float(B) - float(bv))**2
                    for bv in bg
                ])
                bs.append(float(bg[int(np.argmin(fv))]))
            elif T_k >= 10.0:
                res = optimize.minimize_scalar(
                    lambda bv: sw.spinon_helmholtz_broadened(n_d1, T_k, bv, float(B), m_d1, 0.0, g_s=2, g_star=0.0)
                    + 0.5 * chi_h_GC * (float(B) - bv)**2,
                    bounds=(0.35 * float(B), 0.45 * float(B)), method="bounded", options={"xatol": 1e-10},
                )
                bs.append(float(res.x))
            else:
                b_lo_v, b_hi_v = max(0.3, 0.2 * float(B)), min(1.25 * float(B), B_hi + 1.0)
                bg = np.linspace(b_lo_v, b_hi_v, 151)
                fv = np.array([
                    sw.spinon_helmholtz_clean_mev_m2(n_d1, T_k, float(bv), float(B), m_d1, g_s=2, g_star=0.0, n_max=120)
                    + 0.5 * chi_h_GC * (float(B) - float(bv))**2
                    for bv in bg
                ])
                bs.append(float(bg[int(np.argmin(fv))]))
        bs = np.array(bs)
        slope = float(np.polyfit(B_vals, bs, 1)[0])
        if T_k >= 10.0:
            m_osc = bs - alpha_GC * B_vals
        else:
            m_osc = bs - slope * B_vals
        win = np.hanning(len(m_osc))
        spec = np.abs(np.fft.rfft((m_osc - np.mean(m_osc)) * win, n=16384))
        freqs = np.fft.rfftfreq(16384, d=(invB[1] - invB[0]))
        mask = (freqs > 20.0) & (freqs < 250.0)
        f_peak = float(freqs[mask][np.argmax(spec[mask])])
        crossover.append({
            "T_K": T_k, "B_range_T": [B_lo, B_hi], "alpha_GC": alpha_GC,
            "slope_b_over_B": round(slope, 4),
            "expected_lowT_F": 55.8,
            "expected_highT_F": round(55.8 / alpha_GC, 2),
            "fft_peak_F_T": round(f_peak, 2),
            "mean_b_over_B": round(float(np.mean(bs / B_vals)), 4),
        })
    out["scs_period_crossover_poisson"] = crossover

    # 5. Check flat-band / zero-Drude-slope diagnostic for D1 (remove smooth axx_smooth)
    B_fb = np.linspace(5.5, 9.0, 141)
    G_d1 = sw.gamma_from_mu_q(3300.0, m_d1)
    sxx_list, sxy_list, axx_list, axy_list = [], [], [], []
    for B in B_fb:
        rr = sw.spinon_transport(n_d1, 2.0, float(B), float(B), m_d1, G_d1, g_s=2, g_star=0.0, n_max=180, n_E=401, W_kBT=20.0)
        sxx_list.append(rr["sxx"]); sxy_list.append(rr["sxy"])
        axx_list.append(rr["axx"]); axy_list.append(rr["axy"])
    sxx_a, sxy_a, axx_a, axy_a = map(np.array, [sxx_list, sxy_list, axx_list, axy_list])
    # Remove smooth Drude slope from axx: axx_drude = (pi^2/3) * (kT / (2 Gamma)) / (1 + wct^2) * 2
    hwc_a = sw.hbar_wc_mev(B_fb, m_d1)
    wct_a = hwc_a / (2.0 * G_d1)
    axx_drude = 2.0 * (np.pi**2 / 3.0) * (kT / (2.0 * G_d1)) * (1.0 - wct_a**2) / (1.0 + wct_a**2)**2
    # Wait: exact d/dE [E/(2G) / (1+wct^2)] = 1/(2G)/(1+wct^2) (since wct is E-independent!)
    axx_drude = 2.0 * (np.pi**2 / 3.0) * (kT / (2.0 * G_d1)) / (1.0 + wct_a**2)
    axx_osc = axx_a - axx_drude
    denom = sxx_a**2 + sxy_a**2
    Sxx_full = (sxx_a * axx_a + sxy_a * axy_a) / denom * sw.KB_OVER_E_UV_K
    Sxx_no_drude = (sxx_a * axx_osc + sxy_a * axy_a) / denom * sw.KB_OVER_E_UV_K
    Sxx_t1_only = (sxx_a * axx_osc) / denom * sw.KB_OVER_E_UV_K
    out["zero_drude_slope_diagnostic_D1"] = {
        "Sxx_full_range_uVK": [round(float(Sxx_full.min()), 3), round(float(Sxx_full.max()), 3)],
        "Sxx_no_drude_range_uVK": [round(float(Sxx_no_drude.min()), 3), round(float(Sxx_no_drude.max()), 3)],
        "Sxx_t1_osc_only_range_uVK": [round(float(Sxx_t1_only.min()), 3), round(float(Sxx_t1_only.max()), 3)],
        "Sxx_no_drude_reverses": bool(Sxx_no_drude.min() < 0 and Sxx_no_drude.max() > 0),
    }

    # 6. Check n_b convergence of W21_D2_sym_a0.3_g0_sc at B=2.5 T
    n_d2 = sw.n_from_F(23.0, g_s=2)
    G_d2 = sw.gamma_from_mu_q(20000.0, 0.17)
    d2_conv = []
    for nb in [201, 401, 801, 1601]:
        b_opt, _ = sw.minimize_b(n_d2, 0.5, 2.5, 0.17, 0.0, 0.3, g_s=2, g_star=0.0, n_b=nb, n_max=120, use_clean=True)
        rr = sw.spinon_transport(n_d2, 0.5, b_opt, 2.5, 0.17, G_d2, g_s=2, g_star=0.0, n_max=240, n_E=401, W_kBT=20.0)
        d2_conv.append({"n_b": nb, "b_opt_T": round(b_opt, 8), "Sxx_uVK": round(rr["Sxx_uVK"], 6), "Sxy_uVK": round(rr["Sxy_uVK"], 6)})
    out["d2_nb_convergence_B2p5"] = d2_conv

    # 7. Stronger QSH edge shunt G_edge(0) = 50 uS (R_edge = 20 kOhm << R_bulk = 600 kOhm)
    G_bulk = 1.0 / 600e3
    S_bulk = 4000.0
    S_edge = -20.0
    edge50 = []
    for B in [0.0, 1.0, 2.0, 3.0, 4.0, 6.0]:
        G_edge = 50e-6 * np.exp(-(B / 1.2)**2)
        S_tot = (G_bulk * S_bulk + G_edge * S_edge) / (G_bulk + G_edge)
        edge50.append({"B_T": B, "G_edge_uS": round(float(G_edge * 1e6), 4),
                       "V_S_uV_1mK": round(float(S_tot * 1e-3), 4),
                       "I_S_pA_1mK": round(float((G_bulk * S_bulk + G_edge * S_edge) * 1e3), 4)})
    out["edge_shunt_50uS"] = edge50

    with open(os.path.join(OUT_DIR, "quick_verifications.json"), "w") as fp:
        json.dump(out, fp, indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
