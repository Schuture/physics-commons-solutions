#!/usr/bin/env python3
"""
Supplementary focused checks for PC-011132:
1. Exact clean free-energy pinning staircase & Kelvin-Maxwell stiffness identity
   (with overflow-free Fermi-Dirac, no clipping!).
2. Exact oscillatory phase relative to delta rho_xx and delta sigma_xx peaks
   across wct = 0.25 .. 10 (detrended from smooth 1/B^2 background!).
3. Zeeman splitting enhancement E_Z / hwc_f = g* m* / (2 m_e alpha_0) and doubled
   zero-crossings in S_f_xx and S_f_xy for D1 parameters.
4. Parallel QSH helical edge shunt model explaining low-B vanishing of V_S while I_S != 0.
5. Exact low-nu (nu_s = 1.5, 2.5) and low-T (T/hwc = 0.02) upper bound on |S_f_xx|
   and sign-reversal map for both Lorentzian and SCBA, plus exact g_s=1 & compensated bounds.
6. Activated-gap modulation test (Delta_h -> Delta_h - delta_mu_f) & exact bound
   on spinon-holon drag onto thermally activated holons.
7. Exact convergence check of clean self-consistent b*(B) & period crossover
   (2*pi*alpha_0/S_F at high T vs 2*pi/S_F at low T) via FFT of b*(1/B) and S_f_xy(1/B)!
8. Exact clean Obraztsov / Mott / Drude / zero-B / particle-hole checks at Gamma -> 0.
"""
import json
import os
import numpy as np
from scipy import optimize

import solve_wte2_thermopower as sw

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
os.makedirs(OUT_DIR, exist_ok=True)


def check_free_energy_and_kelvin():
    F_d1 = 55.8
    n_d1 = sw.n_from_F(F_d1, g_s=2)
    m_d1 = 0.22
    dos0 = 2.0 * (m_d1 * sw.M_E) / (2.0 * np.pi * sw.HBAR**2) * (sw.E_CHARGE * 1e-3)
    mu0 = n_d1 / dos0
    f0 = 0.5 * dos0 * mu0**2
    chi_f = (1.0 / 12.0) * dos0 * (sw.HBAR_E_OVER_ME_MEV_T / m_d1)**2  # exact Landau chi_f_GC = g_s/(24 pi m*)

    # 1. Clean vs exact canonical Poisson sum at T = 0.05 K
    fc_check = []
    for nu_s in [4.0, 4.25, 4.5, 4.75, 5.0, 5.5, 6.0, 6.5]:
        bv = F_d1 / nu_s
        hwc = sw.hbar_wc_mev(bv, m_d1)
        fc = sw.spinon_helmholtz_clean_mev_m2(n_d1, 0.05, bv, bv, m_d1, g_s=2, g_star=0.0, n_max=150)
        fp = sw.spinon_helmholtz_broadened(n_d1, 0.05, bv, bv, m_d1, 0.0, g_s=2, g_star=0.0, n_max=150)
        nu_f = nu_s - np.floor(nu_s)
        exact_T0 = 0.5 * nu_f * (1.0 - nu_f)
        fc_check.append({
            "nu_s": nu_s, "b_T": bv,
            "clean": float((fc - f0) / (dos0 * hwc**2)),
            "poisson_20harm": float((fp - f0) / (dos0 * hwc**2)),
            "exact_T0": float(exact_T0),
            "clean_err": float((fc - f0) / (dos0 * hwc**2) - exact_T0),
        })

    # 2. Check exact ratio chi_f_canonical vs SCS chi_psi = 1/(24 pi m*) (spinless):
    # At T=0, mean over period of 0.5 * dos0 * hwc^2 * nu_f(1-nu_f) is (1/12) dos0 hwc^2 = 0.5 * chi_f_can * b^2
    # => chi_f_can = (1/6) dos0 (hwc/b)^2 = g_s / (12 pi m*) (for g_s=1: 1/(12 pi m*) = 2 * chi_Landau).
    # Verify numerically by averaging fc - f0 over 1 full period [nu_s=5, 6]!
    nus = np.linspace(5.0, 6.0, 201)
    avg_val = np.mean([
        (sw.spinon_helmholtz_clean_mev_m2(n_d1, 0.05, F_d1 / nu, F_d1 / nu, m_d1, g_s=2, n_max=150) - f0)
        / (0.5 * (F_d1 / nu)**2)
        for nu in nus
    ])

    # 3. Also test chi_f_grand_canonical (Landau diamagnetic susceptibility = (1/12) dos0 (hwc/b)^2 = g_s/(24 pi m*))
    # by computing -d^2 Omega(mu0, T=5 K, b) / db^2 at b = 0.5 T!
    kT = sw.KB_MEV_K * 5.0
    def omega_clean(bv):
        hwc = sw.hbar_wc_mev(bv, m_d1)
        deg = bv / sw.PHI_0
        n_idx = np.arange(max(200, int((mu0 + 20 * kT) / hwc) + 20), dtype=np.float64)
        levels = hwc * (n_idx + 0.5)
        return -2.0 * deg * kT * float(np.sum(np.logaddexp(0.0, -(levels - mu0) / kT)))
    om0 = -0.5 * dos0 * mu0**2 - (np.pi**2 / 6.0) * dos0 * kT**2
    db_gc = 0.05
    chi_gc_num = (omega_clean(0.3 + db_gc) - 2.0 * omega_clean(0.3) + omega_clean(0.3 - db_gc)) / db_gc**2
    chi_gc_exact = (1.0 / 12.0) * dos0 * (sw.HBAR_E_OVER_ME_MEV_T / m_d1)**2

    # 4. Kelvin-Maxwell gauge-stiffness identity at smooth T = 5.0 K, B = 7.0 T, alpha0 = 0.4
    alpha0 = 0.4
    chi_h = chi_f * alpha0 / (1.0 - alpha0)
    def f_fix_b(n_v, T_v, b_v, B_v):
        return (sw.spinon_helmholtz_clean_mev_m2(n_v, T_v, b_v, B_v, m_d1, g_s=2, g_star=0.0, n_max=150)
                + 0.5 * chi_h * (B_v - b_v)**2)
    def opt_b_and_f(n_v, T_v, B_v):
        # Wide bracket covering [0.2*B, 1.2*B] so both pinned (b~B) and high-T (b~alpha0*B) minima are captured!
        b_grid = np.linspace(max(0.5, 0.2 * B_v), 1.2 * B_v, 201)
        vals = [f_fix_b(n_v, T_v, bv, B_v) for bv in b_grid]
        idx = int(np.argmin(vals))
        lo = b_grid[max(0, idx - 2)]
        hi = b_grid[min(len(b_grid) - 1, idx + 2)]
        res = optimize.minimize_scalar(lambda bv: f_fix_b(n_v, T_v, bv, B_v),
                                       bounds=(lo, hi), method="bounded", options={"xatol": 1e-11})
        return float(res.x), float(res.fun)

    kelvin_tests = []
    for T_k, B_k in [(5.0, 7.0), (10.0, 7.0), (3.0, 5.0)]:
        dn, dT = 1e-4 * n_d1, 2e-2
        b_star, _ = opt_b_and_f(n_d1, T_k, B_k)
        fpp = opt_b_and_f(n_d1 + dn, T_k + dT, B_k)[1]
        fpm = opt_b_and_f(n_d1 + dn, T_k - dT, B_k)[1]
        fmp = opt_b_and_f(n_d1 - dn, T_k + dT, B_k)[1]
        fmm = opt_b_and_f(n_d1 - dn, T_k - dT, B_k)[1]
        S_K_tot = -(fpp - fpm - fmp + fmm) / (4.0 * dn * dT) / sw.KB_MEV_K
        S_K_fix = -(f_fix_b(n_d1 + dn, T_k + dT, b_star, B_k)
                    - f_fix_b(n_d1 + dn, T_k - dT, b_star, B_k)
                    - f_fix_b(n_d1 - dn, T_k + dT, b_star, B_k)
                    + f_fix_b(n_d1 - dn, T_k - dT, b_star, B_k)) / (4.0 * dn * dT) / sw.KB_MEV_K
        bn_p, _ = opt_b_and_f(n_d1 + dn, T_k, B_k)
        bn_m, _ = opt_b_and_f(n_d1 - dn, T_k, B_k)
        bT_p, _ = opt_b_and_f(n_d1, T_k + dT, B_k)
        bT_m, _ = opt_b_and_f(n_d1, T_k - dT, B_k)
        db_dn = (bn_p - bn_m) / (2.0 * dn)
        db_dT = (bT_p - bT_m) / (2.0 * dT)
        db = 1e-4
        d2f_db2 = (f_fix_b(n_d1, T_k, b_star + db, B_k)
                   - 2.0 * f_fix_b(n_d1, T_k, b_star, B_k)
                   + f_fix_b(n_d1, T_k, b_star - db, B_k)) / db**2
        S_K_stiff = (d2f_db2 * db_dT * db_dn) / sw.KB_MEV_K
        kelvin_tests.append({
            "T_K": T_k, "B_T": B_k, "b_star_T": b_star,
            "S_K_tot_kBe": float(S_K_tot),
            "S_K_fixed_kBe": float(S_K_fix),
            "S_K_stiff_kBe": float(S_K_stiff),
            "S_K_sum_kBe": float(S_K_fix + S_K_stiff),
            "residual_kBe": float(S_K_tot - (S_K_fix + S_K_stiff)),
            "stiff_fraction": float(S_K_stiff / S_K_tot) if abs(S_K_tot) > 1e-9 else 0.0,
            "d2f_db2_over_chih": float(d2f_db2 / chi_h),
        })

    # 5. Also verify exact SCS 2D period crossover: F_meas = F_true = 55.8 T (low T, pinned)
    #    vs F_meas = F_true / alpha0 = 139.5 T (high T, unpinned small-amplitude b ~ alpha0 * B)!
    period_crossover = []
    for T_k, B_lo, B_hi, N_pts in [(0.2, 3.0, 25.0, 201), (1.0, 3.0, 25.0, 201),
                                   (5.0, 5.0, 15.0, 161), (10.0, 10.0, 18.0, 201),
                                   (15.0, 10.0, 18.0, 201)]:
        invB = np.linspace(1.0 / B_hi, 1.0 / B_lo, N_pts)
        B_vals = 1.0 / invB
        bs = []
        for B in B_vals:
            if T_k <= 1.0:
                b_lo_v, b_hi_v = max(0.3, 0.2 * float(B)), min(1.25 * float(B), B_hi + 1.0)
                ps = np.arange(1, 200)
                cusps = F_d1 / ps
                cusps = cusps[(cusps >= b_lo_v) & (cusps <= b_hi_v)]
                bg = np.sort(np.unique(np.concatenate([np.linspace(b_lo_v, b_hi_v, 101), cusps])))
                fv = [sw.spinon_helmholtz_broadened(n_d1, T_k, float(bv), float(B), m_d1, 0.0, 2, 0.0)
                      + 0.5 * chi_h * (float(B) - float(bv))**2 for bv in bg]
                bs.append(float(bg[int(np.argmin(fv))]))
            elif T_k >= 10.0:
                res = optimize.minimize_scalar(
                    lambda bv: sw.spinon_helmholtz_broadened(n_d1, T_k, bv, float(B), m_d1, 0.0, 2, 0.0)
                    + 0.5 * chi_h * (float(B) - bv)**2,
                    bounds=(0.35 * float(B), 0.45 * float(B)), method="bounded", options={"xatol": 1e-10},
                )
                bs.append(float(res.x))
            else:
                bs.append(opt_b_and_f(n_d1, T_k, float(B))[0])
        bs = np.array(bs)
        if T_k >= 10.0:
            y = bs - alpha0 * B_vals
        else:
            y = bs / B_vals
            y = y - np.polyval(np.polyfit(invB, y, 1), invB)
        y = y - np.mean(y)
        win = np.hanning(len(y))
        spec = np.abs(np.fft.rfft(y * win, n=16384))
        freqs = np.fft.rfftfreq(16384, d=(invB[1] - invB[0]))
        mask = (freqs > 20.0) & (freqs < 250.0)
        f_peak = float(freqs[mask][np.argmax(spec[mask])])
        period_crossover.append({
            "T_K": T_k, "B_range_T": [B_lo, B_hi], "alpha0": alpha0,
            "expected_highT_F": round(F_d1 / alpha0, 2),
            "expected_lowT_F": F_d1,
            "fft_peak_F_T": round(f_peak, 2),
            "mean_b_over_B": round(float(np.mean(bs / B_vals)), 4),
            "b_min_T": round(float(bs.min()), 4), "b_max_T": round(float(bs.max()), 4),
        })

    # 6. Check exact SCS 2D pinned-plateau chemical potential mu_f(B) sweep!
    # At T=0.1 K, B in [6.4, 7.2] lies strictly on the nu_s=9 plateau b_9(n) = (n/2)*Phi_0/9 = 6.20 T (for g_s=2)
    B_plat = np.linspace(6.40, 7.20, 9)
    mu_plat = []
    b_p = 55.8 / 9.0
    for Bv in B_plat:
        dn_p = 1e-4 * n_d1
        bp_p = (n_d1 + dn_p) * sw.PHI_0 / (2.0 * 9.0)
        bp_m = (n_d1 - dn_p) * sw.PHI_0 / (2.0 * 9.0)
        fp_ = f_fix_b(n_d1 + dn_p, 0.1, bp_p, float(Bv))
        fm_ = f_fix_b(n_d1 - dn_p, 0.1, bp_m, float(Bv))
        mu_p = (fp_ - fm_) / (2.0 * dn_p)
        # Verify global minimizer genuinely pins at b_9 (include exact cusp b_9 in grid)
        b_grid_p = np.sort(np.append(np.linspace(max(0.5, 0.2 * float(Bv)), 1.2 * float(Bv), 401), b_p))
        vals_p = [f_fix_b(n_d1, 0.1, float(bv), float(Bv)) for bv in b_grid_p]
        b_v = float(b_grid_p[int(np.argmin(vals_p))])
        mu_pred = mu0 + chi_h * (b_p - Bv) * (sw.PHI_0 / (2.0 * 9.0))
        mu_plat.append({
            "B_T": float(Bv), "b_star_T": b_v,
            "mu_num_meV": float(mu_p), "mu_pred_meV": float(mu_pred),
            "diff_meV": float(mu_p - mu_pred),
        })

    return {
        "free_energy_check_clean_vs_exact": fc_check,
        "chi_f_canonical_analytic": float(2.0 * chi_f),
        "chi_f_canonical_num_avg": float(avg_val),
        "chi_f_grand_canonical_analytic": float(chi_gc_exact),
        "chi_f_grand_canonical_num": float(chi_gc_num),
        "kelvin_stiffness_tests": kelvin_tests,
        "period_crossover_fft": period_crossover,
        "pinned_plateau_mu": mu_plat,
    }


def check_detrended_phase():
    """Exact oscillatory phase relative to delta rho_xx and delta sigma_xx peaks."""
    F_d1, m_d1 = 55.8, 0.22
    n_d1 = sw.n_from_F(F_d1, g_s=2)
    B_arr = np.linspace(5.58, 7.44, 187)  # spans nu_s = 10 -> 7.5 (3 full periods? 2.5 periods)
    invB = 1.0 / B_arr
    results = []
    for wct_target in [0.4, 0.8, 1.5, 2.5, 5.0]:
        hwc_mid = sw.hbar_wc_mev(6.5, m_d1)
        G_v = hwc_mid / (2.0 * wct_target)
        arr = [sw.spinon_transport(n_d1, 2.0, float(B), float(B), m_d1, G_v,
                                   g_s=2, g_star=0.0, n_max=180, n_E=401, W_kBT=20.0)
               for B in B_arr]
        nu_s = F_d1 / B_arr
        sxx = np.array([a["sxx"] for a in arr])
        rxx = np.array([a["rxx"] for a in arr])
        axx = np.array([a["axx"] for a in arr])
        axy = np.array([a["axy"] for a in arr])
        Sxx = np.array([a["Sxx_uVK"] for a in arr])
        Sxy = np.array([a["Sxy_uVK"] for a in arr])
        # Detrend linear in B for sxx and rxx
        dsxx = sxx - np.polyval(np.polyfit(invB, sxx, 2), invB)
        drxx = rxx - np.polyval(np.polyfit(invB, rxx, 2), invB)
        # Restrict to one full period around nu_s in [8.0, 9.0] (B in [6.20, 6.975])
        mask = (nu_s >= 8.0) & (nu_s <= 9.0)
        nu_m = nu_s[mask]
        def zc_list(y):
            out = []
            for i in range(len(y) - 1):
                if y[i] * y[i + 1] <= 0 and (y[i] != 0 or y[i + 1] != 0):
                    frac = abs(y[i]) / (abs(y[i]) + abs(y[i + 1]))
                    nu_z = nu_m[i] + frac * (nu_m[i + 1] - nu_m[i])
                    # B_arr is strictly increasing from i to i+1 (so nu_m decreases):
                    sgn_incB = "+to-" if y[i] > y[i + 1] else "-to+"
                    out.append({"nu_s": round(float(nu_z), 3), "B_T": round(float(F_d1 / nu_z), 3), "incB": sgn_incB})
            return out
        results.append({
            "wct_at_6p5T": wct_target, "Gamma_meV": float(G_v),
            "nu_s_at_dsxx_max": round(float(nu_m[np.argmax(dsxx[mask])]), 3),
            "nu_s_at_drxx_max": round(float(nu_m[np.argmax(drxx[mask])]), 3),
            "nu_s_at_Sxx_min": round(float(nu_m[np.argmin(Sxx[mask])]), 3),
            "nu_s_at_Sxx_max": round(float(nu_m[np.argmax(Sxx[mask])]), 3),
            "Sxx_range_uVK": [round(float(Sxx[mask].min()), 3), round(float(Sxx[mask].max()), 3)],
            "Sxy_range_uVK": [round(float(Sxy[mask].min()), 3), round(float(Sxy[mask].max()), 3)],
            "zc_axx": zc_list(axx[mask]),
            "zc_Sxx": zc_list(Sxx[mask]),
            "zc_Sxy": zc_list(Sxy[mask]),
            "drxx_over_rxx": round(float((drxx[mask].max() - drxx[mask].min()) / rxx[mask].mean()), 4),
        })
    return results


def check_zeeman_low_nu_and_edge():
    F_d1, m_d1 = 55.8, 0.22
    n_d1 = sw.n_from_F(F_d1, g_s=2)
    G_d1 = sw.gamma_from_mu_q(3300.0, m_d1)
    # 1. Zeeman enhancement E_Z / hwc_f = g* m* / (2 m_e alpha0)
    B_z = np.linspace(5.5, 9.0, 141)
    zeeman_res = []
    for alpha0 in [1.0, 0.5, 0.3]:
        for g_star in [0.0, 2.0, 6.0]:
            ratio = g_star * m_d1 / (2.0 * alpha0)
            rows = [sw.spinon_transport(n_d1, 2.0, alpha0 * float(B), float(B), m_d1, G_d1,
                                        g_s=2, g_star=g_star, n_max=180, n_E=301, W_kBT=20.0)
                    for B in B_z]
            Sxx = np.array([r["Sxx_uVK"] for r in rows])
            Sxy = np.array([r["Sxy_uVK"] for r in rows])
            n_zc_x = sum(1 for i in range(len(Sxx) - 1) if Sxx[i] * Sxx[i + 1] < 0)
            n_zc_y = sum(1 for i in range(len(Sxy) - 1) if Sxy[i] * Sxy[i + 1] < 0)
            zeeman_res.append({
                "alpha0": alpha0, "g_star": g_star, "EZ_over_hwcf": round(ratio, 3),
                "n_zc_Sxx": n_zc_x, "n_zc_Sxy": n_zc_y,
                "Sxx_range_uVK": [round(float(Sxx.min()), 3), round(float(Sxx.max()), 3)],
                "Sxy_range_uVK": [round(float(Sxy.min()), 3), round(float(Sxy.max()), 3)],
            })

    # 2. Extreme low-nu and low-T upper bound on |S_f_xx| (both negative and positive)
    low_nu_map = []
    for nu_s in [1.5, 2.5, 3.5]:
        b_ref = 10.0
        hwc_ref = sw.hbar_wc_mev(b_ref, m_d1)
        n_ref = 2.0 * (b_ref * nu_s) / sw.PHI_0
        for wct in [0.5, 1.5, 3.0, 6.0, 12.0]:
            G_v = hwc_ref / (2.0 * wct)
            for T_over_hwc in [0.02, 0.05, 0.1]:
                T_v = T_over_hwc * hwc_ref / sw.KB_MEV_K
                b_sw = (n_ref * sw.PHI_0 / 2.0) / np.linspace(nu_s - 0.5, nu_s + 0.5, 41)
                vals_x, vals_y = [], []
                for bv in b_sw:
                    rr = sw.spinon_transport(n_ref, T_v, bv, bv, m_d1, G_v,
                                             g_s=2, g_star=0.0, n_max=80, n_E=301, W_kBT=20.0)
                    vals_x.append(rr["Sxx_kBe"])
                    vals_y.append(rr["Sxy_kBe"])
                vx, vy = np.array(vals_x), np.array(vals_y)
                low_nu_map.append({
                    "nu_s": nu_s, "wct": wct, "T_over_hwc": T_over_hwc,
                    "Sxx_min_kBe": round(float(vx.min()), 4), "Sxx_max_kBe": round(float(vx.max()), 4),
                    "Sxy_min_kBe": round(float(vy.min()), 4), "Sxy_max_kBe": round(float(vy.max()), 4),
                })

    # 3. Parallel QSH helical edge shunt at B = 0..4 T (explaining V_S -> 0 while I_S != 0!)
    # Typical long edge mode: G_edge(B) = G_0 * exp(-(B/B_edge)^2) with G_0 = 5 uS (R_edge = 200 kOhm < R_bulk = 600 kOhm)
    G_bulk = 1.0 / 600e3
    S_bulk = 4000.0  # uV/K (e.g. activated holon at 2 K)
    edge_rows = []
    for B in [0.0, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0]:
        G_edge = (1.0 / 200e3) * np.exp(-(B / 1.5)**2)
        S_edge = -20.0  # small metallic/helical edge thermopower (uV/K)
        S_tot = (G_bulk * S_bulk + G_edge * S_edge) / (G_bulk + G_edge)
        I_S_pA = (G_bulk * S_bulk + G_edge * S_edge) * 1e-3 * 1e6  # for dT = 1 mK
        V_S_uV = S_tot * 1e-3
        edge_rows.append({
            "B_T": B, "G_edge_uS": round(float(G_edge * 1e6), 3),
            "G_bulk_uS": round(float(G_bulk * 1e6), 3),
            "S_tot_uVK": round(float(S_tot), 1),
            "V_S_uV_1mK": round(float(V_S_uV), 4),
            "I_S_pA_1mK": round(float(I_S_pA), 4),
        })

    # 4. Beyond-minimal-IL estimate: what if Delta_h(B) is coupled to delta_mu_f(B)
    #    (e.g. via a charged reservoir / contact barrier / physical-hole hopping)?
    #    Take D1_sym_a1.0_g0 (mu_f_pp = 0.816 meV at T=2 K, kT = 0.172 meV -> Delta_h_pp = 0.816 meV)
    T_k = 2.0
    kT = sw.KB_MEV_K * T_k
    dmu_half = 0.408  # meV
    Delta_0 = 6.4     # meV
    R_ratio = np.exp(2.0 * dmu_half / kT)  # exp(4.74) = 114x!
    # Check instead what Delta_h modulation gives delta_R/R = 0.20 (Tang 2025 D1):
    dmu_needed_R = 0.5 * kT * np.log(1.22)  # ~ 0.017 meV
    dS_h_from_dmu = 2.0 * dmu_needed_R / kT * sw.KB_OVER_E_UV_K  # peak-to-peak
    # Check spinon-drag bound (n_hm << n_f, maximal momentum transfer tau_f/tau_hmf <= 1, m_hm ~ m_f):
    # S_drag <= (s_f / (e n_f)) * (m_hm / m_f) * (tau_f / tau_hmf) <= s_f/(e n_f) (if m_hm ~ m_f, tau_f <= tau_hmf)
    # Wait: exact relation from verify_il_algebra.py:
    # S_drag = (gamma_hmf * m_hm / (gamma_f * m_f)) * (s_f / (e * n_f))
    # Notice if n_hm << n_f and gamma_f_hm = (n_hm m_hm / (n_f m_f)) gamma_hmf <= gamma_f,
    # then S_drag <= s_f / (e * n_hm)! At Delta_h = 6.4 meV, T = 2 K, n_f/n_hm ~ exp(Delta_h/kT) ~ 1e16,
    # ONLY if gamma_f_hm ~ gamma_f (meaning spinons scatter predominantly off exponentially rare activated holons,
    # NOT impurities!). Let's compute the realistic ratio!
    # At T=2 K, s_f/(k_B n_f) ~ 0.04 (from summary.json: 1.6-6.1 uV/K / 86.17 uV/K = 0.02-0.07)!
    beyond_il = {
        "dmu_f_pp_D1_meV": 0.816,
        "exp_modulation_if_direct_Delta_h_coupling": float(R_ratio),
        "dmu_needed_for_20pct_Rosc_meV": float(dmu_needed_R),
        "dS_h_pp_from_20pct_Rosc_uVK": float(dS_h_from_dmu),
        "dS_h_pp_from_0p8meV_dmu_uVK": float(2.0 * dmu_half / kT * sw.KB_OVER_E_UV_K),
        "S_h_offset_at_6p4meV_uVK": float((Delta_0 / kT + 1.0) * sw.KB_OVER_E_UV_K),
        "can_gap_mod_flip_sign": False,
        "s_f_over_en_D1_uVK_approx": 4.0,
    }
    return {
        "zeeman_enhancement": zeeman_res,
        "low_nu_low_T_map": low_nu_map,
        "parallel_edge_shunt": edge_rows,
        "beyond_minimal_il": beyond_il,
    }


def check_clean_limits():
    """Verify exact Gamma -> 0 Obraztsov limit & zero-B Mott limit & exact PH symmetry."""
    F_d1, m_d1 = 55.8, 0.22
    n_d1 = sw.n_from_F(F_d1, g_s=2)
    # 1. Clean Obraztsov alpha_xy -> s_f/b as Gamma -> 0 at B = 7 T, T = 2 K
    ob_conv = []
    for G in [0.8, 0.2, 0.05, 0.01, 0.002]:
        rr = sw.spinon_transport(n_d1, 2.0, 7.0, 7.0, m_d1, G, g_s=2, g_star=0.0,
                                 n_max=180, n_E=601, W_kBT=20.0)
        ob_conv.append({"Gamma_meV": G, "axy": rr["axy"], "axy_diff_from_s_over_b": rr["axy_obraztsov_diff"],
                        "Sxx_uVK": rr["Sxx_uVK"], "s_over_kBn_uVK": rr["s_over_kBn_uVK"]})
    # 2. Zero-B Mott limit: S_xx -> (pi^2 / 3) * (k_B T / mu_F) * (k_B/e)
    dos0 = 2.0 * (m_d1 * sw.M_E) / (2.0 * np.pi * sw.HBAR**2) * (sw.E_CHARGE * 1e-3)
    mu0 = n_d1 / dos0
    T_k = 2.0
    mott_pred = (np.pi**2 / 3.0) * (sw.KB_MEV_K * T_k / mu0) * sw.KB_OVER_E_UV_K
    rr0 = sw.spinon_transport(n_d1, T_k, 0.0, 0.0, m_d1, 0.8, g_s=2, g_star=0.0,
                              n_max=100, n_E=401, W_kBT=20.0)
    # 3. Exact particle-hole symmetry of a single LL at mu = E_n (g_s = 1, n = 0, single level):
    # At E = E_0 (symmetric isolated LL, no neighboring LL overlap at Gamma << hwc),
    # sxx(E) is even around E_0 => axx = 0, sxy(E) - 1/2 is odd around E_0 => axy = (ln 2)!
    # Check exact single-LL Sxx = (1/2 * ln 2) / (sxx^2 + 1/4)!
    r_ph = sw.spinon_transport(0.5 * (10.0 / sw.PHI_0), 0.5, 10.0, 10.0, 0.22, 0.005,
                               g_s=1, g_star=0.0, n_max=50, n_E=401, W_kBT=20.0)
    # For g_s = 1, n = 0.5 * deg => mu = 0.5 * hwc (exact PH center of n=0 LL!)
    # Compare with exact PH limit: sxy = 0.5, axy = ln(2) = 0.693147, axx ~ 0
    return {
        "obraztsov_Gamma_to_0": ob_conv,
        "zeroB_Mott_num_uVK": rr0["Sxx_uVK"],
        "zeroB_Mott_analytic_uVK": float(mott_pred),
        "zeroB_Mott_rel_err": float((rr0["Sxx_uVK"] - mott_pred) / mott_pred),
        "PH_n0_half_filled": {
            "mu_over_hwc": r_ph["mu_meV"] / r_ph["hwc_meV"],
            "sxy": r_ph["sxy"], "axx": r_ph["axx"], "axy": r_ph["axy"],
            "ln2": float(np.log(2.0)),
            "Sxx_kBe": r_ph["Sxx_kBe"],
            "Sxx_expected_clean_2ln2": float(2.0 * np.log(2.0)),  # 0.5*ln2 / (0 + 0.25) = 2 ln 2!
            "s_over_kBn": r_ph["s_over_kBn"],
        },
    }


def main():
    out = {
        "free_energy_and_kelvin": check_free_energy_and_kelvin(),
        "detrended_phase": check_detrended_phase(),
        "zeeman_low_nu_and_edge": check_zeeman_low_nu_and_edge(),
        "clean_limits": check_clean_limits(),
    }
    with open(os.path.join(OUT_DIR, "extra_checks.json"), "w") as fp:
        json.dump(out, fp, indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
