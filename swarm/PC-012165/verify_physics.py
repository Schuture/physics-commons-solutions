"""
Quick benchmark scanner and analytic sanity checks for PC-012165.
Run with OMP_NUM_THREADS=1.
"""

import json
import math
import pathlib
import sys
import time

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import xsm_model as xm
import transition_radiation as tr
import bubble_eom as beom


def test_transition_radiation_limits():
    print("=== 1. Transition radiation & 1->1 ballistic limit checks ===")
    inp = xm.standard_sm_inputs(mh2=85.0, lHS=0.9, lSS=1.0)
    m = xm.XSMModel()
    m.updateModel(inp)
    p = m.modelParameters
    T_n = 100.0
    v_h, w_s = 200.0, 120.0
    species, channels, info = tr.build_xsm_spectrum_and_channels(
        p, v_h, w_s, T_n, include_thermal_mass_in_1to1=False
    )
    print(f"s2w={info['s2w']:.5f}, alpha_W={info['alpha_W']:.5f}, alpha_em={info['alpha_em']:.5f}")
    print(f"sum_nu_g_C: W={info['sum_nu_g_C_W']:.2f}, Z={info['sum_nu_g_C_Z']:.2f}")

    # Limit 1: gamma_w -> inf massless 1->1 ballistic == Bodeker-Moore LO (exact m_sym=0 test!)
    sp_m0 = [
        tr.Species1to1("t", 12.0, True, 0.0, (0.5 * p["yt"]**2 * v_h**2)),
        tr.Species1to1("W", 6.0, False, 0.0, (0.25 * p["g2"]**2 * v_h**2)),
        tr.Species1to1("Z", 3.0, False, 0.0, (0.25 * (p["g1"]**2 + p["g2"]**2) * v_h**2)),
    ]
    p_bm = tr.P_BM_LO_asymptotic(sp_m0, T_n)
    p_ball_hi = tr.P_1to1_ballistic_total(sp_m0, gamma_w=1e5, T_plus=T_n, T_minus=None, n_p=200, n_mu=96)
    rel = abs(p_ball_hi - p_bm) / max(abs(p_bm), 1e-30)
    print(f"1->1 limit (m_sym=0, gamma=1e5): P_ball/T^4={p_ball_hi/T_n**4:.6f}, P_BM_LO/T^4={p_bm/T_n**4:.6f}, rel_err={rel:.2e}")

    # Limit 2: gamma_w = 1 (v_w = 0, T+ = T- = T_n): P_ball(0) = p_eq(m_sym) - p_eq(m_brk)
    # Check exact single massless->massive boson (top-like fermion / W-like boson)
    sp_test = tr.Species1to1("test_b", 1.0, False, 0.0, (100.0)**2)
    p0_ball = tr.P_1to1_ballistic_species(sp_test, gamma_w=1.0, T_plus=T_n, T_minus=T_n, n_p=120, n_mu=96)
    # Compare against exact equilibrium pressure integral int p^2 dp/(2pi^2) [f(p) - f(sqrt(p^2+m^2))]
    # Wait: p_eq = T/(2pi^2) int p^2 dp (-ln(1 - e^{-E/T})) = 1/(6pi^2) int p^4/E f(E) dp
    def p_eq_b(msq):
        u, w = np.polynomial.legendre.leggauss(200)
        u = 10.0 * (u + 1.0)
        w = 10.0 * w
        p_ = u * T_n
        E_ = np.sqrt(p_**2 + msq)
        f_ = 1.0 / np.expm1(np.clip(E_ / T_n, 1e-12, 500.0))
        return float(np.sum((p_**4 / E_) * f_ * w * T_n)) / (6.0 * math.pi**2)
    p_eq_diff = p_eq_b(0.0) - p_eq_b(100.0**2)
    print(f"1->1 limit (v_w=0, T+=T-): P_ball(0)/T^4={p0_ball/T_n**4:.6f}, dp_eq/T^4={p_eq_diff/T_n**4:.6f}, rel_err={abs(p0_ball-p_eq_diff)/p_eq_diff:.2e}")

    # Limit 3: Compare GJS analytic Eq. (98) vs integral Eq. (97) vs MC shower at gamma=1e4
    for gamma_test in [1e2, 1e4, 1e6]:
        res_int = tr.P_GJS_LL(channels, gamma_test, T_n, L_w_wall=None, ir_mode="thermal", n_k=120, n_x=120)
        p_eq98 = tr.P_GJS_analytic_eq98(channels, gamma_test, T_n, kappa=4.0, ir_mode="thermal")
        p_hk = tr.P_HKLTW_2007_10343(p, gamma_test, T_n)
        rho_rad = (math.pi**2 / 30.0) * 106.75 * T_n**4
        print(f"gamma={gamma_test:7.0e}: GJS_int/rho={res_int['P_tot']/rho_rad:.4e} (R={res_int['P_R']/rho_rad:.3e}, T={res_int['P_T']/rho_rad:.3e}), "
              f"GJS_eq98/rho={p_eq98/rho_rad:.4e}, HKLTW/rho={p_hk/rho_rad:.4e}")

    # Check MC shower vs integral for emit_W at gamma=1e4 (and also strong-transition case m_h >> m_s!)
    chW = channels[0]
    E_a = 3.0 * 1e4 * T_n
    dpR_i, dpT_i = tr.gjs_avg_dp_channel(chW, E_a, chW.m_c_sym, n_k=120, n_x=120)
    dpR_m, eR_m, dpT_m, eT_m = tr.gjs_mc_shower_channel(chW, E_a, chW.m_c_sym, n_events=400000, seed=7)
    print(f"MC vs Int (emit_W, m_h={chW.m_c_brk:.1f}, m_s={chW.m_c_sym:.1f}, gamma=1e4): "
          f"R_int={dpR_i:.4f} vs R_mc={dpR_m:.4f}+/-{eR_m:.4f}; T_int={dpT_i:.4f} vs T_mc={dpT_m:.4f}+/-{eT_m:.4f}")
    # Also test asymptotic regime m_h = 10 * m_s (where Eq. 98 with kappa~4 should closely match!)
    ch_asy = tr.RadiationChannel("test_asy", "W", 28.0, 0.034, 10.0, 200.0, 2)
    res_asy = tr.P_GJS_LL([ch_asy], 1e5, 100.0, ir_mode="thermal", n_k=140, n_x=140)
    p98_asy = tr.P_GJS_analytic_eq98([ch_asy], 1e5, 100.0, kappa=4.0, ir_mode="thermal")
    print(f"Asymptotic GJS check (mh/ms=20): P_int={res_asy['P_tot']:.4e} (R={res_asy['P_R']:.4e}, T={res_asy['P_T']:.4e}), P_eq98(kappa=4)={p98_asy:.4e}, ratio={res_asy['P_tot']/p98_asy:.3f}")
    dpR_ai, dpT_ai = tr.gjs_avg_dp_channel(ch_asy, 3.0e7, 10.0, n_k=140, n_x=140)
    dpR_am, eR_am, dpT_am, eT_am = tr.gjs_mc_shower_channel(ch_asy, 3.0e7, 10.0, n_events=200000, seed=11)
    print(f"MC vs Int (mh/ms=20, gamma=1e5): R_int={dpR_ai:.4f} vs R_mc={dpR_am:.4f}+/-{eR_am:.4f}; T_int={dpT_ai:.4f} vs T_mc={dpT_am:.4f}+/-{eT_am:.4f}")

    # Limit 4: Vacuum bubble EOM check (P_fric=0 => gamma(R) = (DeltaV/(3 sigma)) R)
    R_0, R_coll, sigma, dV = 1.0, 1e6, 5.0, 10.0
    sol = beom.integrate_wall_eom_rk4(R_0, R_coll, sigma, lambda g: dV, n_steps=2000)
    g_exact = (1.0 / R_coll**2) * (R_0**2 * 1.0 + (dV / (3.0 * sigma)) * (R_coll**3 - R_0**3))
    print(f"Vacuum EOM check: gamma_num={sol['gamma_coll']:.6e}, gamma_exact={g_exact:.6e}, rel_err={abs(sol['gamma_coll']-g_exact)/g_exact:.2e}")


def scan_strong_xsm_benchmarks():
    print("\n=== 2. Scanning Z2-xSM strong two-step transition benchmarks ===")
    candidates = [
        # (mh2, lHS, lSS)
        (100.0, 0.90, 1.0),  # 2510.27691 BM:xSM1 upper end
        (85.0,  0.76, 1.0),  # 2510.27691 BM:xSM2 LTE runaway threshold
        (85.0,  0.81, 1.0),  # 2510.27691 BM:xSM2 upper end
        (85.0,  0.90, 1.0),
        (85.0,  1.00, 1.0),
        (79.0,  0.78, 1.0),  # cf. 2607.14867 BP1 (note factor of 2 in lHS: 0.39*2 = 0.78!)
        (75.0,  0.90, 1.0),
        (70.0,  0.90, 1.0),
        (70.0,  1.00, 1.0),
        (65.0,  0.90, 1.0),
        (65.0,  1.00, 1.0),
        (65.0,  1.10, 1.0),
        (65.0,  0.95, 0.5),
        (70.0,  0.85, 0.5),
    ]
    rows = []
    for mh2, lHS, lSS in candidates:
        inp = xm.standard_sm_inputs(mh2, lHS, lSS)
        m = xm.XSMModel()
        m.updateModel(inp)
        veff = m.getEffectivePotential()
        # Check T=0 vacuum: EW minimum (246, 0) must be deeper than singlet minimum (0, w_s0)
        s0, h0, Vs0, Vh0 = xm.find_minima_2step(veff, 0.0)
        if Vh0 >= Vs0:
            print(f"({mh2:5.1f}, {lHS:.2f}, {lSS:.2f}): INVALID (singlet global min at T=0)")
            continue
        # Find T_c where V_sym(T) = V_brk(T)
        def dV_of_T(T):
            _, _, Vs, Vb = xm.find_minima_2step(veff, T)
            return Vs - Vb  # > 0 when EW is true vac
        Ts = np.linspace(150.0, 20.0, 27)
        T_c = None
        prev_T, prev_dV = Ts[0], dV_of_T(float(Ts[0]))
        for T in Ts[1:]:
            dv = dV_of_T(float(T))
            if prev_dV <= 0.0 and dv > 0.0:
                a, b = float(T), float(prev_T)
                for _ in range(20):
                    mid = 0.5 * (a + b)
                    if dV_of_T(mid) > 0.0:
                        a = mid
                    else:
                        b = mid
                T_c = 0.5 * (a + b)
                break
            prev_T, prev_dV = float(T), dv
        if T_c is None:
            print(f"({mh2:5.1f}, {lHS:.2f}, {lSS:.2f}): No two-step Tc in [20, 150]")
            continue
        # Scan down from T_c to find T_n where S3/T = 140
        T_n = None
        prev_T, prev_S = T_c, 1e9
        best_bounce = None
        for frac in [0.95, 0.90, 0.85, 0.80, 0.75, 0.70, 0.65, 0.60, 0.55, 0.50, 0.45, 0.40, 0.35, 0.30, 0.25]:
            T = T_c * frac
            sm, bm, Vs, Vb = xm.find_minima_2step(veff, T)
            if sm[1] < 1.0 or bm[0] < 10.0 or Vb >= Vs:
                continue
            b = xm.compute_2field_bounce_S3(veff, sm, bm, T, n_path_iters=0)
            S3T = b["S3_over_T"]
            if S3T < 140.0:
                # Bisect between T and prev_T
                lo, hi = T, prev_T
                for _ in range(8):
                    mid = 0.5 * (lo + hi)
                    smm, bmm, Vsm, Vbm = xm.find_minima_2step(veff, mid)
                    bm_res = xm.compute_2field_bounce_S3(veff, smm, bmm, mid, n_path_iters=0)
                    if bm_res["S3_over_T"] > 140.0:
                        hi = mid
                    else:
                        lo = mid
                    best_bounce = (mid, smm, bmm, bm_res)
                T_n = 0.5 * (lo + hi)
                break
            prev_T, prev_S = T, S3T
        if T_n is None:
            print(f"({mh2:5.1f}, {lHS:.2f}, {lSS:.2f}): Tc={T_c:5.1f}, supercooled (S3/T > 140 down to 0.25 Tc)")
            continue
        T_ev, sm, bm, br = best_bounce
        # Compute strength alpha_n and zero-T vacuum pressure Delta V0 vs P_BM_LO!
        rho_rad = (math.pi**2 / 30.0) * 106.75 * T_ev**4
        dV_eff = br["Delta_V_eff"]
        # Trace energy density difference Delta e = Delta V_eff - T d(Delta V_eff)/dT
        dT = 0.5
        sm_p, bm_p, Vs_p, Vb_p = xm.find_minima_2step(veff, T_ev + dT)
        sm_m, bm_m, Vs_m, Vb_m = xm.find_minima_2step(veff, T_ev - dT)
        ddV_dT = ((Vs_p - Vb_p) - (Vs_m - Vb_m)) / (2.0 * dT)
        dTheta = dV_eff - 0.25 * T_ev * ddV_dT  # trace anomaly difference / 4 * 4 = Delta(e - 3p)
        alpha_n = dTheta / (4.0 * rho_rad)
        # Delta V0 (at T=0 between the same field locations (0, w_s) and (v_h, 0))
        V0_s = float(np.real(veff.evaluate(xm.Fields([sm]), 0.0)))
        V0_b = float(np.real(veff.evaluate(xm.Fields([bm]), 0.0)))
        dV0 = V0_s - V0_b
        species, _, _ = tr.build_xsm_spectrum_and_channels(m.modelParameters, float(bm[0]), float(sm[1]), T_ev)
        p_lo = tr.P_BM_LO_asymptotic(species, T_ev)
        runaway_cand = (dV0 > p_lo)
        print(f"({mh2:5.1f}, {lHS:.2f}, {lSS:.2f}): Tc={T_c:5.1f} Tn={T_ev:5.1f} v/T={bm[0]/T_ev:.2f} w/T={sm[1]/T_ev:.2f} "
              f"alpha={alpha_n:.4f} dV0/PLO={dV0/max(p_lo,1e-30):.2f} LwT={br['L_w']*T_ev:.2f} S3/T={br['S3_over_T']:.1f} {'RUNAWAY?' if runaway_cand else ''}")
        rows.append({
            "mh2": mh2, "lHS": lHS, "lSS": lSS, "Tc": T_c, "Tn": T_ev,
            "v_h": float(bm[0]), "w_s": float(sm[1]), "alpha_n": alpha_n,
            "dV_eff": dV_eff, "dV0": dV0, "P_BM_LO": p_lo, "dV0_over_PLO": dV0 / max(p_lo, 1e-30),
            "sigma": br["sigma"], "L_w": br["L_w"], "LwT": br["L_w"] * T_ev,
            "S3_over_T": br["S3_over_T"], "runaway_cand": bool(runaway_cand),
        })
    return rows


if __name__ == "__main__":
    test_transition_radiation_limits()
    rows = scan_strong_xsm_benchmarks()
    out = pathlib.Path(__file__).resolve().parent / "benchmark_scan.json"
    out.write_text(json.dumps(rows, indent=2))
    print(f"Saved {len(rows)} benchmarks to {out}")
