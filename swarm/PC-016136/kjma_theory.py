#!/usr/bin/env python3
"""Exact d-dimensional KJMA/Crofton scaling theory + two-velocity extension + lab glass extrapolation.

Sources used (all opened directly):
  - Herrero, Scalliet, Ediger, Berthier, PNAS 120, e2220824120 (2023) [arXiv:2210.04775]
  - Vila-Costa et al., Nat. Phys. 19, 114 (2023) [arXiv:2301.03506]
  - Ruiz-Ruiz et al., Nat. Phys. 19, 1509 (2023) [arXiv:2301.08458]
  - Rodriguez-Tinoco et al., Sci. Rep. 6, 35607 (2016) [PMC5073287] — Table 1 generalized-VFT params
    for Indomethacin (IMC), Toluene, and Au-BMG.
  - Hocky, Berthier, Reichman, J. Chem. Phys. 141, 224503 (2014) [arXiv:1409.6730] — ell = v*tau_alpha ~ 0.01 sigma.
"""
import json
import math
import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize
from scipy.special import gamma as Gamma


def kjma_constants(d, eps=0.01):
    """Exact classical KJMA constants (constant I, constant v) for x_l(t_tr) = 1 - eps."""
    gd = math.pi if d == 2 else (4.0 * math.pi / 3.0)
    kd = math.pi if d == 2 else 4.0  # Crofton/Cauchy factor: <l> = k_d * V / S
    cd = gd / (d + 1.0)
    Lam = math.log(1.0 / eps)
    Lam_half = math.log(2.0)

    pref_n = Gamma((d + 2.0) / (d + 1.0)) * (Lam ** (d / (d + 1.0))) / cd
    beta_d = pref_n ** (-1.0 / d)  # L_p / (v * t_tr)

    t_ratio = (Lam_half / Lam) ** (1.0 / (d + 1.0))
    gamma_half = kd / ((d + 1.0) * Lam_half)  # l_tr / (v * t_{1/2})
    gamma_tr = gamma_half * t_ratio           # l_tr / (v * t_tr)

    val_half, _ = quad(lambda u: math.exp(-(u ** (d + 1))), 0.0, Lam_half ** (1.0 / (d + 1.0)))
    beta_d_half = (val_half * (Lam ** (d / (d + 1.0))) / cd) ** (-1.0 / d)

    L05 = math.log(1.0 / 0.95)
    v05, _ = quad(lambda u: math.exp(-(u ** (d + 1))), 0.0, L05 ** (1.0 / (d + 1.0)))
    beta_d_05 = (v05 * (Lam ** (d / (d + 1.0))) / cd) ** (-1.0 / d)

    # Also compute exact Avrami relation between S_eff and l_tr when n_eff != d+1
    return dict(
        d=d, eps=eps, Lam=Lam, c_d=cd, k_d=kd,
        beta_d=beta_d, beta_d_half=beta_d_half, beta_d_05=beta_d_05,
        t_half_over_t_tr=t_ratio, l_tr_over_v_t_half=gamma_half,
        l_tr_over_v_t_tr=gamma_tr, l_tr_over_Lp=gamma_tr / beta_d,
    )


def two_velocity_kjma_ratio(n_eff, v_half_over_v2, d=2, eps=0.01):
    """Exact Crofton relation at x_l=1/2 for x_l(t)=1-exp(-K t^{n_eff}) with local speed v(t_{1/2})."""
    kd = math.pi if d == 2 else 4.0
    Lam = math.log(1.0 / eps)
    Lam_h = math.log(2.0)
    t_ratio = (Lam_h / Lam) ** (1.0 / n_eff)
    return kd / (n_eff * Lam_h) * t_ratio * v_half_over_v2


def kjma_2d_mc_verify(n_nuclei_target=2000, grid=512, seed=42):
    """Independent 2D continuum-arrival-time Monte Carlo check of Crofton-KJMA formulas."""
    rng = np.random.default_rng(seed)
    L, v = 1.0, 1.0
    k2 = kjma_constants(2, eps=0.01)
    t_tr = (k2["beta_d"] ** -1) * (n_nuclei_target ** -0.5) / v
    I = k2["Lam"] / (k2["c_d"] * (v ** 2) * (t_tr ** 3))
    n_pois = rng.poisson(I * (L ** 2) * t_tr)
    xs = rng.uniform(0, L, n_pois)
    ys = rng.uniform(0, L, n_pois)
    ts = rng.uniform(0, t_tr, n_pois)
    order = np.argsort(ts)
    xs, ys, ts = xs[order], ys[order], ts[order]
    gx = (np.arange(grid) + 0.5) * (L / grid)
    XX, YY = np.meshgrid(gx, gx)
    t_arr = np.full((grid, grid), np.inf)
    actual_count = 0
    actual_half = 0
    t_half_pred = t_tr * k2["t_half_over_t_tr"]
    for i in range(n_pois):
        ix = min(grid - 1, int(xs[i] * grid / L))
        iy = min(grid - 1, int(ys[i] * grid / L))
        if ts[i] < t_arr[iy, ix]:
            actual_count += 1
            if ts[i] <= t_half_pred:
                actual_half += 1
            dx = np.abs(XX - xs[i]); dx = np.minimum(dx, L - dx)
            dy = np.abs(YY - ys[i]); dy = np.minimum(dy, L - dy)
            np.minimum(t_arr, ts[i] + np.sqrt(dx * dx + dy * dy) / v, out=t_arr)
    st = (t_arr <= t_half_pred).astype(np.uint8)
    ch_l = []
    for arr in (st, st.T):
        for row in arr:
            if np.all(row == row[0]):
                if row[0] == 1:
                    ch_l.append(grid)
                continue
            start = np.where(row != np.roll(row, 1))[0][0]
            r = np.roll(row, -start)
            chg = np.where(r != np.roll(r, -1))[0] + 1
            runs = np.diff(np.concatenate([[0], chg]))
            vals = r[np.concatenate([[0], chg[:-1]])]
            for rv, vv in zip(runs, vals):
                if vv == 1:
                    ch_l.append(int(rv))
    return dict(
        theory_Lp=k2["beta_d"] * v * t_tr,
        mc_Lp=(actual_count / (L ** 2)) ** -0.5,
        theory_Lp_half=k2["beta_d_half"] * v * t_tr,
        mc_Lp_half=(actual_half / (L ** 2)) ** -0.5,
        theory_l_tr=k2["l_tr_over_v_t_tr"] * v * t_tr,
        mc_l_tr=float(np.mean(ch_l)) * (L / grid),
        mc_xl_half=float(np.mean(t_arr <= t_half_pred)),
        mc_xl_tr=float(np.mean(t_arr <= t_tr)),
        n_actual=actual_count,
    )


def gen_vft_analysis():
    """Exact S(T_h; T_f) = tau_g(T_h; T_f) / tau_alpha(T_h) from PMC5073287 Table 1 + Vila-Costa 2023.

    In Rodriguez-Tinoco et al., Sci. Rep. 6, 35607 (2016) [PMC5073287], Eq. (2):
      tau_g(T; T_f) = tau_g0 * exp[ (A * T_f + B) * T_0 / (T - T_0) ]   (with A < 0)
      tau_alpha(T)  = tau_g(T; T) = tau_0 * exp[ D * T_0 / (T - T_0) ]
      with tau_0 = tau_g0 * exp(A * T_0),  D = A * T_0 + B.
    Exact ratio identity:
      S(T_h; T_f) = tau_g(T_h; T_f) / tau_alpha(T_h) = exp[ |A| * T_0 * (T_h - T_f) / (T_h - T_0) ].
    CAVEAT: Empirical fit valid only near T_g (say T_h <= T_g + 40-50 K); unphysical plateau exp(|A|*T_0) as T_h -> inf.
    """
    k3 = kjma_constants(3, eps=0.01)
    k2 = kjma_constants(2, eps=0.01)

    # Published Table 1 of PMC5073287 (exact verbatim parameters)
    materials = {
        "Indomethacin": dict(T0=230.54, A=-0.106, B=44.93, tau_g0=2.69e-12, tau_0=8.9e-23, D=20.55, Tg=315.0, m_lit=89),
        "Toluene":      dict(T0=105.19, A=-0.108, B=15.30, tau_g0=5.5e-8,   tau_0=7.08e-13, D=3.94, Tg=117.0, m_lit=None),
        "Au-BMG":       dict(T0=129.45, A=-0.222, B=203.45, tau_g0=3.98e-23, tau_0=1.82e-35, D=174.75, Tg=395.0, m_lit=54),
    }
    # Check identity consistency & compute S(T_h; T_f = T_g) for T_h - T_g = 10, 20, 30, 40 K
    # AND heating rate beta needed (criterion tau_g(T_h; T_g) * beta = dT_eff = (T_h - T0)^2 / ((A*Tg+B)*T0))
    mat_out = {}
    for name, p in materials.items():
        T0, A, B, tg0, Tg = p["T0"], p["A"], p["B"], p["tau_g0"], p["Tg"]
        D_chk = A * T0 + B
        # Use self-consistent tau_0 = tg0*exp(A*T0) and D = A*T0+B (matches Table 1 within rounding)
        rows_iso = []
        for dT in [5, 10, 15, 20, 25, 30, 40]:
            Th = Tg + dT
            lnS = abs(A) * T0 * (Th - Tg) / (Th - T0)
            S = math.exp(lnS)
            ta = tg0 * math.exp(A * T0 + D_chk * T0 / (Th - T0))
            tg = S * ta
            # Corresponding heating rate beta where T_on ≈ Th
            dTeff = (Th - T0) ** 2 / ((A * Tg + B) * T0)
            beta = dTeff / tg
            # Note: bracket microscopic length ell in [0.003 nm (TPD Ruiz-Ruiz), 0.03 nm (Hocky ~0.01 sigma? sigma~0.8nm -> 8pm)]
            rows_iso.append(dict(
                dT_K=dT, T_h_K=Th, tau_a_s=ta, tau_g_s=tg, beta_equiv_K_s=beta, S=S,
                Lp_3d_nm_l3pm=k3["beta_d"] * 0.003 * S,
                Lp_3d_nm_l10pm=k3["beta_d"] * 0.010 * S,
                Lp_3d_nm_l30pm=k3["beta_d"] * 0.030 * S,
            ))
        # Also dT_cross where S = 180 (Vila-Costa crossover)
        lnSc = math.log(180.0)
        # |A|*T0*(Th-Tg)/(Th-T0) = lnSc -> (Th-Tg)/(Th-T0) = r => Th = (Tg - r*T0)/(1-r)
        rc = lnSc / (abs(A) * T0)
        Th_cross = (Tg - rc * T0) / (1.0 - rc) if rc < 1.0 else float("nan")
        dTeff_c = (Th_cross - T0) ** 2 / ((A * Tg + B) * T0)
        tg_c = tg0 * math.exp((A * Tg + B) * T0 / (Th_cross - T0))
        mat_out[name] = dict(
            params=p, D_check=D_chk, Tg_tau_a_s=tg0 * math.exp(A * T0 + D_chk * T0 / (Tg - T0)),
            dT_cross_S180_K=Th_cross - Tg, beta_cross_S180_K_s=dTeff_c / tg_c,
            table=rows_iso,
        )

    # TPD fit constrained to Vila-Costa (2023) 3 points:
    # S(341, 330) ~ 60, S(347, 330) ~ 300, S(347, 292) ~ 2e6
    # Use log S = c_A * (Th - Tf) / (Th - T0), where c_A = |A| * T_0!
    pts = [(341.0, 330.0, 60.0), (347.0, 330.0, 300.0), (347.0, 292.0, 2e6)]
    def loss(z):
        T0, cA = z
        if not (150.0 < T0 < 310.0 and 1.0 < cA < 200.0):
            return 1e9
        return sum((cA * (T - Tf) / (T - T0) / math.log(10.0) - math.log10(S)) ** 2 for T, Tf, S in pts)
    res = minimize(loss, [250.0, 30.0], method="Nelder-Mead")
    T0_tpd, cA_tpd = float(res.x[0]), float(res.x[1])
    A_tpd = -cA_tpd / T0_tpd
    # Note: in generalized-VFT with tau_alpha(333)=100 s and tau_alpha(349)=8.1e-3 s, check implied m!
    # Also fix T0_tpd from fragility m=98? Wait: fit only cA at fixed T0 = 260, 270, 280, 285 K to show sensitivity!
    tpd_sens = []
    for T0_fix in [240.0, 260.0, 275.0, 285.0, T0_tpd]:
        num = sum(((T - Tf) / (T - T0_fix)) * math.log(S) for T, Tf, S in pts)
        den = sum(((T - Tf) / (T - T0_fix)) ** 2 for T, Tf, S in pts)
        cA_fix = num / den
        # Note implied m from tau_a(333)=100, tau_a(349)=8.1e-3
        inv_diff = 1.0 / (333.0 - T0_fix) - 1.0 / (349.0 - T0_fix)
        DT0 = math.log(100.0 / 8.1e-3) / inv_diff
        m_imp = DT0 * 333.0 / (math.log(10.0) * (333.0 - T0_fix) ** 2)
        ln_tau0_imp = math.log(100.0) - DT0 / (333.0 - T0_fix)
        # Predict S(359, 333) (Vila-Costa 2023 explicitly quotes conventional TPD crossover above 359 K!)
        S_359 = math.exp(cA_fix * (359.0 - 333.0) / (359.0 - T0_fix))
        S_347_330 = math.exp(cA_fix * (347.0 - 330.0) / (347.0 - T0_fix))
        S_347_292 = math.exp(cA_fix * (347.0 - 292.0) / (347.0 - T0_fix))
        S_341_330 = math.exp(cA_fix * (341.0 - 330.0) / (341.0 - T0_fix))
        # Crossover T for conventional glass (Tf=333 K, S=180)
        rc = math.log(180.0) / cA_fix
        Th_c = (333.0 - rc * T0_fix) / (1.0 - rc) if rc < 1.0 else float("nan")
        # tau_g at Th=359 K
        ta_359 = math.exp(ln_tau0_imp + DT0 / (359.0 - T0_fix))
        tpd_sens.append(dict(
            T0_K=T0_fix, cA=cA_fix, A_Kinv=-cA_fix/T0_fix, m_implied=m_imp,
            tau0_s=math.exp(ln_tau0_imp),
            S_341_330=S_341_330, S_347_330=S_347_330, S_347_292=S_347_292,
            S_359_333=S_359, tau_g_359_s=S_359 * ta_359, Th_cross_S180_K=Th_c,
        ))

    # Ruiz-Ruiz 2023 check (exact numbers from arXiv:2301.08458 p. 3, 9, 10)
    v_rr = 0.3e-9        # m/s (0.3 +/- 0.1 nm/s measured; 0.4 +/- 0.1 nm/s extrapolated)
    t_tr_rr = 1.62e4     # s (270 min)
    tau_a_rr = t_tr_rr / 2e6  # 8.1e-3 s
    nu_rr = 6e7          # nuclei / (m^2 s) in [0.9e4, 1.25e4] s
    rr = dict(
        v_meas_nm_s=0.3, v_extrap_nm_s=0.4, t_tr_s=t_tr_rr, tau_a_implied_ms=tau_a_rr * 1e3,
        l_step_pm_meas=v_rr * tau_a_rr * 1e12, l_step_pm_extrap=0.4e-9 * tau_a_rr * 1e12,
        Lp_headline_1s_um=(nu_rr * 1.0) ** -0.5 * 1e6,
        Lp_active_3500s_um=(nu_rr * 3500.0) ** -0.5 * 1e6,
        Lp_active_6000s_um=(nu_rr * 6000.0) ** -0.5 * 1e6,
        Lp_active_15000s_um=(nu_rr * 15000.0) ** -0.5 * 1e6,
        Lp_kjma_2d_um=k2["beta_d"] * v_rr * t_tr_rr * 1e6,
        l_tr_kjma_2d_um=k2["l_tr_over_v_t_tr"] * v_rr * t_tr_rr * 1e6,
        ell_c_um=v_rr * t_tr_rr * 1e6,
    )
    return dict(materials=mat_out, tpd_gen_vft_sensitivity=tpd_sens, ruiz_ruiz=rr)


if __name__ == "__main__":
    k2 = kjma_constants(2, eps=0.01)
    k3 = kjma_constants(3, eps=0.01)
    mc = kjma_2d_mc_verify(n_nuclei_target=2000, grid=512, seed=42)
    gv = gen_vft_analysis()
    out = dict(kjma_2d=k2, kjma_3d=k3, kjma_2d_mc_check=mc, gen_vft=gv)

    print("=== EXACT KJMA + CROFTON CONSTANTS (eps=0.01) ===")
    print("2D:", {k: round(v, 5) for k, v in k2.items()})
    print("3D:", {k: round(v, 5) for k, v in k3.items()})
    print("2D MC check:", {k: (round(v, 5) if isinstance(v, float) else v) for k, v in mc.items()})

    print("\n=== GENERALIZED-VFT S(T_h; T_g) FROM PMC5073287 TABLE 1 ===")
    for name, info in gv["materials"].items():
        print(f"\n[{name}] Tg={info['params']['Tg']} K, T0={info['params']['T0']} K, |A|={abs(info['params']['A'])} K^-1, "
              f"D_chk={info['D_check']:.2f} (lit {info['params']['D']}), "
              f"dT(S=180)={info['dT_cross_S180_K']:.1f} K (beta={info['beta_cross_S180_K_s']:.2e} K/s)")
        for r in info["table"]:
            print(f"  +{r['dT_K']:2d}K (Th={r['T_h_K']:5.1f}K) | beta={r['beta_equiv_K_s']:8.1e} K/s | "
                  f"tg={r['tau_g_s']:8.1e}s | S={r['S']:9.2e} | "
                  f"Lp[l=3pm]={r['Lp_3d_nm_l3pm']:7.2f}nm | Lp[l=10pm]={r['Lp_3d_nm_l10pm']:7.2f}nm | Lp[l=30pm]={r['Lp_3d_nm_l30pm']:8.2f}nm")

    print("\n=== TPD GENERALIZED-VFT SENSITIVITY (Vila-Costa 2023 + m=98 check) ===")
    for r in gv["tpd_gen_vft_sensitivity"]:
        print(f"  T0={r['T0_K']:5.1f}K cA={r['cA']:5.2f} m_imp={r['m_implied']:5.1f} | "
              f"S(341,330)={r['S_341_330']:5.1f} S(347,330)={r['S_347_330']:6.1f} S(347,292)={r['S_347_292']:9.2e} | "
              f"Th(S=180,Tf=333)={r['Th_cross_S180_K']:5.1f}K S(359,333)={r['S_359_333']:6.1f} tg(359)={r['tau_g_359_s']:.2e}s")

    print("\n=== RUIZ-RUIZ 2023 POCKET SPACING CHECK ===")
    print(json.dumps({k: round(v, 4) for k, v in gv["ruiz_ruiz"].items()}, indent=2))

    import os
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "kjma_theory_out.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
