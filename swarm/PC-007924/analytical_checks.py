"""
Analytical & scaling checks for PC-007924 (fast, < 2s):
  1. Bougouin et al. (2024) Fig. 1B/2B Wyart-Cates vs BGP rheology & laminar Q_lam(tau_c) check.
  2. Dimensionless Darcy-capacity numbers C_D and L_cap = (L/R)*(tw_bar - tw_lam)*C_D
     for cornstarch (L=0.2, 2.0 m; R=3, 5.15, 17 mm), potato starch (d~50 um), and PS spheres (d=10.1 um),
     together with approximate thin-layer delta_eff/R estimates (using representative assumed constants)
     and exact global force-balance pressure drops Delta P_sol.
  3. Stress-dependent wall-depletion slip scaling b(tau_w) reconciling U_w^up = 0.06 U and U_w^FS = 0.6 U.
  4. Uniform-flow linear stability summary via linear_stability.py.
Writes analytical_summary.json next to this script.
"""
import json
import os
import sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import sim_soliton as m
import linear_stability as ls_mod


def main():
    out = {}
    # 1. WC vs BGP laminar Q_lam comparison
    R = 5.15e-3
    wc_table = []
    for phi_b in [0.390, 0.405, 0.415, 0.425]:
        taus = np.geomspace(0.05, 40.0, 2000)
        f_wc = np.exp(-m.tau_star / taus)
        phiJ_wc = m.phi0 - (m.phi0 - m.phi1) * f_wc
        eta_wc = np.where(phiJ_wc > phi_b, m.eta_S * (phiJ_wc - phi_b) ** (-2), np.inf)
        gd_wc = taus / eta_wc
        idx_wc = np.where(np.diff(gd_wc) < 0)[0]
        tc_wc = float(taus[idx_wc[0]]) if len(idx_wc) else float("nan")
        eta0 = float(m.eta_S * (m.phi0 - phi_b) ** (-2))
        Qc0_wc = float(np.pi * R ** 3 * tc_wc / (4 * eta0))

        tc_bgp, gdc_bgp, ts_b, gs_b = m.compute_wc_curve(phi_b)
        Qc0_bgp = float(np.pi * R ** 3 * tc_bgp / (4 * eta0))
        Uc0_bgp = float(Qc0_bgp / (np.pi * R ** 2))
        vv = np.isfinite(gs_b) & (ts_b <= 0.85 * tc_bgp)
        t_ref = ts_b[vv][-1]
        q_lam_at_tc = float(
            np.pi * R ** 3 / t_ref ** 3 * np.trapezoid(ts_b[vv] ** 2 * gs_b[vv], ts_b[vv]) * (tc_bgp / t_ref)
        )
        vv_wc = taus <= tc_wc
        q_lam_wc = float(np.pi * R ** 3 / tc_wc ** 3 * np.trapezoid(taus[vv_wc] ** 2 * gd_wc[vv_wc], taus[vv_wc]))
        C_D_bgp = float(m.kappa0 * tc_bgp / (m.eta_l * R * Uc0_bgp))
        C_D_wc = float(m.kappa0 * tc_wc / (m.eta_l * R * (Qc0_wc / (np.pi * R ** 2))))
        wc_table.append(dict(
            phi=phi_b, eta0_Pas=round(eta0, 4),
            tc_WC_Pa=round(tc_wc, 3), Qc0_WC_mLs=round(Qc0_wc * 1e6, 3), Qlam_WC_mLs=round(q_lam_wc * 1e6, 3),
            tc_BGP_Pa=round(float(tc_bgp), 3), Qc0_BGP_mLs=round(Qc0_bgp * 1e6, 3),
            Qlam_BGP_mLs=round(q_lam_at_tc * 1e6, 3), Uc0_BGP_cms=round(Uc0_bgp * 100, 3),
            C_D_km1=float(f"{C_D_bgp:.4e}"), C_D_WC_km1=float(f"{C_D_wc:.4e}"),
        ))
    out["rheology_and_laminar"] = wc_table
    print("=== 1. WC vs BGP rheology & laminar flow ===")
    for r in wc_table:
        print(
            f"  phi={r['phi']:.3f}: eta0={r['eta0_Pas']:.3f} Pa.s | "
            f"WC tc={r['tc_WC_Pa']:.2f} Pa, Qc0={r['Qc0_WC_mLs']:.2f} mL/s, Qlam={r['Qlam_WC_mLs']:.2f} | "
            f"BGP tc={r['tc_BGP_Pa']:.2f} Pa, Qc0={r['Qc0_BGP_mLs']:.2f}, Qlam={r['Qlam_BGP_mLs']:.2f}, "
            f"C_D(km=1)={r['C_D_km1']:.3e}"
        )

    # 2. Dimensionless Darcy capacity L_cap and approximate radial-layer delta_eff/R estimates
    def ck_kappa(d, phi):
        return d ** 2 * (1.0 - phi) ** 3 / (180.0 * phi ** 2)

    regimes = [
        ("Cornstarch L=0.2m, tw=11.6Pa (R=5.15mm)", 15e-6, 1e-3 * (15e-6) ** 2, 5.15e-3, 0.2, 11.6, 0.4, 3.95, 0.175, 0.405),
        ("Cornstarch L=2.0m, tw=11.6Pa (R=5.15mm)", 15e-6, 1e-3 * (15e-6) ** 2, 5.15e-3, 2.0, 11.6, 0.85, 3.95, 0.175, 0.405),
        ("Cornstarch L=2.0m, tw=31.0Pa (R=5.15mm)", 15e-6, 1e-3 * (15e-6) ** 2, 5.15e-3, 2.0, 31.0, 1.0, 3.95, 0.175, 0.405),
        ("Cornstarch L=2.0m, tw=103Pa  (R=5.15mm, air)", 15e-6, 1e-3 * (15e-6) ** 2, 5.15e-3, 2.0, 103.0, 1.0, 3.95, 0.175, 0.405),
        ("Cornstarch L=2.0m, tw=20.5Pa (phi=0.39, Fig 3D)", 15e-6, 1e-3 * (15e-6) ** 2, 5.15e-3, 2.0, 20.5, 1.0, 5.53, 0.0926, 0.390),
        ("Cornstarch L=2.0m, R=3mm, tw=3*tc", 15e-6, 1e-3 * (15e-6) ** 2, 3.0e-3, 2.0, 11.85, 1.0, 3.95, 0.175, 0.405),
        ("Cornstarch L=2.0m, R=17mm, tw=25*tc", 15e-6, 1e-3 * (15e-6) ** 2, 17.0e-3, 2.0, 98.75, 1.0, 3.95, 0.175, 0.405),
        ("Cornstarch CK(phi=0.405) L=0.2m, tw=2*tc", 15e-6, ck_kappa(15e-6, 0.405), 5.15e-3, 0.2, 7.9, 0.4, 3.95, 0.175, 0.405),
        ("Potato starch CK(d=50um) L=0.2m, tw=2*tc", 50e-6, ck_kappa(50e-6, 0.42), 5.15e-3, 0.2, 9.6, 0.4, 4.8, 0.175, 0.42),
        ("Polystyrene (d=10.1um, 1e-3 d^2) L=0.2m", 10.1e-6, 1e-3 * (10.1e-6) ** 2, 5.15e-3, 0.2, 138.5, 1.0, 40.0, 0.5, 0.595),
        ("Model baseline km=100, L=0.2m, tw=2*tc", 15e-6, 100 * 1e-3 * (15e-6) ** 2, 5.15e-3, 0.2, 7.168, 0.31, 3.584, 0.175, 0.405),
    ]
    print("\n=== 2. Dimensionless Darcy capacity & approximate thin-layer delta_eff/R estimates ===")
    reg_out = []
    # Representative assumed constants for order-of-magnitude scaling map only:
    mu_e, cu1, dphi_e = 0.45, 2.5, 0.020
    for name, d_g, kap, R_loc, L_loc, tw_Pa, tw_lam_r, tc_l, eta0_l, phi_l in regimes:
        Uc_l = R_loc * tc_l / (4.0 * eta0_l)
        CD_l = kap * tc_l / (m.eta_l * R_loc * Uc_l)
        tw_r = tw_Pa / tc_l
        Lcap = (L_loc / R_loc) * (tw_r - tw_lam_r) * CD_l
        delta_R = np.sqrt(2.0 * phi_l * Lcap / (mu_e * cu1 * dphi_e))
        tw_FS_3R = tc_l + (L_loc / (3.0 * R_loc)) * (tw_Pa - tw_lam_r * tc_l)
        dP_drop_kPa = 2.0 * L_loc * (tw_Pa - tw_lam_r * tc_l) / (R_loc * 1e3)
        bub_rat = (101.325 / max(101.325 - dP_drop_kPa, 3.17)) ** (1.0 / 3.0)
        reg_out.append(dict(
            name=name, kap_ratio_to_k0=round(kap / m.kappa0, 2),
            C_D=float(f"{CD_l:.3e}"), L_cap=round(Lcap, 5),
            delta_eff_over_R_approx=round(float(delta_R), 3),
            tw_FS_at_3R_Pa=round(float(tw_FS_3R), 1),
            dP_drop_kPa=round(float(dP_drop_kPa), 2),
            bubble_R_ratio_avg=round(float(bub_rat), 2),
        ))
        print(
            f"  {name:47s} | k/k0={kap/m.kappa0:6.2f} CD={CD_l:.2e} Lcap={Lcap:.4f} "
            f"d/R~{delta_R:.2f} twFS={tw_FS_3R:7.1f}Pa dP={dP_drop_kPa:6.2f}kPa Rb/R0={bub_rat:.2f}"
        )
    out["darcy_regimes_assumed_constants"] = dict(mu_eff=mu_e, c_plus_u=cu1, dphi=dphi_e)
    out["darcy_regimes"] = reg_out

    # 3. Stress-dependent wall-depletion slip calculation: b(tau_w) = h_slip * (eta_eff / eta_slip - 1)
    h_slip = 1.0e-6
    eta_slip = 0.05
    slip_out = []
    print("\n=== 3. Stress-dependent wall-depletion slip scaling ===")
    for label, eta_eff in [
        ("Laminar (0.405)", 0.175),
        ("Soliton (L=0.2m, 80 Pa)", 80.0 / (4 * 0.026 / 5.15e-3)),
        ("Soliton (L=2m, 500 Pa)", 500.0 / (4 * 0.029 / 5.15e-3)),
        ("Soliton (L=2m, 1000 Pa)", 1000.0 / (4 * 0.029 / 5.15e-3)),
        ("Soliton (L=2m, 2000 Pa)", 2000.0 / (4 * 0.029 / 5.15e-3)),
    ]:
        b_m = h_slip * max(eta_eff / eta_slip - 1.0, 0.0)
        b_R = b_m / 5.15e-3
        y_R = 50e-6 / 5.15e-3
        uw_U = (4.0 * b_R + 4.0 * y_R - 2.0 * y_R ** 2) / (1.0 + 4.0 * b_R)
        slip_out.append(dict(state=label, eta_eff_Pas=round(eta_eff, 2), b_over_R=round(b_R, 4), Uw_50um_over_U=round(uw_U, 3)))
        print(f"  Slip ({label:26s}): eta_eff={eta_eff:6.2f} Pa.s => b/R={b_R:.4f}, U_w(50um)/U={uw_U:.3f}")
    out["depletion_slip"] = slip_out

    # 4. Linear stability summary
    print("\n=== 4. Linear stability summary ===")
    out["linear_stability_gf01"] = ls_mod.compute_linear_stability(g0=0.5, gf=0.1, kap_mult=1.0, verbose=True)
    out["linear_stability_gf05"] = ls_mod.compute_linear_stability(g0=0.5, gf=0.5, kap_mult=1.0, verbose=False)

    out_path = os.path.join(HERE, "analytical_summary.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {out_path}")


if __name__ == "__main__":
    main()
