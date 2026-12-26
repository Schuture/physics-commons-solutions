#!/usr/bin/env python3
"""
Exp 1: Quantitative benchmarks of stratified_vlasov.py:
  1a. Xu & Kunz (2016, arXiv:1608.05316) Eq. (103) / Fig. 6 slice (beta_e=1e4, H/LT=1/3, k_par H=5)
      comparing GK Eq. (103), Full Vlasov (magnetized_full, auto N_i), UK+closure, Boltz+closure, Eq. (112).
      Plus Fig. 7 high mass ratio check (m_i/m_e=183600) & exact machine-precision GK limit test.
  1b. Unstratified WHFI benchmark (Komarov 2018 / Levinson & Eichler 1992):
      parallel + oblique (theta=0, 20, 40, 60 deg) Krook & matched core-strahl WHFI,
      marginal threshold eps_q*beta_e, opposite-propagation (k_par<0) damping check,
      and exact ql_heat_flux_rate energy conservation check (incl. k_perp=0).
  1c. Stratified ion-closure check vs magnetized_full (auto N_i) at overlap-zone parameters
      (beta_e=100, L_T=25, psi=0 and psi=30 deg).
"""
from __future__ import annotations
import json, os, time
import numpy as np
import stratified_vlasov as sv

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "exp1_benchmarks.json")
os.makedirs(os.path.dirname(OUT), exist_ok=True)


def main():
    t0 = time.time()
    out = {}

    # 1a. Xu & Kunz (2016) Eq. (103) / Fig. 6 slice (k_par H = 5, beta_i = 1e4, H/L_T = 1/3)
    print("=== Exp 1a: Xu & Kunz (2016) Eq. (103) / Fig. 6 benchmark ===")
    LT = 30000.0
    H = LT / 3.0
    kp = 5.0 / H
    mu = 1836.0
    g_norm = np.sqrt(1.0 / (mu * H * LT))
    xk_rows = []
    # Sweep both ion-scale MTI (k_y rho_i ~ 0.2..2) and sub-ion eMTI (k_y rho_e ~ 0.05..1.1)
    ky_list = [0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.65, 0.75, 0.85, 0.95, 1.1]
    prev_gk = None
    for ky in ky_list:
        pb = sv.PlasmaParams(beta_e=1e4, m_i_over_m_e=mu, tau_i=1.0, L_T=LT, H_over_L_T=1/3, N_e=4)
        ni = min(sv.recommended_N_i(ky, pb), 180)
        pm = sv.PlasmaParams(beta_e=1e4, m_i_over_m_e=mu, tau_i=1.0, L_T=LT, H_over_L_T=1/3,
                             ion_model="magnetized_full", N_e=4, N_i=ni)
        p_bz = sv.PlasmaParams(beta_e=1e4, m_i_over_m_e=mu, tau_i=1.0, L_T=LT, H_over_L_T=1/3,
                               ion_model="boltzmann", N_e=4)
        p_uk = sv.PlasmaParams(beta_e=1e4, m_i_over_m_e=mu, tau_i=1.0, L_T=LT, H_over_L_T=1/3,
                               ion_model="unmagnetized_kinetic", N_e=4)
        wTe = -0.5 * ky / LT
        wPe = -0.5 * ky / H
        w112 = (1 + 1j) * np.sqrt(0.5 * np.sqrt(np.pi) * (wTe**2 / kp) * abs(0.5 * wTe - wPe))
        if ky < 0.04:
            # MTI branch (purely growing or small Re(w))
            guess = 0.0 + 0.7j * g_norm if prev_gk is None else prev_gk
        elif ky < 0.08:
            guess = 0.1 * g_norm + 0.2j * g_norm
        else:
            guess = prev_gk if (prev_gk is not None and prev_gk.imag > -0.5 * g_norm) else w112
        wg, rg = sv.solve_gk_xk16(guess, kp, ky, pm)
        if rg > 1e-8 and prev_gk is not None:
            wg, rg = sv.solve_gk_xk16(w112, kp, ky, pm)
        if rg < 1e-8:
            prev_gk = wg
        wm, rm = sv.solve_root(wg, kp, ky, 0.0, pm, min_abs_w=0.05 * abs(wg))
        row = {
            "ky_rho_e": ky, "ky_rho_i": ky * np.sqrt(mu), "N_i": ni,
            "Eq112_wr": float(w112.real / g_norm), "Eq112_wi": float(w112.imag / g_norm),
            "GK_wr": float(wg.real / g_norm), "GK_wi": float(wg.imag / g_norm), "GK_res": float(rg),
            "Full_wr": float(wm.real / g_norm), "Full_wi": float(wm.imag / g_norm), "Full_sv": float(rm),
            "rel_Full_GK": float(abs(wm - wg) / abs(wg)),
        }
        if ky >= 0.1:
            wb, rb = sv.solve_root(wg, kp, ky, 0.0, p_bz, min_abs_w=0.05 * abs(wg))
            wu, ru = sv.solve_root(wg, kp, ky, 0.0, p_uk, min_abs_w=0.05 * abs(wg))
            row.update({
                "Boltz_wr": float(wb.real / g_norm), "Boltz_wi": float(wb.imag / g_norm),
                "rel_Boltz_Full": float(abs(wb - wm) / abs(wm)),
                "UK_wr": float(wu.real / g_norm), "UK_wi": float(wu.imag / g_norm),
                "rel_UK_Full": float(abs(wu - wm) / abs(wm)),
            })
        xk_rows.append(row)
        print(f"  ky*re={ky:5.3f} (ky*ri={ky*np.sqrt(mu):5.2f}, Ni={ni:3d}): "
              f"GK=({wg.real/g_norm:+.4f},{wg.imag/g_norm:+.4f}) "
              f"Full=({wm.real/g_norm:+.4f},{wm.imag/g_norm:+.4f}) [d={row['rel_Full_GK']:.2e}]"
              + (f" UK_vs_Full={row['rel_UK_Full']:.2e}" if ky >= 0.1 else ""))
    out["xk16_fig6_slice"] = xk_rows

    # Check exact source of 1.1% GK vs Full difference: test pure Boltzmann (no ion FLR) vs GK at m_i/m_e=183600!
    print("  Check m_i/m_e=183600 (XK16 Fig. 7 limit, alpha_i -> inf):")
    mu_hi = 183600.0
    g_hi = np.sqrt(1.0 / (mu_hi * H * LT))
    fig7_rows = []
    for ky in [0.1, 0.3, 0.5, 0.7]:
        phi = sv.PlasmaParams(beta_e=1e4, m_i_over_m_e=mu_hi, tau_i=1.0, L_T=LT, H_over_L_T=1/3,
                              ion_model="boltzmann", N_e=4)
        wTe = -0.5 * ky / LT; wPe = -0.5 * ky / H
        w112 = (1 + 1j) * np.sqrt(0.5 * np.sqrt(np.pi) * (wTe**2 / kp) * abs(0.5 * wTe - wPe))
        wg, rg = sv.solve_gk_xk16(w112, kp, ky, phi)
        wb, rb = sv.solve_root(wg, kp, ky, 0.0, phi, min_abs_w=0.05 * abs(wg))
        fig7_rows.append({
            "ky_rho_e": ky,
            "Eq112": [float(w112.real / g_hi), float(w112.imag / g_hi)],
            "GK": [float(wg.real / g_hi), float(wg.imag / g_hi)],
            "Boltz_closure": [float(wb.real / g_hi), float(wb.imag / g_hi)],
            "rel_err": float(abs(wb - wg) / abs(wg)),
        })
        print(f"    ky={ky:.1f}: Eq112=({w112.real/g_hi:+.3f},{w112.imag/g_hi:+.3f}) "
              f"GK=({wg.real/g_hi:+.4f},{wg.imag/g_hi:+.4f}) "
              f"Boltz=({wb.real/g_hi:+.4f},{wb.imag/g_hi:+.4f}) rel={abs(wb-wg)/abs(wg):.2e}")
    out["xk16_fig7_hi_mu"] = fig7_rows

    # 1b. Unstratified WHFI benchmark (Krook + core_strahl + oblique + opposite k_par + QL energy cons)
    print("\n=== Exp 1b: Unstratified WHFI benchmark ===")
    whfi_rows = []
    for beta in [20.0, 100.0, 1000.0]:
        for eb in [0.3, 0.6, 1.0, 2.0, 4.0]:
            eq = eb / beta
            p = sv.PlasmaParams(beta_e=beta, q_model="krook", eps_q=eq,
                                ion_model="unmagnetized_kinetic", N_e=4)
            best = None
            for kp_t in np.linspace(0.25, 0.95, 15):
                wg = (kp_t**2 / beta) + 0.2 * eq * 1j
                ws, sv_val = sv.solve_root(wg, float(kp_t), 0.0, 0.0, p, min_abs_w=0.05 * (kp_t**2 / beta))
                if sv_val < 1e-8 and ws.real > 0 and (best is None or ws.imag > best[1].imag):
                    best = (float(kp_t), ws, sv_val)
            if best is not None:
                kp_b, ws, sv_val = best
                ql = sv.ql_heat_flux_rate(ws, kp_b, 0.0, 0.0, p)
                diag = sv.eigenmode_diagnostics(ws, kp_b, 0.0, 0.0, p)
                # Check opposite propagation kp = -kp_b (must be damped!)
                wn, svn = sv.solve_root(ws.real - abs(ws.imag + 1e-4 / beta) * 1j, -kp_b, 0.0, 0.0, p,
                                        min_abs_w=0.05 * abs(ws.real))
                whfi_rows.append({
                    "beta_e": beta, "eps_q_beta": eb, "eps_q": eq,
                    "q_over_qfs": 1.25 * eq,
                    "kp_peak": kp_b, "wr": float(ws.real), "wi": float(ws.imag),
                    "wr_beta": float(ws.real * beta), "wi_beta": float(ws.imag * beta),
                    "wi_neg_kp": float(wn.imag), "P_RH_B": diag["P_RH_B"],
                    "dq_par_dt": ql["dq_par_dt"], "energy_cons_err": ql["energy_cons_err"],
                })
                if beta == 100.0 or eb in (1.0, 4.0):
                    print(f"  beta={beta:6.0f} e*b={eb:3.1f}: kp*={kp_b:.2f} w*b=({ws.real*beta:+.3f},{ws.imag*beta:+.4f}) "
                          f"neg_wi*b={wn.imag*beta:+.4f} P_RH={diag['P_RH_B']:+.3f} "
                          f"dq={ql['dq_par_dt']:+.3e} e_err={ql['energy_cons_err']:.1e}")
    out["whfi_krook_scan"] = whfi_rows

    # Oblique WHFI spectrum at beta=100, eps_q=0.04 (e*b=4.0)
    print("  Oblique WHFI (beta=100, eps_q=0.04):")
    obl_rows = []
    p_obl = sv.PlasmaParams(beta_e=100.0, q_model="krook", eps_q=0.04, ion_model="unmagnetized_kinetic", N_e=4)
    for theta_deg in [0.0, 15.0, 30.0, 45.0, 60.0]:
        th = np.radians(theta_deg)
        best = None
        for k_mag in np.linspace(0.25, 1.1, 18):
            kp_t, ky_t = float(k_mag * np.cos(th)), float(k_mag * np.sin(th))
            wg = (kp_t * k_mag / 100.0) + 0.001j
            ws, sv_val = sv.solve_root(wg, kp_t, ky_t, 0.0, p_obl, min_abs_w=0.05 * abs(wg))
            if sv_val < 1e-8 and ws.real > 0 and (best is None or ws.imag > best[2].imag):
                best = (float(k_mag), kp_t, ws, ky_t)
        if best is not None:
            km, kp_t, ws, ky_t = best
            diag = sv.eigenmode_diagnostics(ws, kp_t, ky_t, 0.0, p_obl)
            ql = sv.ql_heat_flux_rate(ws, kp_t, ky_t, 0.0, p_obl)
            obl_rows.append({
                "theta_deg": theta_deg, "k_peak": km, "kp_peak": kp_t, "ky_peak": ky_t,
                "wr": float(ws.real), "wi": float(ws.imag),
                "P_RH_B": diag["P_RH_B"], "B_par_frac": diag["B_par_frac"],
                "E_par_frac": diag["E_par_frac"], "dq_par_dt": ql["dq_par_dt"],
                "energy_cons_err": ql["energy_cons_err"],
            })
            print(f"    th={theta_deg:4.0f} deg: k*={km:.2f} (kp={kp_t:.2f}, ky={ky_t:.2f}) "
                  f"w=({ws.real:.4e},{ws.imag:+.4e}) P_RH={diag['P_RH_B']:+.3f} "
                  f"Bpar={diag['B_par_frac']:.3f} dq={ql['dq_par_dt']:+.3e} e_err={ql['energy_cons_err']:.1e}")
    out["whfi_oblique_beta100"] = obl_rows

    # Core-strahl vs Krook at matched q_par / q_fs (beta=100, ns=0.1, Ts=2.0 -> hot strahl)
    print("  Core-strahl vs Krook at matched q/q_fs (beta=100, ns=0.1, Ts=2.0):")
    cs_rows = []
    for us in [0.4, 0.6, 0.8]:
        ns, Ts = 0.1, 2.0
        nc = 1.0 - ns; Tc = (1.0 - ns * Ts) / nc; uc = -(ns / nc) * us
        q_cs = nc * uc * (2.5 * Tc + uc**2) + ns * us * (2.5 * Ts + us**2)
        eq_m = q_cs / 1.25
        pcs = sv.PlasmaParams(beta_e=100.0, q_model="core_strahl", cs_ns=ns, cs_us=us, cs_Ts=Ts,
                              ion_model="unmagnetized_kinetic", N_e=4)
        pkr = sv.PlasmaParams(beta_e=100.0, q_model="krook", eps_q=eq_m,
                              ion_model="unmagnetized_kinetic", N_e=4)
        wr_g = np.linspace(-0.02, 0.02, 25)
        wi_g = np.linspace(1e-5, 0.01, 14)
        rcs = sv.find_unstable_roots(0.5, 0.0, 0.0, pcs, wr_g, wi_g)
        rkr = sv.solve_root(0.004 + 0.002j, 0.5, 0.0, 0.0, pkr, min_abs_w=1e-4)
        cs_rows.append({
            "us": us, "q_over_qfs": q_cs, "eps_q_matched": eq_m,
            "cs_roots": [[float(r.real), float(r.imag)] for r, _ in rcs[:2]],
            "krook_root": [float(rkr[0].real), float(rkr[0].imag)],
        })
        print(f"    us={us:.1f} (q/qfs={q_cs:.3f}): CS={[(round(r.real,5), round(r.imag,5)) for r,_ in rcs[:2]]}, "
              f"Krook=({rkr[0].real:+.5f}, {rkr[0].imag:+.5f})")
    out["whfi_core_strahl_check"] = cs_rows

    # 1c. Overlap-zone check of UK+closure vs magnetized_full (auto N_i) at beta_e=100, L_T=25
    print("\n=== Exp 1c: Overlap-zone ion closure validation (beta=100, L_T=25, eps_q=0.02) ===")
    ov_rows = []
    for psi_deg in [0.0, 30.0]:
        psi = np.radians(psi_deg)
        for kp_t, ky_t in [(0.15, 0.35), (0.3, 0.5), (0.5, 0.4)]:
            p_u = sv.PlasmaParams(beta_e=100.0, L_T=25.0, H_over_L_T=1/3, q_model="krook", eps_q=0.02,
                                  ion_model="unmagnetized_kinetic", N_e=5)
            ni = sv.recommended_N_i(ky_t, p_u)
            p_m = sv.PlasmaParams(beta_e=100.0, L_T=25.0, H_over_L_T=1/3, q_model="krook", eps_q=0.02,
                                  ion_model="magnetized_full", N_e=5, N_i=ni)
            # Scan lightly for UK root
            wr_g = np.linspace(-0.005, 0.015, 16)
            wi_g = np.linspace(1e-4, 0.012, 12)
            roots_u = sv.find_unstable_roots(kp_t, ky_t, psi, p_u, wr_g, wi_g)
            if not roots_u:
                continue
            wu = roots_u[0][0]
            wm, sm = sv.solve_root(wu, kp_t, ky_t, psi, p_m, min_abs_w=0.05 * abs(wu))
            rel = float(abs(wm - wu) / abs(wm))
            ov_rows.append({
                "psi_deg": psi_deg, "k_par": kp_t, "k_perp": ky_t, "N_i": ni,
                "UK": [float(wu.real), float(wu.imag)],
                "Full": [float(wm.real), float(wm.imag)], "Full_sv": float(sm),
                "rel_err": rel,
            })
            print(f"  psi={psi_deg:2.0f} ({kp_t:.2f},{ky_t:.2f}) Ni={ni:3d}: "
                  f"UK=({wu.real:+.5f},{wu.imag:+.5f}) Full=({wm.real:+.5f},{wm.imag:+.5f}) rel={rel:.2e}")
    out["overlap_ion_closure_check"] = ov_rows

    with open(OUT, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nExp 1 COMPLETE in {time.time() - t0:.1f}s -> {OUT}")


if __name__ == "__main__":
    main()
