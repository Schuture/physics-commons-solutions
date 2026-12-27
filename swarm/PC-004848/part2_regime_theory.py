#!/usr/bin/env python3
"""
PC-004848 Part 2: Analytical Momentum-Energy Conservation Theorem & Scale-Separation
Regime Map (L/d_i, c/v_Ai, beta_e, T_i/(Z T_e), Z, m_i/m_e) for IAI in Reconnection.

Computes exact dimensionless mappings and regime boundaries connecting macroscopic
reconnection parameters to kinetic Vlasov-Poisson IAI parameters:
  1. Dimensionless reconnection electric drive:
         E_tilde_rec = E_rec / sqrt(4*pi*n_e*T_e) = R * sqrt(2/beta_e) * (v_Ai / c)
                     = R * sqrt(2/beta_e) * (1/sqrt(mu)) * (Omega_ce / omega_pe)
  2. Effective layer replenishment rate (inverse transit time in omega_pi units):
         nu_repl / omega_pi = (v_tr / v_Ai) * (v_Ai / c) * (d_i / L_dr)
     - In-plane outflow IAI: v_tr ~ v_Ai, L_dr ~ L_IDR (5-10 d_i or macroscopic L)
     - Out-of-plane EDR IAI (non-stagnating cross-sheet convection): v_tr = R*v_Ai, L_dr = delta_sheet
     - Out-of-plane X-point stagnation region: tau_res ~ (d_i / (R*v_Ai)) * ln(d_i / delta_e)
  3. Exact Vlasov-Poisson Momentum-Energy Conservation Ceiling (Theorem 2.1):
         E_anom_bar / E_rec <= (d / (2*R)) * (Delta T_i / (Z T_e))
                               * (c_s0 / v_{ph,eff}) * sqrt(beta_e / 2)
                               * (v_tr / v_Ai) * (d_i / L_dr)
     where d is heated ion dimensionality (1 in 1D1V, 2 in 2D2V, 3 in 3D3V),
     and v_{ph,eff}/c_s0 >= (v_ph/c_s0) / <cos(theta)>_{Qi}.
  4. Exact Saturation-Drift / Buneman-Overshoot Scaling (Theorem 2.2):
         U_{d,sat} / v_te ~ sqrt(2 * N_0 * sqrt(mu) * E_tilde_rec / alpha_gamma)
                          = sqrt(2 * N_0 * R * sqrt(2/beta_e) * (v_Ae / c) / alpha_gamma)
  5. Exact High-beta_e Window for Appreciable Out-of-Plane Anomalous Resistivity (Theorem 2.3):
         beta_{e,min}^{anom} <= beta_e <= beta_{e,max}^{stab}
     simultaneously requiring E_anom_bar/E_rec >= f_app (e.g. 0.1 or 0.5) AND U_{d,z} > u_{d,crit}.
"""

import json
import math
import os
import sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import part1_dispersion as p1


def compute_regime_map():
    e_max = p1.make_electron_dist("maxwellian")
    out = {}

    # 1. Quantitative evaluation of Theorem 2.1 ceiling across canonical physical regimes
    # Use conservative saturation ceiling alpha_sat = Delta T_i / (Z T_e) from exact kinetic
    # marginal threshold (or observed ~0.15-0.25 from Part 3 Vlasov/2D-QL & Li+2025 ~0.10)
    # and v_{ph,eff}/c_s0 ~ 1.0 (1D) to 1.4 (2D oblique, <cos theta> ~ 0.7).
    regimes = [
        {
            "name": "Li+2025 2D PIC (in-plane outflow, Ti0/Te0=0.02)",
            "Z": 1, "A": 1, "mu": 100.0, "beta_e": 0.2, "R": 0.2,
            "c_vAi": 20.0, "L_dr_di": 8.0, "v_tr_vAi": 1.0, "d_ion": 2,
            "alpha_sat": 0.10, "vph_eff_cs0": 1.2, "geometry": "in_plane_outflow",
        },
        {
            "name": "Realistic scale-sep in-plane outflow (L_dr=10 d_i, c/vAi=1000)",
            "Z": 1, "A": 1, "mu": 1836.15, "beta_e": 0.2, "R": 0.1,
            "c_vAi": 1000.0, "L_dr_di": 10.0, "v_tr_vAi": 1.0, "d_ion": 3,
            "alpha_sat": 0.15, "vph_eff_cs0": 1.4, "geometry": "in_plane_outflow",
        },
        {
            "name": "Macroscopic solar-corona sheet (in-plane, L_dr=1000 d_i, beta_e=0.05)",
            "Z": 1, "A": 1, "mu": 1836.15, "beta_e": 0.05, "R": 0.1,
            "c_vAi": 300.0, "L_dr_di": 1000.0, "v_tr_vAi": 1.0, "d_ion": 3,
            "alpha_sat": 0.15, "vph_eff_cs0": 1.4, "geometry": "in_plane_outflow",
        },
        {
            "name": "Solar-wind sub-ion CS (in-plane, L_dr=5 d_i, beta_e=1.0, c/vAi=5000)",
            "Z": 1, "A": 1, "mu": 1836.15, "beta_e": 1.0, "R": 0.1,
            "c_vAi": 5000.0, "L_dr_di": 5.0, "v_tr_vAi": 1.0, "d_ion": 3,
            "alpha_sat": 0.15, "vph_eff_cs0": 1.4, "geometry": "in_plane_outflow",
        },
        {
            "name": "Magnetotail X-point EDR stagnation (out-of-plane, beta_e=0.2, delta=2 d_e, cold fc=0.1)",
            "Z": 1, "A": 1, "mu": 1836.15, "beta_e": 0.2, "R": 0.1,
            "c_vAi": 300.0, "L_dr_di": math.log(math.sqrt(1836.15) / 2.0), "v_tr_vAi": 0.1, "d_ion": 3,
            "alpha_sat": 0.10, "vph_eff_cs0": 1.4, "geometry": "out_of_plane_stagnation",
        },
        {
            "name": "Magnetotail cross-sheet convective EDR (delta=2 d_e, non-stagnating)",
            "Z": 1, "A": 1, "mu": 1836.15, "beta_e": 0.2, "R": 0.1,
            "c_vAi": 300.0, "L_dr_di": 2.0 / math.sqrt(1836.15), "v_tr_vAi": 0.1, "d_ion": 3,
            "alpha_sat": 0.15, "vph_eff_cs0": 1.4, "geometry": "out_of_plane_convective",
        },
        {
            "name": "High-beta_e laser reconnection (Ar Z=18, A=40, beta_e=4, delta=0.1 d_i)",
            "Z": 18, "A": 40, "mu": (40.0 / 18.0) * 1836.15, "beta_e": 4.0, "R": 0.1,
            "c_vAi": 1500.0, "L_dr_di": 0.1, "v_tr_vAi": 0.1, "d_ion": 3,
            "alpha_sat": 0.20, "vph_eff_cs0": 1.4, "geometry": "out_of_plane_convective",
        },
        {
            "name": "High-beta_e astrophysical/solar-wind CS (beta_e=10, delta=2 d_e stagnation X-point)",
            "Z": 1, "A": 1, "mu": 1836.15, "beta_e": 10.0, "R": 0.1,
            "c_vAi": 5000.0, "L_dr_di": math.log(math.sqrt(1836.15) / 2.0), "v_tr_vAi": 0.1, "d_ion": 3,
            "alpha_sat": 0.15, "vph_eff_cs0": 1.4, "geometry": "out_of_plane_stagnation",
        },
    ]

    evals = []
    for r in regimes:
        mu = r["mu"]
        be = r["beta_e"]
        R = r["R"]
        c_vAi = r["c_vAi"]
        E_tilde = R * math.sqrt(2.0 / be) / c_vAi
        nu_repl_wpi = (r["v_tr_vAi"] / c_vAi) / r["L_dr_di"]
        # Theorem 2.1 exact upper bound on E_anom_bar / E_rec
        bound = (
            (r["d_ion"] / (2.0 * R))
            * r["alpha_sat"]
            * (1.0 / r["vph_eff_cs0"])
            * math.sqrt(be / 2.0)
            * r["v_tr_vAi"]
            * (1.0 / r["L_dr_di"])
        )
        # Check algebraic equivalence: bound == (d/2 * alpha_sat * nu_repl_wpi) / (vph_eff_cs0 * E_tilde)
        bound_check = (0.5 * r["d_ion"] * r["alpha_sat"] * nu_repl_wpi) / (r["vph_eff_cs0"] * E_tilde)
        assert abs(bound - bound_check) / max(bound, 1e-15) < 1e-12

        # Theorem 2.2 saturation drift U_{d,sat}/v_te (N_0 = 10, alpha_gamma = 0.20)
        Ud_sat_vte = math.sqrt(2.0 * 10.0 * math.sqrt(mu) * E_tilde / 0.20)
        evals.append({
            "name": r["name"],
            "geometry": r["geometry"],
            "mu": mu, "beta_e": be, "c_vAi": c_vAi, "L_dr_di": r["L_dr_di"],
            "E_tilde_rec": E_tilde,
            "sqrt_mu_E_tilde": math.sqrt(mu) * E_tilde,
            "nu_repl_wpi": nu_repl_wpi,
            "Ud_sat_vte_est": Ud_sat_vte,
            "bound_Eanom_over_Erec": bound,
            "verdict": (
                "Heating-dominated (anomalous drag negligible)" if bound < 0.1
                else ("Borderline / marginal anomalous contribution" if bound < 0.5
                      else "Conservation-allowed appreciable anomalous drag (subject to runaway & stability)")
            ),
        })
        print(f"  {r['name'][:56]:56s} | E~={E_tilde:.2e} | nu/wpi={nu_repl_wpi:.2e} | "
              f"Ud_sat={Ud_sat_vte:.2f} | bound={bound:.4f}")
    out["regime_evaluations"] = evals

    # 2. Exact High-beta_e Window Theorem (Theorem 2.3) for Out-of-Plane IAI
    # Given sheet thickness delta/d_e, stability requires:
    #   U_dz / c_s0 = sqrt(2/beta_e) * sqrt(mu) / (delta/d_e) > u_{d,crit}/c_s0
    #   => beta_e < beta_{e,max}^{stab} = 2 * mu / [ (delta/d_e)^2 * (u_{d,crit}/c_s0)^2 ]
    # Meanwhile conservation bound for E_anom_bar / E_rec >= f_app (say f_app = 0.2):
    #   (d/2) * alpha_sat * (c_s0/v_{ph,eff}) * sqrt(beta_e/2) * (d_i / L_eff) >= f_app
    #   => beta_e >= beta_{e,min}^{anom} = 2 * [ (2 * f_app * vph_eff/c_s0 * L_eff/d_i) / (d * alpha_sat) ]^2
    windows = []
    for sp_label, mu in [("H+ (mu=1836)", 1836.15), ("Ar18+ (mu=4080)", (40.0 / 18.0) * 1836.15), ("PIC (mu=100)", 100.0)]:
        cs0 = 1.0 / math.sqrt(mu)
        for theta in [0.02, 0.05, 0.10]:
            ud_c, _, _ = p1.find_marginal_drift(
                e_max,
                lambda v, m=mu, t=theta: p1.ion_Fprime_single(v, m, t),
                lambda v, m=mu, t=theta: p1.ion_chi_unscaled_single(v, m, t),
                mu,
            )
            ud_c_cs0 = ud_c / cs0
            for delta_de in [1.0, 2.0, 5.0]:
                be_max_stab = 2.0 * mu / ((delta_de * ud_c_cs0) ** 2)
                # Two geometric cases for L_eff / d_i (with d=3, alpha_sat=0.15, vph_eff/cs0=1.4, f_app=0.2):
                # (a) X-point stagnation: L_eff/d_i = ln(sqrt(mu)/delta_de)
                L_stag = max(1.0, math.log(math.sqrt(mu) / delta_de))
                be_min_stag = 2.0 * ((2.0 * 0.2 * 1.4 * L_stag) / (3.0 * 0.15)) ** 2
                # (b) Convective non-stagnating EDR: L_eff/d_i = delta_de / sqrt(mu)
                L_conv = delta_de / math.sqrt(mu)
                be_min_conv = 2.0 * ((2.0 * 0.2 * 1.4 * L_conv) / (3.0 * 0.15)) ** 2
                windows.append({
                    "species": sp_label, "mu": mu, "theta": theta,
                    "delta_de": delta_de, "ud_crit_cs0": float(ud_c_cs0),
                    "beta_e_max_stab": float(be_max_stab),
                    "beta_e_min_anom_stagnation_f02": float(be_min_stag),
                    "window_open_stagnation": bool(be_max_stab > be_min_stag),
                    "beta_e_min_anom_convective_f02": float(be_min_conv),
                    "window_open_convective": bool(be_max_stab > be_min_conv),
                })
    out["high_beta_windows"] = windows
    print("\n=== High-beta_e Window for Out-of-Plane Anomalous Drag (f_app=0.2, delta=2 d_e) ===")
    for w in windows:
        if w["delta_de"] == 2.0:
            print(f"  {w['species']:16s} th={w['theta']:.2f}: beta_max_stab={w['beta_e_max_stab']:8.1f} | "
                  f"stag beta_min={w['beta_e_min_anom_stagnation_f02']:6.1f} (open={w['window_open_stagnation']}) | "
                  f"conv beta_min={w['beta_e_min_anom_convective_f02']:6.4f} (open={w['window_open_convective']})")

    here = os.path.dirname(os.path.abspath(__file__))
    out_path = os.path.join(here, "part2_regime_map.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    compute_regime_map()
