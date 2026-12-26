#!/usr/bin/env python3
"""
Golden JPAC Benchmark & Analyticity/Convergence Verification for PC-002363.
Reads exclusively from submission/PC-002363/data/ (zero dependency on .tmp/).
"""
import json
import os
import sys
import numpy as np
import pandas as pd

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.normpath(os.path.join(SCRIPT_DIR, "..", "data"))
sys.path.insert(0, SCRIPT_DIR)

from amplitudes import (
    M_PI0, M_KS, M_RHO, M_JPSI,
    cm_loop_scalar, cm_loop_real_array, cm_loop_quadrature,
    eval_T_and_a_kmatrix, check_unitarity, count_first_sheet_poles,
    find_poles_and_residues, omega_array, pipi_scattering_observables,
)

N_JPSI = 1.311e9
BIN_DM = 0.015  # 15 MeV bin width in BESIII 1506.00546 and 1808.06946


def compute_pole_branching_fractions(pole, masses=(M_PI0, M_KS)):
    """
    Compute isolated-pole radiative branching fractions BR(J/psi -> gamma R -> gamma pi pi)
    and BR(J/psi -> gamma R -> gamma K Kbar) in units of 1e-5 from exact pole residue R_{a,i}:
      I_i(m) = p_i(m^2) |a_i(m^2)|^2  [efficiency- & daughter-BR-corrected events / 15 MeV bin].
    Evaluates BOTH exact integrated yield over [max(1.0, 2m_i), 2.5] GeV and analytic narrow-width
    formula pi * p_i(M^2) * |R_{a,i}|^2 / (2 M^2 Gamma * dm), with exact isospin factors
    3 (pi0 pi0 -> pi pi) and 4 (Ks Ks -> K Kbar).
    """
    sp = pole["w"] ** 2
    M = pole["M_MeV"] / 1000.0
    G = pole["Gamma_MeV"] / 1000.0
    Ra = pole["p_rad"]
    iso = (3.0, 4.0)
    br_int = []
    br_nw = []
    for i, m_h in enumerate(masses):
        m_lo = max(1.0, 2.0 * m_h + 1e-6)
        ms = np.linspace(m_lo, 2.5, 1500)
        ss = ms * ms
        ps = 0.5 * np.sqrt(np.maximum(ss - 4.0 * m_h * m_h, 0.0))
        integrand = ps * (np.abs(Ra[i]) ** 2) / (np.abs(sp - ss) ** 2)
        n_ev_int = np.trapezoid(integrand, ms) / BIN_DM
        br_int.append(float(iso[i] * n_ev_int / N_JPSI * 1e5))

        p_M = 0.5 * np.sqrt(max(M * M - 4.0 * m_h * m_h, 0.0))
        n_ev_nw = (np.pi * p_M * (np.abs(Ra[i]) ** 2)) / (2.0 * M * M * G * BIN_DM)
        br_nw.append(float(iso[i] * n_ev_nw / N_JPSI * 1e5))
    return {
        "BR_pipi_1e5": br_int[0],
        "BR_KK_1e5": br_int[1],
        "BR_2body_1e5": br_int[0] + br_int[1],
        "BR_pipi_nw_1e5": br_nw[0],
        "BR_KK_nw_1e5": br_nw[1],
        "BR_2body_nw_1e5": br_nw[0] + br_nw[1],
    }


def run_quadrature_convergence():
    """Verify closed-form Chew-Mandelstam loop against Gauss-Legendre quadrature."""
    test_points = [
        (complex(1.50 ** 2, 0.0), M_PI0, 0, 0.6),
        (complex(1.75 ** 2, 0.0), M_KS,  0, 0.6),
        (complex(2.10 ** 2, 0.0), M_RHO, 0, 0.6),
        (complex(1.75 ** 2, 0.0), M_KS,  2, 0.6),
        (complex(1.70, 0.15) ** 2, M_KS, 0, 0.6),
        (complex(1.52, 0.08) ** 2, M_KS, 2, 0.0),
    ]
    n_list = [16, 32, 64, 128, 256]
    rows = []
    for n_gl in n_list:
        errs = []
        for s, m, J, sL in test_points:
            exact = cm_loop_scalar(s, m, J, sL, 1)
            quad = cm_loop_quadrature(s, m, J, sL, n_gl=n_gl)
            errs.append(abs(exact - quad) / max(abs(exact), 1e-12))
        rows.append({
            "N_GL": n_gl,
            "max_rel_err": float(max(errs)),
            "median_rel_err": float(np.median(errs)),
        })
    return rows


def run_golden_benchmark():
    df_pi = pd.read_csv(os.path.join(DATA_DIR, "besiii_pipi_nominal.csv"))
    df_kk = pd.read_csv(os.path.join(DATA_DIR, "besiii_ksks_nominal.csv"))
    df_sc = pd.read_csv(os.path.join(DATA_DIR, "pipi_sinn_scattering.csv"))
    with open(os.path.join(DATA_DIR, "jpac_benchmark_params.json")) as f:
        jpac_models = json.load(f)

    # Common evaluation grid (both besiii_pipi_nominal.csv and besiii_ksks_nominal.csv share
    # identical 101 mass bin centers 0.9975..2.4975 GeV in 15 MeV steps).
    m_pi_arr = df_pi["mass_GeV"].to_numpy()
    m_kk_arr = df_kk["mass_GeV"].to_numpy()
    s_pi = m_pi_arr ** 2
    s_kk = m_kk_arr ** 2
    s_sc = df_sc["mass_GeV"].to_numpy() ** 2

    masses_3ch = np.array([M_PI0, M_KS, M_RHO])
    Js_S = (0, 0, 0)
    Js_D = (2, 2, 0)  # JPAC convention: l_{rhorho} = 0 even in D-wave

    def eval_wave_on_grid(ss, wave_dict, Js, sL, w_mode, J_power):
        I_loop = np.array([cm_loop_real_array(ss, masses_3ch[k], Js[k], sL) for k in range(3)])
        w_arr = omega_array(ss, w_mode)
        Egam = (M_JPSI ** 2 - ss) / (2.0 * np.sqrt(ss))
        p_bar = np.vstack([
            0.5 * np.sqrt(np.maximum(ss - 4.0 * M_PI0 ** 2, 0.0)),
            0.5 * np.sqrt(np.maximum(ss - 4.0 * M_KS ** 2, 0.0)),
        ])
        g = np.array(wave_dict["g"], dtype=np.float64)
        m2 = np.array(wave_dict["m2"], dtype=np.float64)
        c0 = np.array(wave_dict["c0"], dtype=np.float64)
        c1 = np.array(wave_dict["c1"], dtype=np.float64)
        c2 = np.array(wave_dict["c2"], dtype=np.float64)
        a_num = np.array(wave_dict["a_num"], dtype=np.float64)
        return eval_T_and_a_kmatrix(ss, I_loop, w_arr, g, m2, c0, c1, c2, 1, a_num, Egam, p_bar, J_power)

    results = {"quadrature_convergence": run_quadrature_convergence(), "models": {}}

    print("=== Quadrature Convergence (vs exact closed-form cm_loop_scalar) ===")
    for row in results["quadrature_convergence"]:
        print(f"  N_GL={row['N_GL']:3d}: max_rel_err={row['max_rel_err']:.3e}, median={row['median_rel_err']:.3e}")

    print("\n=== Golden JPAC Benchmark (4 published 3-channel models, ZERO refitting) ===")
    for tag, md in jpac_models.items():
        sL = md["sL"]
        w_mode = md["w_mode"]

        # Evaluate at exact pipi and ksks bin centers
        aS_pi, _ = eval_wave_on_grid(s_pi, md["S"], Js_S, sL, w_mode, 0)
        aD_pi, _ = eval_wave_on_grid(s_pi, md["D"], Js_D, sL, w_mode, 2)
        aS_kk, _ = eval_wave_on_grid(s_kk, md["S"], Js_S, sL, w_mode, 0)
        aD_kk, _ = eval_wave_on_grid(s_kk, md["D"], Js_D, sL, w_mode, 2)

        p_pi = 0.5 * np.sqrt(np.maximum(s_pi - 4.0 * M_PI0 ** 2, 0.0))
        p_kk = 0.5 * np.sqrt(np.maximum(s_kk - 4.0 * M_KS ** 2, 0.0))

        IS_pi = p_pi * np.abs(aS_pi[0]) ** 2
        ID_pi = p_pi * np.abs(aD_pi[0]) ** 2
        ph_pi = np.degrees(np.angle(aS_pi[0] * np.conj(aD_pi[0])))

        IS_kk = p_kk * np.abs(aS_kk[1]) ** 2
        ID_kk = p_kk * np.abs(aD_kk[1]) ** 2
        ph_kk = np.degrees(np.angle(aS_kk[1] * np.conj(aD_kk[1])))

        def phase_diff(pred, obs):
            d = (pred - obs + 180.0) % 360.0 - 180.0
            return d

        chi2_piS = float(np.sum(((IS_pi - df_pi["I_S"]) / df_pi["E_S"]) ** 2))
        chi2_piD = float(np.sum(((ID_pi - df_pi["I_D"]) / df_pi["E_D"]) ** 2))
        chi2_piPh = float(np.sum((phase_diff(ph_pi, df_pi["Ph_SD_deg"]) / df_pi["E_Ph_SD_deg"]) ** 2))
        chi2_kkS = float(np.sum(((IS_kk - df_kk["I_S"]) / df_kk["E_S"]) ** 2))
        chi2_kkD = float(np.sum(((ID_kk - df_kk["I_D"]) / df_kk["E_D"]) ** 2))
        chi2_kkPh = float(np.sum((phase_diff(ph_kk, df_kk["Ph_SD_deg"]) / df_kk["E_Ph_SD_deg"]) ** 2))
        chi2_tot = chi2_piS + chi2_piD + chi2_piPh + chi2_kkS + chi2_kkD + chi2_kkPh

        # Unitarity and 1st-sheet poles
        gS = np.array(md["S"]["g"])
        m2S = np.array(md["S"]["m2"])
        c0S = np.array(md["S"]["c0"])
        c1S = np.array(md["S"]["c1"])
        c2S = np.array(md["S"]["c2"])
        aS_num = np.array(md["S"]["a_num"])

        gD = np.array(md["D"]["g"])
        m2D = np.array(md["D"]["m2"])
        c0D = np.array(md["D"]["c0"])
        c1D = np.array(md["D"]["c1"])
        c2D = np.array(md["D"]["c2"])
        aD_num = np.array(md["D"]["a_num"])

        unit_S = check_unitarity(s_pi, masses_3ch, Js_S, sL, gS, m2S, c0S, c1S, c2S, 1)
        unit_D = check_unitarity(s_pi, masses_3ch, Js_D, sL, gD, m2D, c0D, c1D, c2D, 1)
        wind_S = count_first_sheet_poles(masses_3ch, Js_S, sL, gS, m2S, c0S, c1S, c2S, 1)
        wind_D = count_first_sheet_poles(masses_3ch, Js_D, sL, gD, m2D, c0D, c1D, c2D, 1)

        # Check unconstrained pi-pi scattering prediction on 1.00-1.50 GeV (pipi_SINN_26)
        _, T00_S_sc = eval_wave_on_grid(s_sc, md["S"], Js_S, sL, w_mode, 0)
        dS_pred, etaS_pred, _ = pipi_scattering_observables(
            s_sc, T00_S_sc, M_PI0, 0, sL, anchor_deg=float(df_sc["S0_phase_deg"].iloc[0])
        )
        chi2_sc_S_ph = float(np.sum(((dS_pred - df_sc["S0_phase_deg"]) / df_sc["S0_phase_err_deg"]) ** 2))
        chi2_sc_S_eta = float(np.sum(((etaS_pred - df_sc["S0_eta"]) / df_sc["S0_eta_err"]) ** 2))

        # Find S-wave and D-wave poles + exact radiative branching fractions
        poles_S = find_poles_and_residues(masses_3ch, Js_S, sL, gS, m2S, c0S, c1S, c2S, 1, aS_num, w_mode, J_power=0)
        poles_D = find_poles_and_residues(masses_3ch, Js_D, sL, gD, m2D, c0D, c1D, c2D, 1, aD_num, w_mode, J_power=2)

        print(f"\n[{tag}] (sL={sL}, w={w_mode}):")
        print(f"  chi2 = {chi2_tot:.1f}/606 (chi2/dof={chi2_tot/552:.3f}) "
              f"[piS={chi2_piS:.1f}, piD={chi2_piD:.1f}, piPh={chi2_piPh:.1f}, "
              f"KS={chi2_kkS:.1f}, KD={chi2_kkD:.1f}, KPh={chi2_kkPh:.1f}]")
        print(f"  Unitarity: S={unit_S:.2e}, D={unit_D:.2e} | 1st-sheet winding: S={wind_S:.3f}, D={wind_D:.3f}")
        print(f"  Unconstrained pi-pi S0 scattering (1.0-1.5 GeV, 42 pts): "
              f"chi2_delta={chi2_sc_S_ph:.1f}, chi2_eta={chi2_sc_S_eta:.1f} (TOTAL={chi2_sc_S_ph+chi2_sc_S_eta:.1f}!)")

        pS_out = []
        for p in poles_S:
            br = compute_pole_branching_fractions(p)
            r_Kpi = float(abs(p["g_had"][1] / p["g_had"][0])) if abs(p["g_had"][0]) > 1e-12 else np.nan
            print(f"  S-pole: M={p['M_MeV']:6.1f}, Gam={p['Gamma_MeV']:5.1f} MeV | "
                  f"|gK/gpi|={r_Kpi:.2f}, |g_gam|={abs(p['g_gamma']):6.2f} | "
                  f"BR(pipi)={br['BR_pipi_1e5']:5.1f}, BR(KK)={br['BR_KK_1e5']:5.1f}, sum={br['BR_2body_1e5']:5.1f} (x1e-5) | "
                  f"rk1={p['rank1_err']:.1e}, fac={p['factorization_err']:.1e}")
            pS_out.append({
                "M_MeV": p["M_MeV"], "Gamma_MeV": p["Gamma_MeV"],
                "sheets": list(p["sheets"]),
                "abs_gK_over_gpi": r_Kpi,
                "abs_g_gamma": float(abs(p["g_gamma"])),
                "abs_p_pipi": float(abs(p["p_rad"][0])),
                "abs_p_KK": float(abs(p["p_rad"][1])),
                "rank1_err": p["rank1_err"], "factorization_err": p["factorization_err"],
                **br,
            })
        pD_out = []
        for p in poles_D:
            if p["Gamma_MeV"] < 600:
                print(f"  D-pole: M={p['M_MeV']:6.1f}, Gam={p['Gamma_MeV']:5.1f} MeV | rk1={p['rank1_err']:.1e}")
                pD_out.append({"M_MeV": p["M_MeV"], "Gamma_MeV": p["Gamma_MeV"]})

        results["models"][tag] = {
            "sL": sL, "w_mode": w_mode,
            "chi2_total": chi2_tot, "chi2_dof": chi2_tot / 552.0,
            "chi2_parts": {"piS": chi2_piS, "piD": chi2_piD, "piPh": chi2_piPh,
                           "KS": chi2_kkS, "KD": chi2_kkD, "KPh": chi2_kkPh},
            "unitarity_S": unit_S, "unitarity_D": unit_D,
            "first_sheet_winding_S": wind_S, "first_sheet_winding_D": wind_D,
            "pipi_scattering_unconstrained_chi2": {"delta": chi2_sc_S_ph, "eta": chi2_sc_S_eta, "total": chi2_sc_S_ph + chi2_sc_S_eta},
            "S_poles": pS_out, "D_poles": pD_out,
        }

    out_path = os.path.join(DATA_DIR, "golden_benchmark_results.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    run_golden_benchmark()
