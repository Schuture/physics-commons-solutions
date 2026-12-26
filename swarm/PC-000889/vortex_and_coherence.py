#!/usr/bin/env python3
"""
Static scales for a vortex or ring current in the model scenarios.
These estimates use static healing lengths, model condensate densities
and single-photon rates. There is no vortex or phase-slip simulation.
The equilibrium BKT comparison is illustrative only.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

from spectrum_and_stability import HBAR, K_B, T_ROOM, make_parameter_sets


def main():
    out_dir = Path(__file__).resolve().parent
    psets = make_parameter_sets()

    # Keep the legacy equilibrium BKT scale ln(380/g) as a comparison.
    # It uses the thermal amplitude alone and assumes a local equilibrium gas.
    # D_exp is a legacy label for n0*lambda_th^2 in the scenario.

    # Erglis 2025 Schawlow-Townes phase-diffusion rate: B_em * M_e / (2 * N0)
    B_em = 23.3e3
    M_e = 9.0e7
    N0_erg = 9000.0
    gamma_ST_erg = B_em * M_e / (2.0 * N0_erg)
    tau_ST_erg = 1.0 / gamma_ST_erg

    # Ring/persistent-current velocity scale v_1 = hbar / (m * R_ring) for R_ring = 20 um
    R_ring = 20e-6

    rows = {}
    for key in [
        "busley2022_box_stein",
        "busley2022_box_dirichlet",
        "busley2022_high_n",
        "stein2019_harmonic",
        "klaers2010_upper",
        "erglis2025_pulsed",
        "erglis2025_cw_dirichlet",
    ]:
        p = psets[key]
        gt = p.g_tilde_T
        D_bkt = math.log(380.0 / gt) if gt > 0 else math.inf
        # Effective BKT density at T = 300 K
        lam_th = math.sqrt(2.0 * math.pi * HBAR**2 / (p.m_eff * K_B * T_ROOM))
        n_bkt = D_bkt / (lam_th**2)
        D_exp = p.n0_2d * lam_th**2
        # Use the half-width for the available radius.
        R_sys = 0.5 * p.L_box
        xi = p.xi
        v_persist = HBAR / (p.m_eff * R_ring)
        # Note: for a persistent current at radius R_ring in a stationary dye bath,
        # its kinetic energy is 0.5 * m * v_persist^2 and its interaction energy (static) is mu_T
        E_kin_v1 = 0.5 * p.m_eff * v_persist**2
        # A geometric indicator for xi < L_box/4, with no lifetime inference.
        vortex_fits_box = bool(xi < 0.5 * R_sys)
        # Photon lifetime vs transit time around ring T_ring = 2 pi R_ring / v_persist
        T_ring = 2.0 * math.pi * R_ring / v_persist
        tau_cav = 1.0 / p.kappa if p.kappa > 0 else math.inf
        # Thermalization/reabsorption rate estimate from eta_KS
        Gamma_abs = 2.0 * K_B * T_ROOM * p.eta_KS / HBAR
        tau_abs = 1.0 / Gamma_abs if Gamma_abs > 0 else math.inf
        # Retarded vortex-core time scale: a free vortex moving at speed v_v ~ (hbar/m)/L_box
        v_vortex = p.hbar_over_m / p.L_box
        tau_vortex_cross = xi / v_vortex if math.isfinite(xi) else math.inf
        # Compare characteristic times.
        rows[key] = {
            "g_tilde_T": gt,
            "lam_th_um": lam_th * 1e6,
            "D_exp": D_exp,
            "D_c_BKT": D_bkt,
            "n_BKT_um2": n_bkt * 1e-12,
            "D_exp_over_D_BKT": D_exp / D_bkt,
            "xi_um": xi * 1e6,
            "R_sys_um": R_sys * 1e6,
            "xi_over_R_sys": xi / R_sys,
            "vortex_core_fits_box": vortex_fits_box,
            "v_persist_R20um_m_s": v_persist,
            "v_persist_over_cs": v_persist / p.c_s if p.c_s > 0 else math.inf,
            "E_kin_v1_over_kBT": E_kin_v1 / (K_B * T_ROOM),
            "T_ring_ns": T_ring * 1e9,
            "tau_cav_ns": tau_cav * 1e9,
            "tau_cav_over_T_ring": tau_cav / T_ring,
            "tau_abs_ps": tau_abs * 1e12,
            "tau_th_s": p.tau_th,
            "tau_th_over_tau_cav": p.tau_th / tau_cav if math.isfinite(tau_cav) else math.inf,
            "tau_vortex_over_tau_th": tau_vortex_cross / p.tau_th if p.tau_th > 0 else math.inf,
        }

    # Check the ideal-gas / harmonic-trap regularization note (Krauss et al. 2026)
    # In Bonn harmonic trap: omega_trap = 2pi * 40 GHz, m = 7.86e-36 kg -> l_osc = sqrt(hbar/(m*omega))
    l_osc_bonn = math.sqrt(HBAR / (psets["busley2022_box_stein"].m_eff * 2.0 * math.pi * 40e9))

    out = {
        "scope": (
            "Illustrative scales only. D_exp uses the model density. D_c_BKT uses "
            "the equilibrium local-gas estimate and g_tilde_T alone. vortex_core_fits_box "
            "denotes xi < L_box/4. The current speed is for one quantum of winding. "
            "No metastability or decay rate of a winding is inferred."
        ),
        "erglis2025_schawlow_townes": {
            "gamma_ST_s_inv": gamma_ST_erg,
            "tau_ST_ns": tau_ST_erg * 1e9,
            "tau_cav_ns": 1.0e9 / 7.4e9,
        },
        "bonn_harmonic_l_osc_um": l_osc_bonn * 1e6,
        "ring_radius_um": R_ring * 1e6,
        "cases": rows,
    }
    (out_dir / "vortex_results.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
