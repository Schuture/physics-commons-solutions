#!/usr/bin/env python3
"""
Quantitative assessment of quantized vortices and persistent currents in a realistic
thermalized 2D dye-microcavity photon BEC:
  - Healing length xi = 1 / sqrt(2 g_tilde n0) vs box size L_box and harmonic
    oscillator length l_osc (comparing to Krauss et al. 2026, arXiv:2608.28862).
  - Vortex energy E_v = (pi hbar^2 n0 / m) ln(1.464 R / xi) vs thermal energy k_B T
    (equivalently Berezinskii-Kosterlitz-Thouless critical phase-space density
     D_{c,BKT} = ln(380 / g_tilde) vs experimental D_c = 6.3(8) in Busley et al. 2022).
  - Persistent current Landau velocity & barrier vs cavity photon lifetime tau_cav,
    Schawlow-Townes coherence time tau_ST = 2 N0 / (B_em * M_e), and dye reabsorption
    time tau_abs = Gamma_abs^-1.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

from spectrum_and_stability import HBAR, K_B, T_ROOM, make_parameter_sets


def main():
    out_dir = Path(__file__).resolve().parent
    psets = make_parameter_sets()

    # Exact BKT threshold from Prokof'ev, Ruebenacker, Svistunov (2001) as cited in Busley 2022:
    # D_{c,BKT} = ln(380 / g_tilde)
    # Experimental Busley 2022: lam_th = 1.47 um, L_box = 40-80 um, N_c ~ 3500 (40 um),
    # D_c = N_c * (lam_th/L_box)^2 = 6.3(8).
    lam_th_box = 1.47e-6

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
        lam_th = math.sqrt(2.0 * math.pi * HBAR ** 2 / (p.m_eff * K_B * T_ROOM))
        n_bkt = D_bkt / (lam_th ** 2)
        D_exp = p.n0_2d * lam_th ** 2
        # Check vortex energy (static, ignoring retardation!) E_v / k_B T = (D / 2) * ln(...)
        R_sys = 0.5 * p.L_box
        xi = p.xi
        v_persist = HBAR / (p.m_eff * R_ring)
        # Note: for a persistent current at radius R_ring in a stationary dye bath,
        # its kinetic energy is 0.5 * m * v_persist^2 and its interaction energy (static) is mu_T
        E_kin_v1 = 0.5 * p.m_eff * v_persist ** 2
        # Energy barrier to phase slip requires xi << R_ring AND stable retardation!
        vortex_fits_box = bool(xi < 0.5 * R_sys)
        # Photon lifetime vs transit time around ring T_ring = 2 pi R_ring / v_persist
        T_ring = 2.0 * math.pi * R_ring / v_persist
        tau_cav = 1.0 / p.kappa if p.kappa > 0 else math.inf
        # Thermalization/reabsorption rate estimate from eta_KS
        Gamma_abs = 2.0 * K_B * T_ROOM * p.eta_KS / HBAR
        tau_abs = 1.0 / Gamma_abs if Gamma_abs > 0 else math.inf
        # For vortex core to be interaction-stabilized (not trap-regularized as in Krauss 2026),
        # need xi < l_osc (in harmonic trap, l_osc ~ 6-7.5 um) or xi < L_box / 4.
        # Retarded vortex-core time scale: a free vortex moving at speed v_v ~ (hbar/m)/L_box
        v_vortex = p.hbar_over_m / p.L_box
        tau_vortex_cross = xi / v_vortex if math.isfinite(xi) else math.inf
        # Compare thermal relaxation time tau_th with vortex dynamical time and cavity lifetime!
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
    # Core size in Krauss 2026: l_v ~ 0.77 * l_osc (~5.8 um for l_osc = 7.5 um) EVEN as g -> 0!

    out = {
        "erglis2025_schawlow_townes": {
            "gamma_ST_s_inv": gamma_ST_erg,
            "tau_ST_ns": tau_ST_erg * 1e9,
            "tau_cav_ns": 1.0e9 / 7.4e9,
        },
        "bonn_harmonic_l_osc_um": l_osc_bonn * 1e6,
        "ring_radius_um": R_ring * 1e6,
        "cases": rows,
    }
    (out_dir / "vortex_results.json").write_text(json.dumps(out, indent=2))
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
