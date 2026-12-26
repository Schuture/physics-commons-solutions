"""Benchmark & exact reproduction of Pradeep et al. 2204.00639 (Bjorken Hydro+ Fig. 4, 5, 6, 7).

Also quantifies the effect of exact Bjorken volume dilution (1/tau) and wavevector redshifting
(k_eta/tau) omitted in 2204.00639 Eq. (53).
"""

from __future__ import annotations

import json
import math
import os
import sys

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _HERE)

import qcd_ising_hydro_eos as qe
import hydro_modelh as hm


def run_2204_benchmark():
    xi_max_list = [0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0]
    Qs = np.linspace(0.0, 8.0, 321)
    T_fs = [140.0, 156.0]
    D0s = [0.25, 1.0]

    fig7 = {"xi_max": xi_max_list, "ModelH": {}, "ModelH_redshift": {}, "ModelA": {}, "Eq": {}}
    for T_f in T_fs:
        key_T = f"Tf_{int(T_f)}"
        fig7["Eq"][key_T] = []
        for D0 in D0s:
            fig7["ModelH"][f"{key_T}_D0_{D0}"] = []
            fig7["ModelH_redshift"][f"{key_T}_D0_{D0}"] = []
        for G0 in [1.0, 8.0]:
            fig7["ModelA"][f"{key_T}_G0_{G0}"] = []

    for xm in xi_max_list:
        toy = qe.Toy2204EoS(Tc=160.0, xi_0=0.5, xi_max=xm)
        for T_f in T_fs:
            key_T = f"Tf_{int(T_f)}"
            eq_val = None
            for D0 in D0s:
                r = hm.evolve_2204_bjorken_phi(toy, Qs, D0_fm=D0, mode="H", T_f=T_f, n_steps=600, include_redshift=False)
                wt, wt_eq = hm.compute_2204_omega_tilde(Qs, r["phi_norm"], r["phi_eq_norm"], r["phi_nc_norm"], r["tau_f"], T_f)
                fig7["ModelH"][f"{key_T}_D0_{D0}"].append(wt)
                eq_val = wt_eq
                rr = hm.evolve_2204_bjorken_phi(toy, Qs, D0_fm=D0, mode="H", T_f=T_f, n_steps=600, include_redshift=True)
                wtr, _ = hm.compute_2204_omega_tilde(Qs, rr["phi_norm"], rr["phi_eq_norm"], rr["phi_nc_norm"], rr["tau_f"], T_f)
                fig7["ModelH_redshift"][f"{key_T}_D0_{D0}"].append(wtr)
            fig7["Eq"][key_T].append(eq_val)
            for G0 in [1.0, 8.0]:
                ra = hm.evolve_2204_bjorken_phi(toy, Qs, Gamma0_fm_inv=G0, mode="A", T_f=T_f, n_steps=600)
                wta, _ = hm.compute_2204_omega_tilde(Qs, ra["phi_norm"], ra["phi_eq_norm"], ra["phi_nc_norm"], ra["tau_f"], T_f)
                fig7["ModelA"][f"{key_T}_G0_{G0}"].append(wta)

    # Print clean summary table matching 2204.00639 Fig. 7!
    print("=== Pradeep et al. 2204.00639 Fig. 7 Benchmark (tilde_omega_p vs xi_max) ===")
    print(f"{'xi_max':>6s} | {'Eq(140)':>7s} {'Eq(156)':>7s} | {'H.25(140)':>9s} {'H.25(156)':>9s} | {'H1.0(140)':>9s} {'H1.0(156)':>9s} | {'H1rs(140)':>9s} | {'A1.0(140)':>9s} {'A8.0(140)':>9s}")
    for i, xm in enumerate(xi_max_list):
        print(
            f"{xm:6.2f} | "
            f"{fig7['Eq']['Tf_140'][i]:7.2f} {fig7['Eq']['Tf_156'][i]:7.2f} | "
            f"{fig7['ModelH']['Tf_140_D0_0.25'][i]:9.2f} {fig7['ModelH']['Tf_156_D0_0.25'][i]:9.2f} | "
            f"{fig7['ModelH']['Tf_140_D0_1.0'][i]:9.2f} {fig7['ModelH']['Tf_156_D0_1.0'][i]:9.2f} | "
            f"{fig7['ModelH_redshift']['Tf_140_D0_1.0'][i]:9.2f} | "
            f"{fig7['ModelA']['Tf_140_G0_1.0'][i]:9.2f} {fig7['ModelA']['Tf_140_G0_8.0'][i]:9.2f}"
        )

    # Also verify Fig. 4 peak phi_Q(tau_f) and Fig. 6 C_p(Delta y) at xi_max=3, T_f=140
    toy3 = qe.Toy2204EoS(Tc=160.0, xi_0=0.5, xi_max=3.0)
    rH = hm.evolve_2204_bjorken_phi(toy3, Qs, D0_fm=1.0, mode="H", T_f=140.0, n_steps=600)
    rA = hm.evolve_2204_bjorken_phi(toy3, Qs, Gamma0_fm_inv=1.0, mode="A", T_f=140.0, n_steps=600)
    ipk = int(np.argmax(rH["phi_norm"]))
    dys = np.linspace(0.0, 2.0, 21)
    Cp_H = hm.compute_2204_rapidity_correlator(Qs, rH["phi_norm"], rH["phi_nc_norm"], rH["tau_f"], 140.0, dys)
    Cp_A = hm.compute_2204_rapidity_correlator(Qs, rA["phi_norm"], rA["phi_nc_norm"], rA["tau_f"], 140.0, dys)
    print(f"\nFig. 4/5 check (xi_max=3, D0=1, Tf=140, tau_f={rH['tau_f']:.2f} fm):")
    print(f"  Model H: phi(Q=0)={rH['phi_norm'][0]:.3f} (stuck at init!), Q_peak={Qs[ipk]:.3f} fm^-1, phi_peak={rH['phi_norm'][ipk]:.3f}, phi_eq(0)={rH['phi_eq_norm'][0]:.3f}")
    print(f"  Model A: phi(Q=0)={rA['phi_norm'][0]:.3f} (NOT stuck!), Q_peak={Qs[int(np.argmax(rA['phi_norm']))]:.3f} fm^-1")
    print(f"  Fig. 6 check Cp(dy): H(0)={Cp_H[0]:.3f}, H(min)={np.min(Cp_H):.3f} at dy={dys[int(np.argmin(Cp_H))]:.2f}; A(0)={Cp_A[0]:.3f}, A(min)={np.min(Cp_A):.3f}")

    # Spatial correlator conservation check (negative tail in H vs positive in A)
    rs = np.linspace(0.2, 10.0, 50)
    phi_t_H = hm.inverse_fourier_3d_iso(Qs, rH["phi_norm"], rs)
    phi_t_A = hm.inverse_fourier_3d_iso(Qs, rA["phi_norm"], rs)
    print(f"  Spatial tail check: min(r^2 phi_tilde_H)={np.min(rs**2*phi_t_H):.4f} at r={rs[int(np.argmin(rs**2*phi_t_H))]:.2f} fm; min(r^2 phi_tilde_A)={np.min(rs**2*phi_t_A):.4f}")

    out_path = os.path.join(_HERE, "bench_2204.json")
    with open(out_path, "w") as f:
        json.dump({
            "fig7": fig7,
            "tau_f_140": float(rH["tau_f"]),
            "modelH_Q0": float(rH["phi_norm"][0]),
            "modelH_Qpeak": float(Qs[ipk]),
            "modelH_phipeak": float(rH["phi_norm"][ipk]),
            "modelA_Q0": float(rA["phi_norm"][0]),
            "Cp_H_0": float(Cp_H[0]),
            "Cp_H_min": float(np.min(Cp_H)),
            "Cp_A_0": float(Cp_A[0]),
            "Cp_A_min": float(np.min(Cp_A)),
            "min_r2_phiH": float(np.min(rs ** 2 * phi_t_H)),
            "min_r2_phiA": float(np.min(rs ** 2 * phi_t_A)),
        }, f, indent=2)
    print("Saved", out_path)


if __name__ == "__main__":
    run_2204_benchmark()
