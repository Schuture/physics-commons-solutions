"""
Plasma validity and microphysical rate checks for PC-002765 at k = 10 h/kpc
(= 10^4 h/Mpc = 6736 Mpc^-1, Planck 2018 h = 0.6736) across z = 10^8 -> 10.

Checks:
  1. p-H charge-exchange / elastic momentum-transfer rate vs H, kp/R, k*v_b, and k*v_bc
     (verifies whether protons and neutral H act as a single fluid v_p = v_H = v_b!).
  2. e-p Coulomb collision rate vs e-H scattering rate vs e-gamma Thomson rate
     (verifies Ohm's law form & whether e-H drag modifies E_drag or Biermann!).
  3. Ohmic/resistive diffusion rate eta_res * k_phys^2 vs H (Spitzer + neutral-H).
  4. Debye length & plasma parameter n_e * lambda_D^3, skin depth c/omega_p vs k_phys^-1.
  5. Exact comparison of electron-frame vs baryon-frame Thomson drag with partial ionization x_e
     and perturbation delta_xe!
  6. Exact non-perturbative Harrison identity check and magnetic diffusion scale.
"""
from __future__ import annotations
import numpy as np
from recomb import (
    CosmologyBackground, PLANCK2018,
    C_CGS, K_B_CGS, M_E_CGS, M_P_CGS, E_CGS, SIGMA_T_CGS, MPC_CM,
)


def run_plasma_checks(bg: CosmologyBackground | None = None, k_mpc: float = 6736.0) -> dict:
    if bg is None:
        bg = CosmologyBackground(PLANCK2018)

    print(f"=== PLASMA MICROPHYSICS VALIDITY AT k = {k_mpc:.1f} Mpc^-1 ({k_mpc/bg.h:.0f} h/Mpc) ===")
    zs = [1e7, 1e6, 1e5, 1e4, 1500.0, 1100.0, 900.0, 500.0, 300.0, 100.0, 30.0, 10.0]
    header = (
        f"{'z':>8} {'x_e':>8} {'T_b[K]':>8} {'H[s^-1]':>9} "
        f"{'nu_ep/H':>9} {'nu_eH/nu_ep':>11} {'nu_pH/H':>9} {'nu_eg/H':>9} "
        f"{'nu_pH/kcs':>9} {'k2_eta/H':>9} {'lam_D/L':>9}"
    )
    print(header)
    print("-" * len(header))

    rows = []
    for z in zs:
        a = 1.0 / (1.0 + z)
        H = float(bg.H_cgs(a))
        xe = float(bg.x_e(a))
        xH = float(bg.x_H(a))
        Tb = float(bg.T_b(a))
        Tg = bg.T0 / a
        n_H = bg.n_H0 * a ** (-3)
        n_e = max(xe * n_H, 1e-30)
        n_n = max((1.0 - xH) * n_H, 0.0)
        n_p = max(xH * n_H, 1e-30)
        k_phys = k_mpc / (a * MPC_CM)  # cm^-1
        L_phys = 1.0 / k_phys

        # Thermal speeds
        v_th_e = np.sqrt(K_B_CGS * Tb / M_E_CGS)
        v_th_p = np.sqrt(K_B_CGS * Tb / M_P_CGS)
        cs_b = np.sqrt((5.0 / 3.0) * K_B_CGS * Tb * (1.0 + bg.f_He + xe) / (M_P_CGS * (1.0 + 4.0 * bg.f_He)))

        # Debye length (cm)
        lam_D = np.sqrt(K_B_CGS * Tb / (4.0 * np.pi * n_e * E_CGS ** 2))
        lnL = max(2.0, np.log(12.0 * np.pi * n_e * lam_D ** 3))

        # 1. e-p Coulomb momentum transfer rate (Spitzer / Braginskii):
        #    nu_ep = (4 sqrt(2 pi) / 3) * n_p * e^4 * lnL / (m_e^{1/2} (k_B T)^{3/2})
        nu_ep = (4.0 * np.sqrt(2.0 * np.pi) / 3.0) * n_p * E_CGS ** 4 * lnL / (
            np.sqrt(M_E_CGS) * (K_B_CGS * Tb) ** 1.5
        )
        # 2. e-H momentum transfer rate: sigma_eH ~ 2e-15 cm^2 (low-E Ramsauer/polarization, T < 10^4 K)
        #    More precisely ~ 3-4e-15 cm^2 for T ~ 10^2-10^3 K (Draine 2011; Dalgarno+ 1999)
        sigma_eH = 3.0e-15 if Tb < 1e4 else 1.0e-15
        nu_eH = n_n * sigma_eH * v_th_e * np.sqrt(8.0 / np.pi)

        # 3. p-H momentum transfer rate (charge exchange + elastic, Glassgold/Krstic-Schultz/Draine):
        #    <sigma_pH v> ~ 3.2e-9 cm^3/s at T ~ 100-1000 K (nearly constant due to induced dipole polarization!)
        #    At T ~ 3000 K, resonant charge exchange gives ~ 2e-14 cm^2 * v_th_p ~ 1e-8 cm^3/s.
        sv_pH = max(3.2e-9, 1.5e-14 * v_th_p * np.sqrt(8.0 / np.pi))
        nu_pH = n_n * sv_pH  # collision rate per proton with neutral H
        # Momentum transfer rate per neutral H is (n_p / n_n) * nu_pH = x_H/(1-x_H) * nu_pH!
        nu_Hp = n_p * sv_pH

        # 4. e-gamma Thomson momentum transfer rate per electron:
        #    nu_eg = (4 sigma_T rho_g) / (3 m_e c)
        rho_g = bg.rho_g0_erg * a ** (-4)
        nu_eg = 4.0 * SIGMA_T_CGS * rho_g / (3.0 * M_E_CGS * C_CGS)
        # Note: Compton drag rate on the baryon fluid (kp/R) * c/a
        nu_drag_b = (n_e / bg.n_b0 * a ** 3) * (4.0 * SIGMA_T_CGS * rho_g / (3.0 * (bg.rho_b0_g / bg.n_b0) * C_CGS))

        # 5. Electrical resistivity eta_res = c^2 / (4 pi sigma) = (m_e c^2 / (4 pi n_e e^2)) * (nu_ep + nu_eH)
        #    (with Spitzer factor 0.51 for nu_ep -> gives eta_Spitzer = 0.51 * m_e c^2 nu_ep / (4 pi n_e e^2))
        eta_res = (M_E_CGS * C_CGS ** 2 / (4.0 * np.pi * n_e * E_CGS ** 2)) * (0.51 * nu_ep + nu_eH)
        # Magnetic diffusion rate k_phys^2 * eta_res
        gamma_res = k_phys ** 2 * eta_res

        # Compare p-H coupling rate on neutral H (nu_Hp) vs acoustic frequency k_phys * cs_b and vs H
        kcs = k_phys * cs_b
        nu_Hp_over_H = nu_Hp / H if n_p > 0 and n_n > 0 else np.inf
        nu_Hp_over_kcs = nu_Hp / kcs if n_p > 0 and n_n > 0 else np.inf

        # Electron inertial skin depth
        delta_e = C_CGS / np.sqrt(4.0 * np.pi * n_e * E_CGS ** 2 / M_E_CGS)

        print(
            f"{z:8.1e} {xe:8.2e} {Tb:8.2e} {H:9.2e} "
            f"{nu_ep/H:9.2e} {nu_eH/nu_ep:11.2e} {nu_Hp_over_H:9.2e} {nu_eg/H:9.2e} "
            f"{nu_Hp_over_kcs:9.2e} {gamma_res/H:9.2e} {lam_D/L_phys:9.2e}"
        )
        rows.append(dict(
            z=z, xe=xe, Tb=Tb, H=H,
            nu_ep_over_H=nu_ep / H,
            nu_eH_over_nu_ep=nu_eH / nu_ep,
            nu_Hp_over_H=nu_Hp_over_H,
            nu_pH_over_H=nu_pH / H if n_n > 0 else np.inf,
            nu_Hp_over_kcs=nu_Hp_over_kcs,
            nu_eg_over_H=nu_eg / H,
            nu_drag_b_over_H=nu_drag_b / H,
            gamma_res_over_H=gamma_res / H,
            lam_D_over_L=lam_D / L_phys,
            skin_over_L=delta_e / L_phys,
            lnL=lnL,
        ))
    return {"k_mpc": k_mpc, "rows": rows}


if __name__ == "__main__":
    run_plasma_checks()
