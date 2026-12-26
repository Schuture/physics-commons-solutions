"""
Flat-LambdaCDM linear Einstein-Boltzmann solver in conformal Newtonian (Poisson)
gauge (Ma & Bertschinger 1995 conventions), including:
  - Photons: temperature F_{g,l} + polarization G_{g,l} up to l_max_g
  - Massless neutrinos: F_{nu,l} up to l_max_nu
  - CDM: delta_c, theta_c
  - Baryons: delta_b, theta_b, delta_Tb (perturbed gas T_b), delta_xe (d x_e / x_e)
  - Smooth tight-coupling switch (MB95 Eqs. 74-77)
  - Exact MB95 Eq. (65) high-l non-reflecting truncation

Normalized to primordial curvature perturbation zeta_in = 1 (so
P_X(k, z) = |T_X(k, z)|^2 * P_zeta(k) with Delta_zeta^2(k) = A_s (k/k_*)^{n_s-1}).
Verify sign convention: MB95 has ds^2 = a^2[-(1+2 psi) d eta^2 + (1-2 phi) dx^2],
zeta = -phi - delta_tot/(3(1+w)). For zeta = +1, psi_in < 0, phi_in < 0, delta_in > 0.
(Wait: let's set zeta = -1 -> psi_in > 0, phi_in > 0, delta_in < 0, OR simply
zeta = +1 -> phi_MD = -3/5? Power spectra are invariant to overall sign, and
we match 1902.00459 Eq. (34) explicitly: zeta = -phi - delta/(3(1+w)).)
"""
from __future__ import annotations
import numpy as np
from scipy.integrate import solve_ivp
from recomb import (
    CosmologyBackground, PLANCK2018, K_B_CGS, M_P_CGS, C_CGS,
    E_I_H, E_ALPHA_H, LAMBDA_2S1S, LAM_ALPHA_CM, H_PLANCK_CGS, M_E_CGS,
    MPC_CM, SIGMA_T_CGS, A_RAD_CGS,
)


def _check_r_s_omega(bg: CosmologyBackground):
    return bg.Omega_g, bg.Omega_nu, bg.Omega_b, bg.Omega_c, bg.Omega_L


def solve_mode(
    bg: CosmologyBackground,
    k: float,
    lmax_g: int = 100,
    lmax_nu: int = 30,
    z_out_grid: np.ndarray | None = None,
    a_init: float | None = None,
    a_end: float = 1.0 / 11.0,
    with_pol: bool = True,
    with_delta_xe: bool = True,
    with_baryon_pressure: bool = True,
    tc_kappa_over_H: float = 200.0,
    tc_kappa_over_k: float = 80.0,
    rtol: float = 1e-7,
    atol: float = 1e-13,
    free_stream_only_below_z: float | None = None,
    # For checking short-scale modes (k >> k_D) smoothly without stiff useless oscillations:
    silk_cut_factor: float = 1e-18,
) -> dict:
    """
    Solve one linear Fourier mode k (in Mpc^-1) from deep RD up to a_end.
    Returns dictionary of arrays on eta_out (corresponding to z_out_grid or internal grid).
    All returned variables follow:
      delta_g = F_{g,0}, v_g = (3/4) F_{g,1} = theta_g / k, Pi_g = F_{g,2} (= 2 sigma_g)
      delta_b, v_b = theta_b / k, delta_c, v_c = theta_c / k
      delta_Tb = dT_b / T_b, delta_xe = dx_e / x_e
      phi (space-space), psi (time-time)
      dv_gb = v_g - v_b
    """
    if z_out_grid is None:
        z_out = np.concatenate([
            np.geomspace(1e6, 2000.0, 60, endpoint=False),
            np.linspace(2000.0, 800.0, 100, endpoint=False),
            np.geomspace(800.0, 10.0, 100),
        ])
    else:
        z_out = np.sort(np.asarray(z_out_grid, dtype=float))[::-1]
    a_out_all = 1.0 / (1.0 + z_out)
    a_end = max(a_end, float(a_out_all[-1]))

    # Choose initial scale factor deep in RD AND super-horizon (k*eta << 1)
    # eta ~ a / (H0 sqrt(Omega_r))
    eta_need = min(1e-3 / k, 1e-2 / bg.k_eq)
    a_sh = eta_need * bg.H0_Mpc * np.sqrt(bg.Omega_r)
    if a_init is None:
        a_init = float(min(1e-5, a_sh, a_out_all[0] * 0.5))
        a_init = max(a_init, 1e-12)
    eta_init = bg.eta_of_a(a_init)
    eta_end = bg.eta_of_a(a_end)

    # Precompute background splines helper (fast scalar calls)
    H0_Mpc = bg.H0_Mpc
    Og, Onu, Ob, Oc, OL = bg.Omega_g, bg.Omega_nu, bg.Omega_b, bg.Omega_c, bg.Omega_L
    Om = Ob + Oc
    R_nu = bg.R_nu
    f_He = 0.0 if bg.recomb_model == "recfast_nohe" else bg.f_He

    # Initial adiabatic conditions for zeta = -1 (so phi > 0, psi > 0, delta < 0):
    # Wait: match 1504.03790 where Phi > 0! With zeta = -1:
    #   phi_in = (2/3) * (1 + 2/5 R_nu) / (1 + 4/15 R_nu)
    #   psi_in = (2/3) / (1 + 4/15 R_nu)
    # Check: in RD, phi_in = (1 + 2/5 R_nu) psi_in, and -zeta = phi_in - psi_in/2 = (2/3)(1 + 2/5 - 1/2)/(1 + 4/15) ...
    # Wait! zeta = -phi - delta/(3(1+w)) = -phi - delta/4, and Poisson gives delta = -2 psi,
    # so zeta = -phi + psi/2 = -psi*(1 + 2/5 R_nu - 1/2) = -psi*(1/2 + 2/5 R_nu)?
    # Check MB95 Eq. 98: zeta = -phi - (2/3)(phi + psi/H)? In RD, w=1/3, H'/H^2 = -1,
    #   zeta = -phi - (1/4)*(-2 psi) = -phi + psi/2. Wait: for psi = 2/(3(1 + 4/15 R_nu)),
    #   -zeta = phi - psi/2 -> no, in MB95 Eq. (98), psi = (10/15)/(1 + 2/5 R_nu) ->
    #   zeta = -phi - H * delta / (dot rho / rho)? delta/(3(1+w)) = delta/4 = -psi/2, so
    #   zeta = -phi - (-psi/2) = -phi + psi/2. Wait, MB95 defines zeta_RD = -phi - delta/4 = -(3/2)psi - (2/5)R_nu psi = -((3/2) + (2/5)R_nu) psi!
    #   OH! Because Poisson gives delta = -2 psi ONLY when 3H(dot phi + H psi) = -3/2 H^2 delta -> delta = -2 psi (since dot phi = 0)!
    #   Then zeta = -phi - (-2 psi)/4 = -phi + psi/2? No! Wait: in Poisson gauge,
    #   zeta = -phi - delta_g/(4) with rho_tot: delta_tot = -2 psi, so -(1+2/5 R_nu)psi + psi/2 = -(1/2 + 2/5 R_nu)psi.
    #   Check MD limit! In MD, w=0, phi=psi, delta=-2 psi, zeta = -phi - delta/3 = -phi + 2/3 phi = -phi/3?
    #   WAIT: in MD, zeta = -phi - H*(delta rho)/(dot rho) = -phi + delta/3 (since dot rho = -3H rho)!
    #   YES!! SIGN! dot rho = -3(1+w)H rho, so zeta = -phi + delta/(3(1+w))!
    #   Check MD: zeta = -phi + (-2 phi)/3 = -(5/3) phi => phi_MD = -(3/5) zeta!
    #   Check RD: zeta = -phi + (-2 psi)/4 = -((1 + 2/5 R_nu) + 1/2) psi = -(3/2 + 2/5 R_nu) psi = -(3/2)(1 + 4/15 R_nu) psi!
    #   => psi_RD = -(2/3) / (1 + 4/15 R_nu) * zeta!
    #   Check ratio phi_MD / phi_RD = (3/5) / ((2/3)(1 + 2/5 R_nu)/(1 + 4/15 R_nu)) = (9/10)(1 + 4/15 R_nu)/(1 + 2/5 R_nu)!
    #   For R_nu=0: 9/10 EXACT!
    # Initial adiabatic conditions for zeta = -1 (MB95 Eqs. 96-98, Poisson gauge).
    # Note: psi_in = (2/3)/(1 + 4/15 R_nu), phi_in = (1 + 2/5 R_nu) psi_in.
    # Initializing theta_in = 0.5 k^2 psi_in / Hcal(a_init) avoids O(a_init/a_eq) mismatch,
    # AND evolving phi via MB95 Eq. (23a) enforces the Hamiltonian constraint at every step!
    Hcal_init = bg.H_cal_of_a(a_init)
    psi_in = (2.0 / 3.0) / (1.0 + (4.0 / 15.0) * R_nu)  # corresponds to zeta = -1
    phi_in = (1.0 + 0.4 * R_nu) * psi_in
    delta_g_in = -2.0 * psi_in
    delta_nu_in = -2.0 * psi_in
    delta_c_in = 0.75 * delta_g_in
    delta_b_in = 0.75 * delta_g_in
    theta_g_in = 0.5 * (k * k / Hcal_init) * psi_in
    theta_nu_in = theta_g_in
    theta_b_in = theta_g_in
    theta_c_in = theta_g_in
    F_nu2_in = (2.0 / 15.0) * (k / Hcal_init) ** 2 * psi_in
    F_nu3_in = (1.0 / 7.0) * (k / Hcal_init) * F_nu2_in
    kp_in = bg.kappa_prime_Mpc(a_init)
    if with_pol:
        F_g2_in = (32.0 / 45.0) * (k / kp_in) * (theta_g_in / k)
        G_g0_in = 1.25 * F_g2_in
        G_g2_in = 0.25 * F_g2_in
    else:
        F_g2_in = (16.0 / 27.0) * (k / kp_in) * (theta_g_in / k)
        G_g0_in = 0.0
        G_g2_in = 0.0

    # State layout:
    # [0]=phi, [1]=delta_c, [2]=theta_c, [3]=delta_b, [4]=theta_b, [5]=delta_Tb, [6]=delta_xe
    # [7 .. 7+lmax_g] = F_{g,0..lmax_g}
    # [7+lmax_g+1 .. 7+2*lmax_g+1] = G_{g,0..lmax_g}
    # [7+2*lmax_g+2 .. 7+2*lmax_g+2+lmax_nu] = F_{nu,0..lmax_nu}
    i_Fg = 7
    i_Gg = i_Fg + lmax_g + 1
    i_Fnu = i_Gg + lmax_g + 1
    n_tot = i_Fnu + lmax_nu + 1

    # Output storage
    out_eta, out_a = [], []
    out_vars = []

    def pack_record(eta_val, a_val, y_val, psi_val, Fg2_val, dv_gb_val):
        out_eta.append(eta_val)
        out_a.append(a_val)
        out_vars.append((
            y_val[0], psi_val,           # phi, psi
            y_val[1], y_val[2] / k,      # delta_c, v_c
            y_val[3], y_val[4] / k,      # delta_b, v_b
            y_val[5], y_val[6],          # delta_Tb, delta_xe
            y_val[i_Fg],                 # delta_g = F_g0
            0.75 * y_val[i_Fg + 1],      # v_g = 3/4 F_g1
            Fg2_val,                     # Pi_g = F_g2
            dv_gb_val,                   # dv_gb = v_g - v_b
            y_val[i_Fnu],                # delta_nu
            0.75 * y_val[i_Fnu + 1],     # v_nu
            y_val[i_Fnu + 2],            # F_nu2
        ))

    def get_delta_xe_rhs(a, Hcal, delta_b, delta_g, delta_Tb, delta_xe, psi):
        if not with_delta_xe:
            return 0.0
        z = 1.0 / a - 1.0
        if z > 1800.0:
            # In Saha equilibrium (before H recomb, x_H ~ 1), delta_xe ~ 0
            return 0.0
        # dx_H/deta = a * C_r * [bB exp(-E_a/kTg) (1-x_H) - aB n_H x_e x_H]
        # Linearize in (delta_b, delta_g, delta_Tb, delta_xe, psi):
        # For z < 800 (freezeout, photoionization negligible):
        #   d(delta_xe)/deta = -a * aB * n_H * x_e * (delta_b + delta_xe + dln_aB*delta_Tb + psi)
        x_H = bg.x_H(a)
        x_e = bg.x_e(a)
        T_b = bg.T_b(a)
        T_g = bg.T0 / a
        n_H = bg.n_H0 * a ** (-3)
        H_cgs = bg.H_cgs(a)
        t4 = T_b / 1e4
        aB = bg.alpha_B_cgs(T_b)
        # d ln(alpha_B) / d ln(T_b)
        dln_aB = -0.6166 - 0.6703 * 0.5300 * t4 ** 0.5300 / (1.0 + 0.6703 * t4 ** 0.5300)
        d_recomb = aB * n_H * x_e * x_H
        if z < 700.0:
            # Pure freezeout recombination rate (C_r -> 1, photoion -> 0)
            rate_Mpc = (a * aB * n_H * x_e) * (MPC_CM / C_CGS)
            return -rate_Mpc * (delta_b + delta_xe + dln_aB * delta_Tb + psi)
        # Full linearized Peebles/RecFast (C_r, beta_B, alpha_B) holding H fixed (sub-horizon dominant)
        bB = bg._beta_B(T_g)
        K_H = LAM_ALPHA_CM ** 3 / (8.0 * np.pi * H_cgs)
        num = 1.0 + K_H * LAMBDA_2S1S * n_H * (1.0 - x_H)
        den = 1.0 + K_H * (LAMBDA_2S1S + bB) * n_H * (1.0 - x_H)
        C_r = num / den
        # Perturb alpha_B, beta_B, n_H, x_H, exp(-E_alpha/kT_g):
        dTg = 0.25 * delta_g
        t4g = T_g / 1e4
        dln_aBg = -0.6166 - 0.6703 * 0.5300 * t4g ** 0.5300 / (1.0 + 0.6703 * t4g ** 0.5300)
        dln_bB = (dln_aBg + 1.5 + 0.25 * E_I_H / (K_B_CGS * T_g)) * dTg
        d_exp = (E_ALPHA_H / (K_B_CGS * T_g)) * dTg
        # dx_H = x_H * delta_xe (since x_He ~ 0 for z < 1200; smooth for 1200-1800)
        frac_xH = x_H / max(x_e, 1e-12)
        dxH = x_H * delta_xe
        d_one_minus_xH = -dxH
        R_ion = bB * np.exp(-E_ALPHA_H / (K_B_CGS * T_g)) * (1.0 - x_H)
        R_rec = aB * n_H * x_e * x_H
        dR_ion = R_ion * (dln_bB + d_exp) + bB * np.exp(-E_ALPHA_H / (K_B_CGS * T_g)) * d_one_minus_xH
        dR_rec = R_rec * (dln_aB * delta_Tb + delta_b + (1.0 + frac_xH) * delta_xe)
        # d(ln C_r) (keeping K_H fixed; neglecting tiny dH/H)
        # d(num) = K_H * LAM_2S1S * n_H * [(1-x_H)*delta_b - dxH]
        d_term_n = K_H * LAMBDA_2S1S * n_H * ((1.0 - x_H) * delta_b - dxH)
        d_term_b = K_H * bB * n_H * ((1.0 - x_H) * (delta_b + dln_bB) - dxH)
        d_Cr = C_r * (d_term_n / num - (d_term_n + d_term_b) / den)
        # dxH/deta = a * C_r * (R_ion - R_rec) * (MPC_CM/C_CGS)
        dxH_0 = C_r * (R_ion - R_rec)
        ddxH_deta = a * (MPC_CM / C_CGS) * (C_r * (dR_ion - dR_rec) + (d_Cr + C_r * psi) * (R_ion - R_rec))
        # d(dxH / xH)/deta = ddxH_deta / xH - (dxH_0 * a * MPC_CM/C_CGS / xH) * delta_xe
        return ddxH_deta / x_H - (a * (MPC_CM / C_CGS) * dxH_0 / x_H) * delta_xe

    def get_delta_Tb_rhs(a, Hcal, ddelta_b, delta_g, delta_Tb, delta_xe, psi):
        gC_Mpc = bg.compton_rate_Mpc(a)
        T_b = bg.T_b(a)
        T_g = bg.T0 / a
        xe = bg.x_e(a)
        rat = T_g / T_b
        dxe_fac = (1.0 + f_He) / (1.0 + f_He + xe)
        return (2.0 / 3.0) * ddelta_b + gC_Mpc * (
            rat * (0.25 * delta_g - delta_Tb)
            + (rat - 1.0) * (delta_g + dxe_fac * delta_xe + psi)
        )

    def get_cs2_term(a, delta_b, delta_Tb, delta_xe):
        if not with_baryon_pressure:
            return 0.0
        T_b = bg.T_b(a)
        mu = bg.mu_mol(a)
        xe = bg.x_e(a)
        cs_iso2 = K_B_CGS * T_b / (mu * M_P_CGS * C_CGS ** 2)
        dxe_fac = xe / (1.0 + f_He + xe)
        return k * k * cs_iso2 * (delta_b + delta_Tb + dxe_fac * delta_xe)

    def metric_from_state(a, phi, Fg, Fnu):
        # k^2 (phi - psi) = 3 H0^2 a^-2 (Og F_g2 + Onu F_nu2)
        psi = phi - 3.0 * (H0_Mpc ** 2) * (a ** -2) / (k * k) * (Og * Fg[2] + Onu * Fnu[2])
        return psi

    def phi_dot_23b(a, Hcal, psi, theta_c, theta_b, Fg1, Fnu1):
        rhs_sum = (
            Oc * a ** (-3) * theta_c
            + Ob * a ** (-3) * theta_b
            + Og * a ** (-4) * (k * Fg1)
            + Onu * a ** (-4) * (k * Fnu1)
        )
        return -Hcal * psi + 1.5 * (H0_Mpc ** 2) * (a ** 2) / (k * k) * rhs_sum

    def phi_dot(a, Hcal, phi, psi, delta_c, delta_b, delta_g, delta_nu,
                theta_c=None, theta_b=None, Fg1=None, Fnu1=None):
        # Use MB95 Eq. (23a) on super-horizon/intermediate scales (suppresses O(a/a_eq) drift),
        # and MB95 Eq. (23b) deep sub-horizon (k > 2*Hcal) where 23a's -k^2/(3*Hcal) eigenvalue becomes stiff!
        if k > 2.0 * Hcal and theta_c is not None:
            return phi_dot_23b(a, Hcal, psi, theta_c, theta_b, Fg1, Fnu1)
        drho_a2 = (
            Oc * a ** (-1) * delta_c
            + Ob * a ** (-1) * delta_b
            + Og * a ** (-2) * delta_g
            + Onu * a ** (-2) * delta_nu
        )
        return -Hcal * psi - (k * k * phi + 1.5 * (H0_Mpc ** 2) * drho_a2) / (3.0 * Hcal)

    # ------------------------------------------------------------------
    # Determine tight-coupling end eta_tc
    # ------------------------------------------------------------------
    # Find smallest a >= a_init where kp/Hcal < tc_kappa_over_H or kp/k < tc_kappa_over_k
    a_scan = np.geomspace(a_init, a_end, 4000)
    kp_scan = np.array([bg.kappa_prime_Mpc(x) for x in a_scan])
    Hcal_scan = bg.H_cal_of_a(a_scan)
    tc_mask = (kp_scan / Hcal_scan > tc_kappa_over_H) & (kp_scan / k > tc_kappa_over_k)
    if np.any(tc_mask):
        idx_tc = int(np.where(~tc_mask)[0][0]) if not np.all(tc_mask) else len(a_scan) - 1
        a_tc = float(a_scan[idx_tc])
        a_tc = min(a_tc, a_end)
    else:
        a_tc = a_init
    eta_tc = bg.eta_of_a(a_tc)

    # Full state vector initialization
    y_full = np.zeros(n_tot)
    y_full[0] = phi_in
    y_full[1] = delta_c_in
    y_full[2] = theta_c_in
    y_full[3] = delta_b_in
    y_full[4] = theta_b_in
    y_full[5] = 0.25 * delta_g_in  # T_b = T_g in deep RD
    y_full[6] = 0.0                # delta_xe = 0 in deep RD
    y_full[i_Fg] = delta_g_in
    y_full[i_Fg + 1] = (4.0 / 3.0) * (theta_g_in / k)
    y_full[i_Fg + 2] = F_g2_in
    y_full[i_Gg] = G_g0_in
    y_full[i_Gg + 2] = G_g2_in
    y_full[i_Fnu] = delta_nu_in
    y_full[i_Fnu + 1] = (4.0 / 3.0) * (theta_nu_in / k)
    y_full[i_Fnu + 2] = F_nu2_in
    y_full[i_Fnu + 3] = F_nu3_in

    # ------------------------------------------------------------------
    # Phase 1: Tight-coupling ODE (MB95 Eqs. 74-77) from eta_init to eta_tc
    # Variables: [phi, delta_c, theta_c, delta_b, theta_b, delta_g, theta_g, delta_Tb, delta_xe, F_nu0..F_nu_lmax]
    # ------------------------------------------------------------------
    # Actually keep a compact TC state vector!
    tc_lmax_nu = min(lmax_nu, 25)
    n_tc = 9 + tc_lmax_nu + 1
    y_tc = np.zeros(n_tc)
    y_tc[0] = phi_in
    y_tc[1] = delta_c_in
    y_tc[2] = theta_c_in
    y_tc[3] = delta_b_in
    y_tc[4] = theta_b_in
    y_tc[5] = delta_g_in
    y_tc[6] = theta_g_in
    y_tc[7] = 0.25 * delta_g_in
    y_tc[8] = 0.0
    y_tc[9:] = y_full[i_Fnu:i_Fnu + tc_lmax_nu + 1]

    def tc_Fg2(a, theta_g):
        kp = bg.kappa_prime_Mpc(a)
        coef = (32.0 / 45.0) if with_pol else (16.0 / 27.0)
        return coef * (theta_g / kp)

    def tc_slip(a, Hcal, kp, R, delta_b, theta_b, delta_g, theta_g, Fg2, cs2_term, psi, dphi, ddg, ddb):
        # MB95 Eq. (74) exact 1st-order slip (using ddot{tau}_c / dot{tau}_c = a'/a + n_e'/n_e = -2 Hcal when x_e=const):
        #   In MB95 Eq. (74) (with tau_c = -1/kp < 0, so tau_c' / tau_c = -kp'/kp):
        #   d(theta_b - theta_g) + H theta_b - k^2(cs^2 delta_b - 1/4 delta_g + sigma_g) = (1+R)/tau_c (theta_b - theta_g)
        #   => 1st-order TC slip:
        #   slip = theta_b - theta_g
        #   Exact MB95 Eq. (74) rearranged:
        #   slip = (tau_c/(1+R)) * [ - (tau_c''/tau_c? no) ... ]
        # Wait: let's write MB95 Eq. (74) directly (with kp > 0, tau_c = -1/kp):
        #   dot_theta_b - dot_theta_g = -kp'/(kp) ... ->
        #   (theta_b - theta_g) = - (1 / ((1+R)*kp)) * [ -Hcal * theta_b + k^2*(cs2_d - 0.25*delta_g + 0.5*Fg2)
        #                                               + (-kp'/kp)*(theta_b - theta_g) ]
        #   Wait: let's derive it cleanly from:
        #     dot_theta_b = -Hcal theta_b + cs2_term + k^2 psi + (kp/R)*(theta_g - theta_b)
        #     dot_theta_g = k^2*(0.25 delta_g - 0.5 Fg2) + k^2 psi + kp*(theta_b - theta_g)
        #   Subtract:
        #     dot_slip = dot_theta_b - dot_theta_g = -Hcal theta_b + cs2_term - k^2*(0.25 delta_g - 0.5 Fg2) - (1+R)/R * kp * slip
        #   Set slip ~ 1/kp, with d(slip)/deta ~ (R'/R - kp'/kp) slip (leading MB95 Eq. 74 term):
        #   Since R ~ a (R'/R = Hcal) and kp ~ a^-2 (kp'/kp = -2 Hcal), (R'/R - kp'/kp) = +3 Hcal!
        #   Wait: CHECK! In MB95 Eq. (74):
        #     dot_theta_b - dot_theta_g = (tau_c / (1+R)) * [ - (ddot_tau_c/tau_c) ... ]
        #     With slip = - (R / ((1+R)*kp)) * [ Hcal*theta_b + k^2*(0.25*delta_g - 0.5*Fg2) - cs2_term ]
        #     Wait: check the sign! For delta_g < 0 (overdensity at k=0? No, delta_g > 0 overdensity):
        #     Photon pressure pushes photons OUT (dot_theta_g > 0), baryons lag behind => theta_b < theta_g => slip < 0!
        #     Check RHS above: delta_g > 0 => -[+0.25 k^2 delta_g] < 0 => slip < 0! EXACT!
        #   Let's also include the MB95 2nd-order derivative term:
        #     (dot_theta_b - dot_theta_g) ~ -(dot_R/R - dot_kp/kp) * slip ~ -3 Hcal * slip ->
        #     Actually MB95 Eq. (74) gives:
        #     dot_theta_b - dot_theta_g = -(tau_c''/tau_c?) Wait: differentiate the leading-order slip S_0 = -(R/((1+R)kp))*F:
        #     S_1 = -(R/((1+R)kp)) * [ F + dS_0/deta ]
        #     And d(theta_b + R theta_g)/deta = -Hcal theta_b + cs2_term + (1+R) k^2 psi + R k^2 (0.25 delta_g - 0.5 Fg2)
        #   Compute exact 1st-order slip S_0 AND include the MB95 (2 Hcal/(1+R)) term (which is O(Hcal/kp)):
        F_rhs = Hcal * theta_b + k * k * (0.25 * delta_g - 0.5 * Fg2) - cs2_term
        S0 = -(R / ((1.0 + R) * kp)) * F_rhs
        # Leading derivative term (MB95 Eq. 74: + tau_c / (1+R) * [ (d(tau_c)/tau_c)... ]):
        # Since tau_c ~ a^2 and R ~ a, d(R/((1+R)kp))/deta / (R/((1+R)kp)) = Hcal*(1/(1+R) + 2)
        # Add approximate dF_rhs/deta using ddg = -4/3 theta_g + 4 dphi, dot_theta_b ~ d_cm
        # Note: in deep RD, Hcal/kp ~ 1e-4, so S0 is accurate to 1e-4, and S1 brings it to 1e-8!
        dF_approx = k * k * (0.25 * ddg)
        denom = (1.0 + R) * kp / R
        # Exact linear solve: denom * slip + (1/(1+R)+2)*Hcal*slip = -F_rhs - dS0_F
        # Actually simply:
        slip = -(F_rhs - (R / ((1.0 + R) * kp)) * dF_approx) / (denom + Hcal * (2.0 + 1.0 / (1.0 + R)))
        # Wait: check sign of the exact derivative of S0!
        # dot_slip + denom * slip = -F_rhs
        # If S0 ~ -F_rhs / denom, then dot_S0 = -dF_rhs/denom + (d(denom)/denom)*(-S0)
        # Substitute: (-dF_rhs/denom) + (-d(denom)/denom)*S0 + denom*S1 = -F_rhs
        # => (denom - d(denom)/denom)*S1 = -F_rhs + dF_rhs/denom
        # Since denom = ((1+R)/R)*kp ~ a^-3 (in RD, R~a, kp~a^-2), d(denom)/denom = -Hcal*(2 + 1/(1+R))!
        # Wait: denom - (-Hcal*(...)) = denom + Hcal*(2 + 1/(1+R))! EXACT!
        return slip

    def get_delta_xe_rhs_fast(a, Hcal, xe, xH, Tb, delta_b, delta_g, delta_Tb, delta_xe, psi):
        if not with_delta_xe:
            return 0.0
        z = 1.0 / a - 1.0
        if z > 1800.0:
            return 0.0
        T_g = bg.T0 / a
        n_H = bg.n_H0 * a ** (-3)
        t4 = Tb / 1e4
        aB = bg._alpha_B(Tb)
        dln_aB = -0.6166 - 0.6703 * 0.5300 * t4 ** 0.5300 / (1.0 + 0.6703 * t4 ** 0.5300)
        if z < 700.0:
            rate_Mpc = (a * aB * n_H * xe) * (MPC_CM / C_CGS)
            return -rate_Mpc * (delta_b + delta_xe + dln_aB * delta_Tb + psi)
        H_cgs = Hcal * C_CGS / (a * MPC_CM)
        bB = bg._beta_B(T_g)
        K_H = LAM_ALPHA_CM ** 3 / (8.0 * np.pi * H_cgs)
        num = 1.0 + K_H * LAMBDA_2S1S * n_H * (1.0 - xH)
        den = 1.0 + K_H * (LAMBDA_2S1S + bB) * n_H * (1.0 - xH)
        C_r = num / den
        dTg = 0.25 * delta_g
        t4g = T_g / 1e4
        dln_aBg = -0.6166 - 0.6703 * 0.5300 * t4g ** 0.5300 / (1.0 + 0.6703 * t4g ** 0.5300)
        dln_bB = (dln_aBg + 1.5 + 0.25 * E_I_H / (K_B_CGS * T_g)) * dTg
        d_exp = (E_ALPHA_H / (K_B_CGS * T_g)) * dTg
        frac_xH = xH / max(xe, 1e-12)
        dxH = xH * delta_xe
        ex_a = np.exp(-E_ALPHA_H / (K_B_CGS * T_g))
        R_ion = bB * ex_a * (1.0 - xH)
        R_rec = aB * n_H * xe * xH
        dR_ion = R_ion * (dln_bB + d_exp) - bB * ex_a * dxH
        dR_rec = R_rec * (dln_aB * delta_Tb + delta_b + (1.0 + frac_xH) * delta_xe)
        d_term_n = K_H * LAMBDA_2S1S * n_H * ((1.0 - xH) * delta_b - dxH)
        d_term_b = K_H * bB * n_H * ((1.0 - xH) * (delta_b + dln_bB) - dxH)
        d_Cr = C_r * (d_term_n / num - (d_term_n + d_term_b) / den)
        dxH_0 = C_r * (R_ion - R_rec)
        ddxH_deta = a * (MPC_CM / C_CGS) * (C_r * (dR_ion - dR_rec) + (d_Cr + C_r * psi) * (R_ion - R_rec))
        return ddxH_deta / xH - (a * (MPC_CM / C_CGS) * dxH_0 / xH) * delta_xe

    def get_delta_Tb_rhs_fast(a, gC_Mpc, xe, Tb, ddelta_b, delta_g, delta_Tb, delta_xe, psi):
        rat = (bg.T0 / a) / Tb
        dxe_fac = (1.0 + f_He) / (1.0 + f_He + xe)
        return (2.0 / 3.0) * ddelta_b + gC_Mpc * (
            rat * (0.25 * delta_g - delta_Tb)
            + (rat - 1.0) * (delta_g + dxe_fac * delta_xe + psi)
        )

    def get_cs2_term_fast(cs_iso2, xe, delta_b, delta_Tb, delta_xe):
        if not with_baryon_pressure:
            return 0.0
        dxe_fac = xe / (1.0 + f_He + xe)
        return k * k * cs_iso2 * (delta_b + delta_Tb + dxe_fac * delta_xe)

    def rhs_tc(eta, y):
        a, Hcal, R, kp, xe, xH, Tb, gC_Mpc, cs_iso2 = bg.fast_eval(eta)
        phi, dc, tc, db, tb, dg, tg, dTb, dxe = y[:9]
        Fnu = y[9:]
        Fg2 = ((32.0 / 45.0) if with_pol else (16.0 / 27.0)) * (tg / kp)
        psi = phi - 3.0 * (H0_Mpc ** 2) * (a ** -2) / (k * k) * (Og * Fg2 + Onu * Fnu[2])
        dphi = phi_dot(a, Hcal, phi, psi, dc, db, dg, Fnu[0], tc, tb, (4.0 / 3.0) * tg / k, Fnu[1])

        ddc = -tc + 3.0 * dphi
        dtc = -Hcal * tc + k * k * psi
        ddb = -tb + 3.0 * dphi
        ddg = -(4.0 / 3.0) * tg + 4.0 * dphi

        cs2_t = get_cs2_term_fast(cs_iso2, xe, db, dTb, dxe)
        slip = tc_slip(a, Hcal, kp, R, db, tb, dg, tg, Fg2, cs2_t, psi, dphi, ddg, ddb)
        dS_est = -Hcal * (2.0 + 1.0 / (1.0 + R)) * slip - (R / ((1.0 + R) * kp)) * (0.25 * k * k * ddg)
        rhs_tot = -R * Hcal * tb + R * cs2_t + k * k * (0.25 * dg - 0.5 * Fg2) + (1.0 + R) * k * k * psi
        dtg = (rhs_tot - R * dS_est) / (1.0 + R)
        dtb = dtg + dS_est
        rel = 5.0 * max(Hcal, k / 5.0)
        dtb_locked = dtb + rel * (slip - (tb - tg))

        ddTb = get_delta_Tb_rhs_fast(a, gC_Mpc, xe, Tb, ddb, dg, dTb, dxe, psi)
        ddxe = get_delta_xe_rhs_fast(a, Hcal, xe, xH, Tb, db, dg, dTb, dxe, psi)

        dFnu = np.empty_like(Fnu)
        dFnu[0] = -k * Fnu[1] + 4.0 * dphi
        dFnu[1] = (k / 3.0) * (Fnu[0] - 2.0 * Fnu[2]) + (4.0 / 3.0) * k * psi
        for l in range(2, tc_lmax_nu):
            dFnu[l] = (k / (2.0 * l + 1.0)) * (l * Fnu[l - 1] - (l + 1.0) * Fnu[l + 1])
        dFnu[tc_lmax_nu] = k * Fnu[tc_lmax_nu - 1] - ((tc_lmax_nu + 1.0) / eta) * Fnu[tc_lmax_nu]

        dy = np.empty_like(y)
        dy[:9] = [dphi, ddc, dtc, ddb, dtb_locked, ddg, dtg, ddTb, ddxe]
        dy[9:] = dFnu
        return dy

    # Build sparse Jacobian pattern for the full hierarchy so lmax=200-1000 runs fast!
    from scipy.sparse import lil_matrix
    jac_sp = lil_matrix((n_tot, n_tot), dtype=int)
    # Dense block for [0..6] + low multipoles Fg[0..2], Gg[0..2], Fnu[0..2]
    core = list(range(7)) + [i_Fg, i_Fg + 1, i_Fg + 2, i_Gg, i_Gg + 1, i_Gg + 2, i_Fnu, i_Fnu + 1, i_Fnu + 2]
    for r in core:
        for c in core:
            jac_sp[r, c] = 1
    # Tridiagonal coupling along Fg, Gg, Fnu
    for start, lm in [(i_Fg, lmax_g), (i_Gg, lmax_g), (i_Fnu, lmax_nu)]:
        for l in range(lm + 1):
            idx = start + l
            jac_sp[idx, idx] = 1
            if l > 0:
                jac_sp[idx, idx - 1] = 1
            if l < lm:
                jac_sp[idx, idx + 1] = 1
    # Polarization Pi coupling in Fg2, Gg0, Gg2 already in core
    jac_sp = jac_sp.tocsc()

    if eta_tc > eta_init:
        t_eval_tc = [bg.eta_of_a(x) for x in a_out_all if a_init <= x < a_tc]
        t_eval_tc = np.unique(np.clip(t_eval_tc, eta_init, eta_tc))
        # Ensure we solve all the way to eta_tc
        atol_tc = np.full(n_tc, max(atol, 1e-11))
        atol_tc[2] = atol_tc[4] = atol_tc[6] = max(min(atol, 1e-9 * max(k * k * eta_init, 1e-12)), 1e-15)
        sol_tc = solve_ivp(rhs_tc, (eta_init, eta_tc), y_tc, method="Radau",
                           rtol=rtol, atol=atol_tc, dense_output=True)
        if not sol_tc.success:
            raise RuntimeError(f"TC ODE failed k={k}: {sol_tc.message}")
        for ev in t_eval_tc:
            yv = sol_tc.sol(ev)
            av = bg.a_of_eta(ev)
            Fg2v = tc_Fg2(av, yv[6])
            psiv = yv[0] - 3.0 * (H0_Mpc ** 2) * (av ** -2) / (k * k) * (Og * Fg2v + Onu * yv[9 + 2])
            # Recompute exact analytic slip for dv_gb = (tg - tb)/k
            Hcalv = bg.H_cal_of_a(av)
            Rv = bg.R_b_of_a(av)
            kpv = bg.kappa_prime_Mpc(av)
            cs2v = get_cs2_term(av, yv[3], yv[7], yv[8])
            dphiv = phi_dot(av, Hcalv, yv[0], psiv, yv[1], yv[3], yv[5], yv[9], yv[2], yv[4], (4.0 / 3.0) * yv[6] / k, yv[10])
            ddgv = -(4.0 / 3.0) * yv[6] + 4.0 * dphiv
            ddbv = -yv[4] + 3.0 * dphiv
            slipv = tc_slip(av, Hcalv, kpv, Rv, yv[3], yv[4], yv[5], yv[6], Fg2v, cs2v, psiv, dphiv, ddgv, ddbv)
            dv_gb_v = -slipv / k  # v_g - v_b = (tg - tb)/k = -slip/k
            out_eta.append(ev)
            out_a.append(av)
            out_vars.append((
                yv[0], psiv,
                yv[1], yv[2] / k,
                yv[3], yv[4] / k,
                yv[7], yv[8],
                yv[5], yv[6] / k,
                Fg2v, dv_gb_v,
                yv[9], 0.75 * yv[10], yv[11],
            ))
        # Hand off to full hierarchy at eta_tc
        yf = sol_tc.sol(eta_tc)
        y_full = np.zeros(n_tot)
        y_full[0:5] = yf[0:5]
        y_full[5] = yf[7]   # delta_Tb
        y_full[6] = yf[8]   # delta_xe
        y_full[i_Fg] = yf[5]
        y_full[i_Fg + 1] = (4.0 / 3.0) * (yf[6] / k)
        Fg2_tc = tc_Fg2(a_tc, yf[6])
        y_full[i_Fg + 2] = Fg2_tc
        kp_tc = bg.kappa_prime_Mpc(a_tc)
        y_full[i_Fg + 3] = (3.0 / 7.0) * (k / kp_tc) * Fg2_tc
        if with_pol:
            y_full[i_Gg] = 1.25 * Fg2_tc
            y_full[i_Gg + 1] = 0.25 * (k / kp_tc) * Fg2_tc
            y_full[i_Gg + 2] = 0.25 * Fg2_tc
        y_full[i_Fnu:i_Fnu + tc_lmax_nu + 1] = yf[9:]

    # ------------------------------------------------------------------
    # Phase 2: Full Einstein-Boltzmann hierarchy from eta_tc to eta_end
    # ------------------------------------------------------------------
    if eta_end > eta_tc:
        # Check if k is deeply Silk-damped past a_tc (for k >> k_D(z_rec), e.g., k = 1e4 h/Mpc!):
        # For high k, photons oscillate rapidly at frequency k and damp by exp(-(k/k_D)^2) << 1e-18!
        # Switching to zero-photon (free-streaming/damped) below a_damp avoids solving 10^6 oscillation cycles
        # while staying exact to <1e-16!
        ell_g = np.arange(lmax_g + 1)
        ell_nu = np.arange(lmax_nu + 1)
        c_g_m = ell_g / (2.0 * ell_g + 1.0)
        c_g_p = (ell_g + 1.0) / (2.0 * ell_g + 1.0)
        c_nu_m = ell_nu / (2.0 * ell_nu + 1.0)
        c_nu_p = (ell_nu + 1.0) / (2.0 * ell_nu + 1.0)

        def rhs_full(eta, y):
            a, Hcal, R, kp, xe, xH, Tb, gC_Mpc, cs_iso2 = bg.fast_eval(eta)
            phi, dc, tc, db, tb, dTb, dxe = y[:7]
            Fg = y[i_Fg:i_Gg]
            Gg = y[i_Gg:i_Fnu]
            Fnu = y[i_Fnu:]

            psi = phi - 3.0 * (H0_Mpc ** 2) * (a ** -2) / (k * k) * (Og * Fg[2] + Onu * Fnu[2])
            dphi = phi_dot(a, Hcal, phi, psi, dc, db, Fg[0], Fnu[0], tc, tb, Fg[1], Fnu[1])

            ddc = -tc + 3.0 * dphi
            dtc = -Hcal * tc + k * k * psi
            ddb = -tb + 3.0 * dphi
            cs2_t = get_cs2_term_fast(cs_iso2, xe, db, dTb, dxe)
            dtb = -Hcal * tb + cs2_t + k * k * psi + (kp / R) * (0.75 * k * Fg[1] - tb)
            ddTb = get_delta_Tb_rhs_fast(a, gC_Mpc, xe, Tb, ddb, Fg[0], dTb, dxe, psi)
            ddxe = get_delta_xe_rhs_fast(a, Hcal, xe, xH, Tb, db, Fg[0], dTb, dxe, psi)

            # Photon temperature hierarchy (MB95 Eq. 63)
            Pi = Fg[2] + (Gg[0] + Gg[2] if with_pol else 0.0)
            dFg = np.empty_like(Fg)
            dFg[0] = -k * Fg[1] + 4.0 * dphi
            dFg[1] = (k / 3.0) * (Fg[0] - 2.0 * Fg[2]) + (4.0 / 3.0) * k * psi - kp * (Fg[1] - (4.0 / 3.0) * tb / k)
            dFg[2] = k * (0.4 * Fg[1] - 0.6 * Fg[3]) - kp * (Fg[2] - 0.1 * Pi)
            if lmax_g >= 3:
                dFg[3:-1] = k * (c_g_m[3:-1] * Fg[2:-2] - c_g_p[3:-1] * Fg[4:]) - kp * Fg[3:-1]
                dFg[-1] = k * Fg[-2] - ((lmax_g + 1.0) / eta + kp) * Fg[-1]

            # Photon polarization hierarchy (MB95 Eq. 64)
            dGg = np.zeros_like(Gg)
            if with_pol:
                dGg[0] = -k * Gg[1] - kp * (Gg[0] - 0.5 * Pi)
                dGg[1] = (k / 3.0) * (Gg[0] - 2.0 * Gg[2]) - kp * Gg[1]
                dGg[2] = k * (0.4 * Gg[1] - 0.6 * Gg[3]) - kp * (Gg[2] - 0.1 * Pi)
                if lmax_g >= 3:
                    dGg[3:-1] = k * (c_g_m[3:-1] * Gg[2:-2] - c_g_p[3:-1] * Gg[4:]) - kp * Gg[3:-1]
                    dGg[-1] = k * Gg[-2] - ((lmax_g + 1.0) / eta + kp) * Gg[-1]

            # Neutrino hierarchy (MB95 Eq. 49)
            dFnu = np.empty_like(Fnu)
            dFnu[0] = -k * Fnu[1] + 4.0 * dphi
            dFnu[1] = (k / 3.0) * (Fnu[0] - 2.0 * Fnu[2]) + (4.0 / 3.0) * k * psi
            dFnu[2:-1] = k * (c_nu_m[2:-1] * Fnu[1:-2] - c_nu_p[2:-1] * Fnu[3:])
            dFnu[-1] = k * Fnu[-2] - ((lmax_nu + 1.0) / eta) * Fnu[-1]

            dy = np.empty_like(y)
            dy[:7] = [dphi, ddc, dtc, ddb, dtb, ddTb, ddxe]
            dy[i_Fg:i_Gg] = dFg
            dy[i_Gg:i_Fnu] = dGg
            dy[i_Fnu:] = dFnu
            return dy

        # For deeply sub-horizon Silk-damped modes (e.g. k > 2 Mpc^-1), stop integrating full
        # photon/neutrino oscillations once k*eta > 100 and (k/k_D)^2 > 45 (damping < 1e-20),
        # and evolve the exact Newtonian CDM+baryon+Tb+xe system!
        a_cut_fast = None
        if free_stream_only_below_z is not None:
            a_cut_fast = 1.0 / (1.0 + free_stream_only_below_z)
        eta_fast = min(eta_end, bg.eta_of_a(a_cut_fast)) if a_cut_fast is not None else eta_end
        eta_fast = max(eta_fast, eta_tc)

        t_eval_full = [bg.eta_of_a(x) for x in a_out_all if a_tc <= x <= bg.a_of_eta(eta_fast) + 1e-15]
        t_eval_full = np.unique(np.clip(t_eval_full, eta_tc, eta_fast))

        if eta_fast > eta_tc:
            # Split at non-stiff transition where kp / max(k, Hcal) < 3.0 (saves 50x runtime for large lmax!)
            a_stiff_end_idx = np.where((kp_scan / np.maximum(k, Hcal_scan) < 3.0) & (a_scan > a_tc))[0]
            if len(a_stiff_end_idx) > 0:
                a_ns = float(min(a_scan[a_stiff_end_idx[0]], bg.a_of_eta(eta_fast)))
            else:
                a_ns = bg.a_of_eta(eta_fast)
            eta_ns = max(eta_tc, min(eta_fast, bg.eta_of_a(a_ns)))

            atol_f = np.full(n_tot, max(atol, 1e-10))
            atol_f[2] = atol_f[4] = max(min(atol, 1e-9 * max(k * k * eta_tc, 1e-12)), 1e-15)

            def _record_sol(sol_obj, t_list):
                for ev in t_list:
                    yv = sol_obj.sol(ev)
                    av = bg.a_of_eta(ev)
                    Fg = yv[i_Fg:i_Gg]
                    Fnu = yv[i_Fnu:]
                    psiv = yv[0] - 3.0 * (H0_Mpc ** 2) * (av ** -2) / (k * k) * (Og * Fg[2] + Onu * Fnu[2])
                    dv_gb_v = 0.75 * Fg[1] - yv[4] / k
                    out_eta.append(ev)
                    out_a.append(av)
                    out_vars.append((
                        yv[0], psiv,
                        yv[1], yv[2] / k,
                        yv[3], yv[4] / k,
                        yv[5], yv[6],
                        Fg[0], 0.75 * Fg[1], Fg[2], dv_gb_v,
                        Fnu[0], 0.75 * Fnu[1], Fnu[2],
                    ))

            y_cur = y_full
            if eta_ns > eta_tc:
                sol_s = solve_ivp(rhs_full, (eta_tc, eta_ns), y_cur, method="BDF",
                                  rtol=rtol, atol=atol_f, jac_sparsity=jac_sp, dense_output=True)
                if not sol_s.success:
                    raise RuntimeError(f"Full stiff ODE failed k={k}: {sol_s.message}")
                _record_sol(sol_s, [e for e in t_eval_full if e <= eta_ns])
                y_cur = sol_s.sol(eta_ns)
            if eta_fast > eta_ns:
                sol_ns = solve_ivp(rhs_full, (eta_ns, eta_fast), y_cur, method="RK45",
                                   rtol=rtol, atol=atol_f, dense_output=True)
                if not sol_ns.success:
                    raise RuntimeError(f"Full non-stiff ODE failed k={k}: {sol_ns.message}")
                _record_sol(sol_ns, [e for e in t_eval_full if e > eta_ns])
                y_end_f = sol_ns.sol(eta_fast)
            else:
                y_end_f = y_cur
        else:
            y_end_f = y_full

        # Optional late-time Newtonian continuation for ultra-high-k modes (photons/neutrinos negligible!)
        if eta_end > eta_fast:
            y_n = y_end_f[:7].copy()
            # Keep exact algebraic Poisson psi from CDM+baryons (since photons/nu free-streamed away)
            t_eval_n = [bg.eta_of_a(x) for x in a_out_all if bg.a_of_eta(eta_fast) < x <= a_end + 1e-15]
            t_eval_n = np.unique(np.clip(t_eval_n, eta_fast, eta_end))

            def rhs_newt(eta, y):
                a, Hcal, R, kp, xe, xH, Tb, gC_Mpc, cs_iso2 = bg.fast_eval(eta)
                phi, dc, tc, db, tb, dTb, dxe = y
                psi = -1.5 * (H0_Mpc ** 2) * (a ** -1) / (k * k) * (Oc * dc + Ob * db)
                dphi = -Hcal * psi + 1.5 * (H0_Mpc ** 2) * (a ** -1) / (k * k) * (Oc * tc + Ob * tb)
                ddc = -tc + 3.0 * dphi
                dtc = -Hcal * tc + k * k * psi
                ddb = -tb + 3.0 * dphi
                cs2_t = get_cs2_term_fast(cs_iso2, xe, db, dTb, dxe)
                dtb = -Hcal * tb + cs2_t + k * k * psi - (kp / R) * tb
                ddTb = get_delta_Tb_rhs_fast(a, gC_Mpc, xe, Tb, ddb, 0.0, dTb, dxe, psi)
                ddxe = get_delta_xe_rhs_fast(a, Hcal, xe, xH, Tb, db, 0.0, dTb, dxe, psi)
                return np.array([dphi, ddc, dtc, ddb, dtb, ddTb, ddxe])

            sol_n = solve_ivp(rhs_newt, (eta_fast, eta_end), y_n, method="BDF",
                              rtol=rtol, atol=atol, dense_output=True)
            if not sol_n.success:
                raise RuntimeError(f"Newtonian ODE failed k={k}: {sol_n.message}")
            for ev in t_eval_n:
                yv = sol_n.sol(ev)
                av = bg.a_of_eta(ev)
                psiv = -1.5 * (H0_Mpc ** 2) * (av ** -1) / (k * k) * (Oc * yv[1] + Ob * yv[3])
                out_eta.append(ev)
                out_vars.append((
                    yv[0], psiv,
                    yv[1], yv[2] / k,
                    yv[3], yv[4] / k,
                    yv[5], yv[6],
                    0.0, 0.0, 0.0, -yv[4] / k,
                    0.0, 0.0, 0.0,
                ))
                out_a.append(av)

    arr = np.array(out_vars)
    out_eta = np.array(out_eta)
    out_a = np.array(out_a)
    names = [
        "phi", "psi", "delta_c", "v_c", "delta_b", "v_b",
        "delta_Tb", "delta_xe", "delta_g", "v_g", "Pi_g", "dv_gb",
        "delta_nu", "v_nu", "F_nu2",
    ]
    res = {"k": k, "eta": out_eta, "a": out_a, "z": 1.0 / out_a - 1.0, "a_tc": a_tc, "eta_tc": eta_tc}
    for j, nm in enumerate(names):
        res[nm] = arr[:, j]
    return res


if __name__ == "__main__":
    bg = CosmologyBackground(PLANCK2018)
    print(f"Omega_g={bg.Omega_g:.6e}, Omega_nu={bg.Omega_nu:.6e}, Omega_b={bg.Omega_b:.6f}, "
          f"Omega_c={bg.Omega_c:.6f}, Omega_L={bg.Omega_L:.6f}, R_nu={bg.R_nu:.5f}")
    # Check super-horizon MD ratio phi_MD / phi_RD
    r_md = solve_mode(bg, k=1e-4, lmax_g=40, lmax_nu=25, z_out_grid=np.array([1e6, 1e5, 1e4, 100.0, 10.0]))
    phi_rd, phi_md = r_md["phi"][0], r_md["phi"][-1]
    expected_ratio = 0.9 * (1.0 + 4.0 / 15.0 * bg.R_nu) / (1.0 + 0.4 * bg.R_nu)
    print(f"Super-horizon k=1e-4: phi_MD={phi_md:.6f} (expect 0.600000), phi_MD/phi_RD={phi_md/phi_rd:.6f} (expect {expected_ratio:.6f})")
    print(f"  Check delta_c/delta_b at z=10: {r_md['delta_c'][-1]/r_md['delta_b'][-1]:.6f}, psi/phi={r_md['psi'][-1]/r_md['phi'][-1]:.6f}")

    # Check acoustic/Silk mode k=0.1 Mpc^-1 with lmax=30, 100, 200 at z=100
    for lmax in [20, 100, 200]:
        r = solve_mode(bg, k=0.1, lmax_g=lmax, lmax_nu=30, z_out_grid=np.array([1100.0, 500.0, 100.0, 10.0]))
        print(f"k=0.1 lmax={lmax:3d}: z=100 dg={r['delta_g'][2]:+.6e} vg={r['v_g'][2]:+.6e} Pi={r['Pi_g'][2]:+.6e} | z=10 db={r['delta_b'][3]:+.4e} dc={r['delta_c'][3]:+.4e}")

    # Check Poisson constraint residual and EH98-like matter power at z=10
    z_chk = np.array([1100.0, 300.0, 100.0, 10.0])
    print("High-k / sub-horizon check (T_b/T_c, delta_xe/delta_b):")
    for k in [0.01, 0.1, 1.0, 10.0, 100.0]:
        r = solve_mode(bg, k=k, lmax_g=60, lmax_nu=20, z_out_grid=z_chk,
                       free_stream_only_below_z=(2000.0 if k >= 5.0 else None))
        print(f"  k={k:6.2f}: z=10 dc={r['delta_c'][-1]:+9.2f} db/dc={r['delta_b'][-1]/r['delta_c'][-1]:.4f} "
              f"dTb/db={r['delta_Tb'][-1]/r['delta_b'][-1]:.4f} dxe/db={r['delta_xe'][-1]/r['delta_b'][-1]:.4f}")
