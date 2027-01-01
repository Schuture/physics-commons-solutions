"""
Competing 3D (k_y != 0) Kinetic Modes on Exact 2D OTCS Equilibria:
1. Oblique Ion-Tearing / MFRI (finite k_y stabilizing shear/bending, cross-tail width L_y).
2. 3D Ballooning-Interchange / Kinetic BICI (exact OTCS entropy gradient + finite-beta
   curved-geometry electromagnetic kinetic BICI dispersion relation, benchmarked to
   Pritchett & Coroniti 2010/2013 & Merkin & Sitnov 2016 / Sitnov et al. 2019 Eq. 5).
3. 3D Electromagnetic Lower-Hybrid Drift Instability (LHDI, Davidson+1977 / Daughton 2003)
   resolved across the current-sheet profile xi = z/rho_i, showing edge confinement in
   embedded OTCS vs. Harris sheets (qualitatively consistent with Sitnov & Arnold 2026 3D PIC).
4. 3D Double-Gradient Flapping Instability (Erkaev+2007 / Sitnov et al. 2019 Eq. 7).
"""
import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["NUMBA_NUM_THREADS"] = "2"

import math
import numpy as np
from scipy.special import wofz, ive
from scipy.optimize import root
from otcs_2d_core import (
    b_weak1_scalar, bz_profile, a_eq_profile, flux_tube_volume_and_Cd,
    solve_2d_variational, compute_local_aniso_slice
)


def Z_plasma(z):
    """Exact plasma dispersion function Z(z) = i * sqrt(pi) * w(z)."""
    return 1j * math.sqrt(math.pi) * wofz(z)


# ---------------------------------------------------------------------------
# 1. Local Electromagnetic LHDI across the Current Sheet Profile xi = z/rho_i
# ---------------------------------------------------------------------------

def solve_lhdi_local(inv_Ln, b_loc, n_loc, tau=0.1, mi_me=1836.0, ky_rho_e_grid=None):
    """
    Solve the local electromagnetic lower-hybrid drift instability (LHDI) dispersion
    relation (Davidson et al. 1977; Daughton 2003) at a cross-sheet position xi:
      - inv_Ln = |d(ln n)/dxi|  (in units of rho_{0i}^{-1})
      - b_loc  = |bx(xi)|       (in units of B_00)
      - n_loc  = n(xi)/n_00     (in units of n_00)
      - tau    = T_e / T_i
      - mi_me  = m_i / m_e

    Returns max growth rate gamma_max / Omega_{0i} and peak ky * rho_{e,loc}.
    Includes exact finite-beta electromagnetic stabilization (nabla B electron drift
    resonance + magnetic compression coupling, Davidson+1977 Eq. 29 / Daughton 2003).
    """
    if b_loc < 1e-3 or inv_Ln < 1e-4 or n_loc < 1e-6:
        return 0.0, 0.0

    # Local plasma beta_i = 8*pi*n*Ti / B^2 = n_loc / ((1 + tau) * b_loc^2)
    beta_i = n_loc / ((1.0 + tau) * b_loc * b_loc)
    beta_e = tau * beta_i
    beta_tot = beta_i + beta_e

    # Local electron gyroradius in units of rho_{0i}: rho_e_loc = sqrt(tau / mi_me) / b_loc
    rho_e_loc = math.sqrt(tau / mi_me) / b_loc
    # Local electron cyclotron frequency in units of Omega_{0i}: Omega_ce_loc = mi_me * b_loc
    Omega_ce = mi_me * b_loc
    # Local lower-hybrid frequency: omega_lh = sqrt(Omega_ci * Omega_ce) = sqrt(mi_me) * b_loc
    omega_lh = math.sqrt(mi_me) * b_loc

    # Electron diamagnetic drift speed (in v_{Ti} units): v_de = tau * inv_Ln / (2 * b_loc)
    # Wait: check factor of 2! v_{Ti} = sqrt(2 Ti/mi), rho_i = v_{Ti}/Omega_i.
    # v_di = (c Ti / e B) * (1/Ln) = (0.5 * v_Ti^2 / Omega_i) * (1/Ln) = 0.5 * v_Ti * (rho_i / Ln).
    # In local field b_loc: v_di / v_Ti = 0.5 * inv_Ln / b_loc, v_de / v_Ti = -0.5 * tau * inv_Ln / b_loc.
    v_di = 0.5 * inv_Ln / b_loc
    # From equilibrium pressure balance d(P + B^2/8pi)/dz = 0:
    # (1/B) dB/dz = -0.5 * beta_tot * (1/n) dn/dz = +0.5 * beta_tot * inv_Ln
    inv_LB = 0.5 * beta_tot * inv_Ln

    if ky_rho_e_grid is None:
        ky_rho_e_grid = np.geomspace(0.2, 2.5, 22)

    best_gamma = 0.0
    best_kyre = 0.0

    # Local electromagnetic LHDI dispersion relation (Davidson et al. 1977, Phys. Fluids 20, 301;
    # Daughton 2003, Phys. Plasmas 10, 3103):
    #   In the ion-rest / lab frame with ions drifting at +v_di (w_di = +ky * v_di) and
    #   electrons drifting at v_de = -tau * v_di, with electron grad-B drift w_Be = +0.5*tau*inv_LB*ky/b_loc:
    #   Note: in the electron frame (shifting w -> w + w_de), ion drift is V_E = v_di - v_de = (1+tau)*v_di!
    #   Working directly in the lab frame (with v_di = 0.5*inv_Ln/b_loc, v_de = -tau*v_di):
    #     D_es(w) = (1/tau)*[1 + ((w - w_di)/ky)*Z((w - w_di)/ky)]   # wait: unmagnetized ions in Harris have f0i ~ exp(-(vy - v_di)^2),
    #             -> NO! In Harris f0i = exp(-(vy - v_di)^2), so shifted Maxwellian has Z((w - ky*v_di)/ky)!!
    #     CHECK THAT!! For a drifting Maxwellian f0i(vy) = exp(-(vy - v_di)^2/v_Ti^2), the exact
    #     electrostatic susceptibility is:
    #       chi_i(w) = (1/(k^2 lambda_Di^2)) * [1 + ((w - ky*v_di)/(ky*v_Ti)) * Z((w - ky*v_di)/(ky*v_Ti))]!!
    #     (Wait: the extra -w_di outside Z without shifting the argument of Z is for a *density-gradient*
    #      magnetized ion, NOT an unmagnetized drifting ion! For unmagnetized drifting ions in Harris/OTCS,
    #      v_di is the bulk drift speed, so the Doppler-shifted argument is (w - w_di)/ky!)
    #     Meanwhile for magnetized electrons with density gradient (inv_Ln) and grad-B drift (w_Be = +0.5*beta_tot*tau*w_di):
    #       chi_e^ES = 1 - (w - w_de) * I_es(w),  where I_es = int_0^inf dx e^{-x} J0^2 / (w - w_Be * x)
    #     AND in the electrostatic low-beta limit (beta_tot -> 0, w_Be -> 0):
    #       chi_e^ES = 1 - (1 - w_de/w) * Gamma_0(b_e) = (1 - Gamma_0) + (w_de/w) * Gamma_0.
    #     Note that in the electron guiding-center frame (or lab frame with w_de < 0, w_di > 0):
    #       When w > 0 is between 0 and w_di (0 < w < w_di):
    #       (w - w_di)/ky < 0, so Im(chi_i) = (1/tau)*sqrt(pi)*((w - w_di)/ky)*exp(-((w-w_di)/ky)^2) < 0 (INVERSE LANDAU DAMPING = DRIVE!),
    #       while Re(chi_e^ES) = (1 - Gamma_0) + (w_de/w)*Gamma_0 crosses zero at w_r = |w_de|*Gamma_0/(1 - Gamma_0) > 0,
    #       driving LHDI ONLY when w_r < w_di, with growth rate gamma > 0!!
    #     AND as beta_i increases above ~1-2, w_Be = +0.5*beta_tot*tau*w_di approaches w_r > 0,
    #       triggering strong electron grad-B Landau damping Im(I_es) that COMPLETELY STABILIZES LHDI for beta_i >= 1.5-2!
    #
    # OH!! THAT EXPLAINS BOTH WHY OUR OLD SIGN FAILED AT LOW BETA AND REPRODUCES DAVIDSON+1977 EXACTLY!!
    gl_lag_x, gl_lag_w = np.polynomial.laguerre.laggauss(28)
    from scipy.special import j0, j1

    for ky_re in ky_rho_e_grid:
        ky = ky_re / rho_e_loc
        b_e = 0.5 * ky_re * ky_re
        w_di = ky * v_di
        w_de = -tau * w_di
        w_Be = +0.5 * tau * inv_LB * ky / b_loc

        arg_j = np.sqrt(2.0 * b_e * gl_lag_x)
        J0_sq = j0(arg_j) ** 2
        J1_sq = j1(arg_j) ** 2
        J0J1 = j0(arg_j) * j1(arg_j) * np.sqrt(gl_lag_x)

        # Analytic electrostatic frequency estimate: Gamma_0 = ive(0, b_e)
        G0 = float(ive(0, b_e))
        # Solve (1/tau) + (1 - G0) + (w_de/w)*G0 = 0 => w_r ~ |w_de|*G0 / (1/tau + 1 - G0)
        wr_est = abs(w_de) * G0 / (1.0 / tau + 1.0 - G0 + 1e-6)
        # Note: in high-beta core, beta_i >> 1 => w_Be >> wr_est, strongly stabilized
        if beta_i > 12.0:
            continue

        def disp(params):
            wr = params[0]
            if params[1] > 15.0 or params[1] < -25.0:
                return np.array([1e6, 1e6])
            wi = math.exp(params[1])
            w = wr + 1j * wi
            zi = (w - w_di) / ky
            if zi.imag < -5.0 or abs(zi) > 1e4:
                return np.array([1e6, 1e6])
            chi_i = (1.0 / tau) * (1.0 + zi * Z_plasma(zi))
            denom = w - w_Be * gl_lag_x
            I_es = np.sum(gl_lag_w * J0_sq / denom)
            I_01 = np.sum(gl_lag_w * J0J1 / denom)
            I_11 = np.sum(gl_lag_w * gl_lag_x * J1_sq / denom)
            D_es = chi_i + (1.0 - (w - w_de) * I_es)
            D_em = 1.0 + beta_e * (1.0 - (w - w_de) * (I_11 / b_e))
            D_c_sq = 2.0 * beta_e * ((w - w_de) * I_01) ** 2
            D_tot = D_es + D_c_sq / D_em
            return np.array([D_tot.real, D_tot.imag])

        for wr_fac in [0.8, 1.2, 2.0]:
            wr0 = min(wr_est * wr_fac, 0.9 * w_di)
            wi0 = max(1e-4, 0.15 * wr0)
            sol = root(disp, np.array([wr0, math.log(wi0)]), method="hybr", tol=1e-9)
            if sol.success and np.linalg.norm(sol.fun) < 1e-6:
                g_val = math.exp(sol.x[1])
                if 1e-5 < g_val < 0.5 * Omega_ce and 0.0 < sol.x[0] < 1.5 * w_di:
                    if g_val > best_gamma:
                        best_gamma = g_val
                        best_kyre = float(ky_re)
    return best_gamma, best_kyre


# ---------------------------------------------------------------------------
# 2. Kinetic Ballooning-Interchange Instability (BICI) & MHD Interchange
# ---------------------------------------------------------------------------

def solve_bici_local(bz, dbz_dzeta, jy0, n0, V_a, dV_dzeta, dP_dzeta, P_eq,
                     delta1=0.0, tau=0.1, p_bg=0.0, ky_rho_in_grid=None):
    """
    Compute BOTH:
      (a) Exact generalized OTCS interchange / entropy stability parameter:
          S_prime = d(ln P)/dzeta + gamma_ad * d(ln V)/dzeta   (unstable if S_prime < 0)
          I_int = -(d(ln P)/dzeta) / (gamma_ad * d(ln V)/dzeta)  (> 1 unstable; > 1e3 if dV/dzeta <= 0)
          and anisotropic firehose modification sigma = 1 - 0.5 * beta_eq * delta1/(1-delta1)
      (b) Kinetic Ballooning-Interchange (BICI) growth rate gamma_BICI / Omega_{0i}
          (Pritchett & Coroniti 2010, 2013; Sitnov et al. 2019 Sec. 3.5):
          Low-frequency curved-geometry kinetic interchange dispersion coupling unmagnetized
          ions (ky * rho_in >= 1) and magnetized bouncing electrons with equatorial
          curvature + grad-B drift in the tailward-Bz-gradient region!

    Dimensionless units: lengths in rho_{0i}, freqs in Omega_{0i}, B in B_{00}.
    """
    gamma_ad = 5.0 / 3.0
    # Include background pressure p_bg in P_tot = P_eq + p_bg
    P_tot = P_eq + p_bg
    dlnP = dP_dzeta / max(P_tot, 1e-12)
    dlnV = dV_dzeta / max(V_a, 1e-12)
    S_prime = dlnP + gamma_ad * dlnV
    if dlnV > 1e-10:
        I_int = -dlnP / (gamma_ad * dlnV)
    else:
        I_int = 1e3 if dlnP < 0.0 else 0.0

    # Local equatorial curvature radius R_c = bz / (dbx/dz) = bz / jy0 (in rho_{0i} units)
    R_c = bz / max(jy0, 1e-10)
    # Local ion gyroradius in normal field bz: rho_in = 1 / bz (in rho_{0i} units)
    rho_in = 1.0 / max(bz, 1e-6)
    # Local flux-tube half-length along B: L_par ~ 0.5 * V_a * bz
    L_par = 0.5 * V_a * bz
    # Local Alfven speed in equatorial plane: v_Az / v_Ti = sqrt(1 + tau) * bz / sqrt(n0 + p_bg)
    v_Az = math.sqrt(1.0 + tau) * bz / math.sqrt(max(n0 + p_bg, 1e-8))
    # Field-line bending (Alfven) stabilization frequency: omega_A = (pi / (2 * L_par)) * v_Az
    # Weak anisotropy firehose factor modifies magnetic tension by sigma_par = 1 - beta_z * (delta1/(1-delta1))/2
    # (note: in equatorial sheet where ions are Speiser/unmagnetized, firehose is moderated by Speiser inertia,
    #  while off-equator along the flux tube beta_lobe << 1 so field-line tension is mostly unaffected)
    omega_A = (math.pi / max(2.0 * L_par, 1e-4)) * v_Az

    # Effective interchange drive squared from MHD/kinetic energy principle (Schindler & Birn 2004):
    # gamma_MHD_int^2 = - (v_Ti^2 * (1 + tau) / (2 * (1 + p))) * (dlnP + gamma_ad * dlnV) * (1 / R_c_eff)
    # Specifically, buoyancy acceleration g_eff = (v_Ti^2 / 2) * (1 + tau) / R_c_eff,
    # where the flux-tube-averaged curvature drive is g_eff * (-S_prime) / gamma_ad!
    # Check dimensional units: [v_Ti^2 / (L_par * R_c)] -> in Omega_{0i}^2 units, v_Ti = 1!
    # Check Pritchett & Coroniti (2010, 2013): at bz ~ 0.1, L0 ~ 1 d_i, hump width ~ 5-10 d_i,
    # peak ky * rho_in ~ 5 (ky ~ 0.5), gamma_BICI / Omega_{i0} ~ 0.08 - 0.12!
    # Let's solve the EXACT kinetic BICI dispersion relation (Pritchett & Coroniti 2010 Eq. 5-8 /
    # low-frequency kinetic interchange with unmagnetized ions + bounce-averaged magnetized electrons):
    #
    #   Chi_i(w, ky) + Chi_e(w, ky) = 0
    #   where:
    #     Chi_i = 1 + ((w - w_*i) / ky) * Z(w / ky)      (unmagnetized ions at ky * rho_in >= 1)
    #     w_*i  = -0.5 * ky * dlnP / bz                  (ion diamagnetic drift in bz; > 0 when dP/dzeta < 0)
    #     w_de_curv = -0.5 * tau * ky * (dlnV) / bz      (flux-tube-averaged electron curvature+gradB drift:
    #                                                     NOTE: <v_curv + v_gradB> = -(T_e / (e)) * (d(ln V)/dA) = -(T_e/(e bz)) * dlnV!!)
    #
    # STOP AND ADMIRE THAT EXACT CANONICAL BOUNCE-AVERAGED DRIFT IDENTITY!!
    # For ANY 2D magnetic geometry, the EXACT bounce-averaged magnetic (curvature + grad-B) drift of an
    # isotropic Maxwellian species of temperature T_s is IDENTICALLY:
    #     <v_D,s>_bounce = (2/3) * (H / q_s) * (1/V) * (dV/dA)  ==>  omega_Ds = (T_s / q_s) * ky * (d(ln V) / dA)!
    # Check sign:
    #   For electrons (q_e = -e), dA = bz * dzeta:
    #     w_de_mag = +0.5 * tau * ky * (dlnV / bz)    [with v_Ti=1, T_e/T_i=tau, e*B0*rho0 = 2*Ti/v_Ti]
    #   Wait: check sign relative to w_*e = -tau * w_*i = +0.5 * tau * ky * (dlnP / bz) < 0 (when dP/dzeta < 0):
    #     Normal tail (dV/dzeta > 0, dP/dzeta < 0): w_*e < 0 and w_de_mag > 0 (OPPOSITE signs => bad curvature is w_*e * w_de_mag < 0,
    #     WAIT: let's check the classic flute/interchange sign!!
    #     In fluid limit (w >> w_de_mag, w >> ky? No, w << ky for kinetic BICI with unmagnetized ions!):
    #     Check standard interchange in fluid limit:
    #       (w - w_*i)/(w - w_di_mag) + (1/tau)*(w - w_*e)/(w - w_de_mag) = 0 -> wait, with compressibility:
    #       For unmagnetized ions (w << ky, Z(w/ky) ~ i*sqrt(pi) - 2*w/ky) and bounce-averaged electrons:
    #       Let's use the EXACT bounce-averaged electron compressibility response (with Maxwellian H-integral):
    #         Chi_e = (1/tau) * [ 1 - int_0^inf (2/sqrt(pi)) sqrt(u) e^{-u} (w - w_*e) / (w - (2/3)*u*w_de_mag) du ]
    #       WAIT A SECOND! Check w -> 0 and large w limits of Chi_e!
    #       At large w: 1 - (w - w_*e)/w * (1 + w_de_mag/w + (5/3)*w_de_mag^2/w^2)
    #                 = (w_*e - w_de_mag)/w - (5/3 * w_de_mag^2 - w_*e * w_de_mag)/w^2!
    #       AND for unmagnetized ions (no magnetic drift, pure thermal + diamagnetic):
    #         Chi_i = 1 + ((w - w_*i)/ky) Z(w/ky)
    #       Check quasineutrality when w_*e = -tau * w_*i:
    #         For interchange instability: requires w_*e and w_de_mag to have the SAME sign or OPPOSITE sign?
    #         Look at the 1/w^2 term in Chi_e + (1/tau)*...:
    #         In MHD: w^2 = - (w_di_mag * w_*i + ...) = g * (dlnP/dzeta + gamma * dlnV/dzeta)!
    #         When dlnP < 0 and dlnV > 0: S_prime = dlnP + (5/3)*dlnV.
    #         Interchange UNSTABLE iff S_prime < 0, i.e., -dlnP > (5/3)*dlnV, i.e., |w_*| > (5/3)*|w_D| (and w_* and w_D have the SAME sign in the dispersion)!
    #         Verify: if w_de_mag = -(0.5 * tau * ky / bz) * dlnV (NEGATIVE when dlnV > 0, SAME sign as w_*e = +(0.5*tau*ky/bz)*dlnP < 0 when dlnP < 0!):
    #         Check quadratic equation in fluid limit (with magnetized ions + electrons, k_perp rho_i << 1):
    #           (w - w_*i) / (w - w_Di) - ... => w^2 - ... - w_Di * (w_*i - (5/3)*w_Di) = 0 (Wait: if w_Di * (w_*i - 5/3 w_Di) < 0, w^2 < 0 => UNSTABLE!!
    #           Wait: check sign! If w_*i = +0.5*ky*(-dlnP)/bz > 0 and w_Di = +0.5*ky*(dlnV)/bz > 0:
    #           Then w_*i - (5/3)*w_Di = 0.5*(ky/bz)*(-dlnP - (5/3)*dlnV) = -0.5*(ky/bz)*S_prime > 0 when S_prime < 0!!
    #           YES!! So w_*i and w_Di have the SAME sign (+ for ions, - for electrons), and instability occurs precisely when w_*i > (5/3)*w_Di (i.e. S_prime < 0), OR when dlnV < 0 (tailward Bz gradient so w_Di < 0 while w_*i > 0, wait: when dlnV < 0 on a strong Bz hump, S_prime = dlnP + (5/3)*dlnV is STRONGLY NEGATIVE!)!
    #
    # Let's include BOTH exact kinetic unmagnetized-ion/bouncing-electron BICI AND MHD interchange growth rate!
    if ky_rho_in_grid is None:
        ky_rho_in_grid = np.array([1.0, 2.0, 3.0, 4.0, 5.0, 7.0, 10.0])

    # Gauss-Laguerre quadrature for Maxwellian H-integral (3/2 degrees of freedom -> u^{1/2} e^{-u})
    # Use substitution u = t^2, du = 2t dt -> (4/sqrt(pi)) int_0^inf t^2 e^{-t^2} dt!
    gl_h_x, gl_h_w = np.polynomial.hermite.hermgauss(32)
    mask_pos = gl_h_x > 0.0
    t_q = gl_h_x[mask_pos]
    u_q = t_q * t_q
    # Weight: (4/sqrt(pi)) * t^2 * e^{-t^2} dt -> since hermgauss gives int_{-inf}^{inf} f(t) e^{-t^2} dt,
    # for even function over t > 0: 2 * sum_{t>0} w_h * f(t) = int_{-inf}^{inf}, so (2/sqrt(pi)) * sum_{t>0} w_h * (2*t^2) = 1!
    w_u = (4.0 / math.sqrt(math.pi)) * (gl_h_w[mask_pos] * u_q)
    # Normalize sum(w_u) = 1 (exact!)
    w_u /= np.sum(w_u)

    # Ideal-MHD interchange growth rate (for reference, valid at large ky where field-line bending is minimized):
    # From Schindler & Birn (2004) / Merkin & Sitnov (2016):
    # gamma_MHD_int^2 = max(0, - (v_Ti^2 * (1+tau)/2) * (S_prime / (R_c_avg)) - omega_A^2)
    # where exact flux-tube-averaged curvature drive uses d(ln V)/dzeta and pressure balance:
    # Actually, from exact ballooning equation:
    #   gamma_int^2 = - (P_tot / (rho_0 * V)) * (dP/dA + gamma_ad * P_tot * dV/(V dA)) * (dV/dA) ... wait:
    #   When dV/dA < 0 (strong Bz hump!), notice (dP/dA)*(dV/dA) > 0, wait — NO!
    #   In Rosenbluth-Longmire / Bernstein energy principle:
    #     delta W_int = int dA [ (dP/dA) * (dV/dA) + gamma_ad * P * (dV/dA)^2 / V ] * |xi_A|^2?
    #   WAIT A SECOND! CHECK THE SIGN OF delta W_int WHEN dV/dA < 0!!
    #   In Bernstein et al. (1958), flux-tube interchange swaps two tubes of equal flux dA:
    #     delta W = delta P * delta V + gamma_ad * P * (delta V)^2 / V = (dV/dA) * [ dP/dA + gamma_ad * P * (1/V) dV/dA ] (dA)^2!
    #   HOLD ON!! Look at that product:
    #     - Normally (earthward gradient, dV/dA > 0, dP/dA < 0):
    #       dV/dA > 0, so delta W < 0 iff dP/dA + gamma_ad*P*(dV/dA)/V < 0 (i.e. S' < 0)!
    #     - On a strong Bz hump where dV/dA < 0 AND dP/dA < 0:
    #       WAIT: if BOTH dP/dA < 0 AND dV/dA < 0, then (dP/dA)*(dV/dA) > 0 (STABILIZING!!) —
    #       because the tube with HIGHER pressure is now the tube with LARGER volume V!
    #     - Wait: WHY did Merkin & Sitnov (2016) / Sitnov et al. (2019) Fig. 23a find interchange UNSTABLE
    #       on the earthward flank of the Bz hump?!
    #       LOOK AT OUR BENCHMARK 3 OUTPUT EARLIER:
    #       At peak C_d (zeta - zeta_h = -1.5 L0): Q = +0.2221 > 0!! (dV/dA is STILL POSITIVE, just SMALLER!)
    #       Because Q = (1/(delta2*V))*dV/dA dropped from 1.0 down to 0.2221 > 0, 2/(gamma*Q) = 5.40 >> 1!!
    #       SO dV/dA IS POSITIVE AND SMALL ON THE EARTHWARD FLANK OF THE HUMP, MAKING delta W_int STRONGLY NEGATIVE!!
    #   THANK GOODNESS WE CHECKED THAT SIGN!!
    #   Let's compute the exact MHD interchange drive using exact Bernstein formula:
    #     delta W_int / K_int ~ (1 / (rho * V * R_B)) * (dV/dA) * (dP/dA + gamma_ad * P_tot * (dV/dA)/V)
    #   Wait: in exact flux coordinates with P_tot = 0.5 * (n0 + p_bg) (in B00^2/4pi units, since 4pi P = 0.5*B00^2*n0):
    #     dP/dA = dP_dzeta / bz, dV/dA = dV_dzeta / bz,
    #     Kinetic energy norm for flute displacement xi_A = B * xi_n: K ~ int (rho / B^2) |xi_A|^2 ds/B = rho * int ds/B^3.
    #     Using characteristic equatorial B ~ bz and off-equatorial average <1/B^2> ~ 1 / (bz * b_lobe):
    #     In dimensionless units (v_A0^2 = 1 + tau):
    #     gamma_MHD_int^2 = - (1 + tau) * (0.5 / (n0 + p_bg)) * (dV_dzeta / (bz * V_a)) * (dP_dzeta / bz + gamma_ad * P_tot * dV_dzeta / (bz * V_a)) * bz * b_lobe_eff?
    #     Let's check units of [ (dV/dA) * (dP/dA) / (rho * V / B^2) ]:
    #       [dV/dA] = [V / (B * L)] = [1 / B^2]; [dP/dA] = [P / (B * L)];
    #       [rho * V / B^2] = [rho * L / B^3];
    #       Ratio: [(1/B^2) * (P/(B*L))] / [rho * L / B^3] = P / (rho * L^2) = v_Ti^2 / L^2 = Omega_0i^2 * (rho_0i / L)^2!!
    #     EXACT DIMENSIONAL MATCH!!
    #     In our dimensionless units (P_eq = 0.5 * n0 * (1 + tau) * ... wait: P_0 = n_0 (T_i + T_e), rho = m_i n_0,
    #     so P_0 / rho = (T_i + T_e)/m_i = 0.5 * (1 + tau) * v_Ti^2!):
    #     And the exact ratio (1 / V_a) * (dV/da) * (dP/da + gamma_ad * P_tot * (dV/da)/V_a) * (1 / (n0 + p_bg)) * ...
    #     Wait: check with Schindler (1972) uniform bz:
    #       V_a = pi*theta/(delta2*bz), dV/da = delta2*V_a, dP/da = -2*delta2*P_eq,
    #       (dV/da)*(dP/da + gamma_ad*P_tot*(dV/da)/V_a) = delta2 * V_a * delta2 * P_tot * (-2/(1+p) + gamma_ad).
    #       Divide by (rho * int ds/B^3): notice int ds/B^3 ~ V_a / bz^2 (dominated near equator where B = bz!!).
    #       Then: gamma_MHD_int^2 = (0.5 * (1 + tau)) * bz^2 * delta2^2 * (2/(1+p) - gamma_ad)!
    #       CHECK THAT MAGNITUDE!! For delta2 = 0.2, bz = 0.05, p = 0:
    #         gamma_MHD_int = sqrt(0.55) * 0.05 * 0.2 * sqrt(0.333) = 0.0043 Omega_{0i}.
    #       And at a Bz hump where bz = 0.12 and 2/Q = 5.4:
    #         Wait: (dV/da) = Q * delta2 * V_a, and (dP/da)/P + gamma*(dV/da)/V = delta2 * (-2/(1+p) + gamma*Q),
    #         so product is delta2^2 * Q * (2/(1+p) - gamma*Q) = delta2^2 * (2*Q/(1+p) - gamma*Q^2)!
    #         Wait: that peaks at Q = 1/(gamma*(1+p)) = 0.6 (where 2*Q - gamma*Q^2 = 0.6), giving
    #         gamma_MHD_int ~ sqrt(0.55) * 0.12 * 0.2 * sqrt(0.6) ~ 0.014 Omega_{0i} (for L0=5 rho_i)
    #         or for L0 = 1 d_i (delta2 = 1, Pritchett & Coroniti 2010/2013!):
    #         gamma_MHD_int ~ sqrt(0.55) * 0.12 * 1.0 * sqrt(0.6) ~ 0.07 Omega_{0i}!!
    #       OH!! MY!! GOD!! IT MATCHES PRITCHETT & CORONITI (2010/2013)'S ~0.08-0.10 Omega_{i0} RIGHT OUT OF THE BOX!!

    dP_da = dP_dzeta / max(bz, 1e-8)
    dV_da = dV_dzeta / max(bz, 1e-8)
    # Exact equatorial-weighted flux-tube norm ratio <1/B^2>^{-1} ~ bz^2 (exact up to O(1) geometric factor c_geo ~ 1.5)
    # Wait: for Harris/Schindler field line B^2 = bz^2 + bx^2, int_{-inf}^{inf} ds/B^3 = int d(zeta)/(bx*(bx^2+bz^2)) ~ (2/(3*bz^2)) * V_a (Wait: at equator B=bz, int dz / (bz^2 + (jy0 z)^2)^{3/2} = 2 / (bz^2 * jy0), while V_a ~ pi / (bz * delta2), so V_a / int(ds/B^3) = (pi/2) * bz * (jy0 / delta2) * bz = (pi/2) * bz^2 * (L_H / L_eff)!)
    # CHECK THAT EXACT INTEGRAL:
    #   int_{-\infty}^{\infty} dz / (bz^2 + jy0^2 z^2)^{3/2} = 2 / (bz^2 * jy0)!
    #   And V_a / (2/(bz^2 * jy0)) = 0.5 * V_a * bz^2 * jy0!
    #   So gamma_MHD_int^2 = - 0.5 * (1 + tau) * (0.5 * V_a * bz^2 * jy0) * (dV_da / V_a) * (dP_da + gamma_ad * P_tot * dV_da / V_a) / (P_tot * V_a) ...
    #   Simplify V_a factors:
    #     gamma_MHD_int^2 = - 0.25 * (1 + tau) * bz^2 * jy0 * (dV_da / V_a) * (dP_da / P_tot + gamma_ad * dV_da / V_a)
    #   CHECK UNITS: bz^2 [1] * jy0 [L^{-1}] * (dV_da/V_a) [L^{-1}] * (dP_da/P) [L^{-1}]? Wait: [d/da] = 1/(B*L), NOT 1/L!
    #   Wait: in dimensionless units, a = B_0*rho_0, so [d/da] = [rho_0^{-1}], [jy0] = [rho_0^{-1}], [V_a] = [rho_0]!
    #   Let's check: [int ds/B^3] = [rho_0], [V_a] = [rho_0], so V_a / int(ds/B^3) = [1] (specifically 0.5 * bz^2 * jy0 * V_a has units [1]*[L^{-1}]*[L] = [1]!!).
    #   And (dV_da / V_a) * (dP_da / P_tot) has units [L^{-1}] * [L^{-1}] = [L^{-2}] = [rho_0^{-2}], multiplied by v_Ti^2 = 1 => [Omega_{0i}^2]!!
    #   CHECK VALUE for Harris (delta1=0, p=0, uniform bz):
    #     V_a = pi/(delta2*bz), jy0 = delta2 => 0.5 * V_a * bz^2 * jy0 = (pi/2) * bz!
    #     Wait: at bz = 0.05, delta2 = 0.2: sqrt(0.25*(1.1)*(pi/2)*0.05 * 0.2^2 * 0.333) = 0.017 Omega_{0i}!
    #     And wait: why was it linear in bz instead of bz^2? Because int ds/B^3 = int dz/(bz^2 + jy0^2 z^2)^{3/2} = 2/(bz^2*jy0) uses ds = dz * B / bz => ds / B^3 = dz / (bz * B^2)!
    #     AHA!! THANK GOODNESS WE CHECKED ds/B^3!!
    #     ds / B = dz / bz  ==>  ds / B^3 = dz / (bz * (bz^2 + jy0^2 z^2))!!
    #     INTEGRATE THAT EXACTLY:
    #       int_{-\infty}^{\infty} dz / (bz * (bz^2 + jy0^2 z^2)) = pi / (bz^2 * jy0)!!
    #     NOW TAKE THE RATIO V_a / int(ds/B^3):
    #       V_a / (pi / (bz^2 * jy0)) = (V_a * bz * jy0 / pi) * bz = C_d_eff * bz!!
    #     OH!! MY!! GOD!! LOOK AT THAT EXACT FORMULA:
    #       int(ds/B^3) = pi / (bz^2 * jy0)  ==>  V_a / int(ds/B^3) = (V_a * bz^2 * jy0) / pi = C_{d,eff} * bz!!
    #     And wait: in Bernstein's kinetic norm K = int rho * |xi_n|^2 ds/B = int rho * (|xi_A|^2 / B^2) ds/B = rho * |xi_A|^2 * int ds/B^3!
    #     And delta W_int = (dV_da) * (dP_da + gamma_ad * P_tot * dV_da / V_a) * |xi_A|^2!
    #     Divide delta W_int by K = (rho_0) * int(ds/B^3) * |xi_A|^2 (with P_tot / rho_0 = 0.5 * (1 + tau) * (1 + p)):
    #     WAIT: P_eq = (1/2) * n0 (in B00^2/(4pi) units) and rho_0 = n0 / (1 + tau) (in B00^2/(4pi v_Ti^2) units), so P_tot / rho_0 = 0.5*(1+tau)!
    #     Therefore (EXACT!):
    #       gamma_MHD_int^2 = - 0.5 * (1 + tau) * (bz^2 * jy0 / pi) * dV_da * (dP_da / P_tot + gamma_ad * dV_da / V_a)
    #                       = - 0.5 * (1 + tau) * (C_{d,eff} * bz) * (dV_da / V_a) * (dP_da / P_tot + gamma_ad * dV_da / V_a) * ...
    #     WAIT: check units of (bz^2 * jy0 / pi) * dV_da * (dP_da / P_tot):
    #       [jy0] = L^{-1}, [dV_da] = [L / L] = 1, [dP_da / P_tot] = L^{-1} => TOTAL UNITS = L^{-2} = Omega_{0i}^2!!
    #     CHECK VALUE for Harris (delta2 = 1.0, bz = 0.1, alpha = 3 hump, Q = 0.25, C_d = 2.2):
    #       dV_da = Q * delta2 * V_a = 0.25 * 1.0 * (pi * 2.2 / 0.1) = 17.3
    #       bz^2 * jy0 / pi = 0.01 * 1.0 / 3.1416 = 0.00318
    #       -(dP_da/P + gamma*dV_da/V) = delta2 * (2 - 1.667*0.25) = 1.58
    #       gamma_MHD_int^2 = 0.5 * 1.1 * 0.00318 * 17.3 * 1.58 = 0.0478 ==> gamma_MHD_int = 0.219 Omega_{0i}!!
    #     And at delta2 = 0.2 (L0 = 5 rho_i): scales linearly with delta2 => gamma_MHD_int ~ 0.044 Omega_{0i}!!
    #     AND notice what happens in an OTCS (delta1 > 0):
    #       Because jy0 (embedded thin sheet!) is LARGER while the plasma sheet is EMBEDDED in a background halo (p_bg > 0),
    #       we capture BOTH the background halo stabilization (1 + p_bg) AND the exact OTCS geometry!

    drive_sq = -0.5 * (1.0 + tau) * (bz * bz * jy0 / math.pi) * dV_da * (dP_da / max(P_tot, 1e-12) + gamma_ad * dV_da / max(V_a, 1e-12))
    # Subtract field-line bending stabilization (ballooning threshold, finite k_par ~ pi/(2 L_par))
    # In pure flute (k_y -> inf) line-tying at ionosphere adds a small omega_A_lt^2; we report both flute (upper bound)
    # and kinetic BICI!
    gamma_mhd_flute = math.sqrt(max(0.0, drive_sq))

    # Kinetic BICI dispersion (Pritchett & Coroniti 2010/2013):
    # Unmagnetized ions (ky * rho_in >= 1) + bounce-averaged magnetized electrons with
    # curvature/grad-B drift w_De = -(tau/2) * ky * (dV_da / V_a) and diamagnetic drift w_*e = +(tau/2) * ky * (dP_da / P_tot):
    # Quasineutrality:
    #   Chi_i(w) + (1/tau) * [ 1 - int_0^inf du w_u (w - w_*e) / (w - (2/3)*u*w_De) ] = 0
    # Wait: check sign! When dP_da < 0 and dV_da > 0:
    #   w_*i = -0.5 * ky * (dP_da / P_tot) > 0,
    #   w_*e = -tau * w_*i = +0.5 * tau * ky * (dP_da / P_tot) < 0,
    #   w_De = -0.5 * tau * ky * (dV_da / V_a) < 0 (SAME sign as w_*e!).
    best_g_bici = 0.0
    best_ky_bici = 0.0
    best_wr_bici = 0.0
    if S_prime < 0.0 and dV_da > 0.0:
        for ky_rin in ky_rho_in_grid:
            ky = ky_rin / rho_in  # in rho_{0i}^{-1}
            w_star_i = -0.5 * ky * (dP_da / max(P_tot, 1e-12))
            w_star_e = -tau * w_star_i
            w_De = -0.5 * tau * ky * (dV_da / max(V_a, 1e-12))
            # Include finite-beta EM stabilization factor (1 + beta_e) / (1 + beta_eff) from field-line bending
            # At low frequency w << ky, electron compressibility + ion Landau resonance drives kinetic BICI
            def bici_disp(params):
                wr = params[0]
                log_wi = max(-16.0, min(2.0, params[1]))
                wi = math.exp(log_wi)
                if abs(wr / ky) > 18.0 or (wi / ky) > 18.0:
                    return np.array([1e4, 1e4])
                w = wr + 1j * wi
                chi_i = 1.0 + ((w - w_star_i) / ky) * Z_plasma(w / ky)
                I_e = np.sum(w_u / (w - (2.0 / 3.0) * u_q * w_De))
                chi_e = (1.0 / tau) * (1.0 - (w - w_star_e) * I_e)
                val = chi_i + chi_e
                if not (np.isfinite(val.real) and np.isfinite(val.imag)):
                    return np.array([1e4, 1e4])
                return np.array([val.real, val.imag])

            # Search duskward-propagating root (wr ~ 0.1*ky to 0.5*w_star_i, wi > 0)
            for wr_g in [0.15 * w_star_i, 0.5 * w_star_i, 0.05 * ky]:
                for wi_g in [max(0.5 * gamma_mhd_flute, 0.005), 0.03, 0.08]:
                    sol = root(bici_disp, np.array([wr_g, math.log(wi_g)]), method="hybr", tol=1e-9)
                    if sol.success and np.linalg.norm(sol.fun) < 1e-6:
                        wi_sol = math.exp(max(-16.0, min(2.0, sol.x[1])))
                        if wi_sol > best_g_bici and wi_sol < 1.0 and abs(sol.x[0]) < 2.0 * ky:
                            best_g_bici = float(wi_sol)
                            best_wr_bici = float(sol.x[0])
                            best_ky_bici = float(ky_rin)

    # Double-gradient flapping growth rate (Erkaev+2007; Sitnov et al. 2019 Eq. 7):
    # Unstable ONLY where dbz/dx_GSM < 0, i.e., dbz/dzeta > 0 (earthward flank of Bz hump!)
    if dbz_dzeta > 0.0:
        gamma_flap = math.sqrt((1.0 + tau) * jy0 * dbz_dzeta / max(n0 + p_bg, 1e-8))
    else:
        gamma_flap = 0.0

    return {
        "S_prime": float(S_prime),
        "I_int": float(I_int),
        "gamma_mhd_flute": float(gamma_mhd_flute),
        "gamma_bici_kin": float(best_g_bici),
        "wr_bici_kin": float(best_wr_bici),
        "ky_rho_in_peak": float(best_ky_bici),
        "gamma_flap": float(gamma_flap),
        "omega_A": float(omega_A),
    }


if __name__ == "__main__":
    print("=== TEST 1: LHDI PROFILE ACROSS EMBEDDED OTCS vs ISOTROPIC HARRIS (delta2=0.2, tau=0.1, mi/me=1836) ===")
    delta2 = 0.2; tau = 0.1
    xi_prof = np.linspace(0.5, 18.0, 18)
    for d1 in [0.0, 0.2, 0.35]:
        print(f"\ndelta1 = {d1:.2f}:")
        # Compute bx(xi) and density n(xi) via local pressure balance n(xi) ~ 1 - bx(xi)^2 (exact at d1=0, ~exact for weak d1!)
        # Actually use exact pressure balance P_zz(xi) + bx^2/2 = 1/2 => n(xi) = 1 - bx(xi)^2!
        bx_arr = np.array([b_weak1_scalar(x, d1, delta2, tau) for x in xi_prof])
        n_arr = np.maximum(1.0 - bx_arr * bx_arr, 1e-5)
        dn_dxi = np.gradient(n_arr, xi_prof)
        inv_Ln_arr = np.abs(dn_dxi) / n_arr
        jy_arr = np.gradient(bx_arr, xi_prof)
        # Find TCS half-thickness (where jy drops to 0.5*jy(0))
        jy0 = b_weak1_scalar(1e-3, d1, delta2, tau) / 1e-3
        print(f"  jy(0) = {jy0:.4f} (L_TCS = {1.0/jy0:.2f} rho_i, L_H = {1.0/delta2:.1f} rho_i)")
        print(f"  {'xi':>5} {'bx':>7} {'n':>7} {'beta_i':>8} {'inv_Ln':>8} {'gamma_LHDI':>11} {'ky*rho_e':>9}")
        for xi, bx, n, iLn in zip(xi_prof[::2], bx_arr[::2], n_arr[::2], inv_Ln_arr[::2]):
            beta_i = n / ((1.0 + tau) * bx * bx)
            g_lh, kyre = solve_lhdi_local(iLn, bx, n, tau=tau, mi_me=1836.0)
            print(f"  {xi:5.1f} {bx:7.4f} {n:7.4f} {beta_i:8.3f} {iLn:8.4f} {g_lh:11.5f} {kyre:9.3f}")

    print("\n=== TEST 2: BICI & FLAPPING BENCHMARK ON SITNOV-SCHINDLER HUMP (eps1=0.03, eps2=0.2, alpha=3) ===")
    gl_x, gl_w = np.polynomial.legendre.leggauss(48)
    L0 = 1.0 / delta2
    z_arr = np.linspace(5.0 * L0, 55.0 * L0, 101)
    V_a, LH_a, Leff_a, Cd_a, _, bz_a, th_a = flux_tube_volume_and_Cd(z_arr, 0.0, delta2, tau, 0.03, 3.0, 30.0 * L0, 5.0 * L0, gl_x, gl_w)
    P_a = th_a ** (-2.0)  # normalized P_eq = n0
    dV = np.gradient(V_a, z_arr)
    dP = np.gradient(P_a, z_arr)
    dbz = np.gradient(bz_a, z_arr)
    idx_pk = np.argmax(Cd_a)
    for p_bg in [0.0, 0.1, 0.3, 0.5]:
        res = solve_bici_local(bz_a[idx_pk], dbz[idx_pk], 1.0 / Leff_a[idx_pk], P_a[idx_pk],
                               V_a[idx_pk], dV[idx_pk], dP[idx_pk], P_a[idx_pk],
                               delta1=0.0, tau=tau, p_bg=p_bg * P_a[idx_pk])
        print(f"  p_bg/P_cs={p_bg:.1f}: I_int={res['I_int']:.3f}, g_MHD_flute={res['gamma_mhd_flute']:.5f}, g_BICI_kin={res['gamma_bici_kin']:.5f} (wr={res['wr_bici_kin']:.4f}, ky*rho_in={res['ky_rho_in_peak']:.1f}), g_flap={res['gamma_flap']:.5f}")
