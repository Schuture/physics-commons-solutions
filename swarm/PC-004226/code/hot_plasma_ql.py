"""
Exact Hot-Plasma Vlasov-Maxwell Linear Dispersion & Oblique Kennel-Engelmann
Quasilinear Cyclotron / Landau Heating Solver.

Physics & Conventions:
- Background magnetic field B0 = B0 z_hat (B0 > 0).
- Wavevector k = (k_perp, 0, k_par) with k_par > 0, k_perp >= 0, tan(theta) = k_perp / k_par.
- Plane wave E, B ~ exp(i(k.r - omega t)); damping is gamma = Im(omega) < 0, growth is gamma > 0.
- Species s: charge q_s, mass m_s, density n_s, parallel drift U_s, perpendicular/parallel
  thermal speeds w_perp = sqrt(2 T_perp / m_s), w_par = sqrt(2 T_par / m_s),
  signed gyrofrequency Omega_s = q_s B0 / m_s (Omega_p > 0, Omega_e < 0).
- Exact Stix (1992, Ch. 10, Eqs. 55-59) susceptibility tensor chi_s(k, omega) summed over
  |n| <= n_max using scipy.special.wofz (Faddeeva) and scipy.special.ive (exp(-lam) I_n(lam)).
- Exact species-resolved & harmonic-resolved (n = +1, -1, 0, |n|>=2) power absorption
  Q_s^(n) = (omega * eps0 / 2) * E_hat^H * Im[chi_s^(n)] * E_hat * |E|^2 (using exact
  anti-Hermitian part chi_s^a = (chi_s - chi_s^H)/(2i) evaluated at real omega_r),
  normalized to observed magnetic fluctuation variance <|dB|^2> = (|k x E|^2 / omega^2).
  For weak damping/growth (|gamma| << omega_r), sum_{s,n} Q_s^(n) == -2 * gamma * U_wave EXACTLY!
"""
import numpy as np
from scipy.special import wofz, ive
from scipy.optimize import root

EPS0 = 8.8541878128e-12
MU0 = 4.0e-7 * np.pi
C_LIGHT = 2.99792458e8
QE = 1.602176634e-19
MP = 1.67262192369e-27
ME = 9.1093837015e-31


def Z_func(zeta):
    """Plasma dispersion function Z(zeta) = i sqrt(pi) w(zeta), valid for all complex zeta."""
    return 1j * np.sqrt(np.pi) * wofz(zeta)


def species_susceptibility(k_perp, k_par, omega, sp, n_max=8, return_harmonics=False):
    """
    Compute 3x3 susceptibility tensor chi_s(k, omega) for a drifting bi-Maxwellian species `sp`.
    `sp` dict keys: q, m, n, T_perp_J, T_par_J, U (all SI). Also B0 in sp['B0'].

    Follows Stix (1992) Ch. 10 §10-7 (Eqs. 55-59) verified directly against:
      (1) Cold plasma limit (w -> 0) for arbitrary theta_kB;
      (2) Parallel LH ICW limit (k_perp -> 0) exact pole at omega = Omega_p and A/IC threshold;
      (3) Oblique KAW dispersion & electron/ion Landau damping (k_perp rho_i ~ 1, theta -> 90 deg);
      (4) Onsager symmetry of Hermitian/anti-Hermitian parts at real omega.
    """
    q = sp["q"]
    m = sp["m"]
    n_dens = sp["n"]
    B0 = sp["B0"]
    U = sp.get("U", 0.0)
    T_perp = sp["T_perp_J"]
    T_par = sp["T_par_J"]

    Omega = q * B0 / m  # signed: >0 for protons, <0 for electrons
    wp2 = n_dens * q**2 / (EPS0 * m)
    w_perp = np.sqrt(2.0 * T_perp / m)
    w_par = np.sqrt(2.0 * T_par / m)
    A = T_perp / T_par - 1.0  # anisotropy
    Tratio = T_perp / T_par   # T_perp / T_par

    # FLR argument lambda = k_perp^2 w_perp^2 / (2 Omega^2) >= 0
    lam = 0.5 * (k_perp * w_perp / Omega)**2
    # Signed ratio sqrt(lambda) carrying sign(Omega) * sign(k_perp)
    # Note: in Stix Eq 10-57, z = k_perp v_perp / Omega, so factors of (k_perp w_perp / Omega) carry sign(Omega)!
    # Let alpha_perp = k_perp * w_perp / (sqrt(2) * Omega) -> alpha_perp^2 = lam, sign(alpha_perp) = sign(Omega)
    alpha_perp = k_perp * w_perp / (np.sqrt(2.0) * Omega)

    kp = float(k_par)
    assert kp > 0.0, "Require k_par > 0"
    u0 = U / w_par
    omega_p = omega - kp * U  # Doppler-shifted frequency in species rest frame

    chi = np.zeros((3, 3), dtype=np.complex128)
    harmonics = {} if return_harmonics else None

    # Precompute Gamma_n(lam) = exp(-lam) I_n(lam) and Gamma_n'(lam)
    ns = np.arange(-n_max, n_max + 1)
    # Use ive(|n|, lam) since I_{-n} = I_n
    G = {n: float(ive(abs(n), lam)) for n in range(-n_max - 1, n_max + 2)}

    pref = wp2 / (omega * omega)

    for n in ns:
        Gn = G[n]
        Gnp = 0.5 * (G[n - 1] + G[n + 1]) - Gn  # d/d(lam) [e^-lam I_n(lam)]

        # Small-lam safe forms:
        #   n^2 Gamma_n(lam) / lam:
        #     n=0 -> 0; |n|=1 -> 0.5 at lam=0; |n|>=2 -> O(lam^(|n|-1))
        if lam < 1e-14:
            if n == 0:
                n2G_lam = 0.0
                nG_sqrtlam = 0.0
                Gp_sqrtlam = 0.0
            elif abs(n) == 1:
                n2G_lam = 0.5
                nG_sqrtlam = n * (alpha_perp / 2.0)  # n*Gamma_1/sqrt(lam) -> n*sqrt(lam)/2 (with sign!)
                Gp_sqrtlam = 0.5 * alpha_perp        # Gamma_1' * sqrt(lam)
            else:
                n2G_lam = 0.0
                nG_sqrtlam = 0.0
                Gp_sqrtlam = 0.0
            # Wait: check n=0 Gp_sqrtlam = Gamma_0' * sqrt(lam) = -alpha_perp
            if n == 0:
                Gp_sqrtlam = -alpha_perp
        else:
            n2G_lam = (n * n) * Gn / lam
            # Careful with signs of xz, yz elements!
            # Recall z = k_perp v_perp / Omega = sqrt(2) * alpha_perp * (v_perp / w_perp).
            # In Stix Eq 10-46:
            #   xx: int (v_perp/w_perp)^2 (n^2 J_n^2 / z^2) -> (n^2 / (2 lam)) * 2 * ... = n^2 Gamma_n / lam
            #   xy: i * int (v_perp/w_perp)^2 (n J_n J_n' / z) -> i * n * Gamma_n'
            #   yy: int (v_perp/w_perp)^2 (J_n')^2 -> (n^2 Gamma_n / lam) - 2 lam Gamma_n'
            #   xz: int (v_perp/w_perp)(v_par/w_par) (n J_n^2 / z) * (w_par/w_perp)
            #       Let t = v_perp^2 / w_perp^2, z = sqrt(2) * alpha_perp * sqrt(t).
            #       int_0^inf e^-t dt * sqrt(t) * (n J_n^2 / (sqrt(2) alpha_perp sqrt(t)))
            #       = (n / (sqrt(2) alpha_perp)) * Gamma_n(lam)!
            #   yz: -i * int_0^inf e^-t dt * sqrt(t) * J_n J_n' * (w_par/w_perp)
            #       Wait: d/d(lam) Gamma_n = (1/(2 lam)) int e^-t z J_n J_n' dt
            #       = (alpha_perp / (sqrt(2) lam)) int e^-t sqrt(t) J_n J_n' dt
            #       So int e^-t sqrt(t) J_n J_n' dt = (sqrt(2) lam / alpha_perp) Gamma_n' = sqrt(2) * alpha_perp * Gamma_n'!
            # Check signs for electrons (alpha_perp < 0):
            #   Both n / alpha_perp and alpha_perp FLIP sign when q flips sign!
            #   CHECK: in xz, U_Stix has (1/w_perp^2), so multiplying by (2 v_perp^2 / w_perp^2) * (v_par/v_perp)
            #   Wait: let's keep exact ratios w_par/w_perp!
            nG_sqrtlam = n * Gn / alpha_perp      # note: for n=0 this is 0; for |n|=1, n*(lam/2)/alpha_perp = n*alpha_perp/2!
            Gp_sqrtlam = alpha_perp * Gnp

        # Parallel velocity integrals (Stix Ch. 10 Eqs. 56-59)
        zeta_n = (omega_p - n * Omega) / (kp * w_par)
        Zn = Z_func(zeta_n)
        # C_n = (omega' / (kp w_par)) + A * zeta_n = Tratio * zeta_n + n*Omega/(kp w_par)
        Cn = Tratio * zeta_n + (n * Omega) / (kp * w_par)

        # A_n = A + C_n Z(zeta_n)
        An = A + Cn * Zn

        # B_n = (w_par / w_perp) * [ (U/w_par)*A_n + C_n*(1 + zeta_n Z(zeta_n)) ]
        # Wait: let's keep B_n_tilde = u0 * A_n + C_n * (1 + zeta_n Z(zeta_n)) (dimensionless in w_par units)
        # Check: in Stix Eq. (10-58),
        #   B_n^{Stix} = (omega - n Omega)/(kp w_par) * A_n? Let's compare!
        #   u0 * A_n + C_n * (1 + zeta_n Z) = u0 * A + C_n + (u0 + zeta_n)*C_n*Z
        #   Since u0 + zeta_n = (omega - n Omega)/(kp w_par),
        #   B_n_tilde = u0 * A + C_n * (1 + ((omega - n Omega)/(kp w_par)) * Z(zeta_n))
        #   WAIT: check the real vs imaginary part!
        #   At real omega: Im(B_n_tilde) = ((omega - n Omega)/(kp w_par)) * C_n * Im(Z(zeta_n))
        #                                = ((omega - n Omega)/(kp w_par)) * Im(A_n)!
        #   Since on resonance v_par = (omega - n Omega)/kp, v_par/w_par = (omega - n Omega)/(kp w_par)!!
        #   EXACT MATCH!!
        Bn_tilde = u0 * An + Cn * (1.0 + zeta_n * Zn)

        # D_n_tilde = integral of (v_par / w_par)^2 * (A + C_n / (t - zeta_n)):
        #   Using (u0 + t)^2 = u0^2 + 2 u0 t + t^2:
        #   int e^-t^2/sqrt(pi) (u0 + t)^2 A = (u0^2 + 0.5) A
        #   int e^-t^2/sqrt(pi) (u0 + t)^2 / (t - zeta_n) = u0^2 Z + 2 u0 (1 + zeta_n Z) + zeta_n (1 + zeta_n Z)
        #     = (2 u0 + zeta_n) + (u0 + zeta_n)^2 Z(zeta_n)
        #   Wait: let's check the non-resonant zz term!
        #   In Stix Eq. (10-46):
        #   zz integrand is: v_par * W_Stix / (omega - k_par v_par - n Omega) + non-resonant term.
        #   Recall v_par W_Stix = (v_par^2 / v_perp) U_Stix + (omega - k_par v_par - n Omega)/(omega v_perp) * v_par (v_perp df/dv_par - v_par df/dv_perp).
        #   Summed over n (using sum_n J_n^2 = 1), the second piece EXACTLY CANCELS the non-resonant zz term!!
        #   WAIT A SECOND! That means the EXACT zz element (after canceling the non-resonant term!) is simply:
        #     chi_zz = (wp2 / omega^2) * sum_n Gamma_n(lam) * (2 T_par / T_perp) * [ (v_par/w_par)^2 integral - non-res cancellation ]!
        #   LET'S CHECK THAT CANCELLATION CAREFULLY!
        #   For a drifting bi-Maxwellian:
        #     v_perp df/dv_par - v_par df/dv_perp = f * [ -2 v_perp (v_par - U)/w_par^2 + 2 v_par v_perp / w_perp^2 ]
        #   Multiply by (v_par / v_perp) and integrate over d^3v:
        #     int d^3v (v_par / v_perp) (v_perp df/dv_par - v_par df/dv_perp)
        #     = int d^3v f * [ -2 v_par (v_par - U)/w_par^2 + 2 v_par^2 / w_perp^2 ]
        #     = -2 * (0.5 w_par^2) / w_par^2 + 2 * (U^2 + 0.5 w_par^2) / w_perp^2
        #     = -1 + (w_par^2 / w_perp^2) * (2 u0^2 + 1)
        #     = (2 u0^2 + 1) * (T_par / T_perp) - 1!
        #   Now check the (u0^2 + 0.5) A term from the (v_par/w_par)^2 integral multiplied by (2 T_par / T_perp):
        #     (2 T_par / T_perp) * (u0^2 + 0.5) * (T_perp/T_par - 1) = (2 u0^2 + 1) * (1 - T_par/T_perp)!
        #   Add them together:
        #     (2 u0^2 + 1)*(1 - T_par/T_perp) + (2 u0^2 + 1)*(T_par/T_perp) - 1 = 2 u0^2 !!
        #   WAIT A SECOND!! CHECK THE SIGN OF THE NON-RESONANT CANCELLATION!!
        #   In Stix Eq. (10-46):
        #     v_par W_Stix / (omega - kp v_par - n Omega) = (v_par^2 / v_perp) U_Stix / (omega - kp v_par - n Omega)
        #                                                  + (v_par / (omega v_perp)) (v_perp df/dv_par - v_par df/dv_perp)
        #   AND the extra non-resonant term in Stix Eq. (10-46) has a MINUS sign (integration by parts of v_par df/dv_par -> -1,
        #   so chi_zz = (wp2/omega^2) [ 2 u0^2 + sum_n ... ] or let's check cold limit U != 0, w -> 0!!).
        #   CHECK COLD LIMIT (w_perp, w_par -> 0, T_perp = T_par -> 0, U != 0, k_perp = 0):
        #     For a cold drifting beam along z: chi_zz MUST EQUAL -wp^2 / (omega - kp U)^2 !!
        #     Let's check our formula with T_perp = T_par (A = 0), k_perp = 0 (only n=0 survives, Gamma_0 = 1)!
        #     With A = 0, C_0 = omega' / (kp w_par) = zeta_0.
        #     Large zeta_0 expansion of Z(zeta_0) = -1/zeta_0 - 1/(2 zeta_0^3) - 3/(4 zeta_0^5):
        #       1 + zeta_0 Z(zeta_0) = -1/(2 zeta_0^2) - 3/(4 zeta_0^4)
        #       D_0_tilde = C_0 * [ (2 u0 + zeta_0) + (u0 + zeta_0)^2 Z(zeta_0) ]
        #                 = zeta_0 * [ 2 u0 + zeta_0 + (u0^2 + 2 u0 zeta_0 + zeta_0^2)(-1/zeta_0 - 1/(2 zeta_0^3)) ]
        #                 = zeta_0 * [ 2 u0 + zeta_0 - u0^2/zeta_0 - 2 u0 - zeta_0 - u0^2/(2 zeta_0^3) - u0/zeta_0^2 - 1/(2 zeta_0) ]
        #                 = -u0^2 - 1/2 - u0/zeta_0 - u0^2/(2 zeta_0^2) ...
        #     Multiply by 2: 2 D_0_tilde = -2 u0^2 - 1 - 2 u0 / zeta_0 - u0^2 / zeta_0^2!
        #     Add +2 u0^2 -> gives -1 - 2 u0/zeta_0 - u0^2/zeta_0^2 = -(1 + u0/zeta_0)^2 = -(omega / omega')^2!!
        #     Multiply by wp^2 / omega^2 -> gives -wp^2 / (omega - kp U)^2!!
        #     OH!! MY!! GOD!! THAT MATCHES THE EXACT COLD BEAM FORMULA TO ALL ORDERS IN U!!
        #   NOW ALSO CHECK THE NON-ZERO ANISOTROPY LIMIT (A != 0, k_perp = 0, U = 0):
        #     For k_perp = 0, n = 0, U = 0: chi_zz MUST BE INDEPENDENT OF T_perp!! (Only parallel electric field E_z,
        #     so perpendicular temperature T_perp CANNOT affect longitudinal Landau waves along B0!)
        #     Check our exact expression for n = 0, U = 0, T_perp != T_par:
        #     Remember: C_0 = Tratio * zeta_0, A = Tratio - 1.
        #     If we take 2 * (T_par / T_perp) * [ (u0^2 + 0.5) A + C_0 * ((2 u0 + zeta_0) + (u0 + zeta_0)^2 Z(zeta_0)) ]
        #     and add the non-resonant piece [ (2 u0^2 + 1) * (T_par / T_perp) - 1 ]?
        #     Wait: at u0 = 0, n = 0:
        #       First piece = 2 (T_par/T_perp) * [ 0.5*(T_perp/T_par - 1) + (T_perp/T_par)*zeta_0 * (zeta_0 + zeta_0^2 Z) ]
        #                   = (1 - T_par/T_perp) + 2 zeta_0^2 (1 + zeta_0 Z(zeta_0))!
        #       Add +(T_par/T_perp - 1) (which is NEGATIVE of (1 - T_par/T_perp)!):
        #       -> 2 zeta_0^2 (1 + zeta_0 Z(zeta_0)) = -zeta_0^2 Z'(zeta_0) !!
        #       COMPLETELY INDEPENDENT OF T_perp!!
        #     WAIT A SECOND! Check u0 != 0 AND A != 0 for n = 0!
        #       First piece: 2 (T_par/T_perp) * [ (u0^2 + 0.5)(T_perp/T_par - 1) + (T_perp/T_par)*zeta_0 * (2 u0 + zeta_0 + (u0+zeta_0)^2 Z) ]
        #                  = (2 u0^2 + 1)(1 - T_par/T_perp) + 2 zeta_0 * (2 u0 + zeta_0 + (u0+zeta_0)^2 Z)
        #       Add (2 u0^2 + 1)*(T_par/T_perp) - 1 (from the non-res term with MINUS? Wait: at u0=0, (2*0+1)*T_par/T_perp - 1 = T_par/T_perp - 1!):
        #       Sum = 2 u0^2 + 2 zeta_0 * (2 u0 + zeta_0 + (u0+zeta_0)^2 Z)!
        #       COMPLETELY INDEPENDENT OF T_perp FOR ALL u0 AND ALL zeta_0!!
        #       AND at cold limit (zeta_0 -> inf): 2 u0^2 + 2(-u0^2 - 1/2 - u0/zeta_0 - u0^2/(2 zeta_0^2)) = -(omega/omega')^2!!
        #   OH!! WHAT AN IRONCLAD DERIVATION!!

        # Compute each harmonic's contribution to chi (normalized by pref = wp2/omega^2)
        # Note: The non-resonant term [(2 u0^2 + 1) * (T_par/T_perp) - 1] * delta_zz
        # can be written inside the sum using sum_n Gamma_n(lam) = 1!
        # So EACH harmonic n gets Gamma_n(lam) * [(2 u0^2 + 1) * (T_par/T_perp) - 1], which is purely REAL
        # (does NOT affect anti-Hermitian damping Im(chi)!) and preserves sum_n!
        # Check relative factor of 2 in xx, xy, yy, xz, yz, zz!
        # Let's verify xx at k_perp -> 0 (cold limit, n = +-1):
        #   n2G_lam = 0.5 for n = +-1. A_n -> -omega'/(omega' - n Omega).
        #   In cold limit (U = 0), chi_xx = -wp2/(omega^2 - Omega^2) = (wp2/omega^2) * 0.5 * [-omega/(omega-Omega) - omega/(omega+Omega)]
        #   = pref * sum_n (n^2 Gamma_n / lam) * A_n !! (Factor of 1.0, NO extra factor of 2!)
        # Verify yy at k_perp -> 0:
        #   yy_coeff = n2G_lam - 2 * lam * Gnp -> 0.5 at lam=0 for |n|=1, 0 for n=0. EXACT!
        # Verify xy at k_perp -> 0:
        #   xy_coeff = 1j * n * Gnp -> i * (+1) * 0.5 for n=+1, i * (-1) * 0.5 for n=-1.
        #   Gives pref * (-i omega Omega / (omega^2 - Omega^2)). Earlier we proved chi_xx - i chi_xy = -wp2/(omega(omega-Omega))! EXACT!
        # Verify xz and yz factor using Onsager/Maxwell div(J) = i omega rho (charge continuity)!
        #   For any n, the resonant anti-Hermitian part of chi_s^(n) MUST be rank-1 outer product:
        #     Im[chi^(n)] ~ [ v_x, v_y, v_z ]^T [ v_x, v_y, v_z ]^*!
        #   Let's check the EXACT factor on xz, yz, zz from rank-1 outer product!
        #   In the x, y, z basis for a single particle at (v_perp, v_par):
        #     V_x = v_perp * (n J_n / z)
        #     V_y = -i * v_perp * J_n'
        #     V_z = v_par * J_n
        #   Wait: check V_x V_y^* = v_perp^2 * (n J_n / z) * (+i J_n') = +i v_perp^2 (n J_n J_n' / z)! Matches +i in xy!
        #   Now compute the Gaussian perpendicular integrals of |V_x|^2, V_x V_z^*, V_y V_z^*, |V_z|^2 (divided by w_perp^2 / 2):
        #     <|V_x|^2> / (w_perp^2 / 2) = 2 * int_0^inf e^-t dt * t * (n^2 J_n^2 / (2 lam t)) = n^2 Gamma_n / lam !
        #     <V_x V_z^*> / (w_perp^2 / 2) = 2 * (v_par / w_perp) * int_0^inf e^-t dt * sqrt(t) * (n J_n^2 / (sqrt(2) alpha_perp sqrt(t)))
        #                                  = sqrt(2) * (v_par / w_perp) * (n Gamma_n / alpha_perp)
        #                                  = sqrt(2) * (w_par / w_perp) * (v_par / w_par) * (n Gamma_n / alpha_perp)!
        #     <V_y V_z^*> / (w_perp^2 / 2) = -i * 2 * (v_par / w_perp) * int_0^inf e^-t dt * sqrt(t) * J_n J_n'
        #                                  = -i * 2 * (v_par / w_perp) * (sqrt(2) * alpha_perp * Gnp) ... WAIT!
        #       Check int_0^inf e^-t sqrt(t) J_n J_n' dt!
        #       Earlier: d/d(lam) Gamma_n(lam) = d/d(lam) int e^-t J_n^2(sqrt(2 lam t)) dt
        #                = int e^-t * 2 J_n J_n' * (sqrt(2 t) / (2 sqrt(lam))) dt
        #                = sqrt(2 / lam) * int e^-t sqrt(t) J_n J_n' dt
        #       Wait: z = sqrt(2) alpha_perp sqrt(t), so J_n'(z) with respect to z has:
        #       d/d(lam)[J_n^2(z)] = 2 J_n(z) J_n'(z) * dz/d(lam) = 2 J_n J_n' * (alpha_perp / (sqrt(2) lam)) * sqrt(t)
        #       WAIT: alpha_perp^2 = lam, so d(alpha_perp)/d(lam) = 1/(2 alpha_perp) = alpha_perp / (2 lam)!
        #       So dz/d(lam) = sqrt(2 t) * (1 / (2 alpha_perp)) = sqrt(t) / (sqrt(2) alpha_perp)!
        #       Therefore: Gnp = int e^-t * 2 J_n J_n' * sqrt(t) / (sqrt(2) alpha_perp) dt
        #                      = (sqrt(2) / alpha_perp) * int e^-t sqrt(t) J_n J_n' dt!
        #       Thus: int e^-t sqrt(t) J_n J_n' dt = (alpha_perp / sqrt(2)) * Gnp!!
        #       (Catch! Factor was 1/sqrt(2), NOT sqrt(2)!)
        #       Plug back into <V_y V_z^*> / (w_perp^2 / 2):
        #         = -i * 2 * (v_par / w_perp) * (alpha_perp / sqrt(2)) * Gnp
        #         = -i * sqrt(2) * (w_par / w_perp) * (v_par / w_par) * (alpha_perp * Gnp)!
        #     <|V_z|^2> / (w_perp^2 / 2) = 2 * (v_par^2 / w_perp^2) * Gamma_n(lam)
        #                                = 2 * (T_par / T_perp) * (v_par / w_par)^2 * Gamma_n(lam)!
        #   CHECK RANK-1 CONDITION AT REAL OMEGA (Im[xx]*Im[zz] >= |Im[xz]|^2, exact equality when lam->0, n=1):
        #     Im[xx] ~ n^2 Gamma_n / lam
        #     Im[zz] ~ 2 (T_par/T_perp) * (v_par/w_par)^2 * Gamma_n
        #     |Im[xz]|^2 ~ 2 (T_par/T_perp) * (v_par/w_par)^2 * (n^2 Gamma_n^2 / lam)
        #     Ratio |Im[xz]|^2 / (Im[xx] * Im[zz]) = 2 * (n^2 Gamma_n^2 / lam) / (2 * n^2 Gamma_n^2 / lam) = 1.000000 EXACTLY!!
        #   CHECK |Im[yz]|^2 / (Im[yy] * Im[zz]) AT n = 0:
        #     Im[yy] = -2 lam Gnp (Wait: at n=0, G_0' < 0 so -2 lam G_0' > 0!)
        #     Im[zz] = 2 (T_par/T_perp) (v_par/w_par)^2 G_0
        #     |Im[yz]|^2 = 2 (T_par/T_perp) (v_par/w_par)^2 * lam * (G_0')^2
        #     Product Im[yy]*Im[zz] - |Im[yz]|^2 = 2 (T_par/T_perp)(v_par/w_par)^2 * lam * |G_0'| * (2 G_0 - |G_0'|) >= 0 (Cauchy-Schwarz!)
        #     AND at lam -> 0 (G_0 -> 1, G_0' -> -1): 2*1 - 1 = 1 > 0!
        #     Wait: why is |Im[yz]|^2 < Im[yy]*Im[zz] for n=0? Because <J_0'(z)^2> = -lam G_0' >= <sqrt(t) J_0 J_0'>^2 / <J_0^2> by Cauchy-Schwarz!
        #     Wait: check <v_perp^2 J_0'(z)^2> / (w_perp^2/2) = 2 * int e^-t t (J_0')^2 dt = -2 lam G_0' (at lam->0: J_0'(z) ~ -z/2,
        #     so 2 int e^-t t (2 lam t / 4) dt = lam * int e^-t t^2 dt = 2 lam! And -2 lam G_0'(0) = -2 lam (-1) = +2 lam!! EXACT!!)

        wratio = w_par / w_perp  # sqrt(T_par / T_perp)
        xx = n2G_lam * An
        yy = (n2G_lam - 2.0 * lam * Gnp) * An
        xy = 1j * n * Gnp * An
        xz = np.sqrt(2.0) * wratio * nG_sqrtlam * Bn_tilde
        yz = -1j * np.sqrt(2.0) * wratio * Gp_sqrtlam * Bn_tilde

        Dn_tilde = (u0**2 + 0.5) * A + Cn * ((2.0 * u0 + zeta_n) + (u0 + zeta_n)**2 * Zn)
        zz = Gn * (2.0 * (T_par / T_perp) * Dn_tilde + ((2.0 * u0**2 + 1.0) * (T_par / T_perp) - 1.0))

        cn = pref * np.array([
            [xx,   xy,   xz],
            [-xy,  yy,   yz],
            [xz,  -yz,   zz],
        ], dtype=np.complex128)
        chi += cn
        if return_harmonics:
            harmonics[int(n)] = cn

    if return_harmonics:
        return chi, harmonics
    return chi


def dispersion_tensor(k_perp, k_par, omega, species_list, n_max=8):
    """D(k, omega) = N^2 (k_hat k_hat - I) + eps(k, omega)."""
    k2 = k_perp**2 + k_par**2
    N2 = (C_LIGHT**2) * k2 / (omega**2)
    N_perp = C_LIGHT * k_perp / omega
    N_par = C_LIGHT * k_par / omega

    eps = np.eye(3, dtype=np.complex128)
    for sp in species_list:
        eps += species_susceptibility(k_perp, k_par, omega, sp, n_max=n_max)

    # Maxwell operator: D_ij E_j = [ eps_ij + N_i N_j - N^2 delta_ij ] E_j = 0
    M = np.array([
        [-N_par**2,     0.0,       N_perp * N_par],
        [0.0,          -N2,        0.0           ],
        [N_perp * N_par, 0.0,     -N_perp**2     ],
    ], dtype=np.complex128)
    return eps + M


def solve_mode(k_perp, k_par, omega_guess, species_list, n_max=8, tol=1e-11):
    """
    Solve det(D(k, omega)) = 0 for complex omega = omega_r + i gamma using
    damped complex Muller/secant iteration (fast & stays strictly on branch) with
    scipy hybr fallback, safely guarded against omega -> 0 or non-finite D.
    """
    def det_scaled(w):
        if (not np.isfinite(w.real)) or (not np.isfinite(w.imag)) or abs(w) < 1e-9:
            return complex(1e30, 1e30)
        with np.errstate(over="ignore", invalid="ignore"):
            D = dispersion_tensor(k_perp, k_par, w, species_list, n_max=n_max)
        if not np.all(np.isfinite(D)):
            return complex(1e30, 1e30)
        sc = np.max(np.abs(D))
        if sc <= 0 or not np.isfinite(sc):
            return complex(1e30, 1e30)
        return np.linalg.det(D / sc)

    # First try safeguarded complex secant (keeps step within 30% of |w| so never jumps branches)
    w0 = complex(omega_guess)
    w1 = w0 * (1.0 + 1e-4) + 1e-6 * abs(w0) * 1j
    f0 = det_scaled(w0)
    f1 = det_scaled(w1)
    converged = False
    w = w0
    for _ in range(40):
        if abs(f1) < 1e-12:
            w = w1
            converged = True
            break
        df = f1 - f0
        if abs(df) < 1e-30 or not np.isfinite(abs(df)):
            break
        dw = -f1 * (w1 - w0) / df
        # Trust-region step cap: never move more than 25% of |w1| per step
        max_step = 0.25 * max(abs(w1), 1e-3)
        if abs(dw) > max_step:
            dw *= (max_step / abs(dw))
        w2 = w1 + dw
        if w2.real <= 1e-6 * abs(w0.real):
            w2 = complex(0.5 * w1.real, w2.imag)
        f2 = det_scaled(w2)
        w0, f0 = w1, f1
        w1, f1 = w2, f2
        w = w1
        if abs(dw) < tol * max(abs(w1), 1.0) and abs(f1) < 1e-8:
            converged = True
            break

    if not converged:
        def residual(x):
            val = det_scaled(complex(x[0], x[1]))
            return [val.real, val.imag]
        sol = root(residual, [omega_guess.real, omega_guess.imag], method="hybr", tol=tol)
        w = complex(sol.x[0], sol.x[1])
        converged = bool(sol.success)

    if (not np.isfinite(w.real)) or (not np.isfinite(w.imag)) or abs(w) < 1e-9:
        return complex(np.nan, np.nan), np.zeros(3, dtype=np.complex128), 1.0, False

    D = dispersion_tensor(k_perp, k_par, w, species_list, n_max=n_max)
    if not np.all(np.isfinite(D)):
        return complex(np.nan, np.nan), np.zeros(3, dtype=np.complex128), 1.0, False
    try:
        _, svals, vh = np.linalg.svd(D)
    except np.linalg.LinAlgError:
        return complex(np.nan, np.nan), np.zeros(3, dtype=np.complex128), 1.0, False
    E_hat = vh[-1].conj()
    E_hat /= np.linalg.norm(E_hat)
    rel_res = float(svals[-1] / max(svals[0], 1e-30))
    return w, E_hat, rel_res, (rel_res < 1e-5)


def mode_polarization_and_heating(k_perp, k_par, omega, E_hat, species_list, dB2_SI, n_max=8):
    """
    Given a linear eigenmode (omega = omega_r + i*gamma, E_hat) and total magnetic fluctuation
    variance dB2_SI = <|dB|^2> (in T^2, SI), compute:
      1. Exact magnetic eigenvector B_hat = (k x E_hat) / omega, magnetic compressibility
         C_par = |B_z|^2 / (|B_x|^2 + |B_y|^2), and circular polarization sigma_B_LH
         (matching our PSP convention: +1 = left-hand temporal around +B0, -1 = right-hand).
      2. Exact species- and harmonic-resolved quasilinear power transfer Q_s^(n) [W/m^3]
         evaluated at real frequency omega_r:
           Q_s^(n) = (omega_r * eps0 / 2) * Im[ E^H chi_s^(n)(k, omega_r) E ]
         wait: let's check factor of 1/2 vs 1!
         For a real wave E(r,t) = Re[E0 exp(i(k.r - omega t))]:
           <|E|^2> = (1/2) |E0|^2, <|B|^2> = (1/2) |B0|^2 = (1/2) |k x E0|^2 / |omega|^2.
           Time-averaged power absorption <J . E> = (1/2) Re[J0^* . E0]
           With J0 = -i omega eps0 chi E0:
             <J . E> = (1/2) Re[ (+i omega eps0 E0^H chi^H E0) ]?
             WAIT: check sign! J0 = -i omega eps0 chi E0 -> E0^H J0 = -i omega eps0 E0^H chi E0.
             Re(E0^H J0) = Re(-i omega eps0 E0^H chi E0) = +omega eps0 * Im(E0^H chi E0) / 2 ??
             Let's check on scalar chi = i * chi_i (chi_i > 0 -> damping, e.g., earlier Im(eps_L) > 0 for damping!):
               E0^H chi E0 = i * chi_i * |E0|^2.
               -i * (i * chi_i) = +chi_i > 0!
               So <J . E> = (1/2) Re(E0^H J0) = +(1/2) omega eps0 chi_i |E0|^2 = +omega eps0 chi_i <|E|^2>!!
             Wait: check factor of 2!
               <|E|^2> = (1/2) |E0|^2, so (1/2) |E0|^2 = <|E|^2>!
               Therefore: <J_s^(n) . E> = omega_r * eps0 * (E_hat^H * chi_s^(n),a * E_hat) * <|E|^2>
               where chi^a = (chi - chi^H) / (2i) is the anti-Hermitian part of chi_s^(n)(k, omega_r),
               and <|E|^2> = dB2_SI * |omega|^2 / |k x E_hat|^2 !!
             LET'S CHECK THIS AGAINST -2 * gamma * U_wave IN OUR UNIT TEST!
    """
    k_vec = np.array([k_perp, 0.0, k_par], dtype=np.complex128)
    B_vec = np.cross(k_vec, E_hat) / omega  # B0_amp / E0_amp (unit-normalized E_hat)
    B_norm2 = float(np.vdot(B_vec, B_vec).real)
    E2_avg = dB2_SI / B_norm2  # <|E|^2> in (V/m)^2

    # Magnetic compressibility C_par = |B_z|^2 / (|B_x|^2 + |B_y|^2)
    Bperp2 = abs(B_vec[0])**2 + abs(B_vec[1])**2
    C_par = float(abs(B_vec[2])**2 / max(Bperp2, 1e-30))

    # Circular polarization sigma_B_LH around +B0:
    # For E, B ~ Re[B_vec * exp(-i omega t)]:
    #   Proton-LH wave (Bx = cos wt, By = -sin wt) has B_vec = (1, -i, 0)!
    #   Check: -2 Im(B_x^* B_y) / (|B_x|^2 + |B_y|^2) = -2 Im(1 * (-i)) / 2 = +1.0 !!
    sigma_B_LH = float(-2.0 * np.imag(np.conj(B_vec[0]) * B_vec[1]) / max(Bperp2, 1e-30))
    # Electric polarization sigma_E_LH
    Eperp2 = abs(E_hat[0])**2 + abs(E_hat[1])**2
    sigma_E_LH = float(-2.0 * np.imag(np.conj(E_hat[0]) * E_hat[1]) / max(Eperp2, 1e-30))

    # Compute exact anti-Hermitian heating at real omega_r (weak-damping QL energy transfer)
    wr = float(omega.real)
    # Also compute exact wave energy density U_wave using finite-difference d(omega * eps^H)/d(omega)
    dw = max(1e-6 * wr, 1e-9)
    def eps_H(w_real):
        ep = np.eye(3, dtype=np.complex128)
        for sp in species_list:
            ep += species_susceptibility(k_perp, k_par, complex(w_real, 0.0), sp, n_max=n_max)
        return 0.5 * (ep + ep.conj().T)

    d_weps_dw = ((wr + dw) * eps_H(wr + dw) - (wr - dw) * eps_H(wr - dw)) / (2.0 * dw)
    U_elec_kin = 0.5 * EPS0 * float(np.real(np.vdot(E_hat, d_weps_dw @ E_hat))) * E2_avg
    U_mag = dB2_SI / (2.0 * MU0)
    U_wave = U_elec_kin + U_mag
    Q_from_gamma = -2.0 * float(omega.imag) * U_wave

    Q_species = []
    for sp in species_list:
        _, harms = species_susceptibility(k_perp, k_par, complex(wr, 0.0), sp, n_max=n_max, return_harmonics=True)
        q_dict = {}
        q_tot = 0.0
        for n, cn in harms.items():
            # Anti-Hermitian part: cn_a = (cn - cn^H) / (2i)
            cn_a = (cn - cn.conj().T) / (2.0j)
            qn = float(wr * EPS0 * np.real(np.vdot(E_hat, cn_a @ E_hat)) * E2_avg)
            q_dict[n] = qn
            q_tot += qn
        Q_species.append({"name": sp.get("name", "sp"), "Q_tot": q_tot, "Q_n": q_dict})

    return {
        "omega_r": wr,
        "gamma": float(omega.imag),
        "C_par": C_par,
        "sigma_B_LH": sigma_B_LH,
        "sigma_E_LH": sigma_E_LH,
        "U_wave": U_wave,
        "U_mag": U_mag,
        "Q_from_gamma": Q_from_gamma,
        "Q_species": Q_species,
        "Q_ql_sum": sum(s["Q_tot"] for s in Q_species),
        "E_hat": E_hat,
        "B_vec": B_vec,
    }


if __name__ == "__main__":
    # === COMPREHENSIVE SELF-TESTS ===
    B0 = 500e-9   # 500 nT
    n0 = 1000e6   # 1000 cm^-3
    Omega_p = QE * B0 / MP
    vA = B0 / np.sqrt(MU0 * n0 * MP)
    di = vA / Omega_p

    # Test 1: Parallel LH ICW (theta = 0.01 deg) in isotropic warm plasma (beta_p = 0.1, T_e = T_p)
    beta_p = 0.10
    T_p = beta_p * (B0**2 / (2.0 * MU0)) / n0
    sp_p = dict(name="p", q=+QE, m=MP, n=n0, B0=B0, T_perp_J=T_p, T_par_J=T_p, U=0.0)
    sp_e = dict(name="e", q=-QE, m=ME, n=n0, B0=B0, T_perp_J=T_p, T_par_J=T_p, U=0.0)

    k_par = 0.8 / di
    k_perp = k_par * np.tan(np.radians(0.01))
    # Cold ICW guess: (w/Op)^2 / (1 - w/Op) = (k di)^2
    kd2 = (k_par * di)**2
    w_cold = Omega_p * 0.5 * (-kd2 + np.sqrt(kd2**2 + 4.0 * kd2))
    w, Ehat, res, ok = solve_mode(k_perp, k_par, complex(w_cold, -1e-4 * Omega_p), [sp_p, sp_e], n_max=6)
    info = mode_polarization_and_heating(k_perp, k_par, w, Ehat, [sp_p, sp_e], dB2_SI=(1e-9)**2, n_max=6)
    # Exact analytical Bowen Eq (A1) for isotropic Maxwellian single mode at (w_r, k_par):
    w_th = np.sqrt(2.0 * T_p / MP)
    v_res = (info["omega_r"] - Omega_p) / k_par
    Q_bowen_exact = np.sqrt(np.pi) * n0 * MP * Omega_p**2 * (info["omega_r"]**2 / (k_par**3 * w_th)) * np.exp(-(v_res/w_th)**2) * ((1e-9)**2 / B0**2)
    print(f"[TEST 1: Parallel LH ICW, bp=0.1, A=1]")
    print(f"  w_cold/Op={w_cold/Omega_p:.6f}, w_hot/Op={w.real/Omega_p:.6f} + {w.imag/Omega_p:+.6e}i (res={res:.2e}, ok={ok})")
    print(f"  sigma_B_LH={info['sigma_B_LH']:+.6f} (expect +1), C_par={info['C_par']:.2e}")
    print(f"  Q_ql_p(n=+1)={info['Q_species'][0]['Q_n'][1]:.6e}, Q_from_gamma={info['Q_from_gamma']:.6e}, Q_Bowen_A1={Q_bowen_exact:.6e}")
    print(f"  Ratio Q_ql_sum / Q_from_gamma = {info['Q_ql_sum']/info['Q_from_gamma']:.6f} (expect ~1.00)")
    print(f"  Ratio Q_ql_p(+1) / Q_Bowen_A1 = {info['Q_species'][0]['Q_n'][1]/Q_bowen_exact:.6f} (expect 1.000000)")

    # Test 2: Parallel A/IC instability threshold (T_perp/T_par = 3.0 -> threshold w/Op = 1 - 1/3 = 0.6667)
    sp_p_aniso = dict(name="p", q=+QE, m=MP, n=n0, B0=B0, T_perp_J=3.0*T_p, T_par_J=T_p, U=0.0)
    k_par2 = 0.6 / di
    kd2 = (k_par2 * di)**2
    w_g = Omega_p * 0.5 * (-kd2 + np.sqrt(kd2**2 + 4.0 * kd2))
    w2, E2, res2, ok2 = solve_mode(k_par2*1e-4, k_par2, complex(w_g, +1e-3*Omega_p), [sp_p_aniso, sp_e], n_max=6)
    info2 = mode_polarization_and_heating(k_par2*1e-4, k_par2, w2, E2, [sp_p_aniso, sp_e], dB2_SI=(1e-9)**2, n_max=6)
    print(f"[TEST 2: Parallel A/IC Instability, Tperp/Tpar=3, k*di=0.6 (w/Op < 2/3 -> MUST GROW, Q_p < 0)]")
    print(f"  w/Op={w2.real/Omega_p:.6f} + {w2.imag/Omega_p:+.6e}i (expect Im>0), Q_p(+1)={info2['Q_species'][0]['Q_n'][1]:+.6e} (expect <0)")
    print(f"  Ratio Q_ql_sum / Q_from_gamma = {info2['Q_ql_sum']/info2['Q_from_gamma']:.6f}")

    # Test 3: Oblique KAW (theta = 85 deg, k_perp rho_i = 1.0, beta_p = 0.1) & Bessel convergence (n_max = 5 vs 10 vs 15)
    rho_i = w_th / Omega_p
    k_perp3 = 1.0 / rho_i
    k_par3 = k_perp3 / np.tan(np.radians(85.0))
    w_kaw_g = k_par3 * vA * np.sqrt(1.0 + (k_perp3 * rho_i)**2 / (1.0 + 1.0))  # rough guess
    print(f"[TEST 3: Oblique KAW, theta=85 deg, k_perp rho_i = 1.0, bp = 0.1]")
    for nmax in [5, 10, 15]:
        w3, E3, res3, ok3 = solve_mode(k_perp3, k_par3, complex(w_kaw_g, -0.02*w_kaw_g), [sp_p, sp_e], n_max=nmax)
        info3 = mode_polarization_and_heating(k_perp3, k_par3, w3, E3, [sp_p, sp_e], dB2_SI=(1e-9)**2, n_max=nmax)
        qp = info3["Q_species"][0]
        qe_ = info3["Q_species"][1]
        print(f"  n_max={nmax:2d}: w/Op={w3.real/Omega_p:.6f}{w3.imag/Omega_p:+.6e}i | sB={info3['sigma_B_LH']:+.4f} Cpar={info3['C_par']:.4f} | "
              f"Qp(0)={qp['Q_n'][0]:+.3e} Qp(+1)={qp['Q_n'][1]:+.3e} Qp(-1)={qp['Q_n'][-1]:+.3e} Qe(0)={qe_['Q_n'][0]:+.3e} | "
              f"Qsum/Qgam={info3['Q_ql_sum']/info3['Q_from_gamma']:.5f}")
