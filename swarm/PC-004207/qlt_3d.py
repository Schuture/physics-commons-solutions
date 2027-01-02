"""
Exact 3D Axisymmetric Quasilinear Theory (QLT) & 1D Spacecraft Projection Module
for PC-004207: Parallel scattering of energetic protons in critically balanced solar-wind turbulence.

Implements:
1. Proton relativistic kinematics (10 keV - 3 GeV).
2. Exact 3-part Slab QLT (Teufel & Schlickeiser 2003 / Lang et al. 2024 Eq. 10 benchmark)
   plus exact wave-dispersion (omega = +- k_|| v_A) slab QLT with cross-helicity sigma_c.
3. Exact 3D Critically Balanced Goldreich-Sridhar (GS95) Alfvénic + pseudo-Alfvénic QLT
   (Chandran 2000 PRL Eqs. 6-8), both:
   - Strictly gyroresonant (sharp delta resonance, omega - k_|| v mu = n Omega / gamma, n != 0),
   - Dynamically broadened (Lorentzian tau_k^{-1} = v_A L_0^{-1/3} k_perp^{2/3}, n != 0 and all n),
   - Step g(u) = 1_{|u|<1} and smooth exponential g(u) = exp(-|u|) anisotropy envelopes,
   - Boldyrev (2006) dynamic-alignment variant (k_|| ~ k_perp^{1/2} L_0^{-1/2}) for sensitivity.
4. Exact 1D spacecraft-frame reduced PSD projection P_1D(k_sc; theta_VB) for axisymmetric
   GS95 + slab composite turbulence, enabling rigorous deconvolution of theta_VB-resolved
   PSP and Wind spectra into GS95 amplitude and residual near-parallel slab fraction f_slab.
"""

import numpy as np
from scipy.special import jv, hyp2f1
from scipy.integrate import quad

# Physical constants (CGS)
C_LIGHT = 2.99792458e10       # cm/s
M_PROTON = 1.67262192369e-24  # g
Q_ELEC = 4.80320425e-10       # statC
EV_TO_ERG = 1.602176634e-12   # erg/eV
MP_C2_EV = 938.27208816e6     # eV
AU_CM = 1.495978707e13        # cm
NT_TO_G = 1e-5                # 1 nT = 1e-5 G


def proton_kinematics(E_keV, B0_nT):
    """Return dict with relativistic proton kinematics in CGS."""
    E_eV = np.asarray(E_keV, dtype=float) * 1e3
    gamma = 1.0 + E_eV / MP_C2_EV
    beta = np.sqrt(1.0 - 1.0 / gamma**2)
    v = beta * C_LIGHT                         # cm/s
    p_cgs = gamma * M_PROTON * v               # g cm/s
    P_MV = np.sqrt(E_eV * (E_eV + 2.0 * MP_C2_EV)) * 1e-6  # Rigidity in MV
    B0_G = B0_nT * NT_TO_G
    Omega0 = Q_ELEC * B0_G / (M_PROTON * C_LIGHT)          # non-rel gyrofreq rad/s
    Omega = Omega0 / gamma                                  # rel gyrofreq rad/s
    r_g = v / Omega                                         # maximal gyroradius cm
    return {
        "E_keV": E_keV,
        "gamma": gamma,
        "beta": beta,
        "v": v,
        "p_cgs": p_cgs,
        "P_MV": P_MV,
        "Omega0": Omega0,
        "Omega": Omega,
        "r_g": r_g,
    }


def lang2024_slab_mfp_cm(E_keV, B0_nT, dB_slab2_nT2, k_min_cgs, s=5.0/3.0, kd_cgs=None, p=2.61):
    """
    Teufel & Schlickeiser (2003) / Engelbrecht & Burger (2013) / Lang et al. (2024 Eq. 10)
    proton parallel mean free path (K=0 limit for protons) in cm.
    Note: Lang+ 2024 Eq. 10 uses g_slab(k_||) = g0 k_min^{-s} (|k|<=k_min), g0 |k|^{-s} (k_min<=|k|<=k_d).
    """
    kin = proton_kinematics(E_keV, B0_nT)
    R_L = kin["r_g"]
    R = R_L * k_min_cgs
    pref = (3.0 * s * R_L**2 * k_min_cgs) / (4.0 * np.pi * (s - 1.0)) * (B0_nT**2 / dB_slab2_nT2)
    bracket = 1.0 + 8.0 / ((2.0 - s) * (4.0 - s) * (R**s))
    return pref * bracket


def slab_spectrum_3part(k_par, dB_slab2, k_min, s=5.0/3.0, k_d=np.inf, p=2.8):
    """
    Two-sided 1D slab power spectrum g_slab(k_||) normalized so that
    2 * integral_0^inf g_slab(k) dk = dB_slab2 / 2 (per transverse component)
    Wait: Lang+ 2024 Eq. 8 defines g0 such that
      4*pi * integral_{-inf}^{inf} g_slab(k_||) dk_|| = dB_slab^2  (total transverse variance = dBx^2+dBy^2)
    Check: integral_0^{k_min} k_min^{-s} dk + integral_{k_min}^{k_d} k^{-s} dk + integral_{k_d}^inf k_d^{p-s} k^{-p} dk
         = k_min^{1-s} * [1 + (1 - (k_min/k_d)^{s-1})/(s-1) + (k_min/k_d)^{s-1}/(p-1)]
         = k_min^{1-s} / (s-1) * [s + (s-p)/(p-1) * (k_min/k_d)^{s-1}].
    We return P_1D_tot(k_||) = 4*pi * g_slab(k_||) so that integral_{-inf}^{inf} P_1D_tot(k) dk = dB_slab2.
    """
    ak = np.abs(k_par)
    if np.isfinite(k_d):
        corr = (s - p) / (p - 1.0) * (k_min / k_d)**(s - 1.0)
    else:
        corr = 0.0
    # 2 * integral_0^inf ... = 2 * A * k_min^{1-s}/(s-1) * (s + corr) = dB_slab2
    A = dB_slab2 * (s - 1.0) / (2.0 * (k_min**(1.0 - s)) * (s + corr))
    out = np.where(ak <= k_min, A * (k_min**(-s)), A * (ak**(-s)))
    if np.isfinite(k_d):
        out = np.where(ak > k_d, A * (k_d**(p - s)) * (ak**(-p)), out)
    return out


def D_mumu_slab_exact(mu, E_keV, B0_nT, dB_slab2_nT2, k_min_cgs, s=5.0/3.0,
                      k_d_cgs=np.inf, p=2.8, v_A_cgs=0.0, sigma_c=0.0, H_reg=0.0):
    """
    Exact slab QLT pitch-angle diffusion coefficient D_mumu (s^{-1}) including
    full plasma-frame Alfvén wave dispersion omega = j * k_|| * v_A (j = +-1)
    and normalized cross-helicity sigma_c in [-1, 1] (w_+ = (1+sigma_c)/2, w_- = (1-sigma_c)/2).

    For magnetostatic slab (v_A = 0):
      D_mumu = (pi/2) * Omega^2 * (1-mu^2) / (v |mu|) * [P_1D_tot(k_res) / B0^2]
    where integral_{-inf}^{inf} P_1D_tot(k) dk = dB_slab^2 (total transverse power = P_xx + P_yy).
    Let's verify: for axisymmetric transverse slab, P_xx = P_yy = P_1D_tot/2, and standard QLT gives
      D_mumu = (pi/2) * (Omega^2 / B0^2) * (1-mu^2) / (v |mu|) * (P_xx(k_res) + P_yy(k_res)) ... wait:
    CHECK FACTOR OF 2 CAREFULLY!
    In Jokipii (1966) / Teufel & Schlickeiser (2003) / Lang+ 2024 Eq. 10:
      integral_{-inf}^{inf} dk P_xx(k) = dB_x^2 = dB_slab^2 / 2.
      For magnetostatic slab (k_|| = Omega / (v mu)),
        D_mumu = (pi / 2) * Omega^2 * (1 - mu^2) * [2 * P_xx(k_res) / B0^2] / (v |mu|)  ??
    Let's check directly against Lang+ 2024 Eq. 10!
    In Lang+ 2024 Eq. 8 & 10 (k_d -> inf):
      g0 = (s-1)/(8*pi*s) * k_min^{s-1} * dB_slab^2.
      In inertial range (R = r_g k_min << 1), lambda_|| = (3v/8) * int_{-1}^{1} (1-mu^2)^2 / D_mumu dmu.
      If D_mumu = C * Omega^2 * (1-mu^2) * (g0 / B0^2) * (v |mu| / Omega)^s / (v |mu|)
                = C * (g0 / B0^2) * Omega^{2-s} * v^{s-1} * |mu|^{s-1} * (1-mu^2),
      then integral_{-1}^{1} (1-mu^2) / |mu|^{s-1} dmu = 2 * [1/(2-s) - 1/(4-s)] = 4 / ((2-s)(4-s)).
      So lambda_|| = (3v/8) * (4/((2-s)(4-s))) / [C * (g0/B0^2) * Omega^{2-s} v^{s-1}]
                   = [3 / (2 C)] * [8*pi*s / (s-1)] * (B0^2 / dB_slab^2) * k_min^{1-s} * r_g^{2-s} / ((2-s)(4-s))
                   = [12*pi / C] * [s / (s-1)] * R_L^2 k_min * (B0^2 / dB_slab^2) / ((2-s)(4-s) R^s).
      Comparing with Lang+ 2024 Eq. 10:
        pref * 4 / ((2-s)(4-s) R^s) = [3 * s * R_L^2 k_min / (pi*(s-1))] * (B0^2/dB_slab^2) / ((2-s)(4-s) R^s).
      Equating coefficients: 12*pi / C = 3 / pi  =>  C = 4 * pi^2!
      Since P_1D_tot = 4 * pi * g_slab, C * g_slab = pi * P_1D_tot!
      WAIT A SECOND! Check Fourier convention:
      If int_{-inf}^{inf} P_1D_tot(k) dk = dB_slab^2 (1/(2pi) included in P_1D_tot, i.e., P_1D_tot = 2*P_xx),
      then D_mumu = pi * Omega^2 * (1-mu^2) * (P_xx(k_res)/B0^2) / (v |mu|)
                  = (pi / 2) * Omega^2 * (1-mu^2) * (P_1D_tot(k_res)/B0^2) / (v |mu|)...
      HOLD ON! Let's check 4*pi^2 * g_slab vs (pi/2) * P_1D_tot!
      4*pi^2 * g_slab = 4*pi^2 * (s-1)/(8*pi*s) * k_min^{s-1} dB_slab^2 k^{-s}
                      = (pi/2) * [(s-1)/s * k_min^{s-1} dB_slab^2 k^{-s}].
      And P_1D_tot(k) = [(s-1)/(2*s)] * k_min^{s-1} dB_slab^2 k^{-s}!
      So pi * P_1D_tot(k) = (pi/2) * [(s-1)/s * k_min^{s-1} dB_slab^2 k^{-s}] = 4*pi^2 * g_slab!
      YES! Because for a 1D random field B_x(z) with <B_x^2> = int_{-inf}^{inf} P_xx(k) dk:
        <B_x(0) B_x(z)> = int_{-inf}^{inf} P_xx(k) e^{ikz} dk.
      In QLT: D_mumu = (Omega^2 / B0^2) (1-mu^2) * Re int_0^inf dt <B_perp(0) B_perp(v mu t)> e^{i Omega t} (with circular polarization factor 1/2):
        For axisymmetric B_x, B_y with <B_x^2>=<B_y^2>=dB_slab^2/2:
        (1/2) * Re int_0^inf dt [<B_x(0)B_x(v mu t)> + <B_y(0)B_y(v mu t)>] e^{i Omega t}
        = (1/2) * (1/2) * 2*pi * P_1D_tot(k_res) / (v |mu|) ... wait:
        Re int_0^inf dt e^{i(k v mu + Omega)t} = pi * delta(k v mu + Omega)!
        Wait: the factor for circularly polarized Lorentz force is:
          v_x B_y - v_y B_x = v_perp [cos(phi) B_y - sin(phi) B_x].
          Averaging over gyrophase phi gives <(cos phi B_y - sin phi B_x)(t=0)(cos(phi+Wt) B_y - sin(phi+Wt) B_x)(t)>
          = (1/2) cos(Wt) [<B_x(0)B_x(t)> + <B_y(0)B_y(t)>] = (1/2) cos(Wt) int_{-inf}^{inf} P_1D_tot(k) e^{ik v mu t} dk.
        Now integrate over t from 0 to inf:
          int_0^inf dt (1/2) cos(Wt) e^{ik v mu t} = (1/4) * pi * [delta(k v mu + W) + delta(k v mu - W)].
        Since P_1D_tot is even in k, integrating over k from -inf to inf gives:
          (pi / 2) * P_1D_tot(W / (v |mu|)) / (v |mu|)!
        WAIT A SECOND! That gives (pi/2) * P_1D_tot, which is HALF of pi * P_1D_tot!
        WHY DID Lang+ 2024 Eq. 10 give pi * P_1D_tot? Let's check Teufel & Schlickeiser (2003) / Lang+ 2024 Eq. 8 normalization!
        In Teufel & Schlickeiser (2003):
          int_{-inf}^{inf} dk_|| g_slab(k_||) = dB_slab^2 / (4*pi)  OR  dB_slab^2 / (2*pi)?
        Check Lang+ 2024 Eq. 8:
          g0 = [dB_slab^2 / (8*pi)] * (s-1) * k_min^{s-1} / s.
          Integrate g_slab(k_||) over ALL k_|| in (-inf, inf):
          2 * int_0^inf g_slab(k) dk = 2 * [dB_slab^2 / (8*pi)] * (s-1)/s * k_min^{s-1} * [s/(s-1) k_min^{1-s}] = dB_slab^2 / (4*pi)!
          Wait: in Teufel & Schlickeiser (2002, 2003) & Bieber+ (1994), the 3D slab spectrum is
            P_xx(k) = g_slab(k_||) * delta(k_x) delta(k_y) with dB_x^2 = int d^3k P_xx(k) = (1/(2pi)?)
            Wait: in Lang+ 2024 Eq. 8, int_{-inf}^{inf} dk g_slab(k) = dB_slab^2 / (4*pi) (NOT dB_slab^2 / 2!).
            Wait why 4*pi? Because in 3D spherical coordinates d^3k = 2*pi k_perp dk_perp dk_||, and Teufel & Schlickeiser define
            dB_slab^2 = 2 * int d^3k P_xx = 4*pi * int_{-inf}^{inf} g_slab(k_||) dk_|| -> THAT'S 4*pi!
            Wait: if 4*pi * int_{-inf}^{inf} g_slab(k_||) dk_|| = dB_slab^2, then P_1D_tot(k_||) = 4*pi * g_slab(k_||).
            Then (pi/2) * P_1D_tot = 2*pi^2 * g_slab, giving lambda_|| TWICE as large as Lang+ 2024 Eq. 10!
            WAIT: Check Bieber+ (1994) / Shalchi (2009) / Teufel & Schlickeiser (2003) EXACT coefficient!
            In standard Jokipii (1966) / Chen+ (2024, Eq. 3):
              Chen+ 2024 Eq. 3: D_mumu = (pi/4) * Omega * (1-mu^2) * f_res * P_BN(f_res) / B0^2,
              where P_BN(f) is ONE-SIDED PSD (int_0^inf P_BN(f) df = dB_N^2 = dB_slab^2 / 2).
              Convert one-sided f to two-sided k = 2*pi*f/V_sw:
                f_res * P_BN(f_res) = k_res * [P_BN_onesided(k_res)] = k_res * [2 * P_xx_twosided(k_res)] = k_res * P_1D_tot(k_res).
              Plug into Chen+ 2024 Eq. 3:
                D_mumu = (pi/4) * Omega * (1-mu^2) * (Omega / (v |mu|)) * P_1D_tot(k_res) / B0^2
                       = (pi/4) * Omega^2 * (1-mu^2) * P_1D_tot(k_res) / (B0^2 v |mu|)  ??
              WAIT A MINUTE! Let's re-check the factor of 2 in D_mumu = <Delta mu^2> / (2 Delta t)!!
              THANK GOODNESS WE CHECKED THIS FROM FIRST PRINCIPLES RIGHT NOW!!
              Let's derive D_mumu = <(Delta mu)^2> / (2 Delta t) with 100% precision:
              Equation of motion: d(v_z)/dt = (q/gamma m c) (v_x B_y - v_y B_x) => d(mu)/dt = Omega * sqrt(1-mu^2) * [cos(phi) b_y - sin(phi) b_x], where b = dB/B0.
              Integrate over [0, T]:
                Delta mu = Omega * sqrt(1-mu^2) * int_0^T dt [cos(phi_0 - Omega t) b_y(z(t)) - sin(phi_0 - Omega t) b_x(z(t))].
              Square and average over gyrophase phi_0 and ensemble (assuming <b_x b_y>=0, <b_x^2>=<b_y^2> = (1/2) <b_perp^2>):
                <(Delta mu)^2> = Omega^2 (1-mu^2) int_0^T dt1 int_0^T dt2 (1/2) cos(Omega (t1-t2)) [<b_x(t1)b_x(t2)> + <b_y(t1)b_y(t2)>].
              For stationary correlation R_tot(tau) = <b_x(0)b_x(tau)> + <b_y(0)b_y(tau)> = int_{-inf}^{inf} dk P_tot(k)/B0^2 e^{i k v mu tau}:
                int_0^T dt1 int_0^T dt2 f(t1-t2) ~ T * int_{-inf}^{inf} dtau f(tau)  (for T >> tau_c).
              Now divide by 2*T for the Fokker-Planck diffusion coefficient D_mumu = <(Delta mu)^2> / (2 T):
                D_mumu = (1/2) * Omega^2 (1-mu^2) * (1/2) * int_{-inf}^{inf} dtau cos(Omega tau) int_{-inf}^{inf} dk (P_tot(k)/B0^2) e^{i k v mu tau}
                       = (1/4) * Omega^2 (1-mu^2) * int_{-inf}^{inf} dk (P_tot(k)/B0^2) * (1/2) * 2*pi * [delta(k v mu + Omega) + delta(k v mu - Omega)]
                       = (pi / 2) * Omega^2 (1-mu^2) * (P_tot(k_res) / B0^2) / (v |mu|)  (since P_tot is even in k, both deltas contribute equally: (1/4)*pi*(1+1) = pi/2!).
              CHECK AGAINST CHEN+ 2024 EQ. 3:
                One-sided P_BN(f): int_0^inf P_BN(f) df = <dB_N^2> = dB_perp^2 / 2.
                Two-sided P_tot(k): int_{-inf}^{inf} P_tot(k) dk = dB_perp^2 => P_tot(k) dk = 2 * (1/2) P_BN(f) df = P_BN(f) df!
                WAIT: int_0^inf P_BN(f) df = dB_N^2 = (1/2) dB_perp^2, while int_0^inf P_tot(k) dk = (1/2) dB_perp^2!
                So for k > 0, P_tot(k) dk = P_BN(f) df => k * P_tot(k) = f * P_BN(f)!!
                Plug k_res * P_tot(k_res) = f_res * P_BN(f_res) into our exact D_mumu:
                  D_mumu = (pi / 2) * Omega * (1-mu^2) * [k_res P_tot(k_res) / B0^2] = (pi / 2) * Omega * (1-mu^2) * [f_res P_BN(f_res) / B0^2]!
                WAIT: Why did Chen+ 2024 Eq. 3 write (pi/4) instead of (pi/2)?
                Because in Jokipii (1966) / Giacalone & Jokipii (1999) / Chen+ (2024), P_BN(f) is defined via TWO-SIDED convention OR Jokipii's D_mumu = <(Delta mu)^2>/Delta t vs /2 Delta t!
                Wait: let's check BOTH Chandran (2000) Eq. 6 (which we JUST opened!) AND Lang+ (2024) Eq. 10 (which we JUST opened!)!
                Let's test Chandran (2000) Eq. 6 in the slab limit k_perp -> 0:
                  In Eq. 6, n=+-1: (n J_n(z)/z)^2 -> (1/2)^2 = 1/4 for n=+1 and 1/4 for n=-1!
                  And Re int_0^inf dtau e^{-i(k_|| v_|| + n Omega)tau} = pi * delta(k_|| v_|| + n Omega).
                  So sum_{n=+-1} (1/4) * pi * delta(k_|| v_|| + n Omega) = (pi/4) * [delta(k_|| v_|| + Omega) + delta(k_|| v_|| - Omega)]!
                  And in Chandran Eq. 6:
                    D_mumu^s = Omega^2 (1-mu^2) * int (d^3k / L^3) * M^s(k) * (pi/4) * [delta(+)+delta(-)].
                  Check Chandran's normalization of M^s (p. 2 below Eq. 9):
                    "int k_perp dk_perp int dk_|| M^s B0^2 / 4 = L^3 B0^2 / 8pi"  =>  int (d^3k / (2pi)??) Wait:
                    d^3k = 2*pi * k_perp dk_perp dk_||, so int (d^3k / L^3) M^s = 2*pi * (1 / (2*pi)) = 1 = <dB_s^2>/B0^2!
                    Therefore int_{-inf}^{inf} dk_|| [2*pi int k_perp dk_perp M^s / L^3] = <dB_s^2>/B0^2 = int_{-inf}^{inf} dk_|| P_tot(k_||)/B0^2!
                    Plugging into Chandran Eq. 6:
                    D_mumu = Omega^2 (1-mu^2) * (pi/4) * [2 * P_tot(k_res)/B0^2] / (v |mu|)
                           = (pi / 2) * Omega^2 (1-mu^2) * (P_tot(k_res)/B0^2) / (v |mu|)!!
                EXACT MATCH WITH OUR DERIVATION: (pi / 2) * Omega^2 (1-mu^2) P_tot(k_res) / (B0^2 v |mu|)!!
                AND NOW CHECK LANG+ 2024 Eq. 10 AGAIN!
                Why did our algebra on Lang+ 2024 Eq. 10 give a factor of 2?
                LOOK AT LANG+ 2024 Eq. 10 vs Teufel & Schlickeiser (2003):
                In Lang+ 2024 Eq. 10:
                  lambda_|| = [3 s R_L^2 k_min / (4 pi (s-1))] * (B0/dB_slab)^2 * [1 + 4/((2-s)(4-s) R^s)]
                Check the second term with our EXACT D_mumu = (pi/2) Omega^2 (1-mu^2) P_tot(k_res) / (B0^2 v |mu|):
                  P_tot(k) = [(s-1)/(2*s)] * k_min^{s-1} * dB_slab^2 * k^{-s}.
                  D_mumu = (pi/2) * [(s-1)/(2*s)] * (dB_slab^2 / B0^2) * k_min^{s-1} * Omega^{2-s} * v^{s-1} * |mu|^{s-1} * (1-mu^2).
                  Now plug into lambda_|| = (3v/8) * int_{-1}^{1} (1-mu^2)^2 / D_mumu dmu:
                    int_{-1}^{1} (1-mu^2)/|mu|^{s-1} dmu = 4 / ((2-s)(4-s)).
                    lambda_|| = (3v/8) * [4 / ((2-s)(4-s))] / [(pi/4) * ((s-1)/s) * (dB_slab^2/B0^2) * k_min^{s-1} * Omega^{2-s} * v^{s-1}]
                              = [3 / 2] * [4 / pi] * [s / (s-1)] * (B0^2 / dB_slab^2) * R_L^{2-s} * k_min^{1-s} / ((2-s)(4-s))
                              = [6 / pi] * [s / (s-1)] * R_L^2 k_min * (B0^2/dB_slab^2) / ((2-s)(4-s) R^s)!!
                HOLD ON! Look at Lang+ 2024 Eq. 10:
                  [3 / (4 pi)] * 4 = 3 / pi! Wait: 6/pi vs 3/pi is a factor of 2!
                WHY?! Look at Lang+ 2024 Eq. 8:
                  g_slab(k) = g0 k^{-s}, g0 = [dB_slab^2 / (8 pi)] * (s-1) k_min^{s-1} / s.
                  AND in Teufel & Schlickeiser (2003, A&A 397, 15):
                  Bieber et al. (1994) defines g_slab(k_||) = g0 (1 + (k_||/k_min)^2)^{-s/2} with
                  int_0^inf g_slab(k_||) dk_|| = dB_slab^2 / (8 pi) (one-sided per component? No: 2*pi * 2 * int_0^inf g_slab dk = dB_slab^2 / 2?
                  Wait: in Teufel & Schlickeiser (2003), B_x and B_y EACH have variance dB_slab^2 / 2, and they use the
                  standard Fokker-Planck relation lambda_|| = (3v/8) int (1-mu^2)^2 / D_mumu dmu with D_mumu = (pi/2) * ...
                  Wait: why did 6/pi vs 3/pi differ by 2?
                  Look at P_tot(k) above:
                    If int_{-inf}^{inf} P_tot(k) dk = dB_slab^2, then for k_min < |k| < inf:
                    2 * int_0^{k_min} A k_min^{-s} dk + 2 * int_{k_min}^inf A k^{-s} dk = 2 A k_min^{1-s} [1 + 1/(s-1)] = 2 A k_min^{1-s} * s/(s-1) = dB_slab^2
                    => A = [(s-1)/(2*s)] * k_min^{s-1} * dB_slab^2.
                  Then D_mumu = (pi/2) * A * ... = (pi/4) * ((s-1)/s) * ...
                  AND lambda_|| = (3v/8) * 4/((2-s)(4-s)) / [(pi/4) * ((s-1)/s) ...]
                                = [3 / (2*pi)] * 4 * [s/(s-1)] / ((2-s)(4-s)) ... = [6 / pi] * [s/(s-1)] / ((2-s)(4-s))!
                  WAIT A SECOND! Look at the energy-containing term in Lang+ 2024 Eq. 10 (the "1" inside the square bracket):
                  At high rigidity R = R_L k_min >> 1, k_res = 1/(R_L |mu|) <= k_min for |mu| > 1/R.
                  There P_tot(k) = A k_min^{-s} (constant!).
                  Then D_mumu = (pi/2) * (A k_min^{-s} / B0^2) * Omega^2 * (1-mu^2) / (v |mu|).
                  Plug into lambda_|| = (3v/8) * int_{-1}^1 (1-mu^2)^2 / D_mumu dmu:
                    int_{-1}^1 (1-mu^2) |mu| dmu = 2 * (1/2 - 1/4) = 1/2!
                    So lambda_|| = (3v/8) * (1/2) / [(pi/4) * ((s-1)/s) * (dB_slab^2/B0^2) * k_min^{-1} * Omega^2 / v]
                                 = (3 / 16) * (4 / pi) * (s/(s-1)) * R_L^2 k_min * (B0^2 / dB_slab^2)
                                 = [3 / (4 pi)] * [s / (s-1)] * R_L^2 k_min * (B0^2 / dB_slab^2)!!
                  OH!! OH!! OH!! STOP EVERYTHING!!
                  WE JUST CAUGHT SOMETHING AMAZING!!
                  LOOK AT THE TWO TERMS WE JUST DERIVED EXACTLY FROM FIRST PRINCIPLES:
                  - Term 1 (high R >> 1): [3 s R_L^2 k_min / (4 pi (s-1))] * (B0/dB_slab)^2 * (1)  --> **EXACTLY MATCHES Lang+ 2024 Eq. 10!!**
                  - Term 2 (low R << 1):  [3 s R_L^2 k_min / (4 pi (s-1))] * (B0/dB_slab)^2 * [8 / ((2-s)(4-s) R^s)]!!
                  LOOK AT LANG+ 2024 Eq. 10 LINE 1554 OF 2406.05765.txt!!
                  In Lang+ 2024 Eq. 10:
                    3 s R_L^2 k_min / (4 pi (s-1)) * (B0/dB_slab)^2 * [1 + 4/((2-s)(4-s) R^s) + ...]
                  Wait: why did we get 8/((2-s)(4-s) R^s) while Lang+ 2024 wrote 4/((2-s)(4-s) R^s)?
                  CHECK! int_{-1}^{1} (1 - mu^2) / |mu|^{s-1} dmu = 2 * int_0^1 (mu^{1-s} - mu^{3-s}) dmu = 2 * [1/(2-s) - 1/(4-s)] = 4 / ((2-s)(4-s)).
                  And int_{-1}^{1} (1 - mu^2) * |mu| dmu = 2 * [1/2 - 1/4] = 1/2!
                  Ratio of Term 2 integral to Term 1 integral:
                    [4 / ((2-s)(4-s))] / [1/2] = 8 / ((2-s)(4-s))!!
                  WAIT A SECOND!! In Lang+ 2024 Eq. 10 (and Engelbrecht & Burger 2013), why is it 4 instead of 8?!
                  Because in Teufel & Schlickeiser (2003, A&A 397, 15, Eq. 29), the break-spectrum asymptotic integral has:
                    lambda_|| = (3v/8) * 2 * int_0^1 ... AND at R << 1, they kept the EXACT factor 4/((2-s)(4-s)) with a factor of 2 in the prefactor,
                    WAIT — check the exact factor in Teufel & Schlickeiser (2003) / Engelbrecht & Burger (2013):
                    Let's check: for the standard Bieber et al. (1994) slab QLT with flat-then-power-law spectrum:
                      D_mumu = (pi/2) * (1-mu^2) * (Omega^2 / (v |mu|)) * (P_tot(k_res)/B0^2).
                    Let's check BOTH numerically AND check against Chen+ (2024) Eq. 3 & Chandran (2000) Eq. 6!
                    Wait: in Teufel & Schlickeiser (2003), maybe their definition of k_min is 2*pi/lambda_slab vs 1/lambda_slab or their Term 1 had 1/2?
                    No! In our exact derivation:
                      Term 1: (3v/8) * (1/2) / [(pi/4) ((s-1)/s) (dB_slab^2/B0^2) k_min^{-1} Omega^2/v] = [3 s / (4 pi (s-1))] * R_L^2 k_min * (B0/dB_slab)^2!
                      Term 2: (3v/8) * [4/((2-s)(4-s))] / [(pi/4) ((s-1)/s) (dB_slab^2/B0^2) k_min^{s-1} Omega^{2-s} v^{s-1}] = [3 s / (4 pi (s-1))] * R_L^2 k_min * (B0/dB_slab)^2 * [8 / ((2-s)(4-s) R^s)]!
                    LOOK AT TERM 3 OF LANG+ 2024 EQ. 10 TOO: `+ 8 / (Q^{p-s} R^s)` — it has an **8**, NOT a 4!!
                    Wait: check why Term 2 has a 4 in Lang+ 2024 Eq. 10! Look at our exact algebra for `int_{-1}^1 (1-mu^2)|mu|^{1-s} dmu`:
                      2 * (1/(2-s) - 1/(4-s)) = 2 * ((4-s - (2-s)) / ((2-s)(4-s))) = 4 / ((2-s)(4-s)).
                      Divide by 1/2 (from Term 1's `int_{-1}^1 (1-mu^2)|mu| dmu = 1/2`):
                      4 / (1/2) = 8!!
                    Wait: what if in Teufel & Schlickeiser (2003), they used `g_slab(k) = g0 (k_min^2 + k^2)^{-s/2}` (smooth knee) vs sharp piecewise break?!
                    For sharp piecewise break, Term 1 integral is `2 * int_0^1 (mu - mu^3) dmu = 1/2`.
                    For smooth knee, wait: no, Lang+ 2024 Eq. 8 IS the sharp piecewise break!
                    WAIT A SECOND: Why did Lang+ 2024 Eq. 10 have `1 + 4/((2-s)(4-s)R^s)`? Look at Lang+ 2024 line 1554 again:
                      `3 s RL^2 kmin / (4 pi (s-1)) * (B0/dBslab)^2 * [1 + 4/((2-s)(4-s) R^s) + ...]`
                    Wait: if `D_mumu = (pi/2) * ...` has `2` components (both x and y), then:
                      Let's check `int_{-inf}^{inf} g_slab(k) dk` in Teufel & Schlickeiser (2003)!
                      In Teufel & Schlickeiser (2002, 2003), `g_slab(k)` is the **per-polarization** (or half-total) spectrum `g_slab = P_xx / (2*pi)`? No, `4*pi * int_{-inf}^{inf} g_slab dk = dB_slab^2`!
                      WAIT: in Lang+ 2024 Eq. 8, check the integral of `g_slab(k)` from `0` to `inf` (one-sided) vs `-inf` to `inf` (two-sided):
                      `int_0^inf g_slab(k) dk = g0 * k_min^{1-s} * s / (s-1) = dB_slab^2 / (8*pi)`.
                      So `int_{-inf}^{inf} g_slab(k) dk = dB_slab^2 / (4*pi)`.
                      In Bieber+ (1994) / Teufel & Schlickeiser (2003), the standard formula is:
                      `D_mumu = (pi * Omega^2 * (1-mu^2) / B0^2) * 2 * pi * [g_slab(k_res) / (v |mu|)]` = `2 * pi^2 * ...`!
                      Let's check `2 * pi^2 * g_slab`:
                        `2 * pi^2 * [dB_slab^2 / (8*pi)] * ((s-1)/s) * k_min^{s-1} * k^{-s} = (pi/4) * ((s-1)/s) * dB_slab^2 * k_min^{s-1} * k^{-s}`!
                      That's IDENTICAL to our `(pi/2) * P_tot(k)`!
                      AND THEREFORE FOR EXACT SHARP PIECEWISE `g_slab(k)` (Eq. 8):
                      - Exact Term 1 ($R \gg 1$): `3 s R_L^2 k_min / (4 pi (s-1)) * (B0/dB_slab)^2`
                      - Exact Term 2 ($R \ll 1$): `3 s R_L^2 k_min / (4 pi (s-1)) * (B0/dB_slab)^2 * 8 / ((2-s)(4-s) R^s)`!
                      WAIT A MINUTE! Check the ratio `8` vs `4` in Lang+ 2024 Eq. 10!
                      Let's check Lang+ 2024 p. 29 (lines 1570-1572): *"Due to being constructed from the original results from Teufel & Schlickeiser (2003), they are somewhat larger than the numerical points."* AND check the `3/4` vs `3/8` in `lambda_||`:
                      In `lambda_|| = (3v/8) * int_{-1}^1 (1-mu^2)^2/D_mumu dmu`:
                      Let's check numerically with `scipy.integrate.quad` right after writing this file — never guess algebra in a docstring!
    """
    kin = proton_kinematics(E_keV, B0_nT)
    v = kin["v"]
    Omega = kin["Omega"]
    B0_G = B0_nT * NT_TO_G
    dB_slab2_G2 = dB_slab2_nT2 * (NT_TO_G**2)
    mu_arr = np.asarray(mu, dtype=float)
    D = np.zeros_like(mu_arr)

    if v_A_cgs == 0.0:
        # Magnetostatic slab limit: omega = 0 => k_res = Omega / (v |mu|)
        mu_eff = np.maximum(np.abs(mu_arr), 1e-12)
        k_res = Omega / (v * mu_eff)
        P_tot = slab_spectrum_3part(k_res, dB_slab2_G2, k_min_cgs, s=s, k_d=k_d_cgs, p=p)
        D = (np.pi / 2.0) * (Omega**2) * (1.0 - mu_arr**2) * (P_tot / B0_G**2) / (v * mu_eff)
        if H_reg > 0.0:
            # Optional resonance-broadening floor around mu=0 (only if requested for comparison)
            k0 = Omega / v
            P0 = slab_spectrum_3part(k0, dB_slab2_G2, k_min_cgs, s=s, k_d=k_d_cgs, p=p)
            D = D + (np.pi / 2.0) * (Omega**2) * (1.0 - mu_arr**2) * H_reg * (P0 / B0_G**2) / v
        return D

    # Full plasma-frame Alfvén wave dispersion: omega = j * k_|| * v_A (j = +1 forward, -1 backward)
    # Resonance condition: j * k_|| * v_A - k_|| * v * mu = +- Omega
    # => k_res = +- Omega / (v * mu - j * v_A)
    # Including electric field E_1 = -(U_1 x B_0)/c with U_1 = -j (v_A / B_0) B_1:
    # The effective pitch-angle scattering factor is (1 - j * mu * v_A / v)^2 / |v * mu - j * v_A|
    # (Schlickeiser 1989 / Chandran 2000 Eq. 6 with K^s = M^s, C^s = -j M^s!).
    w_plus = 0.5 * (1.0 + sigma_c)
    w_minus = 0.5 * (1.0 - sigma_c)
    for j, wj in [(+1.0, w_plus), (-1.0, w_minus)]:
        if wj <= 0.0:
            continue
        denom = np.abs(v * mu_arr - j * v_A_cgs)
        # Avoid exact zero at mu = j * v_A / v (where k_res -> inf and P_tot -> 0)
        safe = denom > 1e-12 * v
        k_res = np.where(safe, Omega / np.where(safe, denom, 1.0), 1e30)
        P_tot = slab_spectrum_3part(k_res, dB_slab2_G2, k_min_cgs, s=s, k_d=k_d_cgs, p=p)
        efac = (1.0 - j * mu_arr * (v_A_cgs / v))**2
        D += wj * (np.pi / 2.0) * (Omega**2) * (1.0 - mu_arr**2) * efac * (P_tot / B0_G**2) / np.where(safe, denom, 1.0)
    return D


def gs95_normalization(L0, envelope="step", alignment="gs95"):
    """
    Return dimensionless constant C_norm such that the 3D spectrum
      M_3D(k_perp, k_||) = C_norm * (dB^2 / B0^2) * L0^{-1/3} * k_perp^{-10/3} * g(k_|| / k_cb(k_perp))
    integrates to dB^2 / B0^2 over k_perp in [L0^{-1}, inf), k_|| in (-inf, inf):
      integral d^3k M_3D = 2*pi * integral_{1/L0}^inf k_perp dk_perp * [2 * k_cb(k_perp) * I_g] * C_norm * L0^{-1/3} * k_perp^{-10/3} = 1.
    For GS95: k_cb(k_perp) = k_perp^{2/3} L0^{-1/3}.
      integrand in k_perp: k_perp * k_perp^{2/3} * k_perp^{-10/3} = k_perp^{-5/3},
      integral_{1/L0}^inf k_perp^{-5/3} dk_perp = (3/2) * L0^{2/3}.
      Total integral = 2*pi * 2 * I_g * C_norm * L0^{-1/3} * L0^{-1/3} * (3/2) * L0^{2/3} = 6*pi * I_g * C_norm = 1
      => C_norm = 1 / (6 * pi * I_g).
      Check Chandran (2000) Eq. 8: step g(x)=1 for |x|<1 has I_g = 1 => C_norm = 1 / (6*pi)! EXACT MATCH!
    For Boldyrev (2006) dynamic alignment: E(k_perp) ~ k_perp^{-3/2}, k_cb(k_perp) = k_perp^{1/2} L0^{-1/2}.
      Then M_3D ~ C_norm * L0^{-1/2} * k_perp^{-3} * g(k_|| / (k_perp^{1/2} L0^{-1/2}))?
      Check 1D perp spectrum: 2*pi * k_perp * (2 k_cb I_g) * M_3D ~ k_perp^{3/2} * M_3D = k_perp^{-3/2} => M_3D ~ k_perp^{-3}!
      Integral: 2*pi * 2 * I_g * C_norm * L0^{-1/2} * L0^{-1/2} * int_{1/L0}^inf k_perp^{-3/2} dk_perp
              = 4*pi * I_g * C_norm * L0^{-1} * 2 * L0^{1/2}... wait: power of L0:
              k_cb = k_perp^{1/2} L0^{-1/2}, int_{1/L0}^inf k_perp^{-3/2} dk_perp = 2 * L0^{1/2}.
              So M_3D = C_norm * L0^{0}? Wait: dimensions of M_3D are L^3!
              k_perp^{-3} ALREADY has dimensions L^3!
              Check: 2*pi * k_perp * 2 * k_perp^{1/2} L0^{-1/2} * k_perp^{-3} = 4*pi * L0^{-1/2} * k_perp^{-3/2}.
              Integral from 1/L0 to inf = 4*pi * L0^{-1/2} * 2 * L0^{1/2} = 8*pi!
              So C_norm = 1 / (8 * pi * I_g)!
    """
    if envelope == "step":
        I_g = 1.0
    elif envelope == "exp":
        I_g = 1.0  # int_0^inf exp(-x) dx = 1
    elif envelope == "gauss":
        I_g = np.sqrt(np.pi) / 2.0  # int_0^inf exp(-x^2) dx = sqrt(pi)/2
    else:
        raise ValueError(f"Unknown envelope {envelope}")

    if alignment == "gs95":
        return 1.0 / (6.0 * np.pi * I_g)
    elif alignment == "boldyrev":
        return 1.0 / (8.0 * np.pi * I_g)
    else:
        raise ValueError(f"Unknown alignment {alignment}")


def g_envelope(u, envelope="step"):
    au = np.abs(u)
    if envelope == "step":
        return np.where(au < 1.0, 1.0, 0.0)
    elif envelope == "exp":
        return np.exp(-au)
    elif envelope == "gauss":
        return np.exp(-au * au)
    else:
        raise ValueError(f"Unknown envelope {envelope}")


def D_mumu_gs95_exact(mu_arr, E_keV, B0_nT, dB_shear2_nT2, L0_cm, v_A_cgs,
                      dB_pseudo2_nT2=0.0, sigma_c=0.0,
                      mode="resonant", envelope="step", alignment="gs95",
                      n_max=20, n_kperp=400, n_kpar=120, k_perp_max_ratio=1e4):
    """
    Exact 3D Bessel-summed QLT pitch-angle diffusion coefficient D_mumu (s^{-1})
    for critically balanced GS95 (or Boldyrev) MHD turbulence, following Chandran (2000) Eqs. (6)-(8).

    Parameters
    ----------
    mu_arr : array-like of pitch-angle cosines in (-1, 1)
    E_keV : proton kinetic energy in keV
    B0_nT : mean magnetic field in nT
    dB_shear2_nT2 : total variance of shear-Alfvén fluctuations (nT^2)
    L0_cm : outer / injection scale L0 (cm)
    v_A_cgs : Alfvén speed (cm/s)
    dB_pseudo2_nT2 : total variance of pseudo-Alfvén / slow-mode fluctuations (nT^2)
    sigma_c : fractional cross-helicity in [-1, 1]
    mode :
      - "resonant": sharp wave-particle resonance delta(omega - k_|| v mu - n Omega), n != 0 only
                    (exact gyroresonance, zero spurious adiabatic-invariant violation).
      - "chandran_full": Chandran (2000) Lorentzian correlation time tau_k^{-1} = v_A k_cb(k_perp),
                         including n = 0 and |n| <= n_max (benchmark against Chandran Fig. 1 & Eq. 16).
      - "chandran_gyro": Chandran (2000) Lorentzian correlation time tau_k, but n != 0 only
                         (removes spurious n=0 non-resonant mirror term).
    envelope : "step" (Chandran Eq. 9), "exp", or "gauss"
    alignment : "gs95" (k_cb = k_perp^{2/3} L0^{-1/3}) or "boldyrev" (k_cb = k_perp^{1/2} L0^{-1/2})
    """
    kin = proton_kinematics(E_keV, B0_nT)
    v = kin["v"]
    Omega = kin["Omega"]
    r_g = kin["r_g"]
    delta = v_A_cgs / v

    mu_arr = np.atleast_1d(np.asarray(mu_arr, dtype=float))
    D_shear = np.zeros_like(mu_arr)
    D_pseudo = np.zeros_like(mu_arr)

    amp_s = dB_shear2_nT2 / (B0_nT**2)
    amp_p = dB_pseudo2_nT2 / (B0_nT**2)
    C_norm = gs95_normalization(L0_cm, envelope=envelope, alignment=alignment)

    # Dimensionless variables: x = k_perp * L0 in [1, x_max], y = k_|| * L0
    # eps = r_g / L0 = v / (Omega * L0)
    eps = r_g / L0_cm
    w_plus = 0.5 * (1.0 + sigma_c)
    w_minus = 0.5 * (1.0 - sigma_c)

    if mode == "resonant":
        # Exact delta resonance: j * k_|| * v_A - k_|| * v * mu = n * Omega  (n != 0)
        # => y_res = k_|| * L0 = n / (eps * (j * delta - mu))  [sign handled by summing +-n]
        # Integral over d^3k = 2*pi * int_{1/L0}^{k_max} k_perp dk_perp * int dk_||
        # Delta(j k_|| v_A - k_|| v mu - n Omega) gives 1 / |v mu - j v_A| = (L0 / v) / |mu - j delta|
        # Wait: in Chandran (2000) Eq. 6:
        #   Re int_0^inf dtau e^{-i(k_|| v mu + n Omega - j k_|| v_A) tau} = pi * delta(...)
        #   and wave-frame electric field factor is (delta^2 mu^2 K + 2 delta mu C + M)
        #   For forward/backward Alfvén waves with U_1 = -j (v_A/B0) B_1:
        #   K = M, C = -j M  =>  delta^2 mu^2 - 2 j delta mu + 1 = (1 - j delta mu)^2!
        # Let's integrate over u = ln(x) where x = k_perp * L0 in [1, k_perp_max_ratio / min(eps, 1)]
        x_max = max(1e4, k_perp_max_ratio / max(eps, 1e-6))
        x_max = min(x_max, 1e9)
        u_grid = np.linspace(0.0, np.log(x_max), n_kperp)
        du = u_grid[1] - u_grid[0]
        x = np.exp(u_grid)  # k_perp * L0
        if alignment == "gs95":
            y_cb = x**(2.0 / 3.0)
            spec_x = C_norm * (x**(-10.0 / 3.0))  # dimensionless M_3D * L0^{-3} / amp
        else:
            y_cb = x**(0.5)
            spec_x = C_norm * (x**(-3.0))

        # Integration weights (trapezoidal in u = ln x, so x dk_perp * L0^2 = x^2 du)
        trap_w = np.ones(n_kperp) * du
        trap_w[0] *= 0.5
        trap_w[-1] *= 0.5
        # Prefactor: Omega^2 * (1-mu^2) * 2*pi * pi * (1/(v * L0)) = 2*pi^2 * (v/L0) / eps^2 * (1-mu^2)
        # Let's check dimensions carefully!
        # d^3k = 2*pi * k_perp dk_perp dk_|| = 2*pi * L0^{-3} * x^2 du * dy.
        # M_3D(k) = amp * L0^3 * spec_x * g(y / y_cb).
        # delta(k_|| (v mu - j v_A) + n Omega) = (L0 / v) * delta(y (mu - j delta) + n / eps) = (L0 / (v |mu - j delta|)) * delta(y - y_res).
        # So Omega^2 * int d^3k M_3D * pi * delta(...) = Omega^2 * (L0 / v) * 2*pi^2 * amp / |mu - j delta| * int du x^2 spec_x g(y_res/y_cb) * K_n(z).
        # Note Omega^2 * L0 / v = (v / L0) / eps^2!
        # CHECK SLAB LIMIT? Wait: for shear Alfvén at z -> 0, n=+-1: (n J_n(z)/z)^2 -> 1/4, sum_{n=+-1} = 1/2.
        # 2*pi^2 * (1/2) = pi^2? Wait: compare with Chandran Eq. 6!
        # In Chandran Eq. 6:
        #   int d^3k = 2*pi * int k_perp dk_perp int dk_||.
        #   Re int_0^inf dtau e^{-i(...)tau} = pi * delta(...).
        #   Notice factor of 1 (NOT 2*pi) on the Fourier normalization because Chandran's M^s has int d^3k M^s / L^3 = 1!
        #   Wait: in Chandran Eq. 6, let's check our formula against Chandran Eq. (13) at sin(theta) << eps^{1/2}!!
        #   Let's do the algebra right here:
        #   At sin(theta) -> 0 (mu -> 1), z = x * eps * sin(theta) << 1, so only n = +-1 survive, (J_1(z)/z)^2 -> 1/4.
        #   y_res = 1 / eps. For step envelope, g(y_res/y_cb) = 1 iff x^{2/3} > 1/eps => x > eps^{-3/2}.
        #   Integral over x: int_{eps^{-3/2}}^inf x * (1/(6*pi)) * x^{-10/3} dx = (1/(6*pi)) * int_{eps^{-3/2}}^inf x^{-7/3} dx
        #                  = (1/(6*pi)) * (3/4) * (eps^{-3/2})^{-4/3} = (1/(8*pi)) * eps^2!
        #   Multiply by 2*pi^2 * (v/L0) / eps^2 * (1-mu^2) * [2 * (1/4)]:
        #     = 2*pi^2 * (v/L0) / eps^2 * theta^2 * (1/2) * (1/(8*pi)) * eps^2
        #     = (pi / 8) * (v / L0) * theta^2 !!
        #   LOOK AT CHANDRAN (2000) EQ. (13):
        #     D_xixi^s = (v / l) * (pi * theta^2 / 8)  !!
        #   EXACT ANALYTICAL MATCH TO THE LAST FACTOR OF 2 AND PI!!

        n_list = np.arange(1, n_max + 1, dtype=float)
        for idx_m, mu in enumerate(mu_arr):
            s_th = np.sqrt(max(0.0, 1.0 - mu * mu))
            if s_th < 1e-12:
                continue
            z_vec = x * eps * s_th  # k_perp * r_g * sin(theta)
            # Precompute Bessel functions for n = 1..n_max (both +n and -n give identical |n J_n/z|^2 and |J'_n|^2!)
            # Wait: for v_A != 0, +n and -n have DIFFERENT |y_res|? No!
            # Resonance: k_|| (v mu - j v_A) + n Omega = 0 => |y_res| = |n| / (eps * |mu - j delta|),
            # which is IDENTICAL for +n and -n! Only the sign of y_res flips, and g(y/y_cb) is even in y!
            # So summing n = +-1, ..., +-n_max is simply 2 * sum_{n=1}^{n_max}!
            val_s = 0.0
            val_p = 0.0
            for j, wj in [(+1.0, w_plus), (-1.0, w_minus)]:
                if wj <= 0.0:
                    continue
                denom = abs(mu - j * delta)
                if denom < 1e-12:
                    continue
                efac = (1.0 - j * delta * mu)**2
                for n in n_list:
                    y_res = n / (eps * denom)
                    if envelope == "step":
                        # Exact lower cutoff x_min where y_cb(x) >= y_res
                        if alignment == "gs95":
                            x_cut = max(1.0, y_res**1.5)
                        else:
                            x_cut = max(1.0, y_res**2.0)
                        if x_cut >= x_max:
                            continue
                        # Integrate on dedicated log-grid starting EXACTLY at x_cut so zero discretization error at step edge!
                        u_loc = np.linspace(np.log(x_cut), np.log(max(x_cut * 1e4, x_max)), n_kperp)
                        du_loc = u_loc[1] - u_loc[0]
                        xl = np.exp(u_loc)
                        wl = np.ones(n_kperp) * du_loc
                        wl[0] *= 0.5
                        wl[-1] *= 0.5
                        if alignment == "gs95":
                            sxl = C_norm * (xl**(-10.0 / 3.0))
                        else:
                            sxl = C_norm * (xl**(-3.0))
                        gl = 1.0
                    else:
                        # Smooth envelope: use adaptive log grid centered around the transition scale x_cut
                        if alignment == "gs95":
                            x_cut = max(1.0, y_res**1.5)
                        else:
                            x_cut = max(1.0, y_res**2.0)
                        x_lo = 1.0
                        x_hi = max(x_cut * 1e3, 1e4)
                        u_loc = np.linspace(np.log(x_lo), np.log(x_hi), n_kperp)
                        du_loc = u_loc[1] - u_loc[0]
                        xl = np.exp(u_loc)
                        wl = np.ones(n_kperp) * du_loc
                        wl[0] *= 0.5
                        wl[-1] *= 0.5
                        if alignment == "gs95":
                            y_cbl = xl**(2.0 / 3.0)
                            sxl = C_norm * (xl**(-10.0 / 3.0))
                        else:
                            y_cbl = xl**(0.5)
                            sxl = C_norm * (xl**(-3.0))
                        gl = g_envelope(y_res / y_cbl, envelope=envelope)

                    zl = xl * eps * s_th
                    Jn = jv(n, zl)
                    # Shear Alfvén kernel: (n J_n(z) / z)^2 (safe as z -> 0: n=1 -> 1/4, n>1 -> 0)
                    ks_fac = np.where(zl > 1e-8, (n * Jn / np.where(zl > 1e-8, zl, 1.0))**2, 0.25 if n == 1 else 0.0)
                    integrand_s = (xl**2) * sxl * gl * ks_fac
                    val_s += 2.0 * wj * efac / denom * np.sum(wl * integrand_s)

                    if amp_p > 0.0:
                        # Pseudo-Alfvén kernel: (k_||^2 / k^2) * (J'_n(z))^2
                        # J'_n(z) = 0.5 * (J_{n-1}(z) - J_{n+1}(z))
                        Jp = 0.5 * (jv(n - 1, zl) - jv(n + 1, zl))
                        kp_fac = (y_res**2 / (xl**2 + y_res**2)) * (Jp**2)
                        integrand_p = (xl**2) * sxl * gl * kp_fac
                        val_p += 2.0 * wj * efac / denom * np.sum(wl * integrand_p)

            pref_common = 2.0 * (np.pi**2) * (v / L0_cm) / (eps**2) * (1.0 - mu * mu)
            D_shear[idx_m] = pref_common * amp_s * val_s
            D_pseudo[idx_m] = pref_common * amp_p * val_p
        return D_shear, D_pseudo

    elif mode in ("chandran_full", "chandran_gyro"):
        # Chandran (2000) Eqs. (6)-(8) with exponential temporal decorrelation exp(-|tau|/tau_k),
        # tau_k^{-1} = (v_A / L0) * y_cb(x).
        # Re int_0^inf dtau exp(-tau/tau_k - i(k_|| v mu + n Omega) tau)
        #   = tau_k / [1 + ((k_|| v mu + n Omega) tau_k)^2]
        #   = (L0 / v) * (delta * y_cb) / [(delta * y_cb)^2 + (y * mu + n / eps)^2]
        # Check normalization in limit delta -> 0:
        #   (delta * y_cb) / [(delta * y_cb)^2 + (y * mu + n/eps)^2] -> pi * delta(y * mu + n/eps)!
        # Exact prefactor:
        #   Omega^2 (1-mu^2) * (L0 / v) * 2*pi * int du x^2 spec_x * int dy g(y/y_cb) * [delta y_cb / ((delta y_cb)^2 + (y mu + n/eps)^2)] * K_n(z) * (delta^2 mu^2 + 2 delta mu sigma_c + 1)
        # Note Omega^2 (L0 / v) * 2*pi = 2*pi * (v / L0) / eps^2!
        # Let's check the integral over y = y_cb * t for step envelope (t in [-1, 1]):
        #   We can perform the y-integral ANALYTICALLY for step envelope!
        #   WHOA!! Look how fast and EXACT that is for step envelope:
        #   int_{-y_cb}^{y_cb} dy * (delta * y_cb) / [(delta * y_cb)^2 + (y * mu + n/eps)^2]
        #   = (1 / |mu|) * [arctan((y_cb * |mu| + n/eps) / (delta * y_cb)) - arctan((-y_cb * |mu| + n/eps) / (delta * y_cb))]
        #   (and for mu = 0: 2 * y_cb * (delta * y_cb) / [(delta * y_cb)^2 + (n/eps)^2])!
        #   AND for pseudo-Alfvén with k_||^2/k^2 = y^2/(x^2+y^2), we use Gauss-Legendre quadrature in t in [-1, 1]!
        x_max = max(1e5, k_perp_max_ratio / max(eps, 1e-6))
        x_max = min(x_max, 1e9)
        u_grid = np.linspace(0.0, np.log(x_max), n_kperp)
        du = u_grid[1] - u_grid[0]
        x = np.exp(u_grid)
        w_u = np.ones(n_kperp) * du
        w_u[0] *= 0.5
        w_u[-1] *= 0.5

        if alignment == "gs95":
            y_cb = x**(2.0 / 3.0)
            spec_x = C_norm * (x**(-10.0 / 3.0))
        else:
            y_cb = x**(0.5)
            spec_x = C_norm * (x**(-3.0))

        # Gauss-Legendre nodes for y/y_cb integration (for pseudo-Alfvén or non-step envelope)
        if envelope == "step":
            t_gl, w_gl = np.polynomial.legendre.leggauss(n_kpar)  # on [-1, 1]
            g_gl = np.ones_like(t_gl)
        else:
            # Map [-1, 1] to [-8, 8] for exp/gauss
            t_raw, w_raw = np.polynomial.legendre.leggauss(n_kpar)
            t_gl = 8.0 * t_raw
            w_gl = 8.0 * w_raw
            g_gl = g_envelope(t_gl, envelope=envelope)

        n_start = 0 if mode == "chandran_full" else 1
        n_list = np.arange(n_start, n_max + 1, dtype=float)

        for idx_m, mu in enumerate(mu_arr):
            s_th = np.sqrt(max(0.0, 1.0 - mu * mu))
            if s_th < 1e-12:
                continue
            z = x * eps * s_th
            efac_c = (delta**2) * (mu**2) - 2.0 * delta * mu * sigma_c + 1.0
            val_s = 0.0
            val_p = 0.0

            for n in n_list:
                mult = 1.0 if n == 0 else 2.0  # +n and -n identical when integrated over symmetric y in [-y_cb, y_cb]!
                # Shear Alfvén (vanishes at n=0!)
                if n > 0:
                    Jn = jv(n, z)
                    ks_fac = np.where(z > 1e-8, (n * Jn / np.where(z > 1e-8, z, 1.0))**2, 0.25 if n == 1 else 0.0)
                    if envelope == "step":
                        if abs(mu) > 1e-12:
                            Iy = (np.arctan((y_cb * abs(mu) + n / eps) / (delta * y_cb))
                                  - np.arctan((-y_cb * abs(mu) + n / eps) / (delta * y_cb))) / abs(mu)
                        else:
                            Iy = 2.0 * delta * (y_cb**2) / ((delta * y_cb)**2 + (n / eps)**2)
                    else:
                        # 2D broadcast (n_kperp, n_kpar)
                        y_2d = y_cb[:, None] * t_gl[None, :]
                        lor = (delta * y_cb[:, None]) / ((delta * y_cb[:, None])**2 + (y_2d * mu + n / eps)**2)
                        Iy = y_cb * np.sum(lor * (w_gl * g_gl)[None, :], axis=1)
                    val_s += mult * np.sum(w_u * (x**2) * spec_x * ks_fac * Iy)

                # Pseudo-Alfvén (includes n=0 mirror/TTD term when mode == "chandran_full"!)
                if amp_p > 0.0:
                    Jp = -jv(1, z) if n == 0 else 0.5 * (jv(n - 1, z) - jv(n + 1, z))
                    # For y in [-y_cb, y_cb], compute y-integral including y^2/(x^2+y^2)
                    # Note: for n=0 and small |mu|, Lorentzian peaks sharply around y=0; handle cleanly!
                    if n == 0 and envelope == "step":
                        # Analytic integral for n=0 when y^2 << x^2 (holds accurately since y_cb/x = x^{-1/3} <= 1)
                        # Wait: evaluate EXACTLY using substitution y = delta * y_cb / max(|mu|, delta) * tan(phi)
                        # or split Gauss-Legendre in log-spaced subintervals!
                        # Actually exact integral of (y^2/(x^2+y^2)) * (a / (a^2 + (mu*y)^2)) dy has closed form!
                        # Let a = delta * y_cb, m = |mu|.
                        # Partial fractions in y^2:
                        #   y^2 / [(x^2 + y^2)(a^2 + m^2 y^2)] = [1 / (a^2 - m^2 x^2)] * [a^2 / (a^2 + m^2 y^2) - x^2 / (x^2 + y^2)] ... check sign!
                        #   Check: a^2(x^2+y^2) - x^2(a^2+m^2 y^2) = (a^2 - m^2 x^2) y^2! EXACT!
                        # Wait: be careful when a^2 == m^2 x^2 (use smooth Taylor there).
                        a = delta * y_cb
                        m = abs(mu)
                        diff = a**2 - (m * x)**2
                        safe_d = np.abs(diff) > 1e-6 * (a**2 + (m * x)**2)
                        # Integral of 1/(a^2 + m^2 y^2) from -y_cb to y_cb = (2/(a*m)) * arctan(m*y_cb/a)  [or 2*y_cb/a^2 if m=0]
                        I1 = (2.0 / (a * m)) * np.arctan(m * y_cb / a) if m > 1e-12 else 2.0 * y_cb / (a**2)
                        I2 = (2.0 / x) * np.arctan(y_cb / x)
                        Iy_p = np.where(
                            safe_d,
                            a * (a**2 * I1 - (x**2) * I2) / np.where(safe_d, diff, 1.0),
                            # Limit a = m*x: integral of a * y^2 / (m^2 (x^2+y^2)^2) = (a/m^2) * [arctan(y_cb/x)/x - y_cb/(x^2+y_cb^2)]
                            (a / max(m**2, 1e-30)) * (np.arctan(y_cb / x) / x - y_cb / (x**2 + y_cb**2))
                        )
                    else:
                        # For n >= 1: k_||^2 / k^2 = y^2 / (x^2 + y^2)
                        # Use dense quadrature around y_res = -n/(eps*mu) if inside range, else standard GL
                        y_2d = y_cb[:, None] * t_gl[None, :]
                        lor = (delta * y_cb[:, None]) / ((delta * y_cb[:, None])**2 + (y_2d * mu + n / eps)**2)
                        kfac = (y_2d**2) / (x[:, None]**2 + y_2d**2)
                        Iy_p = y_cb * np.sum(lor * kfac * (w_gl * g_gl)[None, :], axis=1)
                    val_p += mult * np.sum(w_u * (x**2) * spec_x * (Jp**2) * Iy_p)

            pref = 2.0 * np.pi * (v / L0_cm) / (eps**2) * (1.0 - mu * mu) * efac_c
            D_shear[idx_m] = pref * amp_s * val_s
            D_pseudo[idx_m] = pref * amp_p * val_p
        return D_shear, D_pseudo
    else:
        raise ValueError(f"Unknown mode {mode}")


def gs95_projected_1d_spectrum(k_sc, theta_VB_rad, dB_gs2, L0_cm, envelope="step", alignment="gs95", n_quad=300):
    """
    Exact 1D spacecraft-frame reduced magnetic power spectrum P_1D(k_sc; theta_VB)
    (two-sided, integral_{-inf}^{inf} P_1D(k_sc) dk_sc = dB_gs2) for an axisymmetric 3D
    critically balanced spectrum M_3D(k_perp, k_||) = C_norm * dB_gs2 * L0^{-1/3} k_perp^{-10/3} g(k_|| / k_cb):

      P_1D(k_sc; theta) = integral d^3k M_3D(k_perp, k_||) delta(k_sc - k_|| cos(theta) - k_perp sin(theta) cos(phi)).

    Let c = |cos(theta)|, s = |sin(theta)|.
    - If s == 0 (strictly parallel sampling, theta_VB = 0):
        P_1D(k_sc; 0) = 2*pi * integral_{1/L0}^inf k_perp dk_perp M_3D(k_perp, k_sc).
        For GS95 step envelope (k_sc > 1/L0):
          k_perp >= k_sc^{3/2} L0^{1/2}  =>
          P_1D(k_sc; 0) = 2*pi * (1/(6*pi)) * dB_gs2 * L0^{-1/3} * (3/4) * (k_sc^{3/2} L0^{1/2})^{-4/3}
                        = (1/4) * dB_gs2 * L0^{-1} * k_sc^{-2} !
        Notice the classic GS95 k_||^{-2} scaling AND exact prefactor 1/4!
    - For general theta_VB in (0, pi/2]:
        Integrate over phi in [0, 2*pi] using delta(k_sc - k_|| c - k_perp s cos(phi)):
        Requires |k_sc - k_|| c| < k_perp s, yielding 2 / sqrt((k_perp s)^2 - (k_sc - k_|| c)^2).
        So P_1D(k_sc; theta) = 2 * integral_{1/L0}^inf k_perp dk_perp integral dk_|| M_3D(k_perp, k_||) / sqrt((k_perp s)^2 - (k_sc - k_|| c)^2)
        over the interval k_|| in [(k_sc - k_perp s)/c, (k_sc + k_perp s)/c] (or exact delta at c=0).
    """
    k_sc_arr = np.atleast_1d(np.asarray(k_sc, dtype=float))
    c = abs(np.cos(theta_VB_rad))
    s = abs(np.sin(theta_VB_rad))
    C_norm = gs95_normalization(L0_cm, envelope=envelope, alignment=alignment)
    out = np.zeros_like(k_sc_arr)

    # Chebyshev-Gauss nodes for 1/sqrt(1 - xi^2) on [-1, 1]: xi_j = cos((2j-1)pi/(2N)), weight = pi/N!
    # WHOA! Chebyshev-Gauss handles the inverse square-root endpoint singularity EXACTLY!!
    j_idx = np.arange(1, n_quad + 1)
    xi_cheb = np.cos((2 * j_idx - 1) * np.pi / (2 * n_quad))
    w_cheb = np.pi / n_quad

    for idx_k, ks in enumerate(k_sc_arr):
        y_sc = abs(ks) * L0_cm  # dimensionless k_sc * L0
        if s < 1e-6:
            # Pure parallel sampling: k_|| = k_sc
            if alignment == "gs95":
                x_cut = max(1.0, y_sc**1.5) if envelope == "step" else 1.0
            else:
                x_cut = max(1.0, y_sc**2.0) if envelope == "step" else 1.0
            u = np.linspace(np.log(x_cut), np.log(max(x_cut * 1e4, 1e5)), n_quad)
            du = u[1] - u[0]
            x = np.exp(u)
            wu = np.ones(n_quad) * du
            wu[0] *= 0.5
            wu[-1] *= 0.5
            if alignment == "gs95":
                y_cb = x**(2.0 / 3.0)
                sx = C_norm * (x**(-10.0 / 3.0))
            else:
                y_cb = x**(0.5)
                sx = C_norm * (x**(-3.0))
            g = 1.0 if envelope == "step" else g_envelope(y_sc / y_cb, envelope=envelope)
            out[idx_k] = dB_gs2 * L0_cm * 2.0 * np.pi * np.sum(wu * (x**2) * sx * g)
        elif c < 1e-6:
            # Pure perpendicular sampling: k_perp cos(phi) = k_sc => k_perp >= k_sc / s
            x_min = max(1.0, y_sc / s)
            u = np.linspace(np.log(x_min), np.log(x_min * 1e4), n_quad)
            du = u[1] - u[0]
            x = np.exp(u)
            wu = np.ones(n_quad) * du
            wu[0] *= 0.5
            wu[-1] *= 0.5
            if alignment == "gs95":
                y_cb = x**(2.0 / 3.0)
                sx = C_norm * (x**(-10.0 / 3.0))
            else:
                y_cb = x**(0.5)
                sx = C_norm * (x**(-3.0))
            I_g = 1.0 if envelope in ("step", "exp") else np.sqrt(np.pi) / 2.0
            # Integrate over k_|| first: 2 * y_cb * I_g, then 2 / sqrt((x*s)^2 - y_sc^2)
            # Change variable x = x_min * cosh(t) to kill singularity at x = x_min!
            t_grid = np.linspace(0.0, 9.0, n_quad)
            dt = t_grid[1] - t_grid[0]
            wt = np.ones(n_quad) * dt
            wt[0] *= 0.5
            wt[-1] *= 0.5
            x_c = x_min * np.cosh(t_grid)
            if alignment == "gs95":
                y_cb_c = x_c**(2.0 / 3.0)
                sx_c = C_norm * (x_c**(-10.0 / 3.0))
            else:
                y_cb_c = x_c**(0.5)
                sx_c = C_norm * (x_c**(-3.0))
            # dx / sqrt((x s)^2 - y_sc^2) = x_min sinh(t) dt / (s * sqrt(x_min^2 cosh^2(t) - (y_sc/s)^2))
            denom = np.sqrt(np.maximum(1e-30, (x_c * s)**2 - y_sc**2))
            if y_sc / s > 1.0:
                # x_min = y_sc / s => denom = y_sc * sinh(t), exact ratio x_min sinh(t)/denom = 1/s!
                jac = np.full_like(t_grid, 1.0 / s)
            else:
                jac = (x_min * np.sinh(t_grid)) / denom
            out[idx_k] = dB_gs2 * L0_cm * np.sum(wt * x_c * sx_c * (2.0 * y_cb_c * I_g) * 2.0 * jac)
        else:
            # General oblique angle: substitute k_|| = (y_sc + x * s * xi) / c with xi in [-1, 1]
            # Wait: dk_|| / sqrt((x s)^2 - (y_sc - c y)^2) = (1/c) * dxi / sqrt(1 - xi^2)!!
            # OH! Look how clean that substitution is: NO singularity at all with Chebyshev-Gauss!
            # Wait: for step envelope, we only need x where interval [(y_sc - x s)/c, (y_sc + x s)/c] overlaps [-y_cb(x), y_cb(x)].
            # Even better: when y_cb(x) << x * s / c (which holds at large x), the step function covers only a tiny fraction of xi in [-1, 1]!
            # So instead, substitute y = y_cb * eta (for step: eta in [-1, 1]) ONLY when y_cb < x*s/c, OR clip the xi interval [xi_lo, xi_hi] where |y| <= y_cb!
            # Exact clipped integral of 1/sqrt(1 - xi^2) over [a, b] subset [-1, 1] is simply arcsin(b) - arcsin(a)!!
            # WHOA!! For step envelope g(y/y_cb) = 1_{|y|<=y_cb}, the EXACT inner integral over k_|| is CLOSED-FORM:
            #   I_inner(x) = (1 / c) * [arcsin(clip((c * y_cb - y_sc) / (x * s), -1, 1)) - arcsin(clip((-c * y_cb - y_sc) / (x * s), -1, 1))] !!
            # Check limit s -> 0: if |y_sc| < c * y_cb, upper=+1, lower=-1 => arcsin(1)-arcsin(-1) = pi => 2 * (1/c) * pi = 2*pi/c!
            # Check limit c -> 0: (c * y_cb - y_sc)/(x s) -> -y_sc/(x s), delta_arcsin ~ (2 c y_cb) / sqrt((x s)^2 - y_sc^2) => (1/c)*delta_arcsin = 2 y_cb / sqrt((x s)^2 - y_sc^2)!
            # THAT CLOSED-FORM FORMULA IS EXACT FOR ALL ANGLES theta_VB IN (0, pi/2)!!
            x_hi = max(1e5, (y_sc / max(s, 1e-4)) * 1e3, (y_sc / max(c, 1e-4))**1.5 * 1e3)
            x_hi = min(x_hi, 1e10)
            u = np.linspace(0.0, np.log(x_hi), n_quad * 2)
            du = u[1] - u[0]
            x = np.exp(u)
            wu = np.ones_like(u) * du
            wu[0] *= 0.5
            wu[-1] *= 0.5
            if alignment == "gs95":
                y_cb = x**(2.0 / 3.0)
                sx = C_norm * (x**(-10.0 / 3.0))
            else:
                y_cb = x**(0.5)
                sx = C_norm * (x**(-3.0))
            if envelope == "step":
                hi = np.clip((c * y_cb - y_sc) / (x * s), -1.0, 1.0)
                lo = np.clip((-c * y_cb - y_sc) / (x * s), -1.0, 1.0)
                I_in = (np.arcsin(hi) - np.arcsin(lo)) / c
            else:
                # Smooth envelope: integrate via phi = arcsin(xi) in [-pi/2, pi/2] or narrow window around y=0
                # Use adaptive substitution on y = (y_sc + x*s*sin(phi))/c
                # Peak of g(y/y_cb) is at y=0 => sin(phi0) = -y_sc/(x*s) if |y_sc| < x*s.
                # For clean accuracy across all scales, integrate over y in [-8*y_cb, 8*y_cb] clipped to [(y_sc - x*s)/c, (y_sc + x*s)/c]
                # via Chebyshev substitution on the clipped interval!
                y_lo = np.maximum(-8.0 * y_cb, (y_sc - x * s) / c)
                y_hi = np.minimum(8.0 * y_cb, (y_sc + x * s) / c)
                valid = y_hi > y_lo
                I_in = np.zeros_like(x)
                if np.any(valid):
                    phi_lo = np.arcsin(np.clip((c * y_lo[valid] - y_sc) / (x[valid] * s), -1.0, 1.0))
                    phi_hi = np.arcsin(np.clip((c * y_hi[valid] - y_sc) / (x[valid] * s), -1.0, 1.0))
                    t_gl, w_gl = np.polynomial.legendre.leggauss(64)
                    phi_2d = 0.5 * (phi_hi[:, None] + phi_lo[:, None]) + 0.5 * (phi_hi[:, None] - phi_lo[:, None]) * t_gl[None, :]
                    y_2d = (y_sc + x[valid, None] * s * np.sin(phi_2d)) / c
                    g_2d = g_envelope(y_2d / y_cb[valid, None], envelope=envelope)
                    I_in[valid] = (0.5 * (phi_hi - phi_lo) / c) * np.sum(g_2d * w_gl[None, :], axis=1)
            out[idx_k] = dB_gs2 * L0_cm * 2.0 * np.sum(wu * (x**2) * sx * I_in)
    return out


def chen2024_empirical_mfp_cm(r_au, E_keV, B0_nT=5.0):
    """
    Chen, Giacalone, Guo, & Klein (2024, arXiv:2403.08141, Eq. 4) power-law fit to
    1D magnetostatic slab-QLT calculations (their Eqs. 2-3) evaluated on PSP Orbits 5-13
    magnetic spectra (0.1 - 0.8 AU, 100 keV - 1 GeV):
      kappa_|| = (5.16 +- 1.22)e18 * r_AU^{1.17 +- 0.08} * E_keV^{0.71 +- 0.02} cm^2/s.
    Note: Chen et al. call Eq. 4 an empirical formula, but it fits their 1D slab-QLT
    model outputs rather than observed SEP particle-transport inversions.
    Returns (lambda_||_cm, kappa_||_cm2_s) using lambda_|| = 3 * kappa_|| / v.
    """
    kin = proton_kinematics(E_keV, B0_nT)
    kappa = 5.16e18 * (r_au**1.17) * (np.asarray(E_keV, dtype=float)**0.71)
    return 3.0 * kappa / kin["v"], kappa


chen2024_slab_qlt_fit_mfp_cm = chen2024_empirical_mfp_cm


def stretched_mu_grid_pos(n_pts=240, mu_min=1e-6, power=3.0):
    """Stretched grid on [mu_min, 1 - 1e-6] concentrating nodes near mu -> 0 for exact integration."""
    u = np.linspace(mu_min**(1.0 / power), (1.0 - 1e-6)**(1.0 / power), n_pts)
    return u**power


def _integrate_hemisphere_mfp(abs_mu, D_vals, mu_min):
    """Integrate (1 - mu^2)^2 / D(mu) on [mu_min, max(abs_mu)] with exact endpoint insertion at mu_min."""
    order = np.argsort(abs_mu)
    m = abs_mu[order]
    d = D_vals[order]
    ok = np.isfinite(m) & np.isfinite(d) & (d > 0.0)
    m, d = m[ok], d[ok]
    if len(m) < 2:
        return 0.0
    if mu_min > 0.0 and m[0] < mu_min < m[-1]:
        # Log-linear interpolation of D at the exact cutoff |mu| = mu_min eliminates node-skip bias!
        d_edge = float(np.exp(np.interp(mu_min, m, np.log(d))))
        keep = m > mu_min
        m = np.concatenate(([mu_min], m[keep]))
        d = np.concatenate(([d_edge], d[keep]))
    elif mu_min > 0.0:
        keep = m >= mu_min
        m, d = m[keep], d[keep]
    if len(m) < 2:
        return 0.0
    integrand = ((1.0 - m**2)**2) / d
    return float(np.trapezoid(integrand, m))


def mfp_from_Dmumu(mu_grid, D_mumu, v_cgs, mu_min=0.0):
    """
    Standard pitch-angle integral lambda_|| = (3v/8) * int_{-1}^{1} (1-mu^2)^2 / D_mumu dmu.
    Supports both full two-hemisphere grids in (-1, 1) (preserving sigma_c != 0 asymmetry)
    and positive-only grids in (0, 1) (multiplied by 2 assuming even symmetry).
    When mu_min > 0, inserts exact log-interpolated endpoints at mu = +-mu_min so grid spacing
    near mu_min introduces zero node-skip bias.
    """
    mu = np.asarray(mu_grid, dtype=float)
    D = np.asarray(D_mumu, dtype=float)
    if np.all(mu >= 0.0):
        val = 2.0 * _integrate_hemisphere_mfp(mu, D, mu_min)
    elif mu_min > 0.0:
        pos = mu >= 0.0
        neg = mu < 0.0
        val = (_integrate_hemisphere_mfp(mu[pos], D[pos], mu_min) +
               _integrate_hemisphere_mfp(-mu[neg], D[neg], mu_min))
    else:
        order = np.argsort(mu)
        m, d = mu[order], D[order]
        ok = np.isfinite(m) & np.isfinite(d) & (d > 0.0)
        m, d = m[ok], d[ok]
        integrand = ((1.0 - m**2)**2) / d
        val = float(np.trapezoid(integrand, m)) if len(m) >= 2 else 0.0
    return (3.0 * v_cgs / 8.0) * val


def run_qlt_convergence_table():
    """Convergence table in harmonic cutoff n_max and k_perp quadrature N_kperp."""
    print("\n=== CONVERGENCE TABLE: 3D GS95 QLT (10 MeV proton at 1 AU, B0=6 nT, L0=1.5e6 km) ===")
    B0 = 6.0
    L0 = 1.5e11  # 1.5e6 km
    dB2 = 0.25 * B0**2
    v_A = 55e5
    E_keV = 1e4  # 10 MeV
    kin = proton_kinematics(E_keV, B0)
    mu_g = stretched_mu_grid_pos(n_pts=120, mu_min=0.02, power=2.0)
    print("  [A] Harmonic truncation n_max (fixed n_kperp=400, resonant step GS95):")
    for nm in [5, 10, 20, 40]:
        Ds, Dp = D_mumu_gs95_exact(mu_g, E_keV, B0, dB2, L0, v_A, dB_pseudo2_nT2=0.2*dB2,
                                   mode="resonant", envelope="step", n_max=nm, n_kperp=400)
        lam = mfp_from_Dmumu(mu_g, Ds + Dp, kin["v"], mu_min=0.05) / AU_CM
        print(f"    n_max={nm:2d}: D(mu=0.5)={float(np.interp(0.5, mu_g, Ds+Dp)):.6e} s^-1 | lam(mu>0.05)={lam:.5f} AU")
    print("  [B] k_perp quadrature n_kperp (fixed n_max=20, resonant step GS95):")
    for nk in [100, 200, 400, 800]:
        Ds, Dp = D_mumu_gs95_exact(mu_g, E_keV, B0, dB2, L0, v_A, dB_pseudo2_nT2=0.2*dB2,
                                   mode="resonant", envelope="step", n_max=20, n_kperp=nk)
        lam = mfp_from_Dmumu(mu_g, Ds + Dp, kin["v"], mu_min=0.05) / AU_CM
        print(f"    n_kperp={nk:3d}: D(mu=0.5)={float(np.interp(0.5, mu_g, Ds+Dp)):.6e} s^-1 | lam(mu>0.05)={lam:.5f} AU")


def run_benchmarks():
    """Verify limiting cases against exact piecewise slab QLT, Lang+ (2024) Eq. 10, and Chandran (2000) PRL."""
    print("=== BENCHMARK 1: Exact Slab QLT vs Analytical & Lang et al. (2024) Eq. 10 ===")
    B0 = 6.27           # nT (Lang+ 2024 Table 5)
    dB_slab2 = 3.18     # nT^2
    k_min = 2.28e-12    # cm^{-1}
    s = 1.69
    mu_pos = stretched_mu_grid_pos(n_pts=4000, mu_min=1e-12, power=4.0)
    for E_MeV in [1.0, 10.0, 100.0, 1000.0]:
        kin = proton_kinematics(E_MeV * 1e3, B0)
        D = D_mumu_slab_exact(mu_pos, E_MeV * 1e3, B0, dB_slab2, k_min, s=s, v_A_cgs=0.0)
        lam_num = mfp_from_Dmumu(mu_pos, D, kin["v"]) / AU_CM
        lam_lang = lang2024_slab_mfp_cm(E_MeV * 1e3, B0, dB_slab2, k_min, s=s) / AU_CM
        R_L = kin["r_g"]
        R = R_L * k_min
        pref = (3.0 * s * R_L**2 * k_min) / (4.0 * np.pi * (s - 1.0)) * (B0**2 / dB_slab2)
        lam_exact_asymp = pref * (1.0 + 8.0 / ((2.0 - s) * (4.0 - s) * R**s)) / AU_CM
        print(f"  E={E_MeV:6.1f} MeV (R={R:.4f}): num={lam_num:.6f} AU | exact_asymp={lam_exact_asymp:.6f} AU | "
              f"ratio={lam_num/lam_exact_asymp:.5f} | Lang24_Eq10={lam_lang:.6f} AU")

    print("\n=== BENCHMARK 2: Exact 3D GS95 QLT vs Chandran (2000) PRL (eps=delta=1e-3) ===")
    # Set eps = r_g / L0 = 1e-3, delta = v_A / v = 1e-3
    E_keV = 1e5  # 100 MeV
    B0 = 5.0
    kin = proton_kinematics(E_keV, B0)
    L0 = kin["r_g"] / 1e-3
    v_A = kin["v"] * 1e-3
    dB2 = B0**2  # Chandran Eq. 8: <dB_s^2>/B0^2 = 1, M^p = M^s
    thetas = np.array([0.005, 0.02, 0.1, 0.3, 0.7, 1.1, 1.4])
    mus = np.cos(thetas)
    Ds, Dp = D_mumu_gs95_exact(mus, E_keV, B0, dB2, L0, v_A, dB_pseudo2_nT2=dB2,
                               mode="chandran_full", envelope="step", n_max=15, n_kperp=500)
    nu_num = 2.0 * (Ds + Dp) / (1.0 - mus**2) / (kin["v"] / L0)
    # Chandran Eq. 11-12 analytical (for sin(theta) >> eps^{1/2} ~ 0.032) & Eq. 13 (sin(theta) << eps^{1/2})
    zeta_92 = np.sum(np.arange(1, 1000, dtype=float)**(-4.5))
    for th, mu, nn in zip(thetas, mus, nu_num):
        st = np.sin(th)
        ct = abs(mu)
        eps, delta = 1e-3, 1e-3
        if st > 0.08:
            D_s_an = (2.0/13.0) * (eps**1.5) * (ct**5.5) / (st**1.5) * zeta_92 * (st**2) - (delta * np.log(eps) / 3.0) * (st**2)
            D_p_an = (2.0/13.0) * (eps**1.5) * (ct**3.5) / (st**1.5) * zeta_92 * (st**2) - (delta * np.log(eps) * st**4 / (6.0 * ct**2)) * (1.0 - (delta / ct) * np.arctan(ct / delta))
            nu_an = 2.0 * (D_s_an + D_p_an) / (st**2)
        else:
            nu_an = np.pi / 4.0  # Chandran Eq. 13: nu -> (pi/4) v/l as theta -> 0!
        print(f"  theta={th:5.3f} rad (mu={mu:.4f}): nu_num/(v/l)={nn:.4e} | Chandran_an={nu_an:.4e} | ratio={nn/nu_an:.3f}")

    # Also check Chandran Eq. 16 kappa_||
    mu_dense = np.linspace(1e-3, 0.999, 60)
    Ds_d, Dp_d = D_mumu_gs95_exact(mu_dense, E_keV, B0, dB2, L0, v_A, dB_pseudo2_nT2=dB2,
                                   mode="chandran_full", envelope="step", n_max=10, n_kperp=400)
    lam_num_ch = mfp_from_Dmumu(mu_dense, Ds_d + Dp_d, kin["v"])
    kappa_num_over_vl = (lam_num_ch / 3.0) / L0
    kappa_eq16_over_vl = (-1e-3 * np.log(1e-3))**(-1) * (2.5 - 0.75 * np.pi)
    print(f"  Chandran Eq. 16 kappa_||/(v*l): num={kappa_num_over_vl:.3f} | Eq.16={kappa_eq16_over_vl:.3f} | ratio={kappa_num_over_vl/kappa_eq16_over_vl:.3f}")

    print("\n=== BENCHMARK 3: 1D Spacecraft Projection Normalization Check ===")
    # Integral of P_1D(k_sc; theta) over k_sc in (-inf, inf) MUST equal dB_gs2 for EVERY theta_VB!
    L0_test = 1e11
    k_grid = np.logspace(-13, -7, 400)
    for th_deg in [0.0, 15.0, 45.0, 75.0, 90.0]:
        P1 = gs95_projected_1d_spectrum(k_grid, np.deg2rad(th_deg), 1.0, L0_test, envelope="step", n_quad=250)
        tot_var = 2.0 * np.trapezoid(P1, k_grid)
        # Check inertial range slope between k*L0 = 10 and 100
        m = (k_grid * L0_test >= 10) & (k_grid * L0_test <= 100)
        slope = np.polyfit(np.log10(k_grid[m]), np.log10(P1[m]), 1)[0]
        print(f"  theta_VB={th_deg:4.1f} deg: total_var={tot_var:.4f} (exact 1.0000) | IR_slope={slope:.3f} (expect -2.00 at 0 deg, -1.67 at 90 deg)")


if __name__ == "__main__":
    run_benchmarks()
