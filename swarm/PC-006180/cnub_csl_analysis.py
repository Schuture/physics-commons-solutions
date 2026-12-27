#!/usr/bin/env python3
"""
Exact quantitative analysis for PC-006180:
"Can relic neutrinos provide the noise for continuous spontaneous localization?"

Computes:
1. CSL benchmarks (standard GRW/CSL and Adler enhanced) in SI and natural units.
2. Cross-check of SM CnuB decoherence SNR against arXiv:2510.00142 (Pino, MAQRO).
3. Exact CnuB Wightman noise kernel S(q, omega) with Fermi-Dirac momentum distribution
   and Pauli blocking (both scattering and pair-annihilation channels), exact KMS /
   effective temperature check, exact spatial cutoff bound at q = 1/r_C, and frequency
   cutoffs for massless and massive neutrinos.
4. Exact momentum diffusion D_pp^(1 nuc), generalized Adler-Vinante cryogenic bulk
   heating power per unit mass H (phonon vs free recoil, T_s dependence), and exact
   quadrature convergence checks across ALL coupling classes:
   - SM neutral current (Z)
   - Light scalar mediator (Dirac & Majorana; universal & tau-philic; m_phi in [0, 100 MeV])
   - Light vector mediator (Dirac & Majorana axial; universal, B-L, pure neutron; m_V in [0, 100 MeV])
   - Light pseudoscalar mediator (pure PP and mixed PS/SP)
   - Light axial-vector mediator (AA)
   - Spin-2 tensor mediator (h_{mu nu} T^{mu nu})
   - Electromagnetic portals (millicharge q_nu, magnetic dipole moment mu_nu, with atomic screening)
   - Heavy-mediator dim-6 four-fermion NSI (G_F * eps)
   - Resonant s-channel nu_3 nu_3 -> phi -> matter at m_phi = 2 m_3
5. Exact CnuB medium/Debye screening masses (cf. arXiv:2403.09783).
6. Exact coherent sphere localization rates Gamma(R, Delta x), LISA Pathfinder
   (arXiv:2501.08971) geometric force-noise ceiling & Born-breakdown check for
   CnuB scattering, and LPF bound on a hypothetical anti-Hermitian CSL-like
   noise field at r_C^eff ~ 1.87e-4 m.
7. Gravitational clustering, Tremaine-Gunn Pauli limits, and required local overdensity
   eta_req vs KATRIN direct limit (arXiv:2202.04587).

Units: Natural units hbar = c = k_B = 1 with energies in eV internally, converted to
exact SI using CODATA 2018 constants.
"""

import json
import math
import os
import numpy as np
from scipy import integrate, special

# ---------------------------------------------------------------------------
# CODATA 2018 exact constants and conversions
# ---------------------------------------------------------------------------
HBAR = 1.054571817e-34       # J s
C_LIGHT = 2.99792458e8       # m / s
E_CHARGE = 1.602176634e-19   # C (exact)
K_B = 1.380649e-23           # J / K (exact)
H_PLANCK = 2.0 * math.pi * HBAR

EV_TO_J = E_CHARGE
HBAR_EV_S = HBAR / EV_TO_J                   # 6.582119569e-16 eV s
HBAR_C_EV_M = HBAR * C_LIGHT / EV_TO_J       # 1.973269804e-7 eV m
EV_TO_HZ = EV_TO_J / H_PLANCK                # 2.417989242e14 Hz / eV
EV_TO_RAD_S = 1.0 / HBAR_EV_S                # 1.519267447e15 rad s^-1 / eV
CM_TO_EV_INV = 1.0e-2 / HBAR_C_EV_M          # 50677.307 eV^-1 / cm
EV_INV_TO_M = HBAR_C_EV_M

M_N = 0.938918754e9          # eV (average nucleon mass (m_p + m_n)/2)
M_P = 0.938272088e9          # eV
M_N_KG = M_N * EV_TO_J / C_LIGHT**2          # kg
M_E = 0.510998950e6          # eV
G_F = 1.1663787e-23          # eV^-2 (1.1663787e-5 GeV^-2)
G_NEWTON = 6.67430e-11       # m^3 kg^-1 s^-2
ALPHA_EM = 1.0 / 137.035999084
M_PL = math.sqrt(HBAR * C_LIGHT / G_NEWTON) * C_LIGHT**2 / EV_TO_J  # 1.22089e28 eV
MU_B_EV_INV = math.sqrt(4.0 * math.pi * ALPHA_EM) / (2.0 * M_E)     # Bohr magneton in natural units eV^-1
G_N_GRAV_COUP = math.sqrt(4.0 * math.pi * G_NEWTON * M_N_KG**2 / (HBAR * C_LIGHT))  # sqrt(4pi G m_N^2 / hbar c)

SIN2_TW = 0.23121
G_V_P = 0.5 - 2.0 * SIN2_TW
G_V_N = -0.5
G_V_E = -0.5 + 2.0 * SIN2_TW

# CnuB standard cosmological parameters
T_CMB_K = 2.7255
T_NU_K = (4.0 / 11.0)**(1.0 / 3.0) * T_CMB_K  # 1.94537 K
T_NU_EV = T_NU_K * K_B / EV_TO_J              # 1.67638e-4 eV
ZETA3 = 1.2020569031595942
# Number density per flavor (nu_L + nubar_R for Dirac, or 2 helicities for Majorana)
N_NU_PER_FLAVOR_EV3 = (3.0 / 2.0) * ZETA3 / math.pi**2 * T_NU_EV**3
N_NU_PER_FLAVOR_CM3 = N_NU_PER_FLAVOR_EV3 * CM_TO_EV_INV**3  # ~111.9 cm^-3
# Normal ordering NuFit-6.0 benchmark masses (eV) used in arXiv:2510.00142
MASSES_NO = [0.0, 8.6e-3, 50.0e-3]
MASS_KATRIN = 0.45  # eV (conservative direct lab upper bound)

# PMNS |U_{tau i}|^2 approximate normal-ordering values (for tau-philic check)
U_TAU_SQ = [0.14, 0.30, 0.56]  # sum = 1.00

# Solid Germanium reference (cryogenic bulk heating absorber)
RHO_GE_KG_M3 = 5323.0         # standard Ge density (MVS 2018 uses 5670 kg/m^3; heating/kg is independent of rho)
VS_GE_M_S = 5400.0            # longitudinal acoustic sound speed in Ge (typical ~4900-5400 m/s)
VS_GE = VS_GE_M_S / C_LIGHT   # natural units
VS_CU_M_S = 4000.0            # Adler-Vinante 2018 value for Cu
VS_CU = VS_CU_M_S / C_LIGHT
R_CRYSTAL_M = 0.05            # 5 cm characteristic half-size (10 cm Ge cube as in MVS 2018)
Q_MIN_CRYSTAL = math.pi / (R_CRYSTAL_M / EV_INV_TO_M)  # lowest standing phonon wavevector (eV)

# CSL standard parameters
R_C_M = 1.0e-7
R_C_EV_INV = R_C_M / EV_INV_TO_M      # ~0.50677 eV^-1
Q_CSL_EV = 1.0 / R_C_EV_INV           # ~1.97327 eV
LAM_CSL_STD = 1.0e-16                 # s^-1
LAM_CSL_ADLER = 1.0e-8                # s^-1

# Conversion factors for D_pp and heating H
# D_pp in natural units has dimension [eV^3].
# dE/(M dt) = D_pp / (2 m_N^2) has dimension [eV] in natural units (energy/mass/time -> eV/eV/eV^-1 = eV!).
# Convert natural-unit heating [eV] to SI [W/kg]:
#   [dE/(M dt)]_SI = [dE/(M dt)]_nat * (C_LIGHT^2 / HBAR_EV_S)  [J/kg/s = W/kg]!
# Check: (hbar^2 / (m_N^2 r_C^2)) * lam has nat units (1/(m_N^2 r_C^2)) * (hbar*lam) = eV^-2*eV^2*eV = eV.
# Multiply by c^2 / hbar_eV_s: (hbar^2/(m_N^2 r_C^2)*lam) * c^2 = (3/4)*lam*hbar^2/(m_N_kg^2 r_C^2) [W/kg]! Exact!
NAT_HEAT_TO_W_KG = C_LIGHT**2 / HBAR_EV_S
NAT_DPP_TO_SI = (EV_TO_J / C_LIGHT)**2 / HBAR_EV_S  # kg^2 m^2 s^-3
NAT_RATE_TO_INV_S = 1.0 / HBAR_EV_S


def fd_dist(p, T=T_NU_EV):
    x = np.asarray(p, dtype=np.float64) / T
    out = np.zeros_like(x)
    mask = x < 700.0
    out[mask] = 1.0 / (np.exp(x[mask]) + 1.0)
    return out


def fd_scalar(p, T=T_NU_EV):
    x = p / T
    if x > 700.0:
        return 0.0
    return 1.0 / (math.exp(x) + 1.0)


# ---------------------------------------------------------------------------
# 1. Exact CnuB Wightman noise kernel S_{O}(q, omega) with Pauli blocking
# ---------------------------------------------------------------------------
def S_bilinear_exact(q, omega, m_nu, channel="scalar", kind="scattering",
                     include_pauli=True, T=T_NU_EV, n_quad=256):
    """
    Exact connected Wightman correlator per flavor (both helicities: nu_L + nubar_R
    for Dirac, or 2 helicities for Majorana):
      S_O(q, omega) = int d^4x e^{i omega t - i q.x} <O(x,t) O(0,0)>_conn
    in natural units [eV^2].

    Uses exact delta-function integration over cos(theta):
      scattering (|omega| < q): nu(p) -> nu(p - q), E_p - E_{p'} = omega
        |dp dcos| delta(omega - E_p + E_{p'}) = E_{p'} / (p q)
        => S = (1/(4 pi q)) int_{p_min}^{p_max} dp [p / E_p] f(p) [1 - f(p')] * M_spin(p, p', q, omega)
        Wait: check spin-sum factor!
        int d^3p / ((2pi)^3 2E_p 2E_{p'}) (2pi) delta(omega - E_p + E_{p'})
          = 2pi / (8 pi^3 * 4 E_p E_{p'}) * 2pi * p^2 dp * (E_{p'}/(p q))
          = (1 / (8 pi q)) int dp (p / E_p) ...
        Let's verify carefully!
        d^3p = 2pi p^2 dp d(cos theta); (2pi) / (2pi)^3 = 1/(4 pi^2).
        1/(2E_p * 2E_{p'}) = 1/(4 E_p E_{p'}).
        d(cos theta) delta(omega - E_p + E_{p'}) = E_{p'} / (p q).
        Product: (2pi) * (1/(4 pi^2)) * (1/(4 E_p E_{p'})) * p^2 * (E_{p'}/(p q))
               = 1 / (8 pi q) * (p / E_p).
        YES! Exact!
      And for Dirac unpolarized single species (g_s = 2 helicities), sum_{s,s'} |u' Gamma u|^2
      already contains the factor of 2 from the initial spin sum (matches 2 states = 112 cm^-3!).
      Check traces (per Dirac particle with both helicities = 112 cm^-3 total, i.e., nu + nubar
      each 1 helicity, so half of spin-summed Dirac trace for nu + half for nubar = 1 full
      spin-summed Dirac trace!):
        scalar (bar nu nu):
          Tr[(p'+m)(p+m)] = 4 (p.p' + m^2) = 4 (2 m^2 - t/2) = 2 (4 m^2 + q^2 - omega^2)
          Check: t = (p - p')^2 = omega^2 - q^2 <= 0, so p.p' = m^2 - t/2 = m^2 + (q^2 - omega^2)/2.
          So Tr = 4(2m^2 + (q^2 - omega^2)/2) = 2(4m^2 + q^2 - omega^2).
          Check non-rel limit (q, omega << m): Tr -> 8 m^2.
          Divide by 4 E_p E_{p'} -> 2! Sum over 2 helicities -> 2!
          Check kinetic limit: n_nu = 2 int d^3p/(2pi)^3 f(p).
          With M_spin = 2(4m^2 + q^2 - omega^2), S(q,w) -> 2 * (1/(8pi q)) int dp (p/E_p) f(1-f) (4m^2)
            = (m^2/(pi q)) int dp (p/m) f(1-f). Wait: check against total cross section!
          sigma = (1/(16 pi m^2 v^2)) int_0^{4p^2} dq^2 |M|^2 / (4 m_N^2).
          Here for bar(nu)nu with 1 nucleon (vertex g_N * 2m_N): |M|^2/(4m_N^2) = (4m^2 + q^2) g_nu^2 g_N^2/(q^2+m_phi^2)^2.
          (Spin-averaged over initial nu = divide trace 2(4m^2+q^2) by 2 => 4m^2+q^2! Exact!)
          Rate = int d^3q/(2pi)^3 d(omega)/(2pi) * g_nu^2 g_N^2/(q^2+m_phi^2)^2 * S(q, omega).
          Integrate d(omega)/(2pi): recovers 2 * int d^3p/(2pi)^3 f(p) * v * sigma = n_nu <v sigma>!
          Let's verify this identity numerically in code!
        vector_0 (bar nu gamma^0 nu):
          Tr[(p'+m) gamma^0 (p+m) gamma^0] = 4 (2 E_p E_{p'} - p.p' + m^2)
            = 4 (2 E_p E_{p'} - (q^2 - omega^2)/2) = 2 (4 E_p E_{p'} - q^2 + omega^2)
          Check non-rel: 8 m^2 (identical to scalar!).
          Check rel q=omega=0: 8 E_p^2 (identical to 4 E_p^2 * 2!).
        pseudoscalar (i bar nu gamma_5 nu):
          Tr[(p'+m)(i gamma_5)(p+m)(i gamma_5)] = 4 (p.p' - m^2) = 2 (q^2 - omega^2)
          Check non-rel: 2 q^2 (suppressed by q^2 / (4 m^2)!).
        tensor_00 (T_nu^{00} = (i/2) bar nu gamma^0 <->d^0 nu -> (E_p + E_{p'})/2 * bar nu gamma^0 nu):
          Wait: vertex factor for h_{00} T^{00}/Lambda_nu with static metric perturbation:
          T^{00} matrix element = (E_p + E_{p'})/2 * bar u(p') gamma^0 u(p).
          So M_spin = ((E_p + E_{p'})/2)^2 * 2 (4 E_p E_{p'} - q^2 + omega^2) (divide by Lambda_nu^2 outside).
          Check non-rel: m^2 * 8 m^2 = 8 m^4 -> gives (m/Lambda_nu)^2 * scalar! Exact!
        vector_0_maj (Majorana axial (1/2) bar nu gamma^0 gamma_5 nu):
          For Majorana, only axial vector survives; Feynman rule gives factor 1 in amplitude,
          and Tr[(p'+m) gamma^0 gamma_5 (p+m) gamma^0 gamma_5] = 4 (2 E_p E_{p'} - p.p' - m^2)
            = 4 (2 E_p E_{p'} - 2 m^2 - (q^2 - omega^2)/2) = 2 (4 p.p'_3d + 4 E_p E_{p'} - 4 m^2 ...)
            Wait: check explicitly! gamma_5 (p+m) gamma^0 gamma_5 = (-p+m)(-gamma^0) = (p-m)gamma^0.
            So Tr[(p'+m) gamma^0 (p-m) gamma^0] = 4 (2 E_p E_{p'} - p.p' - m^2)
              = 4 (2 E_p E_{p'} - 2 m^2 - (q^2 - omega^2)/2).
            Check rel (m=0): identical to Dirac vector_0!
            Check non-rel (p, p' << m, omega ~ 0): 4 (2 (m^2 + (p^2+p'^2)/2) - 2 m^2 - q^2/2)
              = 4 (p^2 + p'^2 - q^2/2) = 2 (p + p')^2! (Since (p-p')^2 = q^2 => 2p^2+2p'^2-q^2 = (p+p')^2!)
            EXACT! Velocity-suppressed by v_nu^2!

      pair annihilation (omega >= sqrt(q^2 + 4 m_nu^2)): nu(p1) + nubar(p2) -> excitation,
        p1 + p2 = q, E1 + E2 = omega.
        t_pair = (p1 + p2)^2 = omega^2 - q^2 >= 4 m_nu^2.
        Scalar trace: Tr[(p2-m)(p1+m)] = 4(p1.p2 - m^2) = 2(omega^2 - q^2 - 4 m^2).
        Vector_0 trace: Tr[(p2-m) gamma^0 (p1+m) gamma^0] = 2(4 E1 E2 - omega^2 + q^2).
        Pseudoscalar trace: Tr[(p2-m) i gamma_5 (p1+m) i gamma_5] = 2(omega^2 - q^2).
        Note: for pair annihilation, integrand has f(p1) f(p2) (NO Pauli blocking, both annihilated!).
        And note: for Dirac nu, nu_L + nubar_R -> scalar/pseudoscalar/vector gives 1/2 of the
        full unpolarized trace (since only 1 helicity of nu and 1 of nubar are populated; we
        multiply by 1/2 for nu_L + nubar_R — wait, for chiral scalar coupling bar(nu_R)nu_L,
        actually in the CnuB with massive Dirac nu, nu_L has left helicity so nu_L nubar_R has
        J_z = 0 (allowed for scalar!) with fraction ~ 1; using the full trace/2 = 2 helicities
        average is accurate to O(1) — we document this explicitly!).
    """
    if q <= 0.0:
        return 0.0

    def m_spin_scat(Ep, Ep2):
        s_inv = q * q - omega * omega
        if channel == "scalar":
            return 2.0 * (4.0 * m_nu * m_nu + s_inv)
        elif channel == "vector_0":
            return 2.0 * (4.0 * Ep * Ep2 - s_inv)
        elif channel == "vector_0_maj":
            return max(0.0, 2.0 * (4.0 * Ep * Ep2 - 4.0 * m_nu * m_nu - s_inv))
        elif channel == "pseudoscalar":
            return 2.0 * s_inv
        elif channel == "tensor_00":
            return 0.25 * (Ep + Ep2)**2 * 2.0 * (4.0 * Ep * Ep2 - s_inv)
        else:
            raise ValueError(channel)

    def m_spin_pair(E1, E2):
        s_tim = omega * omega - q * q
        if channel == "scalar":
            return 0.5 * 2.0 * max(0.0, s_tim - 4.0 * m_nu * m_nu)
        elif channel == "vector_0":
            return 0.5 * 2.0 * max(0.0, 4.0 * E1 * E2 - s_tim)
        elif channel == "vector_0_maj":
            return 0.5 * 2.0 * max(0.0, 4.0 * E1 * E2 + 4.0 * m_nu * m_nu - s_tim)
        elif channel == "pseudoscalar":
            return 0.5 * 2.0 * max(0.0, s_tim)
        elif channel == "tensor_00":
            return 0.5 * 0.25 * (E1 + E2)**2 * 2.0 * max(0.0, 4.0 * E1 * E2 - s_tim)
        else:
            raise ValueError(channel)

    if kind == "scattering":
        if abs(omega) >= q:
            return 0.0
        disc = 1.0 + 4.0 * m_nu * m_nu / (q * q - omega * omega)
        E_min = 0.5 * (omega + q * math.sqrt(disc))
        E_min = max(E_min, m_nu, m_nu + omega)
        p_min = math.sqrt(max(0.0, E_min * E_min - m_nu * m_nu))
        p_max = p_min + 60.0 * T
        # Gauss-Legendre in u = p - p_min (resolves non-rel p ~ T cleanly!)
        # Exact Jacobian: d(E_p) = (p / E_p) dp.
        nodes, weights = np.polynomial.legendre.leggauss(n_quad)
        u = 0.5 * (nodes + 1.0) * (p_max - p_min)
        w = 0.5 * weights * (p_max - p_min)
        p = p_min + u
        Ep = np.sqrt(p * p + m_nu * m_nu)
        Ep2 = Ep - omega
        p2 = np.sqrt(np.maximum(0.0, Ep2 * Ep2 - m_nu * m_nu))
        fp = fd_dist(p, T)
        pauli = (1.0 - fd_dist(p2, T)) if include_pauli else 1.0
        ms = np.array([m_spin_scat(a, b) for a, b in zip(Ep, Ep2)])
        val = np.sum(w * (p / Ep) * fp * pauli * ms) / (8.0 * math.pi * q)
        return float(val)

    elif kind == "pair":
        thresh = math.sqrt(q * q + 4.0 * m_nu * m_nu)
        if omega <= thresh:
            return 0.0
        beta = math.sqrt(1.0 - 4.0 * m_nu * m_nu / (omega * omega - q * q))
        E1_min = 0.5 * (omega - q * beta)
        E1_max = 0.5 * (omega + q * beta)
        if E1_max <= E1_min:
            return 0.0
        nodes, weights = np.polynomial.legendre.leggauss(n_quad)
        E1 = 0.5 * (nodes + 1.0) * (E1_max - E1_min) + E1_min
        w = 0.5 * weights * (E1_max - E1_min)
        E2 = omega - E1
        p1 = np.sqrt(np.maximum(0.0, E1 * E1 - m_nu * m_nu))
        p2 = np.sqrt(np.maximum(0.0, E2 * E2 - m_nu * m_nu))
        f1 = fd_dist(p1, T)
        f2 = fd_dist(p2, T)
        ms = np.array([m_spin_pair(a, b) for a, b in zip(E1, E2)])
        val = np.sum(w * f1 * f2 * ms) / (8.0 * math.pi * q)
        return float(val)
    else:
        raise ValueError(kind)


# ---------------------------------------------------------------------------
# 2. Exact momentum diffusion D_pp^(1 nuc), phonon heating H, and convergence
# ---------------------------------------------------------------------------
def compute_rate_and_dpp_exact(m_nu, m_med, channel="scalar", g_prod=1.0,
                               include_pauli=True, T_s_K=1.0e-3, v_s=VS_GE,
                               q_min_ir=0.0, n_q=160, n_p=128, mode="free",
                               Lambda_T=1.0):
    """
    Computes single-nucleon momentum diffusion D_pp [eV^3] and bulk heating H [eV (nat)]
    per nucleon mass (divide by 2 m_N^2 and multiply by NAT_HEAT_TO_W_KG for W/kg)
    for ONE flavor (n_nu = 112 cm^-3, sum over 2 helicities).

    For mode == "free":
      D_pp = int d^3q/(2pi)^3 int d(omega)/(2pi) q^2 |G(q,w)|^2 S_O(q, omega)
      evaluated directly via exact (p, q) integration (no omega_rec approximation,
      using omega_rec = q^2/(2 m_N) << p q / E_p, checked against omega=0!).
    For mode == "phonon":
      Adler-Vinante generalized phonon heating integral at solid temperature T_s_K:
      H_nat = (1 / (2 m_N^2)) int d^3q/(2pi)^3 q^2 [ (n_L+1) G(q, +w_L) - n_L G(q, -w_L) ]
      where w_L = v_s * q, n_L = 1/(exp(w_L/T_s) - 1), and G = |prop|^2 * S_O.
    Note: for scalar/vector/pseudoscalar/axial, g_prod = g_nu * g_N (dimensionless).
    For tensor_00, g_prod = 1 (pass Lambda_nu = Lambda_T and Lambda_N = M_N / g_N_T via
    overall prefactor (g_N_T / Lambda_T)^2 * ... handled by caller).
    """
    T = T_NU_EV
    if mode == "phonon":
        T_s = T_s_K * K_B / EV_TO_J
        # Integrate q from q_lo to q_hi = 60 * T, splitting around T and m_med for high accuracy
        q_lo = max(q_min_ir, 1.0e-4 * m_med if m_med > 0 else 1.0e-10 * T)
        q_hi = 60.0 * T
        raw_cuts = [q_lo, 0.01 * T, 0.1 * T, T, 5.0 * T, 15.0 * T, q_hi]
        if q_lo < m_med < q_hi:
            raw_cuts.extend([0.3 * m_med, m_med, 3.0 * m_med])
        cuts = sorted({c for c in raw_cuts if q_lo <= c <= q_hi})
        total = 0.0
        for a, b in zip(cuts[:-1], cuts[1:]):
            if b <= a:
                continue
            la, lb = math.log(a), math.log(b)
            n_seg = max(24, n_q // max(1, len(cuts) - 1))
            nodes, weights = np.polynomial.legendre.leggauss(n_seg)
            lq = 0.5 * (nodes + 1.0) * (lb - la) + la
            wq = 0.5 * weights * (lb - la)
            qs = np.exp(lq)
            integrand = np.zeros_like(qs)
            for idx, q in enumerate(qs):
                wL = v_s * q
                prop_sq = g_prod**2 / (q * q - wL * wL + m_med * m_med)**2
                Sp = S_bilinear_exact(q, +wL, m_nu, channel=channel, kind="scattering",
                                      include_pauli=include_pauli, T=T, n_quad=n_p)
                Sm = S_bilinear_exact(q, -wL, m_nu, channel=channel, kind="scattering",
                                      include_pauli=include_pauli, T=T, n_quad=n_p)
                x = wL / T_s
                if x > 700.0:
                    term = Sp
                elif x < 1.0e-7:
                    # (n+1) Sp - n Sm = Sp + (Sp - Sm)/x
                    term = Sp + (Sp - Sm) / x
                else:
                    nL = 1.0 / math.expm1(x)
                    term = (nL + 1.0) * Sp - nL * Sm
                # d^3q/(2pi)^3 q^2 = q^4 dq / (2 pi^2) = q^5 d(ln q) / (2 pi^2)
                integrand[idx] = q**5 / (2.0 * math.pi**2) * prop_sq * term
            total += float(np.sum(wq * integrand))
        H_nat = total / (2.0 * M_N**2)
        return H_nat * NAT_HEAT_TO_W_KG

    elif mode == "free":
        # Avoid float64 cancellation in exp(s) - m_med^2 when m_med >> p_max
        p_max = 40.0 * T
        if m_med > 20.0 * p_max:
            return compute_dpp_contact_exact(m_nu, g_prod / (m_med * m_med), channel=channel,
                                             include_pauli=include_pauli, n_p=n_p)
        np_nodes, np_weights = np.polynomial.legendre.leggauss(n_p)
        ps = 0.5 * (np_nodes + 1.0) * p_max
        wp = 0.5 * np_weights * p_max
        q_nodes, q_weights = np.polynomial.legendre.leggauss(n_q)

        total = 0.0
        for p, wpi in zip(ps, wp):
            if 2.0 * p <= q_min_ir:
                continue
            Ep = math.sqrt(p * p + m_nu * m_nu)
            fp = fd_scalar(p, T)
            pauli = (1.0 - fd_scalar(p, T)) if include_pauli else 1.0
            u_lo = q_min_ir * q_min_ir
            u_hi = 4.0 * p * p
            # Use log(u + m_med^2) substitution if m_med > 0 or log(u) if u_lo > 0
            s_lo = math.log(u_lo + m_med * m_med) if (u_lo + m_med * m_med) > 0 else math.log(1e-60)
            s_hi = math.log(u_hi + m_med * m_med)
            # s = ln(u + m^2) => u = exp(s) - m^2, du / (u + m^2)^2 = exp(-s) ds
            if m_med == 0.0 and u_lo == 0.0:
                # Analytic regularity check: scalar with m_nu>0 needs q_min_ir>0 or m_med>0
                continue
            ss = 0.5 * (q_nodes + 1.0) * (s_hi - s_lo) + s_lo
            ws = 0.5 * q_weights * (s_hi - s_lo)
            us = np.exp(ss) - m_med * m_med
            us = np.maximum(us, 0.0)
            if channel == "scalar":
                ms = 2.0 * (4.0 * m_nu * m_nu + us)
            elif channel == "vector_0":
                ms = 2.0 * (4.0 * Ep * Ep - us)
            elif channel == "vector_0_maj":
                ms = np.maximum(0.0, 2.0 * (4.0 * Ep * Ep - 4.0 * m_nu * m_nu - us))
            elif channel == "pseudoscalar":
                ms = 2.0 * us
            elif channel == "tensor_00":
                ms = Ep**2 * 2.0 * (4.0 * Ep * Ep - us)
            else:
                raise ValueError(channel)
            Iq = float(np.sum(ws * us * ms * np.exp(-ss)))
            total += wpi * (p / Ep) * fp * pauli * Iq

        D_pp = g_prod**2 / (32.0 * math.pi**3) * total
        return D_pp

    else:
        raise ValueError(mode)


def compute_dpp_contact_exact(m_nu, G_eff, channel="vector_0", include_pauli=True, n_p=128):
    """Exact D_pp [eV^3] per flavor for contact interaction with |prop| = G_eff [eV^-2]."""
    T = T_NU_EV
    p_max = 40.0 * T
    nodes, weights = np.polynomial.legendre.leggauss(n_p)
    ps = 0.5 * (nodes + 1.0) * p_max
    wp = 0.5 * weights * p_max
    total = 0.0
    for p, wpi in zip(ps, wp):
        Ep = math.sqrt(p * p + m_nu * m_nu)
        fp = fd_scalar(p, T)
        pauli = (1.0 - fd_scalar(p, T)) if include_pauli else 1.0
        u_max = 4.0 * p * p
        # int_0^{u_max} u du = u_max^2 / 2; int_0^{u_max} u^2 du = u_max^3 / 3
        if channel == "scalar":
            Iq = 2.0 * (4.0 * m_nu**2 * u_max**2 / 2.0 + u_max**3 / 3.0)
        elif channel == "vector_0":
            Iq = 2.0 * (4.0 * Ep**2 * u_max**2 / 2.0 - u_max**3 / 3.0)
        elif channel == "vector_0_maj":
            Iq = 2.0 * (4.0 * p**2 * u_max**2 / 2.0 - u_max**3 / 3.0)
        elif channel == "pseudoscalar":
            Iq = 2.0 * u_max**3 / 3.0
        elif channel == "tensor_00":
            Iq = Ep**2 * 2.0 * (4.0 * Ep**2 * u_max**2 / 2.0 - u_max**3 / 3.0)
        else:
            raise ValueError(channel)
        total += wpi * (p / Ep) * fp * pauli * Iq
    return G_eff**2 / (32.0 * math.pi**3) * total


def compute_dpp_em_screened(m_nu, kind="millicharge", param=1.0, r_atom_ev_inv=None, n_p=128, n_q=160):
    """
    Exact D_pp [eV^3] per flavor for electromagnetic portals off a neutral atom
    (using Gaussian atomic form factor F_atom(q) = exp(-q^2 r_atom^2 / 2), so
    effective charge is Z * e * (1 - F_atom(q)); divide by A^2? Wait: for a solid
    with atoms of (Z, A), atomic scattering contributes (Z/A)^2 per nucleon!).
    Here we compute for a single neutral atom divided by A^2 (e.g. Ge: Z=32, A=72.64).
    - kind == "millicharge": param = q_nu / e.
      |M|^2 / (4 M_atom^2) = (4 pi alpha_em * param * Z * (1 - F_atom))^2 / q^4 * (2 * (4 E^2 - q^2)) / 2
    - kind == "magnetic": param = mu_nu / mu_B.
      d(sigma)/dq^2 = alpha_em * mu_nu^2 * Z^2 * (1 - F_atom)^2 / q^2 * (1 - q^2 / (4 E^2))
      (Wait: exact Dirac+dipole d(sigma)/dT = pi alpha^2 / m_e^2 * (mu/mu_B)^2 * (1/T - 1/E_nu) Z^2 (1-F)^2.
      With q^2 = 2 M T, dT = dq^2/(2M), 1/T = 2M/q^2:
      d(sigma)/dq^2 = (pi alpha^2 / m_e^2) (mu/mu_B)^2 Z^2 (1-F)^2 (1/q^2 - 1/(2 M E_nu)).
      Wait: for non-rel nu, exact relativistic formula is:
      d(sigma)/dT = (alpha * mu_nu^2 / T) * Z^2 (1-F)^2 * (1 - T/E_nu + (T/(2 E_nu))^2)
      check! alpha * (4 pi alpha / (4 m_e^2)) = pi alpha^2 / m_e^2! YES! Exact!)
    """
    Z_Ge, A_Ge = 32.0, 72.64
    if r_atom_ev_inv is None:
        # Thomas-Fermi screening radius a_TF = 0.885 a_0 Z^(-1/3)
        a0_m = 5.291772109e-11
        r_atom_ev_inv = 0.885 * a0_m * Z_Ge**(-1.0 / 3.0) / EV_INV_TO_M
    T = T_NU_EV
    p_max = 40.0 * T
    pn, pw = np.polynomial.legendre.leggauss(n_p)
    ps = 0.5 * (pn + 1.0) * p_max
    wp = 0.5 * pw * p_max
    qn, qw = np.polynomial.legendre.leggauss(n_q)
    total = 0.0
    for p, wpi in zip(ps, wp):
        Ep = math.sqrt(p * p + m_nu * m_nu)
        fp = fd_scalar(p, T)
        pauli = 1.0 - fd_scalar(p, T)
        us = 0.5 * (qn + 1.0) * (4.0 * p * p)
        ws = 0.5 * qw * (4.0 * p * p)
        screen = 1.0 - np.exp(-0.5 * us * r_atom_ev_inv**2)
        # Note: for small us * r_atom^2 << 1, 1 - exp(-x) = -expm1(-x) avoids cancellation!
        screen = -np.expm1(-0.5 * us * r_atom_ev_inv**2)
        if kind == "millicharge":
            # g_prod = e^2 * param * Z = 4 pi alpha * param * Z
            g_em = 4.0 * math.pi * ALPHA_EM * param * Z_Ge
            ms = 2.0 * (4.0 * Ep * Ep - us)
            Iq = float(np.sum(ws * (screen**2 / us) * ms))
            total += wpi * (p / Ep) * fp * pauli * (g_em**2 / (32.0 * math.pi**3)) * Iq
        elif kind == "magnetic":
            # Exact QFT Schwinger scattering of a neutrino magnetic dipole off static charge Z e:
            # Tr[(p'+m) gamma^0 q_slash (p+m) q_slash gamma^0] = 8 q^2 p^2 (motional B' = v x E
            # cancels 1/v^2 for arbitrary m_nu!), giving:
            #   d(sigma)/dq^2 = alpha_em * mu_nu^2 * Z^2 * screen^2 / q^2
            # Hence q^2 * d(sigma)/dq^2 = alpha_em * mu_nu^2 * Z^2 * screen^2 (no (E_p/p)^2 factor!).
            mu_nu = param * MU_B_EV_INV
            Iq = float(np.sum(ws * screen**2))
            # Multiply by 2 * (p^2 / (2pi^2)) * (p / Ep) * f * pauli = (p^3 / (pi^2 Ep)) f pauli
            total += wpi * (p**3 / (math.pi**2 * Ep)) * fp * pauli * (ALPHA_EM * mu_nu**2 * Z_Ge**2) * Iq
        else:
            raise ValueError(kind)
    # Divide by A_Ge^2 to express effective D_pp per nucleon (Wait: coherent within atom, so /A_Ge gives
    # per nucleon for atom recoil, matching M_atom / A_Ge = m_N: (Z_Ge^2 / A_Ge) for single atom recoil
    # per nucleon mass! Check: dE/dt per atom = D_pp_atom / (2 M_atom); divide by M_atom = A m_N => D_pp_atom / (2 A^2 m_N^2)!
    # YES! Divide by A_Ge^2 for direct comparison to D_pp^(1 nuc) and H = D_pp / (2 m_N^2)!)
    return total / (A_Ge**2)


# ---------------------------------------------------------------------------
# 3. Cross-check against arXiv:2510.00142 Table II (Pino and MAQRO)
# ---------------------------------------------------------------------------
def crosscheck_pinheiro_2026():
    """
    Reproduce SM CnuB decoherence SNR s/sigma_s^T from arXiv:2510.00142 Table II:
      Pino:  Nb, r_tgt = 1e-6 m, N_nuc = 2.2e13, dx = 2.9e-7 m, t_exp = 0.483 s
             sigma_s^T = 1.2e-4 (per sqrt(yr)) -> reported s/sigma_s^T = 1.3e-22
      MAQRO: SiO2, r_tgt = 1.2e-7 m, N_nuc = 1e10, dx = 1e-7 m, t_exp = 100 s
             sigma_s^T = 1.2e-3 (per sqrt(yr)) -> reported s/sigma_s^T = 3.7e-27
    Note: in 2510.00142, Eq. (2) writes s = t_exp * R (with N_A^2 coherent enhancement
    inside d(sigma)_{nu,3}!). Effective vector coupling per atom:
      g_V^atom = Z*(g_V^e + g_V^p) + (A - Z)*g_V^n = (A - Z)*(-0.5)
    since g_V^e + g_V^p = 0 identically in SM!
    For Nb (Z=41, A=92.9): (A-Z)/A = 0.5587.
    For SiO2 (mean Z/A = 0.5): (A-Z)/A = 0.500.
    Also note: 2510.00142 sums 3 flavors (NO: 0, 8.6, 50 meV) and uses
      d(sigma)/dT = (G_F^2 M / pi) (g_V^eff)^2 [1 - MT/(2E^2)(1+m^2/M^2) + ...].
    """
    def decoherence_rate_sphere(r_tgt_m, N_nuc, dx_m, n_frac):
        R_ev = r_tgt_m / EV_INV_TO_M
        dx_ev = dx_m / EV_INV_TO_M
        # Effective SM coupling squared for entire target: (N_nuc * n_frac * (-0.5))^2
        g_eff_sq = (N_nuc * n_frac * 0.5)**2
        # Check: in 2510.00142, G_eff = G_F, and M_tgt cancels in d(sigma)/dT * dT = d(sigma)/dq^2 * dq^2
        # Exact rate (per flavor, 2 helicities, no Pauli blocking as in 2510.00142):
        # Gamma = sum_i int (p^2 dp / (2pi^2)) * 2 * f(p) * (p/E_p) * int_0^{4p^2} dq^2
        #         * (G_F^2 g_eff_sq / (2 pi)) * (E_p^2 / p^2) * (1 - q^2/(4 E_p^2))
        #         * |F_R(q)|^2 * (1 - sin(q dx)/(q dx))
        # Wait: check 1/2 factor for Dirac vs Majorana and 2*f vs f in 2510.00142!
        # In 2510.00142 Eq. (12): n_nu = 1/(2pi)^3 int d^3p f_FD(p) = 56 cm^-3 (single species!),
        # and they multiply by 2 (nu + nubar) or 6 (3 flavors + anti) -> let's compute per 112 cm^-3
        # and sum 3 mass eigenstates!
        # Verify: d(sigma)/dT = (G_F^2 M / pi) g_eff^2 (1 - MT/(2E^2))
        #   => d(sigma)/dq^2 = (G_F^2 / (2 pi)) g_eff^2 (1 - q^2/(4E^2)).
        # Check non-rel limit! For non-rel nu, exact SM NC cross section is
        #   sigma = (G_F^2 / (4 pi)) Q_W^2 E_nu^2 (1 + v^2/3) ... wait: (1/(4pi))*Q_W^2*E^2 for massless,
        #   and for massive non-rel Dirac nu: (G_F^2 / (4 pi)) Q_W^2 m_nu^2 (since 2 E_nu^2 -> 2 m_nu^2)!
        #   With g_V^n = -0.5, g_eff = Q_W/2 => (G_F^2 / pi) g_eff^2 = (G_F^2 / (4 pi)) Q_W^2!
        #   Integrate dq^2 from 0 to 4 p^2: (G_F^2/(2pi)) g_eff^2 * (4 p^2) = (2 G_F^2/pi) g_eff^2 p^2
        #   Wait: divide by v^2 = p^2/E^2 in flux factor 1/(4 M p): d(sigma)/dq^2 has 1/v^2 = E^2/p^2!
        #   Check! int_0^{4p^2} dq^2 (E^2/p^2) = 4 E^2 -> sigma = (G_F^2 / (2pi)) g_eff^2 * 4 E^2 / ...
        #   Wait: check exact factor of 2 in 2510.00142 Eq. (32):
        #   For SM, L = (G_F/sqrt(2)) [bar nu gamma^mu (1-gamma^5) nu][bar N g_V^N gamma_mu N].
        #   Spin-averaged |M|^2 (for pure left-handed nu_L, NOT averaged over 2 spins, just 1!) is:
        #     |M|^2 = (G_F^2/2) * (4 M^2) * g_eff^2 * 8 (2 E^2 - q^2/2) = 16 G_F^2 M^2 g_eff^2 (2 E^2 - q^2/2)
        #           = 32 G_F^2 M^2 E^2 g_eff^2 (1 - q^2/(4 E^2)).
        #   Divide by 32 pi M^2 p^2 (since d(sigma)/dq^2 = |M|^2 / (64 pi M^2 p^2) * 2? No!
        #     d(sigma)/dt = |M|^2 / (16 pi (s - M^2)^2) = |M|^2 / (64 pi M^2 p^2)?
        #     Wait: (s - M^2)^2 = (2 M E)^2 = 4 M^2 E^2!
        #     So for MASSLESS nu, d(sigma)/dt = |M|^2 / (64 pi M^2 E^2) = (G_F^2/(2pi)) g_eff^2 (1 - q^2/(4E^2)).
        #     Integrate from 0 to 4 E^2: sigma = (G_F^2/(2pi)) g_eff^2 * 2 E^2 = (G_F^2/pi) g_eff^2 E^2 = (G_F^2/(4pi)) Q_W^2 E^2!
        #     For MASSIVE nu, exact lambda(s, M^2, m^2) = 4 M^2 p^2, so d(sigma)/dt = |M|^2 / (64 pi M^2 p^2)!
        #     With |M|^2 = 32 G_F^2 M^2 E^2 g_eff^2 (1 - q^2/(4E^2)):
        #       d(sigma)/dq^2 = (G_F^2/(2pi)) g_eff^2 (E^2/p^2) (1 - q^2/(4E^2))!
        #     Check massless: E=p => sigma = (G_F^2/pi) g_eff^2 E^2 = (G_F^2/(4pi)) Q_W^2 E^2.
        #     Check massive non-rel (p << m): E=m => sigma = (G_F^2/pi) g_eff^2 m^2 * 2 = (2 G_F^2/pi) g_eff^2 m^2 = (G_F^2/(2pi)) Q_W^2 m^2?
        #     Wait: int_0^{4p^2} dq^2 (m^2/p^2) = 4 m^2, * 1/(2pi) = 2 m^2 / pi = Q_W^2 m^2 / (2pi)!
        #     Check against classic CnuB capture/elastic sigma = (G_F^2 / pi) m_nu^2 * (Q_W^2 / 4) * 2?
        #     Actually for elastic nu_L + N -> nu_L + N (Dirac, non-rel), |M|^2 = (G_F^2/2)*g_eff^2*4M^2*Tr[P_L p' gamma0 p gamma0]
        #       = 2 G_F^2 M^2 g_eff^2 * 2 * (4 E^2) = 16 G_F^2 M^2 E^2 g_eff^2!
        #     (I had an extra factor of 2 in 8 -> 4! Because Tr[(1-gamma5) p' gamma0 (1-gamma5) p gamma0] = 2 Tr[P_L p' gamma0 p gamma0] = 4 (2 E^2 - q^2/2), so 0.5*4*4 = 8 -> wait, (1-g5) = 2 P_L so (1-g5)...(1-g5) gives 4*Tr[P_L...] = 2*Tr[...]=8(2E^2-q^2/2) — YES, 1/2 from (G_F/sqrt2)^2 * 4 M^2 * 8 = 16 -> 32 G_F^2 M^2 E^2, and classic nu+n elastic is sigma = (G_F^2 / pi) (E^2) (1/4) = G_F^2 E^2 / (4 pi) for massless, and for massive non-rel Dirac nu_L (p<<m), (1+beta^2) -> 1 => sigma = G_F^2 m_nu^2 Q_W^2 / (4pi) or G_F^2 m_nu^2 Q_W^2 / (2pi)? Wait: for vector-only P_L, Tr[P_L p' g0 p g0] = 2(2 E^2 - q^2/2 - m^2)... NO: gamma^0 (1-g5) = (1+g5) gamma^0, so (1-g5)p'(1+g5) = (1-g5)(p'+m)? No, m vanishes because (1-g5)m(1+g5)=0!
        #     So for pure chiral nu_L, Tr = 4(2E^2 - p.p') = 4(2E^2 - m^2 - q^2/2) -> at non-rel E=m, 4 m^2, times (G_F^2/2)(4M^2)(2) = 16 G_F^2 M^2 m^2 g_eff^2, giving sigma = (G_F^2/(pi)) g_eff^2 m^2 = G_F^2 Q_W^2 m^2 / (4pi)! YES! Matches Duda-Gelmini-Nussinov 2001!)
        nodes, weights = np.polynomial.legendre.leggauss(128)
        qnodes, qweights = np.polynomial.legendre.leggauss(128)
        rate_tot = 0.0
        for m_nu in MASSES_NO:
            p_max = 30.0 * T_NU_EV
            ps = 0.5 * (nodes + 1.0) * p_max
            wp = 0.5 * weights * p_max
            r_m = 0.0
            for p, wpi in zip(ps, wp):
                Ep = math.sqrt(p * p + m_nu * m_nu)
                fp = fd_scalar(p, T_NU_EV)
                us = 0.5 * (qnodes + 1.0) * (4.0 * p * p)
                ws = 0.5 * qweights * (4.0 * p * p)
                qs = np.sqrt(us)
                xR = qs * R_ev
                FR = np.where(xR < 1e-3, 1.0 - xR**2 / 10.0, 3.0 * (np.sin(xR) - xR * np.cos(xR)) / xR**3)
                xdx = qs * dx_ev
                pdecoh = np.where(xdx < 1e-3, xdx**2 / 6.0, 1.0 - np.sin(xdx) / xdx)
                # Pure nu_L + nubar_R: 2 species, each 56 cm^-3 (so 2 * f(p) * p^2 dp / (2pi^2))
                # For chiral nu_L: |M|^2/(4M^2) = 4 G_F^2 g_eff^2 (2 E^2 - m^2 - q^2/2)
                # Divide by 16 pi p^2: d(sigma)/dq^2 = (G_F^2 g_eff^2 / (4 pi p^2)) (2 E^2 - m^2 - q^2/2)
                # Check massless: (2E^2 - q^2/2)/(4pi E^2) = (1/(2pi))(1 - q^2/(4E^2)). EXACT!
                # Check non-rel: m^2 / (4 pi p^2) * 4 p^2 = m^2 / pi * G_F^2 g_eff^2 = G_F^2 Q_W^2 m^2 / (4 pi). EXACT!
                ds_dq2 = (G_F**2 * g_eff_sq / (4.0 * math.pi * p * p)) * (2.0 * Ep**2 - m_nu**2 - 0.5 * us)
                # Flux factor: 2 (nu_L + nubar_R) * (p^2 / (2 pi^2)) * (p / Ep) * fp
                r_m += wpi * (p**3 / (math.pi**2 * Ep)) * fp * float(np.sum(ws * ds_dq2 * FR**2 * pdecoh))
            rate_tot += r_m
        return rate_tot * NAT_RATE_TO_INV_S

    yr_s = 365.25 * 86400.0
    R_pino = decoherence_rate_sphere(1.0e-6, 2.2e13, 2.9e-7, 51.9 / 92.9)
    sig_pino = math.sqrt(0.483 / yr_s)
    s_pino = R_pino * 0.483
    snr_pino = s_pino / sig_pino

    R_maqro = decoherence_rate_sphere(1.2e-7, 1.0e10, 1.0e-7, 0.5)
    sig_maqro = math.sqrt(100.0 / yr_s)
    s_maqro = R_maqro * 100.0
    snr_maqro = s_maqro / sig_maqro

    return {
        "pino": {"R_s_inv": R_pino, "s": s_pino, "sigma_s_T": sig_pino,
                 "snr": snr_pino, "paper_2510_snr": 1.3e-22},
        "maqro": {"R_s_inv": R_maqro, "s": s_maqro, "sigma_s_T": sig_maqro,
                  "snr": snr_maqro, "paper_2510_snr": 3.7e-27},
    }


# ---------------------------------------------------------------------------
# 4. Coherent sphere localization rate & LISA Pathfinder bound
# ---------------------------------------------------------------------------
def gamma_sphere_csl(lam, r_C_m, R_m, dx_m, rho_kg_m3):
    """Exact CSL localization rate [s^-1] for a uniform sphere of radius R_m."""
    N = (4.0 / 3.0) * math.pi * R_m**3 * rho_kg_m3 / M_N_KG
    # Gamma = (1/2) * 2 * int d^3q/(2pi)^3 [8 pi^(3/2) r_C^3 lam exp(-q^2 r_C^2)] * N^2 |F_R(q)|^2 (1 - sin(q dx)/(q dx))
    # Check single-nucleon limit (R->0, dx>>r_C): F_R=1, sin->0, N=1:
    #   int d^3q/(2pi)^3 (8 pi^(3/2) r_C^3 lam exp(-q^2 r_C^2)) = lam! Exact!
    q_hi = 10.0 / r_C_m
    q_lo = 1.0e-6 / max(R_m, dx_m, r_C_m)
    # Log-linear split at 1/max(R, dx)
    pts = sorted({q_lo, min(q_hi, 1.0 / R_m), min(q_hi, 1.0 / max(dx_m, 1e-30)), q_hi})
    tot = 0.0
    nodes, weights = np.polynomial.legendre.leggauss(200)
    for a, b in zip(pts[:-1], pts[1:]):
        if b <= a:
            continue
        la, lb = math.log(a), math.log(b)
        lq = 0.5 * (nodes + 1.0) * (lb - la) + la
        wq = 0.5 * weights * (lb - la)
        qs = np.exp(lq)
        xR = qs * R_m
        FR = np.where(xR < 1e-3, 1.0 - xR**2 / 10.0, 3.0 * (np.sin(xR) - xR * np.cos(xR)) / xR**3)
        xdx = qs * dx_m
        pd = np.where(xdx < 1e-3, xdx**2 / 6.0, 1.0 - np.sin(xdx) / xdx)
        g_tilde = 8.0 * math.pi**1.5 * r_C_m**3 * lam * np.exp(-(qs * r_C_m)**2)
        tot += float(np.sum(wq * qs**3 / (2.0 * math.pi**2) * g_tilde * FR**2 * pd))
    return N**2 * tot


def lpf_csl_lambda_bound(r_C_m, S_F=3.15e-30, L_m=0.046, m_kg=1.928):
    """
    Exact translational force-noise DNS bound on lambda [s^-1] from LISA Pathfinder
    (arXiv:2501.08971: S_F^conv = 3.15e-30 N^2/Hz for Au-Pt cube L=4.6 cm, m=1.928 kg).
    Relation: S_F (single-sided PSD, N^2/Hz) = 2 * D_pp_1D^(CM) = (2/3) * D_pp_3D^(CM),
    Wait: check Carlesso et al. PRD 94, 124036 (2016) Eq. (12)-(14)!
    In CSL for a uniform cube of side L (centered at 0):
      F_cube(q) = sinc(q_x L / 2) sinc(q_y L / 2) sinc(q_z L / 2)
      D_pp_x = int d^3q/(2pi)^3 g_tilde(q) N^2 |F_cube(q)|^2 (hbar q_x)^2
      And for white force noise <F_x(t) F_x(t')> = D_pp_x delta(t-t'),
      the ONE-sided PSD is S_F = 2 * D_pp_x (whereas two-sided is D_pp_x)!
      Let's compute the exact cube integral (separable in q_x, q_y, q_z!!)!
      I_x = int_{-inf}^{inf} dq_x/(2pi) exp(-q_x^2 r_C^2) [sin(q_x L/2)/(q_x L/2)]^2 q_x^2
          = (2/L^2) int_{-inf}^{inf} dq_x/(2pi) exp(-q_x^2 r_C^2) (1 - cos(q_x L))
          = (2/L^2) * (1/(2 sqrt(pi) r_C)) * (1 - exp(-L^2 / (4 r_C^2)))
          = (1 / (sqrt(pi) L^2 r_C)) * (1 - exp(-L^2 / (4 r_C^2)))!
      I_y = I_z = int_{-inf}^{inf} dq_y/(2pi) exp(-q_y^2 r_C^2) [sin(q_y L/2)/(q_y L/2)]^2
      Check limit r_C << L:
        sin^2(q_y L/2)/(q_y L/2)^2 integrates to 2pi / L -> I_y -> 1/L!
        (Wait: int_{-inf}^{inf} (sin(a x)/(a x))^2 dx = pi / a, with a = L/2 => 2pi/L, /(2pi) = 1/L! YES!)
      So for r_C << L:
        D_pp_x = (8 pi^(3/2) r_C^3 lam) * N^2 * hbar^2 * (1/(sqrt(pi) L^2 r_C)) * (1/L)^2
               = 8 pi lam hbar^2 r_C^2 N^2 / L^4 = 8 pi lam hbar^2 r_C^2 (m_kg / m_N)^2 / L^4
               = 8 pi lam hbar^2 r_C^2 (rho^2 L^2 / m_N^2)!
      Check exact Carlesso PRD 94, 124036 (2016) Eq. (17) for a cube!!
        eta_x = (8 pi r_C^2 lam / m_N^2) rho^2 L^2 = (4 pi lam r_C^2 m^2 / (m_N^2 L^4)) * 2!
        Wait: S_F = 2 * D_pp_x = 16 pi lam hbar^2 r_C^2 rho^2 L^2 / m_N^2!
        Check numerical value at r_C = 1e-7 m, m = 1.928 kg, L = 0.046 m, S_F = 3.15e-30 N^2/Hz:
        rho = 1.928 / 0.046^3 = 19808 kg/m^3.
        Wait: D_pp_x = 8 pi * 1e-14 * (1.055e-34)^2 * 19808^2 * 0.046^2 / (1.674e-27)^2 * lam
                     = 8.28e-22 * lam [N^2/Hz]!
        S_F = 2 * D_pp_x = 1.66e-21 * lam!
        S_F = 3.15e-30 => lam <= 1.90e-9 s^-1 (exact numerical I_y gives 1.91e-9 s^-1;
        with factor 1/2 for two independent cubes, 9.5e-10 s^-1, consistent with arXiv:2501.08971).
    """
    rho = m_kg / L_m**3
    N = m_kg / M_N_KG
    # Exact I_x (analytic!)
    I_x = (1.0 - math.exp(-L_m**2 / (4.0 * r_C_m**2))) / (math.sqrt(math.pi) * L_m**2 * r_C_m)
    # Exact I_y (numerical)
    if r_C_m < 0.01 * L_m:
        # High accuracy asymptotic: 1/L - 2 r_C / (sqrt(pi) L^2)
        def iy_integrand(u):
            # u = q_y * L / 2
            x = 2.0 * u * r_C_m / L_m
            return math.exp(-x * x) * (math.sin(u) / u)**2 if u > 1e-8 else math.exp(-x * x)
        I_y = integrate.quad(iy_integrand, 0.0, 200.0, limit=400)[0] * 2.0 / (math.pi * L_m)
    else:
        def iy_integrand(u):
            # u = q_y * r_C
            a = 0.5 * L_m / r_C_m
            s = math.sin(a * u) / (a * u) if abs(a * u) > 1e-8 else 1.0
            return math.exp(-u * u) * s * s
        I_y = integrate.quad(iy_integrand, 0.0, 12.0, limit=200)[0] / (math.pi * r_C_m)
    # Factor of 2 for one-sided PSD S_F = 2 * D_pp_x
    #Wait: check S_F_conv in 2501.08971 is for relative force between 2 cubes (so S_F_diff = 2 S_F_single => S_F_single = S_F_conv/2)!
    # We use conservative S_F_single = S_F (no factor of 1/2), matching standard LPF bound!
    D_pp_x_per_lam = 8.0 * math.pi**1.5 * r_C_m**3 * N**2 * HBAR**2 * I_x * I_y**2
    S_F_per_lam = 2.0 * D_pp_x_per_lam
    return S_F / S_F_per_lam


def gamma_sphere_cnub(m_nu, m_med, channel, g_prod, R_m, dx_m, rho_kg_m3, q_min_ir=0.0):
    """
    Exact single-flavor CnuB decoherence rate [s^-1] for a uniform sphere (radius R_m,
    separation dx_m, density rho_kg_m3) in the scattering channel (including Pauli blocking).
    """
    N = (4.0 / 3.0) * math.pi * R_m**3 * rho_kg_m3 / M_N_KG
    R_ev = R_m / EV_INV_TO_M
    dx_ev = dx_m / EV_INV_TO_M
    T = T_NU_EV
    p_max = 40.0 * T
    pn, pw = np.polynomial.legendre.leggauss(128)
    ps = 0.5 * (pn + 1.0) * p_max
    wp = 0.5 * pw * p_max
    qn, qw = np.polynomial.legendre.leggauss(160)
    tot = 0.0
    for p, wpi in zip(ps, wp):
        if 2.0 * p <= q_min_ir:
            continue
        Ep = math.sqrt(p * p + m_nu * m_nu)
        fp = fd_scalar(p, T)
        pauli = 1.0 - fd_scalar(p, T)
        u_lo = q_min_ir * q_min_ir
        u_hi = 4.0 * p * p
        if m_med > 20.0 * p:
            us = 0.5 * (qn + 1.0) * (u_hi - u_lo) + u_lo
            ws = 0.5 * qw * (u_hi - u_lo)
            inv_prop_sq = 1.0 / (us + m_med * m_med)**2
        else:
            s_lo = math.log(u_lo + m_med * m_med)
            s_hi = math.log(u_hi + m_med * m_med)
            ss = 0.5 * (qn + 1.0) * (s_hi - s_lo) + s_lo
            ws = 0.5 * qw * (s_hi - s_lo)
            us = np.maximum(0.0, np.exp(ss) - m_med * m_med)
            inv_prop_sq = np.exp(-ss)
        qs = np.sqrt(us)
        xR = qs * R_ev
        FR = np.where(xR < 1e-3, 1.0 - xR**2 / 10.0, 3.0 * (np.sin(xR) - xR * np.cos(xR)) / xR**3)
        xdx = qs * dx_ev
        pd = np.where(xdx < 1e-3, xdx**2 / 6.0, 1.0 - np.sin(xdx) / xdx)
        if channel == "scalar":
            ms = 2.0 * (4.0 * m_nu * m_nu + us)
        elif channel == "vector_0":
            ms = 2.0 * (4.0 * Ep * Ep - us)
        else:
            raise ValueError(channel)
        # Check: Gamma = (1/(32 pi^3)) g_prod^2 N^2 int dp (p/Ep) f(1-f) int dq^2 ms FR^2 pd / (q^2 + m_med^2)^2
        # Matches D_pp with q^2 replaced by N^2 FR^2 pd!
        Iq = float(np.sum(ws * ms * FR**2 * pd * inv_prop_sq))
        tot += wpi * (p / Ep) * fp * pauli * Iq
    Gamma_ev = g_prod**2 * N**2 / (32.0 * math.pi**3) * tot
    return Gamma_ev * NAT_RATE_TO_INV_S


# ---------------------------------------------------------------------------
# 5. Medium / Debye screening masses (cf. arXiv:2403.09783)
# ---------------------------------------------------------------------------
def cnub_screening_masses(m_nu, g_nu=1.0, T=T_NU_EV):
    """
    Scalar effective mass m_eff = g_nu * sqrt(n_tilde / m_nu) [2403.09783 Eq. (2.8)-(2.9)]
    and vector Debye screening mass m_D = g_nu * sqrt(int d^3p/(2pi)^3 g_s (-df/dE))
    for one flavor (g_s = 2 helicities, total 112 cm^-3).
    """
    p_max = 50.0 * T
    def n_tilde_integrand(p):
        E = math.sqrt(p * p + m_nu * m_nu)
        return (2.0 / (2.0 * math.pi**2)) * p**2 * (m_nu / E) * fd_scalar(p, T)
    def scalar_chi_integrand(p):
        # n_tilde / m_nu = int d^3p/(2pi)^3 g_s / E * f(p) (finite as m_nu -> 0!)
        E = math.sqrt(p * p + m_nu * m_nu)
        return (2.0 / (2.0 * math.pi**2)) * p**2 / E * fd_scalar(p, T)
    def debye_integrand(p):
        E = math.sqrt(p * p + m_nu * m_nu)
        f = fd_scalar(p, T)
        # -df/dE = (E / (p T)) f (1 - f)
        return (2.0 / (2.0 * math.pi**2)) * p * E / T * f * (1.0 - f)

    chi_s = integrate.quad(scalar_chi_integrand, 0.0, p_max, limit=200)[0]
    chi_v = integrate.quad(debye_integrand, 0.0, p_max, limit=200)[0]
    return {
        "m_eff_scalar_eV_per_gnu": math.sqrt(chi_s),
        "lambda_eff_scalar_m_at_gnu1": EV_INV_TO_M / math.sqrt(chi_s),
        "m_D_vector_eV_per_gnu": math.sqrt(chi_v),
        "lambda_D_vector_m_at_gnu1": EV_INV_TO_M / math.sqrt(chi_v),
        "m_eff_scalar_eV": g_nu * math.sqrt(chi_s),
        "m_D_vector_eV": g_nu * math.sqrt(chi_v),
    }


def main():
    os.makedirs(os.path.dirname(os.path.abspath(__file__)), exist_ok=True)
    out = {}

    # 1. CSL benchmarks
    D_pp_csl_nat = 1.5 * LAM_CSL_STD * HBAR_EV_S / R_C_EV_INV**2   # eV^3
    D_pp_csl_si = 1.5 * LAM_CSL_STD * HBAR**2 / R_C_M**2           # kg^2 m^2 s^-3
    H_csl_si = 0.75 * LAM_CSL_STD * HBAR**2 / (M_N_KG**2 * R_C_M**2)
    H_csl_check = D_pp_csl_nat / (2.0 * M_N**2) * NAT_HEAT_TO_W_KG
    assert abs(H_csl_si - H_csl_check) / H_csl_si < 1e-6, (H_csl_si, H_csl_check)
    assert abs(D_pp_csl_nat * NAT_DPP_TO_SI - D_pp_csl_si) / D_pp_csl_si < 1e-6

    out["constants"] = {
        "T_nu_K": T_NU_K,
        "T_nu_eV": T_NU_EV,
        "n_nu_per_flavor_cm3": N_NU_PER_FLAVOR_CM3,
        "n_nu_per_flavor_eV3": N_NU_PER_FLAVOR_EV3,
        "mean_p_eV": 3.151374 * T_NU_EV,
        "lambda_dB_mean_mm": (2.0 * math.pi * EV_INV_TO_M / (3.151374 * T_NU_EV)) * 1e3,
        "q_CSL_eV": Q_CSL_EV,
        "G_N_grav_coup": G_N_GRAV_COUP,
        "D_pp_CSL_std_eV3": D_pp_csl_nat,
        "D_pp_CSL_std_SI": D_pp_csl_si,
        "H_CSL_std_W_kg": H_csl_si,
        "H_CSL_std_per_lam_J_kg": H_csl_si / LAM_CSL_STD,
        "Q_min_crystal_eV": Q_MIN_CRYSTAL,
        "nu_L_at_2pmean_Ge_MHz": (VS_GE * 2.0 * 3.151374 * T_NU_EV * EV_TO_HZ) * 1e-6,
        "nu_L_at_qCSL_Ge_GHz": (VS_GE * Q_CSL_EV * EV_TO_HZ) * 1e-9,
        "nu_L_at_qCSL_Cu_GHz": (VS_CU * Q_CSL_EV * EV_TO_HZ) * 1e-9,
        "nu_energy_mean_nu1_GHz": (3.151374 * T_NU_EV * EV_TO_HZ) * 1e-9,
        "nu_kin_mean_nu3_GHz": ((3.151374 * T_NU_EV)**2 / (2.0 * 0.05) * EV_TO_HZ) * 1e-9,
        "nu_pair_2m3_THz": (2.0 * 0.05 * EV_TO_HZ) * 1e-12,
    }
    print("=== Constants & CSL Benchmark ===")
    for k, v in out["constants"].items():
        print(f"  {k}: {v:.6e}")

    # 2. Cross-check against arXiv:2510.00142
    out["crosscheck_2510"] = crosscheck_pinheiro_2026()
    print("\n=== Cross-check vs arXiv:2510.00142 Table II ===")
    print(json.dumps(out["crosscheck_2510"], indent=2))

    # 3. Wightman kernel checks: KMS, effective temperature, spatial suppression, kinetic cross-check
    # Convention: S(+omega) = int dt e^{+i omega t} <O(t) O(0)> = bath loses +omega to system.
    # For thermal FD at T_nu: f(p)[1-f(p-w)] = e^{-w/T_nu} f(p-w)[1-f(p)] => S(+w)/S(-w) = exp(-w/T_nu).
    w_test = 1.0e-5  # eV
    q_test = 1.0e-3  # eV
    S_p_m0 = S_bilinear_exact(q_test, +w_test, 0.0, "scalar", "scattering", True, n_quad=256)
    S_m_m0 = S_bilinear_exact(q_test, -w_test, 0.0, "scalar", "scattering", True, n_quad=256)
    kms_ratio = S_p_m0 / S_m_m0
    kms_exact = math.exp(-w_test / T_NU_EV)

    S_p_m3 = S_bilinear_exact(q_test, +1.0e-7, 0.05, "scalar", "scattering", True, n_quad=256)
    S_m_m3 = S_bilinear_exact(q_test, -1.0e-7, 0.05, "scalar", "scattering", True, n_quad=256)
    T_eff_m3_K = (1.0e-7 / math.log(S_m_m3 / S_p_m3)) * EV_TO_J / K_B

    # Spatial suppression at q = q_CSL = 1.97327 eV
    wL_qCSL = VS_GE * Q_CSL_EV
    # Exact analytic log10 upper bound on exp(-p_min / T_NU_EV)
    pmin_m0 = 0.5 * (Q_CSL_EV + wL_qCSL)
    Emin_m3 = 0.5 * (wL_qCSL + Q_CSL_EV * math.sqrt(1.0 + 4.0 * 0.05**2 / (Q_CSL_EV**2 - wL_qCSL**2)))
    pmin_m3 = math.sqrt(Emin_m3**2 - 0.05**2)
    # Pair annihilation threshold at q = q_CSL
    omega_pair_min_m3 = math.sqrt(Q_CSL_EV**2 + 4.0 * 0.05**2)

    # Check mean kinetic temperature of frozen-out non-rel FD nu_3:
    # <p^2> = (int p^4 f(p) dp) / (int p^2 f(p) dp) = 12 * (15/16) zeta(5) / ((3/2) zeta(3)) * T^2 -> exact quadrature!
    p4 = integrate.quad(lambda x: x**4 / (math.exp(x) + 1.0), 0, 100)[0]
    p2 = integrate.quad(lambda x: x**2 / (math.exp(x) + 1.0), 0, 100)[0]
    mean_p2_over_T2 = p4 / p2
    T_kin_m3_K = (mean_p2_over_T2 / (3.0 * 0.05)) * T_NU_EV * T_NU_EV * EV_TO_J / K_B

    out["kernel_checks"] = {
        "KMS_m0_computed": kms_ratio,
        "KMS_m0_exact": kms_exact,
        "KMS_m0_rel_err": abs(kms_ratio - kms_exact) / kms_exact,
        "T_eff_m3_at_q1meV_K": T_eff_m3_K,
        "T_kin_mean_m3_K": T_kin_m3_K,
        "mean_p2_over_T2": mean_p2_over_T2,
        "pmin_m0_at_qCSL_eV": pmin_m0,
        "pmin_m3_at_qCSL_eV": pmin_m3,
        "log10_exp_suppression_m0_qCSL": -pmin_m0 / (T_NU_EV * math.log(10.0)),
        "log10_exp_suppression_m3_qCSL": -pmin_m3 / (T_NU_EV * math.log(10.0)),
        "omega_pair_min_m3_at_qCSL_eV": omega_pair_min_m3,
        "log10_exp_suppression_pair_m3_qCSL": -omega_pair_min_m3 / (2.0 * T_NU_EV * math.log(10.0)),
    }
    print("\n=== Wightman Kernel Checks ===")
    print(json.dumps(out["kernel_checks"], indent=2))

    # 4. Quadrature convergence check + phonon vs free-recoil comparison (scalar, m_nu=0.05, m_med=1e-4)
    conv = []
    for nq, np_ in [(32, 32), (64, 64), (128, 128), (256, 256)]:
        dpp_c = compute_rate_and_dpp_exact(0.05, 1.0e-4, "scalar", 1.0, True, n_q=nq, n_p=np_, mode="free")
        H_ph = compute_rate_and_dpp_exact(0.05, 1.0e-4, "scalar", 1.0, True, T_s_K=1e-3, n_q=nq, n_p=np_, mode="phonon")
        H_fr = dpp_c / (2.0 * M_N**2) * NAT_HEAT_TO_W_KG
        conv.append({"n_q": nq, "n_p": np_, "D_pp_eV3": dpp_c, "H_free_W_kg": H_fr, "H_phonon_1mK_W_kg": H_ph})
    out["convergence_table"] = conv
    print("\n=== Quadrature Convergence (scalar, m_nu=50 meV, m_phi=0.1 meV, g_nu*g_N=1) ===")
    for row in conv:
        print(f"  N=({row['n_q']},{row['n_p']}): D_pp={row['D_pp_eV3']:.10e} eV^3  H_free={row['H_free_W_kg']:.10e}  H_ph(1mK)={row['H_phonon_1mK_W_kg']:.10e} W/kg")

    # Compare phonon heating vs free recoil across T_s = 1 mK, 10 mK, 30 mK, 300 K for nu_1 and nu_3
    temp_check = {}
    for m_label, m_val in [("nu1_0meV", 0.0), ("nu3_50meV", 0.05)]:
        h_free = compute_rate_and_dpp_exact(m_val, 1e-4, "scalar", 1.0, True, n_q=160, n_p=128, mode="free") / (2.0 * M_N**2) * NAT_HEAT_TO_W_KG
        temp_check[m_label] = {"H_free_W_kg": h_free, "H_phonon_W_kg": {}}
        for Ts in [1e-3, 10e-3, 30e-3, 300.0]:
            hp = compute_rate_and_dpp_exact(m_val, 1e-4, "scalar", 1.0, True, T_s_K=Ts, n_q=160, n_p=128, mode="phonon")
            temp_check[m_label]["H_phonon_W_kg"][f"{Ts}K"] = hp
    out["phonon_temp_check"] = temp_check
    print("\n=== Phonon Heating vs Free Recoil (m_phi=0.1 meV, g_nu*g_N=1, W/kg) ===")
    print(json.dumps(temp_check, indent=2))

    # 5. Pauli blocking factor check + Screening masses
    dpp_pauli_on = compute_rate_and_dpp_exact(0.05, 1e-4, "scalar", 1.0, True, n_q=160, n_p=128, mode="free")
    dpp_pauli_off = compute_rate_and_dpp_exact(0.05, 1e-4, "scalar", 1.0, False, n_q=160, n_p=128, mode="free")
    out["pauli_ratio_m3"] = dpp_pauli_on / dpp_pauli_off
    out["screening_masses"] = {f"m={m}eV": cnub_screening_masses(m) for m in [0.0, 8.6e-3, 50e-3, 0.45]}
    print("\n=== Screening Masses (per g_nu=1, one flavor 112 cm^-3) ===")
    print(json.dumps(out["screening_masses"], indent=2))
    print(f"Pauli ratio (m3=50meV, m_phi=0.1meV): {out['pauli_ratio_m3']:.6f}")

    # 6. Check scalar & vector mediator mass scan from 0 (with IR cutoff Q_MIN_CRYSTAL) to 100 MeV
    # Using explicitly cited bounds from OPENED papers:
    #   Scalar g_N:
    #     m_phi <= 5.1 meV (lambda >= 38.6 um): Eot-Wash (Lee et al. 2020, arXiv:2002.11761): alpha < 1 => g_N <= G_N_GRAV_COUP = 2.72e-19
    #     5.1 meV < m_phi <= 100 eV: NS cooling (Fiorillo et al. 2025, arXiv:2506.19906): g_N <= 5e-14
    #     100 eV < m_phi <= 1 keV: WD cooling (Bottaro et al. 2023, arXiv:2303.00778): g_N <= 7e-13
    #     1 keV < m_phi <= 100 keV: RG/HB plasma mixing (Hardy & Lasenby 2017, arXiv:1611.05852): g_N <= 1.1e-12 (conservatively 1e-10 above 10 keV)
    #     100 keV < m_phi <= 100 MeV: SN 1987A (cited in arXiv:2506.19906): g_N <= 1e-10 (conservative!)
    #   Scalar g_nu:
    #     m_phi <= 1 eV: CMB free-streaming (Archidiacono & Hannestad 2014, arXiv:1311.3873): g_nu <= 1.2e-7
    #     m_phi > 1 eV: conservative perturbative / tau-philic ceiling g_nu <= 1.0 (Blinov et al. 2019, arXiv:1905.02727 allows g_nu up to ~0.1-1 in keV-100 MeV)
    #   Vector g_nu (Dirac):
    #     m_V <= 100 eV: BBN (Huang, Ohlsson & Zhou 2018, arXiv:1712.04792): g_V <= 8e-6
    #     100 eV < m_V <= 100 MeV: BBN (1712.04792 quotes 6e-10 at 1 MeV; use conservative 8e-6 below 100 keV and 6e-10 near 1 MeV, or 8e-6 everywhere to be ultra-conservative!)
    #   Vector g_N:
    #     m_V <= 5.1 meV: Eot-Wash (Lee et al. 2020, arXiv:2002.11761): g_N <= 2.72e-19
    #     m_V > 5.1 meV: SN 1987A conservative universal vector ceiling g_N <= 1e-10 (ignoring tighter kinetic-mixing/B-L/anomaly bounds!)
    def scalar_bounds(m):
        if m <= 5.1e-3:
            gN = G_N_GRAV_COUP
            gN_src = "Eot-Wash 2002.11761 (alpha<1)"
        elif m <= 100.0:
            gN = 5.0e-14
            gN_src = "NS cooling 2506.19906"
        elif m <= 1.0e3:
            gN = 7.0e-13
            gN_src = "WD cooling 2303.00778"
        elif m <= 1.0e4:
            gN = 1.1e-12
            gN_src = "RG cooling 1611.05852/2506.19906"
        else:
            gN = 1.0e-10
            gN_src = "SN 1987A (conservative, cf. 2506.19906)"
        if m <= 1.0:
            gnu = 1.2e-7
            gnu_src = "CMB 1311.3873"
        else:
            gnu = 1.0
            gnu_src = "Perturbativity/tau-philic ceiling"
        return gnu, gN, gnu_src, gN_src

    def vector_bounds(m):
        if m <= 5.1e-3:
            gN = G_N_GRAV_COUP
            gN_src = "Eot-Wash 2002.11761 (alpha<1)"
        else:
            gN = 1.0e-10
            gN_src = "SN 1987A (conservative)"
        gnu = 8.0e-6
        gnu_src = "BBN 1712.04792 (conservative)"
        if 0.5e6 <= m <= 2.0e6:
            gnu = 6.0e-10
            gnu_src = "BBN 1712.04792 (m_V~1 MeV)"
        return gnu, gN, gnu_src, gN_src

    m_grid = [0.0, 1e-14, 1e-6, 1e-4, 1e-3, 5e-3, 1.0, 1.1, 10.0, 100.0, 1e3, 1e5, 1e6, 1e7, 1e8]
    scalar_scan = []
    vector_scan = []
    print("\n=== Scalar Mediator Mass Scan (3 NO flavors, IR cutoff Q_min=pi/5cm for m=0) ===")
    for m_phi in m_grid:
        q_ir = Q_MIN_CRYSTAL if m_phi < Q_MIN_CRYSTAL else 0.0
        dpp_unit = sum(compute_rate_and_dpp_exact(mn, m_phi, "scalar", 1.0, True, q_min_ir=q_ir, n_q=160, n_p=128) for mn in MASSES_NO)
        gnu, gN, s1, s2 = scalar_bounds(m_phi)
        # Also compute "NO fifth force & NO CMB" extreme ceiling: g_nu = 1, g_N = NS/WD/RG/SN
        gN_no5 = 5.0e-14 if m_phi <= 100.0 else gN
        gprod_req = math.sqrt(D_pp_csl_nat / dpp_unit)
        dpp_max = dpp_unit * (gnu * gN)**2
        H_max = dpp_max / (2.0 * M_N**2) * NAT_HEAT_TO_W_KG
        dpp_max_no5 = dpp_unit * (1.0 * gN_no5)**2
        scalar_scan.append({
            "m_phi_eV": m_phi, "D_pp_unit_eV3": dpp_unit,
            "g_nu_bound": gnu, "g_N_bound": gN, "g_nu_src": s1, "g_N_src": s2,
            "g_prod_req": gprod_req, "g_prod_bound": gnu * gN,
            "ratio_Dpp_max_to_CSL": dpp_max / D_pp_csl_nat,
            "H_max_W_kg": H_max,
            "ratio_Dpp_no5thNoCMB_to_CSL": dpp_max_no5 / D_pp_csl_nat,
            "eta_overdensity_req": D_pp_csl_nat / dpp_max,
        })
        print(f"  m={m_phi:8.1e} eV | req={gprod_req:.2e} | bnd={gnu*gN:.2e} | D/D_CSL={dpp_max/D_pp_csl_nat:.2e} | H_max={H_max:.2e} W/kg | (no5/noCMB: {dpp_max_no5/D_pp_csl_nat:.2e})")

    print("\n=== Vector Mediator Mass Scan (Dirac, 3 NO flavors) ===")
    for m_V in m_grid:
        q_ir = Q_MIN_CRYSTAL if m_V < Q_MIN_CRYSTAL else 0.0
        dpp_unit = sum(compute_rate_and_dpp_exact(mn, m_V, "vector_0", 1.0, True, q_min_ir=q_ir, n_q=160, n_p=128) for mn in MASSES_NO)
        gnu, gN, s1, s2 = vector_bounds(m_V)
        gprod_req = math.sqrt(D_pp_csl_nat / dpp_unit)
        dpp_max = dpp_unit * (gnu * gN)**2
        H_max = dpp_max / (2.0 * M_N**2) * NAT_HEAT_TO_W_KG
        vector_scan.append({
            "m_V_eV": m_V, "D_pp_unit_eV3": dpp_unit,
            "g_nu_bound": gnu, "g_N_bound": gN, "g_nu_src": s1, "g_N_src": s2,
            "g_prod_req": gprod_req, "g_prod_bound": gnu * gN,
            "ratio_Dpp_max_to_CSL": dpp_max / D_pp_csl_nat,
            "H_max_W_kg": H_max,
            "eta_overdensity_req": D_pp_csl_nat / dpp_max,
        })
        print(f"  m={m_V:8.1e} eV | req={gprod_req:.2e} | bnd={gnu*gN:.2e} | D/D_CSL={dpp_max/D_pp_csl_nat:.2e} | H_max={H_max:.2e} W/kg")

    out["scalar_scan"] = scalar_scan
    out["vector_scan"] = vector_scan

    # 7. All remaining coupling classes (evaluated at most favorable mass m_med -> 0, IR = Q_MIN_CRYSTAL)
    classes = {}
    # 7a. SM Neutral Current (3 NO flavors, per nucleon using neutron fraction (A-Z)/A = 0.56 for Ge, 0.5 for isoscalar)
    # Using exact chiral nu_L + nubar_R cross section: |M|^2/(4M^2) = 4 G_F^2 (g_V^N)^2 (2 E^2 - m^2 - q^2/2)
    # -> factor (1/2) relative to Dirac vector_0 contact at g_eff = G_F |g_V^N|? Check carefully!
    # In compute_dpp_contact_exact("vector_0", G_eff): ms = 2*(4 E^2 - u) -> /2 = 4 E^2 - u.
    # For SM chiral nu_L: 4*(2 E^2 - m^2 - u/2) = 2*(4 E^2 - 2 m^2 - u).
    # In massless limit (m=0): identical to G_eff = G_F |g_V^N|!
    # In non-rel limit (E=m): 2*(2 m^2) = 4 m^2, vs 8 m^2 in Dirac vector_0 -> factor 1/2!
    dpp_sm_tot = 0.0
    for mn in MASSES_NO:
        p_max = 40.0 * T_NU_EV
        pn, pw = np.polynomial.legendre.leggauss(128)
        ps = 0.5 * (pn + 1.0) * p_max
        wp = 0.5 * pw * p_max
        g_eff_Ge = G_F * (40.64 / 72.64) * 0.5  # (A-Z)/A * |g_V^n| for Ge
        sub = 0.0
        for p, wpi in zip(ps, wp):
            Ep = math.sqrt(p * p + mn * mn)
            fp = fd_scalar(p, T_NU_EV)
            pauli = 1.0 - fd_scalar(p, T_NU_EV)
            um = 4.0 * p * p
            Iq = 4.0 * ((2.0 * Ep**2 - mn**2) * um**2 / 2.0 - 0.5 * um**3 / 3.0)
            sub += wpi * (p / Ep) * fp * pauli * Iq
        dpp_sm_tot += g_eff_Ge**2 / (32.0 * math.pi**3) * sub
    classes["SM_neutral_current_Ge"] = {
        "D_pp_eV3": dpp_sm_tot,
        "ratio_to_CSL": dpp_sm_tot / D_pp_csl_nat,
        "H_W_kg": dpp_sm_tot / (2.0 * M_N**2) * NAT_HEAT_TO_W_KG,
        "note": "Exact 3 NO flavors, chiral nu_L+nubar_R, Ge (A-Z)/A = 0.56",
    }
    classes["Dim6_NSI_eps_1"] = {
        "D_pp_eV3": 4.0 * dpp_sm_tot,  # |1 + eps|^2 = 4 for eps = 1 (conservative bound |eps| < 1)
        "ratio_to_CSL": 4.0 * dpp_sm_tot / D_pp_csl_nat,
        "H_W_kg": 4.0 * dpp_sm_tot / (2.0 * M_N**2) * NAT_HEAT_TO_W_KG,
        "note": "4-fermion contact with |eps| <= 1 relative to SM G_F",
    }

    # 7b. Vector Majorana (axial on neutrino side, m_V = 0, IR = Q_MIN_CRYSTAL)
    dpp_vmaj = sum(compute_rate_and_dpp_exact(mn, 0.0, "vector_0_maj", 1.0, True, q_min_ir=Q_MIN_CRYSTAL, n_q=160, n_p=128) for mn in MASSES_NO)
    gnu_v, gN_v, _, _ = vector_bounds(0.0)
    classes["Vector_Majorana_m0"] = {
        "D_pp_unit_eV3": dpp_vmaj,
        "g_prod_bound": gnu_v * gN_v,
        "D_pp_max_eV3": dpp_vmaj * (gnu_v * gN_v)**2,
        "ratio_to_CSL": dpp_vmaj * (gnu_v * gN_v)**2 / D_pp_csl_nat,
        "H_max_W_kg": dpp_vmaj * (gnu_v * gN_v)**2 / (2.0 * M_N**2) * NAT_HEAT_TO_W_KG,
        "note": "v_nu^2 suppressed for non-rel nu_2, nu_3; same BBN + Eot-Wash bounds",
    }

    # 7c. Pseudoscalar mediator (m_a -> 0):
    # Pure PP: extra q^2/(4 m_N^2) on nucleon side AND loss of N^2 coherence (unpolarized spin!)
    # We compute upper bound with nucleon vertex q^2/(4 m_N^2) INCLUDED (even keeping full coherence for a conservative upper bound!)
    dpp_ps_nu_unit = sum(compute_rate_and_dpp_exact(mn, 0.0, "pseudoscalar", 1.0, True, q_min_ir=Q_MIN_CRYSTAL, n_q=160, n_p=128) for mn in MASSES_NO)
    # Mixed PS (nu pseudoscalar, N scalar: g_nu^P <= 1.2e-7 CMB, g_N^S <= 2.72e-19 Eot-Wash)
    gnu_p, gN_s = 1.2e-7, G_N_GRAV_COUP
    classes["Pseudoscalar_nu_Scalar_N_m0"] = {
        "D_pp_unit_eV3": dpp_ps_nu_unit,
        "g_prod_bound": gnu_p * gN_s,
        "D_pp_max_eV3": dpp_ps_nu_unit * (gnu_p * gN_s)**2,
        "ratio_to_CSL": dpp_ps_nu_unit * (gnu_p * gN_s)**2 / D_pp_csl_nat,
        "H_max_W_kg": dpp_ps_nu_unit * (gnu_p * gN_s)**2 / (2.0 * M_N**2) * NAT_HEAT_TO_W_KG,
        "note": "Monopole-dipole (CP-violating): g_nu^P <= 1.2e-7 (CMB), g_N^S <= 2.72e-19 (Eot-Wash)",
    }
    # Pure PP (g_N^P <= 1e-9 from SN 1987A/NS cooling 1906.11844/2111.09892, plus extra (q / 2 m_N)^2)
    q_typ = 2.0 * 3.151374 * T_NU_EV
    pp_nuc_supp = (q_typ / (2.0 * M_N))**2
    gN_p = 1.0e-9
    classes["Pure_Pseudoscalar_PP_m0"] = {
        "D_pp_unit_est_eV3": dpp_ps_nu_unit * pp_nuc_supp,
        "g_prod_bound": gnu_p * gN_p,
        "D_pp_max_est_eV3": dpp_ps_nu_unit * pp_nuc_supp * (gnu_p * gN_p)**2,
        "ratio_to_CSL": dpp_ps_nu_unit * pp_nuc_supp * (gnu_p * gN_p)**2 / D_pp_csl_nat,
        "H_max_W_kg": dpp_ps_nu_unit * pp_nuc_supp * (gnu_p * gN_p)**2 / (2.0 * M_N**2) * NAT_HEAT_TO_W_KG,
        "note": "Extra (q/2m_N)^2 ~ %.2e suppression; g_N^P <= 1e-9 (NS/SN1987A); also spin-dependent (no N^2 coherence)" % pp_nuc_supp,
    }

    # 7d. Scalar-nu + Pseudoscalar-N (g_nu^S <= 1.2e-7, g_N^P <= 1e-9, extra (q/2m_N)^2)
    dpp_s_unit_m0 = scalar_scan[0]["D_pp_unit_eV3"]
    classes["Scalar_nu_Pseudoscalar_N_m0"] = {
        "D_pp_unit_est_eV3": dpp_s_unit_m0 * pp_nuc_supp,
        "g_prod_bound": gnu_p * gN_p,
        "D_pp_max_est_eV3": dpp_s_unit_m0 * pp_nuc_supp * (gnu_p * gN_p)**2,
        "ratio_to_CSL": dpp_s_unit_m0 * pp_nuc_supp * (gnu_p * gN_p)**2 / D_pp_csl_nat,
        "H_max_W_kg": dpp_s_unit_m0 * pp_nuc_supp * (gnu_p * gN_p)**2 / (2.0 * M_N**2) * NAT_HEAT_TO_W_KG,
        "note": "Monopole-dipole reversed: extra (q/2m_N)^2 suppression + spin-dependent",
    }

    # 7e. Axial-vector AA (spin-dependent on nucleon; upper bound assuming no spin cancellation, g_nu^A <= 8e-6 BBN, g_N^A <= 1e-9)
    dpp_v_unit_m0 = vector_scan[0]["D_pp_unit_eV3"]
    dpp_aa_max = dpp_v_unit_m0 * (8.0e-6 * 1.0e-9)**2
    classes["Axial_Vector_AA_m0"] = {
        "D_pp_unit_upper_eV3": dpp_v_unit_m0,
        "g_prod_bound": 8.0e-6 * 1.0e-9,
        "D_pp_max_upper_eV3": dpp_aa_max,
        "ratio_to_CSL": dpp_aa_max / D_pp_csl_nat,
        "H_max_W_kg": dpp_aa_max / (2.0 * M_N**2) * NAT_HEAT_TO_W_KG,
        "eta_overdensity_req": D_pp_csl_nat / dpp_aa_max,
        "note": "Conservative upper bound ignoring spin cancellation & (m_N/m_A)^2 longitudinal enhancement",
    }

    # 7f. Spin-2 tensor mediator (h_{mu nu} T^{mu nu} / Lambda):
    # Effective nucleon coupling g_N^T = M_N / Lambda_N <= (sqrt(3)/2) * G_N_GRAV_COUP (vDVZ 4/3 factor for m_h -> 0!)
    # Effective neutrino coupling g_nu^T = E_nu / Lambda_nu; from BBN nu-nu thermalization at T=1 MeV:
    #   Gamma_nunu ~ T^5 / (16 pi Lambda_nu^4) < H ~ T^2/M_Pl => Lambda_nu >= (T^3 M_Pl / (16 pi))^(1/4)
    T_bbn = 1.0e6  # eV
    Lambda_nu_bbn = (T_bbn**3 * M_PL / (16.0 * math.pi))**0.25  # ~ 1.25e11 eV = 124.8 GeV
    # Also CMB bound at T_rec = 0.3 eV:
    T_cmb_rec = 0.3
    Lambda_nu_cmb = (T_cmb_rec**3 * M_PL / (16.0 * math.pi))**0.25  # ~ 1.60e6 eV = 1.60 MeV
    Lambda_N_ew = M_N / (math.sqrt(0.75) * G_N_GRAV_COUP)
    dpp_t_unit = sum(compute_rate_and_dpp_exact(mn, 0.0, "tensor_00", 1.0, True, q_min_ir=Q_MIN_CRYSTAL, n_q=160, n_p=128) for mn in MASSES_NO)
    # Vertex factor: (1/Lambda_nu) * (M_N/Lambda_N) = (M_N / (Lambda_nu * Lambda_N)) [dimension -1]; multiply by 4/3 in amplitude^2 (vDVZ for massless)
    t_fac_bbn = (4.0 / 3.0) * (M_N / (Lambda_nu_bbn * Lambda_N_ew))**2
    t_fac_cmb = (4.0 / 3.0) * (M_N / (Lambda_nu_cmb * Lambda_N_ew))**2
    classes["Spin2_Tensor_m0_BBN"] = {
        "Lambda_nu_min_GeV": Lambda_nu_bbn * 1e-9,
        "Lambda_N_min_GeV": Lambda_N_ew * 1e-9,
        "D_pp_max_eV3": dpp_t_unit * t_fac_bbn,
        "ratio_to_CSL": dpp_t_unit * t_fac_bbn / D_pp_csl_nat,
        "H_max_W_kg": dpp_t_unit * t_fac_bbn / (2.0 * M_N**2) * NAT_HEAT_TO_W_KG,
        "note": "Exact T^{00} coupling with 4/3 vDVZ factor; Eot-Wash on Lambda_N, BBN free-streaming on Lambda_nu",
    }
    classes["Spin2_Tensor_m0_CMB_only"] = {
        "Lambda_nu_min_MeV": Lambda_nu_cmb * 1e-6,
        "Lambda_N_min_GeV": Lambda_N_ew * 1e-9,
        "D_pp_max_eV3": dpp_t_unit * t_fac_cmb,
        "ratio_to_CSL": dpp_t_unit * t_fac_cmb / D_pp_csl_nat,
        "H_max_W_kg": dpp_t_unit * t_fac_cmb / (2.0 * M_N**2) * NAT_HEAT_TO_W_KG,
        "note": "Using only weaker CMB free-streaming bound on Lambda_nu (ignores BBN & helicity-0 mode)",
    }

    # 7g. Electromagnetic portals (atomic screening on neutral Ge atom, Z=32, A=72.64)
    # Millicharge |q_nu| <= 1.5e-13 e (LZ/XENONnT scale; use conservative 1e-12 e!)
    q_nu_bnd = 1.0e-12
    dpp_milli = sum(compute_dpp_em_screened(mn, "millicharge", q_nu_bnd) for mn in MASSES_NO)
    classes["EM_Millicharge_q1e-12e"] = {
        "q_nu_bound_e": q_nu_bnd,
        "D_pp_max_eV3": dpp_milli,
        "ratio_to_CSL": dpp_milli / D_pp_csl_nat,
        "H_max_W_kg": dpp_milli / (2.0 * M_N**2) * NAT_HEAT_TO_W_KG,
        "note": "Neutral Ge atom Thomas-Fermi screening F_atom(q) = exp(-q^2 a_TF^2 / 2)",
    }
    # Magnetic dipole moment mu_nu <= 1e-11 mu_B (conservative vs Borexino/LZ/RG ~1.2-6e-12 mu_B)
    mu_nu_bnd = 1.0e-11
    dpp_mag = sum(compute_dpp_em_screened(mn, "magnetic", mu_nu_bnd) for mn in MASSES_NO)
    classes["EM_Magnetic_Dipole_1e-11muB"] = {
        "mu_nu_bound_muB": mu_nu_bnd,
        "D_pp_max_eV3": dpp_mag,
        "ratio_to_CSL": dpp_mag / D_pp_csl_nat,
        "H_max_W_kg": dpp_mag / (2.0 * M_N**2) * NAT_HEAT_TO_W_KG,
        "note": "Neutral Ge atom Thomas-Fermi screening",
    }
    # Unscreened magnetic dipole-dipole scattering (contact-like <|V_dd|^2>_spin = 2 mu_nu^2 mu_t^2)
    # For 1 magnetic moment per Ge atom recoiling with rigid atomic mass M_Ge = A_Ge * m_N:
    #   H = D_pp^(1 atom) / (2 M_Ge^2) = (D_pp^(1 atom) / A_Ge^2) / (2 m_N^2).
    mu_nu_ev = mu_nu_bnd * MU_B_EV_INV
    mu_nuc_ev = 2.2 * MU_B_EV_INV * (M_E / M_P)
    A_Ge_ref = 72.64
    dpp_dd_nuc_eff = sum(compute_dpp_contact_exact(mn, math.sqrt(2.0) * mu_nu_ev * mu_nuc_ev, "vector_0", True) for mn in MASSES_NO) / (A_Ge_ref**2)
    dpp_dd_elec_eff = sum(compute_dpp_contact_exact(mn, math.sqrt(2.0) * mu_nu_ev * MU_B_EV_INV, "vector_0", True) for mn in MASSES_NO) / (A_Ge_ref**2)
    classes["EM_Dipole_Dipole_unscreened_Ge"] = {
        "mu_nu_bound_muB": mu_nu_bnd,
        "H_nuclear_2p2muN_per_Ge_atom_W_kg": dpp_dd_nuc_eff / (2.0 * M_N**2) * NAT_HEAT_TO_W_KG,
        "H_electronic_1muB_per_Ge_atom_W_kg": dpp_dd_elec_eff / (2.0 * M_N**2) * NAT_HEAT_TO_W_KG,
        "ratio_to_CSL": (dpp_dd_elec_eff / (2.0 * M_N**2) * NAT_HEAT_TO_W_KG) / H_csl_si,
        "H_max_W_kg": dpp_dd_elec_eff / (2.0 * M_N**2) * NAT_HEAT_TO_W_KG,
        "note": "Unscreened magnetic dipole-dipole scattering off nuclear (2.2 mu_N) or electronic (mu_B) moments (1 moment per Ge atom, rigid-atom mass A_Ge m_N)",
    }

    # 7h. Resonant s-channel nu_3 + nu_3 -> phi -> matter at m_phi = 2 m_3 = 0.1 eV
    # Absolute flux ceiling: even if 100% of local nu_3 rest-mass energy density converted to
    # on-shell phi particles moving at c, energy flux Phi_phi <= c * m_3 * n_nu3!
    # Absorption cross section per nucleon of a scalar phi of energy omega = 2 m_3 = 0.1 eV:
    # By exact analogy with photoelectric / axioelectric effect, scalar absorption on a free/bound nucleon
    # has sigma_abs ~ g_N^2 * (sigma_phonon / alpha_em) -> strictly bounded by phonon/optical coupling:
    #   Gamma_abs(1 nuc) = (g_N^2 / (2 omega)) * (q^2 / (2 m_N)) * (2 pi delta(omega - omega_opt))
    # Even better: energy-absorption rate per unit mass for a coherent flux Phi_phi of energy density rho_phi = m_3 n_nu3
    # interacting via scalar field amplitude phi_0 = sqrt(2 rho_phi) / m_phi:
    # Wait! That gives the exact classical driven oscillator power!
    #   Force on a nucleon = g_N * grad(phi) = g_N * q * phi_0, with q <= 2 p_nu ~ 1e-3 eV and omega = 2 m_3 = 0.1 eV.
    #   By Adler-Vinante with noise spectral weight concentrated at (q, omega = 2 m_3):
    #   For a single harmonic force F(t) = g_N q phi_0 cos(omega t) acting on a damped oscillator / acoustic phonon
    #   of resonant frequency omega, max power absorbed (at exact resonance, bandwidth Delta omega ~ omega) is:
    #   P_max / m_N = (1 / (2 m_N)) * (g_N q phi_0)^2 / (m_N * omega) = g_N^2 q^2 rho_phi / (m_N^2 m_phi^2 omega)!
    #   Check units in nat: rho_phi [eV^4], q^2/m_phi^2 [1], 1/(m_N^2 omega) [eV^-3] => [eV]! EXACT!
    #   (Equivalently, even for broadband absorption over Delta omega = 2 m_3: integrate Larmor/dipole absorption!)
    rho_nu3_eV4 = 0.05 * N_NU_PER_FLAVOR_EV3
    gN_at_01eV = 5.0e-14  # NS cooling 2506.19906
    q_res = 2.0 * 3.151374 * T_NU_EV
    m_phi_res = 2.0 * 0.05
    H_res_nat = gN_at_01eV**2 * q_res**2 * rho_nu3_eV4 / (2.0 * M_N**2 * m_phi_res**3)
    H_res_W_kg = H_res_nat * NAT_HEAT_TO_W_KG
    # Also note Doppler linewidth enhancement factor omega / (p_mean^2 / (2 m_3))
    doppler_w = (3.151374 * T_NU_EV)**2 / (2.0 * 0.05)
    H_res_doppler_W_kg = H_res_W_kg * (m_phi_res / doppler_w)
    classes["Resonant_nu3nu3_to_phi_0p1eV"] = {
        "m_phi_eV": m_phi_res,
        "rho_nu3_eV4": rho_nu3_eV4,
        "g_N_bound": gN_at_01eV,
        "H_max_W_kg": H_res_W_kg,
        "H_max_doppler_peak_W_kg": H_res_doppler_W_kg,
        "ratio_to_CSL": H_res_W_kg / H_csl_si,
        "ratio_doppler_peak_to_CSL": H_res_doppler_W_kg / H_csl_si,
        "note": "Upper bound assuming 100% of local nu_3 rest-energy converted to resonant on-shell phi at m_phi = 2 m_3 = 0.1 eV (broadband Delta omega = m_phi, and narrow Doppler-matched line Delta omega = p_mean^2/(2 m_3))",
    }
    # Analogous nu_2 + nu_2 -> phi resonance at m_phi = 2 m_2 = 17.2 meV (inside the Ge phonon band)
    rho_nu2_eV4 = 8.6e-3 * N_NU_PER_FLAVOR_EV3
    m_phi_res2 = 2.0 * 8.6e-3
    H_res2_nat = gN_at_01eV**2 * q_res**2 * rho_nu2_eV4 / (2.0 * M_N**2 * m_phi_res2**3)
    H_res2_W_kg = H_res2_nat * NAT_HEAT_TO_W_KG
    doppler_w2 = (3.151374 * T_NU_EV)**2 / (2.0 * 8.6e-3)
    H_res2_doppler_W_kg = H_res2_W_kg * (m_phi_res2 / doppler_w2)
    classes["Resonant_nu2nu2_to_phi_17p2meV"] = {
        "m_phi_eV": m_phi_res2,
        "rho_nu2_eV4": rho_nu2_eV4,
        "g_N_bound": gN_at_01eV,
        "H_max_W_kg": H_res2_W_kg,
        "H_max_doppler_peak_W_kg": H_res2_doppler_W_kg,
        "ratio_to_CSL": H_res2_W_kg / H_csl_si,
        "ratio_doppler_peak_to_CSL": H_res2_doppler_W_kg / H_csl_si,
        "note": "Analogous nu_2 nu_2 -> phi resonance at m_phi = 2 m_2 = 17.2 meV (inside Ge phonon band)",
    }

    # 7i. KATRIN neutrino mass m_nu = 0.45 eV check (scalar, m_phi = 0, IR = Q_MIN_CRYSTAL)
    dpp_katrin_unit = compute_rate_and_dpp_exact(MASS_KATRIN, 0.0, "scalar", 1.0, True, q_min_ir=Q_MIN_CRYSTAL, n_q=160, n_p=128)
    dpp_katrin_max = dpp_katrin_unit * (1.2e-7 * G_N_GRAV_COUP)**2
    # Also check virial momentum p_vir = m_nu * v_vir (v_vir = 230 km/s)
    v_vir = 230.0e3 / C_LIGHT
    p_vir_katrin = MASS_KATRIN * v_vir
    classes["Scalar_KATRIN_0p45eV_m0"] = {
        "D_pp_unit_eV3": dpp_katrin_unit,
        "p_vir_eV": p_vir_katrin,
        "nu_kin_vir_MHz": (0.5 * MASS_KATRIN * v_vir**2 * EV_TO_HZ) * 1e-6,
        "ratio_to_CSL": dpp_katrin_max / D_pp_csl_nat,
        "H_max_W_kg": dpp_katrin_max / (2.0 * M_N**2) * NAT_HEAT_TO_W_KG,
        "ratio_no5thNoCMB_to_CSL": dpp_katrin_unit * (5.0e-14)**2 / D_pp_csl_nat,
        "note": "Single flavor at KATRIN upper bound m_nu = 0.45 eV, m_phi = 0",
    }

    # 7j. Tau-philic scalar (m_phi = 0 -> 1 MeV) with PMNS |U_{tau i}|^2 weight
    dpp_tau_m0 = sum((U_TAU_SQ[i]**2) * compute_rate_and_dpp_exact(MASSES_NO[i], 0.0, "scalar", 1.0, True, q_min_ir=Q_MIN_CRYSTAL, n_q=160, n_p=128) for i in range(3))
    classes["Tau_philic_Scalar_m0_noCMB"] = {
        "D_pp_unit_eV3": dpp_tau_m0,
        "g_N_bound": 5.0e-14,
        "ratio_to_CSL": dpp_tau_m0 * (5.0e-14)**2 / D_pp_csl_nat,
        "H_max_W_kg": dpp_tau_m0 * (5.0e-14)**2 / (2.0 * M_N**2) * NAT_HEAT_TO_W_KG,
        "ratio_withEotWash_noCMB_to_CSL": dpp_tau_m0 * (G_N_GRAV_COUP)**2 / D_pp_csl_nat,
        "note": "Weighted by |U_{tau i}|^4 (0.14^2, 0.30^2, 0.56^2); even with g_nu=1 and ignoring Eot-Wash (only NS cooling 2506.19906)!",
    }

    # 7k. Cross-check Pino Z' reach (g_nu g_n = 1e-17, M_Z' = 1 eV) vs arXiv:2510.00142
    gam_pino_zp = sum(gamma_sphere_cnub(mn, 1.0, "vector_0", 1.0e-17 * (51.9 / 92.9), 1.0e-6, 2.9e-7, 8570.0) for mn in MASSES_NO)
    yr_s = 365.25 * 86400.0
    snr_pino_zp = gam_pino_zp * 0.483 / math.sqrt(0.483 / yr_s)
    g_snr1_1eV = 1.0e-17 / math.sqrt(snr_pino_zp)
    # Check low-energy Born parameter 2 m_3 V_0 R^2 for Pino Nb sphere (R = 1 um)
    R_pino_ev = 1.0e-6 / EV_INV_TO_M
    n_Nb_ev3 = (8570.0 / M_N_KG) * EV_INV_TO_M**3
    V0_pino_1eV = (g_snr1_1eV * (51.9 / 92.9)) * n_Nb_ev3 / (1.0**2) * (1.0 - (1.0 + 1.0 * R_pino_ev) * math.exp(-1.0 * R_pino_ev))
    out["crosscheck_2510"]["pino_zp_gnu_gn_1e-17_mV_1eV"] = {
        "R_s_inv": gam_pino_zp,
        "s": gam_pino_zp * 0.483,
        "snr": snr_pino_zp,
        "g_prod_for_snr_1": g_snr1_1eV,
        "born_2m3_V0_R2_at_snr1": 2.0 * 0.05 * V0_pino_1eV * R_pino_ev**2,
    }
    # Also check Pino sensitivity at m_V = 1 meV (for comparison)
    gam_pino_zp_1meV = sum(gamma_sphere_cnub(mn, 1.0e-3, "vector_0", 1.0e-17 * (51.9 / 92.9), 1.0e-6, 2.9e-7, 8570.0) for mn in MASSES_NO)
    snr_pino_zp_1meV = gam_pino_zp_1meV * 0.483 / math.sqrt(0.483 / yr_s)
    g_snr1_1meV = 1.0e-17 / math.sqrt(snr_pino_zp_1meV)
    x_1meV = 1.0e-3 * R_pino_ev
    # Taylor-safe 1 - (1+x)e^{-x} = x^2/2 - x^3/3 + ...
    fac_1meV = 0.5 * x_1meV**2 - (x_1meV**3) / 3.0 if x_1meV < 1e-2 else 1.0 - (1.0 + x_1meV) * math.exp(-x_1meV)
    V0_pino_1meV = (g_snr1_1meV * (51.9 / 92.9)) * n_Nb_ev3 / (1.0e-3**2) * fac_1meV
    out["crosscheck_2510"]["pino_zp_gnu_gn_1e-17_mV_1meV"] = {
        "R_s_inv": gam_pino_zp_1meV,
        "snr": snr_pino_zp_1meV,
        "g_prod_for_snr_1": g_snr1_1meV,
        "born_2m3_V0_R2_at_snr1": 2.0 * 0.05 * V0_pino_1meV * R_pino_ev**2,
    }
    print("\n=== Cross-check Pino Z' (g_nu g_n = 1e-17) ===")
    print(json.dumps(out["crosscheck_2510"]["pino_zp_gnu_gn_1e-17_mV_1eV"], indent=2))
    print(json.dumps(out["crosscheck_2510"]["pino_zp_gnu_gn_1e-17_mV_1meV"], indent=2))

    out["coupling_classes"] = classes
    print("\n=== Coupling Classes Summary (m_med = 0 unless noted) ===")
    for k, v in classes.items():
        print(f"  {k}: ratio_to_CSL={v['ratio_to_CSL']:.3e}, H_max={v.get('H_max_W_kg', v.get('H_W_kg', 0)):.3e} W/kg")

    # 8. LISA Pathfinder bound on hypothetical anti-Hermitian CSL-like noise at r_C^eff = 2e-4 m
    r_C_cnub = 1.0 / (2.0 * 3.151374 * T_NU_EV) * EV_INV_TO_M  # ~ 1.87e-4 m
    lam_lpf_1e7 = lpf_csl_lambda_bound(1.0e-7)
    lam_lpf_cnub = lpf_csl_lambda_bound(r_C_cnub)
    H_lpf_cnub = 0.75 * lam_lpf_cnub * HBAR**2 / (M_N_KG**2 * r_C_cnub**2)
    # Macroscopic localization rates for LPF-allowed anti-Hermitian noise (lam_lpf_cnub, r_C_cnub):
    g_dust_lpf = gamma_sphere_csl(lam_lpf_cnub, r_C_cnub, 1.0e-5, 1.0e-5, 2000.0)
    g_dust_std = gamma_sphere_csl(LAM_CSL_STD, 1.0e-7, 1.0e-5, 1.0e-5, 2000.0)
    # Adler latent image: ~10^5 nucleons (N=1e5, dx=1e-7 m):
    g_adler_lpf = (1.0e5)**2 * lam_lpf_cnub * (1.0 - math.exp(-(1.0e-7)**2 / (4.0 * r_C_cnub**2)))
    g_adler_std = (1.0e5)**2 * LAM_CSL_STD * (1.0 - math.exp(-(1.0e-7)**2 / (4.0 * 1.0e-14)))
    # Human eye rod/cone (~10^8 nucleons, dx=1e-7 m):
    g_eye_lpf = (1.0e8)**2 * lam_lpf_cnub * (1.0 - math.exp(-(1.0e-7)**2 / (4.0 * r_C_cnub**2)))
    # Macroscopic Ge sphere (R=1 cm, dx=1e-7 m and dx=1 cm) for allowed scalar CnuB (g_nu=1.2e-7, g_N=2.72e-19, m_phi=0):
    g_prod_s0 = 1.2e-7 * G_N_GRAV_COUP
    gam_dust_cnub = sum(gamma_sphere_cnub(mn, 0.0, "scalar", g_prod_s0, 1.0e-5, 1.0e-5, 2000.0, Q_MIN_CRYSTAL) for mn in MASSES_NO)
    gam_1cm_dx1e7_cnub = sum(gamma_sphere_cnub(mn, 0.0, "scalar", g_prod_s0, 1.0e-2, 1.0e-7, RHO_GE_KG_M3, Q_MIN_CRYSTAL) for mn in MASSES_NO)
    gam_1cm_dx1cm_cnub = sum(gamma_sphere_cnub(mn, 0.0, "scalar", g_prod_s0, 1.0e-2, 1.0e-2, RHO_GE_KG_M3, Q_MIN_CRYSTAL) for mn in MASSES_NO)
    gam_1cm_dx1e7_csl = gamma_sphere_csl(LAM_CSL_STD, 1.0e-7, 1.0e-2, 1.0e-7, RHO_GE_KG_M3)
    gam_1cm_dx1cm_csl = gamma_sphere_csl(LAM_CSL_STD, 1.0e-7, 1.0e-2, 1.0e-2, RHO_GE_KG_M3)

    # Sommerfeld Born validity check (alpha_eff / v_3) for dust (10 um) and Ge (1 cm) at allowed scalar m_phi = 0
    p_mean_val = 3.151374 * T_NU_EV
    v3_mean = p_mean_val / 0.05
    N_dust_10um = (4.0 / 3.0) * math.pi * (1.0e-5)**3 * 2000.0 / M_N_KG
    N_Ge_1cm = (4.0 / 3.0) * math.pi * (1.0e-2)**3 * RHO_GE_KG_M3 / M_N_KG
    sommerfeld_v3_dust = (g_prod_s0 * N_dust_10um / (4.0 * math.pi)) / v3_mean
    sommerfeld_v3_Ge1cm = (g_prod_s0 * N_Ge_1cm / (4.0 * math.pi)) / v3_mean

    # 8b. LISA Pathfinder geometric force-noise ceiling & Born-breakdown diagnostics
    # Why LPF (S_F^conv = 3.15e-30 N^2/Hz) cannot place a standalone scattering limit on CnuB:
    # (i) For any short-range interaction confined to the cube (L = 4.6 cm, m = 1.928 kg, N = 1.152e27),
    #     elastic scattering transfers at most |Delta p| <= 2 p. Even if every CnuB neutrino intersecting
    #     the cube's projected area A_proj(n_hat) = L^2 (|nx|+|ny|+|nz|) reversed its full momentum
    #     (Delta p = -2 p, conservatively omitting Pauli blocking), the one-sided x-axis force-noise PSD is:
    #       S_F^retro = 2 * D_pp_x^retro = (4 L^2 / pi^2) * sum_i int_0^inf dp (p^5 / E_i(p)) f(p)
    #     (and half as large for specular reflection on the two faces perpendicular to x).
    # (ii) Born validity on the cube fails far below S_F^conv, and for a massless 1/r mediator the naive
    #      Born extrapolation gives V(R_eq) ~ 1.76e4 eV >> m_3, p_nu and b_90 ~ 10^6-10^8 m >> d_TM = 0.38 m.
    L_lpf = 0.046
    m_lpf = 1.928
    S_F_lpf_conv = 3.15e-30
    d_TM_lpf = 0.38
    L_lpf_ev = L_lpf / EV_INV_TO_M
    R_eq_lpf = L_lpf * (3.0 / (4.0 * math.pi))**(1.0 / 3.0)
    R_eq_lpf_ev = R_eq_lpf / EV_INV_TO_M
    N_lpf = m_lpf / M_N_KG
    n_N_lpf_ev3 = (N_lpf / L_lpf**3) * EV_INV_TO_M**3
    d_TM_ev = d_TM_lpf / EV_INV_TO_M

    S_cube_spec_np = 0.0
    S_cube_retro_np = 0.0
    S_cube_retro_pauli = 0.0
    S_sph_retro_np = 0.0
    S_disk_dTM_retro_np = 0.0
    per_species_retro = {}
    for idx_m, mn in enumerate(MASSES_NO):
        I5_np = integrate.quad(
            lambda p: (p**5 / math.sqrt(p * p + mn * mn)) / (math.exp(p / T_NU_EV) + 1.0),
            0.0, 60.0 * T_NU_EV, limit=200
        )[0]
        I5_p = integrate.quad(
            lambda p: (p**5 / math.sqrt(p * p + mn * mn)) * fd_scalar(p, T_NU_EV) * (1.0 - fd_scalar(p, T_NU_EV)),
            0.0, 60.0 * T_NU_EV, limit=200
        )[0]
        s_spec_i = 2.0 * (L_lpf_ev**2 / math.pi**2) * I5_np * NAT_DPP_TO_SI
        s_retro_i = 2.0 * s_spec_i
        s_retro_p_i = 2.0 * (2.0 * L_lpf_ev**2 / math.pi**2) * I5_p * NAT_DPP_TO_SI
        s_sph_i = 2.0 * (4.0 / (3.0 * math.pi)) * R_eq_lpf_ev**2 * I5_np * NAT_DPP_TO_SI
        s_dTM_i = 2.0 * (4.0 / (3.0 * math.pi)) * d_TM_ev**2 * I5_np * NAT_DPP_TO_SI
        S_cube_spec_np += s_spec_i
        S_cube_retro_np += s_retro_i
        S_cube_retro_pauli += s_retro_p_i
        S_sph_retro_np += s_sph_i
        S_disk_dTM_retro_np += s_dTM_i
        per_species_retro[f"nu{idx_m + 1}_m{mn*1e3:.1f}meV"] = {
            "S_F_cube_specular_N2_Hz": s_spec_i,
            "S_F_cube_retro_N2_Hz": s_retro_i,
        }

    # Born-validity thresholds on the LPF cube and diagnostics at the withdrawn Born-extrapolated couplings
    def lpf_potential_per_g(m_med):
        if m_med == 0.0:
            V_surf_g = N_lpf / (4.0 * math.pi * R_eq_lpf_ev)
            return 1.5 * V_surf_g, V_surf_g
        x = m_med * R_eq_lpf_ev
        if x > 500.0:
            return n_N_lpf_ev3 / m_med**2, 0.5 * n_N_lpf_ev3 / m_med**2
        V_cen_g = (n_N_lpf_ev3 / m_med**2) * (1.0 - (1.0 + x) * math.exp(-x))
        V_surf_g = (n_N_lpf_ev3 / m_med**2) * ((x - 1.0 + (x + 1.0) * math.exp(-2.0 * x)) / (2.0 * x))
        return V_cen_g, V_surf_g

    # Exact Born force-noise PSD evaluated right at the Born-validity boundaries (chi_1 = 1, chi_3 = 1)
    # confirming S_F^Born <= 2e-48 N^2/Hz << S_F^conv throughout the entire Born-valid domain.
    def lpf_born_psd_per_g2(m_med):
        q_ir = 0.0 if m_med > 0 else 1.0 / R_eq_lpf_ev
        pn_b, pw_b = np.polynomial.legendre.leggauss(128)
        qn_b, qw_b = np.polynomial.legendre.leggauss(200)
        p_max_b = 40.0 * T_NU_EV
        ps_b = 0.5 * (pn_b + 1.0) * p_max_b
        wp_b = 0.5 * pw_b * p_max_b
        dpp_cm_unit = 0.0
        for mn in MASSES_NO:
            sub = 0.0
            for p, wpi in zip(ps_b, wp_b):
                if 2.0 * p <= q_ir:
                    continue
                Ep = math.sqrt(p * p + mn * mn)
                fp = fd_scalar(p, T_NU_EV)
                pauli = 1.0 - fp
                u_lo, u_hi = q_ir * q_ir, 4.0 * p * p
                if m_med > 20.0 * p:
                    us = 0.5 * (qn_b + 1.0) * (u_hi - u_lo) + u_lo
                    ws = 0.5 * qw_b * (u_hi - u_lo) / (us + m_med * m_med)**2
                else:
                    u_cuts = sorted({u_lo, u_hi} | ({1.0 / R_eq_lpf_ev**2} if u_lo < 1.0 / R_eq_lpf_ev**2 < u_hi else set()))
                    ul, wl = [], []
                    for a, b in zip(u_cuts[:-1], u_cuts[1:]):
                        sa, sb = math.log(a + m_med * m_med), math.log(b + m_med * m_med)
                        ss = 0.5 * (qn_b + 1.0) * (sb - sa) + sa
                        ul.append(np.maximum(0.0, np.exp(ss) - m_med * m_med))
                        wl.append(0.5 * qw_b * (sb - sa) * np.exp(-ss))
                    us, ws = np.concatenate(ul), np.concatenate(wl)
                qs = np.sqrt(us)
                xR = qs * R_eq_lpf_ev
                FR = np.where(xR < 1e-3, 1.0 - xR**2 / 10.0, 3.0 * (np.sin(xR) - xR * np.cos(xR)) / xR**3)
                ms = 2.0 * (4.0 * mn * mn + us)
                sub += wpi * (p / Ep) * fp * pauli * float(np.sum(ws * us * ms * FR**2))
            dpp_cm_unit += N_lpf**2 / (32.0 * math.pi**3) * sub
        return (2.0 / 3.0) * dpp_cm_unit * NAT_DPP_TO_SI

    born_thresholds_lpf = {}
    for m_label, m_val in [("1eV", 1.0), ("1meV", 1.0e-3), ("0p1meV", 1.0e-4), ("massless", 0.0)]:
        Vc_g, Vs_g = lpf_potential_per_g(m_val)
        g_chi1 = 1.0 / (Vc_g * R_eq_lpf_ev)
        g_chi3 = v3_mean / (Vc_g * R_eq_lpf_ev)
        sf_unit = lpf_born_psd_per_g2(m_val)
        born_thresholds_lpf[m_label] = {
            "m_med_eV": m_val,
            "V_center_per_g_eV": Vc_g,
            "V_surface_per_g_eV": Vs_g,
            "g_at_Vcenter_eq_pmean": p_mean_val / Vc_g,
            "g_at_chi1_eq_1": g_chi1,
            "g_at_chi3_eq_1": g_chi3,
            "S_F_Born_at_chi1_eq_1_N2_Hz": sf_unit * g_chi1**2,
            "S_F_Born_at_chi3_eq_1_N2_Hz": sf_unit * g_chi3**2,
        }

    # Exact repulsive 1/r two-test-mass tidal force-noise saturation ceiling (b_90 >> d_TM = 0.38 m):
    # Along a repulsive hyperbolic orbit of impact parameter b = x * b_90, the tidal differential impulse
    # between two test masses separated by d_TM scales as (p d_TM / b_90) * f(x), so b_90^2 cancels
    # identically in int_0^inf 2 pi b db |Delta p_diff|^2 <= C_tidal * p^2 * d_TM^2 (independent of alpha_eff!).
    J_tidal_nr, _ = integrate.quad(lambda x: (x - math.atan(x))**2 / x**5, 0.0, np.inf, limit=400)
    def f_tidal_rel_vec(x):
        umax = 1.0 / (1.0 + x)
        def ig(t):
            s, c = math.sin(t), math.cos(t)
            u = umax * s * s
            du = 2.0 * umax * s * c
            return u * (1.0 - u) * du / (c * math.sqrt(max(1e-30, 1.0 - (1.0 - x) * u)))
        return integrate.quad(ig, 0.0, 0.5 * math.pi, epsabs=0, epsrel=1e-10)[0]
    J_tidal_rel_vec, _ = integrate.quad(lambda x: x * f_tidal_rel_vec(x)**2, 0.0, np.inf, limit=200)
    C_tidal_nr = 32.0 * math.pi * J_tidal_nr
    C_tidal_rel_vec = 32.0 * math.pi * J_tidal_rel_vec
    C_tidal_rel_sca = 16.0 * math.pi
    S_tidal_rep_vec = 0.0
    S_tidal_rep_sca = 0.0
    for mn in MASSES_NO:
        I5_np = integrate.quad(
            lambda p: (p**5 / math.sqrt(p * p + mn * mn)) / (math.exp(p / T_NU_EV) + 1.0),
            0.0, 60.0 * T_NU_EV, limit=200
        )[0]
        C_v = C_tidal_rel_vec if mn == 0.0 else C_tidal_nr
        C_s = C_tidal_rel_sca if mn == 0.0 else C_tidal_nr
        S_tidal_rep_vec += (2.0 / (3.0 * math.pi**2)) * C_v * d_TM_ev**2 * I5_np * NAT_DPP_TO_SI
        S_tidal_rep_sca += (2.0 / (3.0 * math.pi**2)) * C_s * d_TM_ev**2 * I5_np * NAT_DPP_TO_SI

    # Check potential V_0 on the LPF cube at the coupling (g_nu g_N)_req needed to match CSL
    csl_req_map = {
        "scalar_1eV": (1.0, [r for r in scalar_scan if r["m_phi_eV"] == 1.0][0]["g_prod_req"]),
        "scalar_1meV": (1.0e-3, [r for r in scalar_scan if r["m_phi_eV"] == 1.0e-3][0]["g_prod_req"]),
        "scalar_0p1meV": (1.0e-4, [r for r in scalar_scan if r["m_phi_eV"] == 1.0e-4][0]["g_prod_req"]),
        "scalar_massless": (0.0, scalar_scan[0]["g_prod_req"]),
    }
    born_breakdown_at_csl_req = {}
    for label, (m_val, g_req) in csl_req_map.items():
        Vc_g, Vs_g = lpf_potential_per_g(m_val)
        Vc = Vc_g * g_req
        Vs = Vs_g * g_req
        entry = {
            "m_med_eV": m_val,
            "g_prod_req_CSL": g_req,
            "V_center_eV": Vc,
            "V_surface_eV": Vs,
            "V_center_over_pmean": Vc / p_mean_val,
            "chi1_Vcenter_Req": Vc * R_eq_lpf_ev,
        }
        if m_val == 0.0:
            alpha_eff_req = g_req * N_lpf / (4.0 * math.pi)
            entry["alpha_eff"] = alpha_eff_req
            entry["sommerfeld_alpha_over_v1"] = alpha_eff_req
            entry["sommerfeld_alpha_over_v3"] = alpha_eff_req / v3_mean
            entry["b90_nu1_m"] = (alpha_eff_req / p_mean_val) * EV_INV_TO_M
            entry["b90_nu3_m"] = (alpha_eff_req / (p_mean_val * v3_mean)) * EV_INV_TO_M
        born_breakdown_at_csl_req[label] = entry

    out["lpf_cnub_scattering_ceiling"] = {
        "L_m": L_lpf,
        "m_kg": m_lpf,
        "N_nucleons": N_lpf,
        "n_N_eV3": n_N_lpf_ev3,
        "R_eq_m": R_eq_lpf,
        "d_TM_m": d_TM_lpf,
        "S_F_LPF_conv_N2_Hz": S_F_lpf_conv,
        "S_F_cube_specular_no_pauli_N2_Hz": S_cube_spec_np,
        "S_F_cube_retro_no_pauli_N2_Hz": S_cube_retro_np,
        "S_F_cube_retro_with_pauli_N2_Hz": S_cube_retro_pauli,
        "S_F_cube_retro_3D_trace_N2_Hz": 3.0 * S_cube_retro_np,
        "S_F_sphere_retro_no_pauli_N2_Hz": S_sph_retro_np,
        "S_F_disk_dTM_38cm_retro_N2_Hz": S_disk_dTM_retro_np,
        "S_F_repulsive_1overr_tidal_vector_N2_Hz": S_tidal_rep_vec,
        "S_F_repulsive_1overr_tidal_scalar_N2_Hz": S_tidal_rep_sca,
        "C_tidal_nonrel": C_tidal_nr,
        "C_tidal_rel_vector": C_tidal_rel_vec,
        "C_tidal_rel_scalar": C_tidal_rel_sca,
        "ratio_S_F_cube_retro_to_LPF_conv": S_cube_retro_np / S_F_lpf_conv,
        "per_species": per_species_retro,
        "born_validity_thresholds": born_thresholds_lpf,
        "born_breakdown_at_CSL_req": born_breakdown_at_csl_req,
    }
    print("\n=== LPF Geometric Force-Noise Ceiling & Born-Breakdown Check ===")
    print(json.dumps(out["lpf_cnub_scattering_ceiling"], indent=2))

    out["macroscopic_and_lpf"] = {
        "r_C_cnub_m": r_C_cnub,
        "lam_LPF_at_1e-7m_s_inv": lam_lpf_1e7,
        "lam_LPF_at_rC_cnub_s_inv": lam_lpf_cnub,
        "H_LPF_at_rC_cnub_W_kg": H_lpf_cnub,
        "ratio_H_LPF_to_CSL_std": H_lpf_cnub / H_csl_si,
        "Gamma_dust_10um_CSL_std_s_inv": g_dust_std,
        "Gamma_dust_10um_LPF_rC_cnub_s_inv": g_dust_lpf,
        "Gamma_adler_latent_CSL_std_s_inv": g_adler_std,
        "Gamma_adler_latent_LPF_rC_cnub_s_inv": g_adler_lpf,
        "Gamma_eye_1e8_LPF_rC_cnub_s_inv": g_eye_lpf,
        "Gamma_dust_10um_CnuB_scalar_allowed_s_inv": gam_dust_cnub,
        "Gamma_1cm_dx1e7_CnuB_scalar_allowed_s_inv": gam_1cm_dx1e7_cnub,
        "Gamma_1cm_dx1cm_CnuB_scalar_allowed_s_inv": gam_1cm_dx1cm_cnub,
        "Gamma_1cm_dx1e7_CSL_std_s_inv": gam_1cm_dx1e7_csl,
        "Gamma_1cm_dx1cm_CSL_std_s_inv": gam_1cm_dx1cm_csl,
        "sommerfeld_alpha_over_v3_dust_10um_allowed": sommerfeld_v3_dust,
        "sommerfeld_alpha_over_v3_Ge_1cm_allowed": sommerfeld_v3_Ge1cm,
    }
    print("\n=== LPF Anti-Hermitian Bound & Macroscopic Localization Rates ===")
    print(json.dumps(out["macroscopic_and_lpf"], indent=2))

    # 9. Tremaine-Gunn Pauli overdensity limit (Milky Way v_esc = 550 km/s, 2 helicities per flavor)
    v_esc = 550.0e3 / C_LIGHT
    tg = {}
    for m_nu in [0.05, 0.12, 0.45]:
        p_esc = m_nu * v_esc
        n_max_per_flavor_eV3 = p_esc**3 / (3.0 * math.pi**2)  # g_s = 2: g_s/(6 pi^2) p_F^3
        tg[f"m={m_nu}eV"] = {
            "p_esc_eV": p_esc,
            "n_max_per_flavor_cm3": n_max_per_flavor_eV3 * CM_TO_EV_INV**3,
            "eta_TG_per_flavor": n_max_per_flavor_eV3 / N_NU_PER_FLAVOR_EV3,
        }
    out["tremaine_gunn"] = tg
    print("\n=== Tremaine-Gunn Pauli Limits (v_esc = 550 km/s) ===")
    print(json.dumps(tg, indent=2))

    # 10. Save CONUS+ (arXiv:2501.05206) standalone Ge CEvNS bound (for nu_e-universal trapping check)
    # 395 +/- 106 observed vs 347 +/- 59 predicted SM => 95% CL upper ratio R_max ~ (395 + 1.96*sqrt(106^2+59^2))/347
    R_max_conus = (395.0 + 1.96 * math.sqrt(106.0**2 + 59.0**2)) / 347.0
    E_nu_r = 3.0e6      # typical reactor antineutrino energy (eV)
    T_nr_r = 1.0e3      # Ge nuclear recoil threshold ~1 keV_nr (~160 eV_ee)
    M_Ge = 72.64 * M_N
    q_r = math.sqrt(2.0 * M_Ge * T_nr_r)
    QW_Ge = 40.64 - (1.0 - 4.0 * SIN2_TW) * 32.0
    # Scalar (no interference with SM): (g_nu g_N A)^2 / (2 G_F^2 Q_W^2 E^2 q^2) <= R_max - 1
    g_prod_conus_S = math.sqrt(2.0 * (R_max_conus - 1.0)) * G_F * (QW_Ge / 72.64) * E_nu_r * q_r
    # Vector (conservative constructive/destructive upper root): |1 + 2 g_nu g_N A / (G_F Q_W q^2)|^2 <= R_max
    # Wait: SM g_V^n = -0.5 => |1 - 2 g_nu g_N A / (G_F Q_W q^2)| <= sqrt(R_max) => upper root sqrt(R_max) + 1
    g_prod_conus_V = (math.sqrt(R_max_conus) + 1.0) * G_F * (QW_Ge / 72.64) * q_r**2 / 2.0
    out["conus_plus_standalone"] = {
        "R_max_95CL": R_max_conus,
        "E_nu_MeV": E_nu_r * 1e-6,
        "q_MeV": q_r * 1e-6,
        "QW_Ge": QW_Ge,
        "g_nu_g_N_scalar_m_lt_10MeV": g_prod_conus_S,
        "g_nu_g_N_vector_m_lt_10MeV": g_prod_conus_V,
    }
    print("\n=== Standalone CONUS+ (2501.05206) Estimate (nu_e universal, m << 10 MeV) ===")
    print(json.dumps(out["conus_plus_standalone"], indent=2))

    # Write results JSON
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved results to {out_path}")


if __name__ == "__main__":
    main()
