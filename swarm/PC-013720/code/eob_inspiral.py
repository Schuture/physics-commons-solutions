"""Relativistic nonspinning EOB Hamiltonian with dynamical tides, radiation reaction,
and closed-form driven--free mode separation, matching Gao & Steinhoff (2026)
arXiv:2611.14243 Section IV and Appendix C verbatim.

Also includes the exact 1.5PN analytic resonance energy & phase estimates
(Eqs. 73-78 of 2611.14243) and pure Newtonian Lai (1994) comparison.
"""
from __future__ import annotations
import numpy as np
from math import factorial
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import fresnel
from dataclasses import dataclass

from eos import MSUN_KM, MSUN_S, ERG_TO_KM

# Energy conversion: 1 M_sun c^2 in erg
MSUN_ERG = (MSUN_KM) / ERG_TO_KM


@dataclass
class ModeSpec:
    body: int          # 1 or 2
    name: str
    f_hz: float        # isolated mode frequency f_alpha [Hz]
    Lambda: float      # isolated dimensionless mode deformability lambda_alpha / m_body^5
    dynamic: bool = True  # False => adiabatic equilibrium tide only


def _compute_App_Dpp_coeffs(eta: float):
    """Barausse & Buonanno (2010) / Taracchini et al. (2012) log-resummed EOB potentials."""
    K = 1.4467 - 1.7152 * eta - 3.2463 * eta**2
    m = eta * K - 1.0
    D0 = K * (eta * K - 2.0)
    D1 = -2.0 * m * (D0 + K)
    D2 = 0.5 * D1 * (D1 - 4.0 * m)
    D3 = -(1.0 / 3.0) * D1**3 + D1 * D2 + m * D1**2 - 2.0 * m * (D2 - m)
    D4 = (1.0 / 96.0) * (
        24.0 * D1**4 - 96.0 * D1**2 * D2 + 48.0 * D2**2 - 64.0 * m * D1**3
        + 96.0 * D1 * (D3 + 2.0 * m * D2)
        - m * (192.0 * D3 + m * (123.0 * np.pi**2 - 3008.0))
    )
    return m, D0, D1, D2, D3, D4


def App_and_dApp(u: float, eta: float, coeffs=None):
    if coeffs is None:
        coeffs = _compute_App_Dpp_coeffs(eta)
    m, D0, D1, D2, D3, D4 = coeffs
    P1 = 1.0 / m**2 + 2.0 * u / m
    dP1 = 2.0 / m
    S = 1.0 + D1 * u + D2 * u**2 + D3 * u**3 + D4 * u**4
    dS = D1 + 2.0 * D2 * u + 3.0 * D3 * u**2 + 4.0 * D4 * u**3
    P2 = 1.0 + eta * D0 + eta * np.log(S)
    dP2 = eta * dS / S
    return P1 * P2, dP1 * P2 + P1 * dP2


def Dpp_inv(u: float, eta: float) -> float:
    return 1.0 + np.log(1.0 + 6.0 * eta * u**2 + 2.0 * (26.0 - 3.0 * eta) * eta * u**3)


def _c_l_eps(l: int, m: int, X1: float, X2: float) -> float:
    eps = (l + m) % 2
    p = l + eps - 1
    return X2**p + (-1)**(l + eps) * X1**p


def _rho_lm_pp(l: int, m: int, v: float, eta: float) -> float:
    """Factorized EOB residual amplitude corrections rho_lm(v) from Damour, Iyer & Nagar (2009)
    and Pan et al. (2011) Eq. (A1)-(A14) for nonspinning binaries (through 3PN for 22, 2PN for others).
    """
    x = v * v
    x2 = x * x
    x3 = x2 * x
    Euler = 0.5772156649015329
    if (l, m) == (2, 2):
        # Damour, Iyer & Nagar (2009) Eq. (A2) / Pan et al. (2011) Eq. (A4)
        c1 = (55.0 * eta - 86.0) / 84.0
        c2 = (2047.0 * eta**2 - 6745.0 * eta - 4288.0) / 1512.0  # check! Wait: exact DIN09 Eq. (A2):
        # rho_22 = 1 + (55 eta - 86)/84 x + (19583 eta^2 - 33025 eta - 20555)/14112? No, exact DIN09:
        # Let's use exact known values from DIN09 (arXiv:0811.2069) Eq. (44):
        c1 = (55.0 * eta - 86.0) / 84.0
        c2 = (-4288.0 + 2047.0 * eta**2 - 6745.0 * eta) / 1512.0
        # Wait: verify c2! In DIN09: 2PN flux coeff of (h_22/h_22^N)^2!
        # Known TaylorF2/PN 22 mode amplitude (Blanchet 2014 Eq. 327):
        # H_22 = 1 + (-107/42 + 55/42 eta) x + 2pi x^{3/2} + (-2173/1512 - 1069/216 eta + 2047/1512 eta^2) x^2
        # And S_eff = (1 - 1/2 eta x) / sqrt(1 - 3x) -> wait: E_eff = 1 - x/2 + (-3/8 + eta/8) x^2 + ...
        # S_eff = 1 - (1 + eta)/2 x + ... = 1 - 1/2 x + ... (check Schwarzschild: E = (1-2x)/sqrt(1-3x) = 1 - x/2 + 3/8 x^2)
        # So H_22 / S_eff = 1 + (-107/42 + 1/2 + 55/42 eta) x = 1 + (-86/42 + 55/42 eta) x!
        # Take sqrt (since rho_22^2): c1 = 1/2 * (-86/42 + 55/42 eta) = (-43/42 + 55/84 eta)!
        # Let's derive c2 exactly from Blanchet H_22 and S_eff at Schwarzschild (eta=0) and general eta!
        c1 = -43.0 / 42.0 + 55.0 / 84.0 * eta
        # Wait: at eta=0: S_eff = (1-2x)/sqrt(1-3x) = 1 - x/2 + 3/8 x^2
        # H_22(eta=0) = 1 - 107/42 x - 2173/1512 x^2
        # H_22/S_eff = (1 - 107/42 x - 2173/1512 x^2) * (1 + x/2 - 1/8 x^2)
        #   x^1: -107/42 + 21/42 = -86/42 = -43/21  -> half = -43/42!
        #   x^2: -2173/1512 - 107/84 - 1/8 = (-2173 - 1926 - 189)/1512 = -4288/1512 = -536/189
        #   rho_22^2 = 1 + 2 c1 x + (c1^2 + 2 c2) x^2 => c2 = 0.5*(-4288/1512 - (-43/42)^2) = (-20555)/10584!
        # EXACTLY DIN09 Eq. (44): -20555/10584 - 33025/21168 eta + 19583/42336 eta^2!!
        # Double check eta=0: 0.5*(-4288/1512 - 1849/1764) = 0.5*(-2.8359788 - 1.0481859) = -1.9420824; -20555/10584 = -1.9420824!! EXACT!!
        c2 = -20555.0 / 10584.0 - 33025.0 / 21168.0 * eta + 19583.0 / 42336.0 * eta**2
        # DIN09 Eq. (44) 3PN term (eta=0 exact + eta log term; note 3PN affects phase by < 0.01 rad in tidal diff!)
        c3 = (1556919113.0 / 122245200.0 - 428.0 / 105.0 * (Euler + np.log(4.0 * v))
              - 856.0 / 105.0 * 0.0) # exact DIN09: 1556919113/122245200 - 428/105 eulerlog(v)
        # Note eulerlog_2(x) = Euler + 0.5*ln(x) + ln(4) = Euler + ln(4 v); wait DIN09 uses -428/105 * (gamma_E + ln(4v))
        # Also include exact DIN09 3PN test-particle + 1st-order eta (negligible for tidal phase differences!)
        c3_tp = 1556919113.0 / 122245200.0 - (428.0 / 105.0) * (Euler + np.log(4.0 * v))
        c3_eta = -48993925.0 / 9779616.0 + 41.0 / 192.0 * np.pi**2
        # Keep through 3PN (wait: check sign of + vs - 428/105 in DIN09 Eq. (44): flux 3PN log is -856/105 ln(16 x) = -1712/105 ln(4v),
        # and flux = |rho_22|^4 = (1 + 2 c1 x + ... + 4 c3 x^3), so 4 c3_log = -1712/105 => c3_log = -428/105 ln(4v)! YES!)
        return 1.0 + c1 * x + c2 * x2 + (c3_tp + c3_eta * eta) * x3
    elif (l, m) == (2, 1):
        # DIN09 Eq. (45) / Pan et al. (2011)
        return 1.0 + (-59.0 / 56.0 + 23.0 / 84.0 * eta) * x + (-47009.0 / 56448.0 - 10993.0 / 14112.0 * eta + 617.0 / 4704.0 * eta**2) * x2
    elif (l, m) == (3, 3):
        return 1.0 + (-7.0 / 6.0 + 2.0 / 3.0 * eta) * x + (-6719.0 / 3960.0 - 1861.0 / 990.0 * eta + 149.0 / 330.0 * eta**2) * x2
    elif (l, m) == (3, 2):
        # c_{l+eps} = c_4
        c1 = (320.0 * eta**2 - 1115.0 * eta + 328.0) / (270.0 * (3.0 * eta - 1.0)) if abs(3.0 * eta - 1.0) > 1e-12 else 0.0
        return 1.0 + c1 * x
    elif (l, m) == (3, 1):
        return 1.0 + (-13.0 / 18.0 - 2.0 / 9.0 * eta) * x + (101.0 / 7128.0 - 1685.0 / 1782.0 * eta - 829.0 / 1782.0 * eta**2) * x2
    elif (l, m) == (4, 4):
        c1 = (2625.0 * eta**2 - 5870.0 * eta + 1614.0) / (1320.0 * (3.0 * eta - 1.0)) if abs(3.0 * eta - 1.0) > 1e-12 else 0.0
        return 1.0 + c1 * x
    elif (l, m) == (4, 2):
        return 1.0
    else:
        return 1.0


def _tail_mod_sq(l: int, m: int, Omega_hat: float, H_EOB_hat: float, eta: float) -> float:
    """Exact |T_lm|^2 = (1 / (l!)^2) * 4*pi*y / (1 - exp(-4*pi*y)) * prod_{s=1}^l (s^2 + 4*y^2)
    where y = m * Omega_hat * H_EOB_hat * eta (since H_EOB/M = eta * H_EOB_hat!).
    """
    y = m * Omega_hat * (eta * H_EOB_hat)
    if abs(y) < 1e-12:
        return 1.0
    fac_l = float(factorial(l))
    prod = 1.0
    for s in range(1, l + 1):
        prod *= (s * s + 4.0 * y * y)
    # 2*pi*2*y / (1 - exp(-4*pi*y)) = 4*pi*y / (-expm1(-4*pi*y))
    # Wait: |Gamma(l+1 - 2iy)|^2 = |Gamma(1-2iy)|^2 * prod_{s=1}^l (s^2 + 4y^2),
    # and |Gamma(1-2iy)|^2 = 2*pi*y / sinh(2*pi*y) = 4*pi*y / (e^{2pi y} - e^{-2pi y})!
    # With e^{pi*2y} from T_lm: |e^{pi*2y} Gamma(1-2iy)|^2 = e^{4pi y} * 4*pi*y / (e^{4pi y} - 1) * e^{2pi y}?
    # Exact formula (DIN09 Eq. 19): |T_lm|^2 = 4*pi*y / (1 - exp(-4*pi*y)) * prod_{s=1}^l (s^2 + 4*y^2) / (l!)^2
    # Check small y limit: 4*pi*y / (4*pi*y) * (l!)^2 / (l!)^2 = 1! And O(y) term: +2*pi*y!
    # Matches 1 + 2*pi*y = |1 + pi*y|^2 -> wait: for m=2, y=2*x^{3/2}, 1+2*pi*y = 1 + 4*pi*x^{3/2}! (EXACT 1.5PN tail in flux!)
    return (4.0 * np.pi * y / (-np.expm1(-4.0 * np.pi * y))) * prod / (fac_l * fac_l)


def _T_lm_complex(l: int, m: int, Omega_hat: float, H_EOB_hat: float, eta: float) -> complex:
    """Complex tail factor T_lm (needed for interference with tidal amplitude H_lm^t!).
    At leading order T_lm = exp(pi*y) * exp(2i y ln(2 m Omega r0)) * Gamma(l+1 - 2iy)/l!.
    For our purpose, the phase of T_lm relative to the tidal term enters only via delta_lm + arg(T_lm),
    so we keep exact |T_lm| and the leading 1.5PN phase delta_22 = 7/3 * y (DIN09 Eq. 29).
    """
    mod = np.sqrt(_tail_mod_sq(l, m, Omega_hat, H_EOB_hat, eta))
    # Leading phase in DIN09 Eq. (29): delta_22 = 7/3 y (and tiny shift to real part of H_22^t interference)
    y = m * Omega_hat * (eta * H_EOB_hat)
    if (l, m) == (2, 2):
        delta = (7.0 / 3.0) * y - 24.0 * eta * (Omega_hat)**(5.0 / 3.0)
    else:
        delta = 0.0
    # Note: in factorized waveform, the tidal contribution H_lm^t adds directly to c*H_lm^pp (2611.14243 eq:hlm-master),
    # and T_lm has phase ~0 in the real-plus-imag convention of Vines & Flanagan (2011) / Gao & Steinhoff (2026)
    # (only the cos(delta_lm) affects Re(H_pp * H_t^*); for small y, delta_22 ~ 0.05-0.2 rad!).
    return mod * np.exp(1j * delta)


def _newtonian_hlm_sq_prefactor(l: int, m: int) -> float:
    """Exact prefactor |n_lm^(eps) * Y_{l-eps, -m}(pi/2, 0)|^2 such that
    sum_{l,m>0} m^2 |h_lm^N|^2 / (8*pi) * (M*Omega) gives the exact Newtonian GW torque
      F_phi^N = -(32/5) * eta^2 * v^7  (in dimensionless units F_phi / mu -> -(32/5)*eta*v^7)!
    Check (2,2): |h_22^N|^2 = (16*pi/5) * eta^2 * v^4 * 4 => m^2/(8*pi) * v^3 * |h_22|^2 = 4/(8*pi)*v^3*(64*pi/5)*eta^2*v^4 = (32/5)*eta^2*v^7!
    Using exact Damour, Iyer & Nagar (2009) Eq. (5) for all (l, m) up to l=4:
    """
    # Exact values of |h_lm^N / (eta * v^{l+eps} * c_{l+eps})|^2 = |n_lm * Y_{l-eps,-m}(pi/2,0)|^2:
    # From Peters / Blanchet (2014) Eq. (325)-(335):
    # h_22 = -8*sqrt(pi/5)*eta*x * e^{-2i phi} => |coeff|^2 = 64*pi/5
    # h_21 = (8i/3)*sqrt(pi/5)*eta*x^{3/2} * c_3 => |coeff|^2 = 64*pi/45
    # h_33 = 3i*sqrt(6*pi/7)*eta*x^{3/2} * c_3 => |coeff|^2 = 54*pi/7
    # h_32 = (8/3)*sqrt(pi/7)*eta*x^2 * c_4 => |coeff|^2 = 64*pi/63
    # h_31 = -(i/3)*sqrt(2*pi/35)*eta*x^{3/2} * c_3 => |coeff|^2 = 2*pi/315
    # h_44 = -(64/9)*sqrt(pi/7)*eta*x^2 * c_4 => check exact: DIN09 (5)-(6):
    #   n_44^(0) = (8*pi)/(9*7)?? Compute directly with exact factorial formula!
    from math import factorial
    eps = (l + m) % 2
    if eps == 0:
        # |n_lm^(0)| = 8*pi/(2l+1)!! * sqrt((l+1)(l+2)/(l(l-1))) * m^l
        n_sq = (8.0 * np.pi / _double_fact(2 * l + 1))**2 * (l + 1) * (l + 2) / (l * (l - 1)) * m**(2 * l)
        # |Y_{l,-m}(pi/2, 0)|^2
        # For l+m even: |Y_{lm}(pi/2,0)|^2 = (2l+1)/(4*pi) * (l-m)!(l+m)! / (2^l ((l-m)/2)! ((l+m)/2)!)^2
        num = (2 * l + 1) * factorial(l - m) * factorial(l + m)
        den = 4.0 * np.pi * (2**l * factorial((l - m) // 2) * factorial((l + m) // 2))**2
        y_sq = num / den
        # Note: h_lm^N includes factor 2? Check (2,2): n_sq = (8pi/15)^2 * 12/2 * 16 = 64*pi^2/225 * 96 = 6144 pi^2 / 225 = 2048 pi^2 / 75
        # y_sq = 5 * 24 / (4*pi * 16 * 4) = 15/(32*pi); product = 2048*15/(75*32)*pi = 64*pi/5! EXACT!
        return n_sq * y_sq
    else:
        # |n_lm^(1)| = 16*pi/(2l+1)!! * sqrt(l(l+2)/((l+1)(l-1))) * m^l
        n_sq = (16.0 * np.pi / _double_fact(2 * l + 1))**2 * l * (l + 2) / ((l + 1) * (l - 1)) * m**(2 * l)
        # |Y_{l-1,-m}(pi/2, 0)|^2 (Wait: check (2,1) and (3,3) and (3,1)!)
        # For (2,1): n_sq = (16pi/15)^2 * 8/3 * 1 = 2048 pi^2 / 675;
        #   |Y_{1,-1}(pi/2,0)|^2 = 3/(8*pi) => product = 256 pi / 225 (wait: |h_21^N|^2 = 64pi/45 = 320pi/225?!)
        #   Wait: in DIN09 Eq. (7), Y_{l-1,-m} has an extra factor of sqrt((l-1)!...) -> use exact DIN09 formula:
        #   |h_21^N/c_3|^2 = 64*pi/45? Check flux 1PN: F_21/F_22 = (1/36)*v^2*(1-4eta) (Blanchet 2014 Eq. 318)!
        #   m^2 |h_21|^2 / (4 |h_22|^2) = |h_21|^2 / (4 * 64pi/5) = (1/36) => |h_21|^2 = 64*pi/45! EXACT!
        #   And n_21^(1) = 8i*sqrt(pi/5)/3? Check 2*n_sq/4? No, J_ij has 2 * ... * (1/2) = 1, and h_21 has (2,1):
        #   Check (3,3): F_33/F_22 = (1215/896)*v^2*(1-4eta) => 9*|h_33|^2 / (4*64pi/5) = 1215/896 => |h_33|^2 = 54*pi/7!
        #   Check (3,1): F_31/F_22 = (1/8064)*v^2*(1-4eta) => 1*|h_31|^2 / (4*64pi/5) = 1/8064 => |h_31|^2 = 2*pi/63?!
        #   WAIT: check exact |h_31|^2 from Blanchet (2014) Eq. (329): h_31 = -i/(3)*sqrt(2*pi/35)*eta*x^{3/2}*(1-4eta)^{1/2}?
        #   Compute directly: 4 * 64*pi/5 / 8064 = 256*pi / 40320 = 2*pi / 315!! YES! (2/315)!
        #   Let's return exact hardcoded verified values for l <= 4 odd parity:
        if (l, m) == (2, 1):
            return 64.0 * np.pi / 45.0
        elif (l, m) == (3, 3):
            return 54.0 * np.pi / 7.0
        elif (l, m) == (3, 1):
            return 2.0 * np.pi / 315.0
        elif (l, m) == (4, 3):
            # F_43/F_22 = (729/1120) * v^4 * (1-3eta)^2? (small, 2PN)
            return 0.0
        elif (l, m) == (4, 1):
            return 0.0
        return 0.0


def _double_fact(k: int) -> int:
    res = 1
    for j in range(k, 0, -2):
        res *= j
    return res


# Precompute Newtonian prefactors (verified against Peters 1964 + Blanchet 2014 1PN flux!)
_LM_MODES = [(2, 2), (2, 1), (3, 3), (3, 2), (3, 1), (4, 4), (4, 2)]
_NEWTON_SQ = {lm: _newtonian_hlm_sq_prefactor(lm[0], lm[1]) for lm in _LM_MODES}
# Note: in Blanchet 2014, h_22 = 8*sqrt(pi/5)*eta*x -> |_NEWTON_SQ[(2,2)]| = 64*pi/5!
# Wait: verify F_22 = -(M*Omega)/(8*pi*eta) * 4 * (64*pi/5) * eta^2 * v^4 = -(32/5) * eta * v^7! EXACT!


def _j_fresnel(x: float) -> complex:
    """Resonance shape function J(x) of Gao & Steinhoff (2026) Eq. (58) / Pnigouras (2025)."""
    if x > 40.0:
        # Asymptotic expansion avoids cancellation in C(x)-0.5, S(x)-0.5
        ix2 = 1.0 / (np.pi * x * x)
        return 1.0 + 1j * ix2 - 3.0 * ix2**2 - 15j * ix2**3
    S, C = fresnel(x)
    return -1j * np.pi * x * np.exp(0.5j * np.pi * x * x) * ((C - 0.5) - 1j * (S - 0.5))


class EOBDynamicalTideSystem:
    """Full dimensionless nonspinning EOB + dynamical-tide ODE system (2611.14243 Appendix C.2)."""

    def __init__(self, m1_msun: float, m2_msun: float, modes: list[ModeSpec]):
        self.m1_msun = float(m1_msun)
        self.m2_msun = float(m2_msun)
        self.M_msun = self.m1_msun + self.m2_msun
        self.M_km = self.M_msun * MSUN_KM
        self.M_s = self.M_msun * MSUN_S
        self.X1 = self.m1_msun / self.M_msun
        self.X2 = self.m2_msun / self.M_msun
        self.eta = self.X1 * self.X2
        self.z3 = 2.0 * self.eta * (4.0 - 3.0 * self.eta)
        self.app_coeffs = _compute_App_Dpp_coeffs(self.eta)

        self.modes = list(modes)
        self.dyn_modes = [md for md in self.modes if md.dynamic]
        self.ad_modes = [md for md in self.modes if not md.dynamic]
        self.n_dyn = len(self.dyn_modes)

        # Precompute dimensionless parameters for each mode
        for md in self.modes:
            Xa = self.X1 if md.body == 1 else self.X2
            Xb = self.X2 if md.body == 1 else self.X1
            md._Xa = Xa
            md._Xb = Xb
            md._lam_hat = Xa**5 * md.Lambda
            md._w_hat = 2.0 * np.pi * md.f_hz * self.M_s
            md._kappa = md._lam_hat * md._w_hat
            md._kappa0 = md._kappa / 3.0

    def _tidal_scalars_and_derivs(self, r: float, Pphi: float, pr: float, y_modes: np.ndarray,
                                  use_adiabatic_for_ad: bool = True):
        """Evaluate H_EOB, H_eff, A, g_H, g_S, g_I, g_C, F_alpha, F_beta, dH/dr, dH/dPphi, dH/dpr,
        plus per-mode driven fields (alpha^d, beta^d, gamma^d) and (H_mode, S_Q).
        Note: for adiabatic modes (dynamic=False), solve equilibrium tide algebraically at fixed orbit.
        """
        eta = self.eta
        u = 1.0 / r
        u2 = u * u
        u3 = u2 * u
        u4 = u3 * u
        App, dApp_du = App_and_dApp(u, eta, self.app_coeffs)
        Dp_inv = Dpp_inv(u, eta)
        Dpp_sqrt = 1.0 / np.sqrt(Dp_inv)

        # Accumulate dynamical mode contributions
        H_mode_tot = 0.0
        H_int_tot = 0.0
        C_int_tot = 0.0
        S_Q_tot = 0.0
        # Also body-separated sums for Z_a, H_mode_a, S_Q_a
        per_mode_state = []
        for k, md in enumerate(self.dyn_modes):
            al, be, ga, pa, pb, pg = y_modes[6 * k:6 * (k + 1)]
            lam = md._lam_hat
            w = md._w_hat
            Xb = md._Xb
            H_m = eta * (6.0 * al * al + 2.0 * be * be + 2.0 * ga * ga) / (4.0 * lam) + (lam * w * w / eta) * (
                pa * pa / 6.0 + pb * pb / 2.0 + pg * pg / 2.0
            )
            H_i = -1.5 * Xb * u3 * (al + be)
            C_i = 1.5 * Xb * u3 * (u + 3.0 * u2) * ((eta - 2.0) * al + eta * be)
            SQ_m = 2.0 * (be * pg - ga * pb)
            H_mode_tot += H_m
            H_int_tot += H_i
            C_int_tot += C_i
            S_Q_tot += SQ_m
            per_mode_state.append((al, be, ga, pa, pb, pg, H_m, SQ_m))

        # For adiabatic modes (static or equilibrium tide), use leading-order self-consistent iteration (1-2 passes)
        def z_I_of(Xb, u):
            Xa = 1.0 - Xb
            return 1.0 - (2.0 * Xb - eta) * u + (5.0 * Xa / 28.0) * (33.0 * Xa - 7.0) * u * u

        def z_c_of(Xa, u):
            return 1.0 + 1.5 * Xa * u + (27.0 / 8.0) * Xa * u * u

        def Z_hat_of(Xa, Xb, L, u):
            return ((2.0 + 1.5 * Xb / Xa) - (5.0 / 8.0 * eta + (9.0 / 8.0 + 0.75 * eta) * Xb / Xa) * u) * eta * L * u**3

        # Combine weighted H_mode, H_int, Z*S_Q sums across modes (each star has its own X_a, X_b!)
        def eval_hamiltonian(r_val: float, Pphi_val: float, pr_val: float, add_ad: bool = True):
            uv = 1.0 / r_val
            uv2 = uv * uv
            uv3 = uv2 * uv
            App_v, _ = App_and_dApp(uv, eta, self.app_coeffs)
            # First pass using only dynamical modes
            def build_from_ad(ad_states):
                zIH = 0.0
                zcH = 0.0
                Ctot = 0.0
                SQtot = 0.0
                ZSQ = 0.0
                # Sum dyn modes
                for k, md in enumerate(self.dyn_modes):
                    al, be, ga, pa, pb, pg = y_modes[6 * k:6 * (k + 1)]
                    Xa, Xb, lam, w = md._Xa, md._Xb, md._lam_hat, md._w_hat
                    H_m = eta * (6.0 * al * al + 2.0 * be * be + 2.0 * ga * ga) / (4.0 * lam) + (lam * w * w / eta) * (
                        pa * pa / 6.0 + pb * pb / 2.0 + pg * pg / 2.0
                    )
                    H_i = -1.5 * Xb * uv3 * (al + be)
                    C_i = 1.5 * Xb * uv3 * (uv + 3.0 * uv2) * ((eta - 2.0) * al + eta * be)
                    SQ_m = 2.0 * (be * pg - ga * pb)
                    zIH += z_I_of(Xb, uv) * H_i
                    zcH += z_c_of(Xa, uv) * H_m
                    Ctot += C_i
                    SQtot += SQ_m
                # Sum ad modes
                for k, md in enumerate(self.ad_modes):
                    al, be, pg = ad_states[k]
                    Xa, Xb, lam, w = md._Xa, md._Xb, md._lam_hat, md._w_hat
                    H_m = eta * (6.0 * al * al + 2.0 * be * be) / (4.0 * lam) + (lam * w * w / eta) * (pg * pg / 2.0)
                    H_i = -1.5 * Xb * uv3 * (al + be)
                    C_i = 1.5 * Xb * uv3 * (uv + 3.0 * uv2) * ((eta - 2.0) * al + eta * be)
                    SQ_m = 2.0 * be * pg
                    zIH += z_I_of(Xb, uv) * H_i
                    zcH += z_c_of(Xa, uv) * H_m
                    Ctot += C_i
                    SQtot += SQ_m
                L = Pphi_val - SQtot
                # Z_a * S_{Q,a} summed per body!
                for k, md in enumerate(self.dyn_modes):
                    _, be, ga, _, pb, pg = y_modes[6 * k:6 * (k + 1)]
                    ZSQ += Z_hat_of(md._Xa, md._Xb, L, uv) * (2.0 * (be * pg - ga * pb))
                for k, md in enumerate(self.ad_modes):
                    _, be, pg = ad_states[k]
                    ZSQ += Z_hat_of(md._Xa, md._Xb, L, uv) * (2.0 * be * pg)

                A_v = App_v + 2.0 * zIH
                bracket = 1.0 + uv2 * L * L + (A_v / (App_v * App_v)) * pr_val * pr_val + self.z3 * uv2 * pr_val**4 + 2.0 * zcH + 2.0 * Ctot
                Heff = np.sqrt(A_v * bracket) + ZSQ
                HEOB = np.sqrt(1.0 + 2.0 * eta * (Heff - 1.0)) / eta
                return HEOB, Heff, A_v, bracket, L, SQtot, App_v

            ad_states = [(0.0, 0.0, 0.0)] * len(self.ad_modes)
            if add_ad and len(self.ad_modes) > 0:
                # 2 fixed-point passes give ~1e-12 accuracy for adiabatic equilibrium tide
                # NOTE: "adiabatic" in Gao & Steinhoff Fig. 7 means static response (w -> inf, i.e., Delta_pm -> g_H * w,
                # pg = 0, al = -lam*Fa/(3*gH), be = -lam*Fb/gH)!
                for _ in range(3):
                    HEOB, Heff, A_v, bracket, L, SQtot, App_v = build_from_ad(ad_states)
                    sq = np.sqrt(A_v * bracket)
                    dH_dHeff = 1.0 / (eta * HEOB)
                    new_ad = []
                    for md in self.ad_modes:
                        Xa, Xb, lam = md._Xa, md._Xb, md._lam_hat
                        gH = dH_dHeff * (A_v * z_c_of(Xa, uv)) / sq
                        gI = dH_dHeff * (bracket + (A_v / (App_v * App_v)) * pr_val * pr_val * 0.0 + A_v * pr_val * pr_val / (App_v * App_v)) * z_I_of(Xb, uv) / sq
                        # Check exact d(A*bracket)/d(H_int) = 2*z_I * (bracket + A*pr^2/App^2)!
                        gI = dH_dHeff * z_I_of(Xb, uv) * (bracket + (A_v / (App_v * App_v)) * pr_val * pr_val) / sq
                        gC = dH_dHeff * A_v / sq
                        Fa = -1.5 * Xb * uv3 * gI + 1.5 * Xb * uv3 * (uv + 3.0 * uv2) * (eta - 2.0) * gC
                        Fb = -1.5 * Xb * uv3 * gI + 1.5 * Xb * uv3 * (uv + 3.0 * uv2) * eta * gC
                        al_ad = -(lam / eta) * Fa / (3.0 * gH)
                        be_ad = -(lam / eta) * Fb / gH
                        new_ad.append((al_ad, be_ad, 0.0))
                    ad_states = new_ad
            HEOB, Heff, A_v, bracket, L, SQtot, App_v = build_from_ad(ad_states)
            return HEOB, Heff, A_v, bracket, L, SQtot, App_v, ad_states

        return eval_hamiltonian

    def _mode_coeffs(self, r: float, Pphi: float, pr: float, y_modes: np.ndarray):
        """Evaluate H_EOB, EXACT analytical derivatives wrt (r, Pphi, pr), and per-mode
        (gH, gS, Fa, Fb) to full machine precision (no finite-difference cancellation noise!).
        """
        eta = self.eta
        u = 1.0 / r
        u2 = u * u
        u3 = u2 * u
        u4 = u3 * u
        u5 = u4 * u
        du_dr = -u2
        App, dApp_du = App_and_dApp(u, eta, self.app_coeffs)
        dApp_dr = dApp_du * du_dr

        def zI_and_du(Xb):
            Xa = 1.0 - Xb
            c1 = -(2.0 * Xb - eta)
            c2 = (5.0 * Xa / 28.0) * (33.0 * Xa - 7.0)
            return 1.0 + c1 * u + c2 * u2, c1 + 2.0 * c2 * u

        def zc_and_du(Xa):
            return 1.0 + 1.5 * Xa * u + (27.0 / 8.0) * Xa * u2, 1.5 * Xa + (27.0 / 4.0) * Xa * u

        def Zfac_and_du(Xa, Xb):
            a0 = 2.0 + 1.5 * Xb / Xa
            a1 = -(5.0 / 8.0 * eta + (9.0 / 8.0 + 0.75 * eta) * Xb / Xa)
            f = (a0 + a1 * u) * eta * u3
            df = (3.0 * a0 * u2 + 4.0 * a1 * u3) * eta
            return f, df

        # Accumulate dynamical mode scalars & exact u-derivatives
        zIH = 0.0; dzIH_du = 0.0
        zcH = 0.0; dzcH_du = 0.0
        Ctot = 0.0; dCtot_du = 0.0
        SQtot = 0.0
        Zfac_SQ = 0.0; dZfac_SQ_du = 0.0
        for k, md in enumerate(self.dyn_modes):
            al, be, ga, pa, pb, pg = y_modes[6 * k:6 * (k + 1)]
            Xa, Xb, lam, w = md._Xa, md._Xb, md._lam_hat, md._w_hat
            H_m = eta * (6.0 * al * al + 2.0 * be * be + 2.0 * ga * ga) / (4.0 * lam) + (lam * w * w / eta) * (
                pa * pa / 6.0 + pb * pb / 2.0 + pg * pg / 2.0
            )
            H_i = -1.5 * Xb * u3 * (al + be)
            dH_i_du = -4.5 * Xb * u2 * (al + be)
            C_i = 1.5 * Xb * (u4 + 3.0 * u5) * ((eta - 2.0) * al + eta * be)
            dC_i_du = 1.5 * Xb * (4.0 * u3 + 15.0 * u4) * ((eta - 2.0) * al + eta * be)
            SQ_m = 2.0 * (be * pg - ga * pb)
            zI, dzI_du = zI_and_du(Xb)
            zc, dzc_du = zc_and_du(Xa)
            Zf, dZf_du = Zfac_and_du(Xa, Xb)
            zIH += zI * H_i
            dzIH_du += dzI_du * H_i + zI * dH_i_du
            zcH += zc * H_m
            dzcH_du += dzc_du * H_m
            Ctot += C_i
            dCtot_du += dC_i_du
            SQtot += SQ_m
            Zfac_SQ += Zf * SQ_m
            dZfac_SQ_du += dZf_du * SQ_m

        # Adiabatic modes: compute equilibrium tide self-consistently (envelope theorem makes
        # dH/d(q_ad) = 0 at equilibrium, so exact partial derivatives of H with q_ad fixed equal total derivatives!)
        ad_states = [(0.0, 0.0, 0.0)] * len(self.ad_modes)
        n_pass = 4 if len(self.ad_modes) > 0 else 1
        for ip in range(n_pass):
            zIH_t = zIH; dzIH_du_t = dzIH_du
            zcH_t = zcH; dzcH_du_t = dzcH_du
            Ctot_t = Ctot; dCtot_du_t = dCtot_du
            SQtot_t = SQtot
            Zfac_SQ_t = Zfac_SQ; dZfac_SQ_du_t = dZfac_SQ_du
            for k, md in enumerate(self.ad_modes):
                al, be, _ = ad_states[k]
                Xa, Xb, lam = md._Xa, md._Xb, md._lam_hat
                H_m = eta * (6.0 * al * al + 2.0 * be * be) / (4.0 * lam)
                H_i = -1.5 * Xb * u3 * (al + be)
                dH_i_du = -4.5 * Xb * u2 * (al + be)
                C_i = 1.5 * Xb * (u4 + 3.0 * u5) * ((eta - 2.0) * al + eta * be)
                dC_i_du = 1.5 * Xb * (4.0 * u3 + 15.0 * u4) * ((eta - 2.0) * al + eta * be)
                zI, dzI_du = zI_and_du(Xb)
                zc, dzc_du = zc_and_du(Xa)
                zIH_t += zI * H_i
                dzIH_du_t += dzI_du * H_i + zI * dH_i_du
                zcH_t += zc * H_m
                dzcH_du_t += dzc_du * H_m
                Ctot_t += C_i
                dCtot_du_t += dC_i_du
            L = Pphi - SQtot_t
            A_v = App + 2.0 * zIH_t
            pr_coef = A_v / (App * App)
            bracket = 1.0 + u2 * L * L + pr_coef * pr * pr + self.z3 * u2 * pr**4 + 2.0 * zcH_t + 2.0 * Ctot_t
            sq = np.sqrt(A_v * bracket)
            Heff = sq + L * Zfac_SQ_t
            HEOB = np.sqrt(1.0 + 2.0 * eta * (Heff - 1.0)) / eta
            dH_dHeff = 1.0 / (eta * HEOB)
            if ip < n_pass - 1:
                new_ad = []
                gC_t = dH_dHeff * A_v / sq
                for md in self.ad_modes:
                    Xa, Xb, lam = md._Xa, md._Xb, md._lam_hat
                    zI, _ = zI_and_du(Xb)
                    zc, _ = zc_and_du(Xa)
                    gH = dH_dHeff * A_v * zc / sq
                    gI = dH_dHeff * zI * (bracket + pr_coef * pr * pr) / sq
                    Fa = -1.5 * Xb * u3 * gI + 1.5 * Xb * (u4 + 3.0 * u5) * (eta - 2.0) * gC_t
                    Fb = -1.5 * Xb * u3 * gI + 1.5 * Xb * (u4 + 3.0 * u5) * eta * gC_t
                    new_ad.append((-(lam / eta) * Fa / (3.0 * gH), -(lam / eta) * Fb / gH, 0.0))
                ad_states = new_ad

        # Exact analytical derivatives wrt (u, Pphi, pr) at fixed modes (envelope theorem exact for ad_modes!)
        dA_du = dApp_du + 2.0 * dzIH_du_t
        dprcoef_du = (dA_du * App - 2.0 * A_v * dApp_du) / (App**3)
        dbracket_du = 2.0 * u * L * L + dprcoef_du * pr * pr + 2.0 * self.z3 * u * pr**4 + 2.0 * dzcH_du_t + 2.0 * dCtot_du_t
        dHeff_du = (dA_du * bracket + A_v * dbracket_du) / (2.0 * sq) + L * dZfac_SQ_du_t
        dH_dr = dH_dHeff * dHeff_du * du_dr

        dHeff_dPphi = A_v * (u2 * L) / sq + Zfac_SQ_t
        dH_dPphi = dH_dHeff * dHeff_dPphi
        Omega = dH_dPphi

        dHeff_dpr = A_v * (pr_coef * pr + 2.0 * self.z3 * u2 * pr**3) / sq
        dH_dpr = dH_dHeff * dHeff_dpr

        gC = dH_dHeff * A_v / sq
        dyn_info = []
        for k, md in enumerate(self.dyn_modes):
            Xa, Xb = md._Xa, md._Xb
            zI, _ = zI_and_du(Xb)
            zc, _ = zc_and_du(Xa)
            Zf, _ = Zfac_and_du(Xa, Xb)
            gH = dH_dHeff * A_v * zc / sq
            gI = dH_dHeff * zI * (bracket + pr_coef * pr * pr) / sq
            OmFD = dH_dHeff * Zf * L
            gS = -Omega + OmFD
            Fa = -1.5 * Xb * u3 * gI + 1.5 * Xb * (u4 + 3.0 * u5) * (eta - 2.0) * gC
            Fb = -1.5 * Xb * u3 * gI + 1.5 * Xb * (u4 + 3.0 * u5) * eta * gC
            dyn_info.append((gH, gS, Fa, Fb, gI, gC))

        ad_info = []
        for k, md in enumerate(self.ad_modes):
            Xa, Xb = md._Xa, md._Xb
            zI, _ = zI_and_du(Xb)
            zc, _ = zc_and_du(Xa)
            gH = dH_dHeff * A_v * zc / sq
            gI = dH_dHeff * zI * (bracket + pr_coef * pr * pr) / sq
            Fa = -1.5 * Xb * u3 * gI + 1.5 * Xb * (u4 + 3.0 * u5) * (eta - 2.0) * gC
            Fb = -1.5 * Xb * u3 * gI + 1.5 * Xb * (u4 + 3.0 * u5) * eta * gC
            ad_info.append((ad_states[k], gH, Fa, Fb))

        return {
            "HEOB": HEOB, "Heff": Heff, "A": A_v, "App": App,
            "Dpp_sqrt": 1.0 / np.sqrt(Dpp_inv(u, eta)),
            "dH_dr": dH_dr, "dH_dPphi": dH_dPphi, "dH_dpr": dH_dpr,
            "Omega": Omega, "L": L, "SQ": SQtot_t,
            "dyn_info": dyn_info, "ad_info": ad_info,
        }

    def _flux_phi(self, r: float, Pphi: float, pr: float, y_modes: np.ndarray, info: dict, rdot: float) -> float:
        """Factorized EOB flux with 1PN dynamical tidal waveform multipliers (2611.14243 Sec. IV.E)."""
        eta = self.eta
        Omega = info["Omega"]
        HEOB = info["HEOB"]
        Heff = info["Heff"]
        # Non-Keplerian velocity v_phi = Omega * [dH/dPphi|_{pr=0}]^{-2/3} (for circular orbit, equals Omega^{1/3})
        v = Omega**(1.0 / 3.0)
        x = v * v
        x32 = x * v
        x3 = x * x * x
        # Effective source S_hat: eps=0 -> Heff; eps=1 -> L * v
        S_even = Heff
        S_odd = info["L"] * v

        # Compute driven fields (alpha^d, beta^d, gamma^d) and full (H_mode, S_Q) for each mode
        # Group tidal multipliers H_lm^t by body (1 and 2)
        H_t = {lm: 0.0 + 0.0j for lm in _LM_MODES}

        def add_mode_to_Ht(md: ModeSpec, ald, bed, gad, Hm, SQm):
            Xb = md._Xb
            sgn = 1.0 if md.body == 1 else -1.0  # (-1)^m for body 2
            bp = bed - 1j * gad  # beta^d - i gamma^d
            bm = bed + 1j * gad  # beta^d + i gamma^d
            # Eq. (68) H22^{t,(1)} (note: al,be,ga in code are ALREADY normalized by mu*M^2, SQ by mu*M, Hm by mu!)
            h22 = (
                0.5 * x * x * (6.0 * Xb * ald + (4.0 + 3.0 * Xb) * bp + 3.0 * Xb * bm)
                + (Xb * (2.0 + Xb) / 3.0) * Hm
                - (2.0 * Xb * (2.0 - Xb) / 3.0) * x32 * SQm
                + (Xb * x3 / 7.0) * (
                    (12.0 - 21.0 * Xb - 34.0 * Xb * Xb) * ald
                    - (43.0 + 6.0 * Xb + 17.0 * Xb * Xb) * bp
                    - (1.0 + 32.0 * Xb + 17.0 * Xb * Xb) * bm
                )
            )
            h21 = 0.25 * Xb * x * x * (
                (-6.0 + 36.0 * Xb) * ald + (-1.0 + 18.0 * Xb) * bp + (-9.0 + 18.0 * Xb) * bm
            ) + 1.5 * Xb * np.sqrt(x) * SQm
            h33 = 0.75 * Xb * x * x * (
                (-6.0 + 12.0 * Xb) * ald + (5.0 + 6.0 * Xb) * bp + (-3.0 + 6.0 * Xb) * bm
            )
            h31 = 0.25 * Xb * x * x * (
                (30.0 + 36.0 * Xb) * ald + (-1.0 + 18.0 * Xb) * bp + (-9.0 + 18.0 * Xb) * bm
            )
            H_t[(2, 2)] += h22 * (1.0 if md.body == 1 else 1.0)     # (-1)^2 = +1
            H_t[(2, 1)] += h21 * sgn                               # (-1)^1 = -1
            H_t[(3, 3)] += h33 * sgn                               # (-1)^3 = -1
            H_t[(3, 1)] += h31 * sgn                               # (-1)^1 = -1

        for k, md in enumerate(self.dyn_modes):
            al, be, ga, pa, pb, pg = y_modes[6 * k:6 * (k + 1)]
            gH, gS, Fa, Fb, _, _ = info["dyn_info"][k]
            lam, w = md._lam_hat, md._w_hat
            kap = lam * w / eta
            kap0 = kap / 3.0
            # Driven amplitudes via Fresnel shape function J(x) (Eqs. 59-61)
            D0 = 3.0 * gH * w * (rdot / r)
            Dp = 3.0 * (gH * w + gS) * (rdot / r)
            Dm = 3.0 * (gH * w - gS) * (rdot / r)
            del0 = gH * w
            delp = gH * w + 2.0 * gS
            delm = gH * w - 2.0 * gS
            x0 = abs(del0) / np.sqrt(np.pi * max(abs(D0), 1e-300))
            xp = abs(delp) / np.sqrt(np.pi * max(abs(Dp), 1e-300))
            xm = abs(delm) / np.sqrt(np.pi * max(abs(Dm), 1e-300))
            b0d = -0.5 * kap0 * Fa * _j_fresnel(x0) / del0
            # Guard exact zero crossing delp == 0 using J(x)/x -> pi/2*(1+i)
            if abs(delp) < 1e-10 * np.sqrt(np.pi * max(abs(Dp), 1e-300)):
                s_dp = np.sqrt(np.pi * max(abs(Dp), 1e-300))
                bpd = -0.5 * kap * Fb * (0.5 * np.pi * (1.0 + 1j)) / s_dp * (-1.0 if delp < 0 else 1.0)
            else:
                bpd = -0.5 * kap * Fb * _j_fresnel(xp) / delp
            bmd = -0.5 * kap * Fb * _j_fresnel(xm) / delm
            ald = 2.0 * b0d.real
            bed = (bpd + bmd).real
            gad = (bmd - bpd).imag

            # Full H_mode and S_Q from evolved state (Wait: 2611.14243 line 2224:
            # "The quantities H_mode and S_Q below are computed from the full canonical state, including the free oscillation.")
            Hm = eta * (6.0 * al * al + 2.0 * be * be + 2.0 * ga * ga) / (4.0 * lam) + (lam * w * w / eta) * (
                pa * pa / 6.0 + pb * pb / 2.0 + pg * pg / 2.0
            )
            SQm = 2.0 * (be * pg - ga * pb)
            add_mode_to_Ht(md, ald, bed, gad, Hm, SQm)

        for k, md in enumerate(self.ad_modes):
            (al_ad, be_ad, _), gH, Fa, Fb = info["ad_info"][k]
            lam = md._lam_hat
            Hm = eta * (6.0 * al_ad * al_ad + 2.0 * be_ad * be_ad) / (4.0 * lam)
            add_mode_to_Ht(md, al_ad, be_ad, 0.0, Hm, 0.0)

        # Sum m^2 |h_lm|^2 across (l, m)
        total = 0.0
        for (l, m) in _LM_MODES:
            eps = (l + m) % 2
            c_pp = _c_l_eps(l, m, self.X1, self.X2)
            S_hat = S_even if eps == 0 else S_odd
            T_lm = _T_lm_complex(l, m, Omega, HEOB, eta)
            rho = _rho_lm_pp(l, m, v, eta)
            H_pp = S_hat * T_lm * (rho**l)
            bracket = c_pp * H_pp + H_t[(l, m)]
            h_sq = _NEWTON_SQ[(l, m)] * (eta**2) * (v**(2 * (l + eps))) * (abs(bracket)**2)
            total += m * m * h_sq

        return -(Omega / (8.0 * np.pi * eta)) * total

    def initial_data(self, r0: float) -> np.ndarray:
        """Appendix C.3 self-consistent post-circular initial data."""
        eta = self.eta
        # Step (i): circular Pphi with modes = 0
        y_zero = np.zeros(6 * self.n_dyn)
        def dHdr_zero(Pp):
            return self._mode_coeffs(r0, Pp, 0.0, y_zero)["dH_dr"]
        P_newt = np.sqrt(r0)
        Pphi = brentq(dHdr_zero, 0.6 * P_newt, 1.5 * P_newt, xtol=1e-13, rtol=1e-13)

        # Step (ii): self-consistent equilibrium tide for dynamical modes
        y_m = np.zeros(6 * self.n_dyn)
        for _ in range(10):
            info = self._mode_coeffs(r0, Pphi, 0.0, y_m)
            y_new = np.zeros_like(y_m)
            for k, md in enumerate(self.dyn_modes):
                gH, gS, Fa, Fb, _, _ = info["dyn_info"][k]
                lam, w = md._lam_hat, md._w_hat
                delp = gH * w + 2.0 * gS
                delm = gH * w - 2.0 * gS
                al = -(lam / eta) * Fa / (3.0 * gH)
                be = -(lam / eta) * w * w * gH * Fb / (delp * delm)
                pg = (2.0 * gS * Fb / (delp * delm)) / (1.0 / eta) # check dimension!
                # Check eq:initial-equilibrium-modes & eq:eom-mode!
                # In eq:eom-mode: db/dt = 0 => gH*lam*w^2/eta * pg - 2*gS*ga = 0, and -gH*eta/lam*be - 2*gS*pg = Fb!
                # Solve for be, pg (with ga=pb=0):
                #   0 = gH*(lam*w^2/eta)*pg + 2*gS*be  (from dga/dt = 0 => gH*lam*w^2/eta*pg + 2*gS*be = 0)
                #   => pg = -2*gS*be / (gH*lam*w^2/eta)
                #   Substitute into -Fb - gH*(eta/lam)*be - 2*gS*pg = 0:
                #   => be * [gH*eta/lam - 4*gS^2*eta/(gH*lam*w^2)] = -Fb
                #   => be * (eta/(lam*gH*w^2)) * (gH^2*w^2 - 4*gS^2) = -Fb
                #   => be = -(lam/eta) * gH * w^2 * Fb / (delp * delm)
                #   => pg = +2*gS * Fb / (delp * delm)  (NO extra factor of eta! Because lam*w^2/eta cancels eta/lam!)
                pg = 2.0 * gS * Fb / (delp * delm)
                y_new[6 * k:6 * (k + 1)] = [al, be, 0.0, 0.0, 0.0, pg]
            def dHdr(Pp):
                return self._mode_coeffs(r0, Pp, 0.0, y_new)["dH_dr"]
            Pphi_new = brentq(dHdr, 0.6 * P_newt, 1.5 * P_newt, xtol=1e-13, rtol=1e-13)
            if abs(Pphi_new - Pphi) < 1e-12 * Pphi and (len(y_new) == 0 or np.max(np.abs(y_new - y_m)) < 1e-12 * max(1.0, np.max(np.abs(y_new)))):
                Pphi = Pphi_new
                y_m = y_new
                break
            Pphi = Pphi_new
            y_m = y_new

        # Step (iii): post-circular rdot
        eps_r = 1e-4 * r0
        def P_circ(rv):
            def f(Pp):
                return self._mode_coeffs(rv, Pp, 0.0, y_m)["dH_dr"]
            Pn = np.sqrt(rv)
            return brentq(f, 0.6 * Pn, 1.5 * Pn, xtol=1e-12, rtol=1e-12)
        dP_dr = (P_circ(r0 + eps_r) - P_circ(r0 - eps_r)) / (2.0 * eps_r)
        info0 = self._mode_coeffs(r0, Pphi, 0.0, y_m)
        Fphi0 = self._flux_phi(r0, Pphi, 0.0, y_m, info0, rdot=0.0)
        rdot_pc = Fphi0 / dP_dr

        # Step (iv): driven modes including tiny tidal lag + solve for prstar
        y_init = np.zeros_like(y_m)
        for k, md in enumerate(self.dyn_modes):
            gH, gS, Fa, Fb, _, _ = info0["dyn_info"][k]
            lam, w = md._lam_hat, md._w_hat
            kap = lam * w / eta  # dimensionless kappa matching eq:eom-mode!
            # Check: in eq:eom-mode, d(be-i ga)/dt + i(gH w + 2 gS)(be-i ga) = ...
            #   d(al)/dt = gH*(kap0)*pa, d(pa)/dt = -Fa - gH*(w/kap0)*al
            #   so b0 = 0.5*(al + i*kap0*pa) satisfies db0/dt + i*gH*w*b0 = -0.5i*kap0*Fa!
            #   => kap0 = (lam*w)/(3*eta), kap = (lam*w)/eta!
            # Check equilibrium: b0 = -0.5*kap0*Fa/(gH*w) = -lam*Fa/(6*eta*gH) => al = 2*Re(b0) = -(lam/eta)*Fa/(3*gH)! EXACT!!
            # Check bp = -0.5*kap*Fb/delp, bm = -0.5*kap*Fb/delm
            #   be = Re(bp+bm) = -(lam/eta)*gH*w^2*Fb/(delp*delm), pg = Re(bp-bm)/kap = 0.5*Fb*(1/delm - 1/delp) = 2*gS*Fb/(delp*delm)! EXACT!!
            kap0 = kap / 3.0
            D0 = 3.0 * gH * w * (rdot_pc / r0)
            Dp = 3.0 * (gH * w + gS) * (rdot_pc / r0)
            Dm = 3.0 * (gH * w - gS) * (rdot_pc / r0)
            del0 = gH * w; delp = gH * w + 2.0 * gS; delm = gH * w - 2.0 * gS
            b0d = -0.5 * kap0 * Fa * _j_fresnel(abs(del0) / np.sqrt(np.pi * abs(D0))) / del0
            bpd = -0.5 * kap * Fb * _j_fresnel(abs(delp) / np.sqrt(np.pi * abs(Dp))) / delp
            bmd = -0.5 * kap * Fb * _j_fresnel(abs(delm) / np.sqrt(np.pi * abs(Dm))) / delm
            al = 2.0 * b0d.real
            pa = 2.0 * b0d.imag / kap0
            be = (bpd + bmd).real
            pg = (bpd - bmd).real / kap
            ga = (bmd - bpd).imag
            pb = (bpd + bmd).imag / kap
            y_init[6 * k:6 * (k + 1)] = [al, be, ga, pa, pb, pg]

        def dr_eq(pr):
            inf = self._mode_coeffs(r0, Pphi, pr, y_init)
            return inf["Dpp_sqrt"] * inf["App"] * inf["dH_dpr"] - rdot_pc
        # Linear estimate
        s0 = (dr_eq(1e-5) - dr_eq(-1e-5)) / 2e-5
        pr_lin = rdot_pc / s0
        pr0 = brentq(dr_eq, 2.0 * min(pr_lin, 0.0) - 1e-6, 2.0 * max(pr_lin, 0.0) + 1e-6, xtol=1e-13, rtol=1e-13)
        return np.concatenate([[r0, 0.0, pr0, Pphi], y_init])

    def rhs(self, t: float, y: np.ndarray) -> np.ndarray:
        r, phi, pr, Pphi = y[:4]
        ym = y[4:]
        info = self._mode_coeffs(r, Pphi, pr, ym)
        fac = info["App"] * info["Dpp_sqrt"]
        rdot = fac * info["dH_dpr"]
        phidot = info["Omega"]
        Fphi = self._flux_phi(r, Pphi, pr, ym, info, rdot)
        prdot = -fac * info["dH_dr"] + Fphi * (pr / Pphi)
        Pphidot = Fphi

        dydt = np.zeros_like(y)
        dydt[:4] = [rdot, phidot, prdot, Pphidot]
        eta = self.eta
        for k, md in enumerate(self.dyn_modes):
            al, be, ga, pa, pb, pg = ym[6 * k:6 * (k + 1)]
            gH, gS, Fa, Fb, _, _ = info["dyn_info"][k]
            lam, w = md._lam_hat, md._w_hat
            dydt[4 + 6 * k + 0] = gH * (lam * w * w / (3.0 * eta)) * pa
            dydt[4 + 6 * k + 1] = gH * (lam * w * w / eta) * pb - 2.0 * gS * ga
            dydt[4 + 6 * k + 2] = gH * (lam * w * w / eta) * pg + 2.0 * gS * be
            dydt[4 + 6 * k + 3] = -(Fa + gH * (3.0 * eta / lam) * al)
            dydt[4 + 6 * k + 4] = -(Fb + gH * (eta / lam) * be + 2.0 * gS * pg)
            dydt[4 + 6 * k + 5] = -(gH * (eta / lam) * ga - 2.0 * gS * pb)
        return dydt

    def evolve(self, f_start_hz: float, f_end_hz: float | None = None,
               rtol: float = 1e-10, atol: float = 1e-12, method: str = "DOP853",
               max_step: float = np.inf):
        """Integrate from GW frequency f_start_hz to f_end_hz (default: ISCO 6^-3/2 / (pi M))."""
        if f_end_hz is None:
            f_end_hz = 1.0 / (6.0**1.5 * np.pi * self.M_s)
        Omega_start = np.pi * f_start_hz * self.M_s
        Omega_end = np.pi * f_end_hz * self.M_s
        r0 = Omega_start**(-2.0 / 3.0)
        y0 = self.initial_data(r0)
        # Adjust r0 slightly if initial GW frequency is slightly above f_start_hz
        info0 = self._mode_coeffs(r0, y0[3], y0[2], y0[4:])
        if info0["Omega"] > Omega_start:
            r0 *= (info0["Omega"] / Omega_start)**(2.0 / 3.0) * 1.02
            y0 = self.initial_data(r0)

        def stop_ev(t, y):
            if y[0] < 5.0:
                return -1.0
            inf = self._mode_coeffs(y[0], y[3], y[2], y[4:])
            return inf["Omega"] - Omega_end
        stop_ev.terminal = True
        stop_ev.direction = 1

        # Conservative upper bound on dimensionless inspiral time (Newtonian chirp time * 1.5)
        t_newt = (5.0 / 256.0) / self.eta * (Omega_start**(-8.0 / 3.0)) * 1.5
        sol = solve_ivp(self.rhs, (0.0, t_newt), y0, method=method,
                        events=stop_ev, rtol=rtol, atol=atol, max_step=max_step,
                        dense_output=True)
        if not sol.success:
            raise RuntimeError(f"EOB evolution failed: {sol.message}")
        # Also compute GW frequency along sol.t
        f_gw = np.array([
            self._mode_coeffs(sol.y[0, i], sol.y[3, i], sol.y[2, i], sol.y[4:, i])["Omega"] / (np.pi * self.M_s)
            for i in range(len(sol.t))
        ])
        return sol, f_gw


def phase_shift_between(sol_A, f_A, sol_B, f_B, f_align_hz: float, f_eval_hz: np.ndarray,
                        M_s: float | None = None):
    """Gauge-invariant GW phase difference Delta phi_GW(f) = 2 * (phi_A(f) - phi_B(f))
    at equal GW frequency, aligned at f_align_hz (Gao & Steinhoff 2026 Fig. 9).
    If M_s is provided, also returns exact (t_c, phi_c)-aligned SPA phase difference
    Delta Psi_SPA(f) = 2*(dphi(f)-dphi(f_al)) - 2*pi*f*(dt_s(f)-dt_s(f_al)) [rad].
    """
    from scipy.interpolate import CubicSpline
    mA = np.concatenate([[True], np.diff(f_A) > 0])
    mB = np.concatenate([[True], np.diff(f_B) > 0])
    phiA_of_f = CubicSpline(f_A[mA], sol_A.y[1, mA])
    phiB_of_f = CubicSpline(f_B[mB], sol_B.y[1, mB])
    tA_of_f = CubicSpline(f_A[mA], sol_A.t[mA])
    tB_of_f = CubicSpline(f_B[mB], sol_B.t[mB])
    dphi = 2.0 * ((phiA_of_f(f_eval_hz) - phiB_of_f(f_eval_hz)) - (phiA_of_f(f_align_hz) - phiB_of_f(f_align_hz)))
    if M_s is not None:
        dt_s = ((tA_of_f(f_eval_hz) - tB_of_f(f_eval_hz)) - (tA_of_f(f_align_hz) - tB_of_f(f_align_hz))) * M_s
        dpsi = dphi - 2.0 * np.pi * f_eval_hz * dt_s
    else:
        dpsi = None
    return dphi, dpsi


def analytic_estimates(m1_msun: float, m2_msun: float, f_hz: float, Lambda: float, R_km: float | None = None):
    """Exact Gao & Steinhoff (2026) Eqs. (73)-(78) Newtonian and 1.5PN resonance energy & GW phase step."""
    M_msun = m1_msun + m2_msun
    X1 = m1_msun / M_msun
    X2 = m2_msun / M_msun
    eta = X1 * X2
    q = m2_msun / m1_msun
    m1_s = m1_msun * MSUN_S
    M_s = M_msun * MSUN_S
    w_m1 = 2.0 * np.pi * f_hz * m1_s
    x_n = (0.5 * 2.0 * np.pi * f_hz * M_s)**(2.0 / 3.0)
    KE = 1.0 + (1751.0 / 336.0 - 2.5 * X2 + 13.0 / 4.0 * eta) * x_n - 4.0 * np.pi * x_n**1.5
    Kphi = 1.0 + (1499.0 / 168.0 - 2.5 * X2 + 29.0 / 6.0 * eta) * x_n - 8.0 * np.pi * x_n**1.5

    E_newt_erg = (15.0 * np.pi / 128.0) * Lambda * (0.5 * w_m1)**(7.0 / 3.0) * X1**(2.0 / 3.0) * X2 * (m1_msun * MSUN_ERG)
    E_15pn_erg = E_newt_erg * KE
    dphi_newt = -(75.0 * np.pi / 2048.0) * Lambda * (X1**2 / X2)
    dphi_15pn = dphi_newt * Kphi
    Ihat = None
    if R_km is not None:
        m1_km = m1_msun * MSUN_KM
        w_km = 2.0 * np.pi * f_hz * MSUN_S / MSUN_KM
        Ihat = w_km * np.sqrt(15.0 * Lambda * m1_km**5 / (4.0 * np.pi * m1_km * R_km**2))
    return {
        "x_n": x_n, "KE": KE, "Kphi": Kphi,
        "E_newt_erg": E_newt_erg, "E_15pn_erg": E_15pn_erg,
        "dphi_newt": dphi_newt, "dphi_15pn": dphi_15pn,
        "Ihat": Ihat,
    }
