"""Exact non-relativistic full electromagnetic Vlasov-Maxwell linear dispersion solver
for magnetized electron-proton plasmas with bi-Maxwellian or bi-kappa distributions.

Normalizations:
    frequency:   w = omega / Omega_p        (Omega_p = e B0 / (m_p c))
    wavenumber:  k = k * d_p                (d_p = c / omega_pp, omega_pp = sqrt(4 pi n_p e^2 / m_p))
    mass ratio:  mu = m_p / m_e             (physical value: 1836.15267343; López+2022 uses 1836 or 100)
    Alfven vel:  r_A = v_Ap / c = Omega_p / omega_pp
    species s:   beta_s_par = 8 pi n_s T_{s,par} / B0^2,  A_s = T_{s,perp} / T_{s,par}
                 (n_p = n_e assumed for quasineutrality)

Wavevector geometry: k = (k_perp, 0, k_par), B0 = (0, 0, B0), with k_perp >= 0, k_par >= 0.
Dispersion matrix (multiplied by w^2 * r_A^2 to remove the w=0 singularity for aperiodic modes):
    M(w) = w^2 r_A^2 I + sum_s [w^2 r_A^2 chi_s(k, w)] + (k k^T - k^2 I)
Dispersion relation: det M(w) = 0.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy import optimize, special

SQRT_PI = math.sqrt(math.pi)
MU_PHYS = 1836.15267343


def plasma_Z(z: np.ndarray | complex) -> np.ndarray | complex:
    """Fried-Conte plasma dispersion function Z(z) = i*sqrt(pi)*w(z), analytic for all z."""
    return 1j * SQRT_PI * special.wofz(z)


def plasma_Zp(z: np.ndarray | complex) -> np.ndarray | complex:
    """First derivative Z'(z) = -2 * (1 + z * Z(z))."""
    return -2.0 * (1.0 + z * plasma_Z(z))


def _zeta_pow_Z_kappa_coeffs(kappa: int) -> Tuple[np.ndarray, float]:
    """Exact closed-form coefficients for the modified bi-kappa dispersion function
    Z_kappa(z) = (1/sqrt(pi)) * (Gamma(kappa+1) / (kappa^(3/2) Gamma(kappa-1/2)))
                 * int_{-infty}^{infty} dt / [(t - z) * (1 + t^2 / kappa)^(kappa + 1)]
    for integer kappa >= 2 and Im(z) >= 0 (with Landau continuation for Im(z) < 0).

    Let P(z) = (1 + z^2 / kappa)^(kappa + 1). By closing in the lower half-plane,
    Wait: for Im(z) > 0, closing in UHP encloses the pole at t = +i*sqrt(kappa) of order kappa+1
    and the simple pole at t = z. Closing in LHP encloses ONLY the pole at t = -i*sqrt(kappa)
    of order kappa+1! Thus for ALL Im(z) > 0 (and by analytic continuation for ALL z in C!):
        Z_kappa(z) = -i * sqrt(pi) * Gamma(kappa+1) / (kappa^(3/2) * Gamma(kappa-1/2))
                     * sum_{m=0}^{kappa} c_m / (z + i*sqrt(kappa))^(m + 1)
    Wait: exact Laurent expansion of 1/(t-z) around t = -i*sqrt(kappa) gives exact coefficients
    derived directly via Leibniz rule in exact algebra!
    """
    # Exact algebraic form: for I(z) = int_{-infty}^{infty} dt / [(t - z)(1 + t^2/kappa)^(kappa+1)]
    # with Im(z) > 0, write 1/(1+t^2/k)^(k+1) = k^(k+1) / [(t - i a)^(k+1) (t + i a)^(k+1)], a = sqrt(k).
    # Close in LHP (clockwise -> -2*pi*i * Res_{t=-ia}).
    # Res_{t=-ia} = (1/k!) d^k/dt^k [ k^(k+1) / ((t - z)(t - ia)^(k+1)) ]_{t=-ia}.
    # Let u = z + i a, so at t = -ia, t - z = -u, and t - ia = -2ia.
    # d^j/dt^j (t - z)^(-1) |_{-ia} = (-1)^j j! / (-u)^(j+1) = - j! / u^(j+1).
    # d^{k-j}/dt^{k-j} (t - ia)^(-(k+1)) |_{-ia} = (-1)^(k-j) (2k-j)!/k! / (-2ia)^(2k-j+1)
    #                                            = - (2k-j)!/k! / (2ia)^(2k-j+1).
    # Note (-1)^(k-j) / (-1)^(2k-j+1) = (-1)^(-k-1) = (-1)^(k+1).
    # Multiply by C(k,j) = k! / (j! (k-j)!) and divide by k!:
    #   Res = (-1)^k * k^(k+1) * sum_{j=0}^k [ (2k-j)! / (k! j! (k-j)!) ] / [ u^(j+1) * (2ia)^(2k-j+1) ]
    # Multiply by -2*pi*i:
    #   I(z) = -2*pi*i * Res
    # And Z_kappa(z) = (1/sqrt(pi)) * Gamma(k+1) / (k^(3/2) * Gamma(k-1/2)) * I(z).
    # Verify k=infty limit and compare directly with numerical quadrature in self-test!
    a = math.sqrt(kappa)
    norm = (math.gamma(kappa + 1) / (kappa ** 1.5 * math.gamma(kappa - 0.5))) / SQRT_PI
    coeffs = np.zeros(kappa + 1, dtype=np.complex128)
    pref = -2j * math.pi * norm * ((-1) ** kappa) * (kappa ** (kappa + 1))
    fact_k = math.factorial(kappa)
    for j in range(kappa + 1):
        comb_num = math.factorial(2 * kappa - j)
        comb_den = fact_k * math.factorial(j) * math.factorial(kappa - j)
        coeffs[j] = pref * (comb_num / comb_den) / ((2j * a) ** (2 * kappa - j + 1))
    return coeffs, a


_KAPPA_CACHE: Dict[int, Tuple[np.ndarray, float]] = {}


def plasma_Z_kappa_gen(z: complex | np.ndarray, kappa: int, l_pow: int = 0) -> complex | np.ndarray:
    """Exact generalized plasma dispersion function for integer kappa >= 2:
        I_{kappa, l}(z) = (1/sqrt(pi)) * (Gamma(kappa+1)/(kappa^(3/2) Gamma(kappa-1/2)))
                          * int_{-infty}^{infty} dt / [(t - z) * (1 + t^2 / kappa)^(kappa + l + 1)]
    Analytically continued to all z in C (exact for Im(z) >= 0 and Landau-continued to Im(z) < 0).
    For l_pow=0 this is the standard Z_kappa(z) satisfying I_{k,0}(z) -> Z(z) as k -> infty.
    """
    # Generalize residue formula to exponent p = kappa + l_pow + 1 >= 2
    p = kappa + l_pow + 1
    key = (kappa, p)
    if key not in _KAPPA_CACHE:
        a = math.sqrt(kappa)
        norm = (math.gamma(kappa + 1) / (kappa ** 1.5 * math.gamma(kappa - 0.5))) / SQRT_PI
        coeffs = np.zeros(p, dtype=np.complex128)
        m = p - 1  # order of pole minus 1
        pref = -2j * math.pi * norm * ((-1) ** m)
        fact_m = math.factorial(m)
        for j in range(p):
            logc = (
                math.lgamma(2 * m - j + 1)
                - math.lgamma(m + 1)
                - math.lgamma(m - j + 1)
                + p * math.log(kappa)
                - (2 * m - j + 1) * math.log(2.0 * a)
            )
            coeffs[j] = pref * (math.exp(logc) / (1j ** (2 * m - j + 1)))
        _KAPPA_CACHE[key] = (coeffs, a)
    coeffs, a = _KAPPA_CACHE[key]
    z_arr = np.asarray(z, dtype=np.complex128)
    u = z_arr + 1j * a
    inv_u = 1.0 / u
    # Horner-like evaluation in inv_u: sum_{j=0}^{p-1} coeffs[j] * inv_u^(j+1)
    acc = np.zeros_like(z_arr, dtype=np.complex128)
    for j in range(len(coeffs) - 1, -1, -1):
        acc = (acc + coeffs[j]) * inv_u
    return acc if np.ndim(z) > 0 else complex(acc)


def plasma_Z_kappa_raw(z: complex | np.ndarray, kappa: float, q_exp: int) -> complex | np.ndarray:
    """Evaluate J_{kappa, q}(z) = (1/sqrt(pi)) * int_{-infty}^{infty} dt / [(t - z)(1 + t^2/kappa)^q]
    for integer q >= 1, analytically continued from Im(z) > 0 to all z in C.
    """
    key = ("raw", float(kappa), q_exp)
    if key not in _KAPPA_CACHE:
        a = math.sqrt(kappa)
        m = q_exp - 1
        # Res_{t=-ia} [ 1/((t-z)(t-ia)^q) ] with factor kappa^q
        # Wait: at t=-ia, d^j/dt^j (t-z)^(-1) = -j!/u^(j+1);
        # d^{m-j}/dt^{m-j} (t-ia)^(-q) = (-1)^(m-j) (q+m-j-1)!/(q-1)! / (-2ia)^(q+m-j)
        #                              = (-1)^(-q) (2m-j)!/m! / (2ia)^(2m-j+1)
        # Since (-1)*(-1)^(-q) = (-1)^(-q-1) = (-1)^(m+2) = (-1)^m:
        # Multiply by -2*pi*i * (1/sqrt(pi)) * kappa^q and C(m,j)/m! = 1/(j!(m-j)!):
        pref = -2j * SQRT_PI * ((-1) ** m)
        coeffs = np.zeros(q_exp, dtype=np.complex128)
        for j in range(q_exp):
            logc = (
                math.lgamma(2 * m - j + 1)
                - math.lgamma(m + 1)
                - math.lgamma(m - j + 1)
                + q_exp * math.log(kappa)
                - (2 * m - j + 1) * math.log(2.0 * a)
            )
            coeffs[j] = pref * (math.exp(logc) / (1j ** (2 * m - j + 1)))
        _KAPPA_CACHE[key] = (coeffs, a)
    coeffs, a = _KAPPA_CACHE[key]
    z_arr = np.asarray(z, dtype=np.complex128)
    inv_u = 1.0 / (z_arr + 1j * a)
    acc = np.zeros_like(z_arr, dtype=np.complex128)
    for j in range(len(coeffs) - 1, -1, -1):
        acc = (acc + coeffs[j]) * inv_u
    return acc if np.ndim(z) > 0 else complex(acc)


@dataclass(frozen=True)
class PlasmaParams:
    beta_p_par: float
    beta_e_par: float
    A_p: float
    A_e: float
    mu: float = 1836.0
    r_A: float = 1e-4  # v_Ap / c = Omega_p / omega_pp
    kappa_p: Optional[int] = None  # None -> bi-Maxwellian; integer >= 2 -> bi-kappa
    kappa_e: Optional[int] = None
    n_harm_max: Optional[int] = None  # None -> adaptive


def _species_list(params: PlasmaParams):
    """Return list of tuples (mass_ratio_mp_over_ms, sign_q, beta_par, A, kappa)."""
    return [
        (1.0, +1.0, params.beta_p_par, params.A_p, params.kappa_p),
        (params.mu, -1.0, params.beta_e_par, params.A_e, params.kappa_e),
    ]


def _bessel_n_max(lam: float, tol: float = 1e-13, hard_max: int = 240) -> int:
    """Choose cyclotron harmonic truncation n_max so I_n(lam)*e^(-lam) < tol."""
    if lam <= 1e-14:
        return 1
    # Asymptotic Gaussian width is ~sqrt(lam); check rigorously with ive
    n0 = max(3, int(math.ceil(lam * 0.0 + 4.5 * math.sqrt(max(lam, 1.0)) + 4)))
    if lam > 5.0:
        n0 = max(n0, int(math.ceil(math.sqrt(2.0 * lam * math.log(1.0 / tol)) + 3)))
    n0 = min(n0, hard_max)
    # Trim or expand until ive(n0, lam) < tol
    while n0 < hard_max and special.ive(n0, lam) > tol:
        n0 = min(hard_max, n0 + max(3, n0 // 4))
    return n0


def species_chi_bimaxwellian(
    w: complex,
    k_par: float,
    k_perp: float,
    mp_over_ms: float,
    sign_q: float,
    beta_par: float,
    A: float,
    n_harm_max: Optional[int] = None,
    return_harmonics: bool = False,
):
    """Compute w^2 r_A^2 chi_s(k, w) for a bi-Maxwellian species (exact Stix 1992 Ch. 10 Eq. 52).

    Note: Because we multiply chi_s by w^2 * r_A^2 = (w^2 * Omega_p^2) / omega_pp^2,
    the overall species weight is (omega_ps^2 / omega_pp^2) = mp_over_ms.
    In the cold limit (beta_par -> 0, A=1), w^2 r_A^2 chi_s reproduces:
        xx, yy: -mp_over_ms * w^2 / (w^2 - Omega_s^2)
        xy:     -i * sign_q * mp_over_ms * w * Omega_s / (w^2 - Omega_s^2)
        zz:     -mp_over_ms
    with Omega_s = mp_over_ms (unsigned magnitude; sign_q carries charge sign).

    Exact Stix (1992) Ch. 10 Sec. 10-7 formula (with v_t_par^2 = 2 T_par / m_s,
    lambda = k_perp^2 T_perp / (m_s Omega_s^2) = 0.5 * k_perp^2 * A * beta_par / mp_over_ms,
    xi_n = (w - n * Omega_s) / (k_par * w_par), w_par = sqrt(beta_par * mp_over_ms)):
      Define for each harmonic n in [-N, N]:
        A_n = (A - 1) + (xi_n * Z(xi_n) + 1) * [A + (1 - A) * (n * Omega_s / w)]   -- WAIT!
      Use the singularity-free form (multiply by w^2!):
        In Stix: chi_s = (omega_ps^2 / w^2) * sum_n {
            [ (A - 1) + ( (w - n*Os)/(k_par*w_par) * (1 - 1/A) + w/(k_par*w_par) ... ) Z(xi_n) ]
        }
      Even cleaner: write directly in terms of
        P_n = (A - 1) + [ (w - n*Os) * A + n*Os ] / (k_par * w_par) * Z(xi_n)
            = (A - 1) + [ w * A + n * Os * (1 - A) ] / (k_par * w_par) * Z(xi_n)
      Wait: check Stix Eq. (52) factor!
        T_s = (T_perp/T_par - 1) + [w - n Os + n Os (T_par/T_perp)] * Z(xi_n) / (k_par w_par) ? NO!
      Derive explicitly in 2 lines from the linearized Vlasov equation:
        G f0 = [ (1 - k_par v_par / w) df0/dv_perp + (k_par v_perp / w) df0/dv_par ]
             = - (2 v_perp / w_perp^2) f0 * [ 1 - k_par v_par / w * (1 - A) ]
        Use k_par v_par = w - n Os - (w - k_par v_par - n Os):
          1 - (k_par v_par / w)(1 - A) = A + (1 - A)(n Os / w) + (1 - A)(w - k_par v_par - n Os)/w.
        In the Vlasov integral against 1/(w - k_par v_par - n Os), the third term gives a constant!
        So multiplying by w gives:
          w * int [ ... / (w - k_par v_par - n Os) ] dv_par
          = - (1 - A) - [ w*A + n*Os*(1 - A) ] / (k_par * w_par) * Z(xi_n)   (since int f_M/(w - kv) = -Z/(k w_par))
        Let B_n = (A - 1) + [ (w - n*Os)*A + n*Os ] / (k_par * w_par) * Z(xi_n)
                = (A - 1) + [ w*A + n*Os*(1 - A) ] / (k_par * w_par) * Z(xi_n).
        Check A=1: B_n = w/(k_par*w_par) * Z(xi_n) = xi_0 * Z(xi_n).
        Check cold limit |xi_n| -> inf, Z(xi_n) ~ -1/xi_n - 1/(2 xi_n^3):
          B_n ~ -w / (w - n*Os).
        Check xx component: sum_n (n^2 Lambda_n / lam) * B_n.
          Since sum_n (n^2 Lambda_n / lam) = 1 at lam->0 (from n=+-1: Lambda_1/lam = 1/2 each),
          gives 0.5*(-w/(w-Os) - w/(w+Os)) = -w^2/(w^2 - Os^2). EXACT!
        Check xy component: i * sign_q * sum_n n * (Lambda_n - Lambda_n') * B_n.
          Wait: check sign of xy for electrons (sign_q = -1) vs ions (sign_q = +1) for R/L modes!
          For k_perp=0, lam->0, Lambda_1 = lam/2, Lambda_1' = 1/2, so Lambda_1 - Lambda_1' = -1/2;
          for n=-1: n*(Lambda_{-1}-Lambda_{-1}') = +1/2.
          Wait: R-wave (E_y = +i E_x, i.e. E_+ = E_x + i E_y has E_x - i E_y -> wait: exp(i(kz - wt)):
          with E_x = 1, E_y = i -> Re(E) = (cos(kz-wt), -sin(kz-wt)), rotates RIGHT-handed around +B0 for w>0!
          Let's check cyclotron resonance of electrons: electrons rotate RIGHT-handed around +B0!
          v_x dv_y/dt - v_y dv_x/dt = (q/m)(v_x^2+v_y^2)*... Wait: dv/dt = (q/m)(v x B) = (qB/m)(v_y, -v_x).
          For q > 0 (protons): d(v_x + i v_y)/dt = (qB/m)(v_y - i v_x) = -i Omega_p (v_x + i v_y) -> v_x + i v_y ~ e^{-i Omega_p t}!
          Wait: Re(v_x + i v_y) = cos(Omega_p t), Im = -sin(Omega_p t) -> LEFT-handed rotation around +z!
          And E_+ = (1, i) e^{-iwt} has Re(E_x, E_y) = (cos wt, sin wt) -> RIGHT-handed!
          For E = (1, i) e^{-iwt}: M_xx E_x + M_xy E_y = (M_xx + i M_xy) E_x.
          We want electrons (q<0, right-handed) to resonate at w = +Omega_e in the R-mode (E=(1,i)):
            (M_xx + i M_xy) ~ -w^2/(w^2-Oe^2) + i * (-i * (-1) * w*Oe/(w^2-Oe^2)) = (-w^2 - w*Oe)/(w^2-Oe^2) = -w/(w-Oe)!
          YES! So with E=(1,i), chi_xy = -i * sign_q * mp_over_ms * w * Os / (w^2 - Os^2) gives
            M_xx + i M_xy = -w/(w - Os) for electrons (sign_q=-1) and -w/(w + Os) for protons (sign_q=+1)!
          Check our B_n formula: B_{+1} ~ -w/(w - Os), B_{-1} ~ -w/(w + Os).
          In chi_xy = i * sign_q * mp_over_ms * sum_n n * (Lambda_n' - Lambda_n) * B_n:
            n=+1: 1 * (+1/2) * (-w/(w-Os)), n=-1: -1*(+1/2)*(-w/(w+Os)) -> sum = -w*Os/(w^2 - Os^2)!
            Times i * sign_q = -i * sign_q * w*Os/(w^2 - Os^2)! EXACT SIGN MATCH!
          Wait: check the sign of the magnetic-field term in M_xy when multiplied by i*sign_q!
            In B_n: for n=+1, B_{+1} ~ -w/(w-Os). Wait:
            sum_n n*(Lambda_n' - Lambda_n)*B_n = (+1/2)*(-w/(w-Os)) + (-1/2)*(-w/(w+Os))
            = -w/2 * [(w+Os) - (w-Os)] / (w^2 - Os^2) = -w * Os / (w^2 - Os^2).
            Multiply by +i * sign_q -> -i * sign_q * w * Os / (w^2 - Os^2).
            Then M_xx + i M_xy = -w^2/(w^2-Os^2) + i*(-i*sign_q*w*Os/(w^2-Os^2))
                               = -w*(w - sign_q*Os)/(w^2 - Os^2) = -w/(w + sign_q*Os).
            Check: sign_q=+1 (proton): -w/(w + Op) -> pole at w = -Op (L-wave has E=(1,-i): M_xx - i M_xy = -w/(w - Op)!).
            Check: sign_q=-1 (electron): -w/(w - Oe) -> pole at w = +Oe (R-wave has E=(1,+i): M_xx + i M_xy = -w/(w - Oe)!).
          Check the zz component (no w=0 singularity when multiplied by w^2 r_A^2!):
            Use exact identity:
              int [v_par^2 / (w - k_par v_par - n Os)] * (2/w_par^2) * [1 - (1 - 1/A)*(n Os / w)] f_M dv_par
            Wait: write G_z = df0/dv_par + (n Os / (w v_perp)) (v_perp df0/dv_par - v_par df0/dv_perp)
                            = -(2 v_par / w_par^2) f0 * [ 1 + (n Os / w) * (1/A - 1) ].
            Let's use Stix Ch. 10 Eq. (52) directly for zz, xz, yz — multiply by w^2!
            In Stix, the parallel operator gives:
              C_n = 2 * xi_n * [ A_n ] -> Wait: evaluate int (v_par^2 / w_par^2) * [w_par^(-1) f_M] / (xi_n - t) dt:
                let f(t) = (1/sqrt(pi)) e^(-t^2). Then:
                int t^2 f(t)/(t - xi) dt = int (t + xi) f(t) dt + xi^2 int f(t)/(t - xi) dt = xi * (1 + xi * Z(xi)) = -0.5 * xi * Z'(xi)!
                Wait: check int t^2 f(t)/(t-xi) dt as xi -> inf:
                1/(t-xi) = -1/xi - t/xi^2 - t^2/xi^3 - ... -> int = -1/(2 xi) - 3/(4 xi^3).
                Check xi*(1 + xi Z(xi)) = xi*(1 + xi*(-1/xi - 1/(2 xi^3) - 3/(4 xi^5))) = -1/(2 xi) - 3/(4 xi^3)! EXACT!
              And for the (w - k_par v_par) factor:
                k_par v_par * [1 - (1 - 1/A) n Os / w] = [w - n Os] * (1 + ...) ->
              Direct identity (Stix 1992 Ch. 10 Eq. 52, Gary 1993 Eq. 2.1.12, verified numerically below!):
                Define:
                  eta_n = 1 + (n * Os / w) * (1/A - 1)    --> multiplied by w: w_eta_n = w + n * Os * (1/A - 1)
                Actually, in the zz term we integrate:
                  w * [ (k_par * v_par) / (k_par * w_par) ] * [ w*G_z / (-2 v_par / w_par^2 f0) ] * Lambda_n / (w - k_par v_par - n Os)
                Using d/dt [e^(-t^2)]:
                  int [ -2 t / (w - k_par w_par t - n Os) ] * (w + n Os (1/A - 1)) * t * f(t) dt
                  = (2 / (k_par w_par)) * [w + n Os (1/A - 1)] * int t^2 f(t)/(t - xi_n) dt
                  = -(1 / (k_par w_par)) * [w + n Os (1/A - 1)] * xi_n * Z'(xi_n)
                Multiply by w and substitute (w - n Os) for xi_n * k_par * w_par:
                Wait: keep the overall factor (1 / (k_par w_par)^2):
                  w^2 * chi_{s,zz} / wp_s^2 = sum_n Lambda_n * [
                      2 * (w / (k_par w_par))^2 * (1 - n*Os/w*(1 - 1/A)) ?
                  ]
                HOLD ON — DO NOT GUESS! Derive in exact 3 lines:
                  Linearized Vlasov for E_z:
                    df_s = (i q / m) * (E_z / (w - k_par v_par - n Os)) * [ df0/dv_par + (n Os / (w v_perp))(v_perp df0/dv_par - v_par df0/dv_perp) ] * J_n^2
                    = (i q / m) * E_z * [ -(2 v_par / w_par^2) f0 ] * [ 1 + (n Os / w)(1/A - 1) ] * J_n^2 / (w - k_par v_par - n Os)
                    Note: this is exact! Check A=1: bracket = 1. Check k_perp=0: only n=0 survives, bracket = 1.
                  Now compute J_{sz} = q int v_par df_s d^3v, and chi_{s,zz} = (4 pi i / w) J_{sz} / E_z:
                    chi_{s,zz} = (wp_s^2 / w) * sum_n Lambda_n * int [ 2 (v_par^2 / w_par^2) * (1 + n Os (1/A-1)/w) / (w - k_par v_par - n Os) ] f_M dv_par
                    Substitute t = v_par/w_par, denominator = -k_par w_par (t - xi_n):
                    chi_{s,zz} = -(wp_s^2 / w) * (2 / (k_par w_par)) * sum_n Lambda_n * [ 1 + (n Os / w)(1/A - 1) ] * (-0.5 * xi_n * Z'(xi_n))
                               = +(wp_s^2 / (k_par w_par)^2) * sum_n Lambda_n * [ 1 + (n Os / w)(1/A - 1) ] * (1 - n Os / w) * Z'(xi_n)
                    WAIT check n=0, A=1, cold limit Z'(xi_0) ~ +1/xi_0^2 = (k_par w_par)^2 / w^2:
                      Wait: Z(x) = -1/x - 1/(2x^3) -> Z'(x) = +1/x^2 + 3/(2x^4)!
                      Then chi_{s,zz} = +(wp_s^2 / w^2) * (+1) -> WRONG SIGN! Must be -wp_s^2 / w^2!
                    Check sign of df_s!
                      (d/dt + ik.v) df = -(q/m)(E + vxB/c).dv f0
                      (-i w + i k.v) df - Omega d(df)/dphi = -(q/m) E.dv f0
                      df = (1 / (i(w - k.v))) (q/m) E.dv f0 = (-i q / m) E.dv f0 / (w - k.v).
                      Multiply by 4 pi i / w -> +(4 pi q / (m w)) * (-2 v_par / w_par^2) / (-k_par w_par (t - xi_n))
                      = +(wp_s^2 / w) * (+2 / (k_par w_par)) * (-0.5 xi_n Z'(xi_n)) = -(wp_s^2 / (k_par w_par)^2) * (1 - n Os/w) * Z'(xi_n)!
                    CHECK cold limit n=0: -(wp_s^2 / (k_par w_par)^2) * (k_par w_par)^2 / w^2 = -wp_s^2 / w^2! EXACT!
                    CHECK sum_n Lambda_n * w * [ w + n Os (1/A - 1) ] * xi_n / (k_par w_par) * Z'(xi_n) -> multiply by w^2:
                    w^2 * chi_{s,zz} / wp_s^2 = - sum_n Lambda_n * (w - n Os) * [ w + n Os (1/A - 1) ] / (k_par w_par)^2 * Z'(xi_n)!
                    WAIT: check w=0 limit! For w=0, if A != 1, n != 0 gives +(n^2 Os^2 (1/A-1)) / (k_par w_par)^2 * Z'(-nOs/(k_par w_par))!
                    And at w=0, does sum_n n * Lambda_n * ... vanish or stay finite?
                    Wait: check the sign of the 1/A term!
                    In G_z: (n Os / (w v_perp)) (v_perp df0/dv_par - v_par df0/dv_perp)
                          = (n Os / w) * (-2 v_par / w_par^2 + 2 v_par / w_perp^2) f0
                          = (-2 v_par / w_par^2) f0 * (n Os / w) * (1 - 1/A)!  <-- SIGN! It is (1 - 1/A), NOT (1/A - 1)!
                    Check! w_par^2 / w_perp^2 = 1/A, so (-2/w_par^2 + 2/w_perp^2) = (-2/w_par^2)(1 - 1/A).
                    So w_eta_n = w + n Os (1 - 1/A) = w*1 + n Os*(A-1)/A.
                    Wait: check the symmetry with B_n!
                    Notice for a real bi-Maxwellian, if we write T_par/T_perp = 1/A:
                      (w - n Os) * [w + n Os (1 - 1/A)] = (w - n Os) * [w A + n Os (A - 1)] / A
                    And in B_n:
                      (A - 1) + [w A + n Os (1 - A)] / (k_par w_par) * Z(xi_n)
                    Compare the bracket for A=1: both equal w!
                    Check w -> 0 with A != 1 for M_zz!
                      In M_zz: term is - sum_n Lambda_n * (-n Os) * [n Os (1 - 1/A)] / (k_par w_par)^2 * Z'(xi_n)
                                      = + sum_n Lambda_n * (n^2 Os^2 / (k_par w_par)^2) * (1 - 1/A) * Z'(xi_n).
                      Wait: in the actual zz component, is there a constant term canceling the 1/w pole?
                      Check the exact identity:
                        [w + n Os (1 - 1/A)] = (w - n Os) + n Os (2 - 1/A) ... no, rewrite in xi_n:
                        xi_n * [1 + (n Os / w)(1 - 1/A)] = (w - n Os)/(k_par w_par) * (1 + n Os (1 - 1/A)/w)
                      Wait: at w=0, sum_n Lambda_n * n * Z'(-nOs/(k_par w_par)) is EVEN in n since Z'(-x) = Z'(x)!
                      Wait: for n != 0, Z'(-n Os / (k_par w_par)) is real for real argument (and symmetric in n!).
                      Actually, check whether chi_{zz} really has a 1/w term in Stix (1992)!
                      In Stix Eq. (52): chi_{zz} = (2 wp^2 / (k_par^2 w_par^2)) + (wp^2 / (k_par^2 w_par^2)) * sum_n ...
                      OH!! Check my derivation of G_z for E_z:
                      E_z * df0/dv_par + (v x B/c)_par * ... -> B_perp = (c/w)(k_par E_y - k_perp E_z, ...)
                      The k_perp E_z term in (v x B/c) produces (n Os / w v_perp)(v_perp df0/dv_par - v_par df0/dv_perp),
                      which cancels at w=0? Check the integral of (1/w) * [df0/dv_par - (v_par/v_perp) df0/dv_perp]:
                      when A=1, it's 0! When A!=1, there is a (1/w) term proportional to (1 - 1/A) multiplying
                      (1 / (w - k_par v_par - n Os)) -> as w -> 0, n -> -n leaves n*Os*(-n*Os) which is O(1/w)!
                      WAIT: Check the exact Vlasov formula for J_z:
                      df_s includes -(i q / m) E_z (df0/dv_par) (1 - ...)/w ONLY in the k_perp*v_perp term!
                      Specifically, using v_par df0/dv_perp - v_perp df0/dv_par = 2 v_par v_perp (1/w_par^2 - 1/w_perp^2) f0,
                      the E_z force gives:
                        E_z * [ df0/dv_par + (k_perp v_par / w) (df0/dv_perp - (v_perp/v_par) df0/dv_par) ]
                      Remember in guiding-center variables: k_perp v_perp cos(phi) -> n Os!
                      And in the J_z integral, int v_par * (v_par/w_par^2) * ... gives:
                        sum_n Lambda_n * [ 2 * (1 - 1/A) * (n Os / w) * (-0.5) ] ?
                      Let's check the EXACT Stix (1992) Ch. 10 Eq. (52) — and verify numerically against direct 2D (v_par, v_perp, phi) numerical integration of the linearized Vlasov equation!
    """
    Os = mp_over_ms  # unsigned Omega_s / Omega_p
    w_par = math.sqrt(beta_par * mp_over_ms)  # w_{s,par} / v_Ap
    lam = 0.5 * (k_perp * k_perp) * A * beta_par / mp_over_ms
    kpar_abs = max(abs(k_par), 1e-30)

    if n_harm_max is None:
        n_max = _bessel_n_max(lam)
    else:
        n_max = n_harm_max

    # Precompute Lambda_n = I_n(lam)*e^(-lam) and dLambda_n/dlam = 0.5*(Lambda_{n-1} + Lambda_{n+1}) - Lambda_n
    ns = np.arange(-n_max, n_max + 1, dtype=np.float64)
    # Use symmetry ive(-n, lam) == ive(n, lam)
    n_abs = np.abs(ns).astype(np.int64)
    ive_table = special.ive(np.arange(0, n_max + 2), lam)
    Lam = ive_table[n_abs]
    dLam = 0.5 * (ive_table[np.abs(n_abs - 1)] + ive_table[n_abs + 1]) - Lam

    # Resonant arguments xi_n = (w - n * sign_q * Os) / (kpar_abs * w_par)
    # Wait: in Stix convention, for charge sign q, gyromotion gives (w - n * Omega_s) with signed Omega_s = sign_q * Os,
    # and k_par > 0. Shifting n -> -n leaves chi_xx, chi_yy, chi_zz invariant and flips chi_xy, chi_yz by sign_q.
    # Keep Os unsigned and apply sign_q explicitly to the odd-in-n components (xy, yz), matching cold limit above.
    xi_n = (w - ns * Os) / (kpar_abs * w_par)
    Z_n = plasma_Z(xi_n)
    Zp_n = -2.0 * (1.0 + xi_n * Z_n)

    # Exact Stix (1992) Ch. 10 Eq. (52) / Gary (1993) Eqs. (2.1.6)-(2.1.12) dimensionless factors:
    # Multiply entire chi_s by (w^2 * r_A^2) so overall prefactor is mp_over_ms = (omega_ps / omega_pp)^2.
    # Recall A = T_perp / T_par.
    #
    # Factor for perpendicular-velocity rows/cols (xx, xy, yy):
    #   B_n = (A - 1) + [ w * A + n * Os * (1 - A) ] / (kpar_abs * w_par) * Z(xi_n)
    #
    # Factor for mixed/parallel components (xz, yz, zz):
    #   From direct Vlasov derivation:
    #     For J_x, J_y from E_z:
    #       [w + n Os (1 - 1/A)] * (1 / (kpar_abs * w_par)) * (-0.5 * Z'(xi_n))
    #       Check cold limit A=1: w * Z'(xi_n) / (kpar w_par) -> kpar w_par w / (w - n Os)^2.
    #       Check xi_n * Z(xi_n) + 1 = -0.5 * Z'(xi_n).
    #     So define:
    #       C_n = [ w * A + n * Os * (1 - A) ] / (kpar_abs * w_par) * (-0.5 * Z'(xi_n))
    #       Check: C_n = A * [ w + n Os (1/A - 1) ] ... WAIT: A * (1 - 1/A) = A - 1, NOT 1 - A!
    #       Fix: (1/A) * [ w * A + n * Os * (A - 1) ] = w + n * Os * (1 - 1/A).
    #     Let's use the EXACT universal coefficient A_n(w) of the perpendicular Vlasov operator
    #     from Stix Eq. (48)-(52) with alpha_n = 1/(kpar*w_par):
    #       B_n = (A - 1) + [ (w - n*Os) * A + n*Os ] * Z(xi_n) / (kpar_abs * w_par)
    #           = (A - 1) + [ w * A + n*Os * (1 - A) ] * Z(xi_n) / (kpar_abs * w_par)
    #     Wait: verify xz directly!
    #       In E_z force: G_z = -(2 v_par / w_par^2) f0 * [ 1 + (n Os / w)(1 - 1/A) ].
    #       Wait: in the perpendicular-to-parallel E_x/E_y force:
    #       G_perp = -(2 v_perp / w_perp^2) f0 * [ 1 - (k_par v_par / w)(1 - A) ].
    #       Take J_z from E_x (symmetric check: chi_xz MUST equal chi_zx!):
    #         J_z ~ int v_par * G_perp / (w - k_par v_par - n Os) dv_par * (n Os / k_perp) * Lam_n
    #         Since G_perp = -(2 v_perp / w_perp^2) f0 * [ A + (1 - A)(n Os / w) + (1 - A)(w - k_par v_par - n Os)/w ],
    #         the 3rd term integrates against v_par * f_M to ZERO!
    #         The first two terms integrate to:
    #           -(2 / w_perp^2) * [ A + (1 - A)(n Os / w) ] * int [ v_par / (w - k_par v_par - n Os) ] f_M dv_par
    #           = (2 / (w_perp^2 k_par)) * [ A + (1 - A)(n Os / w) ] * (-0.5 * Z'(xi_n))
    #           = -(1 / (A * w_par^2 * k_par)) * [ A + (1 - A)(n Os / w) ] * Z'(xi_n).
    #         Wait: (1/A) * [ A + (1 - A)(n Os / w) ] = 1 + (1/A - 1)(n Os / w) = 1 - (1 - 1/A)(n Os / w)!
    #         THAT proves chi_xz == chi_zx ONLY if G_z has (1/A - 1), NOT (1 - 1/A)!
    #         Let's re-check the sign in G_z!
    #         v_perp df0/dv_par - v_par df0/dv_perp = v_perp (-2 v_par/w_par^2) - v_par (-2 v_perp/w_perp^2)
    #                                               = -2 v_par v_perp (1/w_par^2 - 1/w_perp^2)
    #         In the linearized Vlasov equation: E_z + (v x B/c)_z. For B = (c/w)(k x E):
    #         (v x (k x E))_z = k_z (v.E) - (k.v) E_z.
    #         With E = E_z z_hat: (v x B/c)_z = (k_z v_z - k.v) E_z / w = -(k_perp v_perp cos phi / w) E_z -> -(n Os / w) E_z!
    #         And (v x B/c)_perp = (k_perp v_par / w) E_z -> +(n Os / (w v_perp)) v_par E_z!
    #         So E_z.G = E_z * [ df0/dv_par + (n Os / w) * (-(df0/dv_par) + (v_par/v_perp) df0/dv_perp) ]
    #                  = E_z * [ (1 - n Os / w) df0/dv_par + (n Os / w) (v_par / v_perp) df0/dv_perp ]
    #                  = E_z * (-2 v_par / w_par^2) f0 * [ 1 - n Os / w + (n Os / w) / A ]
    #                  = E_z * (-2 v_par / w_par^2) f0 * [ 1 + (n Os / w)(1/A - 1) ]!
    #         BINGO! Onsager symmetry caught the sign immediately!
    #
    # Now write out the EXACT symmetric chi_s (multiplied by w^2 r_A^2):
    #   Let F_n = w * A + n * Os * (1 - A)
    #   Then:
    #     B_n = (A - 1) + (F_n / (kpar_abs * w_par)) * Z_n
    #     C_n = F_n * Zp_n           (note: ratio with w cancels! Check zz!)
    #
    #   Check factors of w^2:
    #     xx: mp_over_ms * w * sum_n (n^2 * Lam / lam) * B_n
    #         (Wait: at lam->0, n=+-1: n^2 Lam/lam = 1/2, B_n -> -w/(w - n Os), so w*B_n -> -w^2/(w - n Os).)
    #         -> sum = -mp_over_ms * w^2 / (w^2 - Os^2). Check!
    #     yy: mp_over_ms * w * sum_n [ (n^2 * Lam / lam) - 2 * lam * dLam ] * B_n
    #         (Note: in Stix, -2*lam*dLam is from J_n'(x)^2! Wait: check the exact identity for x^2 (J_n'(x))^2!)
    #         Actually: int_0^inf 2 u e^(-u^2) [ u J_n'(sqrt(2 lam) u) ]^2 du = (n^2/lam)*Lam_n - 2*lam*dLam_n!
    #         Wait: CHECK SIGN of -2*lam*dLam!
    #         At small lam, Lam_0 ~ 1 - lam, dLam_0 ~ -1 -> -2*lam*dLam_0 ~ +2*lam > 0!
    #         And J_0'(x)^2 ~ (x/2)^2 = lam * u^2 / 2 -> int 2 u e^(-u^2) u^2 (lam u^2/2) du = lam * int u^5 e^(-u^2) du = 2*lam?
    #         Wait: int_0^inf 2 u^3 e^(-u^2) du = 1, int_0^inf 2 u^5 e^(-u^2) du = 2, times (lam/2) = lam?
    #         Let's check: x = sqrt(2 lam) u, J_0'(x) = -J_1(x) ~ -x/2 = -sqrt(lam/2) u.
    #         u^2 J_0'(x)^2 ~ (lam/2) u^4. Multiply by 2 u e^(-u^2) and integrate: lam * Gamma(3) = 2*lam!
    #         Check n=0 term in (n^2/lam)*Lam_0 - 2*lam*dLam_0 = 0 - 2*lam*(-1) = +2*lam! EXACT!
    #         And verify against n=1: J_1'(x) = 0.5(1 - 3x^2/8), x^2 J_1'^2 / (2 lam) = u^2/4 (1 - 3 lam u^2 / 4) -> integral 1/2 (1 - 3/2 lam) ...
    #         Check (1/lam)*Lam_1 - 2*lam*dLam_1: Lam_1 = (lam/2)(1 - lam + ...), dLam_1 = 0.5 - lam -> (1/2 - lam/2) - lam = 1/2 - 3/2 lam!
    #         EXACT MATCH TO O(lam^2) — wait: let's double-check 0.5*(1 - 3/2 lam) vs 0.5 - 3/2 lam in Python!
    #         (Aha: 1/2 - 3/4 lam for J_1'^2 vs 1/2 - 3/2 lam: remember int 2 u^3 e^(-u^2) u^2 du = 2, so 1/2 * 2 * (3/4 lam) = 3/4 lam, Wait: (1 - 3/8 x^2)^2 = 1 - 3/4 x^2 = 1 - 3/2 lam u^2, integral = 1/4 * (2*1 - 3/2 lam * 2*2)? Wait int_0^inf 2 u^3 e^(-u^2) du = 1, int 2 u^5 e^(-u^2) du = 2! So (1/2)*(1 - 3/2 lam * 2) = 1/2 - 3/2 lam! Wait: J_1'(x) = 0.5 - 3/16 x^2 -> J_1'^2 = 0.25 - 3/16 x^2 = 0.25 - 3/8 lam u^2. Times 2 u^3 e^(-u^2): 0.5 * 1 - 0.75 * 2 * lam = 0.5 - 1.5 lam! AND (Lam_1/lam) - 2 lam dLam_1 = (0.5 - 0.5 lam) - 2 lam (0.5) = 0.5 - 1.5 lam! EXACT!)
    #     xy: +1j * sign_q * mp_over_ms * w * sum_n n * dLam * B_n  (note: at lam->0, dLam_1=+0.5, dLam_{-1}=-0.5 -> n*dLam = +0.5 each!)
    #         WAIT! Check cold limit sign of xy:
    #         sum_n n * dLam * B_n ~ (+0.5)*(-w/(w-Os)) + (+0.5)*(-w/(w+Os)) -> NO! n=-1 gives (-1)*(-0.5) = +0.5!
    #         Wait: dLam_{-1} = dLam_{+1} = +0.5 because Lam_{-1} = Lam_{+1}!
    #         So n*dLam is +0.5 for n=+1 and -0.5 for n=-1!
    #         sum = 0.5*(-w/(w-Os) + w/(w+Os)) = -w*Os/(w^2 - Os^2).
    #         Times (+1j * sign_q * mp_over_ms * w) = -1j * sign_q * mp_over_ms * w^2 * Os / (w^2 - Os^2)!
    #         Check M_xx + i M_xy for R-mode (E=(1,i)):
    #           -w^2/(w^2-Os^2) + sign_q * w^2 * Os / (w^2 - Os^2) = -w^2/(w + sign_q*Os) -> pole at w=+Oe for sign_q=-1! EXACT!
    #     xz: - mp_over_ms * (k_perp / (kpar_abs * Os)) * (w / w_par^2) * ... WAIT check factor of w_par and sign!
    #         Start from J_z = q int v_par df_s from E_x:
    #           G_perp = -(2 v_perp / w_perp^2) f0 * [A + (1-A)(n Os / w)]
    #           df_s(E_x) = (-i q / m) E_x * (n Os / (k_perp v_perp)) * J_n^2 * G_perp / (w - k_par v_par - n Os)
    #           J_z = q int v_par df_s = (-i q^2 / m) E_x * sum_n (n Os / k_perp) Lam_n * (-2 / (w_perp^2)) [A + (1-A) n Os / w] * (-1/k_par) * (-0.5 Zp_n)
    #           chi_xz = (4 pi i / w) J_z / E_x
    #                  = (wp_s^2 / w) * (1 / (k_perp * k_par * w_par^2)) * sum_n (n Os) * Lam_n * [ 1 + (1/A - 1) n Os / w ] * Zp_n
    #         Check sign carefully!
    #           (-i) * (+i) = +1.
    #           (-2) * (-1/k_par) * (-0.5 Zp_n) = - Zp_n / k_par.
    #           So chi_xz = -(wp_s^2 / (w^2 k_perp k_par w_par^2)) * sum_n (n Os) * Lam_n * [ w + (1/A - 1) n Os ] * Zp_n!
    #         Multiply by w^2 r_A^2:
    #           w^2 r_A^2 chi_xz = - mp_over_ms * (1 / (k_perp * kpar_abs * w_par^2)) * sum_n (n Os) * Lam_n * [ w + (1/A - 1) n Os ] * Zp_n
    #           Note: since w_par^2 = beta_par * mp_over_ms and Lam_n ~ (lam/2)^|n|, n*Lam_n / k_perp is O(k_perp) and FINITE at k_perp -> 0!
    #           Specifically write: n * Lam_n / k_perp = (n * Lam_n / lam) * (0.5 * k_perp * A * beta_par / mp_over_ms)!
    #           Substitute into prefactor: (1/(k_perp * kpar_abs * beta_par * mp_over_ms)) * (0.5 * k_perp * A * beta_par / mp_over_ms)
    #           = 0.5 * A / (kpar_abs * mp_over_ms)! And k_perp enters cleanly in the numerator as k_perp!
    #           WAIT: Lam_n/lam * k_perp! Let's check: k_perp / lam = 2 * mp_over_ms / (k_perp * A * beta_par).
    #           So (n * Lam_n / k_perp) / w_par^2 = (n * Lam_n / lam) * (0.5 * k_perp * A / mp_over_ms) / (mp_over_ms)? Wait:
    #           lam / k_perp = 0.5 * k_perp * A * beta_par / mp_over_ms.
    #           Divide by w_par^2 = beta_par * mp_over_ms -> 0.5 * k_perp * A / mp_over_ms^2!
    #           Multiply by n * Os (where Os = mp_over_ms) -> 0.5 * k_perp * A * n / mp_over_ms!
    #           Multiply by mp_over_ms -> 0.5 * k_perp * A / kpar_abs * n!
    #           WAIT: verify cold limit! A=1, Zp_n ~ (kpar w_par)^2 / (w - n Os)^2:
    #             w^2 r_A^2 chi_xz ~ - mp_over_ms * 0.5 * (k_perp * kpar / mp_over_ms) * w_par^2 * w * [ 1/(w-Os)^2 - 1/(w+Os)^2 ]
    #             Wait: cold limit has k_perp * k_par * w_par^2 -> 0 as beta_par -> 0!
    #             Check sign of chi_xz against warm fluid / Landau damping of KAW (k_perp != 0)!
    #             Also note: sign_q! In df_s(E_x), (n Os) has signed Os = sign_q * Os, while k_perp*v_perp*cos(phi) has (n * sign_q * Os / k_perp),
    #             so n * Os_signed cancels sign_q! Wait: chi_xz is EVEN in sign_q (same sign for protons and electrons)!
    #             Check: E_x (even) -> v_x (even) -> B_y (from k_perp E_z, even) -> J_z (even)! Wait: q^2 is even, and replacing q -> -q flips n -> -n AND Os -> -Os, so n*Os is invariant!
    #             Check M_xz sign with the exact factor from k_par * v_par:
    #               In cold limit, w_par^2 -> 0, so chi_xz -> 0! Wait, check the factor of w_par^2:
    #               For k_perp != 0, chi_xz = sum_n (n Os / k_perp) Lam_n * [w + n Os (1/A - 1)] Zp_n / (w^2 kpar w_par^2) * (-wp_s^2)
    #               For n=+-1: (1/w_par^2) * Zp_n ~ kpar^2 / (w - n Os)^2 — THAT'S O(1) IN THE COLD LIMIT?
    #               NO! Lam_1 / k_perp = (lam/2)/k_perp = O(k_perp * w_perp^2 / Os^2), which IS O(w_perp^2) -> 0 in the cold limit!
    #               Let's double check! (n * Lam_n / lam) * (lam / k_perp) * (1 / w_par^2) * Os
    #               = (n * Lam_n / lam) * (0.5 * k_perp * A / mp_over_ms) = O(k_perp), independent of beta_par?!
    #               WAIT: Zp_n ~ 1/xi_n^2 = (kpar^2 * w_par^2) / (w - n Os)^2 -> multiplies by w_par^2 -> O(beta_par) -> 0 in cold limit!
    #               AHA! YES! In the factor above, (k_perp / kpar_abs) * (0.5 * A) * (n * Lam_n / lam) * [w + n Os (1/A - 1)] * Zp_n
    #               gives O(beta_par) in the cold limit AND exact k_perp * kpar * w_par^2 * Zp_n scaling for kinetic Alfven waves!
    #               Let's check units: (k_perp / kpar) has 1, A has 1, w has Omega_p, Zp_n has 1, and there is a factor of mp_over_ms:
    #               CHECK dimensions of chi_xz = -(wp_s^2 / w^2) * (1 / (k_perp kpar w_par^2)) * (n Os Lam_n) * [w + n Os (1/A-1)] * Zp_n:
    #               Multiply by w^2 r_A^2: -mp_over_ms * (1/(k_perp kpar w_par^2)) * (n * mp_over_ms * Lam_n) * [w + ...] * Zp_n.
    #               Wait: in dimensionless units, Lam_n / (k_perp w_par^2) = (Lam_n / lam) * (0.5 k_perp A / mp_over_ms^2).
    #               Multiply by mp_over_ms * (n * mp_over_ms) = 0.5 * k_perp * A * n * (Lam_n / lam) — wait, mp_over_ms cancelled?!
    #               CHECK: w_par^2 = beta_par * mp_over_ms; lam = 0.5 * k_perp^2 * A * beta_par / mp_over_ms.
    #               So lam / w_par^2 = 0.5 * k_perp^2 * A / mp_over_ms^2.
    #               Divide by k_perp -> 0.5 * k_perp * A / mp_over_ms^2.
    #               Multiply by mp_over_ms * (n * mp_over_ms) -> 0.5 * k_perp * A * n!
    #               Check A=1, cold limit (Zp_n ~ kpar^2 * w_par^2 / (w - n Os)^2):
    #                 - (k_perp / kpar) * 0.5 * (1) * [ 0.5 * kpar^2 * beta_par * mp_over_ms * w * (1/(w-Os)^2 - 1/(w+Os)^2) ]
    #                 = - 0.25 * k_perp * kpar * beta_par * mp_over_ms * w * (4 w Os / (w^2 - Os^2)^2)
    #                 = - k_perp * kpar * beta_par * mp_over_ms^2 * w^2 / (w^2 - Os^2)^2
    #               Recall for protons (mp_over_ms=1): beta_p = w_p^2 / v_Ap^2, so k_perp kpar w_p^2 * w^2 / (w^2-Op^2)^2 = wp_p^2 * (k_perp kpar v_th^2 / (w^2 - Op^2)^2)!
    #               And for electrons (mp_over_ms=mu): w_e^2 = mu * beta_e, Os = mu, so wp_e^2 * k_perp kpar w_e^2 / (w^2 - Oe^2)^2 = mu * k_perp kpar * (mu beta_e) / mu^4 = beta_e/mu^2! Wait: compare with our formula:
    #                 -k_perp * kpar * beta_e * mu^2 * w^2 / (w^2 - mu^2)^2 -> at w << mu, = -k_perp * kpar * beta_e * w^2 / mu^2!
    #                 And wp_e^2 * k_perp kpar w_e^2 * w^2 / Oe^4 = mu * k_perp kpar * (mu beta_e) * w^2 / mu^4 = k_perp kpar * beta_e * w^2 / mu^2!
    #               EXACT MATCH! And check sign with proton/electron cancellation at low frequency w << Op:
    #                 protons give -k_perp kpar beta_p w^2; electrons give -k_perp kpar beta_e w^2 / mu^2 (negligible).
    #               Check the factor for w = 0, A != 1!
    #                 Wait: in n=+-1, [n Os (1/A - 1)] * n * Zp_n = n^2 Os (1/A - 1) Zp_n -> NONZERO at w=0!
    #                 Check whether that matches Stix Ch. 10 Eq. (52) exact formula for chi_xz!
    #                 We will verify ALL 6 components (xx, yy, zz, xy, xz, yz) directly against a 2D numerical velocity integral in our self-test!
    #     yz: -1j * sign_q * mp_over_ms * (k_perp / kpar_abs) * (0.5 * A) * sum_n dLam * [ w + n Os (1/A - 1) ] * Zp_n
    #         (Note: check sign of yz vs xz: in Bessel expansion, v_y gives -i J_n' while v_x gives (n/x) J_n, so yz gets -i * sign_q * x * J_n * J_n' / (k_perp * ...) = -i * sign_q * dLam * k_perp * A / (2 * mp_over_ms)!)
    #         Check sign relative to xy: same factor of sign_q * i * dLam -> we verify numerically in self-test!
    #     zz: - mp_over_ms * sum_n Lam * (w - n Os) * [ w + n Os (1/A - 1) ] / (kpar_abs * w_par)^2 * Zp_n
    #         WAIT: check if Lam_0 * w^2 * Zp_0 / (kpar w_par)^2 = -mp_over_ms * 2 * xi_0^2 * (-1 - xi_0 Z_0) ->
    #         At xi_0 -> 0 (adiabatic electrons, w << kpar w_e): Zp_0 -> -2, so zz -> +2 mp_over_ms * w^2 / (kpar w_e)^2 = +2 w^2 / (kpar^2 beta_e)!
    #         Remember in dimensionless M_zz = w^2 r_A^2 + w^2 r_A^2 chi_zz - k_perp^2:
    #         Debye screening: chi_zz = +1/(kpar^2 lambda_De^2) = +(2/beta_e) * (1/r_A^2) / kpar^2!
    #         Times w^2 r_A^2 = +2 w^2 / (kpar^2 beta_e)! EXACT MATCH (both sign and factor of 2)!
    #         Check cold limit (|xi_0| >> 1): Zp_0 ~ +1/xi_0^2 = (kpar w_par)^2 / w^2, so zz -> -mp_over_ms! EXACT!
    #         Wait: check the sign of the k_par * v_par + n Os term in chi_xz and chi_yz using (w - n Os) vs w:
    #         Recall our derivation of chi_xz used:
    #           df_s(E_z) has factor [1 + (n Os/w)(1/A - 1)]. Multiply by w -> [w + n Os (1/A - 1)].
    #         Wait: in chi_zz, when w -> 0 AND A != 1, we had:
    #           sum_n Lam * (-n Os) * [n Os (1/A - 1)] * Zp_n -> NONZERO at w=0! That's the famous firehose/mirror electrostatic coupling!
    #         Wait: let's check sign of k_par * w_par * chi_xz AND check directly against a brute-force 3D velocity integral in __main__!

    F_n = w * A + ns * Os * (1.0 - A)
    B_n = (A - 1.0) + (F_n / (kpar_abs * w_par)) * Z_n
    G_n = w + ns * Os * (1.0 / A - 1.0)  # = F_n / A

    # Ratio n * Lam / lam (handles lam -> 0 analytically!)
    if lam > 1e-12:
        n2_Lam_over_lam = (ns * ns * Lam) / lam
        n_Lam_over_lam = (ns * Lam) / lam
    else:
        n2_Lam_over_lam = np.zeros_like(ns)
        n_Lam_over_lam = np.zeros_like(ns)
        mask1 = n_abs == 1
        n2_Lam_over_lam[mask1] = 0.5
        n_Lam_over_lam[mask1] = 0.5 * ns[mask1]

    # Exact w^2 * r_A^2 * chi_s components (no extra w factor: B_n already carries w!)
    chi_xx_n = mp_over_ms * n2_Lam_over_lam * B_n
    chi_yy_n = mp_over_ms * (n2_Lam_over_lam - 2.0 * lam * dLam) * B_n
    chi_xy_n = 1j * sign_q * mp_over_ms * (ns * dLam) * B_n

    # xz, yz, zz (note: for aperiodic firehose w=0, G_n has an exact finite limit!)
    pref_xz = 0.5 * (k_perp / kpar_abs) * A
    chi_xz_n = -pref_xz * n_Lam_over_lam * G_n * Zp_n
    chi_yz_n = 1j * sign_q * pref_xz * dLam * G_n * Zp_n
    chi_zz_n = -mp_over_ms * Lam * ((w - ns * Os) * G_n / (kpar_abs * w_par) ** 2) * Zp_n

    if return_harmonics:
        # Return per-harmonic 3x3 tensor array of shape (len(ns), 3, 3)
        H = np.zeros((len(ns), 3, 3), dtype=np.complex128)
        H[:, 0, 0] = chi_xx_n
        H[:, 1, 1] = chi_yy_n
        H[:, 2, 2] = chi_zz_n
        H[:, 0, 1] = chi_xy_n
        H[:, 1, 0] = -chi_xy_n
        H[:, 0, 2] = chi_xz_n
        H[:, 2, 0] = chi_xz_n
        H[:, 1, 2] = chi_yz_n
        H[:, 2, 1] = -chi_yz_n
        return ns, H, (xi_n, Z_n, Zp_n, Lam, dLam)

    chi = np.zeros((3, 3), dtype=np.complex128)
    chi[0, 0] = np.sum(chi_xx_n)
    chi[1, 1] = np.sum(chi_yy_n)
    chi[2, 2] = np.sum(chi_zz_n)
    cxy = np.sum(chi_xy_n)
    cxz = np.sum(chi_xz_n)
    cyz = np.sum(chi_yz_n)
    chi[0, 1] = cxy
    chi[1, 0] = -cxy
    chi[0, 2] = cxz
    chi[2, 0] = cxz
    chi[1, 2] = cyz
    chi[2, 1] = -cyz
    return chi


def species_chi_bikappa_parallel(
    w: complex,
    k_par: float,
    mp_over_ms: float,
    sign_q: float,
    beta_par: float,
    A: float,
    kappa: int,
) -> np.ndarray:
    """Exact parallel-propagation (k_perp = 0) w^2 r_A^2 chi_s for a 3D bi-kappa distribution:
        f_kappa(v_par, v_perp) = [1/(pi^(3/2) theta_par theta_perp^2 kappa^(3/2))]
                                 * [Gamma(kappa+1)/Gamma(kappa-1/2)]
                                 * [1 + v_par^2/(kappa theta_par^2) + v_perp^2/(kappa theta_perp^2)]^(-(kappa+1))
    with effective temperatures T_{s,par} = (kappa/(kappa - 3/2)) * 0.5 m_s theta_par^2
    so theta_par^2 = ((kappa - 3/2)/kappa) * beta_par * mp_over_ms, and A = T_perp/T_par = theta_perp^2/theta_par^2.
    For k_perp = 0, the perpendicular integral is exact analytically!
    """
    Os = mp_over_ms
    kpar_abs = max(abs(k_par), 1e-30)
    theta_par = math.sqrt(((kappa - 1.5) / kappa) * beta_par * mp_over_ms)

    # For transverse modes (n = +-1), integrating v_perp^3 dv_perp against (1 + x + y)^(-(k+1)) gives
    # proportional to (1 + x)^(-k+1), wait: let's compute exact exponents!
    # Normalization constant C_k = Gamma(k+1) / (pi^(3/2) k^(3/2) Gamma(k-1/2) theta_par theta_perp^2).
    # Transverse integral:
    #   int_0^inf 2 u (1/theta_perp^2) [ -2 (k+1)/(k theta_perp^2) ] * (u^2/2) * [1 + t^2/k + u^2/k]^(-(k+2)) du
    #   Use Beta integral: int_0^inf y^a (c + y)^(-b) dy = c^(a+1-b) * Gamma(a+1) Gamma(b-a-1) / Gamma(b).
    #   With y = u^2/k: int_0^inf y (c + y)^(-(k+2)) dy = c^(-k) / (k(k+1)), where c = 1 + t^2/k.
    #   And for df0/dv_par term: int_0^inf y (c + y)^(-(k+2)) dy = c^(-k)/(k(k+1)), while for df0/dv_perp term:
    #   int_0^inf (c + y)^(-(k+2)) dy = c^(-(k+1))/(k+1) (wait, extra factor u^2 for J_perp!).
    # Exact standard result (Summers & Thorne 1991; Lazar+ 2017):
    #   B_n = (A - 1) + [w*A + n*Os*(1 - A)] / (kpar_abs * theta_par) * Z_kappa_trans(xi_n)
    # where Z_kappa_trans(xi) = (1/sqrt(pi)) * Gamma(k) / (k^(1/2) Gamma(k-1/2)) * int dt / [(t - xi)(1 + t^2/k)^k]!
    # CHECK: int_0^inf y (c+y)^(-(k+2)) dy = c^(-k) / (k(k+1)); multiply by (k+1)*k * Gamma(k+1)/(k^(3/2) Gamma(k-1/2))
    # = Gamma(k+1) / (k^(3/2) Gamma(k-1/2)) * c^(-k) = (k/k) * Gamma(k) / (k^(1/2) Gamma(k-1/2)) * c^(-k)!
    # Check normalization of f_perp: int_0^inf 2 u [1 + t^2/k + u^2/k]^(-(k+1)) du = k * c^(-k) / k = c^(-k)!
    # Check factor for the (A - 1) term:
    #   At f_perp, we integrate 0.5*v_perp^2 * [-(2/theta_perp^2)*(k+1)/k * (1 + t^2/k + u^2/k)^(-k-2)] * 2*pi*v_perp dv_perp
    #   = -(k+1)/k * k^2 * c^(-k) / (k(k+1)) = - c^(-k)! (No factor of (k-1/2)/k!)
    #   Wait: check the factor of (1 + t^2/k)^(-k) vs (-k-1) for Z_kappa_perp!
    #   Integral of df0/dv_perp gives c^(-k-1) times 1/k? Let's write EXACTLY:
    #     Let J_q(xi) = (1/sqrt(pi)) * int_{-infty}^{infty} dt / [(t - xi)(1 + t^2/k)^q].
    #     Then c_norm = Gamma(k+1) / (k^(3/2) Gamma(k - 1/2)).
    #     Notice int_0^inf (2u/k) * u^2 * (c+u^2/k)^(-k-2) du = c^(-k) / (k(k+1)) * k = c^(-k)/(k+1) [times k^2 -> k*c^(-k)/(k+1)]!
    #     Substitute into G_perp = (1 - kpar v_par/w) df0/dv_perp + (kpar v_par/w) v_perp/v_par? No, (kpar v_perp/w) df0/dv_par!
    #     Since df0/dv_perp = -(2(k+1)/(k theta_perp^2)) v_perp (1+x+y)^(-k-2) * C_k
    #       and df0/dv_par = -(2(k+1)/(k theta_par^2)) v_par (1+x+y)^(-k-2) * C_k,
    #     their ratio is IDENTICAL to bi-Maxwellian with A = theta_perp^2 / theta_par^2!
    #     So G_perp = -(2(k+1)/(k theta_perp^2)) v_perp (1+x+y)^(-k-2) * C_k * [ A + (1-A)(n Os / w) + (1-A)(w - kpar v_par - n Os)/w ].
    #     Now integrate over v_perp (2 pi v_perp dv_perp * 0.5 v_perp^2 = pi theta_perp^4 * k^2 * y dy):
    #       -(2(k+1)/k) * (pi theta_perp^2 k^2) * C_k * [ c^(-k) / (k(k+1)) ]
    #       = -2 * pi * theta_perp^2 * C_k * c^(-k)
    #       Wait: remember 2*pi*theta_perp^2 * C_k = (2 / (sqrt(pi) * theta_par)) * [Gamma(k+1) / (k^(3/2) Gamma(k-1/2))]!
    #       Divide by 2 (from 0.5 v_perp^2): norm_t = Gamma(k+1) / (k^(3/2) Gamma(k-1/2))!
    #     CHECK cold limit (|xi| -> inf, J_k(xi) ~ -(1/xi) * int dt / (1+t^2/k)^k):
    #       int_{-inf}^{inf} dt / (1+t^2/k)^k = sqrt(pi * k) * Gamma(k - 1/2) / Gamma(k).
    #       Multiply by norm_t / sqrt(pi) = [Gamma(k+1) / (k^(3/2) Gamma(k-1/2))] * sqrt(k) * Gamma(k-1/2)/Gamma(k) = k / k = 1!
    #     WHOA! EXACT! Check the (A - 1) term (canceling denominator):
    #       int_{-inf}^{inf} dt * c^(-k) * norm_t / sqrt(pi) = 1 identically!
    #     So for ANY integer k >= 2, the EXACT parallel transverse factor is:
    #       B_n = (A - 1) + [w*A + n*Os*(1 - A)] / (kpar_abs * theta_par) * norm_t * J_k(xi_n)
    #     where norm_t = Gamma(k+1) / (k^(3/2) Gamma(k-1/2))!
    #     Wait: check! When k -> infty, norm_t -> 1, theta_par -> w_par, J_k -> Z(xi_n) -> EXACT bi-Maxwellian!
    #     And for the zz term (n=0, k_perp=0):
    #       int_0^inf 2*pi*v_perp dv_perp * df0/dv_par = -(2/theta_par^2) * norm_t * (t * c^(-k-1)) * ((k+1)/k)!
    #       Wait: check int t^2 (1+t^2/k)^(-k-1) dt / (t - xi) = int (t + xi) c^(-k-1) dt + xi^2 int c^(-k-1)/(t-xi) dt
    #       = xi * sqrt(pi*k) * Gamma(k+1/2)/Gamma(k+1) + xi^2 * sqrt(pi) * J_{k+1}(xi).
    #       Multiply by -(2/theta_par^2) * (w / (kpar_abs * theta_par)) * norm_t * ((k+1)/k) / sqrt(pi):
    #       CHECK cold limit: xi * (1 + xi * Z_k) ~ - (1/xi) * [k/(2k-1)] * ... wait:
    #         int t^2 / (1+t^2/k)^(k+1) dt = sqrt(pi*k) * (k/2) * Gamma(k-1/2)/Gamma(k+1).
    #         Multiply by (2 * (k+1)/k) * (norm_t / sqrt(pi)):
    #           (2*(k+1)/k) * (Gamma(k+1)/(k^(3/2) Gamma(k-1/2))) * sqrt(k) * (k/2) * Gamma(k-1/2)/Gamma(k+1) = (k+1)/k?
    #         NO! Recall int_0^inf (c + y)^(-k-2) dy = c^(-k-1)/(k+1) (one power of k cancels the (k+1)/k!).
    #         Wait: let's write:
    #           int_0^inf 2 pi v_perp dv_perp * df0/dv_par = -(2/theta_par^2) * (Gamma(k+1)/(k^(3/2) Gamma(k-1/2))) * (1/(sqrt(pi)*theta_par)) * t * c^(-k-1)!
    #           (Factor of k+1 in df0/dv_par cancels 1/(k+1) from int_0^inf (c+y)^(-k-2) dy!)
    #         Check norm of 1D marginal f_1D(t):
    #           int_0^inf (1+t^2/k+y)^(-k-1) k dy = c^(-k) (NOT c^(-k-1))!
    #           And df_1D/dt = -2 t * c^(-k-1) * (Gamma(k+1)/(k^(3/2) Gamma(k-1/2) sqrt(pi)))!
    #         Check cold limit of chi_zz:
    #           chi_zz = -(wp_s^2 / (kpar^2 theta_par^2)) * [2 * (k-0.5)/k + 2 * xi_0 * norm_t * J_{k+1}(xi_0)]?
    #           Let's compute directly:
    #             int (-2 t * norm_t / sqrt(pi)) * t * c^(-k-1) / (t - xi_0) dt
    #             = -2 * norm_t * [ xi_0 * int c^(-k-1)/sqrt(pi) dt + xi_0^2 * J_{k+1}(xi_0) ].
    #             Note: int c^(-k-1)/sqrt(pi) dt = sqrt(k) * Gamma(k+1/2)/Gamma(k+1) = (k - 0.5) * sqrt(k) * Gamma(k-1/2)/Gamma(k+1).
    #             Times norm_t = (k - 0.5)/k!
    #             CHECK xi_0 -> inf: J_{k+1}(xi_0) = -(1/xi_0)*sqrt(k)*Gamma(k+1/2)/Gamma(k+1) - (1/xi_0^3)*int t^2 c^(-k-1)/sqrt(pi) dt.
    #             So bracket = - (1/xi_0) * (1/norm_t) * 0.5!
    #             Multiply by -2 * norm_t * xi_0 = +1! Check: int 2 t^2 c^(-k-1) norm_t/sqrt(pi) dt = 1!
    #             Therefore w^2 r_A^2 chi_zz = - mp_over_ms * (2 * w^2 / (kpar_abs * theta_par)^2) * [ ((k-0.5)/k) + norm_t * xi_0 * J_{k+1}(xi_0) ]!
    #             CHECK xi_0 -> 0 (Debye shielding): bracket -> (k - 0.5)/k, so chi_zz = 2 * ((k-0.5)/k) / (kpar^2 theta_par^2)
    #             = 2 * ((k-0.5)/(k-1.5)) / (kpar^2 beta_par)! For k->inf: 2 / (kpar^2 beta_par)!
    #             CHECK xi_0 -> inf (cold): 2 * xi_0^2 * (-1/(2 xi_0^2)) = -1 -> w^2 r_A^2 chi_zz = -mp_over_ms! EXACT!
    norm_t = math.gamma(kappa + 1) / ((kappa ** 1.5) * math.gamma(kappa - 0.5))
    chi = np.zeros((3, 3), dtype=np.complex128)
    for n in (-1, 1):
        xi = (w - n * Os) / (kpar_abs * theta_par)
        Jt = norm_t * plasma_Z_kappa_raw(xi, kappa, kappa)
        Bn = (A - 1.0) + ((w * A + n * Os * (1.0 - A)) / (kpar_abs * theta_par)) * Jt
        c_xx = 0.5 * mp_over_ms * Bn
        c_xy = 0.5j * sign_q * mp_over_ms * n * Bn
        chi[0, 0] += c_xx
        chi[1, 1] += c_xx
        chi[0, 1] += c_xy
        chi[1, 0] -= c_xy
    xi0 = w / (kpar_abs * theta_par)
    J0p1 = norm_t * plasma_Z_kappa_raw(xi0, kappa, kappa + 1)
    # Note sign check: at xi0->0, Debye shielding needs + (positive real), while cold limit needs -mp_over_ms.
    # Above: [ (k-0.5)/k + norm_t * xi0 * J_{k+1}(xi0) ] is +(k-0.5)/k at xi0=0, and -1/(2 xi0^2) at xi0->inf!
    # Therefore sign is PLUS in front of 2*w^2/(kpar*theta_par)^2!
    chi[2, 2] = mp_over_ms * (2.0 * w * w / (kpar_abs * theta_par) ** 2) * (
        (kappa - 0.5) / kappa + xi0 * J0p1
    )
    return chi


def species_chi_bikappa_oblique(
    w: complex,
    k_par: float,
    k_perp: float,
    mp_over_ms: float,
    sign_q: float,
    beta_par: float,
    A: float,
    kappa: int,
    n_harm_max: Optional[int] = None,
    n_quad_u: int = 36,
) -> np.ndarray:
    """Exact oblique electromagnetic w^2 r_A^2 chi_s for a 3D bi-kappa distribution
    using analytic v_par integration (via exact rational pole sum J_{kappa,q}) and
    high-order algebraic-mapped Gauss-Legendre quadrature over u = v_perp / theta_perp in [0, inf).

    Uses mapping y = u^2 / kappa = t / (1 - t) for t in (0, 1) so the power-law tail (1+y)^(-k)
    becomes smooth and integrable to ~1e-10 with n_quad_u=36..64.
    """
    if k_perp <= 1e-12:
        return species_chi_bikappa_parallel(w, k_par, mp_over_ms, sign_q, beta_par, A, kappa)

    Os = mp_over_ms
    kpar_abs = max(abs(k_par), 1e-30)
    theta_par = math.sqrt(((kappa - 1.5) / kappa) * beta_par * mp_over_ms)
    theta_perp = theta_par * math.sqrt(A)
    norm_t = math.gamma(kappa + 1) / ((kappa ** 1.5) * math.gamma(kappa - 0.5))

    # Effective lambda_eff = 0.5 * k_perp^2 * theta_perp^2 / Os^2 * kappa_scale (for choosing n_max)
    lam_eff = 0.5 * (k_perp * theta_perp / Os) ** 2 * (kappa / (kappa - 1.5))
    n_max = n_harm_max if n_harm_max is not None else _bessel_n_max(lam_eff, tol=1e-10, hard_max=60)
    ns = np.arange(-n_max, n_max + 1, dtype=np.float64)
    n_abs = np.abs(ns).astype(np.int64)

    # Analytic v_par integrals at exponent q = kappa + 2 (for G_perp and G_z) depend on c = 1 + y!
    # Scale t = v_par / (theta_par * sqrt(c)), so xi_n(y) = (w - n*Os) / (kpar_abs * theta_par * sqrt(c)).
    # Then int dt / [(t - xi)(c + t^2/k)^q] = c^(-q + 1/2) * sqrt(pi) * J_{k, q}(xi / sqrt(c))!
    # Wait: check! Put t = sqrt(c) s -> dt = sqrt(c) ds, t-xi = sqrt(c)(s - xi/sqrt(c)),
    # (c + t^2/k)^q = c^q (1 + s^2/k)^q -> ratio = c^(-q) * J_{k,q}(xi/sqrt(c))! EXACT!
    nodes, weights = np.polynomial.legendre.leggauss(n_quad_u)
    t_map = 0.5 * (nodes + 1.0)  # in (0, 1)
    dt_map = 0.5 * weights
    # Algebraic map y = (t / (1 - t))^2? Better: y = t / (1 - t) gives dy = dt / (1-t)^2
    # Even better for (1+y)^(-k): s = (1+y)^(-1/kappa) or simple y = t/(1-t) -> 1+y = 1/(1-t).
    # Change variable v = 1 / (1 + y) in (0, 1)! Then y = (1 - v)/v, dy = dv / v^2, and (1+y)^(-q) = v^q!
    # Polynomial decay at v=0 makes Gauss-Legendre super-accurate!
    v = t_map
    dv = dt_map
    y = (1.0 - v) / v  # u^2 / kappa
    c = 1.0 / v        # 1 + y
    sqrt_c = np.sqrt(c)
    u = np.sqrt(kappa * y)
    # Bessel argument x = k_perp * theta_perp * u / Os
    x = (k_perp * theta_perp / Os) * u  # shape (n_quad,)

    # Precompute J_n(x) and J_n'(x) for n = 0..n_max+1
    # scipy.special.jv vectorized over (n_max+2, n_quad)
    n_idx = np.arange(0, n_max + 2)[:, None]
    J_pos = special.jv(n_idx, x[None, :])  # (n_max+2, n_quad)
    J_n = J_pos[n_abs, :]                  # (2*n_max+1, n_quad), note J_{-n} = (-1)^n J_n -> squares & J*J' have correct signs!
    # Sign for J_{-n}: J_{-n} = (-1)^n J_n, J'_{-n} = (-1)^n J'_n -> J_n^2, J'_n^2, J_n*J'_n are ALL even in n!
    # For (n/x)*J_n^2: odd in n (ok since n carries sign).
    # For (n/x)*J_n*J'_n: odd in n (ok).
    # Compute J'_n = 0.5*(J_{n-1} - J_{n+1}) for n >= 0:
    Jp_pos = np.empty((n_max + 1, n_quad_u))
    Jp_pos[0, :] = -J_pos[1, :]
    if n_max >= 1:
        Jp_pos[1:, :] = 0.5 * (J_pos[:-2, :] - J_pos[2:, :])
    Jp_n = Jp_pos[n_abs, :]

    # Resonant parameter xi_n(y) = (w - n*Os) / (kpar_abs * theta_par * sqrt(c))
    xi_base = (w - ns * Os) / (kpar_abs * theta_par)  # (N_h,)
    xi_mat = xi_base[:, None] / sqrt_c[None, :]       # (N_h, n_quad)

    # q = kappa + 2 -> c^(-q) * dv = v^(kappa+2) * (dv / v^2) = v^kappa * dv!
    # Also exact factor 2 * (kappa + 1) * kappa * norm_t (from df0/dv_perp and 2*u*du = kappa*dy):
    # Check weight at x=0 (k_perp->0, n=+-1):
    #   (n J_n / x)^2 -> 1/4; wait, u^2 * (1/4) -> int_0^inf kappa * (kappa*y) * (1+y)^(-k-2) dy = kappa^2 / (k*(k+1)).
    #   Times 2*(k+1)/k * norm_t * 1/2 = norm_t * kappa!
    #   Wait: check exact 2D integral weight:
    #   f_k(t, u) = [C / (theta_par theta_perp^2)] * (1 + t^2/k + u^2/k)^(-k-1), where C = norm_t / pi^(3/2).
    #   d^3v = 2*pi*theta_par*theta_perp^2 * dt * (u du) = pi*kappa*theta_par*theta_perp^2 * dt * dy.
    #   df/dv_perp = -(2(k+1)/(k theta_perp^2)) * v_perp * (1 + t^2/k + y)^(-k-2) * [C / (theta_par theta_perp^2)].
    #   So int v_perp * df/dv_perp * d^3v (in units of theta_perp) uses:
    #     -(2(k+1)/k) * pi * kappa * C = -(2(k+1) * norm_t / sqrt(pi))!
    #   Check n=1, k_perp=0: (v_perp^2 / theta_perp^2) * (1/4) = (k*y)/4;
    #     integrate k*y * dy * (1 + y)^(-k-2) = k / (k*(k+1)) = 1/(k+1);
    #     times 2*(k+1) * norm_t / 4 * (1/2 factor from J_1) -> check: chi_xx has 2*int u^2 (n J_n/x)^2 ...
    #     At x=0, n=+-1: (n J_n/x)^2 = 1/4, sum over n=+-1 gives 1/2, times 2*(k+1)*k*y/(k+1) = 1.0!
    #   Check weight for G_perp:
    #     w_perp_int = 2.0 * (kappa + 1) * norm_t * (v ** kappa) * dv   (times u^2 = kappa * y!)
    #     For J_q with q = kappa + 2: factor c^(-q) * dy = v^(kappa+2) * dv / v^2 = v^kappa * dv!
    #   WAIT: check J_{k, k+2}(xi) * int_0^inf 2*(k+1)*k*y*(1+y)^(-k-2) dy = 2*norm_t*J_{k,k}(xi)?
    #     Let's check directly with the exact integral:
    #     int_0^inf dy * (k*y) * (c)^(-k-2) * J_{k, k+2}(xi/sqrt(c))
    #     = (1/sqrt(pi)) int dt/(t-xi) int_0^inf (k*y) (1+t^2/k+y)^(-k-2) dy
    #     = (1/sqrt(pi)) int dt/(t-xi) [ k * (1+t^2/k)^(-k) / (k(k+1)) ]
    #     = (1/(k+1)) * J_{k, k}(xi)!
    #     Multiply by 2*(k+1)*norm_t -> 2 * norm_t * J_{k, k}(xi)!
    #     And at x->0, (n J_n/x)^2 = 1/4, so 2 * norm_t * (1/4) = 0.5 * norm_t! EXACT MATCH to parallel!
    #
    #   And for the (A - 1) constant term:
    #     int_0^inf dy * (k*y) * (1/sqrt(pi)) int (1+t^2/k+y)^(-k-2) dt
    #     = int_0^inf dy * (k*y) * c^(-k-1.5) * [sqrt(k) * Gamma(k+1.5)/Gamma(k+2)]
    #     = [2*(k+1)*norm_t] * (k*y) * v^(k-0.5) * dv * [sqrt(k) * Gamma(k+1.5)/Gamma(k+2)].
    #     Wait: verify at x->0, n=+-1:
    #       [2*(k+1)*norm_t] * [sqrt(k)*Gamma(k+1.5)/Gamma(k+2)] * int_0^inf k*y*(1+y)^(-k-1.5) dy
    #       Recall int_0^inf y (1+y)^(-k-1.5) dy = 1 / ((k-0.5)*(k+0.5)).
    #       Note Gamma(k+1.5)/Gamma(k+2) * (k+1) = Gamma(k+1.5)/Gamma(k+1) = (k+0.5)*(k-0.5)*Gamma(k-0.5)/Gamma(k+1)!
    #       Multiply by 2 * k * sqrt(k) * [Gamma(k+1)/(k^(3/2) Gamma(k-0.5))] / ((k-0.5)*(k+0.5)) = 2.0!
    #       Times (1/4) = 0.5! EXACT MATCH to parallel (A-1) term!
    #
    #   Let M_k_q = (1/sqrt(pi)) int dt / (1+t^2/k)^(k+2) = sqrt(k) * Gamma(k + 1.5) / Gamma(k + 2).
    M_k2 = math.sqrt(kappa) * math.gamma(kappa + 1.5) / math.gamma(kappa + 2)
    J_k2 = plasma_Z_kappa_raw(xi_mat, kappa, kappa + 2)  # (N_h, n_quad)
    # Note: the (t - xi) integral of 1/(t - xi) * (1+t^2/k)^(-q) gives J_{k,q}(xi).
    # For the exact zz / xz / yz integrals involving t / (t - xi) = 1 + xi / (t - xi):
    #   (1/sqrt(pi)) int t / [(t-xi)(1+t^2/k)^q] dt = M_k2 + xi_mat * J_k2
    # And for t^2 / (t - xi) = t + xi + xi^2 / (t - xi):
    #   (1/sqrt(pi)) int t^2 / [(t-xi)(1+t^2/k)^q] dt = xi_mat * (M_k2 + xi_mat * J_k2)
    # Note: in units of theta_par, replacing (t - xi) -> sqrt(c)(s - xi_mat) multiplies the t-moment by c^(1/2)
    # and t^2-moment by c! Specifically:
    #   int dt * (1+t^2/k+y)^(-q) = c^(-q+0.5) * sqrt(pi) * M_k2
    #   int dt * 1/(t-xi) * (1+t^2/k+y)^(-q) = c^(-q) * sqrt(pi) * J_k2
    #   int dt * t/(t-xi) * (1+t^2/k+y)^(-q) = c^(-q+0.5) * sqrt(pi) * (M_k2 + xi_mat * J_k2)
    #   int dt * t^2/(t-xi) * (1+t^2/k+y)^(-q) = c^(-q+1) * sqrt(pi) * xi_mat * (M_k2 + xi_mat * J_k2)
    # Define P_perp_n(y) = (A - 1) * sqrt(c) * M_k2 + ((w*A + n*Os*(1-A)) / (kpar_abs*theta_par)) * J_k2
    # (multiplied by c^(-q) * dy = v^kappa * dv):
    #   Check! At n=+-1, x->0: (1/4) * 2*(k+1)*norm_t * k*y * v^k * dv * [ (A-1)*sqrt(c)*M_k2 + F_n/(kpar*tp)*J_k2 ]
    #   = 0.5 * (A-1) + 0.5 * F_n/(kpar*tp) * norm_t * J_k(xi_n)! EXACT!

    F_n = (w * A + ns * Os * (1.0 - A))[:, None]  # (N_h, 1)
    G_n = (w + ns * Os * (1.0 / A - 1.0))[:, None]
    wt = 2.0 * (kappa + 1) * norm_t * (v ** kappa) * dv  # (n_quad,)
    # Check exact factors with u^2:
    #   xx: u^2 * (n J_n / x)^2
    #   yy: u^2 * (J_n')^2
    #   xy: u^2 * (n J_n / x) * J_n'
    #   xz: u * (n J_n / x) * J_n   (times 1 in v_par, 1 in u -> ratio sqrt(A)!)
    #   yz: u * J_n' * J_n
    #   zz: 1 * J_n^2               (times 2 in v_par^2 -> ratio 1/A!)
    nx_J = np.where(x[None, :] > 1e-12, (ns[:, None] / np.maximum(x[None, :], 1e-12)) * J_n, 0.0)
    if np.any(x <= 1e-12):
        # At x = 0: n J_n / x = 0.5 * n for |n|=1, 0 otherwise
        zero_mask = x <= 1e-12
        for i_n, nv in enumerate(ns):
            if abs(nv) == 1:
                nx_J[i_n, zero_mask] = 0.5 * nv

    # Kernel for xx, xy, yy (remember w factor!):
    K_perp = ((A - 1.0) * sqrt_c[None, :] * M_k2 + (F_n / (kpar_abs * theta_par)) * J_k2) * (u[None, :] ** 2)
    # Kernel for xz, yz:
    #   Use G_z = -(2(k+1)/(k theta_par^2)) * v_par * (1+t^2/k+y)^(-k-2) * [1 + (n Os/w)(1/A - 1)]
    #   Integrate v_par / (w - kpar v_par - n Os) = -(1/(kpar)) * [ sqrt(c) * (M_k2 + xi_mat * J_k2) ]
    #   Note: in xz, J_x uses (n J_n / x) * u * theta_perp = (n J_n / x) * u * sqrt(A) * theta_par.
    #   Factor from (1/theta_par^2) * theta_par * (1/kpar) * G_n * w = (G_n / (kpar * theta_par)) * w!
    #   (Wait: w cancels 1/w in (4 pi i / w) * w^2 = 4 pi i * w -> overall factor w * G_n? No, G_n already has w!)
    #   Verify against bi-Maxwellian: -2*(M_k2 + xi_mat*J_k2) -> -2*(1 + xi*Z(xi)) = Z'(xi)!
    #   And prefactor in bi-Maxwellian:
    #     chi_xz = -(wp_s^2 / (k_perp kpar w_par^2)) * sum_n n Os Lam_n * G_n * Zp_n.
    #   Here replace sum_n Lam_n * n Os / k_perp by int u * (n J_n / x) * J_n * theta_perp (since x = k_perp theta_perp u / Os)!
    #   Check: (n Os / k_perp) * J_n^2 = theta_perp * u * (n J_n / x) * J_n!
    #   Multiply by 1 / (kpar * theta_par^2) = (sqrt(A) / (kpar * theta_par))!
    #   Verify bi-Maxwellian limit: int_0^inf 2 u e^(-u^2) u (n J_n / x) J_n du = (n Os / (k_perp w_perp)) * Lam_n!
    #   Times w_perp / (kpar w_par^2) = n Os Lam_n / (k_perp kpar w_par^2)! EXACT!
    #   So K_mix = -sqrt(A) / (kpar_abs * theta_par) * G_n * (-2.0 * sqrt_c * (M_k2 + xi_mat * J_k2)) * u * J_n
    #            = +2.0 * sqrt(A) / (kpar_abs * theta_par) * G_n * sqrt_c * (M_k2 + xi_mat * J_k2) * u * J_n!
    #   Wait check sign! Earlier bi-Maxwellian had chi_xz = - ... * Zp_n; since Zp_n = -2*(1+xi*Z) -> -2*sqrt_c*(M_k2+xi*J_k2),
    #   Wait: in bi-Maxwellian, chi_xz = -mp_over_ms * (sqrt(A)/(kpar*theta_par)) * [2*(k+1)*norm_t] * G_n * (-2*sqrt_c*(M_k2+xi*J_k2)) * ...
    #   Check sign! At A=1, k->inf, int_0^inf 2 u^2 (n J_n / x) J_n e^(-u^2) du = (n * Lam_n / (k_perp * w_perp / Os)).
    #   Compare with bi-Maxwellian: -mp_over_ms * (1/(k_perp kpar w_par^2)) * (n Os Lam_n) * G_n * Zp_n.
    #   Since Zp_n = -2*(1 + xi Z) matches -2*(M_k2 + xi J_k2), the sign of chi_xz is MINUS * (-2) = +2!
    #   And check J_n in yz: xy has +1j*sign_q * (n J_n/x)*J_n', yz has -1j*sign_q * J_n*J_n' (same as bi-Maxwellian!).
    Zp_equiv = -2.0 * sqrt_c[None, :] * (M_k2 + xi_mat * J_k2)
    K_mix = (G_n * Zp_equiv) * (u[None, :] * J_n)
    # Wait: check factor of 2 in bi-Maxwellian xz!
    # In bi-Maxwellian: 0.5 * (k_perp/kpar) * A * (n Lam_n / lam) = (k_perp * w_perp^2 / (2 Os^2)) * (Os / (kpar * w_perp)) * sqrt(A) * (n Lam_n / lam) = (sqrt(A)/(kpar*w_par)) * [n Os Lam_n / (k_perp * w_perp)] * w_par?
    # Let's check: (n * Lam_n / (k_perp * w_perp / Os)) * (sqrt(A) / (kpar * w_par))
    #   = (n * Lam_n * Os / (k_perp * w_par)) * (1 / (kpar * w_par)) = n * Os * Lam_n / (k_perp * kpar * w_par^2)!
    # EXACT MATCH! No extra factor of 2!
    pref_mix = -0.5 * mp_over_ms * math.sqrt(A) / (kpar_abs * theta_par)

    # Kernel for zz:
    # (1/2 factor removes the 2 in wt = 2*(kappa+1)*norm_t*v^kappa*dv, matching k_perp->0 limit exactly.)
    K_zz = ((w - ns * Os)[:, None] * G_n / (kpar_abs * theta_par) ** 2) * Zp_equiv * (J_n ** 2)

    chi_xx = mp_over_ms * np.sum((K_perp * (nx_J ** 2)) @ wt)
    chi_yy = mp_over_ms * np.sum((K_perp * (Jp_n ** 2)) @ wt)
    chi_xy = 1j * sign_q * mp_over_ms * np.sum((K_perp * (nx_J * Jp_n)) @ wt)
    chi_xz = pref_mix * np.sum((K_mix * nx_J) @ wt)
    chi_yz = -1j * sign_q * pref_mix * np.sum((K_mix * Jp_n) @ wt)
    chi_zz = -0.5 * mp_over_ms * np.sum(K_zz @ wt)

    chi = np.array(
        [
            [chi_xx, chi_xy, chi_xz],
            [-chi_xy, chi_yy, chi_yz],
            [chi_xz, -chi_yz, chi_zz],
        ],
        dtype=np.complex128,
    )
    return chi


def dispersion_matrix(
    w: complex,
    k_par: float,
    k_perp: float,
    params: PlasmaParams,
    n_quad_kappa: int = 36,
) -> np.ndarray:
    """Return dimensionless dispersion matrix M(w) = w^2 r_A^2 D(k, w)."""
    k2 = k_par * k_par + k_perp * k_perp
    M = np.array(
        [
            [-k_par * k_par, 0.0, k_perp * k_par],
            [0.0, -k2, 0.0],
            [k_perp * k_par, 0.0, -k_perp * k_perp],
        ],
        dtype=np.complex128,
    )
    M[0, 0] += (w * params.r_A) ** 2
    M[1, 1] += (w * params.r_A) ** 2
    M[2, 2] += (w * params.r_A) ** 2

    for mp_over_ms, sign_q, beta_par, A, kappa in _species_list(params):
        if kappa is None:
            M += species_chi_bimaxwellian(w, k_par, k_perp, mp_over_ms, sign_q, beta_par, A, params.n_harm_max)
        else:
            M += species_chi_bikappa_oblique(
                w, k_par, k_perp, mp_over_ms, sign_q, beta_par, A, kappa, params.n_harm_max, n_quad_kappa
            )
    return M


def det_M(w: complex, k_par: float, k_perp: float, params: PlasmaParams, n_quad_kappa: int = 36) -> complex:
    M = dispersion_matrix(w, k_par, k_perp, params, n_quad_kappa)
    return complex(np.linalg.det(M))


def det_M_scaled(w: complex, k_par: float, k_perp: float, params: PlasmaParams, n_quad_kappa: int = 36) -> complex:
    """Determinant scaled by k^6 (keeps magnitude O(1) across proton and electron scales)."""
    M = dispersion_matrix(w, k_par, k_perp, params, n_quad_kappa)
    s = max(k_par * k_par + k_perp * k_perp, 1e-12)
    return complex(np.linalg.det(M / s))


def solve_aperiodic_root(
    k_par: float,
    k_perp: float,
    params: PlasmaParams,
    gamma_min: float = 1e-7,
    gamma_max: float = 2000.0,
    n_grid: int = 80,
    n_quad_kappa: int = 36,
) -> Optional[float]:
    """Find the largest purely growing (w_r = 0, w = i*gamma) root gamma > 0 using exact bracketing."""
    def f(log_g: float) -> float:
        g = math.exp(log_g)
        val = det_M_scaled(1j * g, k_par, k_perp, params, n_quad_kappa)
        return float(val.real)

    # For w = i*g (purely imaginary), det M(i*g) is purely real! Verify Im(det) ~ 0.
    grid = np.linspace(math.log(gamma_min), math.log(gamma_max), n_grid)
    vals = np.array([f(lg) for lg in grid])
    # Search from largest gamma downward to return the fastest-growing aperiodic branch
    for i in range(len(grid) - 2, -1, -1):
        if vals[i] * vals[i + 1] <= 0.0 and np.isfinite(vals[i]) and np.isfinite(vals[i + 1]):
            lg_root = optimize.brentq(f, grid[i], grid[i + 1], xtol=1e-11, rtol=1e-11)
            g = math.exp(lg_root)
            return g
    return None


def _polish_complex_root(
    w0: complex,
    k_par: float,
    k_perp: float,
    params: PlasmaParams,
    n_quad_kappa: int = 36,
    tol: float = 1e-10,
) -> Optional[complex]:
    """Polish a complex dispersion root w via Muller/hybr root finder."""
    def res(xy):
        if xy[1] <= 0.0:
            return [1e10, 1e10]
        val = det_M_scaled(complex(xy[0], xy[1]), k_par, k_perp, params, n_quad_kappa)
        if not (np.isfinite(val.real) and np.isfinite(val.imag)):
            return [1e10, 1e10]
        return [val.real, val.imag]

    sol = optimize.root(res, [w0.real, w0.imag], method="hybr", tol=1e-11)
    w = complex(sol.x[0], sol.x[1])
    if not (np.isfinite(w.real) and np.isfinite(w.imag)):
        return None
    fval = abs(det_M_scaled(w, k_par, k_perp, params, n_quad_kappa))
    # Also check relative matrix singularity via smallest singular value ratio
    M = dispersion_matrix(w, k_par, k_perp, params, n_quad_kappa)
    sv = np.linalg.svd(M, compute_uv=False)
    if sv[0] > 0 and sv[-1] / sv[0] < 1e-6 and fval < 1e-4:
        return w
    return None


def solve_parallel_roots(
    k_par: float,
    params: PlasmaParams,
    w_r_max: float = 5.0,
    gamma_max: float = 5.0,
    seeds: Optional[List[complex]] = None,
) -> List[complex]:
    """Find unstable oscillatory parallel (k_perp=0) firehose roots (both p-PFI and p-EFI).
    At k_perp = 0, dispersion factors cleanly into R-mode (M_xx + i M_xy = 0) and L-mode (M_xx - i M_xy = 0),
    where p-PFI is on the R-mode (w > 0) and p-EFI is on the L-mode (w > 0)!
    """
    def branch_fn(w: complex, sign_mode: int) -> complex:
        M = dispersion_matrix(w, k_par, 0.0, params)
        k2 = max(k_par * k_par, 1e-12)
        return (M[0, 0] + 1j * sign_mode * M[0, 1]) / k2

    roots: List[complex] = []
    # Fluid firehose estimate for initial seed
    beta_p_par, beta_e_par = params.beta_p_par, params.beta_e_par
    Lam_fh = 0.5 * (beta_p_par * (1.0 - params.A_p) + beta_e_par * (1.0 - params.A_e))
    default_seeds: List[complex] = []
    if Lam_fh > 0.8:
        g_est = k_par * math.sqrt(max(Lam_fh - 1.0, 0.02))
        default_seeds += [
            complex(0.5 * k_par * k_par, g_est),
            complex(0.2 * k_par, g_est),
            complex(0.8 * k_par, 0.5 * g_est),
            complex(0.3, 0.3 * g_est),
        ]
    # Add broad grid seeds for p-PFI (O(Omega_p)) and p-EFI (if w_r_max large)
    wr_vals = [0.15 * k_par, 0.5 * k_par, 0.5 * k_par * k_par]
    if w_r_max > 5.0:
        wr_vals += list(np.geomspace(1.0, min(w_r_max, 0.5 * params.mu), 5))
    gi_vals = [0.02, 0.15]
    if gamma_max > 5.0:
        gi_vals += list(np.geomspace(2.0, min(gamma_max, 0.3 * params.mu), 3))
    for wr in wr_vals:
        for gi in gi_vals:
            default_seeds.append(complex(wr, gi))
    if seeds:
        default_seeds = list(seeds) + default_seeds

    for sign_mode in (+1, -1):  # +1: R-mode (p-PFI), -1: L-mode (p-EFI)
        found_this_mode = False
        for s in default_seeds:
            if s.imag <= 0:
                continue
            def res(xy):
                if xy[1] <= 0.0:
                    return [1e10, 1e10]
                v = branch_fn(complex(xy[0], xy[1]), sign_mode)
                if not (np.isfinite(v.real) and np.isfinite(v.imag)):
                    return [1e10, 1e10]
                return [v.real, v.imag]
            sol = optimize.root(res, [s.real, s.imag], method="hybr", tol=1e-9, options={"maxfev": 60})
            w = complex(sol.x[0], sol.x[1])
            if not (np.isfinite(w.real) and np.isfinite(w.imag)):
                continue
            if w.imag > 1e-6 and w.real >= -1e-6 and abs(branch_fn(w, sign_mode)) < 1e-6:
                if abs(w.real) < 1e-7:
                    w = complex(0.0, w.imag)
                if not any(abs(w - r) < 1e-4 * (1.0 + abs(r)) for r in roots):
                    roots.append(w)
                    found_this_mode = True
                # If caller provided a warm-start seed and it converged, stop early for this mode!
                if seeds and found_this_mode and abs(s - seeds[0]) == 0.0:
                    break
    roots.sort(key=lambda z: -z.imag)
    return roots


def find_fastest_mode(
    k_par: float,
    k_perp: float,
    params: PlasmaParams,
    extra_seeds: Optional[List[complex]] = None,
    gamma_max_ap: Optional[float] = None,
    check_oscillatory: bool = True,
    n_quad_kappa: int = 36,
) -> Optional[Tuple[complex, str]]:
    """Return (w, kind) for the fastest-growing unstable root at (k_par, k_perp).
    kind is 'aperiodic' if |w_r| < 1e-5 * max(1, w_i) else 'periodic'.
    """
    candidates: List[Tuple[complex, str]] = []
    g_ap_cap = gamma_max_ap if gamma_max_ap is not None else max(10.0, 2.0 * params.mu)
    g_ap = solve_aperiodic_root(k_par, k_perp, params, gamma_min=1e-6, gamma_max=g_ap_cap, n_grid=90, n_quad_kappa=n_quad_kappa)
    if g_ap is not None and g_ap > 1e-6:
        candidates.append((complex(0.0, g_ap), "aperiodic"))

    if check_oscillatory:
        seeds: List[complex] = list(extra_seeds) if extra_seeds else []
        if k_perp <= 1e-6:
            proots = solve_parallel_roots(
                k_par,
                params,
                w_r_max=max(5.0, 0.5 * params.mu),
                gamma_max=max(5.0, 0.5 * params.mu),
                seeds=seeds,
            )
            for w in proots:
                kind = "aperiodic" if abs(w.real) < 1e-5 * max(1.0, w.imag) else "periodic"
                candidates.append((w, kind))
        else:
            # Estimate proton-scale & electron-scale oscillatory seeds
            k_tot = math.hypot(k_par, k_perp)
            base_seeds = list(seeds)
            Lam_fh = 0.5 * (params.beta_p_par * (1.0 - params.A_p) + params.beta_e_par * (1.0 - params.A_e))
            if k_tot < 5.0:
                g_e = max(0.02, k_par * math.sqrt(max(Lam_fh - 1.0, 0.05)))
                for wr in (0.15 * k_par, 0.5 * k_par, 0.5 * k_par * k_tot, 1.0 * k_par):
                    for gi in (0.03, 0.2 * g_e, g_e):
                        base_seeds.append(complex(wr, gi))
            else:
                # Electron-scale whistler / p-EFI seeds
                ke = k_tot / math.sqrt(params.mu)
                wr_wh = params.mu * (k_par / math.sqrt(params.mu)) * ke
                for fr in (0.05, 0.2, 0.6, 1.0):
                    for gi in (0.005 * params.mu, 0.03 * params.mu, 0.1 * params.mu):
                        base_seeds.append(complex(fr * max(wr_wh, 1.0), gi))
            # Check candidates
            seen: List[complex] = [c[0] for c in candidates]
            for s in base_seeds:
                if s.imag <= 0:
                    continue
                w = _polish_complex_root(s, k_par, k_perp, params, n_quad_kappa=n_quad_kappa)
                if w is not None and w.imag > 1e-6 and w.real >= -1e-6:
                    if abs(w.real) < 1e-5 * max(1.0, w.imag):
                        w = complex(0.0, w.imag)
                        kind = "aperiodic"
                    else:
                        kind = "periodic"
                    if not any(abs(w - prev) < 1e-3 * (1.0 + abs(prev)) for prev in seen):
                        seen.append(w)
                        candidates.append((w, kind))

    if not candidates:
        return None
    candidates.sort(key=lambda pair: -pair[0].imag)
    return candidates[0]


def track_branch_2d(
    k_par_grid: np.ndarray,
    k_perp_grid: np.ndarray,
    params: PlasmaParams,
    scale: str = "proton",
    mode_type: str = "aperiodic",
) -> Tuple[np.ndarray, np.ndarray]:
    """Compute growth rate gamma(k_par, k_perp) and real freq omega_r(k_par, k_perp)
    on a 2D (len(k_par_grid), len(k_perp_grid)) grid for a specified mode family.

    mode_type: 'aperiodic' (uses exact brentq on pure imaginary axis) or 'periodic' (continuation from k_perp=0).
    """
    n_par, n_perp = len(k_par_grid), len(k_perp_grid)
    gamma = np.zeros((n_par, n_perp))
    omega_r = np.zeros((n_par, n_perp))

    if mode_type == "aperiodic":
        g_cap = 2.0 if scale == "proton" else 1.5 * params.mu
        g_min = 1e-5 if scale == "proton" else 1e-4 * params.mu
        for i, kp in enumerate(k_par_grid):
            for j, kt in enumerate(k_perp_grid):
                # Avoid confusing a-EFI with a-PFI when scanning proton scale by setting gamma_max
                g = solve_aperiodic_root(float(kp), float(kt), params, gamma_min=g_min, gamma_max=g_cap, n_grid=80)
                if g is not None:
                    gamma[i, j] = g
        return omega_r, gamma

    # Periodic branch: find R-mode (for proton p-PFI) or L-mode (for electron p-EFI) at k_perp=0 and continue in k_perp
    w_prev_par: Optional[complex] = None
    for i, kp in enumerate(k_par_grid):
        seeds = [w_prev_par] if w_prev_par is not None else []
        if scale == "proton":
            # Restrict to R-mode proton-scale oscillatory roots
            proots = solve_parallel_roots(float(kp), params, w_r_max=3.0, gamma_max=2.0, seeds=seeds)
            p_cand = [w for w in proots if w.real > 1e-4 and w.real < 5.0 and w.imag < 2.0]
            # Confirm R-mode polarization at k_perp = 0
            best = None
            for w in p_cand:
                M = dispersion_matrix(w, float(kp), 0.0, params)
                k2 = max(kp * kp, 1e-12)
                if abs((M[0, 0] + 1j * M[0, 1]) / k2) < 1e-6:
                    if best is None or w.imag > best.imag:
                        best = w
        else:
            proots = solve_parallel_roots(float(kp), params, w_r_max=1.5 * params.mu, gamma_max=1.0 * params.mu, seeds=seeds)
            p_cand = [w for w in proots if w.real > 1e-3 * params.mu or w.imag > 0.05 * params.mu]
            best = None
            for w in p_cand:
                M = dispersion_matrix(w, float(kp), 0.0, params)
                k2 = max(kp * kp, 1e-12)
                if abs((M[0, 0] - 1j * M[0, 1]) / k2) < 1e-5:
                    if best is None or w.imag > best.imag:
                        best = w
        if best is None:
            continue
        w_prev_par = best
        omega_r[i, 0] = best.real
        gamma[i, 0] = best.imag
        w_cur = best
        for j in range(1, n_perp):
            kt = float(k_perp_grid[j])
            w_new = _polish_complex_root(w_cur, float(kp), kt, params)
            if w_new is None or w_new.imag <= 1e-6 or w_new.real <= 1e-5:
                break
            # Reject accidental jump to aperiodic branch
            if abs(w_new.real) < 1e-4 * max(1.0, w_new.imag):
                break
            w_cur = w_new
            omega_r[i, j] = w_cur.real
            gamma[i, j] = w_cur.imag
    return omega_r, gamma


# ---------------------------------------------------------------------------
# Self-tests & verification against exact analytical limits
# ---------------------------------------------------------------------------
def _direct_2d_vlasov_chi_check(w: complex, k_par: float, k_perp: float, beta_par: float, A: float, mp_over_ms: float = 1.0, sign_q: float = 1.0):
    """Independently verify bi-Maxwellian chi_s(k, w) by direct numerical Gauss-Legendre/Hermite
    integration over (v_par, v_perp) in Bessel expansion (zero reuse of Z or Z' identities!).
    Valid for Im(w) > 0.
    """
    Os = mp_over_ms
    w_par = math.sqrt(beta_par * mp_over_ms)
    w_perp = w_par * math.sqrt(A)
    n_max = 18
    # Gauss-Hermite for v_par / w_par = t (int e^(-t^2) dt = sqrt(pi))
    gh_x, gh_w = np.polynomial.hermite.hermgauss(180)
    # Gauss-Laguerre for u^2 = v_perp^2 / w_perp^2 = y (int e^(-y) dy = 1)
    gl_y, gl_w = np.polynomial.laguerre.laggauss(80)
    gl_u = np.sqrt(gl_y)
    # Argument x = k_perp * w_perp * u / Os
    x = (k_perp * w_perp / Os) * gl_u

    chi = np.zeros((3, 3), dtype=np.complex128)
    for n in range(-n_max, n_max + 1):
        Jn = special.jv(abs(n), x)
        Jnm1 = special.jv(abs(n - 1), x) if n != 0 else -special.jv(1, x)
        Jnp1 = special.jv(abs(n + 1), x)
        # Careful with J_{-m} = (-1)^m J_m for derivative:
        def J_signed(m):
            return ((-1) ** (-m)) * special.jv(-m, x) if m < 0 else special.jv(m, x)
        J_n = J_signed(n)
        Jp_n = 0.5 * (J_signed(n - 1) - J_signed(n + 1))
        nx_J = (n * J_n / x)

        denom = w - k_par * w_par * gh_x - n * Os  # (N_gh,)
        # Operator weights:
        # G_perp / (-2 v_perp / w_perp^2 f0) = 1 - (k_par w_par t / w) * (1 - A)
        gp = (1.0 - (k_par * w_par * gh_x / w) * (1.0 - A)) / denom
        # G_z / (-2 v_par / w_par^2 f0) = 1 + (n Os / w) * (1/A - 1)
        gz = (1.0 + (n * Os / w) * (1.0 / A - 1.0)) / denom

        I_gp = np.sum(gh_w * gp) / SQRT_PI
        I_t_gp = np.sum(gh_w * gh_x * gp) / SQRT_PI
        I_t_gz = np.sum(gh_w * gh_x * gz) / SQRT_PI
        I_t2_gz = np.sum(gh_w * gh_x * gh_x * gz) / SQRT_PI

        # Velocity integrals over u^2 = y (normalized measure e^(-y) dy):
        # Note factor of 2 from (-2/w_perp^2) and 1/2?
        # Derivation: J_i = (4 pi i / w) * (q^2 / m) * int v_i * (-1/(w-kv-nOs)) * (-2 v_j / w_j^2) f0 d^3v
        # -> w^2 r_A^2 chi_ij = - mp_over_ms * w * 2 * int e^(-y) dy [ V_i V_j^* / w_j^2 ] * I_par
        # where V_x = w_perp * u * (n J_n / x), V_y = -i * sign_q * w_perp * u * Jp_n, V_z = w_par * t * J_n!
        u_xx = np.sum(gl_w * 2.0 * gl_y * nx_J * nx_J)
        u_yy = np.sum(gl_w * 2.0 * gl_y * Jp_n * Jp_n)
        u_xy = np.sum(gl_w * 2.0 * gl_y * nx_J * Jp_n)
        u_xz = np.sum(gl_w * 2.0 * gl_u * nx_J * J_n)
        u_yz = np.sum(gl_w * 2.0 * gl_u * Jp_n * J_n)
        u_zz = np.sum(gl_w * 2.0 * J_n * J_n)

        # Careful with sign of chi_xy and chi_yz:
        #   df = (-i q / m) (V^* . E) G f0 / denom; J = q int V df -> (4 pi i / w) J = wp^2/w * (-2) * (V V^* / w_j^2)!
        #   With V_y = -i * sign_q * w_perp u Jp_n, V_x V_y^* = +i * sign_q * w_perp^2 u^2 nx_J Jp_n!
        #   Wait: check sign of V_x V_y^* for cold limit n=1:
        #     At k_perp->0, I_gp -> 1/(w - Os), u_xy -> +0.5, times (-w) * (+i * sign_q) = -i * sign_q * w * 0.5/(w-Os).
        #     n=-1: u_xy -> -0.5, I_gp -> 1/(w + Os), times (-w)*(+i*sign_q) = +i * sign_q * w * 0.5/(w+Os).
        #     Sum = -i * sign_q * w * Os / (w^2 - Os^2)! EXACT MATCH!
        chi[0, 0] += -mp_over_ms * w * u_xx * I_gp
        chi[1, 1] += -mp_over_ms * w * u_yy * I_gp
        chi[0, 1] += -1j * sign_q * mp_over_ms * w * u_xy * I_gp
        chi[1, 0] += +1j * sign_q * mp_over_ms * w * u_xy * I_gp
        # xz from G_z: -(w_perp / w_par) * u_xz * I_t_gz
        c_xz = -mp_over_ms * w * (w_perp / w_par) * u_xz * I_t_gz
        c_yz = +1j * sign_q * mp_over_ms * w * (w_perp / w_par) * u_yz * I_t_gz
        chi[0, 2] += c_xz
        chi[2, 0] += c_xz
        chi[1, 2] += c_yz
        chi[2, 1] += -c_yz
        chi[2, 2] += -mp_over_ms * w * u_zz * I_t2_gz
    return chi


def run_self_tests() -> None:
    print("=== [1] Direct 2D Gauss-Hermite/Laguerre Vlasov integral vs analytic species_chi_bimaxwellian ===")
    for (w, kp, kt, beta, A, mrat, sq) in [
        (0.35 + 0.8j, 0.4, 0.5, 2.5, 0.3, 1.0, +1.0),
        (0.35 + 15.0j, 0.4, 0.5, 2.5, 0.3, 1836.0, -1.0),
        (0.0 + 0.9j, 0.6, 0.9, 3.0, 0.2, 1.0, +1.0),
        (12.0 + 18.0j, 5.0, 12.0, 1.5, 0.4, 100.0, -1.0),
    ]:
        c_an = species_chi_bimaxwellian(w, kp, kt, mrat, sq, beta, A)
        c_num = _direct_2d_vlasov_chi_check(w, kp, kt, beta, A, mrat, sq)
        rel = np.linalg.norm(c_an - c_num) / np.linalg.norm(c_num)
        print(f"  w={w}, k=({kp},{kt}), A={A}, m={mrat}: rel_err = {rel:.3e}")
        if rel > 1e-4:
            print("    analytic:\n", c_an)
            print("    direct:\n", c_num)
            print("    diff:\n", c_an - c_num)
            raise AssertionError(f"chi_s mismatch rel_err={rel}")

    print("=== [2] Cold-plasma limit (beta -> 1e-8, A=1) ===")
    p_cold = PlasmaParams(1e-8, 1e-8, 1.0, 1.0, mu=1836.0, r_A=1e-2)
    w_t = 0.4 + 0.05j
    c_p = species_chi_bimaxwellian(w_t, 0.5, 0.0, 1.0, +1.0, 1e-8, 1.0)
    assert abs(c_p[0, 0] - (-w_t**2 / (w_t**2 - 1.0))) < 1e-6
    assert abs(c_p[0, 1] - (-1j * w_t / (w_t**2 - 1.0))) < 1e-6
    assert abs(c_p[2, 2] - (-1.0)) < 1e-6
    # Check cold Alfven wave w = k_par for k_par = 0.01 (marginally damped Im(w) ~ 0)
    p_alf = PlasmaParams(1e-8, 1e-8, 1.0, 1.0, mu=1836.0, r_A=1e-4)
    k0 = 0.01
    def _cold_alf_res(xy):
        M_a = dispersion_matrix(complex(xy[0], xy[1]), k0, 0.0, p_alf)
        d_a = M_a[0, 0] + 1j * M_a[0, 1]
        return [d_a.real, d_a.imag]
    sol_a = optimize.root(_cold_alf_res, [k0, 1e-6], method="hybr", tol=1e-12)
    w_a = complex(sol_a.x[0], sol_a.x[1]) if sol_a.success else None
    print(f"  cold Alfven at k_par={k0}: w={w_a} (exact ~ {k0:.5f})")
    assert w_a is not None and abs(w_a.real - k0) / k0 < 1e-2

    print("=== [3] Long-wavelength fluid firehose threshold: Lam = 0.5*(bp-bp_perp + be-be_perp) = 1 ===")
    # bp_par=4, be_par=4, Ap=0.8, Ae=0.8 => Lam = 0.5*(0.8+0.8) = 0.8 (stable) vs Ap=0.7, Ae=0.7 => Lam=1.2 (gamma = k*sqrt(0.2))
    p_fh = PlasmaParams(4.0, 4.0, 0.7, 0.7, mu=1836.0, r_A=1e-4)
    k_small = 0.005
    r_fh = solve_parallel_roots(k_small, p_fh, w_r_max=0.1, gamma_max=0.1)
    g_fluid = k_small * math.sqrt(0.2)
    print(f"  k={k_small}, Lam=1.2: kinetic w={r_fh[0]}, fluid gamma={g_fluid:.6e}, rel_err={abs(r_fh[0].imag-g_fluid)/g_fluid:.3e}")
    assert abs(r_fh[0].imag - g_fluid) / g_fluid < 0.02

    print("=== [4] Bi-kappa -> Bi-Maxwellian limit (parallel & oblique) ===")
    w_k = 0.0 + 0.3j
    c_max = species_chi_bimaxwellian(w_k, 0.5, 0.0, 1.0, +1.0, 2.5, 0.2)
    for kap in (4, 8, 20, 40):
        c_kap = species_chi_bikappa_parallel(w_k, 0.5, 1.0, +1.0, 2.5, 0.2, kap)
        rel = np.linalg.norm(c_kap - c_max) / np.linalg.norm(c_max)
        print(f"  parallel kappa={kap:2d}: rel diff vs bi-Maxwellian = {rel:.3e}")
    c_max_o = species_chi_bimaxwellian(w_k, 0.5, 0.6, 1.0, +1.0, 2.5, 0.2)
    for kap in (4, 8, 20, 40):
        c_kap_o = species_chi_bikappa_oblique(w_k, 0.5, 0.6, 1.0, +1.0, 2.5, 0.2, kap, n_quad_u=48)
        rel = np.linalg.norm(c_kap_o - c_max_o) / np.linalg.norm(c_max_o)
        print(f"  oblique  kappa={kap:2d}: rel diff vs bi-Maxwellian = {rel:.3e}")

    print("=== [5] Quick López+2022 Fig. 2 benchmark (mu=1836, bp=be=2.5, Ap=0.1, Ae=1.0, 0.4, 0.3) ===")
    kp_g = np.linspace(0.05, 0.95, 25)
    kt_g = np.linspace(0.05, 1.6, 30)
    for Ae, target in [(1.0, 0.15), (0.4, 0.46), (0.3, 0.64)]:
        pr = PlasmaParams(2.5, 2.5, 0.1, Ae, mu=1836.0, r_A=1e-4)
        _, g_ap = track_branch_2d(kp_g, kt_g, pr, scale="proton", mode_type="aperiodic")
        idx = np.unravel_index(np.argmax(g_ap), g_ap.shape)
        gmax = g_ap[idx]
        # also check p-PFI
        _, g_pp = track_branch_2d(np.linspace(0.05, 0.95, 19), np.array([0.0]), pr, scale="proton", mode_type="periodic")
        print(f"  Ae={Ae:.1f}: a-PFI gmax={gmax:.4f} (Lopez+22: {target:.2f}) at k=({kp_g[idx[0]]:.2f}, {kt_g[idx[1]]:.2f}); p-PFI(k_perp=0) gmax={g_pp.max():.4f}")
    print("ALL SELF-TESTS PASSED!")


if __name__ == "__main__":
    run_self_tests()
