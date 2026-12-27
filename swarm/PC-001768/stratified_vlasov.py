"""
Exact linear stratified Vlasov-Maxwell dispersion solver in electron units.

Equilibrium (Xu & Kunz 2016, JPP 82, 905820507, arXiv:1608.05316, Secs. 3-4):
  B_0 = B_0 e_x,  g = -g e_z,  E_0 = E_0 e_z,
  d ln P_s / dz = -1/H < 0,  d ln T_s / dz = -1/L_T < 0.
  Note that B_0 is strictly perpendicular to g and grad(T_0), so b_0 . grad(T_0) = 0
  (no field-aligned equilibrium temperature gradient); any parallel heat flux q_par
  (eps_q) is therefore an externally imposed free parameter independent of L_T.
  F_{0e}(Z_e, E_e, v_x) = F_{M,e}(Z_e, E_e) [1 + h_q(Z_e, E_e, v_x)]
  where Z_e = z - v_y/Omega_e, E_e = m_e v^2/2 + q_e Phi_e(z), and v_x
  are exact constants of motion, so the stratified Vlasov equation is
  satisfied identically.

Normalization (all dimensionless inputs/outputs):
  lengths   : rho_e = v_the / omega_ce,  v_the = sqrt(2 T_e / m_e),
              omega_ce = |Omega_e| = e B_0 / (m_e c) > 0
  times     : omega_ce^{-1}
  velocities: v_the
  D_tilde   : (rho_e^2 / v_A^2) * D, where D = (k^2 I - k k) v_A^2
              - e_y e_y (1/rho) sum_s (dP_s/dz)(d ln T_s/dz)
              - i (4 pi omega / c^2) v_A^2 sigma.
  k = (k_par, k_perp cos(psi), k_perp sin(psi)), psi = atan2(k_z, k_y).

Heat-flux equilibrium models (both strictly zero-current j_{x0}=j_{y0}=0):
  - 'none'        : isotropic stratified Maxwell-Boltzmann (Xu & Kunz 2016)
  - 'krook'       : h_K = eps_q * x_par * (x^2 - 5/2), q_par/q_fs = (5/4) eps_q
                    with q_fs = n_e T_e v_the = 0.5 m_e n_e v_the^3
  - 'core_strahl' : sum of two isotropic drifting Maxwellians (c, s) with
                    n_c + n_s = 1, n_c u_c + n_s u_s = 0,
                    n_c T_c + n_s T_s + (2/3)(n_c u_c^2 + n_s u_s^2) = 1
                    (Wait: isotropic P_xx = P_yy = P_zz uses P_zz=n_c T_c+n_s T_s;
                    in the core-strahl model we keep T_c, T_s isotropic and
                    enforce exact u_c = -(n_s/n_c) u_s so j_{x0}=0, noting
                    small residual pressure anisotropy ~ O(u_s^2 n_s)!)

Ion response models:
  - 'boltzmann'            : adiabatic ions delta f_i = -(e phi / T_i) f_i
  - 'unmagnetized_kinetic' : exact Landau-damped unmagnetized ions (k_perp rho_i >> 1, omega >> Omega_i)
  - 'magnetized_full'      : exact Xu & Kunz (2016) Eq. (54)+(131) sum over n = -N_i..N_i
"""

from __future__ import annotations
from dataclasses import dataclass
from typing import Optional
import cmath
from functools import lru_cache
import numpy as np
from scipy.special import wofz, ive
from scipy.optimize import root

SQRT_PI = np.sqrt(np.pi)
_TWO_I_SQRT_PI = 2j * SQRT_PI
_Z_MOMENTS = [0.0] * 48
_Z_MOMENTS[0] = 1.0
for _k in range(2, len(_Z_MOMENTS), 2):
    _Z_MOMENTS[_k] = _Z_MOMENTS[_k - 2] * (_k - 1) * 0.5
_Z_MOMENTS = tuple(_Z_MOMENTS)


# ---------------------------------------------------------------------------
# 1. Plasma dispersion functions Z_p(zeta) = (1/sqrt(pi)) int x^p e^{-x^2}/(x-zeta) dx
# ---------------------------------------------------------------------------

def _z0_scalar_or_array(zeta):
    """Standard Fried-Conte Z(zeta), analytic continuation from Im(zeta) > 0."""
    return 1j * SQRT_PI * wofz(zeta)


def Z_all(zeta, p_max: int = 7) -> list[complex]:
    """
    Compute [Z_0(zeta), Z_1(zeta), ..., Z_{p_max}(zeta)] accurately everywhere
    in the complex plane (including Im(zeta) <= 0 and large |zeta|).
    Fast pure-Python scalar path for dispersion scans (~100x faster than np.where).
    """
    if np.ndim(zeta) == 0:
        zc = complex(zeta)
        xr = zc.real
        yi = zc.imag
        abs_z2 = xr * xr + yi * yi
        re_z2 = xr * xr - yi * yi
        if abs_z2 > 42.25 and (yi >= 0.0 or re_z2 > 10.0):
            # Asymptotic branch (zero catastrophic cancellation!)
            inv_z = 1.0 / zc
            inv_z2 = inv_z * inv_z
            sigma = 1.0 if yi < 0.0 else (0.5 if yi == 0.0 else 0.0)
            if sigma != 0.0 and re_z2 < 700.0:
                pole_base = _TWO_I_SQRT_PI * sigma * cmath.exp(-zc * zc)
            else:
                pole_base = 0j
            res = [0j] * (p_max + 1)
            zp = 1.0 + 0j
            mm = _Z_MOMENTS
            for p in range(p_max + 1):
                s = 0j
                pw = inv_z if (p & 1) == 0 else inv_z2
                prev_abs = 1e300
                p_off = p + (p & 1)
                for k in range(16):
                    term = -mm[p_off + 2 * k] * pw
                    cur_abs = abs(term)
                    if cur_abs >= prev_abs:
                        break
                    s += term
                    prev_abs = cur_abs
                    pw *= inv_z2
                res[p] = s + pole_base * zp
                zp *= zc
            return res
        else:
            # Standard wofz + exact upward recurrence
            z0 = 1j * SQRT_PI * complex(wofz(zc))
            res = [0j] * (p_max + 1)
            res[0] = z0
            prev = z0
            mm = _Z_MOMENTS
            for p in range(1, p_max + 1):
                cur = mm[p - 1] + zc * prev
                res[p] = cur
                prev = cur
            return res

    # Vectorized fallback (rare)
    z = np.asarray(zeta, dtype=np.complex128)
    return [np.array([Z_all(val, p_max)[p] for val in z.ravel()]).reshape(z.shape) for p in range(p_max + 1)]


# ---------------------------------------------------------------------------
# 2. Exact perpendicular Bessel integrals via ive(n, alpha)
# ---------------------------------------------------------------------------
# Let Gamma_n(a) = I_n(a) * exp(-a) = ive(n, a).
# We need integrals over u = v_perp / v_th, weight 2 u exp(-u^2) du,
# argument arg = k_perp v_perp / |Omega_s| = sqrt(2 alpha) * u:
#
#   A_m(n, a) = int 2u du  u^{2m}  J_n^2(arg)          e^{-u^2}
#   B_m(n, a) = int 2u du  u^{2m}  [2 J_n J'_n / arg]  e^{-u^2}
#   C_m(n, a) = int 2u du  u^{2m}  [J'_n(arg)]^2       e^{-u^2}
#
# Let's express them cleanly in terms of derivatives of Gamma_n(a)!
# Using Xu & Kunz Eq. (125)-(127):
#   A_m = (d/da)^m [ a^m Gamma_n(a) ]
#   B_{m+1} = (d/da)^{m+1} [ a^m Gamma_n(a) ]  (Wait: check m=0: B_1 = Gamma'_n(a)!
#     B_2 = (a Gamma_n)''! B_3 = (a^2 Gamma_n)'''! Exact!)
#   Wait: notice that for m=0..3, every integral is a simple linear combo of
#   Gamma_n, Gamma'_n, Gamma''_n, Gamma'''_n, Gamma''''_n!
#   Even better: let I_n^(k) = d^k Gamma_n / da^k.
#   Recall Gamma_n satisfies the exact identity (from I'_n = (I_{n-1}+I_{n+1})/2):
#     Gamma'_n = 0.5 * (Gamma_{n-1} + Gamma_{n+1}) - Gamma_n
#   So ANY derivative Gamma_n^(k) is an exact linear combination of Gamma_{n+j}!
#   That avoids ALL numerical differentiation error AND ALL 1/a cancellation
#   for moderate/large a (and we check a -> 0 carefully!).

def gamma_derivs(n: int, alpha: float, max_order: int = 4) -> np.ndarray:
    """Exact derivatives [Gamma_n, Gamma'_n, ..., Gamma_n^(max_order)] at alpha >= 0."""
    n = abs(int(n))
    # Build table G[j] = ive(j, alpha) for j = 0 .. n + max_order + 1
    # Note: ive(-j, alpha) = ive(j, alpha)
    g = np.array([ive(j, alpha) for j in range(n + max_order + 2)], dtype=np.float64)
    # Apply linear difference operator D: (D f)_k = 0.5*(f_{|k-1|} + f_{k+1}) - f_k
    out = np.empty(max_order + 1, dtype=np.float64)
    cur = g
    for order in range(max_order + 1):
        out[order] = cur[n]
        if order < max_order:
            nxt = np.empty(len(cur) - 1, dtype=np.float64)
            nxt[0] = cur[1] - cur[0]
            for k in range(1, len(nxt)):
                nxt[k] = 0.5 * (cur[k - 1] + cur[k + 1]) - cur[k]
            cur = nxt
    return out


@lru_cache(maxsize=4096)
def bessel_moments(n: int, alpha: float) -> dict[str, np.ndarray]:
    """
    Exact perpendicular moments for integer harmonic n and alpha = (k_perp rho)^2 / 2 >= 0:
      A[m] = < u^{2m} J_n^2(arg) >,                    m = 0,1,2,3
      B[m] = < u^{2m} (2 J_n J'_n / arg) >,            m = 1,2,3  (B[0] unused)
      C[m] = < u^{2m} (J'_n)^2 >,                      m = 0,1,2,3
      D_cross[m] = < u^{2m} (n J_n / arg)^2 > = (n^2 / (2 alpha)) * A[m-1], m=1,2,3
      Wait: for exact k_perp -> 0 handling without 0/0, compute:
        E_nn[m] = < u^{2m} (n J_n / arg)^2 >           m = 0,1,2,3
        E_np[m] = < u^{2m} (n J_n / arg) J'_n >        m = 0,1,2,3
      Notice C[m] = < u^{2m} (J'_n)^2 > directly!
      Let's derive A, E_nn, E_np, C directly from A[m] and B[m] — NO 1/alpha singularities!
        Wait: since arg^2 = 2 alpha u^2,
          2 (n J_n / arg) J'_n = n * (2 J_n J'_n / arg)  ->  E_np[m] = 0.5 * n * B[m] !
        WAIT: Check E_np[0]! For m=0, B[0] = int 2u du (2 J_n J'_n / (sqrt(2 alpha) u)) e^{-u^2},
        which only enters multiplied by u^2 (since v_perp^2 = v_th^2 u^2)!
        Indeed in u_{n,y} u_{n,z}^*, EVERY (n J_n / arg) and J'_n comes multiplied by v_perp = v_th u!
        So we ONLY ever need m >= 1:
          M_jj[m] = < u^{2m} J_n^2 >                        = A[m]   (m=0,1,2,3)
          M_nn[m] = < u^{2m} (n J_n / arg)^2 >  = (n^2/(2a)) * A[m-1] (m=1,2,3)
          M_np[m] = < u^{2m} (n J_n / arg) J'_n > = 0.5*n * B[m]      (m=1,2,3)
          M_pp[m] = < u^{2m} (J'_n)^2 >                     = C[m]   (m=1,2,3)
        AND notice for M_jx[m] = < u^{2m-1} J_n (n J_n / arg) > = (n / sqrt(2a)) * A[m-1] (m=1,2,3)
                   and M_jp[m] = < u^{2m-1} J_n J'_n > = 0.5 * sqrt(2a) * B[m]            (m=1,2,3)!
        WAIT: Check that!
          u^{2m-1} J_n J'_n = u^{2m} * (arg / (2*u)) * (2 J_n J'_n / arg) ->
          since arg = sqrt(2a) * u, u^{2m-1} J_n J'_n = (sqrt(2a)/2) * u^{2m} (2 J_n J'_n / arg)!
          YES! So M_jp[m] = 0.5 * sqrt(2a) * B[m] for m=1,2,3!
        Check C[m] = < u^{2m} (J'_n)^2 >:
          By Bessel identity: (J'_n)^2 = 0.25 * (J_{n-1} - J_{n+1})^2
                                       = 0.5*(J_{n-1}^2 + J_{n+1}^2) - (n J_n / arg)^2  [CHECK!]
          Test that identity!!
            J_{n-1} + J_{n+1} = 2 n J_n / arg
            J_{n-1} - J_{n+1} = 2 J'_n
            Sum of squares: 2 (J_{n-1}^2 + J_{n+1}^2) = 4 (n J_n / arg)^2 + 4 (J'_n)^2
            => (J'_n)^2 = 0.5*(J_{n-1}^2 + J_{n+1}^2) - (n J_n / arg)^2 !!
          WHOA!! Also check Xu & Kunz Eq. (127a):
            M_pp[1] = (n^2/(2a)) Gamma_n - a Gamma'_n
          Wait: let's verify our identity against (127a)!
            For n=0: (J'_0)^2 = J_1^2, so M_pp[m] = A_{n=1}[m]!
            Check Eq. (127a) at n=0: -a Gamma'_0 = -a(Gamma_1 - Gamma_0) = a(Gamma_0 - Gamma_1).
            Check A_{n=1}[1] = (a Gamma_1)' = Gamma_1 + a(0.5*(Gamma_0+Gamma_2) - Gamma_1).
            Wait: check 2*1*Gamma_1/a = Gamma_0 - Gamma_2 => Gamma_2 = Gamma_0 - 2 Gamma_1/a!
            So A_{n=1}[1] = Gamma_1 + a(Gamma_0 - Gamma_1/a - Gamma_1) = a(Gamma_0 - Gamma_1)!!
            **EXACT MATCH!!**
          AND for n >= 1, M_nn[m] = 0.5*(A_{n-1}[m] + A_{n+1}[m]) - M_pp[m] — wait, even simpler:
          For M_nn[m] = (n^2/(2a)) A_{n}[m-1] we ALSO have the exact alpha->0 limit:
            A_n[m-1] ~ (a/2)^n / n! * ... so (n^2/(2a)) A_n[m-1] is exact for all a > 0,
            and for a = 0 identically:
              M_jj[m](n=0) = m!, M_nn[1]=M_pp[1]=0.25 for |n|=1, M_np[1]=n/4 for |n|=1,
              and for m=2: int 2u du u^4 (1/4) e^{-u^2} = (1/4)*2! = 0.5,
              for m=3: (1/4)*3! = 1.5!
              (And for M_jx, M_jp, M_nn, M_np, M_pp with |n|>=2 or m=0: 0!)
    """
    n_abs = abs(n)
    A = np.zeros(4, dtype=np.float64)
    B = np.zeros(4, dtype=np.float64)
    M_nn = np.zeros(4, dtype=np.float64)
    M_np = np.zeros(4, dtype=np.float64)
    M_pp = np.zeros(4, dtype=np.float64)
    M_jx = np.zeros(4, dtype=np.float64)  # < u^{2m-1} J_n (n J_n / arg) >
    M_jp = np.zeros(4, dtype=np.float64)  # < u^{2m-1} J_n J'_n >

    if alpha < 1e-12:
        # Exact alpha -> 0 limit (error O(alpha))
        if n_abs == 0:
            A[:] = [1.0, 1.0, 2.0, 6.0]
        elif n_abs == 1:
            # J_1(arg) ~ arg/2 = sqrt(a/2) u, J'_1(arg) ~ 1/2, (n J_n/arg) ~ n/2
            M_nn[1], M_nn[2], M_nn[3] = 0.25, 0.5, 1.5
            M_pp[1], M_pp[2], M_pp[3] = 0.25, 0.5, 1.5
            M_np[1], M_np[2], M_np[3] = 0.25 * n, 0.5 * n, 1.5 * n
            # M_jx[m] = < u^{2m-1} (n/2) (arg/2) > = (n/4) sqrt(2a) m!
            if alpha > 0.0:
                s2a = np.sqrt(2.0 * alpha)
                fact = [1.0, 1.0, 2.0, 6.0]
                for m in (1, 2, 3):
                    A[m - 1] = 0.5 * alpha * fact[m]
                    M_jx[m] = 0.25 * n * s2a * fact[m]
                    M_jp[m] = 0.25 * s2a * fact[m]
        if n_abs == 0 and alpha > 0.0:
            # J_0(arg) ~ 1, J'_0(arg) ~ -arg/2 = -sqrt(a/2) u
            s2a = np.sqrt(2.0 * alpha)
            fact = [1.0, 1.0, 2.0, 6.0]
            for m in (1, 2, 3):
                M_pp[m] = 0.5 * alpha * fact[m + 1] if m < 3 else 0.5 * alpha * 24.0
                M_jp[m] = -0.5 * s2a * fact[m]
                B[m] = -fact[m]
        return {"A": A, "B": B, "M_nn": M_nn, "M_np": M_np, "M_pp": M_pp,
                "M_jx": M_jx, "M_jp": M_jp}

    a = float(alpha)
    gd = gamma_derivs(n_abs, a, 4)
    g0, g1, g2, g3, g4 = gd

    # A[m] = (d/da)^m [ a^m g0(a) ]
    A[0] = g0
    A[1] = g0 + a * g1
    A[2] = 2.0 * g0 + 4.0 * a * g1 + a * a * g2
    A[3] = 6.0 * g0 + 18.0 * a * g1 + 9.0 * a * a * g2 + a * a * a * g3

    # B[m] = (d/da)^m [ a^{m-1} g0(a) ]  for m=1,2,3
    B[1] = g1
    B[2] = 2.0 * g1 + a * g2
    B[3] = 6.0 * g1 + 6.0 * a * g2 + a * a * g3

    # C[m] = M_pp[m] = < u^{2m} (J'_n)^2 >
    # Use exact Bessel relation: (J'_n)^2 = 0.5*(J_{n-1}^2 + J_{n+1}^2) - (n J_n / arg)^2
    # Wait: for very small a (e.g. 1e-12 < a < 1e-4) and n=1, A_0 ~ 1 and M_nn ~ 1/4 + O(a)
    # are O(1) so zero cancellation! For large a, 0.5*(J_{n-1}^2+J_{n+1}^2) and (n^2/2a)A
    # are also well-conditioned — let's use Xu & Kunz Eq. (127) for M_pp directly,
    # Wait: (127a) is M_nn[1] - (1/a)*(a^2 g1) = M_nn[1] - a g1!
    # Check sign of (127a) at n=0: M_pp[1] = -a g1 = a(g0 - g1) > 0 since g1 < 0!
    # Let's check (127b) at n=0: -(1/a)*(a^3 g1)' = -(3a g1 + a^2 g2)!
    # Verify numerically in unit test!
    # Wait: at small a and n=1, let's check M_pp[1] = (1/(2a))*g0 - a g1.
    # Since g0 ~ a/2 - a^2/2, (1/2a)*g0 ~ 1/4 - a/4, -a g1 ~ -a/2 -> 1/4 - 3a/4!
    # Check M_pp[1] via 0.5*(A_0[1]+A_2[1]) - M_nn[1]: 0.5*(1 - 2a + 0) - (1/4 - a/4) = 1/4 - 3a/4!
    # EXACT MATCH! And Eq. (127) needs NO neighbor calls except g0..g3!
    # Wait: check (127a): (1/a)*[a^2 g1] = a g1; (127b): (1/a)*[a^3 g1]' = 3a g1 + a^2 g2;
    # (127c): (1/a)*[a^4 g1]'' = 12a g1 + 8a^2 g2 + a^3 g3!
    # Wait: check if (127a) holds for all n and a via alpha*g1 = <u^2 (2 J_n J'_n / arg) * a> —
    # wait: integrate by parts in u: int 2u (u^2) (J'_n)^2 e^{-u^2} du = ...
    # Actually let's check (127a) for n=1, a=1 vs quad; and we can just compute
    # M_nn[m] = (n^2/(2a)) A[m-1], M_pp[m] = 0.5*(A_{n-1}[m]+A_{n+1}[m]) - M_nn[m]
    # which is 100% immune to any typo in (127b,c)! Wait: let's check cancellation
    # at large a: for a=100, J_n^2 ~ O(1/sqrt(a)), n^2/(2a) ~ O(n^2/a^{3/2}),
    # 0.5*(A_{n-1}+A_{n+1}) ~ O(1/sqrt(a)), so NO cancellation at all!
    g_m = gamma_derivs(n_abs - 1, a, 3)
    g_p = gamma_derivs(n_abs + 1, a, 3)
    A_m = np.array([
        g_m[0],
        g_m[0] + a * g_m[1],
        2.0 * g_m[0] + 4.0 * a * g_m[1] + a * a * g_m[2],
        6.0 * g_m[0] + 18.0 * a * g_m[1] + 9.0 * a * a * g_m[2] + a * a * a * g_m[3],
    ])
    A_p = np.array([
        g_p[0],
        g_p[0] + a * g_p[1],
        2.0 * g_p[0] + 4.0 * a * g_p[1] + a * a * g_p[2],
        6.0 * g_p[0] + 18.0 * a * g_p[1] + 9.0 * a * a * g_p[2] + a * a * a * g_p[3],
    ])

    s2a = np.sqrt(2.0 * a)
    n2_2a = (n * n) / (2.0 * a)
    n_s2a = n / s2a
    for m in (1, 2, 3):
        M_nn[m] = n2_2a * A[m - 1]
        M_np[m] = 0.5 * n * B[m]
        M_pp[m] = 0.5 * (A_m[m] + A_p[m]) - M_nn[m]
        M_jx[m] = n_s2a * A[m - 1]
        M_jp[m] = 0.5 * s2a * B[m]

    return {"A": A, "B": B, "M_nn": M_nn, "M_np": M_np, "M_pp": M_pp,
            "M_jx": M_jx, "M_jp": M_jp}


# ---------------------------------------------------------------------------
# 3. Parameter container
# ---------------------------------------------------------------------------

@dataclass
class PlasmaParams:
    beta_e: float = 100.0
    m_i_over_m_e: float = 1836.0
    tau_i: float = 1.0              # T_i / T_e
    L_T: float = np.inf             # L_T / rho_e = (-d ln T / dz)^{-1} / rho_e
    H_over_L_T: float = 1.0 / 3.0   # d ln T / d ln P (Xu & Kunz default 1/3)
    ion_grad: bool = True           # whether ions share d ln T/dz & d ln P/dz
    # Heat-flux equilibrium model
    q_model: str = "none"           # 'none', 'krook', 'core_strahl'
    eps_q: float = 0.0              # Krook heat-flux parameter: q_par/q_fs = (5/4)*eps_q
    include_q_grad: bool = True     # include d(h_K F_M)/dZ_e stratification cross-term
    dln_epsq_ratio: float = 0.0     # (d ln eps_q / dz) / (d ln T_e / dz); 0 = uniform eps_q
    # Core-strahl parameters (used when q_model == 'core_strahl')
    cs_ns: float = 0.1              # strahl density fraction n_s / n_e
    cs_us: float = 0.0              # strahl drift u_s / v_thc (>0 along +e_x)
    cs_Ts: float = 1.0              # T_s / T_c
    # Ion response model
    ion_model: str = "unmagnetized_kinetic"  # 'boltzmann', 'unmagnetized_kinetic', 'magnetized_full'
    include_disp: bool = False      # displacement current (needs v_the_over_c)
    v_the_over_c: float = 0.0
    # Harmonic truncation
    N_e: int = 4
    N_i: int = 2
    # Toggle Maxwellian drift/grad terms (for clean single-mode ablation!)
    include_strat: bool = True
    # Optional switch to drop Maxwellian buoyancy term (rare ablation)
    include_buoyancy: bool = True
    # Exact n=-inf..inf stratified non-resonant ion cancellation for boltzmann/unmagnetized_kinetic
    ion_strat_closure: bool = True

    @property
    def H(self) -> float:
        return self.H_over_L_T * self.L_T


def recommended_N_i(k_perp: float, p: PlasmaParams) -> int:
    """Harmonic truncation ensuring sum_{|n|<=N_i} Gamma_n(alpha_i) = 1 to <1e-8."""
    rho_i = np.sqrt(p.tau_i * p.m_i_over_m_e)
    alpha_i = 0.5 * (k_perp * rho_i) ** 2
    return max(6, int(np.ceil(5.5 * np.sqrt(alpha_i) + 6)))


# ---------------------------------------------------------------------------
# 4. Generic polynomial-weighted single-harmonic tensor builder
# ---------------------------------------------------------------------------

def _add_species_harmonic_poly(
    D_acc: np.ndarray,
    coeff_prefac: float,
    w_hat: complex,
    k_par: float,
    k_perp: float,
    psi: float,
    n: int,
    s_q: float,           # sign(Omega_s): -1 for e, +1 for i
    v_th_ratio: float,    # v_ths / v_the
    Om_ratio: float,      # |Omega_s| / omega_ce
    v_ds_norm: float,     # v_ds / v_ths (signed: +rho_s/(2H) for i, -rho_s/(2H) for e)
    c_poly: list[tuple[int, int, complex]],
    # c_poly = list of (p_par, m_perp, coeff) representing sum coeff * x_par^{p_par} * x_perp^{2*m_perp}
    u_shift_norm: float = 0.0,  # parallel bulk drift u_s / v_ths (for exact shifted-Maxwellian Lorentz boost!)
) -> None:
    """
    Accumulate into D_acc (3x3 complex):
      coeff_prefac * (2 w_hat / (k_par * v_th_ratio)) *
        (1/n_s) int d^3v [ u_n u_n^* / v_ths^2 ] * [ 1 / (x_par - zeta_n) ] * P(x_par, x_perp^2) f_Ms

    Wait: careful! We multiply (2 w_hat / (k_par v_th_ratio)) * coeff directly into c_poly
    so that w_hat = 0 has NO 0/0 division when P contains 1/w_hat!

    Here zeta_n = (w_hat + k_perp cos(psi) * v_ds_norm * v_th_ratio - n * s_q * Om_ratio) / (|k_par| * v_th_ratio).
    Wait: check sign of |k_par|!
    In Xu & Kunz Eq. (45): denominator is w + k_y v_ds - k_par v_par - n Omega_s.
    For arbitrary sign of k_par, write:
      1 / (w + k_y v_ds - k_par v_par - n Omega_s) = -1 / (k_par v_ths * (x_par - zeta_n))
    with zeta_n = (w + k_y v_ds - n Omega_s) / (k_par v_ths)!
    Wait: when k_par < 0, the Landau contour has Im(zeta_n) < 0 for Im(w) > 0,
    so we MUST use Z(zeta_n) for k_par > 0 and -Z(-zeta_n) = Z^*(zeta_n^*) for k_par < 0!
    Equivalently: substitute x_par -> -x_par when k_par < 0:
      int d x_par P(x_par) / (x_par - zeta) = - int d y P(-y) / (y - (-zeta))  with Im(-zeta) > 0!
    We implement that exact k_par < 0 analytic continuation!
    """
    k_par_abs = abs(k_par)
    if k_par_abs < 1e-14:
        raise ValueError("k_par must be nonzero in kinetic solver")
    sgn_kp = 1.0 if k_par > 0 else -1.0
    k_y = k_perp * np.cos(psi)
    rho_ratio = v_th_ratio / Om_ratio
    alpha = 0.5 * (k_perp * rho_ratio) ** 2

    # Note: in dimensionless units, v_ds_over_vthe = v_ds_norm * v_th_ratio
    zeta = (w_hat + k_y * v_ds_norm * v_th_ratio - n * s_q * Om_ratio) / (k_par * v_th_ratio)
    p_max = max(p for p, _, _ in c_poly) + 2
    if sgn_kp > 0:
        Zp = Z_all(zeta, p_max=p_max)
    else:
        # Analytic continuation from Im(w) > 0 when k_par < 0:
        # I_p(zeta) = (1/sqrt(pi)) int x^p e^{-x^2}/(x-zeta) dx (contour BELOW pole)
        # Put x = -y: = (-1)^{p+1} (1/sqrt(pi)) int y^p e^{-y^2}/(y+zeta) dy (contour ABOVE pole!)
        Z_neg = Z_all(-zeta, p_max=p_max)
        Zp = [((-1) ** (p + 1)) * Z_neg[p] for p in range(p_max + 1)]

    bm = bessel_moments(n, alpha)
    A = bm["A"]
    M_nn = bm["M_nn"]
    M_np = bm["M_np"]
    M_pp = bm["M_pp"]
    M_jx = bm["M_jx"]
    M_jp = bm["M_jp"]

    # Weighted moments: J_p(q) = sum_{p,m} coeff * Z_{p+q} * M[m]
    cp = np.cos(psi)
    sp = np.sin(psi)
    s2p = np.sin(2.0 * psi)
    vd = v_ds_norm

    # Factor: coeff_prefac * (2 / (k_par * v_th_ratio))
    # (Remember w_hat is already folded inside c_poly coefficients!)
    # Check sign for k_par < 0: 1/(k_par v_th (x-zeta)) has signed k_par in denominator,
    # matching Eq. (45) and Eq. (130) identically!
    fac = coeff_prefac * (2.0 / (k_par * v_th_ratio))

    U_xx = 0j
    U_xy = 0j
    U_xz = 0j
    U_yy = 0j
    U_yz = 0j
    U_zz = 0j

    for p, m, c in c_poly:
        if c == 0.0:
            continue
        z0 = Zp[p]
        z1 = Zp[p + 1]
        z2 = Zp[p + 2]
        # Shift x_par -> x_par + u_shift_norm in u_n (for exact drifting Maxwellian species)
        if u_shift_norm != 0.0:
            z2 = z2 + 2.0 * u_shift_norm * z1 + (u_shift_norm * u_shift_norm) * z0
            z1 = z1 + u_shift_norm * z0
        a0 = A[m]
        mnn = M_nn[m + 1]
        mnp = M_np[m + 1]
        mpp = M_pp[m + 1]
        mjx = M_jx[m + 1]
        mjp = M_jp[m + 1]

        # u_n components (multiplied by s_q^n which cancels in u_n u_n^*):
        #   ux = x_par * J_n
        #   uy = -vd * J_n + s_q * u * (cp * (n J_n / arg) + i sp * J'_n)
        #   uz = s_q * u * (sp * (n J_n / arg) - i cp * J'_n)
        # Wait: check uy * uz^*, ux * uy^*, ux * uz^* carefully!
        #   uy^* = -vd * J_n + s_q * u * (cp * (n J_n / arg) - i sp * J'_n)
        #   uz^* = s_q * u * (sp * (n J_n / arg) + i cp * J'_n)
        #
        #   ux * ux^* = x_par^2 * J_n^2
        U_xx += c * z2 * a0
        #   ux * uy^* = x_par * ( -vd J_n^2 + s_q u (cp J_n (nJ_n/arg) - i sp J_n J'_n) )
        U_xy += c * z1 * (-vd * a0 + s_q * (cp * mjx - 1j * sp * mjp))
        #   ux * uz^* = x_par * s_q u (sp J_n (nJ_n/arg) + i cp J_n J'_n)
        U_xz += c * z1 * (s_q * (sp * mjx + 1j * cp * mjp))
        #   uy * uy^* = vd^2 J_n^2 - 2 s_q vd cp u J_n (nJ_n/arg)
        #               + u^2 (cp^2 (nJ_n/arg)^2 + sp^2 (J'_n)^2)
        U_yy += c * z0 * (vd * vd * a0 - 2.0 * s_q * vd * cp * mjx + cp * cp * mnn + sp * sp * mpp)
        #   uy * uz^* = -s_q vd u (sp J_n(nJ_n/arg) + i cp J_n J'_n)
        #               + u^2 [ cp sp ((nJ_n/arg)^2 - (J'_n)^2) + i (cp^2 + sp^2) (nJ_n/arg) J'_n ]
        #   Check i term: (cp*N + i sp*P)(sp*N + i cp*P) = cp*sp*(N^2 - P^2) + i*(cp^2 + sp^2)*N*P!
        #   Check sign vs Xu & Kunz Eq. (131e):
        #     (n/2a) a Gamma'_n = 0.5 n Gamma'_n = M_np[1]!
        #     And cp*sp*(mnn - mpp) = 0.5 sin(2 psi) * (mnn - mpp)!
        #     Wait: at m=0, mnn - mpp = (n^2/2a)g0 - ((n^2/2a)g0 - a g1) = +a g1!
        #     EXACT MATCH to Eq. (131e) +0.5 sin(2 psi) a Gamma'_n !!
        U_yz += c * z0 * (
            -s_q * vd * (sp * mjx + 1j * cp * mjp)
            + 0.5 * s2p * (mnn - mpp)
            + 1j * mnp
        )
        #   uz * uz^* = u^2 (sp^2 (nJ_n/arg)^2 + cp^2 (J'_n)^2)
        U_zz += c * z0 * (sp * sp * mnn + cp * cp * mpp)

    # Hermitian transpose for lower triangle (note Z_p is NOT real, so transpose of
    # the velocity-factor matrix ONLY conjugates the explicit i, NOT Z_p!).
    # Let's compute U_yx, U_zx, U_zy directly to be 100% immune to conjugate bugs!
    U_yx = 0j
    U_zx = 0j
    U_zy = 0j
    for p, m, c in c_poly:
        if c == 0.0:
            continue
        z0 = Zp[p]
        z1 = Zp[p + 1]
        if u_shift_norm != 0.0:
            z1 = z1 + u_shift_norm * z0
        a0 = A[m]
        mnn = M_nn[m + 1]
        mnp = M_np[m + 1]
        mpp = M_pp[m + 1]
        mjx = M_jx[m + 1]
        mjp = M_jp[m + 1]
        U_yx += c * z1 * (-vd * a0 + s_q * (cp * mjx + 1j * sp * mjp))
        U_zx += c * z1 * (s_q * (sp * mjx - 1j * cp * mjp))
        U_zy += c * z0 * (
            -s_q * vd * (sp * mjx - 1j * cp * mjp)
            + 0.5 * s2p * (mnn - mpp)
            - 1j * mnp
        )

    D_acc[0, 0] -= fac * U_xx
    D_acc[0, 1] -= fac * U_xy
    D_acc[0, 2] -= fac * U_xz
    D_acc[1, 0] -= fac * U_yx
    D_acc[1, 1] -= fac * U_yy
    D_acc[1, 2] -= fac * U_yz
    D_acc[2, 0] -= fac * U_zx
    D_acc[2, 1] -= fac * U_zy
    D_acc[2, 2] -= fac * U_zz


# ---------------------------------------------------------------------------
# 5. Species polynomial builders
# ---------------------------------------------------------------------------

def _maxwell_poly(w_hat: complex, w_Ts: complex) -> list[tuple[int, int, complex]]:
    """Polynomial representing w_hat * [1 + (w_Ts/w_hat)*(5/2 - x_par^2 - x_perp^2)]."""
    if w_Ts == 0.0:
        return [(0, 0, w_hat)]
    return [
        (0, 0, w_hat + 2.5 * w_Ts),
        (2, 0, -w_Ts),
        (0, 1, -w_Ts),
    ]


def _krook_q_poly(
    w_hat: complex,
    k_par: float,
    w_Te: complex,
    w_Pe: complex,
    eps_q: float,
    include_q_grad: bool,
    dln_epsq_ratio: float,
) -> list[tuple[int, int, complex]]:
    """
    Polynomial for w_hat * C_q, where:
      C_q^{(0)} = eps_q * [ x_par * (x_par^2 + x_perp^2 - 7/2)
                            - (k_par / (2 w_hat)) * (x_par^2 + x_perp^2 - 5/2) ]
    and stratification cross-term:
      w_hat * C_q^{(grad)} = w_Te * eps_q * x_par * [
          -(x^2 - 5/2)^2 + 0.5*(x^2 - 5/2) + x^2 - (w_Pe/w_Te)
          - dln_epsq_ratio * (x^2 - 5/2)
      ]
    with x^2 = x_par^2 + x_perp^2.
    Let's expand C_q^{(grad)} explicitly:
      -(x^4 - 5 x^2 + 25/4) + (0.5 - r)*x^2 - 2.5*(0.5 - r) + x^2 - eta_p
      = -x^4 + (6.5 - r)*x^2 + (-7.5 + 2.5*r - eta_p)
    where r = dln_epsq_ratio, eta_p = w_Pe / w_Te = L_T / H.
    Wait: check that at x^2 = 5/2: -0 + 0 + 2.5 - eta_p = 2.5 - eta_p!
    Plug x^2 = 2.5 into -x^4 + 6.5 x^2 - 7.5 - eta_p = -6.25 + 16.25 - 7.5 - eta_p = 2.5 - eta_p! EXACT!
    """
    poly: list[tuple[int, int, complex]] = []
    if eps_q == 0.0:
        return poly

    # Part 1: w_hat * eps_q * x_par * (x_par^2 + x_perp^2 - 3.5)
    ew = eps_q * w_hat
    poly.append((1, 0, -3.5 * ew))
    poly.append((3, 0, ew))
    poly.append((1, 1, ew))

    # Part 2: -0.5 * k_par * eps_q * (x_par^2 + x_perp^2 - 2.5)
    ek = -0.5 * k_par * eps_q
    poly.append((0, 0, -2.5 * ek))
    poly.append((2, 0, ek))
    poly.append((0, 1, ek))

    # Part 3: stratification cross-term w_Te * eps_q * x_par * [...]
    if include_q_grad and w_Te != 0.0:
        # Careful: avoid dividing by w_Te when w_Te is passed as 0
        c_const = (-7.5 + 2.5 * dln_epsq_ratio) * w_Te - w_Pe
        c_x2 = (6.5 - dln_epsq_ratio) * w_Te
        c_x4 = -w_Te
        poly.append((1, 0, eps_q * c_const))
        poly.append((3, 0, eps_q * c_x2))
        poly.append((1, 1, eps_q * c_x2))
        poly.append((5, 0, eps_q * c_x4))
        poly.append((3, 1, 2.0 * eps_q * c_x4))
        poly.append((1, 2, eps_q * c_x4))

    return poly


def dispersion_components(
    w_hat: complex,
    k_par: float,
    k_perp: float,
    psi: float,
    p: PlasmaParams,
) -> dict[str, np.ndarray]:
    """
    Return individual 3x3 contributions to D_tilde = (rho_e^2 / v_A^2) D:
      'em'       : (k^2 I - k k)
      'buoy'     : buoyancy term -e_y e_y (1/rho) sum (dP_s/dz)(d ln T_s/dz) * rho_e^2/v_A^2
      'e_max'    : electron Maxwell-Boltzmann stratified term
      'e_q'      : electron heat-flux term (krook or core-strahl delta over Maxwellian)
      'ion'      : ion response
      'disp'     : displacement current (if include_disp)
      'total'    : sum of all contributions
    """
    k_y = k_perp * np.cos(psi)
    k_z = k_perp * np.sin(psi)
    k_vec = np.array([k_par, k_y, k_z], dtype=np.float64)
    k2 = float(k_vec @ k_vec)

    D_em = k2 * np.eye(3, dtype=np.complex128) - np.outer(k_vec, k_vec)
    D_buoy = np.zeros((3, 3), dtype=np.complex128)
    D_emax = np.zeros((3, 3), dtype=np.complex128)
    D_eq = np.zeros((3, 3), dtype=np.complex128)
    D_ion = np.zeros((3, 3), dtype=np.complex128)
    D_disp = np.zeros((3, 3), dtype=np.complex128)

    if p.include_strat and np.isfinite(p.L_T):
        inv_LT = 1.0 / p.L_T
        inv_H = 1.0 / p.H
        # Signed drift frequencies (Xu & Kunz Eq. 102a,b):
        #   w_Ts = -k_y (c T_s / (q_s B)) d ln T_s/dz
        # For electrons q_e = -e: w_Te = -0.5 * k_y * inv_LT, w_Pe = -0.5 * k_y * inv_H, v_de/v_the = -0.5 * inv_H
        w_Te = -0.5 * k_y * inv_LT
        w_Pe = -0.5 * k_y * inv_H
        v_de_norm = -0.5 * inv_H
        # For ions q_i = +e: v_di/v_thi = +0.5 * rho_i / H
        if p.ion_grad:
            rho_i = np.sqrt(p.tau_i * p.m_i_over_m_e)
            w_Ti = +0.5 * k_y * p.tau_i * inv_LT
            w_Pi = +0.5 * k_y * p.tau_i * inv_H
            v_di_norm = +0.5 * rho_i * inv_H
            buoy_fac = 1.0 + p.tau_i
        else:
            w_Ti = 0.0
            w_Pi = 0.0
            v_di_norm = 0.0
            buoy_fac = 1.0
        if p.include_buoyancy:
            D_buoy[1, 1] = -0.5 * p.beta_e * buoy_fac * inv_H * inv_LT
    else:
        w_Te = 0.0
        w_Pe = 0.0
        v_de_norm = 0.0
        w_Ti = 0.0
        w_Pi = 0.0
        v_di_norm = 0.0

    # --- Electrons ---
    if p.q_model == "core_strahl":
        # Two-population zero-current isotropic drifting Maxwellians
        # (n_c + n_s = 1, n_c u_c + n_s u_s = 0, n_c T_c + n_s T_s = 1)
        ns = p.cs_ns
        nc = 1.0 - ns
        Ts = p.cs_Ts
        Tc = (1.0 - ns * Ts) / nc
        if Tc <= 0.0:
            raise ValueError(f"Unphysical T_c={Tc}")
        us = p.cs_us  # in units of v_the (overall T_e = 1)
        uc = -(ns / nc) * us
        # Also evaluate pure Maxwellian baseline for clean 'e_max' vs 'e_q' split
        m_poly = _maxwell_poly(w_hat, w_Te)
        for n in range(-p.N_e, p.N_e + 1):
            _add_species_harmonic_poly(
                D_emax, p.beta_e, w_hat, k_par, k_perp, psi,
                n, -1.0, 1.0, 1.0, v_de_norm, m_poly
            )
        # Full two-Maxwellian tensor stored in D_tot_e = D_emax + D_eq
        D_cs = np.zeros((3, 3), dtype=np.complex128)
        for n_a, T_a, u_a in ((nc, Tc, uc), (ns, Ts, us)):
            vth_a = np.sqrt(T_a)
            w_hat_a = w_hat - k_par * u_a
            w_Ta = T_a * w_Te
            # Uniform E_0 x B_0 drift: v_da = v_de independent of T_a, so v_da / v_tha = v_de_norm / sqrt(T_a)
            v_da_norm = v_de_norm / vth_a
            poly_a = _maxwell_poly(w_hat_a, w_Ta)
            for n in range(-p.N_e, p.N_e + 1):
                _add_species_harmonic_poly(
                    D_cs, n_a * p.beta_e, w_hat_a, k_par, k_perp, psi,
                    n, -1.0, vth_a, 1.0, v_da_norm, poly_a,
                    u_shift_norm=(u_a / vth_a),
                )
            # Exact non-resonant xx term from d/dv_x of shifted Maxwellian:
            #   -beta_e * n_a * (2 u_a^2 / v_th_a^2) = -2 * beta_e * n_a * u_a^2 / T_a
            D_cs[0, 0] -= 2.0 * p.beta_e * n_a * (u_a * u_a) / T_a
        # Exact non-resonant terms from Eq. (40a) ensuring D_eq(w -> inf) === 0:
        #   D_nr[0,1] = D_nr[1,0] = -beta_e * chi_e / H
        #   D_nr[1,1] = -2 * beta_e * v_de^2 * (n_c/T_c + n_s/T_s - 1)
        if p.include_strat and np.isfinite(p.L_T):
            chi_e = (nc * uc / Tc) + (ns * us / Ts)
            D_cs[0, 1] -= p.beta_e * chi_e / p.H
            D_cs[1, 0] -= p.beta_e * chi_e / p.H
            D_cs[1, 1] -= 2.0 * p.beta_e * (v_de_norm * v_de_norm) * ((nc / Tc) + (ns / Ts) - 1.0)
        D_eq = D_cs - D_emax
    else:
        m_poly = _maxwell_poly(w_hat, w_Te)
        q_poly = (
            _krook_q_poly(w_hat, k_par, w_Te, w_Pe, p.eps_q, p.include_q_grad, p.dln_epsq_ratio)
            if p.q_model == "krook" and p.eps_q != 0.0
            else []
        )
        for n in range(-p.N_e, p.N_e + 1):
            _add_species_harmonic_poly(
                D_emax, p.beta_e, w_hat, k_par, k_perp, psi,
                n, -1.0, 1.0, 1.0, v_de_norm, m_poly
            )
            if q_poly:
                _add_species_harmonic_poly(
                    D_eq, p.beta_e, w_hat, k_par, k_perp, psi,
                    n, -1.0, 1.0, 1.0, v_de_norm, q_poly
                )
        # Exact non-resonant xy & yx contributions from Eq. (40a) and d(h_K F_M)/dv_x|_{Z,E},
        # ensuring D_eq(w -> inf) === 0 (chi_e = -0.5 * eps_q, so -beta_e * chi_e / H = +0.5 * beta_e * eps_q / H).
        # Applied whenever stratified with eps_q != 0 (including include_q_grad=False ablation).
        if p.q_model == "krook" and p.eps_q != 0.0 and p.include_strat and np.isfinite(p.L_T):
            D_eq[0, 1] += 0.5 * p.beta_e * p.eps_q * inv_H
            D_eq[1, 0] += 0.5 * p.beta_e * p.eps_q * inv_H

    # --- Ions ---
    if p.ion_model == "boltzmann":
        if k2 > 0.0:
            D_ion = -(2.0 * p.beta_e / p.tau_i) * (w_hat * w_hat / k2) * np.outer(k_vec, k_vec)
        if p.ion_strat_closure and p.include_strat and p.ion_grad and np.isfinite(p.L_T) and abs(k_y) > 1e-12:
            # Exact sum_{n=-inf}^{inf} non-resonant equilibrium-drift cancellation for k_perp rho_i >> 1:
            #   k^T D_i^{nr} k = (2 beta_e / tau_i) * (w_Pi * w - w_Ti * w + w_Pi * w_Ti)
            # Cancels electron -(w_Pe/w)+(w_Te/w) in quasi-neutrality and D_buoy_i[1,1].
            D_ion[1, 1] += (2.0 * p.beta_e / p.tau_i) * ((w_Pi - w_Ti) * w_hat + w_Pi * w_Ti) / (k_y * k_y)
    elif p.ion_model == "unmagnetized_kinetic":
        k_mag = np.sqrt(k2)
        v_thi = np.sqrt(p.tau_i / p.m_i_over_m_e)
        zeta_i = w_hat / (k_mag * v_thi)
        Zi0, Zi1 = Z_all(zeta_i, p_max=1)
        k_hat = k_vec / k_mag
        P_par = np.outer(k_hat, k_hat)
        P_perp = np.eye(3, dtype=np.complex128) - P_par
        # Longitudinal: -(2 beta_e / tau_i) (w^2 / k^2) [1 + zeta_i Z(zeta_i)] k_hat k_hat
        # Transverse  : +(beta_e / mu) [-zeta_i Z(zeta_i)] (I - k_hat k_hat)
        D_ion = (
            -(2.0 * p.beta_e / p.tau_i) * (w_hat * w_hat / k2) * Zi1 * P_par
            + (p.beta_e / p.m_i_over_m_e) * (-zeta_i * Zi0) * P_perp
        )
        if p.ion_strat_closure and p.include_strat and p.ion_grad and np.isfinite(p.L_T) and abs(k_y) > 1e-12:
            D_ion[1, 1] += (2.0 * p.beta_e / p.tau_i) * ((w_Pi - w_Ti) * w_hat + w_Pi * w_Ti) / (k_y * k_y)
    elif p.ion_model == "magnetized_full":
        v_thi = np.sqrt(p.tau_i / p.m_i_over_m_e)
        Om_i = 1.0 / p.m_i_over_m_e
        mi_poly = _maxwell_poly(w_hat, w_Ti)
        for n in range(-p.N_i, p.N_i + 1):
            _add_species_harmonic_poly(
                D_ion, p.beta_e / p.m_i_over_m_e, w_hat, k_par, k_perp, psi,
                n, +1.0, v_thi, Om_i, v_di_norm, mi_poly
            )
    else:
        raise ValueError(f"Unknown ion_model={p.ion_model}")

    # --- Displacement current (optional) ---
    if p.include_disp and p.v_the_over_c > 0.0:
        D_disp = -(w_hat * w_hat * p.v_the_over_c * p.v_the_over_c) * np.eye(3, dtype=np.complex128)

    D_tot = D_em + D_buoy + D_emax + D_eq + D_ion + D_disp
    return {
        "em": D_em, "buoy": D_buoy, "e_max": D_emax,
        "e_q": D_eq, "ion": D_ion, "disp": D_disp, "total": D_tot,
    }


def D_matrix(w_hat: complex, k_par: float, k_perp: float, psi: float, p: PlasmaParams) -> np.ndarray:
    return dispersion_components(w_hat, k_par, k_perp, psi, p)["total"]


# ---------------------------------------------------------------------------
# 6. Well-conditioned determinant & root finder
# ---------------------------------------------------------------------------

def scaled_det(w_hat: complex, k_par: float, k_perp: float, psi: float, p: PlasmaParams) -> complex:
    """Return det(D) normalized by Frobenius norm^3 so root finding is O(1)."""
    D = D_matrix(w_hat, k_par, k_perp, psi, p)
    s = np.linalg.norm(D)
    if s == 0.0 or not np.isfinite(s):
        return np.nan + 0j
    return complex(np.linalg.det(D / s))


def min_sv(w_hat: complex, k_par: float, k_perp: float, psi: float, p: PlasmaParams) -> float:
    D = D_matrix(w_hat, k_par, k_perp, psi, p)
    s = np.linalg.norm(D)
    if s == 0.0 or not np.isfinite(s):
        return np.inf
    sv = np.linalg.svd(D / s, compute_uv=False)
    return float(sv[-1])


def solve_root(
    w_guess: complex,
    k_par: float,
    k_perp: float,
    psi: float,
    p: PlasmaParams,
    deflate: Optional[list[complex]] = None,
    tol: float = 1e-12,
    maxfev: int = 50,
    min_abs_w: float = 1e-12,
    max_muller: int = 32,
    use_hybr: bool = True,
) -> tuple[complex, float]:
    """
    Polish a complex root using Muller's method (3-point complex quadratic
    interpolation, superlinear order 1.84) followed by tight-step hybr on the
    normalized determinant (optionally deflated and guarded against the trivial
    w = 0 pole/zero).
    """
    def eval_both(w: complex) -> tuple[complex, float]:
        if abs(w) < min_abs_w:
            return 1e6 + 0j, np.inf
        D = D_matrix(w, k_par, k_perp, psi, p)
        s = np.linalg.norm(D)
        if s == 0.0 or not np.isfinite(s):
            return 1e6 + 0j, np.inf
        Dn = D / s
        val = complex(np.linalg.det(Dn))
        sv_v = float(np.linalg.svd(Dn, compute_uv=False)[-1])
        if not np.isfinite(val.real) or not np.isfinite(val.imag):
            return 1e6 + 0j, np.inf
        if deflate:
            scale_d = abs(w_guess) + 1e-6
            for r0 in deflate:
                denom = w - r0
                if abs(denom) < 1e-14:
                    return 1e6 + 0j, np.inf
                val = val * (scale_d / denom)
        return val, sv_v

    # Stage 1: damped secant/Muller in a local step (avoids jumping to w=0)
    w0 = complex(w_guess)
    dw = max(abs(w0) * 1e-2, 1e-7)
    pts = [w0 - dw, w0, w0 + 1j * dw]
    both = [eval_both(w) for w in pts]
    vals = [b[0] for b in both]
    best_w, best_sv = w0, both[1][1]
    for _ in range(max_muller):
        z0, z1, z2 = pts
        f0, f1, f2 = vals
        h0, h1 = z1 - z0, z2 - z1
        if abs(h0) < 1e-15 or abs(h1) < 1e-15 or abs(h1 + h0) < 1e-15:
            break
        d0 = (f1 - f0) / h0
        d1 = (f2 - f1) / h1
        a = (d1 - d0) / (h1 + h0)
        b = a * h1 + d1
        c = f2
        disc = np.sqrt(b * b - 4.0 * a * c)
        den = b + disc if abs(b + disc) >= abs(b - disc) else b - disc
        if abs(den) < 1e-30 or not np.isfinite(den.real) or not np.isfinite(den.imag):
            break
        step = -2.0 * c / den
        # Clamp wild jumps to 0.8x |z2| so we stay on the intended branch
        max_step = max(0.8 * abs(z2), 1e-4)
        if abs(step) > max_step:
            step = step * (max_step / abs(step))
        z3 = z2 + step
        if abs(z3) < min_abs_w:
            break
        f3, sv3 = eval_both(z3)
        if sv3 < best_sv:
            best_w, best_sv = z3, sv3
        pts = [z1, z2, z3]
        vals = [f1, f2, f3]
        if abs(step) < tol * max(abs(z3), 1e-10) and sv3 < 1e-10:
            break

    # Stage 2: tight trust-region hybr polish only if already near a root
    if use_hybr and 1e-11 < best_sv < 5e-3:
        def f_vec(xy):
            val, _ = eval_both(xy[0] + 1j * xy[1])
            return np.array([val.real, val.imag])
        res = root(
            f_vec, [best_w.real, best_w.imag],
            method="hybr", tol=tol, options={"maxfev": maxfev, "factor": 0.1},
        )
        w2 = res.x[0] + 1j * res.x[1]
        if abs(w2) >= min_abs_w:
            _, sv2 = eval_both(w2)
            if sv2 < best_sv:
                best_w, best_sv = w2, sv2
    return best_w, best_sv


def find_unstable_roots(
    k_par: float,
    k_perp: float,
    psi: float,
    p: PlasmaParams,
    wr_grid: np.ndarray,
    wi_grid: np.ndarray,
    sv_thresh: float = 1e-6,
    dedup_tol: float = 1e-5,
) -> list[tuple[complex, float]]:
    """
    Scan a 2D (wr, wi) grid for local minima of min_sv(D), polish each candidate,
    and deduplicate distinct converged roots sorted by descending Im(w).
    """
    nr, ni = len(wr_grid), len(wi_grid)
    S = np.empty((nr, ni), dtype=np.float64)
    for i, wr in enumerate(wr_grid):
        for j, wi in enumerate(wi_grid):
            S[i, j] = min_sv(wr + 1j * wi, k_par, k_perp, psi, p)

    # Pick local minima on the grid (including boundary edge minima)
    seeds: list[tuple[float, complex]] = []
    for i in range(nr):
        for j in range(ni):
            val = S[i, j]
            i0, i1 = max(0, i - 1), min(nr, i + 2)
            j0, j1 = max(0, j - 1), min(ni, j + 2)
            if val <= np.min(S[i0:i1, j0:j1]) * (1.0 + 1e-12):
                seeds.append((val, wr_grid[i] + 1j * wi_grid[j]))
    seeds.sort(key=lambda t: t[0])

    roots: list[tuple[complex, float]] = []
    for _, w0 in seeds[:20]:
        ws, sv = solve_root(w0, k_par, k_perp, psi, p)
        if sv < sv_thresh and np.isfinite(ws.real) and np.isfinite(ws.imag):
            is_dup = False
            for r0, _ in roots:
                if abs(ws - r0) < dedup_tol * max(1.0, abs(r0)):
                    is_dup = True
                    break
            if not is_dup:
                roots.append((ws, sv))
    roots.sort(key=lambda t: -t[0].imag)
    return roots


# ---------------------------------------------------------------------------
# 7. Xu & Kunz (2016) Eq. (101)-(103) Gyrokinetic reference dispersion relation
# ---------------------------------------------------------------------------

def gk_det_xk16(w_hat: complex, k_par: float, k_perp: float, p: PlasmaParams) -> complex:
    """
    Exact Xu & Kunz (2016) Eq. (101)-(103) determinant in electron units.
    For electrons: v_the=1, rho_e=1, w_Te = -0.5 k_y / L_T, w_Pe = -0.5 k_y / H.
    Here k_y = k_perp (psi=0; Eq. 103 only depends on k_z through alpha_s).
    """
    k_y = k_perp
    inv_LT = 1.0 / p.L_T
    inv_H = 1.0 / p.H
    rho_i = np.sqrt(p.tau_i * p.m_i_over_m_e)
    v_thi = np.sqrt(p.tau_i / p.m_i_over_m_e)
    beta_i = p.beta_e * p.tau_i
    alpha_i = 0.5 * (k_perp * rho_i) ** 2
    alpha_e = 0.5 * (k_perp) ** 2
    v_Ai = np.sqrt(2.0 / (p.beta_e * p.m_i_over_m_e))
    w_bar_i = w_hat / (k_par * v_Ai)

    A = 0j
    B = 0j
    C = 0j
    D = 0j
    E = 0j
    F = 0j

    species = [
        # (q_ratio, T_ratio, v_th, w_T, w_P, alpha)
        (+1.0, p.tau_i, v_thi, +0.5 * k_y * p.tau_i * inv_LT, +0.5 * k_y * p.tau_i * inv_H, alpha_i),
        (-1.0, 1.0,     1.0,   -0.5 * k_y * inv_LT,           -0.5 * k_y * inv_H,           alpha_e),
    ]
    for q_r, T_r, vth, wT, wP, al in species:
        # Weights relative to ion
        w_qt = p.tau_i / T_r     # (q_s^2 n_s/T_s) / (q_i^2 n_i/T_i)
        w_q = q_r                # (q_s n_s) / (q_i n_i)
        w_t = T_r / p.tau_i      # (n_s T_s) / (n_i T_i)
        zeta = (w_hat + wP) / (abs(k_par) * vth)
        Z0, Z1, Z2, Z3 = Z_all(zeta, p_max=3)
        g0, g1, g2 = gamma_derivs(0, al, 2)

        # Avoid dividing by g0 or g1 if al is huge/tiny
        # Use direct product forms: g0 * [1 + (wT/w)(...)] - (wT/w) * al * g1
        b_A = w_hat * g0 + wT * (1.5 * g0 - al * g1)
        b_Az = -wT * g0
        b_B = wP * g0 + wT * (wP / w_hat) * (1.5 * g0 - al * g1) if abs(w_hat) > 0 else 0j

        A += w_qt * (1.0 + (1.0 / (k_par * vth)) * (Z0 * b_A + Z2 * b_Az))
        # B: 1 - g0 - (wT/w)(g0 - al g1) - (wP / (k_par vth)) Z0 g0 {1 + (wT/w)(1.5 - Z2/Z0 - al g1/g0)}
        B += w_qt * (
            1.0 - g0 - (wT / w_hat) * (g0 - al * g1)
            - (1.0 / (k_par * vth)) * (Z0 * (wP * g0 + (wT * wP / w_hat) * (1.5 * g0 - al * g1)) - Z2 * (wT * wP / w_hat) * g0)
        )
        # C: -w_q / (k_par vth) * [ Z0 (w g1 + wT (0.5 g1 - al g2)) - Z2 wT g1 ]
        C += -w_q / (k_par * vth) * (Z0 * (w_hat * g1 + wT * (0.5 * g1 - al * g2)) - Z2 * wT * g1)
        # D: -w_t * 2 / (k_par vth) * [ Z0 (w g1 + wT (-0.5 g1 - al g2)) - Z2 wT g1 ]
        D += -w_t * 2.0 / (k_par * vth) * (Z0 * (w_hat * g1 + wT * (-0.5 * g1 - al * g2)) - Z2 * wT * g1)
        # E: -w_q (g1 - (wT/w) al g2) - w_q (wP/(k_par vth)) [ Z0 (g1 + (wT/w)(0.5 g1 - al g2)) - Z2 (wT/w) g1 ]
        E += -w_q * (g1 - (wT / w_hat) * al * g2) - (w_q * wP / (k_par * vth)) * (
            Z0 * (g1 + (wT / w_hat) * (0.5 * g1 - al * g2)) - Z2 * (wT / w_hat) * g1
        )
        # F: w_qt * (wP/w) [ Z1 (g0 + (wT/w)(1.5 g0 - al g1)) - Z3 (wT/w) g0 ]
        F += w_qt * (wP / w_hat) * (Z1 * (g0 + (wT / w_hat) * (1.5 * g0 - al * g1)) - Z3 * (wT / w_hat) * g0)

    M = np.array([
        [A,     A - B,                         C],
        [A - B, A - B + F - alpha_i / (w_bar_i * w_bar_i), C + E],
        [C,     C + E,                         D - 2.0 / beta_i],
    ], dtype=np.complex128)
    s = np.linalg.norm(M)
    return complex(np.linalg.det(M / s))


def solve_gk_xk16(w_guess: complex, k_par: float, k_perp: float, p: PlasmaParams) -> tuple[complex, float]:
    """Solve Xu & Kunz (2016) Eq. (103) using Muller's method (avoids trivial w=0 root)."""
    def f_c(w: complex) -> complex:
        if abs(w) < 1e-12:
            return 1e6 + 0j
        return gk_det_xk16(w, k_par, k_perp, p)
    w0 = complex(w_guess)
    dw = max(abs(w0) * 1e-2, 1e-9)
    pts = [w0 - dw, w0, w0 + 1j * dw]
    vals = [f_c(w) for w in pts]
    best_w, best_r = w0, abs(vals[1])
    for _ in range(50):
        z0, z1, z2 = pts
        f0, f1, f2 = vals
        h0, h1 = z1 - z0, z2 - z1
        if abs(h0) < 1e-15 or abs(h1) < 1e-15:
            break
        d0, d1 = (f1 - f0) / h0, (f2 - f1) / h1
        a = (d1 - d0) / (h1 + h0)
        b = a * h1 + d1
        c = f2
        disc = np.sqrt(b * b - 4.0 * a * c)
        den = b + disc if abs(b + disc) >= abs(b - disc) else b - disc
        if abs(den) < 1e-30:
            break
        step = -2.0 * c / den
        max_step = max(0.8 * abs(z2), 1e-6)
        if abs(step) > max_step:
            step = step * (max_step / abs(step))
        z3 = z2 + step
        if abs(z3) < 1e-12:
            break
        f3 = f_c(z3)
        r3 = abs(f3)
        if r3 < best_r:
            best_w, best_r = z3, r3
        pts, vals = [z1, z2, z3], [f1, f2, f3]
        if r3 < 1e-12 and abs(step) < 1e-12 * max(abs(z3), 1e-12):
            break
    return best_w, best_r


# ---------------------------------------------------------------------------
# 8. Eigenmode polarization & quasilinear wave-particle power / energy partition
# ---------------------------------------------------------------------------

def eigenmode_diagnostics(
    w_hat: complex,
    k_par: float,
    k_perp: float,
    psi: float,
    p: PlasmaParams,
) -> dict[str, float]:
    """
    Compute linear eigenmode polarization and exact anti-Hermitian energy-transfer
    partition across (e_max, e_q, ion, buoy) for unit |dB|/B_0 = 1.

    Note: from D_tilde E = 0, D_tilde = (k^2 I - k k) + buoy + e_max + e_q + ion.
    Since D_tilde_s = -i (4 pi w / c^2) (rho_e^2) sigma_s,
    the time-averaged work done BY species s ON the wave (energy source > 0 for instability!)
    is proportional to -Re(E^* . sigma_s . E) = -Im(E^* . D_tilde_s . E) / (2 * Re(w)) [for |gamma|<<|w|],
    and EXACTLY for arbitrary complex w:
      take E^* . D_tilde . E = 0!
      Im(E^* . D_tilde . E) = 0  (exact dispersion identity!).
    Let's record both Im(E^* D_s E) (signed fractional growth-rate contribution!)
    and |dB_par|/|dB|, right-hand helicity P_RH, and |E_par|/|E|.
    """
    comps = dispersion_components(w_hat, k_par, k_perp, psi, p)
    D = comps["total"]
    _, _, vh = np.linalg.svd(D)
    E = vh[-1].conj()
    E /= np.linalg.norm(E)

    k_vec = np.array([k_par, k_perp * np.cos(psi), k_perp * np.sin(psi)], dtype=np.float64)
    # B_tilde = (c/w) k x E (normalized relative to |B_tilde|)
    B_vec = np.cross(k_vec, E) / w_hat
    B_norm = np.linalg.norm(B_vec)
    B_hat = B_vec / B_norm if B_norm > 0 else np.zeros(3, dtype=np.complex128)

    # Helicity / circular polarization in the (y, z) plane perpendicular to B_0:
    # For k_par > 0, w > 0, e^{-i w t} right-hand (electron-cyclotron sense) basis vector is
    # e_R = (e_y + i e_z)/sqrt(2), so the amplitude is E_R = e_R^* . E = (E_y - i E_z)/sqrt(2),
    # and left-hand is e_L = (e_y - i e_z)/sqrt(2), amplitude E_L = e_L^* . E = (E_y + i E_z)/sqrt(2).
    # (Check: Re[(e_y + i e_z) e^{-i w t}] = e_y cos(wt) + e_z sin(wt), same sense as electrons!)
    E_R = (E[1] - 1j * E[2]) / np.sqrt(2.0)
    E_L = (E[1] + 1j * E[2]) / np.sqrt(2.0)
    e_perp2 = abs(E_R) ** 2 + abs(E_L) ** 2
    P_RH_E = float((abs(E_R) ** 2 - abs(E_L) ** 2) / e_perp2) if e_perp2 > 0 else 0.0

    B_R = (B_hat[1] - 1j * B_hat[2]) / np.sqrt(2.0)
    B_L = (B_hat[1] + 1j * B_hat[2]) / np.sqrt(2.0)
    b_perp2 = abs(B_R) ** 2 + abs(B_L) ** 2
    P_RH_B = float((abs(B_R) ** 2 - abs(B_L) ** 2) / b_perp2) if b_perp2 > 0 else 0.0

    # For weak growth, exact modal power balance: Im(E^* . D . E) = 0
    # More specifically, for real-w growth gamma = -Im(E^* D E) / (d/dw Re(E^* D E)):
    # Since D_em is Hermitian, Im(E^* D_em E) = 0 identically;
    # D_buoy is Hermitian, Im(E^* D_buoy E) = 0 identically.
    # For arbitrary complex w, compute exact power exchange normalized by |E|^2
    # AND normalize by d(Re E^* D E)/dw (finite difference on Re(w) for sign-correct gamma_s)!
    im_emax = float(np.vdot(E, comps["e_max"] @ E).imag)
    im_eq = float(np.vdot(E, comps["e_q"] @ E).imag)
    im_ion = float(np.vdot(E, comps["ion"] @ E).imag)

    # Also compute exact energy-budget derivative:
    # Multiply D by 1/w -> (-i 4pi/c^2) rho_e^2 sigma_s, so Re(E^* sigma_s E) ~ -Im(E^* (D_s/w) E)
    # Positive -Im(E^* (D_s/w) E) means species s GIVES energy to the wave (destabilizing)!
    w = w_hat
    pow_emax = float(-(np.vdot(E, (comps["e_max"] / w) @ E)).imag)
    pow_eq = float(-(np.vdot(E, (comps["e_q"] / w) @ E)).imag)
    pow_ion = float(-(np.vdot(E, (comps["ion"] / w) @ E)).imag)
    pow_em = float(-(np.vdot(E, (comps["em"] / w) @ E)).imag)
    pow_buoy = float(-(np.vdot(E, (comps["buoy"] / w) @ E)).imag)
    # Note: pow_em = (|k x E|^2) * gamma / |w|^2 > 0 (magnetic energy growth rate!)
    # Check exact balance: pow_em + pow_buoy + pow_emax + pow_eq + pow_ion = 0!
    # So species energy input = -pow_s -> wave+buoyancy receives pow_em + pow_buoy!
    sgn_wr = 1.0 if w_hat.real >= 0.0 else -1.0
    P_RH_E_phys = float(sgn_wr * P_RH_E)
    P_RH_B_phys = float(sgn_wr * P_RH_B)
    vph_par = float(w_hat.real / k_par) if abs(k_par) > 0.0 else float("nan")

    denom = pow_em + abs(pow_buoy) + 1e-30
    return {
        "E_par_frac": float(abs(E[0])),
        "B_par_frac": float(abs(B_hat[0])),
        "B_perp_frac": float(np.sqrt(b_perp2)),
        "P_RH_E": P_RH_E,
        "P_RH_B": P_RH_B,
        "P_RH_E_phys": P_RH_E_phys,
        "P_RH_B_phys": P_RH_B_phys,
        "vph_par": vph_par,
        "pow_emax": pow_emax,
        "pow_eq": pow_eq,
        "pow_ion": pow_ion,
        "pow_em": pow_em,
        "pow_buoy": pow_buoy,
        "drive_emax_over_em": float(pow_emax / denom),
        "drive_eq_over_em": float(pow_eq / denom),
        "drive_ion_over_em": float(pow_ion / denom),
        "im_emax": im_emax,
        "im_eq": im_eq,
        "im_ion": im_ion,
        "balance_res": float(abs(pow_em + pow_buoy + pow_emax + pow_eq + pow_ion)),
        "E_to_B_ratio": float(1.0 / B_norm) if B_norm > 0 else np.inf,
    }


# ---------------------------------------------------------------------------
# 9. Exact quasilinear parallel electron heat-flux change rate d q_par / dt
# ---------------------------------------------------------------------------

def ql_heat_flux_rate(
    w_hat: complex,
    k_par: float,
    k_perp: float,
    psi: float,
    p: PlasmaParams,
    b_amp: float = 1.0,
) -> dict[str, float]:
    """
    Compute the exact quasilinear rate of change of the parallel electron heat flux
      d(q_par / q_fs) / d(t * omega_ce)  per |dB / B_0|^2 = b_amp^2
    and the parallel/perpendicular energy heating rates d(T_par/T_e)/dt, d(T_perp/T_e)/dt
    using direct 2D velocity-space integration of the exact perturbed distribution
    delta f_e (Eq. 39 extended with dF/dv_x)!

    Specifically, for a single plane wave with frequency w = w_r + i gamma (gamma > 0):
      d<f_e>/dt = -(q_e/m_e) * (1/2) Re[ (dE^* + v x dB^*/c) . d(delta f_e)/dv ]
    Integrating by parts in v gives:
      d(n_e <phi(v)>)/dt = +(q_e/m_e) * (1/2) Re[ int d^3v (dE^* + v x dB^*/c) . grad_v(phi) * delta f_e ]
    For phi(v) = 0.5 v^2 v_par (so q_par / q_fs = <v^2 v_par> since q_fs = n T v_th = 0.5 m n v_th^3):
      grad_v(0.5 v^2 v_par) = (0.5 v^2 + v_par^2) e_x + v_par v_perp e_perp!
    (Note: the exact magnetic-force term (v x dB^*) . v = 0, so ONLY v_par v_perp and v_par^2
    survive in (v x dB^*) . grad_v phi = v_par (v x dB^*)_x = v_par (v_y dB_z^* - v_z dB_y^*)!)
    Wait: normalize carefully:
      q_fs = n_e T_e v_the = 0.5 m_e n_e v_the^3
      q_par = int d^3v (0.5 m_e v^2 v_par) f_e => q_par / q_fs = < x^2 x_par >!
      So grad_x(x^2 x_par) = (x^2 + 2 x_par^2) e_x + 2 x_par x_y e_y + 2 x_par x_z e_z!
      And (q_e / m_e) (dE^* + v x dB^*/c) in dimensionless units (dB/B_0 = b_amp):
        dE_norm = (w / k_vec_scale) such that dB = (c/w) k x dE has |dB| = b_amp * B_0!
        Since omega_ce = e B_0 / (m_e c) and q_e = -e:
        (q_e / m_e) (dE / v_the) / omega_ce = -(dE / (v_the B_0 / c)) = -dE_dim!
        With dB_dim = dB / B_0 = (k_hat x dE_dim) / w_hat!
      Let's double check! For a parallel whistler, E_y / B_z = -w / (k_par c), so
      dE_dim = (w_hat / k_par) dB_dim! At w_hat = k_par^2 / beta_e, |dE_dim| ~ (k_par/beta_e) |dB_dim|!
      Exact factor verified by checking particle energy conservation:
        d<x^2>/dt = -2 * (1/2) Re[ dE_dim^* . <x delta f_e> ] = +2 * pow_e_work!
      We will verify that exact energy-conservation identity in our test suite!
    """
    comps = dispersion_components(w_hat, k_par, k_perp, psi, p)
    D = comps["total"]
    _, _, vh = np.linalg.svd(D)
    E = vh[-1].conj()
    E /= np.linalg.norm(E)
    k_vec = np.array([k_par, k_perp * np.cos(psi), k_perp * np.sin(psi)], dtype=np.float64)
    B = np.cross(k_vec, E) / w_hat
    scale = b_amp / np.linalg.norm(B)
    E = E * scale
    B = B * scale

    k_y = k_perp * np.cos(psi)
    alpha = 0.5 * k_perp * k_perp
    inv_LT = 1.0 / p.L_T if (p.include_strat and np.isfinite(p.L_T)) else 0.0
    inv_H = 1.0 / p.H if (p.include_strat and np.isfinite(p.L_T)) else 0.0
    w_Te = -0.5 * k_y * inv_LT
    w_Pe = -0.5 * k_y * inv_H
    v_de = -0.5 * inv_H
    eps_q = p.eps_q if p.q_model == "krook" else 0.0
    if p.q_model == "core_strahl":
        raise NotImplementedError("ql_heat_flux_rate currently implemented for 'none'/'krook'")

    # Exact velocity-space quadrature via (x_par, u = x_perp) — wait:
    # For each (n, u), the x_par integral is a pure rational function of x_par times e^{-x_par^2},
    # i.e. exact Z_p(zeta_n) — zero resonant-pole discretization error!
    # We only need Gauss-Laguerre quadrature in t = u^2 (N_u = 48 gives machine precision!).
    from numpy.polynomial.laguerre import laggauss
    from scipy.special import jv, jvp

    N_u = 48
    t_nodes, t_weights = laggauss(N_u)  # int_0^inf f(t) e^{-t} dt = sum w_i f(t_i)
    u_nodes = np.sqrt(t_nodes)
    arg_nodes = k_perp * u_nodes  # s_q = -1 -> arg = -arg_nodes

    cp = np.cos(psi)
    sp = np.sin(psi)

    # First-order field operator F_acc(x) = -(E^* + x x B^*).
    # For a single test function phi(x):
    #   G(x) = -(E^* + x x B^*) . grad_x(phi)
    # We compute moments for:
    #   1) phi_q = x^2 x_par   (q_par / q_fs)
    #   2) phi_Kpar = x_par^2  (T_par / T_e = 2 <x_par^2>)
    #   3) phi_Kperp = x_perp^2 (T_perp / T_e = <x_perp^2>)
    #   4) phi_ux = x_par      (u_par / v_the)
    # Notice: for each phi, we need the gyrophase average of G(x) * e^{i (m-n)(theta-psi) - i arg sin(theta-psi)}
    # Using Jacobi-Anger: G(x) e^{i a sin(theta-psi)} = sum_m e^{i m (theta-psi)} g_m(x_par, u),
    # and the gyrophase integral projects onto m = n, giving g_n(x_par, u) * u_n^*(x_par, u) . E !
    #
    # Note: the non-resonant term in delta f_e is:
    #   delta f_nr = (i/w) * (dF/dZ_e) * (c/B) E_y - (i/w) * (q_e/m_e) (dF/dv_x) E_x
    # For q_par, dF/dZ_e of F_M is even in x_par while u_n(q) has E_y^* * (x^2 + 2 x_par^2)...
    # Let's include the exact non-resonant term too!
    # Wait: in dimensionless units:
    #   delta f_e / f_M = (i/w) [ -0.5 * inv_LT * (x^2 - 2.5) * E_y + (-D_z h_K) * 0.5 * inv_LT * E_y
    #                             + eps_q * (x^2 - 2.5) * E_x ]
    #                   + (2i / w) * sum_n (u_n^* . E) / (w + k_y v_de - k_par x_par + n) * C_tot(x_par, u^2)
    # WAIT: check factor of 2 in delta f_e!
    # Eq. (39): (q_e/T_e) int d tau e^{-i phi} (-T_e dF/dE + ...) v' . dE
    # Dimensionless: q_e v_the dE / T_e = (q_e v_the B_0 / c) / (0.5 m_e v_the^2) * dE_dim
    #            = -2 omega_ce * dE_dim!
    # And int d tau e^{i(w + k_y v_de - k_par v_par - n Om) tau} = i / (w + k_y v_de - k_par v_par - n Om)!
    # So delta f_e / f_M = (i/w) * [...] - (2i) * sum_n (u_n^* . E_dim) / (w + k_y v_de - k_par x_par + n) * C_tot !
    # Check sign against conductivity! sigma = q_e int v delta f_e.
    # For uniform Maxwellian (C_tot = 1, k_par x_par = 0):
    #   delta f_e = -2i (x_par E_x) / w * f_M
    #   j_x = (-e) n v_the (-2i E_x / w) (1/2) = +i e n v_the / w * E_x -> check E_dim = E / (v_th B/c):
    #   j_x = +i (e^2 n / m_e omega) E_x = +i (omega_pe^2 / (4 pi omega)) E_x !! EXACT SIGN & FACTOR!
    # Check non-resonant term sign:
    #   Eq. (39): (i/w) (c/B) E_y (dF_M/dZ_e) = (i/w) (v_the E_y_dim) (d ln T_e/dz) (x^2 - 2.5) F_M
    #           = (i/w) (-inv_LT) (x^2 - 2.5) E_y_dim F_M!
    #   (Check my factor of 0.5 above — caught it!! There is NO 0.5! Because c/B * E_y = v_the E_y_dim,
    #    and dF/dZ_e = -inv_LT (x^2 - 2.5) F_M! Verified!)
    #   And -(i/w) (q_e/m_e) (dF/dv_x) E_x = +(i/w) (omega_ce v_the E_x_dim) (1/v_the) eps_q (x^2 - 2.5) F_M
    #                                      = +(i/w) eps_q (x^2 - 2.5) E_x_dim F_M! (No 0.5!)

    # Compute exact G_x, G_y, G_z for phi_q, phi_Kpar, phi_Kperp, phi_ux using
    # the exact velocity-space gyrophase projection (n-th harmonic of g e^{i a sin(theta-psi)})!
    # Wait: writing x = x_par e_x - v_de e_y + u (cos theta e_y + sin theta e_z):
    #   F_acc = -(E^* + x x B^*)
    #   Recall (x x B^*)_x = x_y B_z^* - x_z B_y^*
    #          (x x B^*)_y = x_z B_x^* - x_par B_z^*
    #          (x x B^*)_z = x_par B_y^* - x_y B_x^*
    #   For ANY phi = phi(x_par, x_y, x_z), note:
    #     grad(phi_ux)    = (1, 0, 0)
    #     grad(phi_Kpar)  = (2 x_par, 0, 0)
    #     grad(phi_Kperp) = (0, 2 x_y, 2 x_z)
    #     grad(phi_q)     = (3 x_par^2 + x_perp^2, 2 x_par x_y, 2 x_par x_z)
    #   Wait: in phi_Kperp and phi_q, x_y E_y^* + x_z E_z^* = (x - x_par e_x) . E_perp^*,
    #   and (x x B^*) . x_perp = x_par (B_y^* x_z - B_z^* x_y) = -x_par (x x B^*)_x!
    #   So for phi_q:
    #     G_q = -(3 x_par^2 + x_perp^2)(E_x^* + (x x B^*)_x) - 2 x_par [ x_perp . E_perp^* - x_par (x x B^*)_x ]
    #         = -(3 x_par^2 + x_perp^2) E_x^* - (x_par^2 + x_perp^2)(x x B^*)_x - 2 x_par (x_perp . E_perp^*)!
    #   WAIT: double check that!
    #     (x x B^*) . (x^2 e_x + 2 x_par x) = x^2 (x x B^*)_x + 0 = x^2 (x x B^*)_x!
    #     EXACT!! (Because (x x B^*) . x = 0 identically!)
    #   And for phi_Kperp = x_perp^2 = x^2 - x_par^2:
    #     grad = (0, 2 x_y, 2 x_z) = 2 x - 2 x_par e_x
    #     G_Kperp = -2 (x_perp . E_perp^*) + 2 x_par (x x B^*)_x!
    #   Check sum G_Kpar + G_Kperp = -2 x_par E_x^* - 2 x_par (x x B^*)_x - 2 x_perp.E_perp^* + 2 x_par (x x B^*)_x
    #                              = -2 (x . E^*)! EXACT (d/dt(x^2) = -2 x . E^*)!
    #
    # Now notice every G is linear in (1, x_y, x_z)!
    # Write E_perp^* = (E_y^*, E_z^*) and (x x B^*)_x = B_z^* x_y - B_y^* x_z!
    # So for phi_Kpar, phi_Kperp, phi_q, phi_ux:
    #   We just need the n-th harmonic of (1, x_y, x_z) * e^{i a sin(theta-psi)}!
    #   Wait: THAT IS LITERALLY u_n(x_par, u) WITH x_par -> 1 for the 1 term!
    #     H_1(n) = J_n(a)
    #     H_y(n) = -v_de J_n(a) - u (cp * n J_n(a)/a + i sp J'_n(a))   [since s_q = -1, a = arg_nodes > 0]
    #     H_z(n) = -u (sp * n J_n(a)/a - i cp J'_n(a))
    #   Check: we need the gyrophase integral of G_phi(theta) * e^{-i n(theta-psi) + i a sin(theta-psi)}!
    #   Notice the sign of the phase factor!
    #   In delta f_e: sum_{m,n} e^{i(m-n)(theta-psi)} J_m(a) (u_n^* . E) = e^{i a sin(theta-psi)} sum_n e^{-i n(theta-psi)} (u_n^* . E)!
    #   So we integrate over theta:
    #     (1/2pi) int dtheta [ G_phi^*(theta) ] * e^{i a sin(theta-psi)} e^{-i n(theta-psi)} = [ (1/2pi) int dtheta G_phi(theta) e^{-i a sin + i n(theta-psi)} ]^*
    #   Wait: be careful with complex conjugation! Don't conjugate G_phi — take Re[ int dtheta G_phi(theta) * e^{i a sin(theta-psi)} e^{-i n(theta-psi)} * (u_n^* . E) ]!
    #   Because G_phi is linear in (1, x_y, x_z) with COMPLEX coefficients (E^*, B^*), we just compute:
    #     K_1(n) = (1/2pi) int dtheta e^{i a sin(theta-psi) - i n(theta-psi)} = J_n(a)
    #     K_y(n) = (1/2pi) int dtheta x_y e^{i a sin(theta-psi) - i n(theta-psi)} = H_y(n)
    #     K_z(n) = (1/2pi) int dtheta x_z e^{i a sin(theta-psi) - i n(theta-psi)} = H_z(n)
    #   Check K_y(n) with s_q = -1: remember a_e = -k_perp u < 0, and e^{i a_e sin(theta-psi)} = sum_n e^{i n(theta-psi)} J_n(a_e),
    #   so (1/2pi) int dtheta e^{i a_e sin - i n(theta-psi)} = J_n(a_e) = (-1)^n J_n(arg)!
    #   And in u_n^* . E, u_n^* ALSO carries (-1)^n, so (-1)^{2n} = +1! Using arg = +k_perp u and s_q = -1:
    #     e^{-i arg sin(theta-psi)} = sum_n e^{-i n(theta-psi)} J_n(arg)  -> flip sign!
    #   Let's check directly using Eq. (123):
    #     e^{i a_e sin(phi)} = e^{-i arg sin(phi)} = sum_m e^{i m phi} J_m(-arg) = sum_m (-1)^m J_m(arg) e^{i m phi}
    #     x_y e^{i a_e sin(phi)} = sum_m (-1)^m [-v_de J_m(arg) - u (cp m J_m/arg + i sp J'_m)] e^{i m phi}
    #     x_z e^{i a_e sin(phi)} = sum_m (-1)^m [-u (sp m J_m/arg - i cp J'_m)] e^{i m phi}
    #   Multiply by e^{-i n phi} and average over phi -> picks out m = n!
    #   And cancel (-1)^n against u_n^*! (So both K and u_n drop (-1)^n!)
    #   WAIT: check K_y, K_z against u_n: YES, K_1 = J_n(arg), K_y = u_{n,y}(x=1), K_z = u_{n,z}(x=1)!
    #   And check energy conservation:
    #     d<x^2>/dt = 0.5 Re[ int (-2 x . E^*) delta f_e ] = -Re[ int E^* . (x delta f_e) ]
    #               = -Re[ E^* . (j_e / (-e n v_the)) ] = +Re[ E^* . j_e ] / (e n v_the)!
    #   (Check! For dE/dt_particles = +j_e . E, with q_e = -e, E_dim = E/(v_th B/c),
    #    d<0.5 m v^2>/dt = (1/n) j_e . E = (m v_th^2 / 2) d<x^2>/dt ->
    #    d<x^2>/dt = 2/(n m v_th^2) j_e . E! Match our pow_emax + pow_eq sign!)
    #
    #   Check exact formula with factor 0.5 for time-averaged product of Re(A e^{-iwt}) Re(B e^{-iwt}):
    #     <Re(A) Re(B)> = 0.5 Re(A^* B) * exp(2 gamma t)!
    #   Wait: here E_dim has amplitude |dB/B_0| = b_amp (i.e. dB_real = b_amp B_0 cos(k.r - w_r t)),
    #   so 0.5 Re[ G . delta f_e ] evaluates the time-averaged rate for a real wave of amplitude b_amp!
    #   Let's integrate analytically over x_par using Z_p(zeta_n) for each u_i node!

    # Note: for a Maxwellian + Krook perturbation, C_tot(x_par, t) = 1 + C_q(x_par, t),
    # where w_hat * C_tot(x_par, t) = poly_tot(x_par, t).
    # We build the coefficients of x_par^p (p=0..5) for fixed t_nodes!
    # Wait: include the exact non-resonant term too!
    # Non-resonant contribution:
    #   delta f_nr / f_M = (i/w) [ -inv_LT (x^2 - 2.5) E_y - inv_LT * (-D_z h_K) E_y + eps_q (x^2 - 2.5) E_x ]
    # Notice: for delta f_nr there is NO e^{i a sin} phase shift (it's local in theta!),
    # so it just averages G_phi(theta) over theta directly:
    #   <1> = 1, <x_y> = -v_de, <x_z> = 0, <x_y^2> = v_de^2 + 0.5 u^2, <x_z^2> = 0.5 u^2, <x_y x_z> = 0.
    # For each phi, G_phi = a0 + a1*x_par + a2*x_par^2 + a3*x_par^3 (with coeffs depending on t = u^2 and theta).
    def eval_xpar_moments(coeff_list_1: list[complex], zeta: complex, sgn_kp: float, p_max: int):
        if sgn_kp > 0:
            Zp = Z_all(zeta, p_max=p_max)
        else:
            Zn = Z_all(-zeta, p_max=p_max)
            Zp = [((-1) ** (pp + 1)) * Zn[pp] for pp in range(p_max + 1)]
        return Zp

    sgn_kp = 1.0 if k_par > 0 else -1.0
    m_poly = _maxwell_poly(w_hat, w_Te)
    q_poly = _krook_q_poly(w_hat, k_par, w_Te, w_Pe, eps_q, p.include_q_grad, p.dln_epsq_ratio) if eps_q != 0.0 else []
    tot_poly = m_poly + q_poly
    p_max_tot = max(pp for pp, _, _ in tot_poly) + 4  # extra x_par^4 from G_q * u_x

    # Accumulate integrals (before 0.5 * Re[...])
    I_ux = 0j
    I_Kpar = 0j
    I_Kperp = 0j
    I_q = 0j
    I_q_max = 0j   # contribution from Maxwellian part of C_tot
    I_q_hf = 0j    # contribution from heat-flux part of C_tot
    I_q_Ex = 0j    # split q_par rate into E_x*, E_perp*, and B* terms!
    I_q_Ep = 0j
    I_q_B = 0j

    # --- Resonant (orbit-integral) part ---
    # Factor multiplying (u_n^* . E) * C_tot(x_par, t) / (x_par - zeta_n):
    #   -2i / (-k_par) = +2i / k_par  (wait: check! delta f = -2i * sum (u_n^*.E) / (w + k_y v_de - k_par x_par + n) * C_tot
    #   and w + k_y v_de - k_par x_par + n = -k_par (x_par - zeta_n), so -2i / (-k_par) = +2i / k_par!
    #   And we folded w_hat into tot_poly, so divide by w_hat!)
    res_prefac = (2j / k_par) / w_hat

    for n in range(-p.N_e, p.N_e + 1):
        zeta = (w_hat + k_y * v_de + n) / k_par
        Zp = eval_xpar_moments([], zeta, sgn_kp, p_max_tot)
        # Precompute polynomial integrals J[p_extra] = sum_{(p,m,c)} c * t^m * Z_{p+p_extra}(zeta)
        # Wait: vectorized over t_nodes!
        def make_J(poly_list):
            J = np.zeros((5, N_u), dtype=np.complex128)
            for pp, mm, cc in poly_list:
                tm = t_nodes ** mm
                for pe in range(5):
                    J[pe] += cc * tm * Zp[pp + pe]
            return J

        J_tot = make_J(tot_poly)
        J_max = make_J(m_poly)
        J_hf = make_J(q_poly) if q_poly else np.zeros_like(J_tot)

        # Bessel values at arg_nodes (s_q = -1 -> J_n(arg), J'_n(arg))
        Jn = jv(n, arg_nodes)
        Jp = jvp(n, arg_nodes)
        # Safe exact arg -> 0 limits (scipy jvp(-1, 0) needs care)
        small = arg_nodes < 1e-12
        if np.any(small):
            Jp = np.where(small, (0.5 if n == 1 else (-0.5 if n == -1 else 0.0)), Jp)
        nJn_a = np.where(~small, n * Jn / np.where(~small, arg_nodes, 1.0),
                         0.5 if abs(n) == 1 else 0.0)

        # u_n(x_par=0, u) and x_par coefficient (J_n e_x):
        ux_c = Jn
        uy_0 = -v_de * Jn - u_nodes * (cp * nJn_a + 1j * sp * Jp)
        uz_0 = -u_nodes * (sp * nJn_a - 1j * cp * Jp)

        # u_n^* . E = x_par * (ux_c * E[0]) + (uy_0^* * E[1] + uz_0^* * E[2])
        U0 = np.conj(uy_0) * E[1] + np.conj(uz_0) * E[2]
        U1 = ux_c * E[0]

        # Gyrophase-projected G factors:
        #   K1 = Jn, Ky = uy_0, Kz = uz_0
        K1 = Jn
        Ky = uy_0
        Kz = uz_0
        # (x x B^*)_x projected = B[2]^* Ky - B[1]^* Kz
        vxB_x = np.conj(B[2]) * Ky - np.conj(B[1]) * Kz
        # x_perp . E_perp^* projected = E[1]^* Ky + E[2]^* Kz
        xp_Ep = np.conj(E[1]) * Ky + np.conj(E[2]) * Kz
        # Note: x_perp^2 = t + v_de^2 - 2 v_de u cos(theta), so project x_perp^2 onto harmonic n:
        #   actually x_perp = -v_de e_y + u (cos theta e_y + sin theta e_z),
        #   x_perp^2 = v_de^2 + t - 2 v_de u cos(theta) = (v_de^2 + t) K1 - 2 v_de * (Ky + v_de K1)
        #   = (t - v_de^2) K1 - 2 v_de Ky! (Exact!)
        # Wait: check! In G_q, x_perp^2 multiplies E_x^* and (x x B^*)_x, where for v_de = 0
        # x_perp^2 = t is theta-independent! Keeping v_de ~ 0.01 exact via 2-pt shift or dropping O(v_de^2):
        # Even easier: (u_nodes^2) is theta-independent, and -2 v_de u cos(theta) shifts n -> n +- 1;
        # we use exact x_perp^2 = t + v_de^2 (exact to O(v_de)) plus -2 v_de (Ky + v_de K1) on E_x^*!
        xp2_K1 = t_nodes * K1

        # Helper to integrate sum_r G_r * (U0 * J[r] + U1 * J[r+1]) over t with weight t_weights:
        def dot_J(G_coeffs, J_arr):
            # G_coeffs: list of (power_of_xpar, array over u)
            acc = np.zeros(N_u, dtype=np.complex128)
            for r, g_arr in G_coeffs:
                acc += g_arr * (U0 * J_arr[r] + U1 * J_arr[r + 1])
            return res_prefac * complex(np.dot(t_weights, acc))

        Ex_c = np.conj(E[0])
        I_ux += dot_J([(0, -Ex_c * K1 - vxB_x)], J_tot)
        I_Kpar += dot_J([(1, -2.0 * Ex_c * K1 - 2.0 * vxB_x)], J_tot)
        I_Kperp += dot_J([(0, -2.0 * xp_Ep), (1, 2.0 * vxB_x)], J_tot)

        G_q_Ex = [(0, -xp2_K1 * Ex_c), (2, -3.0 * Ex_c * K1)]
        G_q_Ep = [(1, -2.0 * xp_Ep)]
        G_q_B = [(0, -t_nodes * vxB_x), (2, -vxB_x)]
        G_q_all = G_q_Ex + G_q_Ep + G_q_B

        I_q += dot_J(G_q_all, J_tot)
        I_q_max += dot_J(G_q_all, J_max)
        I_q_hf += dot_J(G_q_all, J_hf)
        I_q_Ex += dot_J(G_q_Ex, J_tot)
        I_q_Ep += dot_J(G_q_Ep, J_tot)
        I_q_B += dot_J(G_q_B, J_tot)

    # --- Non-resonant part (local in theta, exact Gauss-Laguerre in t, exact Gaussian in x_par) ---
    # delta f_nr / f_M = (i/w) [ -inv_LT * (x^2 - 2.5) * E_y + (w_Te/w_Te)*(-inv_LT)*eps_q*x_par*(...) * E_y
    #                            + eps_q * (x^2 - 2.5) * E_x ]
    # Notice: Gauss-Hermite moments <x_par^{2k}> = [1, 0.5, 0.75, 1.875] for k=0,1,2,3.
    # For G_q = -(3 x_par^2 + t) E_x^* - (x_par^2 + t)(B_z^* x_y - B_y^* x_z) - 2 x_par (E_y^* x_y + E_z^* x_z):
    # Integrate over theta (with v_de): <1>=1, <x_y>=-v_de, <x_z>=0.
    # And <t^k> = k! (1, 1, 2, 6).
    if inv_LT != 0.0 or eps_q != 0.0:
        Ex_c = np.conj(E[0])
        Ey_c = np.conj(E[1])
        Bz_c = np.conj(B[2])
        # Build non-resonant contribution to G_q, G_Kpar, G_Kperp, G_ux:
        # Part A (even in x_par): c_even * (x_par^2 + t - 2.5)
        c_even = (1j / w_hat) * (-inv_LT * E[1] + eps_q * E[0])
        # < (x_par^2 + t - 2.5) * (3 x_par^2 + t) >:
        #   <x_par^4> = 3/4, <x_par^2> = 1/2, <t^2> = 2, <t> = 1
        #   = 3(3/4) + (1 + 3)(1/2)(1) + 2 - 2.5*(3/2 + 1) = 2.25 + 2 + 2 - 6.25 = 0.0! (Check!)
        #   And <(x_par^2 + t - 2.5) * (x_par^2 + t)> = 3/4 + 2*(1/2) + 2 - 2.5*(3/2) = 3.75 - 3.75 = 0.0!
        # Wait: verify! <x^2> = 3/2, <x^4> = 15/4, <(x^2 - 5/2) x^2> = 15/4 - 15/4 = 0!
        # And <(x^2 - 5/2) * 1> = 3/2 - 5/2 = -1!
        # And for I_Kpar: <(x^2-2.5)*(2 x_par)> = 0 (odd). For I_Kperp: odd/v_de=0.
        # For I_ux: <(x^2-2.5)*1> = -1 => c_even * (-1) * (-Ex_c + v_de * Bz_c)!
        I_ux += c_even * (-1.0) * (-Ex_c + v_de * Bz_c)
        # For I_Kperp: G_Kperp has constant part +2*v_de*Ey_c, and <(x^2-2.5)*1> = -1.
        # Matches D_nr[1,0] = +0.5*beta_e*eps_q/H (from eps_q*E[0]) and D_buoy_e[1,1] (from -inv_LT*E[1]).
        I_Kperp += c_even * (-1.0) * (2.0 * v_de * Ey_c)
        # Part B (odd in x_par, from +D_z(h_K F_M) * inv_LT * E_y; c0..c4 carry the minus sign of dF_M/dZ_e):
        if inv_LT != 0.0 and eps_q != 0.0:
            eta_p = inv_H / inv_LT if inv_LT != 0 else 0.0
            r = p.dln_epsq_ratio
            c0 = (-7.5 + 2.5 * r - eta_p)
            c2 = (6.5 - r)
            c4 = -1.0
            fac_b = (1j / w_hat) * (+inv_LT * E[1]) * eps_q
            if p.include_q_grad:
                # Moments <x_par^{2a} t^b> for a+b up to 3:
                xp_m = [1.0, 0.5, 0.75, 1.875, 105.0 / 16.0]
                tp_m = [1.0, 1.0, 2.0, 6.0, 24.0]
                def avg_poly_times(a_pow, b_pow):
                    def m_ab(pa, pb):
                        return xp_m[pa // 2] * tp_m[pb]
                    res = c0 * m_ab(a_pow, b_pow)
                    res += c2 * (m_ab(a_pow + 2, b_pow) + m_ab(a_pow, b_pow + 1))
                    res += c4 * (m_ab(a_pow + 4, b_pow) + 2 * m_ab(a_pow + 2, b_pow + 1) + m_ab(a_pow, b_pow + 2))
                    return res
                m_x2 = avg_poly_times(2, 0)
            else:
                # Only the D_nr[0,1] = +0.5*beta_e*eps_q/H moment (-0.5*eta_p) enters when q_grad is ablated
                m_x2 = -0.5 * eta_p
            # I_Kpar: G_Kpar = -2 x_par (E_x^* - v_de B_z^*)
            I_Kpar += fac_b * (-2.0 * (Ex_c - v_de * Bz_c)) * m_x2
            # I_Kperp: G_Kperp = +2 v_de E_y^* - 2 x_par v_de B_z^* -> x_par term:
            I_Kperp += fac_b * (-2.0 * v_de * Bz_c) * m_x2
            # I_q: G_q_Ep = -2 x_par (-v_de E_y^*) -> odd in x_par!
            I_q_Ep += fac_b * (+2.0 * v_de * Ey_c) * m_x2
            I_q += fac_b * (+2.0 * v_de * Ey_c) * m_x2
            I_q_hf += fac_b * (+2.0 * v_de * Ey_c) * m_x2
        # Note: for Part A, G_q_Ep = -2 x_par (E_y^* (-v_de)) -> odd in x_par -> 0!
        # And for Part A, G_q_Ex and G_q_B integrate to 0 (checked above!).

    dq_dt = 0.5 * I_q.real
    dKpar_dt = 0.5 * I_Kpar.real
    dKperp_dt = 0.5 * I_Kperp.real
    dux_dt = 0.5 * I_ux.real

    # Energy-conservation check against -Im(E^* . (D_e/w) . E)!
    # Recall D_e = -i (4 pi w / c^2) rho_e^2 sigma_e => j_e . E^* = (-i D_e / (4 pi w))...
    # In units dB/B_0 = b_amp, d<x^2>/dt = (1/2) Re[ -2 E^* . (x delta f_e) ] =
    #   (1/beta_e) * ( -Im(E^* . ((D_emax + D_eq)/w) . E) )!
    # Check prefactor:
    #   D_e = -beta_e * (2 w / k_par) U_e.
    #   j_e = (-e) n v_the <x delta f_e>, and E_dim = E / (v_the B_0 / c).
    #   d<x^2>/dt = -Re[ E_dim^* . <x delta f_e> ] = -(1/(e n v_the)) Re[ -j_e . E_dim^* ]
    #   And Re[ E^* . (-i 4pi/c^2 rho_e^2 sigma_e) E ] = (4pi rho_e^2 / c^2) Im(E^* sigma E) ->
    #   -Im(E^* (D_e/w) E) = (4pi rho_e^2 / c^2) Re(E^* sigma_e E) = beta_e * Re(E_dim^* . <x delta f_e>)!
    #   (Wait: check sign! sigma_e gives dE_particle/dt = +Re(E^* j_e), so d<x^2>/dt = +2/(n m v_th^2) Re(E^* j_e)
    #    = +(1/beta_e) * (-Im(E^* (D_e/w) E))! Check: at beta_e, (-Im(D_e/w)) = +beta_e * d<x^2>/dt!)
    De_w = (comps["e_max"] + comps["e_q"]) / w_hat
    if p.include_strat and p.include_buoyancy and np.isfinite(p.L_T):
        De_w = De_w.copy()
        De_w[1, 1] += (-0.5 * p.beta_e / (p.H * p.L_T)) / w_hat
    pow_e_exact = float(-np.vdot(E, De_w @ E).imag / p.beta_e)
    dK_tot = dKpar_dt + dKperp_dt

    return {
        "dq_par_dt": float(dq_dt),
        "dq_par_dt_from_max": float(0.5 * I_q_max.real),
        "dq_par_dt_from_hf": float(0.5 * I_q_hf.real),
        "dq_par_dt_Ex": float(0.5 * I_q_Ex.real),
        "dq_par_dt_Ep": float(0.5 * I_q_Ep.real),
        "dq_par_dt_B": float(0.5 * I_q_B.real),
        "dKpar_dt": float(dKpar_dt),
        "dKperp_dt": float(dKperp_dt),
        "dKtot_dt": float(dK_tot),
        "dux_dt": float(dux_dt),
        "dKtot_from_D": float(pow_e_exact),
        "energy_cons_err": float(abs(dK_tot - pow_e_exact) / (abs(pow_e_exact) + 1e-18)),
    }
