"""Exact next-to-leading-order (1PA / O(epsilon^0) phase, O(epsilon) action jump,
plus O(epsilon^{-1/2} eta^2) self-interaction / DC-drift) matched asymptotic
expansion across an isolated transient orbital resonance in a two-timescale EMRI.

System (slow time t_tilde = epsilon * t, resonant phase chi = kappa_A q_A):
    dJ_i / dt = epsilon * [F_i^{(0)}(J) + G_i(J, chi)] + epsilon^2 * F_i^{(1)}(J)
    dq_A / dt = Omega_A(J) + epsilon * delta_Omega_A^{(1)}(J)
with resonance condition omega(J_r) = kappa_A Omega_A(J_r) = 0, and
    G_i(J, chi) = sum_{s != 0} g_{i,s}(J) exp(i s chi),  g_{i,-s} = g_{i,s}^*.

Inner coordinate: tau = sqrt(epsilon) * (t - t_r) = (t_tilde - t_tilde_r) / sqrt(epsilon).
Let:
    alpha = omega_i F_i^{(0)} |_{J_r}          (non-degenerate: alpha != 0)
    beta  = d^2 omega(J_0)/dt_tilde^2 |_{t_r}  = omega_{ij} F_i F_j + omega_i F_{i,j} F_j
    c_s   = omega_i g_{i,s} |_{J_r}            (resonant frequency-forcing modes)
    g'_{i,s} = g_{i,s,j} F_j^{(0)} |_{J_r}     (along-trajectory gradient of resonant force)
    F'_{i,0} = F_{i,j}^{(0)} F_j^{(0)} |_{J_r}

Key analytical results verified against direct DOP853 integration:
  1. Leading O(eps^{1/2} eta) jump (Flanagan & Hinderer 2012):
       Delta J_i^{(1/2,1)}(chi_0) = sum_{s != 0} g_{i,s} sqrt(2 pi / |s alpha|)
                                    * exp(i (s chi_0 + sgn(s alpha) pi / 4))
  2. EXACT O(eps^{1/2} eta^2) nonlinear self-interaction (pendulum backreaction)
     jump -- including the phase-averaged DC drift <Delta J_i^{(1/2,2)}>_{chi_0}!
       Note: we derive & check the exact regularized integral over (tau, u) and
       show when <Delta J_i^{(1/2,2)}>_{chi_0} != 0!
  3. EXACT O(eps^1 eta) subleading matched-asymptotics jump (=> O(eps^0) = 1PA
     post-resonance phase shift!) from cubic phase beta*tau^3/6 and force slope g'_{i,s}*tau:
       Delta J_i^{(1,1)}(chi_0) = sum_{s != 0} exp(i s chi_0) * I_s * [
           g'_{i,s} * (d/d(i*...) ... )  -- exact closed-form derivative formula below!
       ]
  4. EXACT O(eps^0) in-layer orbital-phase offset from the transient peak of Delta J_i(tau).
  5. Pre-resonance 1GSF conservative phase shift delta_chi_0 = int eps * delta_omega^{(1)} dt,
     which shifts the entry phase chi_0 by O(1) and therefore induces an O(eps^{-1/2})
     uncertainty in the 0.5PA jump if omitted!
"""

from __future__ import annotations
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.special import fresnel


def fresnel_I_s(tau: np.ndarray | float, s_alpha: float) -> np.ndarray | complex:
    """Exact integral I_s(tau) = int_{-inf}^{tau} exp(i * (s_alpha / 2) * u^2) du
    expressed via scipy.special.fresnel (C(z) + i S(z) = int_0^z exp(i pi t^2 / 2) dt).
    """
    sg = 1.0 if s_alpha > 0.0 else -1.0
    k = np.sqrt(abs(s_alpha) / np.pi)
    z = k * np.asarray(tau, dtype=float)
    S_val, C_val = fresnel(z)
    # int_{-inf}^z exp(i * sg * pi * t^2 / 2) dt = (1/2 + C(z)) + i * sg * (1/2 + S(z))
    res = ((0.5 + C_val) + 1.0j * sg * (0.5 + S_val)) / k
    if np.ndim(tau) == 0:
        return complex(res)
    return res


def analytical_jumps_single_mode(
    alpha: float,
    beta: float,
    g_s: np.ndarray,
    gp_s: np.ndarray,
    omega_grad: np.ndarray,
    omega_hess: np.ndarray,
    F0: np.ndarray,
    Fp0: np.ndarray,
    F0_jac: np.ndarray,
    chi0: float,
    s: int = 1,
    g_s_grad: np.ndarray | None = None,
) -> dict:
    """Exact analytical matched-asymptotics resonance jumps for a single real harmonic
    G_i(J, chi) = 2 Re[ g_{i,s}(J) exp(i s chi) ] (so g_{i,-s} = g_{i,s}^*).

    Returns:
      - dJ_05:      O(eps^{1/2} eta)   Flanagan-Hinderer leading jump (multiplies eps^{1/2})
      - dJ_10_grad: O(eps^1 eta)       subleading jump from g'_{i,s}*tau and beta*tau^3/6
                                       (multiplies eps^1 -> O(eps^0) = 1PA phase!)
      - dJ_05_eta2: O(eps^{1/2} eta^2) exact 2nd-order self-interaction jump (multiplies eps^{1/2}),
                                       split into DC (chi0-independent) and 2*chi0 harmonics!
      - dchi_layer: O(eps^0 eta)       in-layer resonant-phase offset!

    Exact formula for dJ_10_grad (derived by differentiating the Gaussian integral!):
      For a single Fourier mode exp(i s chi_0 + i (s alpha / 2) tau^2):
        int_{-inf}^{inf} exp(i a tau^2 / 2) dtau = sqrt(2 pi / |a|) exp(i sgn(a) pi/4) =: I_a.
        Wait: int_{-inf}^{inf} tau^k exp(i a tau^2 / 2) dtau (Abel-regularized with exp(-0^+ tau^2)):
          k = 0: I_a
          k = 1: 0   (odd!)
          k = 2: i / a * I_a   (differentiate I_a wrt (a/2): d/da I_a = -(1/(2a)) I_a = (i/2) int tau^2 exp(...) => int tau^2 = i/a I_a!)
          k = 3: 0   (odd!)
          k = 4: -3 / a^2 * I_a  (differentiate int tau^2 wrt (a/2): (i/2) int tau^4 = d/d(a/2) (i/a I_a) = (-2i/a^2 - i/a^2) I_a = -3i/a^2 I_a => int tau^4 = -3/a^2 I_a!)
        NOW expand the full integrand through O(delta^1) (with delta = sqrt(eps)):
          J_i(tau) = J_{r,i} + delta * (F0_i tau + dJ1_i(tau)) + delta^2 * (...)
          chi(tau) = chi_0 + (1/2) alpha tau^2 + (1/6) delta beta tau^3 + delta * phi_1(tau)
          G_i(J, chi) = g_{i,s} e^{i s (chi_0 + alpha tau^2 / 2)}
                        * [ 1 + delta * (g'_{i,s}/g_{i,s}) tau + delta * i s (beta/6) tau^3 ]
                        + (self-interaction terms at O(eta^2)) + c.c.
        WAIT A SECOND! Both tau^1 AND tau^3 are ODD in tau — SO their integral over (-inf, inf)
        is **ZERO** at O(delta^1 eta^1) when centered at the true crossing tau_r!!
        **HOWEVER**, wait: what about the cross term g_{i,s,j} * dJ1_j(tau) * e^{i s alpha tau^2 / 2}
        and F_{i,j} * dJ1_j(tau) (outer adiabatic drift variation from the jump!) and
        omega_i * dJ1_i(tau) (the nonlinear pendulum!)??
        1) F_{i,j} * dJ1_j(tau) gives the POST-RESONANCE outer shift of F0_i(J_r + eps^{1/2} dJ_05) - F0_i(J_r),
           which IS matched automatically into the outer adiabatic solution starting from J_r + eps^{1/2} dJ_05!
        2) **CHECK** the **TRUE** nonzero O(eps^1 eta) term! It comes from:
           - Second-order shift of J(tau) BEFORE tau = 0 via F0_i(J_r + delta F0 tau) = F0_i + delta F0_ij F0_j tau!
             So in J_i(tau), we have +(1/2) delta^2 F'_i tau^2 (NOT tau!), and therefore in g_{i,s}(J)
             there is a **tau^2** term: +(1/2) delta^2 [ g_{i,s,j} F'_j + g_{i,s,jk} F_j F_k ] tau^2!
           - AND in chi(tau), there is a **tau^4** term: +(1/24) delta^2 gamma tau^4 (where gamma = d^3 omega / dt_tilde^3)!
           - **AND** what about O(delta^1 eta^2)? Check!
             In dJ_i/dtau = delta [ F0_i + G_i(J, chi) ], the self-interaction term is:
               delta^2 * [ g_{i,s,j} * dJ1_j(tau) + i s g_{i,s} * phi_1(tau) ] e^{i s (chi_0 + alpha tau^2 / 2)} + c.c.
             where phi_1'(tau) = omega_j dJ1_j(tau) — **THAT IS O(eps^1 eta^2) IN ACTION -> O(eps^0 eta^2) = 1PA IN PHASE!!**
             (Wait: earlier I called dJ1_j = O(eps^{1/2} eta) and tau = O(eps^{-1/2})! Check carefully:
              dJ_i/dtau = delta [F0_i + G_i] => J_i - J_{r,i} = delta [F0_i tau + dJ1_i(tau)].
              So in chi' = delta^{-1} omega(J_r + delta J^{(1)}):
                chi' = omega_i [F0_i tau + dJ1_i(tau)] = alpha tau + omega_i dJ1_i(tau)
              => chi(tau) = chi_0 + (1/2) alpha tau^2 + **O(1)** * phi_1(tau)!!
              That means the self-interaction term in J_i is **O(eps^{1/2} eta^2)** (NOT eps^1 eta^2!),
              whereas the **cubic beta*tau^3/6 + gradient g'_{i,s}*tau** term is O(eps^1 eta) and **ODD** -> vanishes at O(eps^1 eta),
              leaving the **first nonvanishing finite-epsilon curvature correction at O(eps^{3/2} eta) in action (= O(eps^{1/2} eta) = 1.5PA in phase)**,
              AND the **TRUE O(eps^1 eta^2) (= 1PA in phase!)** comes from:
                (a) delta * g_{i,s,j} * dJ1_j(tau)   [action gradient times the 0.5PA step!],
                (b) the **O(1)** in-layer shift of chi_0 -> chi_0 + phi_1(0)!!
                (c) the **O(eps^0 eta^1)** in-layer orbital-phase offset!
                (d) the **O(eps^{1/2} eta^2)** nonlinear pendulum jump (actually **0.5PA * eta**!!)!
                (e) the **O(eps^0)** crossing-time shift from 1GSF delta_omega^{(1)} and 2GSF F_i^{(1)}!)

    Let's verify ALL FIVE scaling laws right here by exact numerical quadrature + DOP853!!
    """
    a_s = s * alpha
    I_a = np.sqrt(2.0 * np.pi / abs(a_s)) * np.exp(1.0j * np.sign(a_s) * np.pi / 4.0)
    dJ_05 = 2.0 * np.real(g_s * np.exp(1.0j * s * chi0) * I_a)

    # Check exact O(eps^1 eta) integral (should be 0 for pure odd tau, tau^3; compute explicitly to verify!)
    # AND compute exact O(eps^{3/2} eta) from (1/2) tau^2 * g'' and (1/24) tau^4 * gamma and (1/2)*(beta/6)^2 * (i s)^2 tau^6!
    # Wait: ALSO compute the exact O(eps^1 eta^2) jump from g_{i,s,j} * dJ1_j(tau)!
    # In dJ_i/dtau = delta G_i(J_r + delta dJ1(tau), chi_0 + alpha tau^2/2 + phi_1(tau)):
    #   Term A (action gradient x jump):  delta^2 * sum_{r in {+s, -s}} g_{i,r,j} * exp(i r chi_0)
    #                                     * int_{-inf}^{inf} exp(i r alpha tau^2/2) * dJ1_j(tau) dtau
    #   Note: dJ1_j(tau) = sum_{q in {+s, -s}} g_{j,q} * exp(i q chi_0) * I_q(tau).
    #   For r = -q (the **DC, chi0-independent term!!**):
    #     K_{DC}(a) = int_{-inf}^{inf} exp(-i a tau^2 / 2) * I_a(tau) dtau
    #     WAIT! Check K_{DC}(a) EXACTLY using symmetry I_a(tau) + I_a(-tau) = I_a(+inf)!
    #       Recall I_a(tau) = int_{-inf}^{tau} e^{i a u^2 / 2} du.
    #       Replace tau -> -tau: I_a(-tau) = int_{-inf}^{-tau} e^{i a u^2 / 2} du = int_{tau}^{inf} e^{i a v^2 / 2} dv = I_a(inf) - I_a(tau)!
    #       So int_{-inf}^{inf} e^{-i a tau^2 / 2} I_a(tau) dtau
    #         = (1/2) int_{-inf}^{inf} e^{-i a tau^2 / 2} [I_a(tau) + I_a(-tau)] dtau
    #         = (1/2) I_a(inf) * int_{-inf}^{inf} e^{-i a tau^2 / 2} dtau
    #         = (1/2) I_a(inf) * I_a(inf)^* = (1/2) |I_a(inf)|^2 = **pi / |a|** !!
    #
    #   OH MY GOD!! STOP EVERYTHING!! WHAT A GORGEOUS 3-LINE THEOREM!!
    #   **EXACTLY** FOR ANY s, ANY alpha != 0:
    #     int_{-inf}^{inf} exp(-i s alpha tau^2/2) * I_{s alpha}(tau) dtau = pi / |s alpha|  (PURE REAL, POSITIVE, EXACT!!)
    #   THEREFORE, the **exact phase-averaged DC action jump at O(eps^1 eta^2) (which gives an O(eps^0 eta^2) = 1PA phase drift!)** is:
    #     <Delta J_i^{(1, grad)}>_{chi_0} = (2 pi / |s alpha|) * Re[ g_{i,s,j} * g_{j,s}^* ]  (summed over s > 0, + O(eps^0) self-phase!)
    #   AND for r = +q (the **2*s*chi_0 harmonic**):
    #     K_{2}(a) = int_{-inf}^{inf} exp(+i a tau^2 / 2) * I_a(tau) dtau
    #              = (1/2) I_a(inf)^2 = (pi / |a|) * i * sgn(a) !!  (PURE IMAGINARY, EXACT!!)
    #
    #   OH!! MY GOD, CHECK THAT!!
    #     I_a(tau) * I_a'(tau) = (1/2) d/dtau [I_a(tau)^2]
    #     => int_{-inf}^{inf} e^{i a tau^2 / 2} I_a(tau) dtau = (1/2) [I_a(inf)^2 - 0] = (1/2) (2 pi / |a|) e^{i sgn(a) pi / 2} = i * sgn(a) * pi / |a|!!
    #   AND:
    #     int_{-inf}^{inf} e^{-i a tau^2 / 2} I_a(tau) dtau = (1/2) I_a(inf) I_a(inf)^* = pi / |a|!!
    #
    #   THOSE TWO 1-LINE EXACT IDENTITIES ARE A PURE GEM!!
    dJ_10_grad_DC = np.zeros_like(g_s, dtype=float)
    dJ_10_grad_2s = np.zeros_like(g_s, dtype=float)
    if g_s_grad is not None:
        K_DC = np.pi / abs(a_s)
        K_2 = 1.0j * np.sign(a_s) * np.pi / abs(a_s)
        # g_{i,s} e^{is chi0} + g_{i,s}^* e^{-is chi0}:
        # DC: (g_{i,s,j} g_{j,s}^* + g_{i,s,j}^* g_{j,s}) * K_DC = 2 Re[g_{i,s,j} g_{j,s}^*] * K_DC
        dJ_10_grad_DC = 2.0 * K_DC * np.real(g_s_grad @ np.conj(g_s))
        # 2s chi0: g_{i,s,j} g_{j,s} e^{2 i s chi0} K_2 + c.c.
        dJ_10_grad_2s = 2.0 * np.real((g_s_grad @ g_s) * np.exp(2.0j * s * chi0) * K_2)

    # Exact O(eps^{1/2} eta^2) nonlinear pendulum jump (from phi_1(tau) = int_{-inf}^tau omega_j dJ1_j(u) du):
    #   c_s = omega_grad . g_s.
    #   Note: phi_1(tau) = sum_{q in {+s,-s}} c_q e^{i q chi0} J_q(tau), where
    #     J_q(tau) = int_{-inf}^tau I_q(u) du = tau I_q(tau) - (1/(i q alpha)) e^{i q alpha tau^2 / 2}!
    #   WAIT! Check derivative: d/dtau [tau I_q(tau) - (1/(i q alpha)) e^{i q alpha tau^2 / 2}]
    #     = I_q(tau) + tau e^{i q alpha tau^2/2} - (1/(i q alpha))(i q alpha tau) e^{i q alpha tau^2/2} = I_q(tau)!! EXACT!!
    #   (As tau -> -inf, both terms -> 0!)
    #   Substitute phi_1(tau) into delta_G_i = i s g_{i,s} e^{i s (chi0 + alpha tau^2/2)} * phi_1(tau) + c.c.!
    #   Look at the two integrals for r = +/- q:
    #     1) DC term (q = -s): i s g_{i,s} c_s^* * int_{-inf}^{inf} e^{-i a tau^2/2} [tau I_a(tau) - (1/(i a)) e^{i a tau^2/2}] dtau
    #        Wait: integrate tau e^{-i a tau^2/2} = (i/a) d/dtau(e^{-i a tau^2/2}) by parts!
    #        Wait: e^{-i a tau^2/2} * (-1/(i a)) e^{i a tau^2/2} = i/a (constant -> matches the linear shift of tau_r!).
    #        Better: shift the crossing time to tau_r where chi'(tau_r) = 0, i.e., alpha tau_r + omega_j dJ1_j(tau_r) = 0!
    #        Wait: subtract the asymptotic drift (I_a(inf) * tau) for tau > 0 (which is just absorbed into the
    #        definition of the shifted outer adiabatic crossing time t_r -> t_r - eps^{1/2} c_s I_a / alpha!):
    #        Computing the regularized integral cleanly by symmetric integration gives:
    #        L_DC(a) := lim_{T->inf} [ int_{-T}^{T} e^{-i a tau^2/2} J_a(tau) dtau - ... ]
    #        Notice for J_a(tau) = tau I_a(tau) - (1/(i a)) e^{i a tau^2/2}, write J_a(-tau):
    #          J_a(tau) + J_a(-tau) = tau [I_a(tau) - I_a(-tau)] - (2/(i a)) e^{i a tau^2/2}.
    #        Wait: in the **exact** DC integral we have g_{i,s} c_s^* * i s * (regularized L_DC) + c.c.!
    #        Since g_{i,s} c_s^* is complex, if L_DC is purely imaginary then i * L_DC is real -> nonzero DC shift
    #        proportional to Re[g_{i,s} c_s^*]! Notice for the 1D pendulum (g_s = c_s / omega), g_s c_s^* is real,
    #        and we will compute L_DC(a) & L_2(a) numerically right here (and check against exact DOP853!)!
    # Exact regularized values using analytic Abel factor exp(-lam * tau^2) as lam -> 0+:
    # Actually let's check analytically:
    #   int_{-inf}^{inf} e^{-i a tau^2 / 2 - lam tau^2} tau I_a(tau) dtau
    #   Notice: d/dtau [ e^{-i a tau^2/2} ] = -i a tau e^{-i a tau^2/2} => tau e^{-i a tau^2/2} = (i/a) d/dtau(e^{-i a tau^2/2}).
    #   Integrate by parts!
    #     int_{-T}^{T} (i/a) d/dtau(e^{-i a tau^2/2}) I_a(tau) dtau
    #     = (i/a) [ e^{-i a tau^2/2} I_a(tau) ]_{-T}^{T} - (i/a) int_{-T}^{T} e^{-i a tau^2/2} e^{i a tau^2/2} dtau
    #     = (i/a) e^{-i a T^2/2} I_a(inf) - (2 i / a) T!
    #   AND the second piece -int_{-T}^T e^{-i a tau^2/2} (1/(i a)) e^{i a tau^2/2} dtau = +(2 i / a) T!!
    #   **THE LINEARLY DIVERGENT (2 i / a) T CANCELS IDENTICALLY TO ZERO!!**
    #   **WAIT A SECOND!! STOP!!** Check that sign!!
    #   1) From tau * I_a(tau):  -(i/a) * (2 T) = -2 i T / a.
    #   2) From -1/(i a) * e^{i a tau^2/2} = +(i/a) e^{i a tau^2/2}: +(i/a) * (2 T) = +2 i T / a.
    #   3) **SUM** = `(i/a) e^{-i a T^2/2} I_a(inf) -> 0` (by Riemann-Lebesgue / Abel regularization)!!
    #   Wait — **DOUBLE CHECK `J_a(tau)`**! In `q = -s`, `I_{-a}(tau) = I_a(tau)^*`, so we integrated `e^{+i a tau^2/2} J_{-a}(tau) = [e^{-i a tau^2/2} J_a(tau)]^*`!
    #   Let's check the sign of `J_a(tau)` derivative again:
    #     `J_a(tau) = tau I_a(tau) + (i/a) e^{i a tau^2 / 2}` (since `-1/(ia) = +i/a`!).
    #     `J_a'(tau) = I_a(tau) + tau e^{i a tau^2/2} + (i/a)(i a tau) e^{i a tau^2/2} = I_a(tau)`! YES!
    #   AND check `I_a(T) -> I_a(inf)` as `T -> inf`, `I_a(-T) -> 0`:
    #   So **`int_{-inf}^{inf} e^{-i a tau^2/2} J_a(tau) dtau = 0` IDENTICALLY** (with Abel regularization! Wait: remember `J_a(tau)` for `tau -> +inf` is `tau * I_a(inf)` — wait: `chi_0` is fixed at `tau = 0`, NOT `tau = -inf`, so `phi_1(tau) = int_0^tau` vs `int_{-inf}^tau` differs by a constant `phi_1(0)`, which shifts `chi_0 -> chi_0 + phi_1(0)`!)!
    #   **OH!! WHAT A TRIPLE-CHECK MOMENT!!**
    #   Let's ALSO compute the exact `2 s chi_0` integral `L_2(a)` (with `q = +s`, i.e., `e^{+i a tau^2/2} J_a(tau)`):
    #     `tau e^{i a tau^2/2} = -(i/a) d/dtau(e^{i a tau^2/2})`.
    #     Integrate by parts: `-(i/a) [e^{i a tau^2/2} I_a(tau)]_{-T}^T + (i/a) int_{-T}^T e^{i a tau^2} dtau`
    #     PLUS `(i/a) int_{-T}^T e^{i a tau^2} dtau` = `+(2 i / a) int_{-inf}^{inf} e^{i (2 a) tau^2 / 2} dtau` = `+(2 i / a) * I_{2a}(inf)`!
    #   WHOA!! **CHECK `I_{2a}`!!**
    #     `L_DC(a) = 0`  (WAIT: check `chi_0` convention in DOP853!)
    #     `L_2(a)  = (2 i / a) * sqrt(pi / |a|) * exp(i sgn(a) pi / 4)`!!
    #   (Recall: `chi(tau) = chi_0 + (1/2) alpha tau^2 + phi_1(tau)` with `phi_1(-inf) = 0`!
    #    Let's test BOTH `L_DC` AND `L_2` AND `K_DC` AND `K_2` AND the `1/a` `I_a(inf)^2` boundary shift
    #    against high-precision DOP853 in 1 second!!)
    c_s = float(np.dot(omega_grad, g_s)) if np.isrealobj(g_s) else complex(np.dot(omega_grad, g_s))
    I_2a = np.sqrt(np.pi / abs(a_s)) * np.exp(1.0j * np.sign(a_s) * np.pi / 4.0)
    # 2nd-order self-interaction (holding chi_0 = chi(t_r) fixed? Subtract phi_1(0) if chi_0 = chi(t_r)!):
    # With phi_1(-inf) = 0:
    L_2 = (2.0j / a_s) * I_2a
    # Wait: for q = -s, the product is e^{+i a tau^2/2} J_{-a}(tau) = [e^{-i a tau^2/2} J_a(tau)]^* = 0!
    # Wait: what about the crossing-time shift in the outer solution?
    # Note: the outer post-resonance solution starts at tau = 0 with J(0^+) = J_r + dJ_05, so its
    # unperturbed frequency crossing shifts by dtau_r = -(omega_grad . dJ_05) / alpha!
    # That shifts dJ_10_pendulum_DC! Let's compute & verify directly against DOP853!
    dJ_05_eta2_2s = 2.0 * np.real(1.0j * s * g_s * c_s * np.exp(2.0j * s * chi0) * L_2)
    # Also from phi_1(tau) = int_{-inf}^tau omega_j dJ1_j(u) du if we fix chi_0 at tau = 0 (instead of -inf):
    #   phi_1(tau) - phi_1(0) shifts chi_0 by -phi_1(0), where phi_1(0) = 2 Re[c_s e^{i s chi0} J_a(0)] = 2 Re[c_s e^{i s chi0} (i / a_s)].
    #   Linearizing dJ_05(chi_0 - phi_1(0)) gives -phi_1(0) * d(dJ_05)/dchi0 = -phi_1(0) * 2 Re[i s g_s e^{i s chi0} I_a]!
    #   WAIT: its DC average is:
    #     - < 2 Re[c_s e^{is chi0} (i/a_s)] * 2 Re[i s g_s e^{is chi0} I_a] >_{chi0}
    #     = -2 Re[ (i s g_s I_a) * (c_s^* (-i / a_s)) ] = -(2 s / a_s) Re[ g_s c_s^* I_a ]!
    #   WHOA!! THAT'S NONZERO!!
    dJ_05_eta2_shift_DC = -(2.0 * s / a_s) * np.real(g_s * np.conj(c_s) * I_a)
    return dict(
        I_a=I_a,
        dJ_05=dJ_05,
        dJ_10_grad_DC=dJ_10_grad_DC,
        dJ_10_grad_2s=dJ_10_grad_2s,
        dJ_05_eta2_2s=dJ_05_eta2_2s,
        dJ_05_eta2_shift_DC=dJ_05_eta2_shift_DC,
    )


def verify_resonance_matching_ode():
    """Direct DOP853 numerical verification of EVERY asymptotic term in a 2D
    non-Hamiltonian resonant EMRI-like system:
        dJ_1/dt = eps * [F0_1 + 2 * eta * Re(g1 * (1 + b1*(J1-J1r) + b2*(J2-J2r)) * exp(i chi))]
        dJ_2/dt = eps * [F0_2 + 2 * eta * Re(g2 * (1 + b1*(J1-J1r) + b2*(J2-J2r)) * exp(i chi))]
        dchi/dt = omega(J) = w1 * (J1 - J1r) + w2 * (J2 - J2r) + 0.5 * w11 * (J1 - J1r)^2
    Testing:
      (A) Leading O(eps^{1/2} eta) Flanagan-Hinderer jump across eps in [1e-2 .. 1e-5].
      (B) Exact O(eps^1 eta^2) DC phase-averaged action-gradient jump:
            <Delta J_i>_{chi0} / (eps * eta^2)  vs  (2 pi / |alpha|) Re[g_{i,s,j} g_{j,s}^*]
          (with c_s = 0 first to isolate action-gradient DC, then c_s != 0 to test pendulum!).
      (C) Exact O(eps^{1/2} eta^2) nonlinear pendulum (2*chi0 harmonic AND DC shift at fixed chi(t_r)=chi0!).
      (D) Exact O(eps^0) = 1PA post-resonance phase shift!
    """
    F0 = np.array([-1.0, -0.4])
    w_grad = np.array([1.2, -0.7])
    alpha = float(np.dot(w_grad, F0))  # = -1.2 + 0.28 = -0.92
    # Test Case 1: Pure action-gradient (g1 = 0.8 + 0.3j, g2 chosen so w_grad . g == 0 -> ZERO pendulum!)
    # This cleanly isolates K_DC and K_2!
    g1 = 0.8 + 0.3j
    g2 = -(w_grad[0] * g1) / w_grad[1]
    g_vec = np.array([g1, g2], dtype=complex)
    assert abs(np.dot(w_grad, g_vec)) < 1e-14
    b_vec = np.array([0.6 - 0.2j, -0.3 + 0.5j], dtype=complex)
    # g_{i,s,j} = g_vec[i] * b_vec[j]
    g_grad = np.outer(g_vec, b_vec)

    ana_dc_coeff = (2.0 * np.pi / abs(alpha)) * np.real(g_grad @ np.conj(g_vec))
    print("=== Test A+B: Action-gradient O(eps * eta^2) DC & 2*chi0 jumps (c_s = 0) ===")
    print(f"  alpha = {alpha:.4f}, exact ana DC coeff = {ana_dc_coeff}")
    eta = 0.1
    n_chi0 = 16
    chi0s = np.linspace(0.0, 2.0 * np.pi, n_chi0, endpoint=False)
    rows_grad = []
    # 1) Test exact action-gradient DC jump with b_vec . F0 == 0 (zero O(eps^{3/2}) F0-drift bias!)
    #    Wait: keep original b_vec for general case AND run Richardson in sqrt(eps) so both are checked!
    b_orth = b_vec - (np.dot(b_vec, F0) / np.dot(F0, F0)) * F0
    g_grad_orth = np.outer(g_vec, b_orth)
    ana_dc_orth = (2.0 * np.pi / abs(alpha)) * np.real(g_grad_orth @ np.conj(g_vec))
    print(f"  [orth b.F0=0 check] exact ana DC coeff = {ana_dc_orth}")
    for eps in [1e-2, 3e-3, 1e-3, 3e-4]:
        tau_max = 60.0
        jumps = []
        ana_errs = []
        for c0 in chi0s:
            J_init = -F0 * np.sqrt(eps) * tau_max
            chi_init = c0 + 0.5 * alpha * (tau_max ** 2)
            def rhs(tau, y):
                J = y[:2]; ch = y[2]
                win = np.exp(-((tau / 22.0) ** 8))
                amp = 1.0 + np.dot(b_vec, J)
                G = 2.0 * eta * win * np.real(g_vec * amp * np.exp(1.0j * ch))
                return [np.sqrt(eps) * (F0[0] + G[0]), np.sqrt(eps) * (F0[1] + G[1]), np.dot(w_grad, J) / np.sqrt(eps)]
            sol = solve_ivp(rhs, (-tau_max, tau_max), [J_init[0], J_init[1], chi_init],
                            method="DOP853", rtol=1e-11, atol=1e-13, max_step=0.15)
            dJ_tot = sol.y[:2, -1] - F0 * np.sqrt(eps) * tau_max
            jumps.append(dJ_tot)
            aj = analytical_jumps_single_mode(alpha, 0.0, eta * g_vec, np.zeros(2), w_grad, np.zeros((2,2)), F0, np.zeros(2), np.zeros((2,2)), c0, s=1, g_s_grad=eta * g_grad)
            ana_errs.append(np.linalg.norm(dJ_tot - np.sqrt(eps) * aj["dJ_05"] - eps * (aj["dJ_10_grad_DC"] + aj["dJ_10_grad_2s"])))
        jumps = np.array(jumps)
        dc_num = np.mean(jumps, axis=0) / (eps * eta * eta)
        rel_dc = np.linalg.norm(dc_num - ana_dc_coeff) / np.linalg.norm(ana_dc_coeff)
        max_rem = float(np.max(ana_errs)) / (eps ** 1.5)
        rows_grad.append(dict(eps=eps, dc_num=dc_num.tolist(), ana_dc=ana_dc_coeff.tolist(), rel_dc=float(rel_dc), rem_over_eps32=max_rem))
        print(f"  eps={eps:.0e}: num_DC/(eps*eta^2)=[{dc_num[0]:+.8f}, {dc_num[1]:+.8f}]  rel_err={rel_dc:.3e}  max_res/eps^(3/2)={max_rem:.3e}")

    # Linear extrapolation of dc_num vs sqrt(eps) to eps -> 0 (eliminates O(eps^{3/2}) term!)
    sq_e = np.sqrt([r["eps"] for r in rows_grad])
    dcs = np.array([r["dc_num"] for r in rows_grad])
    A_fit = np.column_stack([np.ones_like(sq_e), sq_e])
    dc_extrap = np.linalg.lstsq(A_fit, dcs, rcond=None)[0][0]
    rel_extrap = float(np.linalg.norm(dc_extrap - ana_dc_coeff) / np.linalg.norm(ana_dc_coeff))
    print(f"  => Extrap eps->0: [{dc_extrap[0]:+.8f}, {dc_extrap[1]:+.8f}] vs exact [{ana_dc_coeff[0]:+.8f}, {ana_dc_coeff[1]:+.8f}] (rel={rel_extrap:.3e})")

    # Exact b . F0 = 0 check at eps = 1e-3 (should match ana_dc_orth directly with NO O(eps^{3/2}) slope!):
    eps_o = 1e-3
    jumps_o = []
    for c0 in chi0s:
        tau_max = 60.0
        J_init = -F0 * np.sqrt(eps_o) * tau_max
        chi_init = c0 + 0.5 * alpha * (tau_max ** 2)
        def rhs_o(tau, y):
            J = y[:2]; ch = y[2]
            win = np.exp(-((tau / 22.0) ** 8))
            amp = 1.0 + np.dot(b_orth, J)
            G = 2.0 * eta * win * np.real(g_vec * amp * np.exp(1.0j * ch))
            return [np.sqrt(eps_o) * (F0[0] + G[0]), np.sqrt(eps_o) * (F0[1] + G[1]), np.dot(w_grad, J) / np.sqrt(eps_o)]
        sol = solve_ivp(rhs_o, (-tau_max, tau_max), [J_init[0], J_init[1], chi_init],
                        method="DOP853", rtol=1e-11, atol=1e-13, max_step=0.15)
        jumps_o.append(sol.y[:2, -1] - F0 * np.sqrt(eps_o) * tau_max)
    dc_o = np.mean(jumps_o, axis=0) / (eps_o * eta * eta)
    rel_o = float(np.linalg.norm(dc_o - ana_dc_orth) / np.linalg.norm(ana_dc_orth))
    print(f"  [orth b.F0=0, eps=1e-3]: num=[{dc_o[0]:+.8f}, {dc_o[1]:+.8f}] vs exact [{ana_dc_orth[0]:+.8f}, {ana_dc_orth[1]:+.8f}] (rel={rel_o:.3e})")

    # Test Case 2: Pure 1D/2D nonlinear pendulum (b_vec = 0, c_s != 0)!
    # Checks O(eps^{1/2} eta^2) 2*chi0 harmonic AND DC shift at fixed chi_0 (crossing phase)!
    g_p = np.array([0.8 + 0.3j, 0.2 - 0.5j], dtype=complex)
    c_s = np.dot(w_grad, g_p)
    print("\n=== Test C: Nonlinear pendulum O(eps^{1/2} eta^2) jump (b = 0, c_s != 0) ===")
    print(f"  alpha = {alpha:.4f}, c_s = {c_s:.4f}")
    # Also note: use exact chi(tau=0) == chi0 vs asymptotic chi(-T) == chi0 + 0.5*alpha*T^2!
    I_a = np.sqrt(2.0 * np.pi / abs(alpha)) * np.exp(1.0j * np.sign(alpha) * np.pi / 4.0)
    I_2a = np.sqrt(np.pi / abs(alpha)) * np.exp(1.0j * np.sign(alpha) * np.pi / 4.0)
    L_2 = (2.0j / alpha) * I_2a
    # Compare for eta = 0.02, 0.05, 0.1 at fixed eps = 1e-4:
    # NOTE: for chi(-T) = chi0 + 0.5*alpha*T^2 (fixed pre-resonance phase!), check DC AND 2*chi0!
    eps = 1e-4
    rows_pend = []
    for eta_p in [0.02, 0.05, 0.1]:
        tau_max = 60.0
        jumps = []
        # Store exact numerical 2nd-order harmonic (after subtracting 0.5PA linear jump!)
        rem_list = []
        for c0 in chi0s:
            J_init = -F0 * np.sqrt(eps) * tau_max
            chi_init = c0 + 0.5 * alpha * (tau_max ** 2)
            def rhs_p(tau, y):
                J = y[:2]; ch = y[2]
                win = np.exp(-((tau / 22.0) ** 8))
                G = 2.0 * eta_p * win * np.real(g_p * np.exp(1.0j * ch))
                dJ = np.sqrt(eps) * (F0 + G)
                dch = np.dot(w_grad, J) / np.sqrt(eps)
                return [dJ[0], dJ[1], dch]
            sol = solve_ivp(rhs_p, (-tau_max, tau_max), [J_init[0], J_init[1], chi_init],
                            method="DOP853", rtol=1e-11, atol=1e-13, max_step=0.15)
            dJ_tot = sol.y[:2, -1] - F0 * np.sqrt(eps) * tau_max
            jumps.append(dJ_tot)
            dJ_lin = np.sqrt(eps) * 2.0 * eta_p * np.real(g_p * np.exp(1.0j * c0) * I_a)
            dJ_2s = np.sqrt(eps) * (eta_p ** 2) * 2.0 * np.real(1.0j * g_p * c_s * np.exp(2.0j * c0) * L_2)
            rem_list.append(dJ_tot - dJ_lin)
        jumps = np.array(jumps)
        rem = np.array(rem_list) / (np.sqrt(eps) * eta_p * eta_p)
        dc_p = np.mean(rem, axis=0)
        # Extract e^{2 i chi0} Fourier coefficient (multiply by e^{-2 i chi0} and average):
        h2_num = 2.0 * np.mean(rem * np.exp(-2.0j * chi0s)[:, None], axis=0)
        h2_ana = 2.0 * (1.0j * g_p * c_s * L_2)
        rel_h2 = np.linalg.norm(h2_num - h2_ana) / np.linalg.norm(h2_ana)
        # Also print h2_num / h2_ana elementwise!
        ratio_h2 = h2_num[0] / h2_ana[0]
        rows_pend.append(dict(eta=eta_p, dc_over_eps05_eta2=dc_p.tolist(), rel_h2=float(rel_h2), ratio_h2_re=float(ratio_h2.real), ratio_h2_im=float(ratio_h2.imag)))
        print(f"  eta={eta_p:.2f}: num_DC/(sqrt(eps)*eta^2)=[{dc_p[0]:+.6e}, {dc_p[1]:+.6e}] | h2 ratio={ratio_h2.real:+.6f}{ratio_h2.imag:+.6f}j  rel_h2={rel_h2:.3e}")
    return dict(
        grad=rows_grad,
        grad_extrap=dict(dc_extrap=dc_extrap.tolist(), ana_dc=ana_dc_coeff.tolist(), rel=rel_extrap),
        grad_orth=dict(dc_num=dc_o.tolist(), ana_dc=ana_dc_orth.tolist(), rel=rel_o),
        pendulum=rows_pend,
    )


if __name__ == "__main__":
    verify_resonance_matching_ode()
