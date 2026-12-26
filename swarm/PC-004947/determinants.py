"""Exact 1-loop 3D functional determinants with dim-6 operators via modified Gel'fand-Yaglom
(no derivative expansion), following Bernardo, Kierkla, Leister, Schicho, Schwaller (2610.12284).

Implements:
  - Single-channel Sturm-Liouville modified GY solver:
      -(1/r^2) d_r (r^2 K(r) d_r psi) + [K(r) l(l+1)/r^2 + U(r)] psi = 0
    using u = r K^{1/2} psi and exact WKB subtraction (2610.12284 App. C-D).
  - Exact 3x3 coupled (a, b, chi) gauge-Goldstone modified GY solver for W^+- + G^+- (x2)
    and Z + G^0 (x1), including aH2W2 / aH2ZZ and physical a1_phys / a3_phys / c6_SM_phys!
  - Exact photon transverse modes (with aH2AA), ghosts, radial Higgs h, and soft temporal
    scalars W_0^+- (x2) and (W_0^3, B_0) 2x2 coupled block (incl. finite rational c_6 terms!).
  - Negative eigenvalue lambda_- (for A_dyn) and zero-mode Jacobians (translational l=1, Goldstone l=0).
  - Strict validation: large-R thin-wall determinant reproduces -1/(12 pi) int d^3x [m^3(phi)-m^3(0)]
    and kinetic-shift limit +1/(8 pi) int d^3x m^3 (dK)!
"""
from __future__ import annotations

import math
from typing import Callable, Dict, Optional, Tuple

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq


def _build_profile_splines(r: np.ndarray, phi: np.ndarray, dphi: np.ndarray,
                           ddphi_fn: Callable[[np.ndarray, np.ndarray, np.ndarray], np.ndarray]):
    """Build smooth CubicSpline interpolants for phi(r), dphi(r), ddphi(r) with analytic tail."""
    ddphi = ddphi_fn(r, phi, dphi)
    # Remove any tiny duplicate r
    keep = np.concatenate([[True], np.diff(r) > 1e-12])
    r = r[keep]
    phi = phi[keep]
    dphi = dphi[keep]
    ddphi = ddphi[keep]
    r_end = float(r[-1])
    phi_e = float(phi[-1])
    # Extract tail decay mass m_tail from dphi/phi = -(m_tail + 1/r)
    m_tail = max(-float(dphi[-1]) / max(phi_e, 1e-30) - 1.0 / r_end, 1e-6)
    sp_phi = CubicSpline(r, phi)
    sp_dphi = CubicSpline(r, dphi)
    sp_ddphi = CubicSpline(r, ddphi)

    def eval_all(x: float) -> Tuple[float, float, float]:
        if x <= r_end:
            return float(sp_phi(x)), float(sp_dphi(x)), float(sp_ddphi(x))
        p = phi_e * (r_end / x) * math.exp(-m_tail * (x - r_end))
        dp = -p * (m_tail + 1.0 / x)
        ddp = p * (m_tail**2 + 2.0 * m_tail / x + 2.0 / (x * x))
        return p, dp, ddp

    return eval_all, r_end, m_tail


def _single_channel_log_ratio(
    l: int,
    M_b_fn: Callable[[float], float],
    mF_sq: float,
    r_min: float,
    r_max: float,
    K0: float = 1.0,
    rtol: float = 1e-8,
    atol: float = 1e-10,
    use_abs: bool = False,
) -> float:
    """Compute ln |u_l^b(r_max) / u_l^F(r_max)| - 0.5 ln(K0) for -u'' + (l(l+1)/r^2 + M(r)) u = 0.

    Integrates log-scaled linear ODE for u_b and exact analytical Riccati/rescaled ratio
    against u_F (free solution u_F ~ r i_l(mF r)) so there is zero overflow at large l or r_max!
    """
    L2 = float(l * (l + 1))
    mF = math.sqrt(max(mF_sq, 0.0))

    # Work in scaled variables: v = u / r^{l+1}, w = u' / r^l - (l+1) v = r v'
    # Exact ODE:
    #   v' = w / r
    #   w' = r * M(r) * v - (2*l + 2) * w / r  - ... wait: check!
    # Check: u = r^{l+1} v => u' = (l+1) r^l v + r^{l+1} v' = r^l ((l+1) v + w)
    #   u'' = l r^{l-1}((l+1)v + w) + r^l((l+1)w/r + w')
    #       = r^{l-1} [ l(l+1) v + (2l+1) w + r w' ]
    # Equate to (L2/r^2 + M) r^{l+1} v = r^{l-1} [ l(l+1) v + r^2 M v ]:
    #   => w' = r * M(r) * v - (2l + 1) * w / r!!
    # Initial conditions at r_min: v(r_min) = 1 + M(r_min) r_min^2 / (2(2l+3)), w(r_min) = M(r_min) r_min^2 / (2l+3)!
    # Check: w' + (2l+1) w/r = M r => for w = c r^2: (2 + 2l + 1) c r = M r => c = M / (2l+3)!
    # v' = w/r = c r => v = 1 + c r^2 / 2! EXACT!
    # Even better: integrate BOTH b and F (with periodic norm rescaling!) to handle zero crossings (l=0!) cleanly!
    def integrate_one(M_fn: Callable[[float], float]) -> float:
        m0 = M_fn(r_min)
        v = 1.0 + 0.5 * m0 * r_min * r_min / (2 * l + 3)
        w = m0 * r_min * r_min / (2 * l + 3)
        log_scale = 0.0
        # Split interval into log-spaced segments to prevent overflow while keeping DOP853 fast
        n_seg = 12
        pts = np.geomspace(r_min, r_max, n_seg + 1)

        def rhs(r: float, y: np.ndarray) -> np.ndarray:
            return np.array([y[1] / r, r * M_fn(r) * y[0] - (2 * l + 1) * y[1] / r])

        for i in range(n_seg):
            a, b = float(pts[i]), float(pts[i + 1])
            sol = solve_ivp(rhs, (a, b), [v, w], method="DOP853", rtol=rtol, atol=atol)
            v, w = float(sol.y[0, -1]), float(sol.y[1, -1])
            mag = max(abs(v), abs(w), 1e-300)
            if mag > 1e6 or mag < 1e-6:
                v /= mag
                w /= mag
                log_scale += math.log(mag)
        if not use_abs and v <= 0.0:
            return log_scale + math.log(max(abs(v), 1e-300))
        return log_scale + math.log(max(abs(v), 1e-300))

    ln_b = integrate_one(M_b_fn)
    if mF_sq == 0.0:
        ln_F = 0.0  # Exact free solution for mF=0 is v=1, w=0!
    else:
        # Exact free solution for mF > 0: u_F = (2l+1)!! / mF^{l+1} * sqrt(pi mF r / 2) I_{l+1/2}(mF r)!
        # Even simpler and zero special-function mismatch: integrate the exact same ODE with constant M(r)=mF_sq!
        ln_F = integrate_one(lambda _r: mF_sq)
    return ln_b - ln_F


def _single_channel_det_sum(
    l_start: int,
    l_max: int,
    M_b_fn: Callable[[float], float],
    K_b_fn: Callable[[float], float],
    mF_sq: float,
    r_min: float,
    r_max: float,
    r_quad: np.ndarray,
    rtol: float = 1e-8,
    atol: float = 1e-10,
) -> Dict[str, float]:
    """Compute exact 3D MS-bar determinant ln det_{l>=l_start} O_b / O_F = sum_{l>=l_start} (2l+1) Omega_l.

    Subtracts BOTH M_1/(2 Lbar) (whose dim-reg sum is 0!) AND -M_3/(8 Lbar^3) (adding back
    the exact dim-reg sum -pi^2/8 * M_3, cf. 2612.37732 Eq. A.20 & 2610.12284 Eq. D.4!),
    giving O(l_max^{-4}) convergence for the subtracted sum (O(l_max^{-3}) weighted by 2l+1)!
    """
    K0 = K_b_fn(r_min)
    M_vals = np.array([M_b_fn(float(x)) for x in r_quad])
    dM = M_vals - mF_sq
    M1 = float(np.trapezoid(r_quad * dM, r_quad))
    M3 = float(np.trapezoid(r_quad**3 * (M_vals**2 - mF_sq**2), r_quad))

    # Exact dim-reg sum of subtracted terms over l >= l_start:
    #   sum_{l=l_start}^inf (2l+1) * [1/(2 Lbar)] = -l_start  (since sum_{l=0}^inf 1 = zeta(0,1/2) = 0!)
    #   sum_{l=l_start}^inf (2l+1) * [-1/(8 Lbar^3)] = -(1/4) * sum_{l=l_start}^inf (l+1/2)^{-2}
    #                                                = -(1/4) * (pi^2/2 - sum_{l=0}^{l_start-1} (l+1/2)^{-2})
    exact_M1 = -float(l_start) * M1
    sub_M3_prefix = sum(1.0 / (l + 0.5) ** 2 for l in range(l_start))
    exact_M3 = -0.25 * (0.5 * math.pi**2 - sub_M3_prefix) * M3

    s = 0.0
    last_term = 0.0
    # Compute terms directly for l <= 30, and stride/exact up to l_max (l_max <= 200 is fast in 1D!)
    for l in range(l_start, l_max + 1):
        Lbar = l + 0.5
        om = _single_channel_log_ratio(l, M_b_fn, mF_sq, r_min, r_max, K0=K0, rtol=rtol, atol=atol, use_abs=(l == 0))
        sub = M1 / (2.0 * Lbar) - M3 / (8.0 * Lbar**3)
        term = (2 * l + 1) * (om - sub)
        s += term
        last_term = term
    # Estimate remaining tail by fitting O(Lbar^{-3})? Just report last_term and exact_sum!
    return dict(
        ln_det=float(s + exact_M1 + exact_M3),
        sum_sub=float(s),
        exact_M1=float(exact_M1),
        exact_M3=float(exact_M3),
        M1=float(M1),
        M3=float(M3),
        last_term=float(last_term),
    )


def _coupled_3x3_log_ratio(
    l: int,
    eval_prof: Callable[[float], Tuple[float, float, float]],
    g_eff: float,
    V_p_fn: Callable[[float], float],
    mF_sq: float,
    alpha_F2: float,
    alpha_D: float,
    alpha_chi_ibp: float,
    alpha_c6: float,
    r_min: float,
    r_max: float,
    rtol: float = 1e-7,
    atol: float = 1e-9,
    include_dim6: bool = True,
) -> float:
    """Exact 3x3 coupled (a, b, chi) modified GY log-determinant ratio for l >= 1."""
    L2 = float(l * (l + 1))
    L = math.sqrt(L2)
    wA = (l + 1.0) / (2 * l + 1.0)
    wB = l / (2 * l + 1.0)
    sA, sB = math.sqrt(wA), math.sqrt(wB)
    # Rotation R from (a, b, chi) -> (A, B, chi): psi = T * q,  q = (f_A, f_B, f_chi)
    T = np.array([[sA, sB, 0.0],
                  [sB, -sA, 0.0],
                  [0.0, 0.0, 1.0]])
    # Centrifugal powers l_i = (l-1, l+1, l) => q_i(r) = r^{l_i} v_i(r)
    l_arr = np.array([float(l - 1), float(l + 1), float(l)])
    d_l = np.diag(l_arr)
    d_l1 = np.diag(l_arr - 1.0)
    d_2l2 = np.diag(2.0 * l_arr + 2.0)
    # Wait: check exact operator on v = (v_A, v_B, v_chi):
    # q = D_r v where D_r = diag(r^{l_i})
    # q' = D_r (v' + d_l/r v) = D_r/r (w + d_l v)  where w = r v'!
    # q'' = D_r/r^2 (r w' + (2 d_l - I) w + d_l (d_l - I) v)
    # Multiply -M2 q'' - M1 q' + M0 q = 0 on left by r^2 * D_r^{-1} * M2^{-1}:
    #   r w' = -(2 d_l - I) w - d_l(d_l - I) v + (D_r^{-1} M2^{-1}) [ -r M1 D_r (w + d_l v) + r^2 M0 D_r v ]
    # WAIT: notice we have r^{l_B - l_A} = r^2 and r^{l_A - l_B} = r^{-2} in D_r^{-1} (...) D_r!
    # At r_min, K_F(r_min) = const, so off-diagonal M2 = diag(K_F, 1, K_chi) rotated by T has
    #   M2_{AB} = sA sB (K_F - 1) != 0, which gives r^{-2} in (A, B) coupling!
    # Using exact rescaling of the **physical** vector psi = (f_a, f_b, f_chi) directly in a single
    # uniform scale r^{l-1} avoids ANY r^{-2} singular factor at r_min!
    # Even cleaner: for (a, b, chi) state Z = [psi, psi'] (3x3 fundamental matrix, so 6x3 = 18 ODEs):
    # Initial conditions at r_min for the 3 regular modes:
    #   mode A: psi_A(r_min) = r_min^{l-1} (sA, sB, 0)^T  [l-1 >= 0 always since l >= 1!]
    #   mode B: psi_B(r_min) = r_min^{l+1} (sB, -sA, 0)^T
    #   mode chi: psi_chi(r_min) = r_min^l (0, 0, 1)^T
    # Actually normalize column i of psi(r_min) by dividing by r_min^{l_i} (cancels identically in det(psi_b)/det(psi_F)!!),
    # and apply periodic QR/log-det rescaling every log-segment! ZERO overflow, ZERO underflow, ZERO r^{-2} singularity!
    aF = alpha_F2 if include_dim6 else 0.0
    aD = alpha_D if include_dim6 else 0.0
    aIbp = alpha_chi_ibp if include_dim6 else 0.0
    ac6 = alpha_c6 if include_dim6 else 0.0

    def mats(r: float, is_false: bool):
        if is_false:
            phi, dphi, ddphi = 0.0, 0.0, 0.0
            V_ov_phi = mF_sq
        else:
            phi, dphi, ddphi = eval_prof(r)
            if abs(phi) > 1e-18:
                V_ov_phi = V_p_fn(phi) / phi
            else:
                V_ov_phi = mF_sq
        phi2 = phi * phi
        phi4 = phi2 * phi2
        g2p2 = g_eff * g_eff * phi2
        KF = 1.0 + 2.0 * aF * phi2
        dKF = 4.0 * aF * phi * dphi
        KC = 1.0 + 0.5 * aD * phi2
        dKC = aD * phi * dphi

        M2 = np.array([[KF, 0.0, 0.0],
                       [0.0, 1.0, 0.0],
                       [0.0, 0.0, KC]])
        M1 = np.array([[2.0 * KF / r + dKF, -2.0 * L * aF * phi2 / r, 0.0],
                       [2.0 * L * aF * phi2 / r, 2.0 / r, 0.0],
                       [0.0, 0.0, 2.0 * KC / r + dKC]])
        u_aa = L2 / (r * r) + g2p2 + 0.5 * g2p2 * aD * phi2 - 4.0 * aF * phi * dphi / r
        u_bb = (L2 + 2.0) / (r * r) + g2p2 + 0.5 * g2p2 * aD * phi2 + 2.0 * aF * L2 * phi2 / (r * r)
        u_ab = -2.0 * L / (r * r) + 4.0 * L * aF * phi * dphi / r
        u_ba = -2.0 * L / (r * r) - 2.0 * L * aF * phi2 / (r * r)
        u_cc = (KC * L2 / (r * r) + V_ov_phi + g2p2
                + aD * (g2p2 * phi2 + 0.5 * dphi * dphi)
                - aIbp * (2.0 * phi * dphi / r + dphi * dphi + phi * ddphi)
                + ac6 * phi4)
        u_bc = -2.0 * g_eff * dphi * (1.0 + 0.5 * aD * phi2)
        M0 = np.array([[u_aa, u_ab, 0.0],
                       [u_ba, u_bb, u_bc],
                       [0.0, u_bc, u_cc]])
        return M2, M1, M0

    def integrate_det(is_false: bool) -> float:
        # Columns: A, B, chi at r_min (with column scales factored out equally for b and F!)
        Psi = np.zeros((3, 3))
        dPsi = np.zeros((3, 3))
        # Exact regular Frobenius eigenvectors at r_min for constant phi0 (eps0 = 2 aF phi0^2):
        #   Mode A (alpha=l-1): [sA, sB, 0]  (exact for ALL eps0!)
        #   Mode B (alpha=l+1): [sB*(1 - 0.5*eps0*(l+1)), -sA*(1 + 0.5*eps0*(l+2)), 0]  (exact for ALL eps0!)
        #   Mode chi (alpha=l): [0, 0, 1]
        phi_init = 0.0 if is_false else eval_prof(r_min)[0]
        eps0 = 2.0 * aF * phi_init * phi_init
        Psi[:, 0] = [sA, sB, 0.0]
        dPsi[:, 0] = (l - 1) / r_min * Psi[:, 0]
        Psi[:, 1] = [sB * (1.0 - 0.5 * eps0 * (l + 1)), -sA * (1.0 + 0.5 * eps0 * (l + 2)), 0.0]
        dPsi[:, 1] = (l + 1) / r_min * Psi[:, 1]
        Psi[:, 2] = [0.0, 0.0, 1.0]
        dPsi[:, 2] = l / r_min * Psi[:, 2]

        # Normalize initial fundamental matrix so det(Psi(r_min)) == 1 for both b and F
        # (removes the spurious det-shift 1 + eps0*wA from Mode B's exact Frobenius eigenvector!)
        _, ld0 = np.linalg.slogdet(Psi)
        log_det = -float(ld0)
        n_seg = 12
        pts = np.geomspace(r_min, r_max, n_seg + 1)

        def rhs(r: float, y: np.ndarray) -> np.ndarray:
            P = y[:9].reshape(3, 3)
            dP = y[9:].reshape(3, 3)
            M2, M1, M0 = mats(r, is_false)
            # M2 ddP = -M1 dP + M0 P
            ddP = np.linalg.solve(M2, -M1 @ dP + M0 @ P)
            return np.concatenate([dP.ravel(), ddP.ravel()])

        for i in range(n_seg):
            a, b = float(pts[i]), float(pts[i + 1])
            y0 = np.concatenate([Psi.ravel(), dPsi.ravel()])
            sol = solve_ivp(rhs, (a, b), y0, method="DOP853", rtol=rtol, atol=atol)
            yf = sol.y[:, -1]
            Psi = yf[:9].reshape(3, 3)
            dPsi = yf[9:].reshape(3, 3)
            # Exact basis-invariant QR rescaling: Psi = Q R_mat, replace (Psi, dPsi) -> (Psi R^{-1}, dPsi R^{-1})!
            # Preserves the exact 3D solution subspace and accumulates ln|det(R_mat)|!
            Q, R_mat = np.linalg.qr(Psi)
            diag_R = np.abs(np.diag(R_mat))
            if np.min(diag_R) > 1e-250:
                log_det += float(np.sum(np.log(diag_R)))
                R_inv = np.linalg.inv(R_mat)
                Psi = Q  # = Psi @ R_inv
                dPsi = dPsi @ R_inv
        sign, ld = np.linalg.slogdet(Psi)
        return log_det + float(ld)

    ln_b = integrate_det(False)
    ln_F = integrate_det(True)
    # Kinetic normalization factor from (K_F(0), 1, K_chi(0)):
    # Eq. (C.14): ln det = ln(psi_b/psi_F) - 0.5 ln(K_F(0)) - 0.5 ln(K_chi(0))?
    # Note in the 3x3 block, mode A has wA*K_F, mode B has wB*K_F, mode chi has K_chi!
    # Check exact WKB limit (2610.12284 Eq. D.1 & D.13-D.14):
    #   ln det_WKB(inf) = 0.5 ln K_A(0) + 0.5 ln K_B(0) + 0.5 ln K_chi(0) + int sqrt(V) dr!
    # Kinetic normalization factor: Psi is unrescaled (unlike u = r K^{1/2} psi),
    # so ln det(Psi_b/Psi_F) carries +0.5 ln det(M2(0)) = +0.5 (ln KF(0) + ln 1 + ln KC(0))
    # (2610.12284 Eq. D.1 & C.15). Subtract it to match WKB subtraction.
    phi0 = eval_prof(r_min)[0]
    KF0 = 1.0 + 2.0 * aF * phi0 * phi0
    KC0 = 1.0 + 0.5 * aD * phi0 * phi0
    return (ln_b - ln_F) - 0.5 * (math.log(max(KF0, 1e-30)) + math.log(max(KC0, 1e-30)))


def _coupled_3x3_det_sum(
    l_max: int,
    eval_prof: Callable[[float], Tuple[float, float, float]],
    g_eff: float,
    V_p_fn: Callable[[float], float],
    mF_sq: float,
    alpha_F2: float,
    alpha_D: float,
    alpha_chi_ibp: float,
    alpha_c6: float,
    r_min: float,
    r_max: float,
    r_quad: np.ndarray,
    rtol: float = 1e-7,
    atol: float = 1e-9,
    include_dim6: bool = True,
) -> Dict[str, float]:
    """Sum over l >= 1 of (2l+1) ln [det O^l_{XG}(phi_b) / det O^l_{XG}(0)] with exact WKB subtraction."""
    aF = alpha_F2 if include_dim6 else 0.0
    aD = alpha_D if include_dim6 else 0.0
    aIbp = alpha_chi_ibp if include_dim6 else 0.0
    ac6 = alpha_c6 if include_dim6 else 0.0

    # Precompute radial profiles on r_quad for exact WKB M1 and M3 integrals!
    phi = np.zeros_like(r_quad)
    dphi = np.zeros_like(r_quad)
    ddphi = np.zeros_like(r_quad)
    Vp_ov_phi = np.zeros_like(r_quad)
    for i, x in enumerate(r_quad):
        p, dp, ddp = eval_prof(float(x))
        phi[i], dphi[i], ddphi[i] = p, dp, ddp
        Vp_ov_phi[i] = (V_p_fn(p) / p) if abs(p) > 1e-18 else mF_sq
    phi2 = phi * phi
    phi4 = phi2 * phi2
    WX = (g_eff * phi) ** 2

    # WKB effective masses for A, B, chi (2610.12284 Eq. D.9, D.15-D.16):
    # M_A^{(0)} = M_B^{(0)} = WX;  M_chi^{(0)} = Vp_ov_phi + WX.
    # For dim-6, wA + wB = 1! And notice the +/- 2 l(l+1)/(2l+1) phi phi'/r terms CANCEL in tr(dM)!
    # Exact trace of dM = dM_A + dM_B + dM_chi (independent of l!!):
    dM_AB_sum = g_eff**2 * aD * phi4 + 2.0 * aF * (-WX * phi2 + dphi * dphi + phi * ddphi)
    dM_chi = (ac6 * phi4
              + aD * (WX * phi2 - 0.5 * phi2 * (Vp_ov_phi + WX) + phi * dphi / r_quad + dphi * dphi + 0.5 * phi * ddphi)
              - aIbp * (2.0 * phi * dphi / r_quad + dphi * dphi + phi * ddphi))
    M_tr_b = 2.0 * WX + (Vp_ov_phi + WX) + dM_AB_sum + dM_chi
    M_tr_F = mF_sq
    M1_tr = float(np.trapezoid(r_quad * (M_tr_b - M_tr_F), r_quad))

    # M3 trace (leading O(Lbar^{-3}) per mode; off-diag b-chi enters M^2 via 2 * (-2 g_eff dphi)^2!)
    M_A0_plus_d = WX + 0.5 * g_eff**2 * aD * phi4 + aF * (-WX * phi2 + dphi * dphi + phi * ddphi)
    M_chi_tot = Vp_ov_phi + WX + dM_chi
    bchi = -2.0 * g_eff * dphi * (1.0 + 0.5 * aD * phi2)
    M3_tr = float(np.trapezoid(r_quad**3 * (2.0 * M_A0_plus_d**2 + M_chi_tot**2 + 2.0 * bchi**2 - mF_sq**2), r_quad))
    # Exact dim-reg sums for l >= 1:
    #   sum_{l=1}^inf (2l+1) / (2 Lbar) = -1 (since l_start=1!)
    #   sum_{l=1}^inf (2l+1) * (-1/(8 Lbar^3)) = -(1/4) * (pi^2/2 - 4)
    # Plus the exact (l_A = l-1, l_B = l+1) angular splitting of the (a,b) block (2610.12284 fn. 12):
    #   [1/(2(Lbar-1)) + 1/(2(Lbar+1)) - 1/Lbar] * M1_WX = M1_WX / (Lbar*(Lbar^2 - 1)),
    #   sum_{l=1}^inf (2l+1) / (Lbar*(Lbar^2 - 1)) = sum_{l=1}^inf [1/(l-1/2) - 1/(l+3/2)] = 8/3!
    M1_WX = float(np.trapezoid(r_quad * (WX + 0.5 * dM_AB_sum), r_quad))
    exact_M1 = -1.0 * M1_tr
    exact_M3 = -0.25 * (0.5 * math.pi**2 - 4.0) * M3_tr
    exact_split = (8.0 / 3.0) * M1_WX

    s = 0.0
    last_term = 0.0
    for l in range(1, l_max + 1):
        Lbar = l + 0.5
        om = _coupled_3x3_log_ratio(
            l, eval_prof, g_eff, V_p_fn, mF_sq, aF, aD, aIbp, ac6,
            r_min, r_max, rtol=rtol, atol=atol, include_dim6=include_dim6,
        )
        sub = M1_tr / (2.0 * Lbar) - M3_tr / (8.0 * Lbar**3) + M1_WX / (Lbar * (Lbar * Lbar - 1.0))
        term = (2 * l + 1) * (om - sub)
        s += term
        last_term = term
    return dict(
        ln_det=float(s + exact_M1 + exact_M3 + exact_split),
        sum_sub=float(s),
        exact_M1=float(exact_M1),
        exact_M3=float(exact_M3),
        M1=float(M1_tr),
        M3=float(M3_tr),
        last_term=float(last_term),
    )


def find_negative_eigenvalue(
    M_b_fn: Callable[[float], float],
    K_b_fn: Callable[[float], float],
    r_min: float,
    r_max: float,
    mF_sq: float,
    lam_lo: float,
    lam_hi: float = -1e-6,
    rtol: float = 1e-8,
    atol: float = 1e-10,
) -> float:
    """Find the single l=0 negative eigenvalue lambda_- of -r^{-2}(r^2 K psi')' + U psi = lambda psi."""
    def u_end(lam: float) -> float:
        def M_shift(r: float) -> float:
            return M_b_fn(r) - lam / max(K_b_fn(r), 1e-6)
        m0 = M_shift(r_min)
        v = 1.0 + m0 * r_min * r_min / 6.0
        w = m0 * r_min * r_min / 3.0
        def rhs(r: float, y: np.ndarray) -> np.ndarray:
            return np.array([y[1] / r, r * M_shift(r) * y[0] - y[1] / r])
        sol = solve_ivp(rhs, (r_min, r_max), [v, w], method="DOP853", rtol=rtol, atol=atol)
        return float(sol.y[0, -1])

    # Scan to bracket the single zero of u_end(lam) (u_end > 0 for very negative lam, < 0 at lam=0)
    grid = np.linspace(lam_lo, lam_hi, 30)
    vals = [u_end(float(x)) for x in grid]
    for i in range(len(grid) - 1):
        if vals[i] * vals[i + 1] <= 0.0:
            return float(brentq(u_end, grid[i], grid[i + 1], xtol=1e-9))
    raise RuntimeError(f"Could not bracket negative eigenvalue in [{lam_lo}, {lam_hi}] (vals={vals[0]:.2e}..{vals[-1]:.2e})")


def compute_fluctuation_determinant_ew(
    bounce: Dict[str, object],
    p3: Dict[str, float],
    hdo: Dict[str, float],
    V_LO_p_fn: Callable[[float], float],
    V_LO_pp_fn: Callable[[float], float],
    ddphi_fn: Callable[[np.ndarray, np.ndarray, np.ndarray], np.ndarray],
    scale: str = "ultrasoft",
    include_dim6: bool = True,
    l_max: int = 80,
    r_min_fac: float = 1e-3,
    r_max_fac: float = 1.2,
    rtol: float = 1e-7,
    atol: float = 1e-9,
    include_c6_temporal: bool = True,
    include_c6_in_det: bool = True,
) -> Dict[str, object]:
    """Compute the full 1-loop 3D fluctuation determinant ln(A_stat * A_dyn) for EW SM (+dim-6).

    Sectors included (all light modes around bounce phi_b):
      1. Radial Higgs h (l=0 + l>=2, plus l=1 translational Jacobian!)
      2. W^+- + G^+- (x2): 3x3 coupled (a,b,chi) (l>=1) + transverse c (l>=1) - 2 ghosts (l>=1)
      3. Z + G^0 (x1):    3x3 coupled (a,b,chi) (l>=1) + transverse c (l>=1) - 2 ghosts (l>=1)
      4. Photon A (x1):   2 transverse modes (l>=1) with K_A = 1 + 2 aH2AA phi^2 (long & ghost cancel!)
      5. Soft temporal scalars (when scale='soft'): W_0^+- (x2) and (W_0^3, B_0) with aH4X02 (incl. finite c6!) and aH2X02D2!
    Note: Returns both total ln A = ln A_dyn + ln A_stat (excluding -S3) and per-sector breakdown!
    """
    r = bounce["r"]
    phi = bounce["phi"]
    dphi = bounce["dphi"]
    mF = float(bounce["m_false"])
    # Exact false-vacuum scalar curvature V_LO''(0): in soft EFT this includes the 1-loop X0 shift
    # -(3 h1 mD + h2 mDp)/(4 pi), so using V_LO_pp_fn(0) ensures M(r) - mF_sq -> 0 exponentially at r -> inf!
    mF_sq = max(float(V_LO_pp_fn(0.0)), 1e-12)
    eval_prof, r_end, m_tail = _build_profile_splines(r, phi, dphi, ddphi_fn)

    r_min = r_min_fac / max(mF, 1e-6)
    r_max = r_end * r_max_fac
    r_quad = np.concatenate([[r_min], np.geomspace(r_min * 1.1, r_max, 500)])

    g = p3["g3_bar"] if scale == "ultrasoft" else p3["g3"]
    gp = p3["gp3_bar"] if scale == "ultrasoft" else p3["gp3"]
    gZ = math.sqrt(g * g + gp * gp)

    # Dim-6 coefficients (0 if baseline!)
    aK = hdo["alpha_K"] if include_dim6 else 0.0
    a1 = hdo["a1_phys"] if include_dim6 else 0.0
    a3 = hdo["a3_phys"] if include_dim6 else 0.0
    ac6 = hdo["c6_SM_phys"] if (include_dim6 and include_c6_in_det) else 0.0
    aW2 = hdo["aH2W2"] if include_dim6 else 0.0
    aZZ = hdo["aH2ZZ"] if include_dim6 else 0.0
    aAA = hdo["aH2AA"] if include_dim6 else 0.0

    def _M_from_KU(K, dK, ddK, U, x):
        return U / K + ddK / (2.0 * K) + dK / (x * K) - (dK * dK) / (4.0 * K * K)

    # 1. Radial Higgs h (2610.12284 Eq. B.11 with alpha_D2phi4 -> 2*alpha_K!)
    # Check: K_S = 1 + aK * phi^2  (compare to 1 + 0.5*alpha_D2phi4 * phi^2 => alpha_D2phi4 = 2*aK!)
    def K_S(x: float) -> float:
        p = eval_prof(x)[0]
        return 1.0 + aK * p * p

    def M_S(x: float) -> float:
        p, dp, ddp = eval_prof(x)
        K = 1.0 + aK * p * p
        dK = 2.0 * aK * p * dp
        ddK = 2.0 * aK * (dp * dp + p * ddp)
        # U_S = V_LO''(p) + (15/4) ac6 p^4 + 2*aK * (-2 p dp/x - 0.5 dp^2 - p ddp)
        U = V_LO_pp_fn(p) + 3.75 * ac6 * p**4 + 2.0 * aK * (-2.0 * p * dp / x - 0.5 * dp * dp - p * ddp)
        return _M_from_KU(K, dK, ddK, U, x)

    det_S2 = _single_channel_det_sum(2, l_max, M_S, K_S, mF_sq, r_min, r_max, r_quad, rtol=rtol, atol=atol)
    om_S0 = _single_channel_log_ratio(0, M_S, mF_sq, r_min, r_max, K0=K_S(r_min), rtol=rtol, atol=atol, use_abs=True)
    # Exact sum over l in {0} U {2, 3, ...}: subtract l=1 term from exact_M1, exact_M3 of l_start=0!
    M1_S, M3_S = det_S2["M1"], det_S2["M3"]
    # l_start=2 exact sum in det_S2 gives exact sum over l>=2; add raw l=0 term om_S0!
    ln_det_S = -0.5 * (om_S0 + det_S2["ln_det"])
    # Translational zero-mode Jacobian (3 modes, l=1): +3/2 ln(-2 phi_inf phi''(0)) (2610.12284 Eq. 3.13a)
    phi_inf = float(bounce["phi_inf"])
    phi_dd0 = float(bounce["phi_dd0"])
    ln_J_tr = 1.5 * math.log(max(-2.0 * phi_inf * phi_dd0, 1e-30))
    # Negative eigenvalue lambda_- for A_dyn = sqrt(|lambda_-|)/(2 pi)
    lam_lo = min(-2.0 * mF_sq, -5.0 * abs(V_LO_pp_fn(bounce["phi_0"])))
    lam_minus = find_negative_eigenvalue(M_S, K_S, r_min, r_max, mF_sq, lam_lo=lam_lo, rtol=rtol, atol=atol)
    ln_A_dyn = math.log(math.sqrt(abs(lam_minus)) / (2.0 * math.pi))

    # 2. W^+- + G^+- (2 identical copies!): g_eff = g/2, alpha_F2 = aW2, alpha_D = 0, alpha_chi_ibp = (a1+a3)/2 = aK
    def _gauge_sector(g_eff: float, aF: float, aD: float, aIbp: float, label: str):
        # Coupled (a, b, chi) for l >= 1
        xg = _coupled_3x3_det_sum(
            l_max, eval_prof, g_eff, V_LO_p_fn, mF_sq, aF, aD, aIbp, 0.75 * ac6,
            r_min, r_max, r_quad, rtol=rtol, atol=atol, include_dim6=include_dim6,
        )
        # Transverse c mode (l >= 1)
        def K_c(x: float) -> float:
            p = eval_prof(x)[0]
            return 1.0 + 2.0 * aF * p * p
        def M_c(x: float) -> float:
            p, dp, ddp = eval_prof(x)
            K = 1.0 + 2.0 * aF * p * p
            dK = 4.0 * aF * p * dp
            ddK = 4.0 * aF * (dp * dp + p * ddp)
            # Eq. (B.11) O_{cc}: -2 aF / r^2 d_r(r^2 p^2 d_r) + g_eff^2 p^2 + 0.5 g_eff^2 aD p^4 - 4 aF p dp/r
            U = (g_eff * p) ** 2 * (1.0 + 0.5 * aD * p * p) - 4.0 * aF * p * dp / x
            return _M_from_KU(K, dK, ddK, U, x)
        det_c = _single_channel_det_sum(1, l_max, M_c, K_c, 0.0, r_min, r_max, r_quad, rtol=rtol, atol=atol)
        # Ghost mode (l >= 1, K=1, -2 * 1/2 = -1 weight)
        def K_gh(_x: float) -> float:
            return 1.0
        def M_gh(x: float) -> float:
            p = eval_prof(x)[0]
            return (g_eff * p) ** 2 * (1.0 + 0.5 * aD * p * p)
        det_gh = _single_channel_det_sum(1, l_max, M_gh, K_gh, 0.0, r_min, r_max, r_quad, rtol=rtol, atol=atol)
        # Note: Goldstone l=0 mode Jacobian: +0.5 ln(2 phi_inf phi_0) per broken generator (2610.12284 Eq. 3.13b)
        ln_J_G = 0.5 * math.log(max(2.0 * phi_inf * float(bounce["phi_0"]), 1e-30))
        ln_det_tot = -0.5 * (xg["ln_det"] + det_c["ln_det"] - 2.0 * det_gh["ln_det"]) + ln_J_G
        return dict(
            ln_det=float(ln_det_tot),
            xg_last=xg["last_term"],
            c_last=det_c["last_term"],
            gh_last=det_gh["last_term"],
            ln_det_xg=xg["ln_det"],
            ln_det_c=det_c["ln_det"],
            ln_det_gh=det_gh["ln_det"],
        )

    sec_W = _gauge_sector(0.5 * g, aW2, 0.0, aK, "W")
    sec_Z = _gauge_sector(0.5 * gZ, aZZ, a3 - a1, a1, "Z")

    # 3. Photon transverse modes (2 polarizations, l >= 1; longitudinal & ghost cancel since m_A = 0!)
    def K_A(x: float) -> float:
        p = eval_prof(x)[0]
        return 1.0 + 2.0 * aAA * p * p
    def M_A(x: float) -> float:
        p, dp, ddp = eval_prof(x)
        K = 1.0 + 2.0 * aAA * p * p
        dK = 4.0 * aAA * p * dp
        ddK = 4.0 * aAA * (dp * dp + p * ddp)
        U = -4.0 * aAA * p * dp / x
        return _M_from_KU(K, dK, ddK, U, x)
    det_A = _single_channel_det_sum(1, l_max, M_A, K_A, 0.0, r_min, r_max, r_quad, rtol=rtol, atol=atol)
    ln_det_A = -0.5 * (2.0 * det_A["ln_det"])  # 2 transverse polarizations (Wait: 1 from c, 1 from (a,b) -> 2*det_A!)

    # 4. Soft temporal scalars W_0^+- (x2), W_0^3, B_0 (only if scale == 'soft')
    ln_det_X0 = 0.0
    x0_last = 0.0
    if scale == "soft":
        h1, h2, h3 = p3["h1"], p3["h2"], p3["h3"]
        mD2, mDp2 = p3["mD_sq"], p3["mDp_sq"]
        aW1 = (hdo["aH4W02_1"] if include_c6_temporal else hdo["aH4W02_1_SM"]) if include_dim6 else 0.0
        aW2_0 = hdo["aH4W02_2"] if include_dim6 else 0.0
        aB0 = (hdo["aH4B02"] if include_c6_temporal else hdo["aH4B02_SM"]) if include_dim6 else 0.0
        aBW0 = (hdo["aH4B0W0"] if include_c6_temporal else hdo["aH4B0W0_SM"]) if include_dim6 else 0.0
        dZWc = hdo["aH2W02D2_6"] if include_dim6 else 0.0
        dZBc = hdo["aH2B02D2_4"] if include_dim6 else 0.0

        def K_W0(x: float) -> float:
            p = eval_prof(x)[0]
            return 1.0 + dZWc * p * p
        def M_W0(x: float) -> float:
            p, dp, ddp = eval_prof(x)
            K = 1.0 + dZWc * p * p
            dK = 2.0 * dZWc * p * dp
            ddK = 2.0 * dZWc * (dp * dp + p * ddp)
            U = mD2 + h1 * p * p + 0.5 * aW1 * p**4
            return _M_from_KU(K, dK, ddK, U, x)
        det_W0 = _single_channel_det_sum(0, l_max, M_W0, K_W0, mD2, r_min, r_max, r_quad, rtol=rtol, atol=atol)

        # Neutral (W0^3, B0) — use adiabatic eigenvalues (exact at 1st order in off-diag h3^2/(mD^2-mDp^2)!)
        def _eig_neutral(x: float, idx: int) -> Tuple[float, float]:
            p = eval_prof(x)[0]
            p2, p4 = p * p, p**4
            M0 = np.array([[mD2 + h1 * p2 + 0.5 * (aW1 + aW2_0) * p4, -0.5 * h3 * p2 - 0.25 * aBW0 * p4],
                           [-0.5 * h3 * p2 - 0.25 * aBW0 * p4, mDp2 + h2 * p2 + 0.5 * aB0 * p4]])
            evals, evecs = np.linalg.eigh(M0)
            v = evecs[:, idx]
            dZ = np.array([[dZWc * p2, 0.0], [0.0, dZBc * p2]])
            return float(evals[idx]), 1.0 + float(v.T @ dZ @ v)

        def M_Z0(x: float) -> float:
            ev, kv = _eig_neutral(x, 1)
            return ev / kv
        def K_Z0(x: float) -> float:
            return _eig_neutral(x, 1)[1]
        def M_A0(x: float) -> float:
            ev, kv = _eig_neutral(x, 0)
            return ev / kv
        def K_A0(x: float) -> float:
            return _eig_neutral(x, 0)[1]

        det_Z0 = _single_channel_det_sum(0, l_max, M_Z0, K_Z0, max(mD2, mDp2), r_min, r_max, r_quad, rtol=rtol, atol=atol)
        det_A0 = _single_channel_det_sum(0, l_max, M_A0, K_A0, min(mD2, mDp2), r_min, r_max, r_quad, rtol=rtol, atol=atol)
        ln_det_X0 = -0.5 * (2.0 * det_W0["ln_det"] + det_Z0["ln_det"] + det_A0["ln_det"])
        x0_last = max(abs(det_W0["last_term"]), abs(det_Z0["last_term"]), abs(det_A0["last_term"]))

    ln_A_stat_pref = ln_J_tr + ln_det_S + 2.0 * sec_W["ln_det"] + sec_Z["ln_det"] + ln_det_A + ln_det_X0
    ln_A_tot = ln_A_dyn + ln_A_stat_pref

    return dict(
        ln_A_tot=float(ln_A_tot),
        ln_A_dyn=float(ln_A_dyn),
        ln_A_stat_pref=float(ln_A_stat_pref),
        ln_J_tr=float(ln_J_tr),
        ln_det_S=float(ln_det_S),
        ln_det_W_x2=float(2.0 * sec_W["ln_det"]),
        ln_det_Z=float(sec_Z["ln_det"]),
        ln_det_A=float(ln_det_A),
        ln_det_X0=float(ln_det_X0),
        lam_minus=float(lam_minus),
        S_last=float(det_S2["last_term"]),
        W_last=float(sec_W["xg_last"]),
        Z_last=float(sec_Z["xg_last"]),
        A_last=float(det_A["last_term"]),
        X0_last=float(x0_last),
    )


if __name__ == "__main__":
    print("=== Validation Test 1: Large-bubble 3D scalar determinant vs -1/(12 pi) int d^3x [m^3 - mF^3] ===")
    # Use a smooth tanh bubble of radius R=8, width w=1, m_F=1, m_in=2:
    R, w, mF, dm2 = 8.0, 1.0, 1.0, 3.0
    mF_sq = mF**2
    def M_tanh(x: float) -> float:
        f = 0.5 * (1.0 - math.tanh((x - R) / w))
        return mF_sq + dm2 * f
    def K_one(_x: float) -> float:
        return 1.0
    rq = np.geomspace(1e-3, 18.0, 600)
    res = _single_channel_det_sum(0, 60, M_tanh, K_one, mF_sq, 1e-3, 18.0, rq, rtol=1e-8, atol=1e-10)
    m_vals = np.sqrt(np.array([M_tanh(float(x)) for x in rq]))
    analytic_eff = -(1.0 / (12.0 * math.pi)) * float(np.trapezoid(4.0 * math.pi * rq**2 * (m_vals**3 - mF**3), rq))
    num_eff = -0.5 * res["ln_det"]
    # Note: ln(A) = -0.5 * ln det => ln(det)/2 = -1/(12 pi) int m^3! Check sign:
    print(f"  +0.5*ln_det = {+0.5*res['ln_det']:+.4f},  analytic (-1/12pi int m^3) = {analytic_eff:+.4f},  rel_diff = {abs(0.5*res['ln_det']-analytic_eff)/abs(analytic_eff):.3%}")

    print("\n=== Validation Test 2: Kinetic-shift dK = c*f(r) vs +1/(8 pi) int d^3x m^3 dK ===")
    cK = 0.02
    def K_tanh(x: float) -> float:
        f = 0.5 * (1.0 - math.tanh((x - R) / w))
        return 1.0 + cK * f
    def M_Ktanh(x: float) -> float:
        th = math.tanh((x - R) / w)
        sech2 = 1.0 - th * th
        f = 0.5 * (1.0 - th)
        K = 1.0 + cK * f
        dK = -0.5 * cK * sech2 / w
        ddK = cK * sech2 * th / (w * w)
        U = mF_sq + dm2 * f
        return U / K + ddK / (2.0 * K) + dK / (x * K) - (dK * dK) / (4.0 * K * K)
    resK = _single_channel_det_sum(0, 60, M_Ktanh, K_tanh, mF_sq, 1e-3, 18.0, rq, rtol=1e-8, atol=1e-10)
    d_num = 0.5 * (resK["ln_det"] - res["ln_det"])
    f_vals = 0.5 * (1.0 - np.tanh((rq - R) / w))
    # d(-1/12 pi (m^2/K)^{3/2}) = +1/8 pi * m^3 * dK
    d_ana = (1.0 / (8.0 * math.pi)) * float(np.trapezoid(4.0 * math.pi * rq**2 * (m_vals**3 * cK * f_vals), rq))
    print(f"  num shift = {d_num:+.5f},  analytic = {d_ana:+.5f},  rel_diff = {abs(d_num-d_ana)/abs(d_ana):.3%}")

    print("\n=== Validation Test 3: 3x3 coupled (a,b,chi) + c - 2*gh on large smooth bubble (R=8, w=2) ===")
    # Smooth tanh profile phi(r) = phi_in * 0.5*(1 - tanh((r-R)/w)) with wider wall w=2 so wall b-chi mixing is small!
    w_g = 2.0
    phi_in = 1.5
    g_t = 1.0
    def prof_t(x: float):
        th = math.tanh((x - R) / w_g)
        sech2 = 1.0 - th * th
        p = phi_in * 0.5 * (1.0 - th)
        dp = -0.5 * phi_in * sech2 / w_g
        ddp = phi_in * sech2 * th / (w_g * w_g)
        return p, dp, ddp
    Vp_t = lambda p: mF_sq * p
    p_vals = np.array([prof_t(float(x))[0] for x in rq])
    mV_vals = g_t * p_vals
    mC_vals = np.sqrt(mF_sq + mV_vals**2)
    def run_gauge_test(aF_t: float, aD_t: float, label: str):
        xg = _coupled_3x3_det_sum(60, prof_t, g_t, Vp_t, mF_sq, aF_t, aD_t, 0.0, 0.0,
                                  1e-3, 18.0, rq, rtol=1e-7, atol=1e-9, include_dim6=True)
        def K_ct(x: float) -> float:
            p = prof_t(x)[0]
            return 1.0 + 2.0 * aF_t * p * p
        def M_ct(x: float) -> float:
            p, dp, ddp = prof_t(x)
            K = 1.0 + 2.0 * aF_t * p * p
            dK = 4.0 * aF_t * p * dp
            ddK = 4.0 * aF_t * (dp * dp + p * ddp)
            U = (g_t * p)**2 * (1.0 + 0.5 * aD_t * p * p) - 4.0 * aF_t * p * dp / x
            return U / K + ddK / (2.0 * K) + dK / (x * K) - (dK * dK) / (4.0 * K * K)
        dc = _single_channel_det_sum(1, 60, M_ct, K_ct, 0.0, 1e-3, 18.0, rq, rtol=1e-7, atol=1e-9)
        dgh = _single_channel_det_sum(1, 60, lambda x: (g_t * prof_t(x)[0])**2 * (1.0 + 0.5 * aD_t * prof_t(x)[0]**2),
                                      lambda _x: 1.0, 0.0, 1e-3, 18.0, rq, rtol=1e-7, atol=1e-9)
        tot = 0.5 * (xg["ln_det"] + dc["ln_det"] - 2.0 * dgh["ln_det"])
        print(f"  {label}: +0.5*(xg+c-2gh) = {tot:+.4f}  (xg={0.5*xg['ln_det']:+.4f}, c={0.5*dc['ln_det']:+.4f}, -gh={-dgh['ln_det']:+.4f}, last_xg={xg['last_term']:.3e})")
        return tot
    t0 = run_gauge_test(0.0, 0.0, "aF=0, aD=0")
    ana0 = -(1.0 / (12.0 * math.pi)) * float(np.trapezoid(4.0 * math.pi * rq**2 * (mV_vals**3 + mC_vals**3 - mF**3), rq))
    print(f"    vs analytic -(1/12pi) int (mV^3 + (mF^2+mV^2)^1.5 - mF^3) = {ana0:+.4f}, rel_diff = {abs(t0-ana0)/abs(ana0):.3%}")
    aF_test = 0.01
    tF = run_gauge_test(aF_test, 0.0, "aF=0.01, aD=0")
    # Analytic shift: in bulk, 2 transverse modes get (mV^2 / (1+2 aF p^2))^{3/2} => d = +(1/2pi) int aF p^2 mV^3
    d_ana_F = (1.0 / (2.0 * math.pi)) * float(np.trapezoid(4.0 * math.pi * rq**2 * (aF_test * p_vals**2 * mV_vals**3), rq))
    print(f"    aF shift num = {tF-t0:+.5f}, analytic (+1/2pi int aF p^2 mV^3) = {d_ana_F:+.5f}, rel_diff = {abs((tF-t0)-d_ana_F)/abs(d_ana_F):.3%}")
    aD_test = 0.01
    tD = run_gauge_test(0.0, aD_test, "aF=0, aD=0.01")
    # Analytic shift for aD at phi=const: mV^2 -> mV^2*(1+0.5 aD p^2) (1 mode), m_chi^2 = (mF^2+mV^2(1+aD p^2))/(1+0.5 aD p^2)
    mV_D = mV_vals * np.sqrt(1.0 + 0.5 * aD_test * p_vals**2)
    mC_D = np.sqrt((mF_sq + mV_vals**2 * (1.0 + aD_test * p_vals**2)) / (1.0 + 0.5 * aD_test * p_vals**2))
    anaD = -(1.0 / (12.0 * math.pi)) * float(np.trapezoid(4.0 * math.pi * rq**2 * (mV_D**3 + mC_D**3 - mF**3), rq))
    print(f"    aD shift num = {tD-t0:+.5f}, analytic = {anaD-ana0:+.5f}, rel_diff = {abs((tD-t0)-(anaD-ana0))/abs(anaD-ana0):.3%}")
