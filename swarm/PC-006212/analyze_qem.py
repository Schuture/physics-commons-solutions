#!/usr/bin/env python3
"""Complete exact & numerical analysis for PC-006212:
Damage-suppressed continuous grayscale imaging in interaction-free QEM.

Reproduces all theorems, limiting-case checks, adversarial tests of Theorem 1,
convergence tables, protocol comparisons, and the phase diagram data/figure.
"""
import json
import math
import os
import numpy as np
import sympy as sp
import cvxpy as cp
from scipy.optimize import minimize, brentq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT_DIR = os.path.dirname(os.path.abspath(__file__))


def D_QL_mat(T):
    return np.diag([math.sqrt(T) * (1.0 - T), (1.0 - T) / (2.0 * math.sqrt(T))])


def normalized_K(T, sTT, spp, rho):
    sTp = rho * math.sqrt(sTT * spp)
    Sig = np.array([[sTT, sTp], [sTp, spp]], dtype=np.float64)
    DQL = D_QL_mat(T)
    return DQL @ np.linalg.inv(Sig) @ DQL


def K_to_bloch(Kt):
    tr = np.trace(Kt)
    ku = (Kt[0, 0] - Kt[1, 1]) / tr
    kv = 2.0 * Kt[0, 1] / tr
    return tr, ku, kv


def exact_1pass_ratio(T, ku, kv):
    """Exact closed-form D_1pass / D_LB and optimal dual direction z11*."""
    if (ku - T) ** 2 + kv ** 2 <= (1.0 - T) ** 2 + 1e-15:
        return 1.0, None
    b = 2.0 - T - T * ku
    disc = max(0.0, b * b - 4.0 * (1.0 - T) * (1.0 - ku * ku - kv * kv))
    mu = (b + math.sqrt(disc)) / (4.0 * (1.0 - T))
    denom = mu * (2.0 - T) - 1.0
    z11 = (2.0 * mu * (1.0 - T) - (1.0 - ku)) / (2.0 * denom)
    return mu, z11


def fixed_m_params(m, T):
    Rm = m * m * (T ** (m - 1)) * ((1.0 - T) ** 2) / (1.0 - T ** m)
    cm = m * m * (T ** (2 * m - 1)) * ((1.0 - T) ** 2) / ((1.0 - T ** m) ** 2)
    return cm, Rm


def ctrl_m_geom_params(m, T):
    Rm = 1.0 - T ** m
    cm = (m * m * (T ** (2 * m - 1)) * ((1.0 - T) ** 2)) / ((1.0 - T ** m) ** 2)
    return cm, Rm


def alpha_m(m, T):
    cm, Rm = fixed_m_params(m, T)
    return (Rm - (1.0 - T)) / (T - cm)


def alpha_2_closed(T):
    return (3.0 * T - 1.0) * (1.0 + T) / (T * (1.0 + 3.0 * T))


def exact_disk_union_dose(Kt, disks):
    """Exact minimum dose over downward-closed convex hull of disks {(c_j, R_j)}."""
    scale = float(np.trace(Kt))
    Kn = Kt / scale
    w = cp.Variable(len(disks), nonneg=True)
    X = [cp.Variable((2, 2), symmetric=True) for _ in disks]
    Gsum = 0
    cons = []
    for j, (cj, Rj) in enumerate(disks):
        cons += [X[j] >> 0, cp.trace(X[j]) <= w[j]]
        Gsum = Gsum + w[j] * np.diag([cj, 0.0]) + Rj * X[j]
    cons += [Gsum >> Kn]
    prob = cp.Problem(cp.Minimize(cp.sum(w)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"SDP status {prob.status}"
    return float(prob.value) * scale


def exact_multimode_unitary_G(m, d_modes, unitaries, povm_vectors, T, phi):
    """Exact simulation of an arbitrary m-pass d-mode single-electron protocol.
    Mode 0 is the sample mode |s>; modes 1..d_modes-1 are lossless reference/ancilla modes.
    Each pass multiplies mode 0 by t = sqrt(T) exp(i phi), leaves modes 1..d-1 unchanged.
    Loss outcome is merged into a single outcome 'loss'.
    Computes Fisher matrix via EXACT analytic differentiation (product rule)."""
    def forward_and_derivs(Tv, phiv):
        t = math.sqrt(Tv) * np.exp(1j * phiv)
        dt_T = np.exp(1j * phiv) / (2.0 * math.sqrt(Tv))
        dt_p = 1j * t
        psi = np.zeros(d_modes, dtype=np.complex128)
        psi[0] = 1.0
        psi = unitaries[0] @ psi
        dpsi_T = np.zeros(d_modes, dtype=np.complex128)
        dpsi_p = np.zeros(d_modes, dtype=np.complex128)
        for k in range(m):
            # Apply sample channel K_0 = diag(t, 1, ..., 1)
            new_psi = psi.copy()
            new_dT = dpsi_T.copy()
            new_dp = dpsi_p.copy()
            new_psi[0] = t * psi[0]
            new_dT[0] = dt_T * psi[0] + t * dpsi_T[0]
            new_dp[0] = dt_p * psi[0] + t * dpsi_p[0]
            psi = unitaries[k + 1] @ new_psi
            dpsi_T = unitaries[k + 1] @ new_dT
            dpsi_p = unitaries[k + 1] @ new_dp
        return psi, dpsi_T, dpsi_p

    psi, dpsi_T, dpsi_p = forward_and_derivs(T, phi)
    S = float(np.real(np.vdot(psi, psi)))
    d_loss = 1.0 - S
    if d_loss <= 1e-15:
        return None
    dd_T = -2.0 * float(np.real(np.vdot(psi, dpsi_T)))
    dd_p = -2.0 * float(np.real(np.vdot(psi, dpsi_p)))
    F = np.outer([dd_T, dd_p], [dd_T, dd_p]) / d_loss
    for w in povm_vectors:
        z = np.vdot(w, psi)
        p = float(np.abs(z) ** 2)
        if p > 1e-15:
            dp_T = 2.0 * float(np.real(np.conj(z) * np.vdot(w, dpsi_T)))
            dp_p = 2.0 * float(np.real(np.conj(z) * np.vdot(w, dpsi_p)))
            F += np.outer([dp_T, dp_p], [dp_T, dp_p]) / p
    return F / d_loss, d_loss, F


def random_unitary(rng, d):
    Z = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    Q, R = np.linalg.qr(Z)
    diag = np.diag(R)
    ph = diag / np.abs(diag)
    return Q * ph


def exact_2mode_geom_chain(m, eps, gamma, T, phi=0.0):
    """Exact finite-eps unitary realization of Koppell's geometric m-pass chain.
    Pre-pass sample amplitudes in weak-coupling limit are w_j = eps * T^{(m-j)/2} (j=1..m).
    Construct exact 2x2 rotations U_0, ..., U_{m-1} so that starting from |r> = (0, 1)^T,
    at working point (T, phi) the sample amplitude before pass j is eps * T^{(m-j)/2} * e^{i(j-1)phi}
    Wait: simpler! Work in the co-rotating frame at phi_0 = 0 (arbitrary phi_0 shifts beta_k by -phi_0).
    After pass k, sample amp is eps * T^{(m-k)/2} * sqrt(T) = eps * T^{(m-k+1)/2}.
    Desired before pass k+1 is eps * T^{(m-k-1)/2} = (desired) > (surviving)!
    So U_k mixes (small!) reference amplitude into sample mode so c_{k+1} = eps * T^{(m-k-1)/2}."""
    # Exact state tracking: psi = [s, r]
    # Before pass 1: s_1 = eps * T^{(m-1)/2}, r_1 = sqrt(1 - s_1^2)
    s_target = [eps * (T ** ((m - 1 - j) / 2.0)) for j in range(m)]
    assert max(s_target) < 0.999, "eps too large"
    U_list = []
    # U_0: [1, 0] -> [s_target[0], sqrt(1 - s_target[0]^2)]
    th0 = math.acos(s_target[0])
    # Wait: start state is [1, 0], we want [s_target[0], sqrt(1 - s_target[0]^2)]
    c0, sn0 = s_target[0], math.sqrt(1.0 - s_target[0] ** 2)
    U_list.append(np.array([[c0, -sn0], [sn0, c0]], dtype=np.complex128))
    # Track exact state at working point (T, phi) to choose exact rotation angles U_1..U_{m-1}
    psi = U_list[0] @ np.array([1.0, 0.0], dtype=np.complex128)
    t0 = math.sqrt(T) * np.exp(1j * phi)
    for k in range(m - 1):
        psi[0] *= t0
        # Rotate psi = [a, b] (real after removing phase e^{i phi} from mode 0? Actually shift phase of s by -phi!)
        # Phase-compensation unitary P = diag(e^{-i phi}, 1) keeps a real positive!
        a_abs = abs(psi[0])
        b_abs = abs(psi[1])
        ph_a = np.angle(psi[0]) if a_abs > 0 else 0.0
        ph_b = np.angle(psi[1]) if b_abs > 0 else 0.0
        norm = math.hypot(a_abs, b_abs)
        # We want new_s = s_target[k+1] (<= norm)
        st_next = s_target[k + 1]
        assert st_next <= norm * (1.0 - 1e-12), f"Infeasible at k={k}: st={st_next}, norm={norm}"
        ang_cur = math.atan2(a_abs, b_abs)
        ang_new = math.asin(st_next / norm)
        dth = ang_new - ang_cur
        # Rotation R(dth) on [s, r] after canceling phases
        P = np.diag([np.exp(-1j * ph_a), np.exp(-1j * ph_b)])
        R = np.array([[math.cos(dth), math.sin(dth)],
                      [-math.sin(dth), math.cos(dth)]], dtype=np.complex128)
        Uk = R @ P
        U_list.append(Uk)
        psi = Uk @ psi
    # Final pass m: psi[0] gets multiplied by t0; cancel phase e^{-i phi} and measure along Bloch angle gamma
    psi[0] *= t0
    ph_a = np.angle(psi[0])
    ph_b = np.angle(psi[1])
    P_end = np.diag([np.exp(-1j * ph_a), np.exp(-1j * ph_b)])
    psi_r = P_end @ psi
    S = float(np.real(np.vdot(psi_r, psi_r)))
    npsi = psi_r / math.sqrt(S)
    # Real state [sin(th/2), cos(th/2)] -> e_theta = [cos(th/2), -sin(th/2)], e_phi = [i cos(th/2), -i sin(th/2)]
    # Wait: derivative wrt phi multiplies mode 0 by i -> tangent vector proportional to [i*npsi[0], 0] - <npsi|...>*npsi
    # Since npsi is real, e_th = [npsi[1], -npsi[0]] is orthogonal real; e_ph = 1j * e_th is orthogonal imaginary!
    e_th = np.array([npsi[1], -npsi[0]], dtype=np.complex128)
    e_ph = 1j * e_th
    # Readout axis in Bloch tangent plane: (npsi +/- (cos(gamma)*e_th + sin(gamma)*e_ph)) / sqrt(2)
    e_gam = math.cos(gamma) * e_th + math.sin(gamma) * e_ph
    w_plus = (npsi + e_gam) / math.sqrt(2.0)
    w_minus = (npsi - e_gam) / math.sqrt(2.0)
    U_list.append(P_end)
    G, d_loss, F = exact_multimode_unitary_G(m, 2, U_list, [w_plus, w_minus], T, phi)
    return G, d_loss, F


def exact_2mode_weak_precursor(s_ratio, eps, gamma, T, phi=0.0):
    """Exact finite-eps unitary realization of m=2 with w = [1, s_ratio] (s_ratio >= 1/sqrt(T) or any > 0)."""
    # s_target = [eps, eps * s_ratio]
    s1 = eps
    s2 = eps * s_ratio
    assert s2 < 0.99
    c0, sn0 = s1, math.sqrt(1.0 - s1 * s1)
    U0 = np.array([[c0, -sn0], [sn0, c0]], dtype=np.complex128)
    psi = U0 @ np.array([1.0, 0.0], dtype=np.complex128)
    t0 = math.sqrt(T) * np.exp(1j * phi)
    psi[0] *= t0
    a_abs, b_abs = abs(psi[0]), abs(psi[1])
    ph_a, ph_b = np.angle(psi[0]), np.angle(psi[1])
    norm = math.hypot(a_abs, b_abs)
    ang_cur = math.atan2(a_abs, b_abs)
    ang_new = math.asin(s2 / norm)
    dth = ang_new - ang_cur
    P = np.diag([np.exp(-1j * ph_a), np.exp(-1j * ph_b)])
    R = np.array([[math.cos(dth), math.sin(dth)],
                  [-math.sin(dth), math.cos(dth)]], dtype=np.complex128)
    U1 = R @ P
    psi = U1 @ psi
    psi[0] *= t0
    P_end = np.diag([np.exp(-1j * np.angle(psi[0])), np.exp(-1j * np.angle(psi[1]))])
    psi_r = P_end @ psi
    npsi = psi_r / np.linalg.norm(psi_r)
    e_th = np.array([npsi[1], -npsi[0]], dtype=np.complex128)
    e_ph = 1j * e_th
    e_gam = math.cos(gamma) * e_th + math.sin(gamma) * e_ph
    w_plus = (npsi + e_gam) / math.sqrt(2.0)
    w_minus = (npsi - e_gam) / math.sqrt(2.0)
    G, d_loss, F = exact_multimode_unitary_G(2, 2, [U0, U1, P_end], [w_plus, w_minus], T, phi)
    return G, d_loss, F


def exact_2mode_fixed_m(m, p, gamma, T, phi=0.0):
    """Exact finite-p realization of fixed uniform m-pass (U_1 = ... = U_{m-1} = I)."""
    U0 = np.array([[math.sqrt(p), -math.sqrt(1.0 - p)],
                   [math.sqrt(1.0 - p), math.sqrt(p)]], dtype=np.complex128)
    U_list = [U0] + [np.eye(2, dtype=np.complex128) for _ in range(m - 1)]
    psi = np.array([math.sqrt(p) * (T ** (m / 2.0)) * np.exp(1j * m * phi),
                    math.sqrt(1.0 - p)], dtype=np.complex128)
    P_end = np.diag([np.exp(-1j * np.angle(psi[0])), np.exp(-1j * np.angle(psi[1]))])
    psi_r = P_end @ psi
    npsi = psi_r / np.linalg.norm(psi_r)
    e_th = np.array([npsi[1], -npsi[0]], dtype=np.complex128)
    e_ph = 1j * e_th
    e_gam = math.cos(gamma) * e_th + math.sin(gamma) * e_ph
    w_plus = (npsi + e_gam) / math.sqrt(2.0)
    w_minus = (npsi - e_gam) / math.sqrt(2.0)
    U_list.append(P_end)
    G, d_loss, F = exact_multimode_unitary_G(m, 2, U_list, [w_plus, w_minus], T, phi)
    return G, d_loss, F


def exact_2mode_complex_m2(s_ratio, beta1, eps, gamma, T, phi=0.0):
    """Exact finite-eps m=2 with complex w = [1, s_ratio * exp(i * beta1)].
    At working point (T, phi), pass 1 sends eps * sqrt(T) * e^{i phi} in mode 0
    and sqrt(1 - eps^2) in mode 1. We apply a FIXED (T, phi)-independent unitary U1
    that adds eps * delta2 (where delta2 = s_ratio * e^{i beta1} - sqrt(T)) from mode 1
    into mode 0, so that right before pass 2, mode 0 is eps * s_ratio * e^{i beta1}
    (up to O(eps^3)) and its derivative wrt (T, phi) matches w(T, phi) = [1, delta2 + sqrt(T) e^{i phi}]!"""
    s1 = eps
    c0, sn0 = s1, math.sqrt(1.0 - s1 * s1)
    U0 = np.array([[c0, -sn0], [sn0, c0]], dtype=np.complex128)
    # Remove working-point phase phi on mode 0 right after pass 1 (fixed phase plate -phi)
    # so pass-1 amplitude is eps * sqrt(T) (real) at working point (T, phi).
    P1 = np.diag([np.exp(-1j * phi), 1.0])
    # Desired added amplitude from mode 1 into mode 0: eps * delta2 (remember mode 1 after U0 has +sn0, not -sn0!)
    # Check: U0 @ [1, 0] = [s1, sn0]. Mode 1 has +sn0 > 0.
    delta2 = s_ratio * np.exp(1j * beta1) - math.sqrt(T)
    sin_th = eps * abs(delta2) / sn0
    assert sin_th < 0.99, f"eps too large for delta2={delta2}"
    cos_th = math.sqrt(1.0 - sin_th * sin_th)
    ph_d = np.angle(delta2)
    # R puts sin_th * e^{i ph_d} * mode1 + cos_th * mode0 into mode 0:
    R = np.array([[cos_th, sin_th * np.exp(1j * ph_d)],
                  [-sin_th * np.exp(-1j * ph_d), cos_th]], dtype=np.complex128)
    U1 = R @ P1
    assert np.allclose(U1 @ U1.conj().T, np.eye(2), atol=1e-13)
    # Evaluate working-point state after pass 2 to orient exit readout along Bloch angle gamma
    psi = U0 @ np.array([1.0, 0.0], dtype=np.complex128)
    t0 = math.sqrt(T) * np.exp(1j * phi)
    psi[0] *= t0
    psi2 = U1 @ psi
    psi2[0] *= t0
    P_end = np.diag([np.exp(-1j * np.angle(psi2[0])), np.exp(-1j * np.angle(psi2[1]))])
    psi_r = P_end @ psi2
    npsi = psi_r / np.linalg.norm(psi_r)
    e_th = np.array([npsi[1], -npsi[0]], dtype=np.complex128)
    e_ph = 1j * e_th
    # Note: for complex w, v^T w has a phase alpha; in exact weak formula gamma is relative to arg(v^T w)!
    # Align gamma directly to arg(v^T w) = arg(sqrt(T) + s_ratio * e^{i beta1})
    alpha_vw = np.angle(math.sqrt(T) + s_ratio * np.exp(1j * beta1))
    # Rotate e_th, e_ph? Actually P_end already aligned npsi[0] real positive, and npsi[0] ~ eps*(sqrt(T) + s*e^{i beta1})*sqrt(T)!
    # So d(psi_r[0])/dT has phase arg(v^T w) - alpha_vw = 0? Let's check: d(psi2[0])/dT / psi2[0] has complex phase!
    # Therefore optimize gamma_loc over a quick grid or pass alpha_vw! Actually exact readout angle in tangent plane:
    # Let's match exact derivative of psi_r[0] wrt (T, phi) at working point:
    # d(psi2[0])/dT = (sqrt(T) + w2) / (2 sqrt(T)) * eps, phase differs from arg(w2) by arg(sqrt(T) + w2) - arg(w2)!
    # So shifting e_th by phase (arg(sqrt(T) + w2) - arg(w2)) recovers exact gamma alignment!
    shift = np.angle(math.sqrt(T) + s_ratio * np.exp(1j * beta1)) - beta1
    e_th_al = e_th * np.exp(1j * shift)
    e_ph_al = 1j * e_th_al
    e_gam = math.cos(gamma) * e_th_al + math.sin(gamma) * e_ph_al
    w_plus = (npsi + e_gam) / math.sqrt(2.0)
    w_minus = (npsi - e_gam) / math.sqrt(2.0)
    G, d_loss, F = exact_multimode_unitary_G(2, 2, [U0, U1, P_end], [w_plus, w_minus], T, phi)
    return G, d_loss, F


def run_symbolic_checks():
    T, s, eta, p, sTT, spp, rho = sp.symbols("T s eta p sTT spp rho", positive=True, real=True)
    rho = sp.symbols("rho", real=True)
    # 1. Single-pass exact decomposition
    lam = p * T / (1 - p * (1 - T))
    lhs_11 = 1 / ((1 - T) ** 2 * (1 - p * (1 - T))) + (1 - p) / (T * (1 - T) * (1 - p * (1 - T)))
    # Check at a=1, b=0 -> 1/(T(1-T)^2)
    assert sp.simplify(lhs_11 - 1 / (T * (1 - T) ** 2)) == 0
    lhs_11_g0 = 1 / ((1 - T) ** 2 * (1 - p * (1 - T)))
    rhs_11_g0 = lam / (T * (1 - T) ** 2) + (1 - lam) / ((1 - T) ** 2)
    assert sp.simplify(lhs_11_g0 - rhs_11_g0) == 0
    assert sp.simplify((1 - p) / (1 - p * (1 - T)) - (1 - lam)) == 0

    # 2. Single-pass exact disk condition & D_LB
    sTp = rho * sp.sqrt(sTT * spp)
    DQL = sp.Matrix([[sp.sqrt(T) * (1 - T), 0], [0, (1 - T) / (2 * sp.sqrt(T))]])
    Sig = sp.Matrix([[sTT, sTp], [sTp, spp]])
    Kt = DQL * Sig.inv() * DQL
    k11, k12, k22 = Kt[0, 0], Kt[0, 1], Kt[1, 1]
    cond = sp.factor(k22 * ((1 - T) * k11 - T * k22) - k12 ** 2)
    expected_cond_num = 4 * T * (1 - T - rho ** 2) * spp - sTT
    ratio_cond = sp.simplify(cond / ((1 - T) ** 4 * expected_cond_num / (16 * T * sTT * spp ** 2 * (1 - rho ** 2) ** 2)))
    assert ratio_cond == 1, f"ratio_cond={ratio_cond}"
    trK = sp.simplify(Kt.trace())
    expected_trK = (1 - T) ** 2 * (sTT + 4 * T ** 2 * spp) / (4 * T * sTT * spp * (1 - rho ** 2))
    assert sp.simplify(trK - expected_trK) == 0

    # 3. m=2 weak-coupling controlled identity
    R2_s = (1 - T) * (sp.sqrt(T) + s) ** 2 / (1 + s ** 2)
    g0_s = (1 + s ** 2 - (1 - T) / sp.sqrt(T) * s) / ((1 - T) * (1 + s ** 2))
    c2_s = T * (1 - T) ** 2 * g0_s ** 2
    assert sp.simplify(1 - c2_s - R2_s - (1 - T) ** 2 / (1 + s ** 2) ** 2) == 0

    # Verify the slope identity: R2 - (1-T) = (T - c2) - (1-T)^2/(1+s^2)^2
    # => alpha(s) = 1 - (1-T)^2 / ((1+s^2)^2 * (T - c2(s)))
    # At s -> inf, T - c2(s) ~ 2*sqrt(T)*(1-T)/s, so 1 - alpha(s) ~ (1-T) / (2*sqrt(T)*s^3) -> 0!
    slope_gap = sp.simplify(1 - (R2_s - (1 - T)) / (T - c2_s))
    slope_gap_series = sp.series(slope_gap.subs(s, 1 / eta), eta, 0, 5)

    # 4. m=2 fixed (uncontrolled) alpha_2(T)
    R2_f = 4 * T * (1 - T) / (1 + T)
    c2_f = 4 * T ** 3 / (1 + T) ** 2
    a2 = sp.simplify((R2_f - (1 - T)) / (T - c2_f))
    a2_expected = (3 * T - 1) * (1 + T) / (T * (1 + 3 * T))
    assert sp.simplify(a2 - a2_expected) == 0
    assert sp.simplify(1 - a2_expected - (1 - T) / (T * (1 + 3 * T))) == 0

    # 5. Pure T & pure phi limits of G_QL
    G_QL_TT = 1 / (T * (1 - T) ** 2)
    G_QL_pp = 4 * T / (1 - T) ** 2
    # Pure T: spp -> inf, rho=0
    assert sp.simplify(sp.limit(expected_trK.subs(rho, 0), spp, sp.oo) - 1 / (sTT * G_QL_TT)) == 0
    # Pure phi: sTT -> inf, rho=0
    assert sp.simplify(sp.limit(expected_trK.subs(rho, 0), sTT, sp.oo) - 1 / (spp * G_QL_pp)) == 0

    # 6. Analytic dominance proof polynomials for alpha_m(T) < alpha_2(T) (m=3,4)
    # Need: 4*T*(S_m^2 - m^2*T^{m-1}) - m^2*T^{m-1}*(1-T)*(1-T^{m-1}) > 0 on T in (1/3, 1).
    S3 = 1 + T + T ** 2
    p3 = sp.factor(4 * T * (S3 ** 2 - 9 * T ** 2) - 9 * T ** 2 * (1 - T) * (1 - T ** 2))
    # p3 = T*(1-T)^2*(4 + 7*T - 5*T^2), strictly > 0 on [0, 1]!
    assert sp.simplify(p3 - T * (1 - T) ** 2 * (4 + 7 * T - 5 * T ** 2)) == 0
    S4 = 1 + T + T ** 2 + T ** 3
    p4 = sp.factor(4 * T * (S4 ** 2 - 16 * T ** 3) - 16 * T ** 3 * (1 - T) * (1 - T ** 3))
    # Check positivity of p4 / (T*(1-T)^2) on [1/3, 1]
    q4 = sp.simplify(p4 / (T * (1 - T) ** 2))
    q4_fn = sp.lambdify(T, q4, "numpy")
    q4_min = float(np.min(q4_fn(np.linspace(1.0 / 3.0, 1.0, 2000))))
    assert q4_min > 0.0, f"q4_min={q4_min}"
    # Check Sturm / shifted polynomial: q4(1/3 + y) coefficients for y >= 0!
    y = sp.symbols("y", positive=True)
    q4_shift = sp.Poly(sp.expand(q4.subs(T, sp.Rational(1, 3) + y)), y)
    # Also check q4(1 - z) or exact Bernstein / rational coefficients on [1/3, 1]:
    q4_coeffs_at_1 = [float(c) for c in sp.Poly(sp.expand(q4), T).all_coeffs()]
    q4_shift_coeffs = [str(c) for c in q4_shift.all_coeffs()]
    # For m >= 5: 2 / log(3) < 2 <= (m+1)/3!
    assert 2.0 / math.log(3.0) < 2.0

    # 7. Independent verification of T -> 1 fixed-m optimal constant h(x) = x^2/(e^x - 1)
    x = sp.symbols("x", positive=True)
    h = x ** 2 / (sp.exp(x) - 1)
    x_opt = float(brentq(lambda xv: 2.0 * (math.exp(xv) - 1.0) - xv * math.exp(xv), 1.0, 2.0))
    h_opt = x_opt ** 2 / (math.exp(x_opt) - 1.0)

    # 7. Single-pass closed form mu_+ check against SDP on 20 random correlated cases
    rng = np.random.default_rng(2026)
    max_sdp_err = 0.0
    for _ in range(20):
        Tv = rng.uniform(0.05, 0.95)
        sTTv = 10.0 ** rng.uniform(-2, 2)
        sppv = 10.0 ** rng.uniform(-2, 2)
        rhov = rng.uniform(-0.9, 0.9)
        Kt_num = normalized_K(Tv, sTTv, sppv, rhov)
        tr_num, ku_num, kv_num = K_to_bloch(Kt_num)
        mu_cf, _ = exact_1pass_ratio(Tv, ku_num, kv_num)
        d_sdp = exact_disk_union_dose(Kt_num, [(Tv, 1.0 - Tv)])
        err = abs(mu_cf * tr_num - d_sdp) / d_sdp
        max_sdp_err = max(max_sdp_err, err)
    assert max_sdp_err < 1e-9, f"Closed-form 1pass mismatch: {max_sdp_err}"

    return {
        "all_sympy_identities_passed": True,
        "m2_slope_gap_series_eta": str(slope_gap_series),
        "p3_factored": str(p3),
        "q4_expr": str(q4),
        "q4_min_on_third_to_one": q4_min,
        "q4_shift_at_third_coeffs": q4_shift_coeffs,
        "two_over_ln3": 2.0 / math.log(3.0),
        "x_opt_fixed": x_opt,
        "h_opt_fixed": h_opt,
        "max_1pass_closed_form_vs_sdp_rel_err": max_sdp_err,
    }


def check_alpha_m_dominance():
    """Verify alpha_m(T) <= alpha_2(T) for all T in (1/3, 1) and m = 3..M(T),
    and max_{m>=2} R_m(T)/(1-T) <= 1 for T in (0, 1/3]."""
    max_excess_alpha = -1.0
    worst_pair = None
    Ts = np.concatenate([np.linspace(0.334, 0.99, 200), [0.995, 0.999]])
    for Tv in Ts:
        a2 = alpha_2_closed(Tv)
        m_max = min(10000, max(50, int(10.0 / (1.0 - Tv))))
        for m in range(3, m_max + 1):
            am = alpha_m(m, Tv)
            excess = am - a2
            if excess > max_excess_alpha:
                max_excess_alpha = excess
                worst_pair = (float(Tv), int(m), float(am), float(a2))
    # Also check ratio at T = 1/3
    max_r_third = max(fixed_m_params(m, 1.0 / 3.0)[1] / (2.0 / 3.0) for m in range(2, 500))
    return {
        "max_alpha_m_minus_alpha_2": float(max_excess_alpha),
        "worst_T_m_am_a2": worst_pair,
        "max_R_over_1mT_at_T_one_third": float(max_r_third),
        "alpha_2_dominates_numerically": bool(max_excess_alpha < 0.0),
    }


def test_theorem_1_adversarial():
    """Adversarial test of Theorem 1: Tr(D_QL F/d D_QL) <= 1 across 200 random
    multi-pass, multi-mode, random-unitary, random-POVM protocols, plus finite-diff check."""
    rng = np.random.default_rng(314159)
    max_tr = 0.0
    max_fd_err = 0.0
    n_tested = 0
    for trial in range(200):
        T = float(rng.uniform(0.03, 0.97))
        phi = float(rng.uniform(0.0, 2.0 * math.pi))
        m = int(rng.choice([1, 2, 3, 5, 8]))
        d = int(rng.choice([2, 3, 4]))
        unitaries = [random_unitary(rng, d) for _ in range(m + 1)]
        # Random rank-1 POVM (either orthonormal basis or overcomplete tight frame of size d+2)
        if trial % 2 == 0:
            V = random_unitary(rng, d)
            povm = [V[:, j] for j in range(d)]
        else:
            k_out = d + 2
            Z = rng.normal(size=(d, k_out)) + 1j * rng.normal(size=(d, k_out))
            # Normalize to tight frame: Z Z^dagger = I_d via (Z Z^dagger)^{-1/2} Z
            evals, evecs = np.linalg.eigh(Z @ Z.conj().T)
            inv_sqrt = evecs @ np.diag(1.0 / np.sqrt(evals)) @ evecs.conj().T
            W = inv_sqrt @ Z
            assert np.allclose(W @ W.conj().T, np.eye(d), atol=1e-12)
            povm = [W[:, j] for j in range(k_out)]
        out = exact_multimode_unitary_G(m, d, unitaries, povm, T, phi)
        if out is None:
            continue
        G, d_loss, _ = out
        DQL = D_QL_mat(T)
        tr_val = float(np.trace(DQL @ G @ DQL))
        max_tr = max(max_tr, tr_val)
        n_tested += 1

        # Independent finite-difference verification on first 15 trials
        if trial < 15:
            def eval_probs(Tv, phiv):
                t = math.sqrt(Tv) * np.exp(1j * phiv)
                psi = np.zeros(d, dtype=np.complex128)
                psi[0] = 1.0
                psi = unitaries[0] @ psi
                for k in range(m):
                    psi[0] *= t
                    psi = unitaries[k + 1] @ psi
                probs = [float(np.abs(np.vdot(w, psi)) ** 2) for w in povm]
                probs.append(1.0 - float(np.real(np.vdot(psi, psi))))
                return np.array(probs)
            hT = 1e-6 * min(T, 1.0 - T)
            hp = 1e-6
            p0 = eval_probs(T, phi)
            dpT = (eval_probs(T + hT, phi) - eval_probs(T - hT, phi)) / (2.0 * hT)
            dpp = (eval_probs(T, phi + hp) - eval_probs(T, phi - hp)) / (2.0 * hp)
            F_fd = np.zeros((2, 2))
            for pk, gT, gp in zip(p0, dpT, dpp):
                if pk > 1e-15:
                    F_fd += np.outer([gT, gp], [gT, gp]) / pk
            G_fd = F_fd / p0[-1]
            err = np.linalg.norm(G - G_fd) / max(1.0, np.linalg.norm(G))
            max_fd_err = max(max_fd_err, float(err))

    # Also test conditional-exit 2-mode instruments (intermediate projective measurement
    # with classical feed-forward unitary dependent on outcome, dilated into 3 modes + measured).
    # Note: a 2-mode projective measurement + feed-forward IS already a special case of 3-mode unitary
    # where mode 2 records the intermediate outcome, so let's also explicitly construct 20 such runs!
    max_tr_cond_exit = 0.0
    for trial in range(20):
        T = float(rng.uniform(0.05, 0.95))
        phi = float(rng.uniform(0.0, 2.0 * math.pi))
        U0 = random_unitary(rng, 2)
        U_meas = random_unitary(rng, 2)
        U_feed_0 = random_unitary(rng, 2)
        U_feed_1 = random_unitary(rng, 2)
        V0 = random_unitary(rng, 2)
        V1 = random_unitary(rng, 2)
        # General Kraus K0, K1 via 4x2 isometry Q (Q^dag Q = I_2)
        Q = random_unitary(rng, 4)[:, :2]
        K0, K1 = Q[:2, :], Q[2:, :]
        def full_probs(Tv, phiv):
            t = math.sqrt(Tv) * np.exp(1j * phiv)
            psi = U0 @ np.array([1.0, 0.0], dtype=np.complex128)
            psi[0] *= t
            b0 = V0 @ (K0 @ psi)
            # branch 1 continues through U_feed_1, pass 2, V1
            b1 = U_feed_1 @ (K1 @ psi)
            b1[0] *= t
            b1 = V1 @ b1
            probs = [abs(b0[0])**2, abs(b0[1])**2, abs(b1[0])**2, abs(b1[1])**2]
            probs.append(1.0 - sum(probs))
            return np.array(probs)
        hT = 1e-6 * min(T, 1.0 - T)
        hp = 1e-6
        p0 = full_probs(T, phi)
        if p0[-1] <= 1e-14:
            continue
        dpT = (full_probs(T + hT, phi) - full_probs(T - hT, phi)) / (2.0 * hT)
        dpp = (full_probs(T, phi + hp) - full_probs(T, phi - hp)) / (2.0 * hp)
        F = np.zeros((2, 2))
        for pk, gT, gp in zip(p0, dpT, dpp):
            if pk > 1e-15:
                F += np.outer([gT, gp], [gT, gp]) / pk
        G = F / p0[-1]
        DQL = D_QL_mat(T)
        max_tr_cond_exit = max(max_tr_cond_exit, float(np.trace(DQL @ G @ DQL)))

    assert max_tr <= 1.0 + 1e-10, f"Theorem 1 violated! max_tr={max_tr}"
    assert max_tr_cond_exit <= 1.0 + 1e-8, f"Theorem 1 violated on cond-exit! {max_tr_cond_exit}"
    assert max_fd_err < 1e-7, f"FD mismatch: {max_fd_err}"
    return {
        "n_random_multipass_tested": n_tested,
        "max_trace_Gtilde_multipass": max_tr,
        "max_trace_Gtilde_cond_exit": max_tr_cond_exit,
        "max_analytic_vs_fd_rel_err": max_fd_err,
    }


def verify_theorem_1_measurement_scope():
    """Exact symbolic & adversarial verification of Theorem 1's measurement scope:
    (1) Symbolic check of the conformal dilation B_k(tau, phi) and its gauge relation
        |Psi_pur> = (P_surv + exp(i*gamma*phi)*Pi_env)|Psi_phys>.
    (2) Explicit m=1 weakly coupled coherent joint-readout counterexample for
        K_1 = sqrt(1-T)|e><s|, achieving Gtilde -> diag(1, T(1-T)) and
        Tr(Gtilde) -> 1 + T(1-T) > 1 (vs Tr(Gtilde^pur) -> 1 for the gauge-transformed
        state |Psi_pur>), plus finite-p convergence and the optimal coherent qutrit basis.
    (3) Exact analytic-derivative tests on 100 random multi-pass, multi-internal-mode
        protocols comparing:
        - Class A: merged loss (holds, <= 1)
        - Class B: pass-number-resolved (and per-pass internal-mode-resolved) loss
          (holds, <= 1, even with arbitrary pass-dependent phases chi_k(T, phi))
        - Class C: block-diagonal [E_x, Pi_env] = 0 for fixed-phase K_1^(k) (holds, <= 1;
          fails under pass-dependent phases chi_k(T, phi))
        - Class D: coherent survival-loss joint POVMs [E_x, Pi_env] != 0 (fails, > 1)
        - Adaptive intermediate-measurement protocols recording (y, loss) (holds, <= 1).
    """
    # --- (1) Symbolic verification of conformal dilation B_k(tau, phi) ---
    tau, phi, tau0, phi0, a0, b0 = sp.symbols("tau phi tau0 phi0 a0 b0", real=True)
    a0, b0 = sp.symbols("a0 b0", positive=True, real=True)  # a0 = sqrt(T0), b0 = sqrt(1-T0)
    T0 = sp.symbols("T0", positive=True, real=True)
    gamma_sym = -a0**2 / b0**2
    e_tau = sp.exp(tau)
    s_loss_tau = sp.sqrt(1 - sp.exp(2 * tau))
    Bk = sp.Matrix([
        [e_tau * sp.exp(sp.I * phi), s_loss_tau * sp.exp(-sp.I * gamma_sym * phi)],
        [s_loss_tau * sp.exp(sp.I * gamma_sym * phi), -e_tau * sp.exp(-sp.I * phi)],
    ])
    # Unitarity check: Bk^H Bk = I (for tau < 0, where s_loss_tau is positive real)
    s_pos = sp.symbols("s_pos", positive=True, real=True)
    Bk_u = Bk.subs(s_loss_tau, s_pos)
    unit_err = sp.simplify((Bk_u.H * Bk_u - sp.eye(2)).subs(s_pos**2, 1 - sp.exp(2 * tau)))
    assert unit_err == sp.zeros(2), f"B_k not unitary: {unit_err}"
    # Cauchy-Riemann, orthogonality, and norm at working point (exp(tau)=a0, sqrt(1-exp(2*tau))=b0)
    col_s = Bk[:, 0]
    subs_wp = [(sp.sqrt(1 - sp.exp(2 * tau)), b0), (sp.exp(2 * tau), a0**2), (sp.exp(tau), a0), (phi, phi0)]
    cs0 = sp.simplify(col_s.subs(subs_wp))
    d_tau_cs = sp.simplify(sp.diff(col_s, tau).subs(subs_wp))
    d_phi_cs = sp.simplify(sp.diff(col_s, phi).subs(subs_wp))
    assert sp.simplify(d_phi_cs - sp.I * d_tau_cs) == sp.zeros(2, 1), "Cauchy-Riemann failed"
    assert sp.simplify((cs0.H * d_tau_cs)[0]) == 0, "Orthogonality failed"
    norm_sq = sp.simplify((d_tau_cs.H * d_tau_cs)[0].subs(b0**2, 1 - a0**2).subs(a0**2, T0))
    assert sp.simplify(norm_sq - T0 / (1 - T0)) == 0, f"Norm identity failed: {norm_sq}"

    # --- (2) Symbolic m=1 coherent joint-readout counterexample ---
    T_s, eps_s, r0_s, dphi_s = sp.symbols("T_s eps_s r0_s dphi_s", positive=True, real=True)
    psi_phys = sp.Matrix([
        r0_s,
        eps_s * sp.sqrt(T_s) * (sp.cos(dphi_s) + sp.I * sp.sin(dphi_s)),
        eps_s * sp.sqrt(1 - T_s),
    ])
    # Same state with the proof's gauge phase exp(i * gamma * dphi) on |e>:
    psi_pur = sp.Matrix([
        r0_s,
        eps_s * sp.sqrt(T_s) * (sp.cos(dphi_s) + sp.I * sp.sin(dphi_s)),
        eps_s * sp.sqrt(1 - T_s) * (sp.cos(gamma_sym * dphi_s) + sp.I * sp.sin(gamma_sym * dphi_s)),
    ])
    v1 = sp.Matrix([0, b0, -a0])
    v1p = sp.Matrix([0, a0, b0])
    r_vec = sp.Matrix([1, 0, 0])
    w1 = (r_vec + v1) / sp.sqrt(2)
    w2 = r_vec / 2 - v1 / 2 + sp.I * v1p / sp.sqrt(2)
    w3 = r_vec / 2 - v1 / 2 - sp.I * v1p / sp.sqrt(2)
    W3 = sp.Matrix.hstack(w1, w2, w3)
    assert sp.simplify((W3.H * W3 - sp.eye(3)).subs(b0**2, 1 - a0**2)) == sp.zeros(3)

    u1p = r_vec / 2 + v1 / sp.sqrt(2)
    u1m = r_vec / 2 - v1 / sp.sqrt(2)
    u2p = r_vec / 2 + sp.I * v1p / sp.sqrt(2)
    u2m = r_vec / 2 - sp.I * v1p / sp.sqrt(2)
    U4 = sp.Matrix.hstack(u1p, u1m, u2p, u2m)
    assert sp.simplify((U4 * U4.H - sp.eye(3)).subs(b0**2, 1 - a0**2)) == sp.zeros(3)

    DQL_s = sp.diag(a0 * b0**2, b0**2 / (2 * a0))

    def eval_Gt_p0(state_vec, meas_vecs):
        F_p0 = sp.zeros(2, 2)
        F_exact = sp.zeros(2, 2)
        subs_step = [(dphi_s, 0), (sp.sqrt(1 - T_s), b0), (sp.sqrt(T_s), a0), (T_s, a0**2)]
        for w in meas_vecs:
            z = (w.H * state_vec)[0]
            dzT_raw = sp.diff(z, T_s)
            dzp_raw = sp.diff(z, dphi_s)
            z0 = sp.expand(z.subs(subs_step))
            dzT = sp.expand(dzT_raw.subs(subs_step))
            dzp = sp.expand(dzp_raw.subs(subs_step))
            zr, zi = z0.as_real_imag()
            dTr, dTi = dzT.as_real_imag()
            dpr, dpi = dzp.as_real_imag()
            px0 = sp.expand(zr**2 + zi**2)
            dpT = sp.expand(2 * (zr * dTr + zi * dTi))
            dpp = sp.expand(2 * (zr * dpr + zi * dpi))
            F_exact += sp.Matrix([[dpT**2, dpT * dpp], [dpT * dpp, dpp**2]]) / px0
            px_lim = px0.subs({eps_s: 0, r0_s: 1})
            dpT_lim = sp.expand(dpT / eps_s).subs({eps_s: 0, r0_s: 1})
            dpp_lim = sp.expand(dpp / eps_s).subs({eps_s: 0, r0_s: 1})
            F_p0 += sp.Matrix([[dpT_lim**2, dpT_lim * dpp_lim], [dpT_lim * dpp_lim, dpp_lim**2]]) / px_lim
        Gt_p0 = sp.Matrix([
            [sp.simplify((DQL_s * (F_p0 / b0**2) * DQL_s)[i, j].subs(b0**2, 1 - a0**2).subs(a0**2, T0)) for j in range(2)]
            for i in range(2)
        ])
        Gt_exact = DQL_s * (F_exact / (eps_s**2 * b0**2)) * DQL_s
        return Gt_p0, Gt_exact

    Gt3_phys_p0, Gt3_phys_exact = eval_Gt_p0(psi_phys, [w1, w2, w3])
    Gt4_phys_p0, _ = eval_Gt_p0(psi_phys, [u1p, u1m, u2p, u2m])
    Gt3_pur_p0, _ = eval_Gt_p0(psi_pur, [w1, w2, w3])
    assert Gt3_phys_p0 == sp.Matrix([[1, 0], [0, T0 * (1 - T0)]]), f"Unexpected Gt3_phys: {Gt3_phys_p0}"
    assert Gt4_phys_p0 == sp.Matrix([[1, 0], [0, T0 * (1 - T0)]]), f"Unexpected Gt4_phys: {Gt4_phys_p0}"
    assert Gt3_pur_p0 == sp.Matrix([[1, 0], [0, 0]]), f"Unexpected Gt3_pur: {Gt3_pur_p0}"

    # Finite-p table for the 3-outcome coherent joint readout + optimal coherent qutrit readout
    counterexample_table = []
    for Tv in [0.2, 0.5, 0.8]:
        av, bv = math.sqrt(Tv), math.sqrt(1.0 - Tv)
        row = {
            "T": Tv,
            "limit_1_plus_T_1mT": 1.0 + Tv * (1.0 - Tv),
            "optimal_coherent_limit": 1.0 - 0.5 * Tv + 0.5 * math.sqrt(Tv * (4.0 - 3.0 * Tv)),
        }
        for pv in [0.1, 0.01, 1e-4, 1e-6]:
            val = float(Gt3_phys_exact.trace().subs({a0: av, b0: bv, eps_s: math.sqrt(pv), r0_s: math.sqrt(1.0 - pv)}))
            row[f"p_{pv}"] = val
        # Numerical check of optimal 3-outcome coherent basis at p=1e-6
        lp = (Tv + math.sqrt(Tv * (4.0 - 3.0 * Tv))) / 2.0
        nu = math.hypot(av * bv, lp)
        up = np.array([0.0, -av * bv / nu, lp / nu], dtype=np.complex128)
        um = np.array([0.0, lp / nu, av * bv / nu], dtype=np.complex128)
        rv = np.array([1.0, 0.0, 0.0], dtype=np.complex128)
        opt_basis = [(rv + up) / math.sqrt(2.0), rv / 2.0 - up / 2.0 + 1j * um / math.sqrt(2.0), rv / 2.0 - up / 2.0 - 1j * um / math.sqrt(2.0)]
        pv = 1e-6
        psi_v = np.array([math.sqrt(1.0 - pv), math.sqrt(pv * Tv), math.sqrt(pv * (1.0 - Tv))], dtype=np.complex128)
        dpsiT = np.array([0.0, math.sqrt(pv) / (2.0 * av), -math.sqrt(pv) / (2.0 * bv)], dtype=np.complex128)
        dpsip = np.array([0.0, 1j * math.sqrt(pv * Tv), 0.0], dtype=np.complex128)
        Fn = np.zeros((2, 2))
        for wv in opt_basis:
            zv = np.vdot(wv, psi_v)
            px = float(abs(zv) ** 2)
            dpT = 2.0 * float(np.real(np.conj(zv) * np.vdot(wv, dpsiT)))
            dpp = 2.0 * float(np.real(np.conj(zv) * np.vdot(wv, dpsip)))
            Fn += np.outer([dpT, dpp], [dpT, dpp]) / px
        row["optimal_coherent_p_1e-6"] = float(np.trace(D_QL_mat(Tv) @ (Fn / (pv * (1.0 - Tv))) @ D_QL_mat(Tv)))
        counterexample_table.append(row)

    # --- (3) Exact analytic-derivative multi-pass, multi-internal-mode tests ---
    def forward_physical_exact(m, d_int, d_ref, unitaries, T, phi, pass_phase_fn=None):
        """Exact analytic propagation of |Psi_phys> in H_surv (dim d_int + d_ref) + H_loss (dim m * d_int).
        Modes 0..d_int-1 are |s> tensor H_int; modes d_int..d_int+d_ref-1 are H_ref.
        Loss at pass k populates slice [d_sys + k*d_int : d_sys + (k+1)*d_int].
        """
        d_sys = d_int + d_ref
        t = math.sqrt(T) * np.exp(1j * phi)
        dt_T = np.exp(1j * phi) / (2.0 * math.sqrt(T))
        dt_p = 1j * t
        sl = math.sqrt(1.0 - T)
        dsl_T = -1.0 / (2.0 * sl)

        psi_sys = np.zeros(d_sys, dtype=np.complex128)
        psi_sys[0] = 1.0
        psi_sys = unitaries[0] @ psi_sys
        dT_sys = np.zeros(d_sys, dtype=np.complex128)
        dp_sys = np.zeros(d_sys, dtype=np.complex128)

        psi_env = np.zeros(m * d_int, dtype=np.complex128)
        dT_env = np.zeros(m * d_int, dtype=np.complex128)
        dp_env = np.zeros(m * d_int, dtype=np.complex128)

        for k in range(m):
            a = psi_sys[:d_int].copy()
            daT = dT_sys[:d_int].copy()
            dap = dp_sys[:d_int].copy()
            if pass_phase_fn is None:
                ph, dph_T, dph_p = 1.0, 0.0, 0.0
            else:
                ang, dang_T, dang_p = pass_phase_fn(k, T, phi)
                ph = np.exp(1j * ang)
                dph_T = 1j * dang_T * ph
                dph_p = 1j * dang_p * ph
            idx0, idx1 = k * d_int, (k + 1) * d_int
            psi_env[idx0:idx1] = sl * ph * a
            dT_env[idx0:idx1] = (dsl_T * ph + sl * dph_T) * a + sl * ph * daT
            dp_env[idx0:idx1] = sl * dph_p * a + sl * ph * dap

            new_psi = psi_sys.copy()
            new_dT = dT_sys.copy()
            new_dp = dp_sys.copy()
            new_psi[:d_int] = t * a
            new_dT[:d_int] = dt_T * a + t * daT
            new_dp[:d_int] = dt_p * a + t * dap
            psi_sys = unitaries[k + 1] @ new_psi
            dT_sys = unitaries[k + 1] @ new_dT
            dp_sys = unitaries[k + 1] @ new_dp

        psi_full = np.concatenate([psi_sys, psi_env])
        dT_full = np.concatenate([dT_sys, dT_env])
        dp_full = np.concatenate([dp_sys, dp_env])
        d_loss = float(np.real(np.vdot(psi_env, psi_env)))
        return psi_full, dT_full, dp_full, d_loss

    def tr_Gtilde_from_projectors(psi0, dT, dp, d_loss, projectors, T):
        F = np.zeros((2, 2))
        for E in projectors:
            px = float(np.real(np.vdot(psi0, E @ psi0)))
            if px > 1e-15:
                dpT = 2.0 * float(np.real(np.vdot(psi0, E @ dT)))
                dpp = 2.0 * float(np.real(np.vdot(psi0, E @ dp)))
                F += np.outer([dpT, dpp], [dpT, dpp]) / px
        DQL = D_QL_mat(T)
        return float(np.trace(DQL @ (F / d_loss) @ DQL))

    rng = np.random.default_rng(202612)
    max_A = max_B = max_B_int = max_C = max_D = 0.0
    max_B_varphase = max_C_varphase = 0.0
    max_fd_err_phys = 0.0
    n_class_D_violations = 0
    n_trials_scope = 100

    for trial in range(n_trials_scope):
        T = float(rng.uniform(0.05, 0.95))
        phi = float(rng.uniform(0.0, 2.0 * math.pi))
        m = int(rng.choice([1, 2, 3, 4]))
        d_int = int(rng.choice([1, 2]))
        d_ref = int(rng.choice([1, 2]))
        d_sys = d_int + d_ref
        d_env = m * d_int
        dim = d_sys + d_env
        unitaries = [random_unitary(rng, d_sys) for _ in range(m + 1)]

        psi0, dT, dp, d_loss = forward_physical_exact(m, d_int, d_ref, unitaries, T, phi)
        if d_loss < 1e-12:
            continue

        # Cross-check exact analytic derivative vs central finite difference on first 15 trials
        if trial < 15:
            hT = 1e-6 * min(T, 1.0 - T)
            hp = 1e-6
            psi_Tp, _, _, _ = forward_physical_exact(m, d_int, d_ref, unitaries, T + hT, phi)
            psi_Tm, _, _, _ = forward_physical_exact(m, d_int, d_ref, unitaries, T - hT, phi)
            psi_pp, _, _, _ = forward_physical_exact(m, d_int, d_ref, unitaries, T, phi + hp)
            psi_pm, _, _, _ = forward_physical_exact(m, d_int, d_ref, unitaries, T, phi - hp)
            dT_fd = (psi_Tp - psi_Tm) / (2.0 * hT)
            dp_fd = (psi_pp - psi_pm) / (2.0 * hp)
            err_T = float(np.linalg.norm(dT - dT_fd) / max(1.0, np.linalg.norm(dT)))
            err_p = float(np.linalg.norm(dp - dp_fd) / max(1.0, np.linalg.norm(dp)))
            max_fd_err_phys = max(max_fd_err_phys, err_T, err_p)

        # Surviving-electron random orthonormal exit basis
        V_surv = random_unitary(rng, d_sys)
        surv_proj = []
        for j in range(d_sys):
            v = np.zeros(dim, dtype=np.complex128)
            v[:d_sys] = V_surv[:, j]
            surv_proj.append(np.outer(v, v.conj()))

        # Class A: merged loss
        E_merged = np.zeros((dim, dim), dtype=np.complex128)
        E_merged[d_sys:, d_sys:] = np.eye(d_env)
        max_A = max(max_A, tr_Gtilde_from_projectors(psi0, dT, dp, d_loss, surv_proj + [E_merged], T))

        # Class B: pass-number-resolved loss (Pi_{e_k} = I_int tensor |e_k><e_k|)
        pass_proj = []
        for k in range(m):
            E = np.zeros((dim, dim), dtype=np.complex128)
            E[d_sys + k * d_int : d_sys + (k + 1) * d_int, d_sys + k * d_int : d_sys + (k + 1) * d_int] = np.eye(d_int)
            pass_proj.append(E)
        max_B = max(max_B, tr_Gtilde_from_projectors(psi0, dT, dp, d_loss, surv_proj + pass_proj, T))

        # Class B-int: pass-number-resolved + random internal-mode readout within each pass k
        pass_int_proj = []
        for k in range(m):
            Vk = random_unitary(rng, d_int)
            for j in range(d_int):
                v = np.zeros(dim, dtype=np.complex128)
                v[d_sys + k * d_int : d_sys + (k + 1) * d_int] = Vk[:, j]
                pass_int_proj.append(np.outer(v, v.conj()))
        max_B_int = max(max_B_int, tr_Gtilde_from_projectors(psi0, dT, dp, d_loss, surv_proj + pass_int_proj, T))

        # Class C: arbitrary block-diagonal POVM [E_x, Pi_env] = 0 (coherent across passes, no surv-loss coherence)
        V_env = random_unitary(rng, d_env)
        env_proj = []
        for j in range(d_env):
            v = np.zeros(dim, dtype=np.complex128)
            v[d_sys:] = V_env[:, j]
            env_proj.append(np.outer(v, v.conj()))
        max_C = max(max_C, tr_Gtilde_from_projectors(psi0, dT, dp, d_loss, surv_proj + env_proj, T))

        # Class D: coherent joint survival-loss POVM [E_x, Pi_env] != 0
        V_full = random_unitary(rng, dim)
        full_proj = [np.outer(V_full[:, j], V_full[:, j].conj()) for j in range(dim)]
        trD = tr_Gtilde_from_projectors(psi0, dT, dp, d_loss, full_proj, T)
        max_D = max(max_D, trD)
        if trD > 1.0 + 1e-6:
            n_class_D_violations += 1

        # Pass-dependent (T, phi)-phase chi_k(T, phi) = (k+1)*(1.3*T + 0.7*phi) on K_1^(k)
        if m >= 2:
            def var_phase(k, Tv, phiv):
                return (k + 1) * (1.3 * Tv + 0.7 * phiv), (k + 1) * 1.3, (k + 1) * 0.7
            psi0v, dTv, dpv, d_lossv = forward_physical_exact(m, d_int, d_ref, unitaries, T, phi, pass_phase_fn=var_phase)
            max_B_varphase = max(max_B_varphase, tr_Gtilde_from_projectors(psi0v, dTv, dpv, d_lossv, surv_proj + pass_proj, T))
            max_C_varphase = max(max_C_varphase, tr_Gtilde_from_projectors(psi0v, dTv, dpv, d_lossv, surv_proj + env_proj, T))

    # Adaptive 2-pass intermediate-measurement protocols recording (y, loss)
    max_adaptive_yloss = 0.0
    for _ in range(40):
        T = float(rng.uniform(0.05, 0.95))
        phi = float(rng.uniform(0.0, 2.0 * math.pi))
        U0 = random_unitary(rng, 2)
        Q = random_unitary(rng, 4)[:, :2]
        M0, M1 = Q[:2, :], Q[2:, :]  # intermediate instrument outcomes y in {0, 1}
        Uf0, Uf1 = random_unitary(rng, 2), random_unitary(rng, 2)
        V0, V1 = random_unitary(rng, 2), random_unitary(rng, 2)

        def adap_probs(Tv, phiv):
            t = math.sqrt(Tv) * np.exp(1j * phiv)
            psi = U0 @ np.array([1.0, 0.0], dtype=np.complex128)
            p_loss1 = (1.0 - Tv) * float(abs(psi[0]) ** 2)
            psi[0] *= t
            # Outcome y=0: feed-forward Uf0, pass 2, exit V0; loss at pass 2 recorded as (y=0, loss2)
            b0 = Uf0 @ (M0 @ psi)
            p_y0_loss2 = (1.0 - Tv) * float(abs(b0[0]) ** 2)
            b0[0] *= t
            b0 = V0 @ b0
            # Outcome y=1: feed-forward Uf1, pass 2, exit V1; loss at pass 2 recorded as (y=1, loss2)
            b1 = Uf1 @ (M1 @ psi)
            p_y1_loss2 = (1.0 - Tv) * float(abs(b1[0]) ** 2)
            b1[0] *= t
            b1 = V1 @ b1
            probs = np.array([
                abs(b0[0])**2, abs(b0[1])**2, abs(b1[0])**2, abs(b1[1])**2,
                p_loss1, p_y0_loss2, p_y1_loss2,
            ], dtype=np.float64)
            return probs, p_loss1 + p_y0_loss2 + p_y1_loss2

        hT = 1e-6 * min(T, 1.0 - T)
        hp = 1e-6
        p0, d0 = adap_probs(T, phi)
        if d0 < 1e-12:
            continue
        dpT = (adap_probs(T + hT, phi)[0] - adap_probs(T - hT, phi)[0]) / (2.0 * hT)
        dpp = (adap_probs(T, phi + hp)[0] - adap_probs(T, phi - hp)[0]) / (2.0 * hp)
        F = np.zeros((2, 2))
        for pk, gT, gp in zip(p0, dpT, dpp):
            if pk > 1e-15:
                F += np.outer([gT, gp], [gT, gp]) / pk
        DQL = D_QL_mat(T)
        max_adaptive_yloss = max(max_adaptive_yloss, float(np.trace(DQL @ (F / d0) @ DQL)))

    # Isolated dark-port (null-outcome p_x(theta_0) = 0) directional-limit check (m=3, d_sys=3, 12 dirs)
    U_dp = [random_unitary(rng, 3) for _ in range(4)]
    T_dp, phi_dp = 0.5, 0.37
    def eval_dp(Tv, phiv):
        t = math.sqrt(Tv) * np.exp(1j * phiv)
        psi = U_dp[0] @ np.array([1.0, 0.0, 0.0], dtype=np.complex128)
        lk = []
        for k in range(3):
            lk.append((1.0 - Tv) * float(abs(psi[0]) ** 2))
            psi[0] *= t
            psi = U_dp[k + 1] @ psi
        return psi, lk
    psi_dp0, _ = eval_dp(T_dp, phi_dp)
    u0_dp = psi_dp0 / np.linalg.norm(psi_dp0)
    _, ev_dp = np.linalg.eigh(np.eye(3, dtype=np.complex128) - np.outer(u0_dp, u0_dp.conj()))
    u1_dp, u2_dp = ev_dp[:, 1], ev_dp[:, 2]
    assert abs(np.vdot(u1_dp, psi_dp0)) < 1e-14 and abs(np.vdot(u2_dp, psi_dp0)) < 1e-14
    max_dark_port_tr = 0.0
    for ang in np.linspace(0.0, 2.0 * math.pi, 12, endpoint=False):
        Te = T_dp + 1e-6 * math.cos(ang)
        pe = phi_dp + 1e-6 * math.sin(ang)
        h = 1e-9
        def dp_probs(Tv, phiv, rank2):
            ps, lk = eval_dp(Tv, phiv)
            if rank2:
                return np.array([abs(np.vdot(u0_dp, ps))**2, abs(np.vdot(u1_dp, ps))**2 + abs(np.vdot(u2_dp, ps))**2] + lk)
            return np.array([abs(np.vdot(u0_dp, ps))**2, abs(np.vdot(u1_dp, ps))**2, abs(np.vdot(u2_dp, ps))**2] + lk)
        DQL_e = D_QL_mat(Te)
        d_loss_e = sum(eval_dp(Te, pe)[1])
        for rank2 in (False, True):
            p0 = dp_probs(Te, pe, rank2)
            dpT = (dp_probs(Te + h, pe, rank2) - dp_probs(Te - h, pe, rank2)) / (2.0 * h)
            dpp = (dp_probs(Te, pe + h, rank2) - dp_probs(Te, pe - h, rank2)) / (2.0 * h)
            F_dp = sum(np.outer([gT, gp], [gT, gp]) / pk for pk, gT, gp in zip(p0, dpT, dpp) if pk > 1e-22)
            max_dark_port_tr = max(max_dark_port_tr, float(np.trace(DQL_e @ (F_dp / d_loss_e) @ DQL_e)))

    assert max_A <= 1.0 + 1e-10, f"Class A violated: {max_A}"
    assert max_B <= 1.0 + 1e-10, f"Class B violated: {max_B}"
    assert max_B_int <= 1.0 + 1e-10, f"Class B-int violated: {max_B_int}"
    assert max_C <= 1.0 + 1e-10, f"Class C violated: {max_C}"
    assert max_B_varphase <= 1.0 + 1e-10, f"Class B var-phase violated: {max_B_varphase}"
    assert max_adaptive_yloss <= 1.0 + 1e-8, f"Adaptive (y, loss) violated: {max_adaptive_yloss}"
    assert max_dark_port_tr <= 1.0 + 1e-5, f"Dark-port directional limit violated: {max_dark_port_tr}"
    assert max_D > 1.01 and n_class_D_violations > 0, f"Expected Class D coherent sys+env violations, got {max_D}"
    assert max_C_varphase > 1.1, f"Expected Class C var-phase violations, got {max_C_varphase}"
    assert max_fd_err_phys < 1e-7, f"Physical analytic vs FD mismatch: {max_fd_err_phys}"

    return {
        "conformal_dilation_symbolic_passed": True,
        "counterexample_3out_Gtilde_p0": "diag(1, T*(1-T))",
        "counterexample_4out_Gtilde_p0": "diag(1, T*(1-T))",
        "counterexample_gauge_pur_Gtilde_p0": "diag(1, 0)",
        "counterexample_finite_p_table": counterexample_table,
        "n_trials_multipass_scope": n_trials_scope,
        "max_tr_class_A_merged_loss": max_A,
        "max_tr_class_B_pass_resolved_loss": max_B,
        "max_tr_class_B_pass_and_internal_resolved": max_B_int,
        "max_tr_class_C_block_diag_fixed_phase": max_C,
        "max_tr_class_B_pass_resolved_var_phase": max_B_varphase,
        "max_tr_class_C_block_diag_var_phase": max_C_varphase,
        "max_tr_class_D_coherent_joint_sys_env": max_D,
        "n_class_D_violations_gt_1": n_class_D_violations,
        "max_tr_adaptive_intermediate_y_loss": max_adaptive_yloss,
        "max_tr_dark_port_directional_limit": max_dark_port_tr,
        "max_phys_analytic_vs_fd_rel_err": max_fd_err_phys,
    }


def convergence_tables():
    """Exact finite-eps, finite-m convergence tables for Koppell's geometric chain
    and for m=2 weak-precursor, plus complex-w m=2."""
    # Table 1: Koppell geometric chain pure phase G_phiphi / G_QL_phiphi vs m and eps
    geom_table = []
    for T in [0.3, 0.5, 0.9]:
        G_QL_pp = 4.0 * T / ((1.0 - T) ** 2)
        for m in [1, 2, 3, 5, 10, 20, 40]:
            if T == 0.3 and m > 20:
                continue
            row = {"T": T, "m": m, "analytic_1_minus_Tm": 1.0 - T ** m}
            for eps in [0.1, 0.03, 0.01, 0.001]:
                # ensure max s_target = eps < 0.99
                G, d_loss, _ = exact_2mode_geom_chain(m, eps, math.pi / 2.0, T, phi=0.37)
                row[f"eps_{eps}"] = float(G[1, 1] / G_QL_pp)
                if eps == 0.001:
                    row["tr_Gtilde_eps0001"] = float(np.trace(D_QL_mat(T) @ G @ D_QL_mat(T)))
                    row["d_loss_eps0001"] = float(d_loss)
            geom_table.append(row)

    # Table 2: Exact finite-eps m=2 weak-precursor strictly beating single-pass just outside boundary
    m2_table = []
    for T, rho in [(0.1, 0.0), (0.1, 0.5), (0.5, 0.0), (0.5, 0.5), (0.9, 0.0), (0.9, 0.5)]:
        if 1.0 - T - rho * rho > 0:
            r_crit = 4.0 * T * (1.0 - T - rho * rho)
            r = 1.05 * r_crit
        else:
            r_crit = 0.0
            r = 0.5
        Kt = normalized_K(T, r, 1.0, rho)
        D_LB, ku, kv = K_to_bloch(Kt)
        mu1, _ = exact_1pass_ratio(T, ku, kv)
        D_1p = D_LB * mu1
        # Exact optimal finite-eps m=2 with 2-component mixture over s in {1/sqrt(T), 3, 10, 30} and 1-pass
        # Compute best single-pass + m=2 (at eps=1e-3, phi=0.25) SDP dose using exact unitary G matrices!
        mats = []
        # 1-pass (p=1e-6)
        for gam in np.linspace(0, math.pi, 36, endpoint=False):
            G1, _, _ = exact_2mode_fixed_m(1, 1e-6, gam, T, phi=0.25)
            mats.append(D_QL_mat(T) @ G1 @ D_QL_mat(T))
        # m=2 weak-precursor (eps=1e-3)
        for s_rat in [1.0 / math.sqrt(T), 3.0, 10.0, 30.0]:
            if 1e-3 * s_rat < 0.9:
                for gam in np.linspace(0, math.pi, 36, endpoint=False):
                    G2, _, _ = exact_2mode_weak_precursor(s_rat, 1e-3, gam, T, phi=0.25)
                    mats.append(D_QL_mat(T) @ G2 @ D_QL_mat(T))
        w = cp.Variable(len(mats), nonneg=True)
        Gsum = sum(w[i] * mats[i] for i in range(len(mats)))
        prob = cp.Problem(cp.Minimize(cp.sum(w)), [Gsum >> Kt])
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11)
        D_m2_exact = float(prob.value)

        # Also compare fixed uncontrolled m >= 2 (exact SDP over disks {(T, 1-T)} + {(cm, Rm) for m=2..m_max})
        m_max = max(30, int(6.0 / (1.0 - T)))
        disks_f = [(T, 1.0 - T)] + [fixed_m_params(m, T) for m in range(2, m_max + 1)]
        D_fixed = exact_disk_union_dose(Kt, disks_f)

        # Balanced single-pass (p = 0.5)
        lam_b = 0.5 * T / (1.0 - 0.5 * (1.0 - T))
        c_b = T + (1.0 - T) * lam_b
        R_b = (1.0 - T) * (1.0 - lam_b)
        D_bal = exact_disk_union_dose(Kt, [(c_b, R_b)])

        m2_table.append({
            "T": T, "rho": rho, "r_crit": r_crit, "r": r,
            "D_LB": float(D_LB),
            "D_m2_exact_eps1e-3": D_m2_exact,
            "D_fixed_all_m": D_fixed,
            "D_1pass_opt": float(D_1p),
            "D_1pass_bal": D_bal,
            "gain_1p_over_m2": float(D_1p / D_m2_exact),
            "gain_1p_over_LB": float(D_1p / D_LB),
            "gain_1p_over_fixed": float(D_1p / D_fixed),
            "gain_bal_over_opt": float(D_bal / D_1p),
        })

    # Table 3: Verify exact complex-w m=2 unitary realization beats real-w m=2
    complex_table = []
    for T in [0.2, 0.5, 0.8]:
        th = math.pi / 6.0
        Z = np.outer([math.cos(th), math.sin(th)], [math.cos(th), math.sin(th)])
        def max_sup(allow_complex):
            rng = np.random.default_rng(7)
            best = 0.0
            best_p = None
            for _ in range(25):
                x0 = [rng.uniform(0.3, 5.0), rng.uniform(-math.pi, math.pi) if allow_complex else 0.0, rng.uniform(0, math.pi)]
                def obj(x):
                    sr, b1, g = x[0], (x[1] if allow_complex else 0.0), x[2]
                    if sr <= 0.05 or sr >= 200.0:
                        return 0.0
                    # Analytic weak formula
                    w = np.array([1.0, sr * np.exp(1j * b1)], dtype=np.complex128)
                    n2 = 1.0 + sr * sr
                    L = np.array([[0.0, 0.0], [math.sqrt(T), 0.0]])
                    M0 = np.eye(2) - ((1.0 - T) / (2.0 * T)) * (L + L.T)
                    g0T = np.real(np.vdot(w, M0 @ w)) / ((1.0 - T) * n2)
                    g0p = 2.0 * np.imag(np.vdot(w, L @ w)) / n2
                    gt0 = np.array([math.sqrt(T) * (1.0 - T) * g0T, ((1.0 - T) / (2.0 * math.sqrt(T))) * g0p])
                    v = np.array([math.sqrt(T), 1.0])
                    Bm = np.abs(np.dot(v, w)) ** 2 / n2
                    vec = np.array([math.cos(g), math.sin(g)])
                    Gt = np.outer(gt0, gt0) + (1.0 - T) * Bm * np.outer(vec, vec)
                    return -float(np.trace(Z @ Gt))
                res = minimize(obj, x0, method="Nelder-Mead", options={"maxiter": 400})
                if -res.fun > best:
                    best = -res.fun
                    best_p = res.x
            return best, best_p
        sr_val, pr = max_sup(False)
        sc_val, pc = max_sup(True)
        # Verify sc_val with exact finite-eps unitary simulation!
        G_exact_c, _, _ = exact_2mode_complex_m2(float(pc[0]), float(pc[1]), 1e-3, float(pc[2]), T, phi=0.25)
        sc_exact = float(np.trace(Z @ D_QL_mat(T) @ G_exact_c @ D_QL_mat(T)))
        s1_val = T * math.cos(th) ** 2 + (1.0 - T)
        complex_table.append({
            "T": T, "theta_Z": "pi/6",
            "sup_1pass": s1_val,
            "sup_real_m2": sr_val,
            "sup_complex_m2_analytic": sc_val,
            "sup_complex_m2_unitary_eps1e-3": sc_exact,
            "opt_s": float(pc[0]), "opt_beta1": float(pc[1]), "opt_gamma": float(pc[2]),
            "err_analytic_vs_unitary": abs(sc_val - sc_exact),
        })

    # Table 4: Big-picture protocol comparison across (T, sigma_TT/sigma_pp) at rho = 0
    comp_table = []
    for T in [0.1, 0.3, 0.5, 0.7, 0.9, 0.95, 0.99]:
        for r in [0.01, 0.1, 0.3, 1.0, 10.0, 100.0]:
            Kt = normalized_K(T, r, 1.0, 0.0)
            D_LB, ku, kv = K_to_bloch(Kt)
            mu1, _ = exact_1pass_ratio(T, ku, kv)
            D_1p = D_LB * mu1
            m_max = max(30, int(6.0 / (1.0 - T)))
            disks_f = [(T, 1.0 - T)] + [fixed_m_params(m, T) for m in range(2, m_max + 1)]
            D_fixed = exact_disk_union_dose(Kt, disks_f)
            c2, R2 = ctrl_m_geom_params(2, T)
            D_m2g = exact_disk_union_dose(Kt, [(T, 1.0 - T), (c2, R2)])
            comp_table.append({
                "T": T, "r": r,
                "D_LB": float(D_LB),
                "D_1p": float(D_1p),
                "D_fixed": float(D_fixed),
                "D_m2_geom": float(D_m2g),
                "1p_over_LB": float(D_1p / D_LB),
                "1p_over_fixed": float(D_1p / D_fixed),
                "1p_over_m2g": float(D_1p / D_m2g),
            })

    # Table 5: Check pure-phase limiting cases against Koppell (2201.09183) & Wildfeuer (2608.25534)
    pure_phase_checks = []
    for T in [0.5, 0.9, 0.95, 0.99]:
        xi_QL = 4.0 * T / ((1.0 - T) ** 2)
        xi_1p = 4.0 * T / (1.0 - T)
        m_max = max(20, int(5.0 / (1.0 - T)))
        best_m, best_R = max(((m, fixed_m_params(m, T)[1]) for m in range(1, m_max + 1)), key=lambda z: z[1])
        m_pred = 1.593624 / (-math.log(T))
        pure_phase_checks.append({
            "T": T,
            "xi_1p_over_QL": xi_1p / xi_QL,
            "fixed_best_m": best_m,
            "fixed_m_pred": m_pred,
            "fixed_best_over_QL": best_R,
            "fixed_gain_over_1p": best_R / (1.0 - T),
            "ctrl_m2_over_QL": 1.0 - T ** 2,
            "ctrl_m10_over_QL": 1.0 - T ** 10,
        })

    # Table 6: Check crescent where Class M-ctrl beats 1-pass while Class M-fixed (ALL m>=2) does NOT!
    crescent = []
    for T in [0.5, 0.7, 0.9]:
        a2 = alpha_2_closed(T)
        # Pick correlated Sigma with rho close to 1 and small r so z11* > a2 while mu1 > 1!
        found = None
        for rho in [0.85, 0.9, 0.95, 0.98]:
            for r in [0.005, 0.01, 0.02, 0.05, 0.1, 0.2]:
                Kt = normalized_K(T, r, 1.0, rho)
                D_LB, ku, kv = K_to_bloch(Kt)
                mu1, z11 = exact_1pass_ratio(T, ku, kv)
                if mu1 > 1.005 and z11 is not None and z11 > a2 + 0.005:
                    m_max = max(40, int(6.0 / (1.0 - T)))
                    D_fixed = exact_disk_union_dose(Kt, [(T, 1.0 - T)] + [fixed_m_params(m, T) for m in range(2, m_max + 1)])
                    D_1p = D_LB * mu1
                    c2, R2 = ctrl_m_geom_params(2, T)
                    D_m2_geom = exact_disk_union_dose(Kt, [(T, 1.0 - T), (c2, R2)])
                    # Also exact m=2 with weak precursor s=10
                    G2_wp, _, _ = exact_2mode_weak_precursor(10.0, 1e-3, 0.0, T, 0.0)
                    # use exact analytical disk for s=10
                    s = 10.0
                    n2 = 1.0 + s * s
                    g0T = (n2 - (1.0 - T) / math.sqrt(T) * s) / ((1.0 - T) * n2)
                    c2w = T * (1.0 - T) ** 2 * g0T ** 2
                    R2w = (1.0 - T) * (math.sqrt(T) + s) ** 2 / n2
                    D_m2_wp = exact_disk_union_dose(Kt, [(T, 1.0 - T), (c2w, R2w)])
                    found = {
                        "T": T, "rho": rho, "r": r, "alpha_2": a2, "z11_star": z11,
                        "D_LB": float(D_LB), "D_1p": float(D_1p), "D_fixed": float(D_fixed),
                        "D_m2_geom": float(D_m2_geom), "D_m2_wp_s10": float(D_m2_wp),
                        "1p_over_fixed": float(D_1p / D_fixed),
                        "1p_over_m2_wp": float(D_1p / D_m2_wp),
                        "1p_over_LB": float(D_1p / D_LB),
                    }
                    break
            if found is not None:
                break
        if found is not None:
            crescent.append(found)

    return {
        "geom_chain_convergence": geom_table,
        "m2_boundary_verification": m2_table,
        "complex_w_m2": complex_table,
        "protocol_comparison_rho0": comp_table,
        "pure_phase_checks": pure_phase_checks,
        "crescent_ctrl_only_examples": crescent,
    }


def make_phase_diagram():
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.1), sharey=True)
    Ts = np.linspace(0.01, 0.99, 250)
    rs = np.geomspace(1e-3, 1e2, 250)
    TT, RR = np.meshgrid(Ts, rs)

    rhos = [0.0, 0.5, 0.8]
    for ax, rho in zip(axes, rhos):
        gain = np.ones_like(TT)
        regime = np.zeros_like(TT)  # 0: 1-pass optimal, 1: ctrl-only, 2: fixed+ctrl both win
        for i in range(RR.shape[0]):
            for j in range(RR.shape[1]):
                T = TT[i, j]
                r = RR[i, j]
                Kt = normalized_K(T, r, 1.0, rho)
                _, ku, kv = K_to_bloch(Kt)
                mu1, z11 = exact_1pass_ratio(T, ku, kv)
                gain[i, j] = mu1
                if mu1 > 1.0 + 1e-10:
                    if T > 1.0 / 3.0 and z11 < alpha_2_closed(T):
                        regime[i, j] = 2
                    else:
                        regime[i, j] = 1
        # Log10 gain map in multipass regions; neutral gray where 1-pass ties QL
        log_gain = np.where(regime > 0, np.log10(np.maximum(gain, 1.0)), np.nan)
        cmap = plt.cm.viridis.copy()
        cmap.set_bad(color="#eceff1")
        pcm = ax.pcolormesh(TT, RR, log_gain, shading="auto", cmap=cmap, vmin=0.0, vmax=1.5)
        # Hatch the ctrl-only region (regime == 1)
        ax.contourf(TT, RR, (regime == 1).astype(float), levels=[0.5, 1.5], colors="none", hatches=["///"])
        # Exact boundary curves
        T_b = np.linspace(0.005, max(0.006, 1.0 - rho * rho - 1e-4), 300)
        if 1.0 - rho * rho > 0.01:
            r_b = 4.0 * T_b * (1.0 - T_b - rho * rho)
            ax.plot(T_b, r_b, "k-", lw=2.0, label=r"$4T(1-T-\rho^2)$")
        ax.axvline(1.0 / 3.0, color="#d32f2f", ls="--", lw=1.4, label=r"$T=1/3$")
        if rho > 0:
            # Plot z11* = alpha_2(T) curve for T > 1/3
            ax.contour(TT, RR, (regime == 2).astype(float), levels=[0.5], colors=["#d32f2f"], linewidths=1.3, linestyles=":")
        # Contours of D_1pass / D_LB
        cs = ax.contour(TT, RR, gain, levels=[1.05, 1.2, 2.0, 5.0, 10.0], colors="white", linewidths=0.8, alpha=0.85)
        ax.clabel(cs, fmt=lambda v: f"{v:g}×", fontsize=7.5, inline=True)
        ax.set_yscale("log")
        ax.set_xlim(0.0, 1.0)
        ax.set_ylim(1e-3, 1e2)
        ax.set_xlabel(r"Transmissivity $T$")
        ax.set_title(rf"Correlation $\rho = {rho}$")
        if rho == 0.0:
            ax.set_ylabel(r"Variance ratio $\sigma_{TT}/\sigma_{\phi\phi}$")
            ax.text(0.18, 0.015, "Single-pass\noptimal\n($D_{1p}=D_{LB}$)", ha="center", va="center", fontsize=8.5, color="#37474f")
            ax.text(0.17, 5.0, "Controlled\nMP only", ha="center", va="center", fontsize=8.0,
                    bbox=dict(boxstyle="round,pad=0.2", fc="white", alpha=0.8))
            ax.text(0.72, 12.0, "Fixed & controlled\nMP both win", ha="center", va="center", fontsize=8.0,
                    bbox=dict(boxstyle="round,pad=0.2", fc="white", alpha=0.8))
        ax.legend(loc="lower left" if rho == 0.0 else "upper left", fontsize=7.5, framealpha=0.85)

    fig.subplots_adjust(left=0.06, right=0.895, bottom=0.14, top=0.85, wspace=0.13)
    cax = fig.add_axes([0.915, 0.14, 0.016, 0.71])
    cbar = fig.colorbar(pcm, cax=cax)
    cbar.set_label(r"$\log_{10}(D_{\mathrm{1pass}} / D_{\mathrm{LB}})$")
    fig.suptitle(r"PC-006212: Exact phase diagram of when coherent multipassing strictly lowers dose", fontsize=12, y=0.98)
    out_path = os.path.join(OUT_DIR, "phase_diagram.png")
    fig.savefig(out_path, dpi=180, bbox_inches="tight")
    plt.close(fig)
    return out_path


def main():
    print("1. Symbolic checks...")
    sym = run_symbolic_checks()
    print(json.dumps(sym, indent=2))

    print("2. Alpha_m dominance check...")
    dom = check_alpha_m_dominance()
    print(json.dumps(dom, indent=2))

    print("3. Adversarial test of Theorem 1 (merged loss & conditional exit)...")
    adv = test_theorem_1_adversarial()
    print(json.dumps(adv, indent=2))

    print("3b. Measurement-scope verification & coherent joint-readout counterexample...")
    scope = verify_theorem_1_measurement_scope()
    print(json.dumps(scope, indent=2))

    print("4. Convergence and comparison tables...")
    tabs = convergence_tables()
    print("  m2_boundary_verification:")
    for r in tabs["m2_boundary_verification"]:
        print(f"    T={r['T']} rho={r['rho']} r={r['r']:.4f}: 1p/m2={r['gain_1p_over_m2']:.5f}, 1p/LB={r['gain_1p_over_LB']:.5f}, 1p/fixed={r['gain_1p_over_fixed']:.5f}, bal/1p={r['gain_bal_over_opt']:.4f}")
    print("  complex_w_m2:")
    for r in tabs["complex_w_m2"]:
        print(f"    T={r['T']}: 1p={r['sup_1pass']:.5f}, real={r['sup_real_m2']:.5f}, cplx={r['sup_complex_m2_analytic']:.5f} (unitary={r['sup_complex_m2_unitary_eps1e-3']:.5f})")
    print("  pure_phase_checks:")
    for r in tabs["pure_phase_checks"]:
        print(f"    T={r['T']}: fixed_best_m={r['fixed_best_m']} (pred {r['fixed_m_pred']:.1f}), fixed/QL={r['fixed_best_over_QL']:.5f}, gain={r['fixed_gain_over_1p']:.3f}")
    print("  crescent_ctrl_only_examples:")
    for r in tabs["crescent_ctrl_only_examples"]:
        print(f"    T={r['T']} rho={r['rho']} r={r['r']}: z11*={r['z11_star']:.4f} > a2={r['alpha_2']:.4f}, 1p/fixed={r['1p_over_fixed']:.6f}, 1p/m2_wp={r['1p_over_m2_wp']:.5f}, 1p/LB={r['1p_over_LB']:.5f}")

    print("5. Generating phase diagram...")
    fig_path = make_phase_diagram()
    print(f"   Saved {fig_path} ({os.path.getsize(fig_path)} bytes)")

    out_json = {
        "symbolic_checks": sym,
        "alpha_m_dominance": dom,
        "theorem_1_adversarial": adv,
        "theorem_1_measurement_scope": scope,
        **tabs,
    }
    json_path = os.path.join(OUT_DIR, "results_data.json")
    with open(json_path, "w") as f:
        json.dump(out_json, f, indent=2)
    print(f"   Saved {json_path} ({os.path.getsize(json_path)} bytes)")


if __name__ == "__main__":
    main()
