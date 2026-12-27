#!/usr/bin/env python3
"""
PC-005921 Part 1: Exact First-Principles Finite-Beta Sub-Ion Tearing Eigenproblem,
Asymptotic Theorems, Full Ion-FLR Transition, Hyper-Resistive Comparison, and
Quantitative Regime Phase Diagram.

Governing reduced system (finite-beta isothermal-electron ERMHD + electron inertia,
with exact gyrokinetic ion-FLR operator 1 - Gamma_0(k_perp^2 rho_i^2 / 2)):
  - Sub-ion limit (k_perp rho_i >> 1):
      (1 / rho_eff^2) d_t Phi_tilde + {Psi, nabla_perp^2 Psi} + v_A d_z nabla_perp^2 Psi = 0
      d_t (Psi - d_e^2 nabla_perp^2 Psi) + {Phi_tilde, Psi}
          - [d_e^2 / (1 + tau^{-1})] {Phi_tilde, nabla_perp^2 Psi} = v_A d_z Phi_tilde
    where tau = T_0i / T_0e, beta_i = 8 pi n_0 T_0i / B_0^2,
          sigma_beta = 1 + (beta_i / 2)(1 + tau^{-1}),
          rho_eff(beta_i, tau) = rho_i / sqrt(beta_i + 2 / (1 + tau^{-1}))
                               = d_i / sqrt(1 + 2 / (beta_i (1 + tau^{-1}))).

Outputs: submission/PC-005921/results/part1_results.json
"""

import os
import json
import time
import numpy as np
import numba
import sympy as sp
from scipy.linalg import eig
from scipy.optimize import minimize_scalar
from scipy.special import ive


# ---------------------------------------------------------------------------
# 1. SymPy symbolic verification of exact finite-beta dispersion & invariants
# ---------------------------------------------------------------------------
def verify_symbolic_theory():
    w, kp, kz, vA, rhoi, di, de, bi, tau = sp.symbols(
        "omega k_perp k_z v_A rho_i d_i d_e beta_i tau", positive=True
    )
    sigma_b = 1 + bi * (1 + 1 / tau) / 2
    rho_eff_sq = rhoi**2 * (1 + 1 / tau) / (2 * sigma_b)
    rho_eff_sq_closed = rhoi**2 / (bi + 2 / (1 + 1 / tau))
    res_rho = sp.simplify(rho_eff_sq - rho_eff_sq_closed)

    w2_kaw = sp.simplify(kz**2 * vA**2 * kp**2 * rho_eff_sq / (1 + kp**2 * de**2))
    w2_low_beta = sp.limit(w2_kaw, bi, 0)
    # Using rho_i = sqrt(beta_i) * d_i (Schekochihin convention rho_i = v_thi / Omega_i)
    w2_high_beta = sp.limit(w2_kaw.subs(rhoi, sp.sqrt(bi) * di), bi, sp.oo)

    # Check exact sub-ion sinusoidal cubic Fredholm dispersion:
    # (pi^2 / 4) * Lam^3 + (pi^2 / 8) * k^2 * Lam = de, gamma = k * Lam
    Lam, k_s, de_s = sp.symbols("Lambda k d_e", positive=True)
    k2_expr = 8 * de_s / (sp.pi**2 * Lam) - 2 * Lam**2
    g2_expr = sp.expand(k2_expr * Lam**2)
    dg2_dLam = sp.diff(g2_expr, Lam)
    Lam_max = sp.solve(dg2_dLam, Lam)[0]
    k_max = sp.simplify(sp.sqrt(k2_expr.subs(Lam, Lam_max)))
    g_max = sp.simplify(k_max * Lam_max)

    # Check exact sub-ion Harris adjoint Fredholm dispersion:
    # Multiplying outer ODE by exact homogeneous adjoint psi_out(x) = exp(-k*x)*(tanh(x) + k)
    # gives int_0^inf exp(-2*k*x) dx = 1/(2*k), so:
    #   g / (1 - k^2) + (1/2) * g^3 / k^4 = (2/pi)*de
    # => near peak g = (2/pi)*de*(1 - k^2 - (2/pi^2)*de^2/k^4)
    h_expr = 1 - k_s**2 - (2 / sp.pi**2) * de_s**2 / k_s**4
    k_max_h = sp.solve(sp.diff(h_expr, k_s), k_s)[0]
    corr_h = sp.simplify(1 - h_expr.subs(k_s, k_max_h))

    return {
        "rho_eff_identity_residual": str(res_rho),
        "omega_KAW_sq": str(w2_kaw),
        "low_beta_limit": str(w2_low_beta),
        "high_beta_limit": str(w2_high_beta),
        "sin_subion_exact": {
            "Lambda_max": str(Lam_max),
            "k_max_over_de_1_3": float(sp.N(k_max / de_s ** sp.Rational(1, 3), 15)),
            "g_max_over_de_2_3": float(sp.N(g_max / de_s ** sp.Rational(2, 3), 15)),
            "large_Delta_g_over_k_de_1_3": float(sp.N((4 / sp.pi**2) ** sp.Rational(1, 3), 15)),
            "k_max_formula": str(k_max),
            "g_max_formula": str(g_max),
        },
        "harris_subion_exact": {
            "g_max_leading_over_de": float(sp.N(2 / sp.pi, 15)),
            "k_max_over_de_1_3": float(sp.N(k_max_h / de_s ** sp.Rational(1, 3), 15)),
            "subleading_coeff_de_2_3": float(sp.N(corr_h / de_s ** sp.Rational(2, 3), 15)),
            "k_max_formula": str(k_max_h),
        },
    }


# ---------------------------------------------------------------------------
# 2. Method A: Sinh-mapped Chebyshev spectral collocation (Harris & Sinusoidal)
# ---------------------------------------------------------------------------
def cheb_diff(N):
    j = np.arange(N + 1)
    x = np.cos(np.pi * j / N)
    c = np.ones(N + 1)
    c[0] = 2.0
    c[N] = 2.0
    c *= (-1.0) ** j
    X = np.tile(x, (N + 1, 1)).T
    dX = X - X.T
    D = np.outer(c, 1.0 / c) / (dX + np.eye(N + 1))
    D -= np.diag(np.sum(D, axis=1))
    return x, D


def solve_subion_cheb(
    k,
    de,
    profile="harris",
    N=160,
    Lx=18.0,
    tau=1.0,
    eq_inertia=False,
    delta_override=None,
):
    """
    Solve exact sub-ion collisionless tearing eigenproblem:
      gamma^2 [psi - de^2 (psi'' - k^2 psi)]
        = k^2 f_eff(x) [f(x)(psi'' - k^2 psi) - f''(x) psi]
    in normalized units (lambda = 1, v_{A,lambda} * rho_eff / lambda^2 = 1).
    Uses analytical sinh-stretched coordinate x(s) = delta * sinh(alpha * s)
    with exact outer Robin BC psi'(Lx) + k psi(Lx) = 0 for Harris and
    exact Neumann BC psi'(pi/2) = 0 for periodic sinusoidal sheets.
    """
    L_dom = 0.5 * np.pi if profile == "sin" else max(Lx, 14.0 / max(k, 0.04))
    if delta_override is not None:
        delta = delta_override
    else:
        if profile == "harris":
            delta = float(np.clip(0.5 * de * min(2.0 * de / max(k, 1e-5), 1.0), 1e-7, 0.25))
        else:
            delta = float(np.clip(0.5 * de, 1e-7, 0.25))

    alpha = np.arcsinh(L_dom / delta)
    xi, D_xi = cheb_diff(N)
    s = 0.5 * (1.0 - xi)
    D_s = -2.0 * D_xi
    D_ss = D_s @ D_s

    x = delta * np.sinh(alpha * s)
    dx_ds = delta * alpha * np.cosh(alpha * s)
    d2x_ds2 = delta * (alpha**2) * np.sinh(alpha * s)
    inv1 = 1.0 / dx_ds
    D1 = inv1[:, None] * D_s
    D2 = (inv1**2)[:, None] * D_ss - (d2x_ds2 * inv1**3)[:, None] * D_s

    if profile == "harris":
        f = np.tanh(x)
        f2 = -2.0 * np.tanh(x) / (np.cosh(x) ** 2)
        M_bc = np.array([[D1[0, 0], D1[0, N]], [D1[N, 0], D1[N, N] + k]])
    elif profile == "sin":
        f = np.sin(x)
        f2 = -np.sin(x)
        M_bc = np.array([[D1[0, 0], D1[0, N]], [D1[N, 0], D1[N, N]]])
    else:
        raise ValueError(f"Unknown profile {profile}")

    R_bc = -np.vstack([D1[0, 1:N], D1[N, 1:N]])
    C_bc = np.linalg.solve(M_bc, R_bc)
    P = np.zeros((N + 1, N - 1))
    P[0, :] = C_bc[0, :]
    P[1:N, :] = np.eye(N - 1)
    P[N, :] = C_bc[1, :]

    f_eff = f - (de**2 / (1.0 + 1.0 / tau)) * f2 if eq_inertia else f
    L_lap = D2 - (k**2) * np.eye(N + 1)
    A = (k**2) * (f_eff[:, None]) * (f[:, None] * L_lap - np.diag(f2))
    B = np.eye(N + 1) - (de**2) * L_lap

    vals, vecs = eig(A[1:N, :] @ P, B[1:N, :] @ P)
    best_g = 0.0
    best_tail = 1.0
    best_psi0 = 0.0
    for idx in range(len(vals)):
        v = vals[idx]
        if np.isfinite(v) and v.real > 0 and abs(v.imag) < 1e-6 * max(v.real, 1e-12):
            psi_full = P @ vecs[:, idx].real
            mx = np.max(np.abs(psi_full))
            if mx < 1e-14:
                continue
            psi_full = psi_full / mx
            a_cheb = np.fft.rfft(np.concatenate([psi_full, psi_full[-2:0:-1]])).real / N
            tail = float(np.max(np.abs(a_cheb[-N // 6 :])) / max(np.max(np.abs(a_cheb[: N // 6])), 1e-30))
            if tail < 1e-4:
                g = float(np.sqrt(v.real))
                if g > best_g:
                    best_g = g
                    best_tail = tail
                    best_psi0 = float(abs(psi_full[0]))
    return best_g, best_tail, best_psi0


# ---------------------------------------------------------------------------
# 3. Method B: Exact O(M) Fourier-Galerkin Tridiagonal Sturm Solver
#    Supports exact Gamma_0(k_perp^2 rho_i^2 / 2), finite beta_i, tau,
#    electron inertia de, AND arbitrary hyper-resistivity nu_H (-nabla^2)^alpha!
# ---------------------------------------------------------------------------
@numba.njit
def _has_neg_eig_tridiag(diag, off):
    d = diag[0]
    if d <= 0.0:
        return True
    for i in range(1, len(diag)):
        d = diag[i] - (off[i - 1] * off[i - 1]) / d
        if d <= 0.0:
            return True
    return False


def gamma0_and_i01(b):
    """Exact overflow-free (1 - Gamma_0(b), I_01(b) = Gamma_0(b) - Gamma_1(b)) for all b >= 0."""
    omG0 = np.empty_like(b, dtype=float)
    I01 = np.empty_like(b, dtype=float)
    m_small = b < 1e-5
    m_big = b > 1e4
    m_mid = (~m_small) & (~m_big)
    bs = b[m_small]
    omG0[m_small] = bs * (1.0 - 0.75 * bs + (5.0 / 12.0) * bs**2)
    I01[m_small] = 1.0 - 1.5 * bs + 1.25 * (bs**2)
    bm = b[m_mid]
    g0m = ive(0, bm)
    g1m = ive(1, bm)
    omG0[m_mid] = 1.0 - g0m
    I01[m_mid] = g0m - g1m
    bb = b[m_big]
    # Asymptotic: G0 ~ (1 + 1/(8b))/sqrt(2 pi b), G0 - G1 ~ 1 / (2 b sqrt(2 pi b))
    omG0[m_big] = 1.0 - (1.0 / np.sqrt(2.0 * np.pi * bb)) * (1.0 + 1.0 / (8.0 * bb))
    I01[m_big] = 1.0 / (2.0 * bb * np.sqrt(2.0 * np.pi * bb))
    return omG0, I01


def one_minus_gamma0(b):
    return gamma0_and_i01(b)[0]


def w_flr_gk_exact(b, rhoi, tau=1.0, beta_i=0.0, pade=False):
    """
    Exact fluid-ion gyrokinetic perpendicular pressure balance kernel W_FLR(b_i)
    using exact Maxwellian Bessel moments I_00 = Gamma_0, I_01 = Gamma_0 - Gamma_1,
    I_11 = 2*(Gamma_0 - Gamma_1):
      r_B = (beta_i/2)*[(1 - I_01) + (1 - Gamma_0)/tau] / [1 + (beta_i/2)*(2*I_01 + I_01/tau)]
      N_e = (1 - Gamma_0) - I_01 * r_B
      N_tot = (1 - Gamma_0) + (1 - I_01) * r_B
      W_FLR = (rho_i^2 / 2) * (1 + N_e / tau) / N_tot
    """
    if pade:
        omG0 = b / (1.0 + b)
        I01 = 1.0 / ((1.0 + 0.75 * b) ** 2)
    else:
        omG0, I01 = gamma0_and_i01(b)
    if beta_i == 0.0:
        return (0.5 * rhoi**2) * (1.0 / omG0 + 1.0 / tau)
    r_B = (0.5 * beta_i * ((1.0 - I01) + omG0 / tau)) / (1.0 + 0.5 * beta_i * (2.0 + 1.0 / tau) * I01)
    N_e = omG0 - I01 * r_B
    N_tot = omG0 + (1.0 - I01) * r_B
    return (0.5 * rhoi**2) * (1.0 + N_e / tau) / N_tot


def solve_sin_tridiag_general(
    k,
    de=0.0,
    nu_H=0.0,
    alpha_H=1,
    rhoi=1e4,
    tau=1.0,
    beta_i=0.0,
    M=16384,
    pade=False,
    subion_units=False,
):
    """
    Exact O(M) Sturm-bisection solver for periodic sinusoidal sheet f(x)=sin(x)
    with full gyrokinetic ion-FLR operator 1 - Gamma_0(b_i), finite beta_i,
    electron inertia d_e, AND optional hyper-resistivity nu_H (-nabla_perp^2)^alpha_H.

    Default units: MHD Alfvén units gamma / (v_{A,lambda} / lambda).
    If subion_units=True, divides by rho_eff(beta_i, tau) to match
    gamma / (v_{A,lambda} * rho_eff / lambda^2).
    """
    m_ev = 2.0 * np.arange(M, dtype=np.float64)
    m_od = 2.0 * np.arange(M, dtype=np.float64) + 1.0
    kp2_ev = m_ev**2 + k**2
    kp2_od = m_od**2 + k**2

    if rhoi >= 1e3:
        # Pure sub-ion limit: 1 - Gamma_0 = 1 identically
        rho_eff_sq = (rhoi**2) / (beta_i + 2.0 / (1.0 + 1.0 / tau))
        W = np.full(M, rho_eff_sq, dtype=np.float64)
    else:
        b_od = 0.5 * kp2_od * (rhoi**2)
        W = w_flr_gk_exact(b_od, rhoi, tau=tau, beta_i=beta_i, pade=pade)

    K_diag = np.empty(M, dtype=np.float64)
    K_diag[0] = 0.5 * W[0]
    K_diag[1:] = 0.25 * (W[:-1] + W[1:])
    K_off = np.empty(M - 1, dtype=np.float64)
    K_off[0] = -W[0] / (2.0 * np.sqrt(2.0))
    K_off[1:] = -0.25 * W[1:-1]

    D_psi = 1.0 - k**2 - m_ev**2
    k2_Kdiag = (k * k) * K_diag
    k2_Koff = (k * k) * K_off

    inertia_fac = 1.0 + (de**2) * kp2_ev
    if nu_H > 0.0:
        diss_fac = nu_H * (kp2_ev**alpha_H)
        # Wait: if subion_units=True, nu_H is passed in sub-ion units (normalized by v_{Al}*rho_eff/lam^2)
        # so multiply diss_fac by rho_eff to bring into MHD units!
        rho_eff = rhoi / np.sqrt(beta_i + 2.0 / (1.0 + 1.0 / tau))
        if subion_units:
            diss_fac = diss_fac * rho_eff
    else:
        diss_fac = None

    def check_gamma(g):
        # LHS factor: g^2 * inertia_fac + g * diss_fac (strictly increasing in g > 0!)
        if diss_fac is None:
            lhs = (g * g) * inertia_fac
        else:
            lhs = (g * g) * inertia_fac + g * diss_fac
        diag = k2_Kdiag - lhs / D_psi
        return _has_neg_eig_tridiag(diag, k2_Koff)

    # Bracket g
    g_lo = 0.0
    # Upper bound from mode 0: k2_Kdiag[0] = (g^2*inertia_fac[0] + g*diss_fac[0]) / (1 - k^2)
    rhs0 = k2_Kdiag[0] * (1.0 - k**2)
    g_hi = max(np.sqrt(rhs0 / inertia_fac[0]), 1e-12) * 1.1
    while not check_gamma(g_hi):
        g_hi *= 2.0
    for _ in range(62):
        mid = 0.5 * (g_lo + g_hi)
        if check_gamma(mid):
            g_hi = mid
        else:
            g_lo = mid
    g_out = 0.5 * (g_lo + g_hi)
    if subion_units:
        rho_eff = rhoi / np.sqrt(beta_i + 2.0 / (1.0 + 1.0 / tau))
        return g_out / rho_eff
    return g_out


def find_peak_cheb(de, profile="harris", N=160, Lx=18.0, tau=1.0, eq_inertia=False):
    k_lo = max(0.05 * (de ** (1.0 / 3.0)), 1e-4)
    k_hi = 0.96
    res = minimize_scalar(
        lambda lk: -solve_subion_cheb(np.exp(lk), de, profile, N=min(N, 144), Lx=Lx, tau=tau, eq_inertia=eq_inertia)[0],
        bounds=(np.log(k_lo), np.log(k_hi)),
        method="bounded",
        options={"xatol": 1e-5},
    )
    km = float(np.exp(res.x))
    gm, tail, psi0 = solve_subion_cheb(km, de, profile, N=N, Lx=Lx, tau=tau, eq_inertia=eq_inertia)
    return {"de": de, "k_max": km, "g_max": gm, "cheb_tail": tail, "psi0_norm": psi0}


def find_peak_tridiag(de=0.0, nu_H=0.0, alpha_H=1, rhoi=1e4, tau=1.0, beta_i=0.0, M=32768, pade=False, subion_units=False):
    res = minimize_scalar(
        lambda lk: -solve_sin_tridiag_general(
            np.exp(lk), de=de, nu_H=nu_H, alpha_H=alpha_H, rhoi=rhoi, tau=tau, beta_i=beta_i,
            M=M, pade=pade, subion_units=subion_units
        ),
        bounds=(np.log(0.01), np.log(0.96)),
        method="bounded",
        options={"xatol": 1e-5},
    )
    km = float(np.exp(res.x))
    gm = float(
        solve_sin_tridiag_general(
            km, de=de, nu_H=nu_H, alpha_H=alpha_H, rhoi=rhoi, tau=tau, beta_i=beta_i,
            M=M, pade=pade, subion_units=subion_units
        )
    )
    return {"k_max": km, "g_max": gm}


# ---------------------------------------------------------------------------
# 4. Main computation driver
# ---------------------------------------------------------------------------
def main():
    t0 = time.time()
    out_dir = os.environ.get(
        "PC005921_RESULTS_DIR",
        os.path.join(os.path.dirname(os.path.abspath(__file__)), "results"),
    )
    os.makedirs(out_dir, exist_ok=True)
    results = {}

    print("[1/7] Symbolic verification of finite-beta ERMHD-inertia & exact Fredholm theorems...")
    results["symbolic_verification"] = verify_symbolic_theory()
    sin_ex = results["symbolic_verification"]["sin_subion_exact"]
    har_ex = results["symbolic_verification"]["harris_subion_exact"]
    print(f"      rho_eff residual = {results['symbolic_verification']['rho_eff_identity_residual']}")
    print(f"      Exact sub-ion sin: g_max/de^(2/3) = {sin_ex['g_max_over_de_2_3']:.8f}, k_max/de^(1/3) = {sin_ex['k_max_over_de_1_3']:.8f}")
    print(f"      Exact sub-ion Harris: g_max/de -> {har_ex['g_max_leading_over_de']:.8f}, k_max/de^(1/3) = {har_ex['k_max_over_de_1_3']:.8f}")

    # Warm up Numba
    _ = solve_sin_tridiag_general(0.2, de=0.01, rhoi=1e4, M=512, subion_units=True)

    print("[2/7] 5-level convergence & cross-method validation (Chebyshev N=64..256, Lx=12..24, Fourier M=4k..512k)...")
    conv = {"cheb_harris_de001": [], "cheb_harris_Lx": [], "cheb_sin_de001": [], "cross_method_sin_k02_de001": []}
    for N in [64, 96, 128, 192, 256]:
        g_h, t_h, _ = solve_subion_cheb(0.2, 0.01, "harris", N=N, Lx=18.0)
        g_s, t_s, _ = solve_subion_cheb(0.2, 0.01, "sin", N=N)
        conv["cheb_harris_de001"].append({"N": N, "gamma": g_h, "tail": t_h})
        conv["cheb_sin_de001"].append({"N": N, "gamma": g_s, "tail": t_s})
    for Lx in [10.0, 14.0, 18.0, 24.0, 32.0]:
        g_h, t_h, _ = solve_subion_cheb(0.2, 0.01, "harris", N=160, Lx=Lx)
        conv["cheb_harris_Lx"].append({"Lx": Lx, "gamma": g_h, "tail": t_h})
    # Cross-validate Chebyshev vs exact Fourier-Galerkin at k=0.2, de=0.001
    g_cheb_ref, t_cheb_ref, _ = solve_subion_cheb(0.2, 0.001, "sin", N=192)
    conv["cross_method_sin_k02_de001"].append({"method": "cheb_N192", "gamma": g_cheb_ref, "tail": t_cheb_ref})
    for M in [16384, 65536, 131072, 262144, 524288]:
        g_f = solve_sin_tridiag_general(0.2, de=0.001, rhoi=1e4, M=M, subion_units=True)
        conv["cross_method_sin_k02_de001"].append({
            "method": f"fourier_M{M}", "M": M, "gamma": g_f,
            "rel_diff_vs_cheb": abs(g_f - g_cheb_ref) / g_cheb_ref,
        })
    # Small-Delta' analytical benchmark: Harris k=0.5, Delta'=3.0, gamma/(k*de*Delta') -> 1/pi
    small_dp = []
    for de in [0.05, 0.01, 0.002, 0.0005]:
        k_b = 0.5
        Dp = 2.0 * (1.0 / k_b - k_b)
        g_b, t_b, _ = solve_subion_cheb(k_b, de, "harris", N=160, Lx=18.0)
        ratio = g_b / (k_b * de * Dp)
        small_dp.append({
            "de": de, "gamma": g_b, "gamma_over_k_de_Dp": ratio,
            "exact_1_over_pi": float(1.0 / np.pi),
            "rel_err_vs_asymptotic": abs(ratio - 1.0 / np.pi) * np.pi,
            "tail": t_b,
        })
    conv["harris_small_Delta_prime"] = small_dp
    results["convergence_and_validation"] = conv
    print(f"      Cross-method rel diff (Cheb N=192 vs Fourier M=524k): {conv['cross_method_sin_k02_de001'][-1]['rel_diff_vs_cheb']:.2e}")
    print(f"      Harris N=192 vs N=256 rel diff: {abs(conv['cheb_harris_de001'][-1]['gamma']-conv['cheb_harris_de001'][-2]['gamma'])/conv['cheb_harris_de001'][-1]['gamma']:.2e}")

    print("[3/7] Sub-ion Harris & Sinusoidal asymptotic sweeps (with & without equilibrium inertia)...")
    de_list = [0.3, 0.15, 0.1, 0.05, 0.03, 0.01, 0.003, 0.001, 0.0003]
    harris_sweep = []
    sin_sweep = []
    for de in de_list:
        pk_h = find_peak_cheb(de, "harris", N=160, Lx=18.0, eq_inertia=False)
        pk_h_eq = find_peak_cheb(de, "harris", N=160, Lx=18.0, tau=1.0, eq_inertia=True)
        pk_h["g_max_over_de"] = pk_h["g_max"] / de
        pk_h["k_max_over_de_1_3"] = pk_h["k_max"] / (de ** (1.0 / 3.0))
        pk_h["fredholm_pred_g_over_de"] = (2.0 / np.pi) * (1.0 - har_ex["subleading_coeff_de_2_3"] * (de ** (2.0 / 3.0)))
        pk_h["g_max_with_eq_inertia_tau1"] = pk_h_eq["g_max"]
        pk_h["eq_inertia_rel_shift"] = (pk_h_eq["g_max"] - pk_h["g_max"]) / pk_h["g_max"]
        harris_sweep.append(pk_h)

        pk_s = find_peak_cheb(de, "sin", N=160, eq_inertia=False)
        pk_s_eq = find_peak_cheb(de, "sin", N=160, tau=1.0, eq_inertia=True)
        pk_s["g_max_over_de_2_3"] = pk_s["g_max"] / (de ** (2.0 / 3.0))
        pk_s["k_max_over_de_1_3"] = pk_s["k_max"] / (de ** (1.0 / 3.0))
        pk_s["g_max_with_eq_inertia_tau1"] = pk_s_eq["g_max"]
        pk_s["eq_inertia_rel_shift"] = (pk_s_eq["g_max"] - pk_s["g_max"]) / pk_s["g_max"]
        sin_sweep.append(pk_s)

    results["subion_sweeps"] = {"harris": harris_sweep, "sinusoidal": sin_sweep}
    print(f"      Harris de=3e-4: gmax/de = {harris_sweep[-1]['g_max_over_de']:.6f} (Fredholm: {harris_sweep[-1]['fredholm_pred_g_over_de']:.6f})")
    print(f"      Sin    de=3e-4: gmax/de^(2/3) = {sin_sweep[-1]['g_max_over_de_2_3']:.6f} (exact: {sin_ex['g_max_over_de_2_3']:.6f}), kmax/de^(1/3) = {sin_sweep[-1]['k_max_over_de_1_3']:.6f}")

    print("[4/7] Full gyrokinetic ion-FLR transition (MHD lambda >> rho_i -> sub-ion lambda << rho_i)...")
    # A. Verify exact MHD-scale Porcelli/LB17 exponents at lambda/rho_i = 20 (rho_i = 0.05) and fixed de = 0.001
    mhd_rho_scan = []
    for rhoi in [0.1, 0.05, 0.025, 0.0125]:
        pk = find_peak_tridiag(de=0.001, rhoi=rhoi, tau=1.0, beta_i=0.0, M=131072, subion_units=False)
        gm_hi = solve_sin_tridiag_general(pk["k_max"], de=0.001, rhoi=rhoi, tau=1.0, beta_i=0.0, M=262144, subion_units=False)
        mhd_rho_scan.append({
            "rhoi_over_lam": rhoi, "de_over_lam": 0.001,
            "k_max": pk["k_max"], "g_max_M131k": pk["g_max"], "g_max_M262k": gm_hi,
            "g_over_rhoi56_de23": gm_hi / ((rhoi ** (5.0 / 6.0)) * (0.001 ** (2.0 / 3.0))),
            "k_over_rhoi16_de13": pk["k_max"] / ((rhoi ** (1.0 / 6.0)) * (0.001 ** (1.0 / 3.0))),
        })

    # B. Continuous scale scan across lambda/rho_i in [0.05, 20] at fixed mass ratio m_i/m_e=1836, beta_i=1, tau=1
    #    (so rho_i / d_e = sqrt(1836) = 42.8486) AND compare exact Gamma_0 vs Pade [1,1]!
    flr_transition = []
    mi_me_real = 1836.0
    for beta_i in [0.05, 1.0, 10.0]:
        tau = 1.0
        rhoi_over_de = np.sqrt(mi_me_real * beta_i)
        # Note: for beta_i > 1, also record electron-FLR effective scale d_eff = de * sqrt(1 + beta_i/tau)
        de_eff_over_de = np.sqrt(1.0 + beta_i / tau)
        for lam_over_rhoi in [10.0, 4.0, 2.0, 1.0, 0.5, 0.25, 0.125, 0.0625]:
            rhoi_hat = 1.0 / lam_over_rhoi
            de_hat = rhoi_hat / rhoi_over_de
            if de_hat > 0.45:
                continue
            M_use = 131072 if de_hat < 0.005 else (32768 if de_hat < 0.02 else 8192)
            pk_ex = find_peak_tridiag(de=de_hat, rhoi=rhoi_hat, tau=tau, beta_i=beta_i, M=M_use, pade=False, subion_units=False)
            g_pd = solve_sin_tridiag_general(pk_ex["k_max"], de=de_hat, rhoi=rhoi_hat, tau=tau, beta_i=beta_i, M=M_use, pade=True, subion_units=False)
            # Sub-ion asymptotic prediction in MHD units (v_{Al}/lambda):
            rho_eff_hat = rhoi_hat / np.sqrt(beta_i + 2.0 / (1.0 + 1.0 / tau))
            g_sub_asym = sin_ex["g_max_over_de_2_3"] * rho_eff_hat * (de_hat ** (2.0 / 3.0))
            # KAW turnover rate in MHD units for isotropic eddy (A=1): gamma_KAW = rho_eff_hat (at k*rho_i>>1) or 1 (at k*rho_i<<1)
            # Exact linear KAW frequency ratio omega_KAW / (k_par v_A) at k_perp = 1/lambda:
            b1 = 0.5 * (rhoi_hat**2)
            w1 = float(w_flr_gk_exact(np.array([b1]), rhoi_hat, tau=tau, beta_i=beta_i, pade=False)[0])
            kaw_factor = np.sqrt(w1 / (1.0 + de_hat**2))
            A_crit_exact = kaw_factor / pk_ex["g_max"]
            flr_transition.append({
                "beta_i": beta_i, "tau": tau, "lam_over_rhoi": lam_over_rhoi,
                "de_over_lam": de_hat, "rho_eff_over_lam": rho_eff_hat,
                "k_max_lam": pk_ex["k_max"], "g_max_mhd_units": pk_ex["g_max"],
                "g_max_pade": g_pd, "pade_rel_diff": abs(g_pd - pk_ex["g_max"]) / pk_ex["g_max"],
                "g_over_subion_asym": pk_ex["g_max"] / g_sub_asym,
                "kaw_dispersion_factor": kaw_factor,
                "A_crit_sin_inertial": A_crit_exact,
                "de_eff_over_de_eFLR": de_eff_over_de,
            })
    results["full_flr_transition"] = {"mhd_rho_exponent_check": mhd_rho_scan, "scale_and_beta_scan": flr_transition}
    print(f"      MHD Porcelli check g/(rho_i^(5/6) de^(2/3)) across 8x rho_i: {[round(r['g_over_rhoi56_de23'], 4) for r in mhd_rho_scan]}")

    print("[5/7] Flux-unfreezing comparison: electron inertia d_e vs resistivity (alpha=2) & hyper-resistivity (alpha=4,6)...")
    # Exact sub-ion sinusoidal growth rates for nu_H (-nabla^2)^alpha_H (spatial derivative order alpha = 2*alpha_H).
    # Exact Fredholm asymptotics: p_gamma = 1/(4*alpha_H), p_k = 1/(8*alpha_H),
    #   implied sub-ion E_B ~ k_perp^(-(32*alpha_H - 5)/(12*alpha_H - 1)) = -27/11 (-2.455), -59/23 (-2.565), -91/35 (-2.600).
    # Compare with Zhou, Liu & Loureiro (2023, arXiv:2208.02441 Eq. 19 / SM Eq. S18, where alpha = 2*alpha_H is the
    # spatial derivative order and n=2): -(7*n*alpha + 2*alpha + 2)/(3*n*alpha + 2) = -17/7 (-2.429), -33/13 (-2.538), -49/19 (-2.579).
    hyper_results = {}
    for alpha_H, nu_vals in [
        (1, [1e-2, 1e-3, 1e-4, 1e-5, 1e-6]),
        (2, [1e-4, 1e-6, 1e-8, 1e-10, 1e-12]),
        (3, [1e-6, 1e-9, 1e-12, 1e-15]),
    ]:
        rows = []
        for nu_H in nu_vals:
            M_u = 65536 if nu_H <= 1e-5 else 16384
            pk = find_peak_tridiag(de=0.0, nu_H=nu_H, alpha_H=alpha_H, rhoi=1e4, M=M_u, subion_units=True)
            rows.append({"nu_H": nu_H, "k_max": pk["k_max"], "g_max": pk["g_max"]})
        nus = np.array([r["nu_H"] for r in rows[-2:]])
        gs = np.array([r["g_max"] for r in rows[-2:]])
        ks = np.array([r["k_max"] for r in rows[-2:]])
        p_g = float(np.polyfit(np.log(nus), np.log(gs), 1)[0])
        p_k = float(np.polyfit(np.log(nus), np.log(ks), 1)[0])
        # Asymptotic Fredholm exact exponents & spectrum:
        p_g_exact = 1.0 / (4.0 * alpha_H)
        p_k_exact = 1.0 / (8.0 * alpha_H)
        s_B_fredholm_exact = (32.0 * alpha_H - 5.0) / (12.0 * alpha_H - 1.0)
        s_B_subion_emp = 1.0 + 2.0 * (2.0 + (2.0 * alpha_H - 2.0) * p_g) / (3.0 - p_g)
        # Zhou+2023 Eq. (19) / SM Eq. (S18) with spatial derivative order alpha = 2*alpha_H, n=2:
        alpha_deriv = 2 * alpha_H
        n_sin = 2
        s_B_zhou_eq19 = (7 * n_sin * alpha_deriv + 2 * alpha_deriv + 2) / (3 * n_sin * alpha_deriv + 2)
        hyper_results[f"alpha_{alpha_deriv}"] = {
            "alpha_H_laplacian_power": alpha_H,
            "alpha_spatial_deriv_order": alpha_deriv,
            "rows": rows,
            "empirical_p_gamma": p_g,
            "exact_fredholm_p_gamma": p_g_exact,
            "empirical_p_kmax": p_k,
            "exact_fredholm_p_kmax": p_k_exact,
            "implied_subion_EB_slope_empirical": -s_B_subion_emp,
            "exact_fredholm_subion_EB_slope": -s_B_fredholm_exact,
            "zhou2023_eq19_subion_heuristic_EB_slope": -s_B_zhou_eq19,
        }
        print(f"      alpha={alpha_deriv} (lap^{alpha_H}): g_max~nu^{p_g:.4f} (exact {p_g_exact:.4f}), k_max~nu^{p_k:.4f} (exact {p_k_exact:.4f}) => Fredholm E_B~k^{-s_B_fredholm_exact:.3f} vs Zhou Eq.19 k^{-s_B_zhou_eq19:.3f}")
    results["hyper_resistive_comparison"] = hyper_results

    print("[6/7] Complete quantitative (beta_i, tau, m_i/m_e, lambda/rho_i) regime phase diagram...")
    # Compute exact A_crit(beta_i, tau, m_i/m_e, lam/rho_i) with BOTH:
    #   (i) pure electron inertia d_e (exact in beta_e << 1), and
    #   (ii) electron-FLR-corrected effective flux-unfreezing scale d_eff = sqrt(d_e^2 + c_e * rho_e^2)
    #        with c_e = 1.0 (and sensitivity band c_e in [0.5, 2.0]) for beta_e >= 1.
    phase_diagram = []
    betas = [0.001, 0.003, 0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0, 30.0, 100.0]
    for mi_me in [1836.0, 100.0, 25.0]:
        for tau in [1.0, 0.2, 5.0]:
            if mi_me != 1836.0 and tau != 1.0:
                continue
            for bi in betas:
                be = bi / tau
                rhoi_over_de = np.sqrt(mi_me * bi)
                rho_eff_over_rhoi = 1.0 / np.sqrt(bi + 2.0 / (1.0 + 1.0 / tau))
                rho_eff_over_di = 1.0 / np.sqrt(1.0 + 2.0 / (bi * (1.0 + 1.0 / tau)))
                # Spectral break scale k_break * rho_i where KAW dispersion crosses 1:
                # omega_KAW / omega_A = k_perp * rho_eff = 1 => k_break = 1 / rho_eff
                k_break_rhoi = 1.0 / rho_eff_over_rhoi
                k_break_di = 1.0 / rho_eff_over_di
                # Effective sub-ion inertial-range width R_sub = min(rho_i, d_i) / d_eff = rho_eff / d_eff!
                # Wait: KAW range spans from lambda_break = rho_eff down to d_eff!
                # Check: at low beta, lambda_break = rho_i*sqrt((1+1/tau)/2) ~ rho_i; at high beta, lambda_break = d_i!
                d_eff_over_de = np.sqrt(1.0 + be)
                d_eff_lo_over_de = np.sqrt(1.0 + 0.5 * be)
                d_eff_hi_over_de = np.sqrt(1.0 + 2.0 * be)
                lam_break_over_deff = (rho_eff_over_rhoi * rhoi_over_de) / d_eff_over_de

                # Evaluate exact A_crit at TWO key sub-ion reference scales:
                #   (1) entry scale lambda_entry = 0.5 * lambda_break (top of KAW range), and
                #   (2) mid-KAW scale lambda_mid = 0.25 * rho_i (fixed fraction of rho_i).
                lam_entry_over_deff = 0.5 * lam_break_over_deff
                lam_mid_over_deff = 0.25 * rhoi_over_de / d_eff_over_de

                # Use exact Chebyshev/tridiag value where lam/d_eff > 2, else flag "at/below electron scale"
                def exact_Acrit_sin(lam_over_d):
                    if lam_over_d <= 2.2:
                        return None  # already at electron scale (d_eff ~ lambda)
                    d_hat = 1.0 / lam_over_d
                    pk = find_peak_tridiag(de=d_hat, rhoi=1e4, M=16384 if d_hat > 0.01 else 65536, subion_units=True)
                    # Note: must also fit at least one mode k_min = 2*pi/A < 1 => A > 2*pi!
                    return float(max(1.0 / pk["g_max"], 2.0 * np.pi))

                def exact_Acrit_harris(lam_over_d):
                    if lam_over_d <= 2.2:
                        return None
                    d_hat = 1.0 / lam_over_d
                    pk = find_peak_cheb(d_hat, "harris", N=144, Lx=18.0)
                    return float(max(1.0 / pk["g_max"], 2.0 * np.pi))

                Ac_entry_sin = exact_Acrit_sin(lam_entry_over_deff)
                Ac_entry_har = exact_Acrit_harris(lam_entry_over_deff)
                Ac_mid_sin = exact_Acrit_sin(lam_mid_over_deff)
                Ac_mid_sin_lo = exact_Acrit_sin(0.25 * rhoi_over_de / d_eff_hi_over_de)  # larger d_eff -> smaller A_crit
                Ac_mid_sin_hi = exact_Acrit_sin(0.25 * rhoi_over_de / d_eff_lo_over_de)

                phase_diagram.append({
                    "mi_me": mi_me, "tau": tau, "beta_i": bi, "beta_e": be,
                    "rhoi_over_de": rhoi_over_de,
                    "rho_eff_over_rhoi": rho_eff_over_rhoi,
                    "rho_eff_over_di": rho_eff_over_di,
                    "k_break_rhoi": k_break_rhoi,
                    "k_break_di": k_break_di,
                    "d_eff_over_de": d_eff_over_de,
                    "kaw_range_width_rhoeff_over_deff": lam_break_over_deff,
                    "A_crit_sin_at_half_break": Ac_entry_sin,
                    "A_crit_harris_at_half_break": Ac_entry_har,
                    "A_crit_sin_at_025_rhoi": Ac_mid_sin,
                    "A_crit_sin_at_025_rhoi_eFLR_band": [Ac_mid_sin_lo, Ac_mid_sin_hi],
                })
    results["phase_diagram"] = phase_diagram

    print("[7/7] Exact discrete-sheet benchmarks for Part 2 nonlinear code validation...")
    # Precompute exact linear tearing growth rates for sinusoidal sheet f(x)=sin(x) on [0, 2pi] x [0, Ly]
    # at the exact Part 2 parameters: de in {0.10, 0.15, 0.20}, ky in {0.25, 0.50}, plus hyper-resistive nu_H!
    p2_bench = []
    for de in [0.10, 0.15, 0.20]:
        for ky in [0.25, 0.50]:
            g_ch, t_ch, _ = solve_subion_cheb(ky, de, "sin", N=160, eq_inertia=False)
            g_ch_eq, _, _ = solve_subion_cheb(ky, de, "sin", N=160, tau=1.0, eq_inertia=True)
            g_tr = solve_sin_tridiag_general(ky, de=de, rhoi=1e4, M=16384, subion_units=True)
            p2_bench.append({
                "type": "electron_inertia", "de": de, "ky": ky,
                "gamma_cheb_no_eqin": g_ch, "gamma_tridiag_no_eqin": g_tr,
                "gamma_cheb_eqin_tau1": g_ch_eq,
                "rel_diff_cheb_tridiag": abs(g_ch - g_tr) / g_ch,
            })
    # Hyper-resistive (alpha_H=2, nu_H * nabla^4) benchmark matched to de=0.15, ky=0.50
    for nu_H in [1e-3, 3e-4, 1e-4]:
        for ky in [0.25, 0.50]:
            g_hr = solve_sin_tridiag_general(ky, de=0.0, nu_H=nu_H, alpha_H=2, rhoi=1e4, M=16384, subion_units=True)
            p2_bench.append({"type": "hyper_resistive_alpha2", "nu_H": nu_H, "ky": ky, "gamma_tridiag": g_hr})
    results["part2_validation_benchmarks"] = p2_bench

    results["runtime_seconds"] = time.time() - t0
    out_path = os.path.join(out_dir, "part1_results.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"DONE Part 1 in {results['runtime_seconds']:.2f}s -> {out_path}")


if __name__ == "__main__":
    main()
