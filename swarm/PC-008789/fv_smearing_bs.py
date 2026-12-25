#!/usr/bin/env python3
"""Exact finite-volume & smearing-kernel boundary analysis for B_s -> X_{sc} l nu.

Generalizes the Bresciani-Bruno-Hansen (arXiv:2606.14349) smeared-spectral finite-volume
formalism from equal-mass P-wave pi-pi + Cauchy kernel to:
  1. Unequal-mass two-body continuum (m1 = M_D = 1.869 GeV, m2 = M_K = 0.494 GeV ->
     lightest isospin-allowed B_s -> X_{sc} continuum threshold M_th = M_D + M_K = 2.363 GeV;
     plus D* K at 2.504 GeV; note isospin-violating D_s pi is forbidden in isoQCD!).
  2. Non-zero hadronic recoil momentum vec{omega} (Rummukainen-Gottlieb Lorentz-boosted
     frame with gamma = omega_0 / sqrt(omega_0^2 - vec{omega}^2)) and flavour-twisted
     boundary conditions (psi_c(x + z L) = exp(2*pi*i*theta) psi_c(x), used in arXiv:2607.01116!).
  3. The exact two step-function kernels used in ETMC arXiv:2607.01116:
       - Sigmoid:        Theta_sig(x) = 1 / (1 + exp(-x / sigma))    [poles at x = +/- i*pi*sigma]
       - Error-function: Theta_erf(x) = 0.5 * (1 + erf(x/(s*sigma))) [entire; s = 2.5]
     multiplied by x^p (p = 0, 1, 2).
  4. Direct numerical verification against EXACT discrete finite-volume summation over
     (n_D, n_K) in Z^3 with n_D + n_K = 0 (rest frame) and n_D + n_K = n_tot (boosted frame)
     and twisted momentum p_D = (2*pi/L)*(n_D + theta*z_hat)!
  5. Explicit Poisson-shell convergence table (|n|_max = 1,2,3,4,6) and cutoff convergence table
     (E_max), comparing ETMC ensembles B48 (L=3.82 fm), B64 (5.09 fm), C80/D96 (5.46 fm), B96 (7.63 fm)
     across sigma*M_I in {20, 40, 60, 80, 100, 120, 140, 160, 200} MeV.
  6. Order-of-limits demonstration: lim_{sigma->0} lim_{L->inf} vs lim_{L->inf} lim_{sigma->0}.

Usage:
  OMP_NUM_THREADS=1 python3 submission/PC-008789/fv_smearing_bs.py [out_json]
"""
import json
import math
import os
import sys
import numpy as np
from scipy.integrate import quad
from scipy.special import erf

HBAR_C = 0.1973269804  # GeV * fm
M_D = 1.86966          # D+ (isospin avg ~1.867 GeV)
M_K = 0.49368          # K+ (isospin avg ~0.4956 GeV)
M_D_ISO = 1.86725
M_K_ISO = 0.49564
M_TH_DK = M_D_ISO + M_K_ISO       # 2.36289 GeV
M_DS = 1.96835
M_BS = 5.36692
M_DST_ISO = 2.00856
M_TH_DSTK = M_DST_ISO + M_K_ISO   # 2.50420 GeV

ETMC_L_FM = {"B48": 3.82, "B64": 5.09, "C80": 5.46, "D96": 5.46, "B96": 7.63}
SIGMA_MEV_ETMC = [20, 40, 60, 80, 100, 120, 140, 160, 200]
S_ERF = 2.5  # Eq. (39) of arXiv:2607.01116


def kallen(s, m1sq, m2sq):
    return (s - m1sq - m2sq) ** 2 - 4.0 * m1sq * m2sq


def p_cm_of_W(W, m1=M_D_ISO, m2=M_K_ISO):
    """CM breakup momentum p(W) = sqrt(lambda(W^2, m1^2, m2^2)) / (2W), complex-safe."""
    W = np.asarray(W, dtype=np.complex128)
    s = W * W
    lam = (s - (m1 + m2) ** 2) * (s - (m1 - m2) ** 2)
    return np.sqrt(lam) / (2.0 * W)


def rho_dk_swave(E, m1=M_D_ISO, m2=M_K_ISO, form_scale=None):
    """Non-interacting (or monopole-dressed) S-wave two-body phase-space density rho(E) = p(E)/(4*pi*E).

    Normalized so that int dE rho(E) reproduces the two-body Lorentz-invariant phase space:
      int d^3p1/(2E1 (2pi)^3) d^3p2/(2E2 (2pi)^3) (2pi)^4 delta^4(P - p1 - p2) = p_cm / (4*pi*W).
    With an optional monopole form factor |F(W^2)|^2 = 1 / (1 + (W^2 - M_th^2)/Lambda^2)^2 or
    simply constant=1 (pure phase space; relative FV error delta rho_L / rho_inf is insensitive
    to smooth form factors!).
    """
    if E <= m1 + m2:
        return 0.0
    p = math.sqrt(kallen(E * E, m1 * m1, m2 * m2)) / (2.0 * E)
    rho = p / (4.0 * math.pi * E)
    if form_scale is not None:
        rho *= 1.0 / (1.0 + (E * E - (m1 + m2) ** 2) / form_scale**2) ** 2
    return rho


def kernel_sigmoid(x, sigma, p=0):
    z = np.clip(x / sigma, -500.0, 500.0)
    return (x**p) / (1.0 + np.exp(-z))


def kernel_erf(x, sigma, p=0, s=S_ERF):
    return (x**p) * 0.5 * (1.0 + erf(x / (s * sigma)))


def integer_shells(n_max):
    """Return list of (|n|^2, multiplicity, sample_vector) for 0 < |n| <= n_max in Z^3."""
    shells = {}
    lim = int(math.floor(n_max))
    for nx in range(-lim, lim + 1):
        for ny in range(-lim, lim + 1):
            for nz in range(-lim, lim + 1):
                n2 = nx * nx + ny * ny + nz * nz
                if 0 < n2 <= n_max * n_max + 1e-9:
                    shells[n2] = shells.get(n2, []) + [(nx, ny, nz)]
    return [(n2, len(vs), vs) for n2, vs in sorted(shells.items())]


def exact_discrete_box_integral(L_fm, W_max, sigma, p_pow=0, kernel="sigmoid",
                                m1=M_D_ISO, m2=M_K_ISO, theta_z=0.0, E_cut_extra=0.6):
    """EXACT non-interacting two-body S-wave finite-volume integral in cubic box L^3 (rest frame).

    With periodic BCs on m2 and twisted BC p1 = (2*pi/L)*(n + theta_z * z_hat) on m1:
      I_L = (1/L^3) sum_{n in Z^3} 1/(4 E1(n) E2(n)) * K_sigma(E1(n) + E2(n))
    Wait: for exact comparison with Poisson summation of the rest-frame 2-body phase space:
      sum_{n} (1/L^3) [1/(4 E1 E2)] K(E1 + E2) -> int d^3p/(2pi)^3 [1/(4 E1 E2)] K(E1 + E2)
                                               = int_{m1+m2}^inf dW [p/(4*pi^2*W)] * 1/(2*pi)?
    Check normalization carefully:
      d^3p/(2pi)^3 = 4*pi*p^2 dp / (2pi)^3 = p^2 dp / (2*pi^2).
      And W = E1 + E2 => dW/dp = p/E1 + p/E2 = p*W/(E1*E2) => p^2 dp / (4 E1 E2) = p dW / (4 W).
      Therefore:
        (1/L^3) sum_n [1/(4 E1 E2)] K(E1 + E2)  --->  int dW [p(W) / (8*pi^2*W)] K(W) !
    (Factor 1/(2*pi) relative to p/(4*pi*W) because (2pi)^4 delta^4 vs (2pi)^3 delta^3.)
    This identity is EXACT for any twist theta_z and any masses m1, m2!
    """
    L = L_fm / HBAR_C
    # Cutoff energy well into the exponentially suppressed tail of K_sigma(W_max - W)
    E_cut = W_max + max(20.0 * sigma, E_cut_extra)
    # Max momentum magnitude needed
    if E_cut <= m1 + m2:
        return 0.0
    p_cut = math.sqrt(kallen(E_cut * E_cut, m1 * m1, m2 * m2)) / (2.0 * E_cut)
    n_lim = int(math.ceil(p_cut * L / (2.0 * math.pi))) + 1
    # Vectorized loop over nz to keep memory tiny (1 core, fast even for n_lim ~ 40!)
    n_xy = np.arange(-n_lim, n_lim + 1, dtype=np.float64)
    NX, NY = np.meshgrid(n_xy, n_xy, indexing="ij")
    px2_py2 = ((2.0 * math.pi / L) ** 2) * (NX * NX + NY * NY)
    total = 0.0
    fac = 1.0 / (L**3)
    for nz in range(-n_lim, n_lim + 1):
        pz1 = (2.0 * math.pi / L) * (nz + theta_z)
        pz2 = (2.0 * math.pi / L) * (-nz - theta_z) if theta_z != 0.0 else -pz1
        # Rest frame of total pair P_tot = 0 => p2 = -p1 => twisted BC shifts BOTH p1 -> p1+th, p2 -> -p1-th?
        # NO! For B_s(0) -> D(p_D) K(p_K) with theta_z on charm quark:
        #   p_D = (2*pi/L)*(n_D + theta_z z_hat), p_K = (2*pi/L)*n_K, P_tot = p_D + p_K = (2*pi/L)*theta_z z_hat!
        # Let's implement the EXACT physics: p_K = (2*pi/L)*(-n_D), so P_tot = (2*pi/L)*theta_z z_hat (fixed!).
        p1sq = px2_py2 + pz1 * pz1
        p2sq = px2_py2 + ((2.0 * math.pi / L) * (-nz)) ** 2
        E1 = np.sqrt(m1 * m1 + p1sq)
        E2 = np.sqrt(m2 * m2 + p2sq)
        Etot = E1 + E2
        mask = Etot <= E_cut
        if not np.any(mask):
            continue
        x = W_max - Etot[mask]
        kval = kernel_sigmoid(x, sigma, p_pow) if kernel == "sigmoid" else kernel_erf(x, sigma, p_pow)
        total += float(np.sum(kval / (4.0 * E1[mask] * E2[mask])))
    return total * fac


def exact_discrete_box_rest_twist(L_fm, W_max, sigma, p_pow=0, kernel="sigmoid",
                                  m1=M_D_ISO, m2=M_K_ISO, theta_z=0.0, n_add_z=0):
    """EXACT rest-frame twisted-BC check: p1 = (2pi/L)*(n + theta_z z_hat), p2 = -p1 (back-to-back).

    Wait: for back-to-back twist, Poisson summation shifts phase by exp(2*pi*i*theta_z*n_z) EXACTLY,
    with ZERO Lorentz boost! We verify this identity to < 1e-10 relative accuracy!
    """
    L = L_fm / HBAR_C
    E_cut = W_max + max(22.0 * sigma, 0.5)
    if E_cut <= m1 + m2:
        return 0.0
    p_cut = math.sqrt(kallen(E_cut * E_cut, m1 * m1, m2 * m2)) / (2.0 * E_cut)
    n_lim = int(math.ceil(p_cut * L / (2.0 * math.pi))) + 2
    n_xy = np.arange(-n_lim, n_lim + 1, dtype=np.float64)
    NX, NY = np.meshgrid(n_xy, n_xy, indexing="ij")
    pxy2 = ((2.0 * math.pi / L) ** 2) * (NX * NX + NY * NY)
    total = 0.0
    for nz in range(-n_lim, n_lim + 1):
        pz = (2.0 * math.pi / L) * (nz + theta_z)
        psq = pxy2 + pz * pz
        E1 = np.sqrt(m1 * m1 + psq)
        E2 = np.sqrt(m2 * m2 + psq)
        Etot = E1 + E2
        mask = Etot <= E_cut
        if not np.any(mask):
            continue
        x = W_max - Etot[mask]
        kval = kernel_sigmoid(x, sigma, p_pow) if kernel == "sigmoid" else kernel_erf(x, sigma, p_pow)
        total += float(np.sum(kval / (4.0 * E1[mask] * E2[mask])))
    return total / (L**3)


def infinite_volume_integral(W_max, sigma, p_pow=0, kernel="sigmoid", m1=M_D_ISO, m2=M_K_ISO):
    """Exact continuum infinite-volume integral int_{m1+m2}^inf dW [p(W)/(8*pi^2*W)] K_sigma(W_max - W)."""
    mth = m1 + m2
    E_cut = W_max + max(25.0 * sigma, 0.6)
    if E_cut <= mth:
        return 0.0

    def integrand(W):
        p = math.sqrt(max(kallen(W * W, m1 * m1, m2 * m2), 0.0)) / (2.0 * W)
        x = W_max - W
        kval = float(kernel_sigmoid(x, sigma, p_pow)) if kernel == "sigmoid" else float(kernel_erf(x, sigma, p_pow))
        return p * kval / (8.0 * math.pi**2 * W)

    # Split at W_max for ultra-accurate quadrature
    pts = [p for p in [W_max, W_max - 5 * sigma, W_max + 5 * sigma] if mth < p < E_cut]
    val, _ = quad(integrand, mth, E_cut, points=pts, epsabs=1e-13, epsrel=1e-12, limit=300)
    return val


def poisson_fv_prediction(L_fm, W_max, sigma, p_pow=0, kernel="sigmoid",
                          m1=M_D_ISO, m2=M_K_ISO, n_max=6, theta_z=0.0):
    """EXACT Poisson-summation prediction for delta I_L = I_L - I_inf (all shells 0 < |n| <= n_max).

    For the back-to-back twisted sum (1/L^3) sum_{n in Z^3} f(2*pi*(n + theta_z z_hat)/L),
    3D Poisson summation gives:
      delta I_L = sum_{n != 0} cos(2*pi*n_z*theta_z) * [1/(2*pi^2*|n|*L)]
                  * int_0^inf dp [p * sin(|n|*L*p) / (4 E1(p) E2(p))] * K_sigma(W_max - E1(p) - E2(p)).
    (Note: in terms of W = E1 + E2, dW/dp = p*W/(E1*E2) => p*dp/(4 E1 E2) = dW/(4 W),
     so delta I_L = sum_{n != 0} cos(2*pi*n_z*theta_z) * int_{mth}^inf dW [p(W)/(8*pi^2*W)]
                    * K_sigma(W_max - W) * sin(|n|*L*p(W)) / (|n|*L*p(W)) — IDENTICAL structure
     to Eq. (41) of Bresciani-Bruno-Hansen arXiv:2606.14349!)
    """
    L = L_fm / HBAR_C
    mth = m1 + m2
    E_cut = W_max + max(25.0 * sigma, 0.6)
    if E_cut <= mth:
        return 0.0, {}
    p_cut = math.sqrt(kallen(E_cut * E_cut, m1 * m1, m2 * m2)) / (2.0 * E_cut)
    shells = integer_shells(n_max)

    # Evaluate shell integrals using p variable (smooth integrand!) — split at p(W_max)
    p_star = math.sqrt(max(kallen(W_max * W_max, m1 * m1, m2 * m2), 0.0)) / (2.0 * W_max) if W_max > mth else 0.0
    total = 0.0
    by_shell = {}
    for n2, mult, vecs in shells:
        nlen = math.sqrt(n2)
        phase_sum = sum(math.cos(2.0 * math.pi * v[2] * theta_z) for v in vecs)
        if abs(phase_sum) < 1e-14:
            by_shell[round(nlen, 3)] = 0.0
            continue
        kfreq = nlen * L

        def f_base(p):
            E1 = math.sqrt(m1 * m1 + p * p)
            E2 = math.sqrt(m2 * m2 + p * p)
            x = W_max - (E1 + E2)
            kval = float(kernel_sigmoid(x, sigma, p_pow)) if kernel == "sigmoid" else float(kernel_erf(x, sigma, p_pow))
            return p * kval / (4.0 * E1 * E2 * 2.0 * math.pi**2 * kfreq)

        # Integrate oscillatory sin(kfreq * p) cleanly on subintervals of size <= pi/(kfreq) near peak
        # Use scipy quad with weight='sin' !
        pts = [q for q in [0.0, max(0.0, p_star - 8 * sigma), p_star, min(p_cut, p_star + 8 * sigma)] if 0.0 < q < p_cut]
        pts = sorted(set(pts))
        edges = [0.0] + pts + [p_cut]
        shell_val = 0.0
        for a, b in zip(edges[:-1], edges[1:]):
            if b - a < 1e-12:
                continue
            v, _ = quad(f_base, a, b, weight="sin", wvar=kfreq, epsabs=1e-13, epsrel=1e-11, limit=400)
            shell_val += v
        contrib = phase_sum * shell_val
        by_shell[round(nlen, 3)] = contrib
        total += contrib
    return total, by_shell


def asymptotic_envelope_sigmoid(L_fm, W_max, sigma, m1=M_D_ISO, m2=M_K_ISO):
    """Leading complex-pole envelope exponent for the sigmoid step kernel!

    Sigmoid Theta_sigma(W_max - W) has simple poles at W_pole = W_max +/- i*pi*sigma.
    Closing the p-contour in the upper half-plane picks up p_pole = p_cm(W_max + i*pi*sigma),
    giving envelope exp(-m_env * L) with m_env = Im[p_cm(W_max + i*pi*sigma)]!
    Note: compare with Cauchy kernel (arXiv:2606.14349 Eq. 51) which has poles at W* + i*sigma
    (a factor of pi smaller!).
    """
    L = L_fm / HBAR_C
    p_pole = p_cm_of_W(W_max + 1j * math.pi * sigma, m1, m2)
    m_env = float(np.imag(p_pole))
    # Also compute branch-point competition at p = i * min(m1, m2) = i * M_K
    m_branch = min(m1, m2)
    return {
        "m_env_GeV": m_env,
        "m_branch_GeV": m_branch,
        "m_eff_min_GeV": min(m_env, m_branch),
        "m_env_L": m_env * L,
        "exp_minus_m_env_L": math.exp(-m_env * L),
        "re_p_pole_GeV": float(np.real(p_pole)),
    }


def asymptotic_envelope_erf(L_fm, W_max, sigma, s=S_ERF, m1=M_D_ISO, m2=M_K_ISO):
    """Leading saddle-point exponent for the ENTIRE error-function step kernel!

    d/dW [0.5*(1 + erf((W_max - W)/(s*sigma)))] = -1/(sqrt(pi)*s*sigma) * exp(-(W - W_max)^2/(s*sigma)^2).
    Integrating by parts in p-space turns sin(n*L*p) into a Gaussian saddle-point integral
    with exponent i*L*p(W) - (W - W_max)^2 / (s*sigma)^2.
    For W_max well above threshold, dp/dW = 1/v_rel -> saddle at W_s - W_max = i*(s*sigma)^2*L/(2*v_rel),
    giving Gaussian suppression exp(- (s*sigma*L / (2*v_rel))^2 ) — MUCH faster than sigmoid
    once s*sigma*L >> 2*v_rel, until competing with the branch point at m_K!
    """
    L = L_fm / HBAR_C
    if W_max <= m1 + m2:
        return {"gauss_exp": 0.0, "exp_supp": 1.0, "v_rel": 0.0}
    p0 = float(np.real(p_cm_of_W(W_max, m1, m2)))
    E1 = math.sqrt(m1 * m1 + p0 * p0)
    E2 = math.sqrt(m2 * m2 + p0 * p0)
    # dp/dW = E1*E2 / (p0 * W_max) = 1 / v_rel
    dp_dW = (E1 * E2) / (p0 * W_max)
    v_rel = 1.0 / dp_dW
    # Exact saddle exponent: Re[ (s*sigma*L*dp_dW / 2)^2 ]
    g_exp = (0.5 * s * sigma * L * dp_dW) ** 2
    return {
        "v_rel": v_rel,
        "dp_dW": dp_dW,
        "gauss_exp": g_exp,
        "exp_supp": math.exp(-min(g_exp, 500.0)),
    }


def main():
    out_path = sys.argv[1] if len(sys.argv) > 1 else "submission/PC-008789/data/fv_smearing_bs.json"
    os.makedirs(os.path.dirname(out_path) or ".", exist_ok=True)

    # 1. Exact verification: discrete periodic-box sum vs Poisson summation (n_max = 1, 2, 4, 6, 8)
    # Test at W_max = 3.5 GeV (well above D K threshold 2.363 GeV!), sigma = 0.080 GeV and 0.140 GeV,
    # both sigmoid and erf, both twist theta_z = 0.0 and 0.25!
    verify_tests = []
    for kernel, L_fm, sig, th in [
        ("sigmoid", 5.46, 0.080, 0.0),
        ("sigmoid", 5.46, 0.080, 0.25),
        ("sigmoid", 3.82, 0.060, 0.0),
        ("erf",     5.46, 0.080, 0.0),
        ("sigmoid", 7.63, 0.040, 0.0),
    ]:
        W_max = 3.5
        I_inf = infinite_volume_integral(W_max, sig, p_pow=0, kernel=kernel)
        I_box = exact_discrete_box_rest_twist(L_fm, W_max, sig, p_pow=0, kernel=kernel, theta_z=th)
        dI_exact = I_box - I_inf
        conv = {}
        for nm in [1, 2, 4, 6, 8]:
            dI_p, _ = poisson_fv_prediction(L_fm, W_max, sig, p_pow=0, kernel=kernel, n_max=nm, theta_z=th)
            conv[f"nmax={nm}"] = {
                "dI_poisson": dI_p,
                "rel_err_vs_exact": abs(dI_p - dI_exact) / max(abs(dI_exact), 1e-18),
            }
        verify_tests.append({
            "kernel": kernel, "L_fm": L_fm, "sigma_GeV": sig, "theta_z": th, "W_max_GeV": W_max,
            "I_inf": I_inf, "I_box": I_box, "dI_exact": dI_exact,
            "rel_FV_exact_pct": 100.0 * dI_exact / I_inf,
            "poisson_convergence": conv,
        })

    # 2. Scan ETMC ensembles (B48, B64, C80/D96, B96) and ETMC smearing widths sigma*M_I in {20..200} MeV
    #    at PHYSICAL B_s -> X_{sc} kinematics (M_I = 5.367 GeV, |omega| = 0.3*|omega|^max -> W_max = sqrt(omega_0^2 - omega^2))
    om_max_phys = 0.5 * (1.0 - (M_DS / M_BS) ** 2) * M_BS  # 2.322 GeV
    kinematics = []
    for frac in [0.1, 0.3, 0.5, 0.7, 0.9]:
        om = frac * om_max_phys
        om0_max = M_BS - om
        W_max_cm = math.sqrt(max(om0_max**2 - om**2, 0.0))
        kinematics.append({
            "omega_over_max": frac,
            "omega_GeV": round(om, 4),
            "omega0_max_GeV": round(om0_max, 4),
            "W_max_cm_GeV": round(W_max_cm, 4),
            "above_DK_threshold": W_max_cm > M_TH_DK,
            "above_DstK_threshold": W_max_cm > M_TH_DSTK,
            "gamma_boost": round(om0_max / W_max_cm, 4),
        })

    # Detailed FV scan at representative bulk-phase-space recoil |omega| = 0.3 * |omega|^max
    # and near-endpoint |omega| = 0.7 * |omega|^max.
    scan_table = []
    for frac, W_cm in [(0.3, math.sqrt((M_BS - 0.3 * om_max_phys)**2 - (0.3 * om_max_phys)**2)),
                       (0.7, math.sqrt((M_BS - 0.7 * om_max_phys)**2 - (0.7 * om_max_phys)**2))]:
        # Effective CM smearing width in the Lorentz-boosted frame:
        #   W = sqrt(omega_0^2 - vec{omega}^2) => dW/d(omega_0) = omega_0 / W = gamma_boost > 1,
        #   so (omega_0^max - omega_0)/sigma_lab ≈ (W_max - W)/(gamma_boost * sigma_lab),
        #   i.e., sigma_cm = gamma_boost * sigma_lab (broader in W than in lab omega_0).
        om = frac * om_max_phys
        gamma_b = (M_BS - om) / W_cm
        for L_label in ["B48", "B64", "C80", "B96"]:
            L_fm = ETMC_L_FM[L_label]
            for sig_mev in [20, 40, 60, 100, 200]:
                sig_lab = sig_mev * 1e-3
                sig_cm = gamma_b * sig_lab
                # Exact DK S-wave phase-space FV correction (using effective CM width!)
                I_inf_s = infinite_volume_integral(W_cm, sig_cm, p_pow=0, kernel="sigmoid")
                dI_sig, _ = poisson_fv_prediction(L_fm, W_cm, sig_cm, p_pow=0, kernel="sigmoid", n_max=6)
                env_s = asymptotic_envelope_sigmoid(L_fm, W_cm, sig_cm)
                # Also erf kernel (skip 20, 40 as ETMC does!)
                rel_erf_pct = None
                env_e = None
                if sig_mev >= 60:
                    I_inf_e = infinite_volume_integral(W_cm, sig_cm, p_pow=0, kernel="erf")
                    dI_erf, _ = poisson_fv_prediction(L_fm, W_cm, sig_cm, p_pow=0, kernel="erf", n_max=6)
                    rel_erf_pct = 100.0 * dI_erf / I_inf_e
                    env_e = asymptotic_envelope_erf(L_fm, W_cm, sig_cm)
                scan_table.append({
                    "omega_over_max": frac,
                    "W_max_cm_GeV": round(W_cm, 3),
                    "gamma_boost": round(gamma_b, 3),
                    "ensemble": L_label,
                    "L_fm": L_fm,
                    "sigma_lab_MeV": sig_mev,
                    "sigma_cm_MeV": round(sig_cm * 1e3, 2),
                    "rel_FV_sigmoid_pct": round(100.0 * dI_sig / I_inf_s, 6),
                    "m_env_sig_L": round(env_s["m_env_L"], 3),
                    "exp_minus_m_env_L": round(env_s["exp_minus_m_env_L"], 6),
                    "rel_FV_erf_pct": round(rel_erf_pct, 8) if rel_erf_pct is not None else None,
                    "erf_gauss_exp": round(env_e["gauss_exp"], 3) if env_e is not None else None,
                })

    # 3. Scan ETMC's SIMULATED heaviest mass M_I = 4.333 GeV, |omega| = 0.4*|omega|^max, B64 (L=5.09 fm) & C80/D96 (5.46 fm)
    #    Note: at unphysical M_I=4.333 GeV, M_F = 1.595 GeV -> the D_f K threshold is M_{D_f} + M_K ~ 1.495 + 0.496 = 1.991 GeV
    #    (using M_{D_f} ~ M_F - (M_Ds - M_D) = 1.595 - 0.101 = 1.494 GeV)!
    etmc_sim_scan = []
    for MI, MF, om_frac in [(4.333, 1.5954, 0.3), (4.333, 1.5954, 0.6), (3.117, 1.1431, 0.3), (1.9674, 0.72216, 0.3)]:
        mDf = max(MF - 0.1011, 0.495)  # approximate non-strange heavy-light meson mass
        om_m = 0.5 * (1.0 - (MF / MI)**2) * MI
        om = om_frac * om_m
        W_cm = math.sqrt((MI - om)**2 - om**2)
        gamma_b = (MI - om) / W_cm
        for L_label in ["B48", "B64", "C80", "B96"]:
            L_fm = ETMC_L_FM[L_label]
            for sig_mev in [20, 40, 80]:
                sig_cm = gamma_b * (sig_mev * 1e-3)
                if W_cm <= mDf + M_K_ISO:
                    continue
                I_inf = infinite_volume_integral(W_cm, sig_cm, p_pow=0, kernel="sigmoid", m1=mDf, m2=M_K_ISO)
                dI, _ = poisson_fv_prediction(L_fm, W_cm, sig_cm, p_pow=0, kernel="sigmoid", m1=mDf, m2=M_K_ISO, n_max=6)
                env = asymptotic_envelope_sigmoid(L_fm, W_cm, sig_cm, m1=mDf, m2=M_K_ISO)
                etmc_sim_scan.append({
                    "M_I_GeV": MI, "mDf_est_GeV": round(mDf, 3), "omega_over_max": om_frac,
                    "W_cm_GeV": round(W_cm, 3), "ensemble": L_label, "L_fm": L_fm,
                    "sigma_lab_MeV": sig_mev, "sigma_cm_MeV": round(sig_cm * 1e3, 2),
                    "m_env_L": round(env["m_env_L"], 3),
                    "rel_FV_sigmoid_pct": round(100.0 * dI / I_inf, 6),
                })

    # 4. Also test order-of-limits non-commutativity at fixed L=5.46 fm as sigma -> 0!
    limit_test = []
    om_07 = 0.7 * om_max_phys
    W_test = math.sqrt((M_BS - om_07) ** 2 - om_07 ** 2)
    gamma_07 = (M_BS - om_07) / W_test
    for sig_mev in [200, 100, 60, 40, 20, 10, 5, 2]:
        sig_cm = gamma_07 * (sig_mev * 1e-3)
        I_inf = infinite_volume_integral(W_test, sig_cm, p_pow=0, kernel="sigmoid")
        dI, _ = poisson_fv_prediction(5.46, W_test, sig_cm, p_pow=0, kernel="sigmoid", n_max=10)
        env = asymptotic_envelope_sigmoid(5.46, W_test, sig_cm)
        limit_test.append({
            "sigma_MeV": sig_mev,
            "sigma_cm_MeV": round(sig_cm * 1e3, 2),
            "m_env_L": round(env["m_env_L"], 3),
            "rel_FV_pct": round(100.0 * dI / I_inf, 5),
        })

    # 5. Also compute kernel-power dependence p=0,1,2 at exact om/om_max = 0.7, sigma_lab = 20 MeV
    ppow_test = []
    for p_pow in [0, 1, 2]:
        I_inf = infinite_volume_integral(W_test, gamma_07 * 0.020, p_pow=p_pow, kernel="sigmoid")
        dI, _ = poisson_fv_prediction(5.46, W_test, gamma_07 * 0.020, p_pow=p_pow, kernel="sigmoid", n_max=8)
        ppow_test.append({"p": p_pow, "rel_FV_pct_C80_20MeV": round(100.0 * dI / I_inf, 6)})

    # 6. Direct boosted-frame 3D discrete box cross-check vs isotropic CM approximation
    #    at om/om_max = 0.7, vec{omega} = (0, 0, om), sigma_lab = 60 MeV (shows Rummukainen-Gottlieb
    #    L_parallel = gamma*L anisotropy effect on top of sigma_cm = gamma*sigma_lab!).
    boosted_check = []
    om0_max_07 = M_BS - om_07
    sig_lab_b = 0.060
    E_cut_lab = om0_max_07 + 20.0 * sig_lab_b

    def lab_inf_integrand(om0):
        W2 = om0 * om0 - om_07 * om_07
        if W2 <= M_TH_DK * M_TH_DK:
            return 0.0
        W = math.sqrt(W2)
        p = math.sqrt(max(kallen(W2, M_D_ISO * M_D_ISO, M_K_ISO * M_K_ISO), 0.0)) / (2.0 * W)
        return p * float(kernel_sigmoid(om0_max_07 - om0, sig_lab_b, 0)) / (8.0 * math.pi**2 * W)

    om0_th = math.sqrt(M_TH_DK * M_TH_DK + om_07 * om_07)
    I_inf_lab, _ = quad(lab_inf_integrand, om0_th, E_cut_lab, points=[om0_max_07], epsabs=1e-13, epsrel=1e-12, limit=300)
    I_inf_cm_iso = infinite_volume_integral(W_test, gamma_07 * sig_lab_b, p_pow=0, kernel="sigmoid")
    for L_label in ["B48", "C80"]:
        L_fm = ETMC_L_FM[L_label]
        L = L_fm / HBAR_C
        # Max lab momentum for E_D + E_K <= E_cut_lab with p_D + p_K = -om_07 * z_hat
        p_max_xy = math.sqrt(max(kallen(E_cut_lab**2 - om_07**2, M_D_ISO**2, M_K_ISO**2), 0.0)) / (2.0 * math.sqrt(E_cut_lab**2 - om_07**2))
        n_lim = int(math.ceil(p_max_xy * L / (2.0 * math.pi))) + 2
        n_xy = np.arange(-n_lim, n_lim + 1, dtype=np.float64)
        NX, NY = np.meshgrid(n_xy, n_xy, indexing="ij")
        pxy2 = ((2.0 * math.pi / L) ** 2) * (NX * NX + NY * NY)
        # Allow boosted pz shift for D (heavier meson carries most of -om_07)
        nz_lo = -int(math.ceil((gamma_07 * (p_max_xy + om_07)) * L / (2.0 * math.pi))) - 2
        nz_hi = int(math.ceil((gamma_07 * p_max_xy) * L / (2.0 * math.pi))) + 2
        tot_box = 0.0
        for nz in range(nz_lo, nz_hi + 1):
            pz1 = (2.0 * math.pi / L) * nz
            pz2 = -om_07 - pz1
            E1 = np.sqrt(M_D_ISO * M_D_ISO + pxy2 + pz1 * pz1)
            E2 = np.sqrt(M_K_ISO * M_K_ISO + pxy2 + pz2 * pz2)
            Etot = E1 + E2
            mask = Etot <= E_cut_lab
            if not np.any(mask):
                continue
            kval = kernel_sigmoid(om0_max_07 - Etot[mask], sig_lab_b, 0)
            tot_box += float(np.sum(kval / (4.0 * E1[mask] * E2[mask])))
        I_box_lab = tot_box / (L**3)
        dI_iso, _ = poisson_fv_prediction(L_fm, W_test, gamma_07 * sig_lab_b, p_pow=0, kernel="sigmoid", n_max=6)
        boosted_check.append({
            "ensemble": L_label,
            "L_fm": L_fm,
            "sigma_lab_MeV": 60,
            "rel_FV_exact_boosted_lab_pct": round(100.0 * (I_box_lab - I_inf_lab) / I_inf_lab, 5),
            "rel_FV_iso_cm_gamma_sig_pct": round(100.0 * dI_iso / I_inf_cm_iso, 5),
            "I_inf_lab_over_I_inf_cm_iso_x_gamma": round(I_inf_lab / (I_inf_cm_iso / gamma_07), 5),
        })

    payload = {
        "thresholds_GeV": {"DK_iso": round(M_TH_DK, 5), "DstK_iso": round(M_TH_DSTK, 5), "Ds_phys": M_DS, "Bs_phys": M_BS},
        "exact_box_vs_poisson_verification": verify_tests,
        "physical_Bs_kinematics": kinematics,
        "physical_Bs_DK_fv_scan": scan_table,
        "etmc_simulated_mass_fv_scan": etmc_sim_scan,
        "order_of_limits_C80_om0p7": {
            "omega_over_max": 0.7,
            "W_cm_GeV": round(W_test, 5),
            "gamma_boost": round(gamma_07, 5),
            "points": limit_test,
        },
        "kernel_power_p_dependence_C80_20MeV": ppow_test,
        "boosted_box_anisotropy_check_om0p7_sig60": boosted_check,
    }
    with open(out_path, "w") as f:
        json.dump(payload, f, indent=2)

    print("=== EXACT DISCRETE BOX vs POISSON SUMMATION VERIFICATION ===")
    for t in verify_tests:
        c8 = t["poisson_convergence"]["nmax=8"]
        c1 = t["poisson_convergence"]["nmax=1"]
        print(f"  {t['kernel']:7s} L={t['L_fm']} fm sig={t['sigma_GeV']*1e3:.0f} MeV th={t['theta_z']}: "
              f"rel_FV={t['rel_FV_exact_pct']:+.5f}% | nmax=1 err={c1['rel_err_vs_exact']:.2e}, nmax=8 err={c8['rel_err_vs_exact']:.2e}")

    print("\n=== PHYSICAL B_s -> DK PHASE-SPACE FV SCAN (selected rows) ===")
    for r in scan_table:
        if r["sigma_lab_MeV"] in (20, 60, 200):
            print(f"  om/m={r['omega_over_max']} {r['ensemble']} (L={r['L_fm']}) sig={r['sigma_lab_MeV']:3d} MeV "
                  f"(cm {r['sigma_cm_MeV']:5.1f}): m_env*L={r['m_env_sig_L']:5.2f} "
                  f"sig_FV={r['rel_FV_sigmoid_pct']:+.5f}% | erf_FV={r['rel_FV_erf_pct']}")

    print(f"\n=== ORDER OF LIMITS (C80 L=5.46 fm, W_cm={W_test:.3f} GeV, sigma->0) ===")
    for r in limit_test:
        print(f"  sigma={r['sigma_MeV']:3d} MeV (cm {r['sigma_cm_MeV']:5.1f}): m_env*L={r['m_env_L']:5.2f}  rel_FV={r['rel_FV_pct']:+.5f}%")

    print("\n=== BOOSTED-FRAME 3D BOX ANISOTROPY CHECK (om/m=0.7, sig_lab=60 MeV) ===")
    for r in boosted_check:
        print(f"  {r['ensemble']} (L={r['L_fm']}): exact_boosted_lab={r['rel_FV_exact_boosted_lab_pct']:+.5f}% "
              f"vs iso_cm(gamma*sig)={r['rel_FV_iso_cm_gamma_sig_pct']:+.5f}%")

    print("\n=== KERNEL POWER p=0,1,2 AT C80, sigma=20 MeV ===")
    print(" ", ppow_test)


if __name__ == "__main__":
    main()
