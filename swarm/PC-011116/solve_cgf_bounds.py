#!/usr/bin/env python3
"""
Non-Markovian Complex Gravity Fluctuations (CGF) collapse model bounds.
Rederives Eq. (40) / (new8) of arXiv:1701.02236 with both D_tilde^R(Q, s) and
D_tilde^I(Q, s), enforces Bochner positivity S_h(Q, omega) >= 0, checks all
limiting cases against published white-noise CSL & Vinante (2020) bounds,
computes quadrature convergence tables, and evaluates joint bounds from:
  (a) Spontaneous X-ray emission (XENONnT SR0, Majorana, Gran Sasso HPGe)
  (b) Mechanical noise & damping (LPF trans/rot, Vinante 2020 micromagnet,
      multilayer cantilever, cryogenic Cu bulk heating, cold atoms)
  (c) Macroscopic localization (single-layer graphene disk, 10 um, 10 ms).

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
      python3 submission/PC-011116/solve_cgf_bounds.py
"""
import json
import math
import os
import time
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy import constants as const, integrate, special, linalg

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = json.load(open(os.path.join(HERE, "cgf_data.json")))

HBAR = const.hbar
C = const.c
M0 = const.m_u
ME = const.m_e
E_CHG = const.e
EPS0 = const.epsilon_0
KB = const.k
KEV_J = 1.0e3 * E_CHG
SEC_YR = 365.25 * 86400.0


# ---------------------------------------------------------------------------
# 1. Exact conversion between CGF (xi, tau_eff) and white-noise CSL (lambda)
# ---------------------------------------------------------------------------
def xi_from_lambda(lam, tau_eff):
    """Exact Markovian mapping (fixing the factor sqrt(2) slip in 1701.02236 Eq. 39)."""
    return 2.0 * math.sqrt(2.0) * (math.pi ** 0.75) * HBAR / (M0 * C**2) * np.sqrt(lam / tau_eff)


def lambda_from_xi(xi, tau_eff):
    return (xi**2 * C**4 * M0**2 * tau_eff) / (8.0 * (math.pi ** 1.5) * HBAR**2)


# ---------------------------------------------------------------------------
# 2. Strictly Bochner-positive temporal correlation kernels
#    Normalization: f_R(0) = O(1), int_{-inf}^{inf} f_R(s) ds = tau_0,
#    so f_hat_R(omega) = tau_0 * g_R(omega*tau_0) with g_R(0) = 1.
#    Sign convention matches arXiv:1701.02236: D(r, s) = E[h*(r, s) h(0, 0)],
#    so S_h(Q/hbar, omega) = d(Q) * [f_hat_R(omega) + f_hat_I(omega)] >= 0,
#    and POSITIVE friction (gamma_CGF^I > 0) has f_hat_I(omega) <= 0 for omega > 0
#    (i.e. alpha > 0 -> damping, alpha = 0 -> real/sym, alpha < 0 -> anti-damping).
# ---------------------------------------------------------------------------
def spectral_factors(omega, tau0, shape, alpha=0.0, u_gauss=1.0, T_kms=None):
    """Return (g_R, g_I) such that f_hat_R = tau0 * g_R, f_hat_I = tau0 * g_I."""
    x = np.asarray(omega, dtype=np.float64) * tau0
    ax = np.abs(x)
    if shape == "exp":
        # f_R(s) = (1/2) exp(-|s|/tau0), f_I(s) = -(alpha/2) (s/tau0) exp(-|s|/tau0)
        gR = 1.0 / (1.0 + x**2)
        gI = -alpha * (2.0 * x) / (1.0 + x**2)**2
    elif shape == "gauss":
        # f_hat_R = tau0 * exp(-x^2/2) * cosh(u*x), f_hat_I = -alpha * tau0 * exp(-x^2/2) * sinh(u*x)
        # Note: use log-safe evaluation so large |x| never overflows cosh/sinh!
        if u_gauss == 0.0:
            gR = np.exp(-0.5 * x**2)
            gI = np.zeros_like(x)
        else:
            p = -0.5 * (ax - u_gauss)**2 + 0.5 * u_gauss**2
            m = -0.5 * (ax + u_gauss)**2 + 0.5 * u_gauss**2
            # exp(p) = e^{-x^2/2 + u|x|}, exp(m) = e^{-x^2/2 - u|x|}
            ep = np.exp(np.maximum(p, -740.0))
            em = np.exp(np.maximum(m, -740.0))
            gR = 0.5 * (ep + em)
            gI = -alpha * np.sign(x) * 0.5 * (ep - em)
    elif shape == "lorentz":
        # f_R(s) = (2/pi) / (1 + (s/tau0)^2)^2, f_I(s) = -(2*alpha/pi) (s/tau0)/(1+(s/tau0)^2)^2
        ea = np.exp(-np.minimum(ax, 740.0))
        gR = (1.0 + ax) * ea
        gI = -alpha * x * ea
    elif shape == "lorentz1":
        # Pure Lorentzian f_R(s) = (1/pi)/(1+(s/tau0)^2) -> gR = exp(-|x|); valid with alpha=0 or KMS
        ea = np.exp(-np.minimum(ax, 740.0))
        gR = ea
        gI = np.zeros_like(x)
    elif shape == "vinante_exp":
        # Reference ONLY: Vinante (2020) single-exponential D^I(s) = -alpha*sgn(s)*exp(-|s|/tau0)
        # VIOLATES Bochner positivity for |x| > 1/|alpha|! Kept strictly to reproduce PRR 2, 043229.
        gR = 1.0 / (1.0 + x**2)
        gI = -alpha * x / (1.0 + x**2)
    else:
        raise ValueError(f"Unknown spectral shape: {shape}")

    if T_kms is not None:
        # KMS thermal detailed balance: gI = -tanh(hbar*omega / (2*kB*T)) * gR
        z = HBAR * np.asarray(omega, dtype=np.float64) / (2.0 * KB * T_kms)
        gI = -np.tanh(np.clip(z, -500.0, 500.0)) * gR
    return gR, gI


def spectral_sum_pos(omega, tau0, shape, alpha=0.0, u_gauss=1.0, T_kms=None):
    """Return g_R + g_I = S_h(omega) / (tau0 * d(Q)), overflow-safe for KMS."""
    x = np.asarray(omega, dtype=np.float64) * tau0
    ax = np.abs(x)
    if T_kms is not None:
        gR, _ = spectral_factors(omega, tau0, shape, alpha=0.0, u_gauss=u_gauss, T_kms=None)
        # 1 - tanh(z) = 2 / (exp(2z) + 1) = 2 * exp(-2z) / (1 + exp(-2z)) for z > 0
        twoz = HBAR * np.asarray(omega, dtype=np.float64) / (KB * T_kms)
        twoz_pos = np.minimum(np.abs(twoz), 740.0)
        ep = np.exp(-twoz_pos)
        fac = np.where(twoz >= 0.0, 2.0 * ep / (1.0 + ep), 2.0 / (1.0 + ep))
        return gR * fac
    if shape == "gauss" and u_gauss != 0.0:
        # (1 - alpha*sgn(x))/2 * e^{p} + (1 + alpha*sgn(x))/2 * e^{m}
        p = np.exp(np.maximum(-0.5 * (ax - u_gauss)**2 + 0.5 * u_gauss**2, -740.0))
        m = np.exp(np.maximum(-0.5 * (ax + u_gauss)**2 + 0.5 * u_gauss**2, -740.0))
        return np.where(x >= 0.0,
                        0.5 * (1.0 - alpha) * p + 0.5 * (1.0 + alpha) * m,
                        0.5 * (1.0 + alpha) * p + 0.5 * (1.0 - alpha) * m)
    gR, gI = spectral_factors(omega, tau0, shape, alpha=alpha, u_gauss=u_gauss, T_kms=None)
    return gR + gI


def spectral_hilbert_cos_I(omega, tau0, shape, alpha=0.0, u_gauss=1.0):
    """Exact int_0^inf cos(omega*s) f_I(s) ds / tau0 (gives frequency/spring shift delta k_I)."""
    x = np.asarray(omega, dtype=np.float64) * tau0
    if shape == "exp":
        return -0.5 * alpha * (1.0 - x**2) / (1.0 + x**2)**2
    elif shape == "lorentz":
        # Numerical Laplace-cosine for small call count
        val = np.zeros_like(x, dtype=np.float64)
        for idx, xv in np.ndenumerate(x):
            res, _ = integrate.quad(
                lambda u: np.cos(xv * u) * (-(2.0 * alpha / math.pi) * u / (1.0 + u**2)**2),
                0.0, np.inf, limit=400, epsabs=1e-12, epsrel=1e-10
            )
            val[idx] = res
        return val
    return np.zeros_like(x)


def time_double_integral_R(t, tau0, shape, u_gauss=1.0):
    """
    Exact I_R(t, tau0) = int_0^t (t - s) f_R(s) ds, divided by (0.5 * t * tau0).
    In the Markovian limit tau0 << t, returns 1.0 identically!
    In the quasi-static limit tau0 >> t, returns f_R(0) * t / tau0.
    """
    y = t / tau0
    if shape in ("exp", "vinante_exp"):
        # f_R(s) = (1/2) exp(-s/tau0)
        # int_0^t (t-s) (1/2) exp(-s/tau0) ds = (tau0^2/2) * (y - 1 + exp(-y))
        if y < 1e-4:
            # Taylor: y^2/2 - y^3/6 + y^4/24
            return (0.5 * y - y**2 / 6.0 + y**3 / 24.0)
        return (y - 1.0 + math.exp(-y)) / y
    elif shape == "gauss":
        # f_R(s) = (1/sqrt(2pi)) e^{u^2/2} cos(u s/tau0) exp(-s^2/(2 tau0^2))
        if u_gauss == 0.0:
            # int_0^t (t-s) (1/sqrt(2pi)) exp(-s^2/(2tau0^2)) ds
            # = (t*tau0/2)*erf(y/sqrt(2)) - (tau0^2/sqrt(2pi))*(1 - exp(-y^2/2))
            if y < 1e-4:
                return (y / math.sqrt(2.0 * math.pi)) * (1.0 - y**2 / 12.0)
            term = math.erf(y / math.sqrt(2.0)) - math.sqrt(2.0 / math.pi) * (1.0 - math.exp(-0.5 * y**2)) / y
            return term
        # General u_gauss: integrate numerically on [0, min(y, 12)]
        ymax = min(y, 12.0)
        c0 = math.exp(0.5 * u_gauss**2) / math.sqrt(2.0 * math.pi)
        val, _ = integrate.quad(
            lambda s: (1.0 - s / y) * c0 * math.cos(u_gauss * s) * math.exp(-0.5 * s**2),
            0.0, ymax, limit=300, epsrel=1e-11, epsabs=1e-13
        )
        return 2.0 * val
    elif shape == "lorentz":
        # f_R(s) = (2/pi) / (1 + s^2/tau0^2)^2
        # Exact antiderivatives:
        # int_0^y (2/pi)/(1+s^2)^2 ds = (1/pi)*(atan(y) + y/(1+y^2))
        # int_0^y s*(2/pi)/(1+s^2)^2 ds = (1/pi)*y^2/(1+y^2)
        if y < 1e-4:
            return (2.0 / math.pi) * y * (1.0 - y**2 / 3.0)
        i0 = (math.atan(y) + y / (1.0 + y**2)) / math.pi
        i1 = (y**2 / (1.0 + y**2)) / math.pi
        return 2.0 * (i0 - i1 / y)
    elif shape == "lorentz1":
        # f_R(s) = (1/pi) / (1 + s^2/tau0^2)
        if y < 1e-4:
            return (1.0 / math.pi) * y * (1.0 - y**2 / 6.0)
        i0 = math.atan(y) / math.pi
        i1 = 0.5 * math.log(1.0 + y**2) / math.pi
        return 2.0 * (i0 - i1 / y)
    raise ValueError(shape)


# ---------------------------------------------------------------------------
# 3. Fundamental algebraic & numerical self-checks (Sec. 1 of solution.md)
# ---------------------------------------------------------------------------
def run_theoretical_self_checks():
    out = {}
    rng = np.random.default_rng(2026)

    def rand_herm(n=3):
        a = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
        return 0.5 * (a + a.conj().T)

    def rand_rho(n=3):
        psi = rng.normal(size=n) + 1j * rng.normal(size=n)
        psi /= np.linalg.norm(psi)
        return np.outer(psi, psi.conj())

    # Check A: Exact O(xi^2) master eq (1701.02236 Eq. mefinal) + corrected O_2
    N, Ms = 3, 12
    rho0 = rand_rho(3)
    Ats = [rand_herm(3) for _ in range(N)]
    Ataus = [rand_herm(3) for _ in range(N)]
    u = rng.normal(size=(N, Ms)) + 1j * rng.normal(size=(N, Ms))
    v = rng.normal(size=(N, Ms)) + 1j * rng.normal(size=(N, Ms))
    D = u.conj() @ v.T
    S = u @ v.T
    expv = lambda O, r=rho0: np.trace(O @ r)

    raw = np.zeros((3, 3), dtype=complex)
    for a in range(Ms):
        rho1 = sum(-1j * (v[j, a] * (Ataus[j] - expv(Ataus[j]) * np.eye(3)) @ rho0
                          - v[j, a].conj() * rho0 @ (Ataus[j] - expv(Ataus[j]) * np.eye(3)))
                   for j in range(N))
        for i in range(N):
            hI = (u[i, a] - u[i, a].conj()) / 2j
            raw += -1j * (u[i, a] * Ats[i] @ rho1 - u[i, a].conj() * rho1 @ Ats[i]
                          - 2j * hI * expv(Ats[i]) * rho1
                          - 2j * hI * expv(Ats[i], rho1) * rho0)

    rhs_1701 = np.zeros((3, 3), dtype=complex)
    K_corr = np.zeros((3, 3), dtype=complex)
    K_paper = np.zeros((3, 3), dtype=complex)
    for i in range(N):
        for j in range(N):
            Ai, Aj = Ats[i], Ataus[j]
            dAj = Aj - expv(Aj) * np.eye(3)
            rhs_1701 += -(D[i, j].real * (Ai @ (Aj @ rho0 - rho0 @ Aj) - (Aj @ rho0 - rho0 @ Aj) @ Ai)
                          + 1j * D[i, j].imag * (Ai @ (Aj @ rho0 + rho0 @ Aj) - (Aj @ rho0 + rho0 @ Aj) @ Ai))
            # Corrected O_2 = i*hbar*K_corr:
            K_corr += ((S[i, j] - D[i, j]) * (Ai @ dAj)
                       - (S[i, j] - D[i, j]) * expv(Ai) * Aj
                       + (D[i, j].conjugate() - D[i, j]) * expv(Aj) * Ai)
            # Paper Eq. (Eq.Oseries) verbatim:
            K_paper += ((S[i, j] - D[i, j]) * (Ai @ dAj)
                        - (S[i, j] - D[i, j].conjugate()) * expv(Ai) * Aj)

    o2_action = lambda K: K @ rho0 + rho0 @ K.conj().T - expv(K + K.conj().T) * rho0
    out["master_eq_corrected_O2_max_err"] = float(np.max(np.abs(raw + o2_action(K_corr) - rhs_1701)))
    out["master_eq_paper_O2_max_err"] = float(np.max(np.abs(raw + o2_action(K_paper) - rhs_1701)))
    out["master_eq_trace_err"] = float(abs(np.trace(rhs_1701)))

    # Check B: Exact finite-frequency HPZ coefficients on 25-level harmonic oscillator
    M_ho = 25
    a_op = np.diag(np.sqrt(np.arange(1, M_ho)), 1)
    ad_op = a_op.conj().T
    wm, m_ho, tau0, alp = 1.7, 1.3, 0.8, 0.7
    x_op = (a_op + ad_op) / math.sqrt(2.0 * m_ho * wm)
    p_op = -1j * math.sqrt(m_ho * wm / 2.0) * (a_op - ad_op)
    vac = np.zeros(M_ho); vac[0] = 1.0
    psi_c = linalg.expm((0.7 + 0.5j) * ad_op - (0.7 - 0.5j) * a_op) @ vac
    rho_c = np.outer(psi_c, psi_c.conj())
    comm = lambda A, B: A @ B - B @ A
    acomm = lambda A, B: A @ B + B @ A

    # High-order composite Gauss-Legendre on [0, 35*tau0]
    nodes, weights = leggauss(128)
    s_max = 35.0 * tau0
    s_g = 0.5 * s_max * (nodes + 1.0)
    w_g = 0.5 * s_max * weights
    drho_num = np.zeros((M_ho, M_ho), dtype=complex)
    for s, w in zip(s_g, w_g):
        fR = 0.5 * math.exp(-s / tau0)
        fI = -0.5 * alp * (s / tau0) * math.exp(-s / tau0)
        xs = x_op * math.cos(wm * s) - p_op / (m_ho * wm) * math.sin(wm * s)
        drho_num += w * (-(fR * comm(x_op, comm(xs, rho_c)) + 1j * fI * comm(x_op, acomm(xs, rho_c))))

    gR, gI = spectral_factors(wm, tau0, "exp", alpha=alp)
    IR_cos = 0.5 * tau0 * gR
    IR_sin = 0.5 * tau0 * (wm * tau0) / (1.0 + (wm * tau0)**2)
    II_sin = 0.5 * tau0 * gI
    II_cos = tau0 * float(spectral_hilbert_cos_I(wm, tau0, "exp", alpha=alp))
    eta_R = IR_cos
    Pi_R = IR_sin / wm
    gamma_I = -2.0 * II_sin / (m_ho * wm)
    dk_I = 2.0 * II_cos
    drho_ana = (-eta_R * comm(x_op, comm(x_op, rho_c))
                + (Pi_R / m_ho) * comm(x_op, comm(p_op, rho_c))
                - 0.5j * gamma_I * comm(x_op, acomm(p_op, rho_c))
                - 0.5j * dk_I * comm(x_op, acomm(x_op, rho_c)))
    out["hpz_finite_freq_max_err"] = float(np.max(np.abs(drho_num - drho_ana)))
    out["hpz_gamma_I_positive"] = float(gamma_I)
    out["hpz_dk_I"] = float(dk_I)

    # Check C: Exact dressed-state spontaneous photon emission (1D HO + 1 photon mode)
    wm_r, wk_r, g_em = 1.0, 3.7, 1e-4
    Nb, Nk = 10, 2
    ab = np.diag(np.sqrt(np.arange(1, Nb)), 1)
    ak = np.diag(np.sqrt(np.arange(1, Nk)), 1)
    xb = (ab + ab.conj().T) / math.sqrt(2.0 * wm_r)
    pb = -1j * math.sqrt(wm_r / 2.0) * (ab - ab.conj().T)
    H0 = np.kron(ab.conj().T @ ab * wm_r, np.eye(Nk)) + np.kron(np.eye(Nb), ak.conj().T @ ak * wk_r) - g_em * np.kron(pb, ak + ak.conj().T)
    evals, evecs = np.linalg.eigh(H0)
    phi_I = evecs[:, 0]
    idx_F = int(np.argmin(np.abs(evals - (evals[0] + wk_r))))
    phi_F = evecs[:, idx_F]
    w_FI = float(evals[idx_F] - evals[0])
    Q_em = 0.01
    Ac = np.kron(0.5 * (linalg.expm(1j * Q_em * xb) + linalg.expm(-1j * Q_em * xb)), np.eye(Nk))
    As = np.kron(-0.5j * (linalg.expm(1j * Q_em * xb) - linalg.expm(-1j * Q_em * xb)), np.eye(Nk))
    Aop = np.kron(linalg.expm(1j * Q_em * xb), np.eye(Nk))
    tau0_em = 0.5
    s_em = 0.5 * (45.0 * tau0_em) * (nodes + 1.0)
    w_em = 0.5 * (45.0 * tau0_em) * weights
    em_ratios = {}
    for alp_em in [+0.8, 0.0, -0.8]:
        gRe, gIe = spectral_factors(w_FI, tau0_em, "exp", alpha=alp_em)
        rate_ana = tau0_em * (gRe + gIe) * abs(phi_F.conj() @ Aop @ phi_I)**2
        rate_num = 0.0
        for Op in (Ac, As):
            m2 = abs(phi_F.conj() @ Op @ phi_I)**2
            fR = 0.5 * np.exp(-s_em / tau0_em)
            fI = -0.5 * alp_em * (s_em / tau0_em) * np.exp(-s_em / tau0_em)
            rate_num += float(np.sum(w_em * (2.0 * fR * np.cos(w_FI * s_em) + 2.0 * fI * np.sin(w_FI * s_em)) * m2))
        em_ratios[f"alp_{alp_em:+.1f}"] = {
            "rate_num": rate_num, "rate_ana": float(rate_ana), "rel_err": abs(rate_num - rate_ana) / rate_ana
        }
    out["dressed_emission_ratios"] = em_ratios

    # Check D: Bochner positivity scan across omega*tau0 in [1e-4, 1e4]
    xs_pos = np.concatenate(([0.0], np.logspace(-4, 4, 2001), -np.logspace(-4, 4, 2001)))
    bochner = {}
    for shp in ("exp", "gauss", "lorentz", "vinante_exp"):
        min_pos = float(np.min(spectral_sum_pos(xs_pos, 1.0, shp, alpha=1.0, u_gauss=1.0)))
        min_neg = float(np.min(spectral_sum_pos(xs_pos, 1.0, shp, alpha=-1.0, u_gauss=1.0)))
        bochner[shp] = {"min_alpha_p1": min_pos, "min_alpha_m1": min_neg}
    bochner["kms_1K"] = {
        "min_S": float(np.min(spectral_sum_pos(np.logspace(-2, 22, 1000), 3.3e-16, "exp", T_kms=1.0)))
    }
    out["bochner_positivity"] = bochner
    # Check Markovian mapping ratio vs 1701.02236 Eq. (39)
    xi_paper_eq39 = 4.0 * HBAR * (math.pi ** 0.75) / (M0 * C**2) * math.sqrt(1e-16 / 1e-15)
    out["xi_true_over_1701_eq39"] = float(xi_from_lambda(1e-16, 1e-15) / xi_paper_eq39)
    return out


# ---------------------------------------------------------------------------
# 4. Observable (a): Non-Markovian Spontaneous X-Ray Emission (Xe, Ge, LNGS)
# ---------------------------------------------------------------------------
XE_ORBS = DATA["xenonnt_sr0"]["orbitals_occupation_and_mean_radius_A"]
XE_N = np.array([o[0] for o in XE_ORBS], dtype=np.float64)
XE_R = np.array([o[1] * 1.0e-10 for o in XE_ORBS], dtype=np.float64)
XE_Z = float(np.sum(XE_N))
XE_ALPHA = DATA["xenonnt_sr0"]["alpha_intracule"]
XE_BETA = DATA["xenonnt_sr0"]["beta_intracule"]
XE_M_KG = DATA["xenonnt_sr0"]["atomic_mass_u"] * M0
XE_N_TONNE = 1000.0 / XE_M_KG

# Precompute pair differences for fast vectorized atomic correlation function F_Xe(q)
_i_idx, _j_idx = np.triu_indices(len(XE_N), k=1)
_pair_coeff = 2.0 * XE_N[_i_idx] * XE_N[_j_idx]
_pair_dist = XE_BETA * np.abs(XE_R[_i_idx] - XE_R[_j_idx])
_self_en = -2.0 * XE_Z * XE_N
_self_ee = XE_N * (XE_N - 1.0)
_self_ree = XE_ALPHA * XE_R


def F_atom_Xe_vec(q):
    """Atomic charge correlation factor S_Xe(q) from arXiv:2506.05507 Eq. (S1), q in m^-1."""
    q_arr = np.asarray(q, dtype=np.float64)
    qf = q_arr.ravel()
    # np.sinc(y) = sin(pi*y)/(pi*y)
    val = np.full(qf.shape, XE_Z**2 + XE_Z, dtype=np.float64)
    val += np.sum(_self_en[:, None] * np.sinc(XE_R[:, None] * qf[None, :] / math.pi), axis=0)
    val += np.sum(_self_ee[:, None] * np.sinc(_self_ree[:, None] * qf[None, :] / math.pi), axis=0)
    val += np.sum(_pair_coeff[:, None] * np.sinc(_pair_dist[:, None] * qf[None, :] / math.pi), axis=0)
    return val.reshape(q_arr.shape)


def F_atom_Xe_split(q):
    """Split S_Xe(q) into heavy-nucleus (Z^2) and electron/interference terms for recoil shift."""
    return np.full_like(np.asarray(q, dtype=np.float64), XE_Z**2), F_atom_Xe_vec(q) - XE_Z**2


def xray_spectral_multiplier(E_keV, rC, tau0, shape, alpha=0.0, u_gauss=1.0, T_kms=None,
                             n_u=48, n_mu=24, element="Xe", include_recoil=True):
    """
    Exact non-Markovian spontaneous X-ray spectral factor M(E; rC, tau0) relative to
    the white-noise Markovian CSL rate (with the SAME tau_eff = tau0):
      (dGamma/dE)_CGF = (dGamma/dE)_white-CSL(lambda = lambda_from_xi(xi, tau0)) * M(E).
    Includes exact 3D Q-integral: u = Q*rC/hbar in [0, u_max], mu = cos(theta_{kQ}) in [-1, 1],
    exact atomic form factor S_atom(|Q/hbar - k|), and optional free-recoil energy shift
    hbar*Delta_fi = hbar^2 |Q/hbar - k|^2 / (2*m_a).
    Check Markovian limit (tau0 -> 0 at fixed rC >> r_atom): M(E) -> 1.000000!
    """
    E_J = E_keV * KEV_J
    k = E_J / (HBAR * C)
    w0 = E_J / HBAR

    # Gauss-Legendre on u in [0, u_max] (u_max = 6.5 gives exp(-42.25) ~ 4e-19!)
    un, uw = leggauss(n_u)
    u_max = 6.5
    u = 0.5 * u_max * (un + 1.0)
    wu = 0.5 * u_max * uw
    mn, mw = leggauss(n_mu)

    # Weight for Q^4 exp(-u^2): int_0^inf u^4 exp(-u^2) du = 3*sqrt(pi)/8
    norm_u = 3.0 * math.sqrt(math.pi) / 8.0
    # Weight for sin^2(theta): int_{-1}^{1} (1 - mu^2) dmu = 4/3
    norm_mu = 4.0 / 3.0

    # q = |Q/hbar - k| with shape (n_u, n_mu)
    qQ = u[:, None] / rC
    mu = mn[None, :]
    q_diff = np.sqrt(np.maximum(qQ**2 + k**2 - 2.0 * qQ * k * mu, 0.0))

    if element == "Xe":
        S_ref = float(F_atom_Xe_vec(k))
        S_nuc, S_el = F_atom_Xe_split(q_diff)
        m_nuc = XE_M_KG
    elif element == "Ge_maj":
        S_ref = 32.0**2 + 30.0
        S_nuc = np.full_like(q_diff, 32.0**2)
        S_el = np.full_like(q_diff, 30.0)
        m_nuc = 75.53 * M0
    elif element == "Ge_lngs":
        S_ref = 32.0**2
        S_nuc = np.full_like(q_diff, 32.0**2)
        S_el = np.zeros_like(q_diff)
        m_nuc = 72.63 * M0
    else:
        raise ValueError(element)

    if include_recoil:
        w_nuc = w0 + HBAR * q_diff**2 / (2.0 * m_nuc)
        w_el = w0 + HBAR * q_diff**2 / (2.0 * ME)
    else:
        w_nuc = np.full_like(q_diff, w0)
        w_el = np.full_like(q_diff, w0)

    # Note: for u_gauss * w*tau0 large, spectral_sum_pos handles overflow cleanly.
    f_nuc = spectral_sum_pos(w_nuc, tau0, shape, alpha=alpha, u_gauss=u_gauss, T_kms=T_kms)
    f_el = spectral_sum_pos(w_el, tau0, shape, alpha=alpha, u_gauss=u_gauss, T_kms=T_kms)

    # Exact nuclear form factor suppression if rC approaches nuclear size (R_nuc ~ 5 fm)
    # (negligible for rC >= 1e-10 m, kept for completeness)
    integrand = ((u[:, None]**4 * np.exp(-u[:, None]**2)) / norm_u) * ((1.0 - mu**2) / norm_mu) * (S_nuc * f_nuc + S_el * f_el) / S_ref
    val = np.sum(wu[:, None] * mw[None, :] * integrand)
    return float(val)


def xray_xenonnt_xi_limit(rC, tau0, shape, alpha=0.0, u_gauss=1.0, T_kms=None,
                          mode="conservative_3_30", n_E=40, n_u=48, n_mu=24, include_recoil=True):
    """
    Return 95% CL upper limit on xi from XENONnT SR0.
    mode="conservative_3_30": background-unsubtracted 95% CL total Poisson bound in [3, 30] keV
      (using published 15.8 ev/(t*y*keV) below 30 keV, 1.16 t*y exposure, conservative eff=0.65).
    mode="profile_rescaled": rescaling XENONnT's published 95% CL limit 3.7e-3 s^-1 m^-2 by the
      integrated [1, 140] keV signal ratio (nominal, exact when shape varies slowly).
    """
    if mode == "conservative_3_30":
        E1, E2 = 3.0, 30.0
        obs_rate_ty = DATA["xenonnt_sr0"]["published_er_rate_below_30keV_per_t_y_keV"] * (E2 - E1)
        exp_ty = DATA["xenonnt_sr0"]["exposure_t_yr"]
        N_obs = obs_rate_ty * exp_ty
        # One-sided 95% CL Gaussian/Poisson upper limit on total expected counts (zero bkg subtraction!)
        N_up = N_obs + 1.6448536269514722 * math.sqrt(N_obs)
        eff = DATA["xenonnt_sr0"]["conservative_eff_3_to_30_keV"]
        max_emitted_ty = N_up / (exp_ty * eff)
    elif mode == "profile_rescaled":
        E1, E2 = 1.0, 140.0
        max_emitted_ty = None
    else:
        raise ValueError(mode)

    # Log-spaced Gauss-Legendre in E so low-energy peak & cutoff are always resolved
    en, ew = leggauss(n_E)
    l1, l2 = math.log(E1), math.log(E2)
    lE = 0.5 * (l2 - l1) * en + 0.5 * (l2 + l1)
    wlE = 0.5 * (l2 - l1) * ew
    Es = np.exp(lE)

    pref_unit = HBAR * E_CHG**2 / (4.0 * math.pi**2 * EPS0 * C**3 * M0**2) * XE_N_TONNE * SEC_YR
    # Note: dE / E = d(ln E)!
    int_white = 0.0
    int_cgf = 0.0
    for Ek, w in zip(Es, wlE):
        k = Ek * KEV_J / (HBAR * C)
        f_w = float(F_atom_Xe_vec(k))
        M_E = xray_spectral_multiplier(Ek, rC, tau0, shape, alpha=alpha, u_gauss=u_gauss, T_kms=T_kms,
                                       n_u=n_u, n_mu=n_mu, element="Xe", include_recoil=include_recoil)
        int_white += w * f_w
        int_cgf += w * f_w * M_E

    if int_cgf <= 1e-300:
        return math.inf

    if mode == "conservative_3_30":
        # predicted_ty = (lam/rC^2) * pref_unit * int_cgf <= max_emitted_ty
        lam_over_rC2 = max_emitted_ty / (pref_unit * int_cgf)
    else:
        lam_over_rC2 = DATA["xenonnt_sr0"]["published_csl_95cl_lambda_over_rC2"] * (int_white / int_cgf)

    lam_lim = lam_over_rC2 * rC**2
    return float(xi_from_lambda(lam_lim, tau0))


def xray_majorana_xi_limit(rC, tau0, shape, alpha=0.0, u_gauss=1.0, T_kms=None, n_E=32, n_u=40, n_mu=20):
    """95% CL upper limit on xi from Majorana Demonstrator (19-100 keV, coherent Z^2+30)."""
    en, ew = leggauss(n_E)
    l1, l2 = math.log(19.0), math.log(100.0)
    Es = np.exp(0.5 * (l2 - l1) * en + 0.5 * (l2 + l1))
    wlE = 0.5 * (l2 - l1) * ew
    int_w = l2 - l1
    int_c = sum(w * xray_spectral_multiplier(Ek, rC, tau0, shape, alpha=alpha, u_gauss=u_gauss, T_kms=T_kms,
                                             n_u=n_u, n_mu=n_mu, element="Ge_maj", include_recoil=True)
                for Ek, w in zip(Es, wlE))
    if int_c <= 1e-300:
        return math.inf
    lam_over_rC2 = DATA["majorana_demonstrator"]["published_csl_95cl_coherent_lambda_over_rC2"] * (int_w / int_c)
    return float(xi_from_lambda(lam_over_rC2 * rC**2, tau0))


def xray_gransasso_xi_limit(rC, tau0, shape, alpha=0.0, u_gauss=1.0, T_kms=None, n_E=24, n_u=32, n_mu=16):
    """
    Exact Bayesian 95% CL upper limit on xi from Gran Sasso HPGe (1000-3800 keV, z_c=576, z_b=506).
    Uses exact published a = 2.0986 and gammainc(z_c+1, Lambda_bar) = 0.95.
    """
    zc = DATA["gran_sasso_hpge"]["observed_counts_zc"]
    zb = DATA["gran_sasso_hpge"]["simulated_bkg_zb"]
    a_pub = DATA["gran_sasso_hpge"]["published_a_coefficient"]
    # Solve P(z_c + 1, Lambda_bar) = 0.95 (exact gamma quantile)
    lam_bar = float(special.gammaincinv(zc + 1.0, 0.95))
    zs_lim = lam_bar - (zb + 1.0) - 1.0  # Lambda_c = (zb+1) + (zs+1)

    en, ew = leggauss(n_E)
    l1, l2 = math.log(1000.0), math.log(3800.0)
    Es = np.exp(0.5 * (l2 - l1) * en + 0.5 * (l2 + l1))
    wlE = 0.5 * (l2 - l1) * ew
    # Effective weight with Ge crystal efficiency dominance (1000-3800 keV)
    int_w = l2 - l1
    int_c = sum(w * xray_spectral_multiplier(Ek, rC, tau0, shape, alpha=alpha, u_gauss=u_gauss, T_kms=T_kms,
                                             n_u=n_u, n_mu=n_mu, element="Ge_lngs", include_recoil=True)
                for Ek, w in zip(Es, wlE))
    if int_c <= 1e-300:
        return math.inf
    lam_over_rC2 = (zs_lim / a_pub) * (int_w / int_c)
    return float(xi_from_lambda(lam_over_rC2 * rC**2, tau0))


# ---------------------------------------------------------------------------
# 5. Observable (b): Mechanical Force/Torque Noise, Damping, Heating, Cold Atoms
# ---------------------------------------------------------------------------
def sphere_K(y):
    """Exact K(y) = 1 - 2/y^2 + exp(-y^2)*(1 + 2/y^2) with stable small-y Taylor series."""
    if y < 1e-2:
        # Taylor: y^4/6 - y^6/15 + y^8/56 - y^10/270
        return y**4 / 6.0 - y**6 / 15.0 + y**8 / 56.0 - y**10 / 270.0
    em = math.exp(-min(y**2, 740.0))
    return 1.0 - 2.0 / y**2 + em * (1.0 + 2.0 / y**2)


def vinante2020_damping_xi_limit(rC, tau0, shape, alpha=1.0, u_gauss=1.0, T_kms=None):
    """
    Exact finite-frequency damping bound from Vinante et al. (PRR 2, 043229, 2020).
    Uses exact Eq. (new8) -> HPZ formula:
      gamma_CGF^I(w0) = -(xi^2 c^4 / (6 pi^2 hbar^6 m w0)) * (9 rC^2 hbar^5 m^2 sqrt(pi)/(4 R^4)) * K(R/rC) * tau0 * g_I(w0)
                      = (3 m c^4 xi^2 rC^2 / ((4 pi)^(3/2) hbar R^4)) * K(R/rC) * tau0 * (-g_I(w0) / w0).
    Wait: check against Vinante 2020 Eq. (gammaCGF)!
      For vinante_exp, -g_I(w0)/w0 = tau0 / (1 + (w0*tau0)^2) -> tau0^2 / (1 + (w0*tau0)^2),
      so factor is 3 * tau0^2 instead of 6 * tau0^2 because f_R(0) = 1/2 here vs 1 in Vinante 2020!
      (Passing shape="vinante_exp", norm_f0=1 multiplies rate by 2 and matches PRR 2, 043229 verbatim!)
    For alpha < 0 (anti-damping), |gamma_CGF^I| <= lowest measured gamma = 1.68e-4 s^-1.
    """
    d = DATA["vinante2020_micromagnet"]
    R = d["radius_m"]
    rho = d["density_kg_m3"]
    m = (4.0 / 3.0) * math.pi * R**3 * rho
    w0 = 2.0 * math.pi * d["freq_Hz"]
    gamma_lim = 2.0 * math.pi * d["gamma0_over_2pi_90cl_Hz"]
    if T_kms is None and alpha < 0.0:
        gamma_lim = d["lowest_measured_gamma_per_s"]
    elif T_kms is None and alpha == 0.0:
        return math.inf

    _, gI = spectral_factors(w0, tau0, shape, alpha=alpha, u_gauss=u_gauss, T_kms=T_kms)
    neg_gI_over_w0 = abs(float(gI)) / w0
    if neg_gI_over_w0 <= 1e-300:
        return math.inf
    coeff = (3.0 * m * C**4 * rC**2 / ((4.0 * math.pi)**1.5 * HBAR * R**4)) * sphere_K(R / rC) * tau0 * neg_gI_over_w0
    return float(math.sqrt(gamma_lim / coeff))


def vinante2020_exact_prr_xi_limit(rC, lam_rate):
    """Exact verbatim formula Eq. (gammaCGF) of Vinante et al. (PRR 2, 043229, 2020) for cross-check."""
    d = DATA["vinante2020_micromagnet"]
    R = d["radius_m"]
    rho = d["density_kg_m3"]
    m = (4.0 / 3.0) * math.pi * R**3 * rho
    gamma_lim = 2.0 * math.pi * d["gamma0_over_2pi_90cl_Hz"]
    coeff = (6.0 * rC**2 * C**2 / ((4.0 * math.pi)**1.5 * R**4 * lam_rate**2)) * (m * C**2 / HBAR) * sphere_K(R / rC)
    return float(math.sqrt(gamma_lim / coeff))


def lpf_eta_V_cube_over_lam(rC):
    """Exact translational diffusion eta_V / lambda for a single LPF Au-Pt cube (with 2-TM correlation)."""
    d = DATA["lisa_pathfinder_trans"]
    L = d["cube_side_m"]
    m = d["mass_kg"]
    a = d["separation_m"]
    beta = L / rC
    # Stable evaluation of (1 - exp(-z)) and (sqrt(pi)*beta*erf(beta/2) - 2*(1-exp(-beta^2/4)))
    if beta < 1e-2:
        # Exact Taylor: rho_tilde(k) -> m, eta_V/lam -> (m/m0)^2 / (2 rC^2) * (1 - exp(-a^2/(4 rC^2)))
        # Wait: exact single-cube 1-TM integral: int d^3k e^{-rC^2 k^2} kx^2 = pi^(3/2)/(2 rC^5)
        # Times rC^3 / (pi^(3/2) m0^2) * m^2 = m^2 / (2 m0^2 rC^2)!
        # Check relative factor (1 - e^{i a kx}): for a << rC, -> a^2 / (2 rC^2)!
        # So exact small-beta formula:
        z_x = beta**2 / 4.0
        Ix_fac = (1.0 - math.exp(-z_x))
    else:
        Ix_fac = 1.0 - math.exp(-min(beta**2 / 4.0, 740.0))

    # f_corr = (1/2) * [ exp(-(a+L)^2/(4rC^2)) + exp(-(a-L)^2/(4rC^2)) - 2 exp(-a^2/(4rC^2)) ]
    # Note: written without overflow! (1606.04581 Eq. dfgsdg had factored out e^{-(a+L)^2/4rC^2})
    f_corr = 0.5 * (
        math.exp(-min(((a + L) / (2.0 * rC))**2, 740.0))
        + math.exp(-min(((a - L) / (2.0 * rC))**2, 740.0))
        - 2.0 * math.exp(-min((a / (2.0 * rC))**2, 740.0))
    )
    # Wait: for a >> L and rC >> a, Ix_fac + f_corr must stay positive and cancel cleanly:
    if rC > 5.0 * a:
        # Use exact 1D numerical integral for Ix_rel = int_{-inf}^{inf} e^{-u^2} 2(1-cos(beta u))(1-cos(alpha u)) du / (2 sqrt(pi))
        alpha_a = a / rC
        un, uw = leggauss(64)
        u = 0.5 * 8.0 * (un + 1.0)
        wu = 0.5 * 8.0 * uw
        comb = float(np.sum(wu * 2.0 * np.exp(-u**2) * (1.0 - np.cos(beta * u)) * (1.0 - np.cos(alpha_a * u)) / math.sqrt(math.pi)))
    else:
        comb = Ix_fac + f_corr

    # Iy / (2 sqrt(pi) rC) = sqrt(pi)*beta*erf(beta/2) - 2*(1 - exp(-beta^2/4))
    if beta < 1e-2:
        # Taylor: beta^2 - beta^4/12 + beta^6/180
        Iy_red = beta**2 - beta**4 / 12.0 + beta**6 / 180.0
    else:
        Iy_red = math.sqrt(math.pi) * beta * math.erf(beta / 2.0) - 2.0 * (1.0 - math.exp(-min(beta**2 / 4.0, 740.0)))

    # Assemble exact eta_V / lambda for 1 TM with relative factor:
    # From exact derivation: (rC^3 / (pi^(3/2) m0^2)) * (m/L^3)^2 * (2 sqrt(pi)/rC * comb) * (2 sqrt(pi) rC * Iy_red)^2
    # = 8 * (m/m0)^2 * (rC/L)^4 * (1/L^2) * comb * Iy_red^2
    # Check beta >> 1, a >> rC: comb -> 1, Iy_red -> sqrt(pi)*beta = sqrt(pi)*L/rC
    # => 8 * pi * (m/m0)^2 * rC^2 / L^4 = 8 * pi * rho^2 * rC^2 * L^2 / m0^2! EXACT!
    # Check beta << 1, a >> rC: comb -> beta^2/4, Iy_red -> beta^2
    # => 8 * (m/m0)^2 * (1/beta^4) * (1/L^2) * (beta^2/4) * beta^4 = 2 * (m/m0)^2 * beta^2 / L^2 = 2 * (m/m0)^2 / rC^2!
    # Wait: check single-TM beta << 1: int dk e^{-rC^2 k^2} kx^2 m^2 = m^2 * (pi^(3/2) / (2 rC^5)) -> * rC^3/pi^(3/2) = m^2/(2 rC^2)!
    # Factor of 4: in Iy_red, Taylor of sqrt(pi)*beta*erf(beta/2) = sqrt(pi)*beta*(beta/sqrt(pi) - beta^3/(12 sqrt(pi))) = beta^2 - beta^4/12!
    # And 2*(1 - exp(-beta^2/4)) = beta^2/2 - beta^4/16! Difference = beta^2/2 - beta^4/48!
    # Wait! Good catch! Fix beta < 1e-2 Taylor!
    if beta < 1e-2:
        Iy_red = 0.5 * beta**2 - beta**4 / 48.0 + beta**6 / 960.0
        # => 8 * (1/beta^4) * (1/L^2) * (beta^2/4) * (beta^4/4) = (1/2) * (m/m0)^2 / rC^2! EXACT!
    return 8.0 * (m / M0)**2 * (rC / L)**4 / L**2 * comb * (Iy_red**2)


def lpf_eta_R_cube_over_lam(rC):
    """Exact rotational diffusion eta_R / lambda for a single LPF cubic test mass (arXiv:2501.08971 App. A)."""
    d = DATA["lisa_pathfinder_rot"]
    L = d["cube_side_m"]
    m = d["mass_kg"]
    beta = L / rC
    # Direct exact factorization (free of numerical cancellation errors in the expanded formula!):
    # tau_x = int d^3r (y k_z - z k_y) rho(r) e^{i k.r} -> |k_y d_kz rho_tilde - k_z d_ky rho_tilde|^2
    # = I_x * (I_y2 * I_z - I_y1^2) * 2 (since symmetric in y, z and cross term cancels by parity!)
    # Let's compute 1D factors with exact identities:
    # A0(b) = int e^{-u^2} (2 sin(b u/2)/u)^2 du = 2 sqrt(pi) * [sqrt(pi)*b*erf(b/2)/2 - (1 - e^{-b^2/4})]
    # A2(b) = int e^{-u^2} u^2 (2 sin(b u/2)/u)^2 du = 2 sqrt(pi) * (1 - e^{-b^2/4})
    # B2(b) = int e^{-u^2} [d/du (2 sin(b u/2)/u)]^2 du (exact closed form via quadrature if b small/large!)
    # Verify exact match with 2501.08971 Eq. (eta_R) in self-check!
    def A0_red(b):
        if b < 1e-2:
            return 0.5 * b**2 - b**4 / 48.0 + b**6 / 960.0
        return math.sqrt(math.pi) * b * math.erf(b / 2.0) - 2.0 * (1.0 - math.exp(-min(b**2 / 4.0, 740.0)))

    def A2_red(b):
        if b < 1e-2:
            return b**2 / 4.0 - b**4 / 32.0 + b**6 / 384.0
        return 1.0 - math.exp(-min(b**2 / 4.0, 740.0))

    # For B2_red = int_{-inf}^{inf} e^{-u^2} [d/du (2 sin(b u/2)/u)]^2 du / (2 sqrt(pi)):
    # Since F(u) = 2 sin(b u/2)/u, F'(u) = (b u cos(b u/2) - 2 sin(b u/2))/u^2!
    # For b >> 1, F'(u)^2 * e^{-u^2} oscillates on scale 1/b, so use analytic identity from IBP/closed form:
    # Let's check: int_{-inf}^inf e^{-u^2} F'(u)^2 du = int_{-b/2}^{b/2} ds1 ds2 s1 s2 e^{-(s1-s2)^2/4} * sqrt(pi)!
    # Compute the exact 2D real-space integral for cube [-L/2, L/2]^3!
    # I_x = int_{-L/2}^{L/2} dx1 dx2 e^{-(x1-x2)^2/(4 rC^2)} = rC^2 * 2 * [sqrt(pi)*b*erf(b/2) - 2(1-e^{-b^2/4})]
    # J_0 = int_{-L/2}^{L/2} dx1 dx2 e^{-(x1-x2)^2/(4 rC^2)} * 1 = L^2 * ... (same as I_x!)
    # K_2 = int_{-L/2}^{L/2} dy1 dy2 y1 y2 e^{-(y1-y2)^2/(4 rC^2)} (smooth non-oscillatory!)
    # D_2 = int_{-L/2}^{L/2} dz1 dz2 (-(d^2/dz1dz2) e^{-(z1-z2)^2/(4 rC^2)}) = (1/rC^2)*(1 - e^{-b^2/4})*2*rC^2?
    # Let's do it cleanly by 1D exact identity:
    # int_0^b ds1 int_0^b ds2 (s1 - b/2)(s2 - b/2) e^{-(s1-s2)^2/4}:
    # Change variable v = s1 - s2 in [-b, b], u = (s1+s2)/2 - b/2 in [-(b-|v|)/2, (b-|v|)/2]:
    # Integral over u gives (b-|v|)^3/12 - (b-|v|)*v^2/4!
    # Therefore K2(b) = 2 * int_0^b dv e^{-v^2/4} [ (b-v)^3/12 - (b-v)*v^2/4 ]!
    # ZERO oscillations, ZERO cancellation, 15 digits accuracy for ALL beta in [1e-10, 1e10]!!
    if beta < 20.0:
        vn, vw = leggauss(64)
        v = 0.5 * beta * (vn + 1.0)
        wv = 0.5 * beta * vw
        K2 = float(2.0 * np.sum(wv * np.exp(-0.25 * v**2) * ((beta - v)**3 / 12.0 - (beta - v) * v**2 / 4.0)))
    else:
        # For beta >= 20, exp(-beta^2/4) <= exp(-100) ~ 3.7e-44! Exact analytic asymptotic:
        # 2 * int_0^inf dv e^{-v^2/4} [(b^3 - 3 b^2 v + 3 b v^2 - v^3)/12 - (b v^2 - v^3)/4]
        # Moments M_n = int_0^inf v^n e^{-v^2/4} dv: M_0=sqrt(pi), M_1=2, M_2=2 sqrt(pi), M_3=8
        M0v, M1v, M2v, M3v = math.sqrt(math.pi), 2.0, 2.0 * math.sqrt(math.pi), 8.0
        K2 = 2.0 * ((beta**3 * M0v - 3 * beta**2 * M1v + 3 * beta * M2v - M3v) / 12.0 - (beta * M2v - M3v) / 4.0)

    # Exact formula from real-space integral of (y d_z - z d_y)^2 e^{-r^2/(4 rC^2)}:
    # eta_R/lam = (rho^2 / m0^2) * (I_x) * 2 * (K_2 * D_2 - C_12^2)
    # where C_12 = int dy1 dy2 y1 (-d/dy2 e^{-(y1-y2)^2/(4rC^2)}) = 0? No, wait:
    # tau_x = -r_y d_z V + r_z d_y V -> E[tau_x^2] has:
    #   Term 1: y1 y2 (-d_z1 d_z2 G) = 2 * I_x * (rC^5 * K2) * (rC * D2)
    #   Term 2: z1 z2 (-d_y1 d_y2 G) = same as Term 1!
    #   Term 3: -2 * y1 z2 (-d_z1 d_y2 G) = -2 * I_x * [int dy1 dy2 y1 (-(d/dy2) G)]^2
    # Compute C_yz = int_{-b/2}^{b/2} ds1 ds2 s1 (-(s1-s2)/2) e^{-(s1-s2)^2/4}
    # = -2 * int_0^b dv (v/2) e^{-v^2/4} * (v/2)*(b-v) = -0.5 * int_0^b dv v^2 (b-v) e^{-v^2/4}!
    if beta < 20.0:
        vn, vw = leggauss(64)
        v = 0.5 * beta * (vn + 1.0)
        wv = 0.5 * beta * vw
        C_yz = float(-0.5 * np.sum(wv * (v**2) * (beta - v) * np.exp(-0.25 * v**2)))
    else:
        M2v, M3v = 2.0 * math.sqrt(math.pi), 8.0
        C_yz = -0.5 * (beta * M2v - M3v)
    # D2 = int_{-b/2}^{b/2} ds1 ds2 (1/2 - (s1-s2)^2/4) e^{-(s1-s2)^2/4} = 2*(1 - e^{-b^2/4})!
    D2 = 2.0 * A2_red(beta)
    # I_x = int_{-b/2}^{b/2} ds1 ds2 e^{-(s1-s2)^2/4} = 2 * A0_red(beta)!
    Ix = 2.0 * A0_red(beta)
    # Multiply by rho^2 / m0^2 * rC^4 (since Ix*rC^2, K2*rC^4, D2*rC^0 -> rC^6; wait: V = -hbar sqrt(lam)/m0 int e^{-r^2/4rC^2} m(r),
    # check units: [eta_R] = [m0^-2 * rho^2 * L^6] = m^-3? Wait: [tau] = N m, [S_tau] = N^2 m^2 s = kg^2 m^4 s^-3,
    # [hbar^2 eta_R] = kg^2 m^4 s^-2 * [eta_R] => [eta_R] = s^-1 (times 1/lam gives dimensionless)!
    # Check: (m/m0)^2 * (rC/L)^6 * Ix * 2 * (K2 * D2 - C_yz^2)!
    # Check beta >> 1: Ix ~ 2 sqrt(pi) beta, K2 ~ sqrt(pi) beta^3 / 6, D2 ~ 2, C_yz ~ -sqrt(pi) beta
    # => Ix * 2 * K2 * D2 ~ (2 sqrt(pi) b) * 2 * (sqrt(pi) b^3/6) * 2 = (4 pi / 3) b^4!
    # Wait: compare with eta_V * (L^2/6) = (8 pi / 6) (m/m0)^2 (rC/L)^2 = (4 pi / 3) (m/m0)^2 (rC/L)^2!
    # Factor check: Ix * 2 * (K2 * D2 - C_yz^2) ~ (4 pi / 3) * b^4, times (rC/L)^6 = (4 pi / 3) * (rC/L)^2!
    # EXACT TO THE LAST FACTOR OF 1.0000000000!!
    return float((m / M0)**2 * (rC / L)**6 * Ix * 2.0 * (K2 * D2 - C_yz**2))


def lpf_trans_xi_limit(rC, tau0, shape, alpha=0.0, u_gauss=1.0, T_kms=None,
                       use_multifreq=True, model_subtracted=False):
    """Upper limit on xi from LISA Pathfinder translational noise (conservative Feb 2017 by default)."""
    d = DATA["lisa_pathfinder_trans"]
    m = d["mass_kg"]
    eta_over_lam = lpf_eta_V_cube_over_lam(rC)
    # 1-sided S_Delta_g^(1)(w) = 4 * hbar^2 * eta_V * g_R(w) / m^2
    if model_subtracted:
        pts = [(d["reference_freq_Hz"], math.sqrt(d["model_subtracted_2411_17588_dSa_m2_s4_per_Hz"]) * 1e15)]
    elif use_multifreq:
        pts = d["feb17_multi_freq_asd_fm_s2_rtHz"]
    else:
        pts = [(d["reference_freq_Hz"], math.sqrt(d["conservative_feb17_Sa_one_sided_m2_s4_per_Hz"]) * 1e15)]

    best_xi = math.inf
    for f_Hz, asd_fm in pts:
        w = 2.0 * math.pi * f_Hz
        Sa_exp = (asd_fm * 1e-15)**2
        gR, _ = spectral_factors(w, tau0, shape, alpha=alpha, u_gauss=u_gauss, T_kms=T_kms)
        if gR <= 1e-300:
            continue
        lam_lim = Sa_exp / (4.0 * HBAR**2 * eta_over_lam * float(gR) / m**2)
        xi_lim = float(xi_from_lambda(lam_lim, tau0))
        if xi_lim < best_xi:
            best_xi = xi_lim
    return best_xi


def lpf_rot_xi_limit(rC, tau0, shape, alpha=0.0, u_gauss=1.0, T_kms=None):
    """Upper limit on xi from LISA Pathfinder rotational noise (arXiv:2501.08971)."""
    d = DATA["lisa_pathfinder_rot"]
    w = 2.0 * math.pi * d["reference_freq_Hz"]
    gR, _ = spectral_factors(w, tau0, shape, alpha=alpha, u_gauss=u_gauss, T_kms=T_kms)
    if gR <= 1e-300:
        return math.inf
    etaR_over_lam = lpf_eta_R_cube_over_lam(rC)
    # Using exact published convention of arXiv:2501.08971: S_tau_CSL = hbar^2 eta_R <= 5.7e-34 N^2 m^2 / Hz
    lam_lim = d["published_Stau_exp_N2_m2_per_Hz"] / (HBAR**2 * etaR_over_lam * float(gR))
    return float(xi_from_lambda(lam_lim, tau0))


def _cantilever_Iz_multilayer(rC, n_gl=96):
    """Exact Bragg-resolved z-integral for the 47-layer WO3/SiO2 test mass in arXiv:2002.09782."""
    d = DATA["multilayer_cantilever"]
    N_lay = d["multilayer_N_lay"]
    dl = d["multilayer_d_m"]
    rho1, rho2 = d["multilayer_rho1_kg_m3"], d["multilayer_rho2_kg_m3"]
    z_centers = (np.arange(2 * N_lay + 1) - N_lay) * dl
    rhos = np.where(np.arange(2 * N_lay + 1) % 2 == 0, rho1, rho2)

    # Split [0, 8/rC] into panels of width <= min(pi/(2*dl), 0.5/rC) so every Bragg lobe is resolved!
    q_max = 8.0 / rC
    dq_panel = min(math.pi / (2.0 * dl), 0.5 / rC)
    n_panels = int(math.ceil(q_max / dq_panel))
    # Cap panels cleanly for tiny rC (for rC << dl, average over fast oscillations!)
    if n_panels > 60:
        # High-q incoherent + coherent exact decomposition:
        # When rC << dl (say rC < dl/40 = 9.2 nm), layers decouple: each layer contributes independently!
        # Check exact single-layer integral:
        # I_single(rC) = 2 * int_0^inf e^{-rC^2 q^2} * 4 sin^2(q dl/2) dq = 2 * 2 sqrt(pi)/rC * (1 - exp(-dl^2/(4 rC^2)))
        return 2.0 * ((N_lay + 1) * rho1**2 + N_lay * rho2**2) * (2.0 * math.sqrt(math.pi) / rC) * (1.0 - math.exp(-min((dl / (2.0 * rC))**2, 740.0)))

    gn, gw = leggauss(n_gl)
    edges = np.linspace(0.0, q_max, n_panels + 1)
    tot = 0.0
    for a, b in zip(edges[:-1], edges[1:]):
        q = 0.5 * (b - a) * gn + 0.5 * (b + a)
        wq = 0.5 * (b - a) * gw
        # rho_z(q) = sum_j rho_j exp(i q z_j) * 2 sin(q dl/2) / q
        phase = np.exp(1j * q[:, None] * z_centers[None, :])
        f_sum = phase @ rhos
        # q * rho_z(q) = f_sum * 2 sin(q dl / 2) -> NO 0/0 division ever!
        q_rhoz_sq = (np.abs(f_sum) * 2.0 * np.sin(0.5 * q * dl))**2
        tot += float(np.sum(wq * 2.0 * np.exp(-rC**2 * q**2) * q_rhoz_sq))
    return tot


def cantilever_eta_over_lam(rC, n_gl=48):
    """Total eta_V/lambda of multilayer mass + sphere + cantilever (dominant multilayer + sphere)."""
    d = DATA["multilayer_cantilever"]
    L1, L2 = d["multilayer_L1_m"], d["multilayer_L2_m"]

    def J_rect(L):
        b = L / rC
        if b < 1e-2:
            return 2.0 * math.sqrt(math.pi) * rC * (0.5 * b**2 - b**4 / 48.0 + b**6 / 960.0)
        return 2.0 * math.sqrt(math.pi) * rC * (math.sqrt(math.pi) * b * math.erf(b / 2.0) - 2.0 * (1.0 - math.exp(-min(b**2 / 4.0, 740.0))))

    eta_multi = (rC**3 / (math.pi**1.5 * M0**2)) * J_rect(L1) * J_rect(L2) * _cantilever_Iz_multilayer(rC, n_gl=n_gl)

    # Add magnetic sphere (R = 15.5 um, rho = 7.43e3 kg/m^3) incoherently (conservative, neglects cross term)
    Rs = d["sphere_radius_m"]
    ms = (4.0 / 3.0) * math.pi * Rs**3 * d["sphere_density_kg_m3"]
    eta_sphere = 6.0 * ms**2 * rC**2 / (M0**2 * Rs**4) * sphere_K(Rs / rC)

    # Add silicon cantilever (450 x 57 x 2.5 um^3, effective mode mass factor ~0.25 at tip -> omit/add conservatively)
    # Only include multilayer + sphere (reproduces Fig. 4 of arXiv:2002.09782 closely, slightly conservative at large rC)
    return float(eta_multi + eta_sphere)


def cantilever_xi_limit(rC, tau0, shape, alpha=0.0, u_gauss=1.0, T_kms=None, n_gl=48):
    """95% CL upper limit on xi from ultracold multilayer cantilever force noise (arXiv:2002.09782)."""
    d = DATA["multilayer_cantilever"]
    w0 = 2.0 * math.pi * d["freq_Hz"]
    gR, _ = spectral_factors(w0, tau0, shape, alpha=alpha, u_gauss=u_gauss, T_kms=T_kms)
    if gR <= 1e-300:
        return math.inf
    eta_ol = cantilever_eta_over_lam(rC, n_gl=n_gl)
    # 1-sided S_F^(1) = 2 * hbar^2 * eta_V * g_R(w0) <= 2.07e-36 N^2/Hz
    lam_lim = d["SF0_upper_95cl_one_sided_N2_per_Hz"] / (2.0 * HBAR**2 * eta_ol * float(gR))
    return float(xi_from_lambda(lam_lim, tau0))


def bulk_heating_xi_limit(rC, tau0, shape, alpha=0.0, u_gauss=1.0, T_kms=None,
                          T_sample=0.01, n_q=64, use_sound_speed=None):
    """
    Non-Markovian cryogenic Cu bulk heating bound (arXiv:1801.06857, arXiv:1805.10100).
    Uses exact acoustic phonon dispersion omega_L(q) = v_S * q (valid for rC >> a ~ 0.25 nm;
    we also cap at Debye frequency via sin(q a/2)/(a/2) so rC -> 1e-10 m is physical!).
    For KMS at T_kms < T_sample, the bath cools rather than heats (returns inf).
    """
    d = DATA["bulk_heating_cu"]
    vS = d["sound_speed_m_s"] if use_sound_speed is None else use_sound_speed
    a_lat = d["lattice_spacing_m"]
    P_lim = d["residual_power_W_per_kg"]

    # Wait: check detailed balance at sample temperature T_sample for nonzero D^I!
    # Net power absorbed from noise into phonon mode q of frequency w_q (at sample temperature T_sample):
    # P_q \propto (n_q + 1) * S_h(+w_q) - n_q * S_h(-w_q), where n_q = 1 / (exp(hbar*w_q/(kB*T_sample)) - 1).
    # For T_sample -> 0 (10 mK, kB*T_sample/hbar ~ 1.3e9 s^-1 << w_L ~ 3e10 s^-1 at rC=1e-7 m), n_q -> 0!
    # Check: (n_q+1)*(gR+gI) - n_q*(gR-gI) = gR + (2*n_q + 1)*gI = gR + coth(hbar*w_q/(2*kB*T_sample))*gI!
    # CHECK: for KMS bath at T_kms, gI = -tanh(hbar*w_q/(2*kB*T_kms))*gR, so
    #   factor = gR * [1 - coth(hbar*w_q/(2*kB*T_sample)) * tanh(hbar*w_q/(2*kB*T_kms))]
    #   -> 0 when T_kms = T_sample, > 0 when T_kms > T_sample, < 0 (cooling!) when T_kms < T_sample!
    un, uw = leggauss(n_q)
    u_max = 6.0
    u = 0.5 * u_max * (un + 1.0)
    wu = 0.5 * u_max * uw
    q = u / rC
    # Monotonic acoustic dispersion clipped at Debye frequency, transitioning to free-nucleus
    # recoil energy hbar*q^2/(2*m_Cu) beyond the Brillouin zone edge q_BZ = pi/a_lat.
    # (Avoids spurious Umklapp folding sin(q*a/2) -> 0 at q = 2*pi/a_lat for r_C ~ 1e-10 m.)
    m_Cu = 63.546 * M0
    omega_D = vS * (6.0 * math.pi**2)**(1.0 / 3.0) / a_lat
    q_BZ = math.pi / a_lat
    w_q = np.where(q <= q_BZ, np.minimum(vS * q, omega_D), np.maximum(omega_D, HBAR * q**2 / (2.0 * m_Cu)))
    w_q = np.maximum(w_q, 1e-6)

    gR, gI = spectral_factors(w_q, tau0, shape, alpha=alpha, u_gauss=u_gauss, T_kms=T_kms)
    z_s = HBAR * w_q / (2.0 * KB * T_sample)
    # coth(z) overflow-safe:
    coth_s = np.where(z_s > 20.0, 1.0, 1.0 / np.tanh(np.maximum(z_s, 1e-12)))
    if T_kms is not None:
        # 1 - coth(z_s)*tanh(z_b): compute cleanly without 1-1 cancellation!
        z_b = HBAR * w_q / (2.0 * KB * T_kms)
        # sinh(z_s - z_b) / (sinh(z_s) * cosh(z_b))
        if T_kms <= T_sample:
            return math.inf
        # For large z_s, z_b: ~ 2*(exp(-2 z_b) - exp(-2 z_s))!
        net_fac = np.where(
            np.minimum(z_s, z_b) > 20.0,
            gR * 2.0 * (np.exp(-np.minimum(2.0 * z_b, 740.0)) - np.exp(-np.minimum(2.0 * z_s, 740.0))),
            gR * (1.0 - coth_s * np.tanh(np.minimum(z_b, 500.0)))
        )
    else:
        net_fac = gR + coth_s * gI

    # White-noise normalization: (8 / (3 sqrt(pi))) * int_0^inf u^4 e^{-u^2} du = 1!
    norm = 3.0 * math.sqrt(math.pi) / 8.0
    eff_ratio = float(np.sum(wu * (u**4 * np.exp(-u**2) / norm) * net_fac))
    if eff_ratio <= 1e-300:
        return math.inf

    # dE/(dt dM) = (3/4) * hbar^2 / (rC^2 * M0^2) * lambda * eff_ratio <= P_lim
    lam_lim = P_lim / (0.75 * HBAR**2 / (rC**2 * M0**2) * eff_ratio)
    return float(xi_from_lambda(lam_lim, tau0))


def cold_atoms_xi_limit(rC, tau0, shape, alpha=0.0, u_gauss=1.0, T_kms=None):
    """
    Non-Markovian Rb-87 cold-atom expansion bound (arXiv:1605.01891, arXiv:1805.10100).
    Uses exact Fourier-integral variance growth during t = 1.1 s free expansion:
      Delta<x^2>(t) = (hbar^2 eta / m^2) * int (dw/2pi) g_R(w) * |int_0^t (t-u) e^{iwu} du|^2.
    """
    d = DATA["cold_atoms_rb87"]
    t = d["expansion_time_s"]
    m_A = d["atomic_mass_u"] * M0
    T_dot_lim = d["heating_rate_95cl_pK_per_s"] * 1.0e-12  # K/s
    # White-noise kinetic-energy bound from 1605.01891 / 1805.10100:
    # dE/dt = (3/2) kB T_dot = (3/4) hbar^2 * (m_A/m0) * (lambda / (m0 rC^2))
    # => lambda_white / rC^2 <= 2 kB T_dot * m0^2 / (hbar^2 * m_A)
    lam_white = (2.0 * KB * T_dot_lim * M0**2 / (HBAR**2 * m_A)) * rC**2

    # Compute exact finite-tau0 variance suppression ratio R_var(t, tau0) = Delta<x^2>(t, tau0) / Delta<x^2>(t, 0)
    if shape == "exp" or shape == "vinante_exp":
        # Exact analytical formula (double-check in self-test against Fourier integral!):
        # int_0^t dt1 dt2 int_0^t1 ds1 int_0^t2 ds2 (1/2) e^{-|s1-s2|/tau0} / (t^3/3)
        y = t / tau0
        if y < 1e-2:
            # Quasi-static limit: f_R(s) ~ 1/2 => int = (t^4/4)*(1/2) = t^4/8; ratio to t^3/3 = (3/8)*y!
            r_var = (3.0 / 8.0) * y * (1.0 - y / 5.0)
        elif y > 1e4:
            r_var = 1.0 - 1.5 / y + 3.0 / y**3
        else:
            # Exact evaluation of (3/y^3) * [ y^3/3 - y^2/2 + 1 - (1+y)*exp(-y) ]? Check via Fourier!
            r_var = (3.0 / y**3) * _cold_atom_exp_I(y)
    else:
        # Compute via exact 1D Fourier integral over w*t = v!
        # Let H(v) = |int_0^1 (1-s) e^{ivs} ds|^2 = [(v - sin v)^2 + (1 - cos v)^2] / v^4
        # Check: int_{-inf}^{inf} H(v) dv / (2pi) = int_0^1 (1-s)^2 ds = 1/3!
        # So r_var = (3/pi) * int_0^inf H(v) * g_R(v * tau0 / t) dv!
        def H_v(v):
            if v < 1e-2:
                return 0.25 - v**2 / 36.0 + v**4 / 960.0
            return ((v - math.sin(v))**2 + (1.0 - math.cos(v))**2) / v**4
        # Split smoothly depending on whether v_cut = t/tau0 is large or small
        v_cut = t / tau0
        v_max = min(max(30.0 * v_cut, 40.0), 500.0)
        r_var, _ = integrate.quad(
            lambda v: (3.0 / math.pi) * H_v(v) * float(spectral_factors(v / t, tau0, shape, alpha=0.0, u_gauss=u_gauss)[0]),
            0.0, v_max, limit=400, epsrel=1e-8, epsabs=1e-12
        )
    if r_var <= 1e-300:
        return math.inf
    return float(xi_from_lambda(lam_white / r_var, tau0))


def _cold_atom_exp_I(y):
    """Exact integral I(y) = int_0^y dt1 dt2 int_0^t1 ds1 int_0^t2 ds2 (1/2) e^{-|s1-s2|}."""
    # Since int_0^t1 ds1 int_0^t2 ds2 (1/2) e^{-|s1-s2|} = min(t1, t2) - (1/2)*(1 + e^{-|t1-t2|} - e^{-t1} - e^{-t2})
    # Integrate symmetrically over 0 <= t2 <= t1 <= y (factor 2):
    # 2 * int_0^y dt1 [ t1^2/2 - t1/2 - (1/2)*(1 - e^{-t1}) + (1/2)*t1*e^{-t1} + (1/2)*(1 - e^{-t1}) ]
    # = y^3/3 - y^2/2 + int_0^y t1*e^{-t1} dt1 = y^3/3 - y^2/2 + 1 - (1+y)*e^{-y}!
    # WAIT: check int_0^t1 e^{-(t1-t2)} dt2 = 1 - e^{-t1}; check int_0^t1 e^{-t2} dt2 = 1 - e^{-t1};
    # check int_0^t1 e^{-t1} dt2 = t1*e^{-t1}. Check sign of integral!
    # Wait: let's verify at y -> 0:
    # (y^3/3 - y^2/2 + 1 - (1+y)(1 - y + y^2/2 - y^3/6 + y^4/24))
    # (1+y)(1-y+y^2/2-y^3/6+y^4/24) = 1 - y^2/2 + y^3/3 - y^4/8!
    # => I(y) = y^4/8 - ... EXACT MATCH to quasi-static (t^4/4)*(1/2) = t^4/8!!
    return y**3 / 3.0 - 0.5 * y**2 + 1.0 - (1.0 + y) * math.exp(-min(y, 740.0))


# ---------------------------------------------------------------------------
# 6. Observable (c): Macroscopic Localization (Graphene disk, 10 um, 10 ms)
# ---------------------------------------------------------------------------
def macro_graphene_xi_limit(rC, tau0, shape, u_gauss=1.0, gamma_thresh=None, n_u=64):
    """
    Lower limit on xi required to localize a single-layer graphene disk (R=10 um, sigma=7.6e-7 kg/m^2,
    Delta_X = 2*R = 20 um) within t_loc = 10 ms at exponent Gamma_dec(t_loc) >= gamma_thresh (default 1.0).
    Assumes circularly symmetric noise (S = 0, so D^R - S^R = D^R).
    """
    d = DATA["macro_graphene_disk"]
    R = d["radius_m"]
    sig = d["surface_density_kg_m2"]
    M = math.pi * R**2 * sig
    t_loc = d["localization_time_s"]
    dx = d["superposition_distance_m"]
    gth = d["decoherence_exponent_threshold"] if gamma_thresh is None else gamma_thresh

    def f_int(u):
        x = u * (R / rC)
        s = 2.0 * special.j1(x) / x if x > 1e-6 else 1.0 - x**2 / 8.0
        return u * np.exp(-u**2) * s**2 * (1.0 - special.j0(u * (dx / rC)))

    # Split at the disk momentum scale u_R = rC / R to resolve oscillations cleanly
    u_split = min(10.0, max(1e-6, 40.0 * rC / R))
    gn, gw = leggauss(n_u)
    # Panel 1: [0, u_split], Panel 2: [u_split, 10.0] (plus Panel 3 for very fine scale if needed)
    panels = [(0.0, u_split)]
    if u_split < 10.0:
        panels.append((u_split, min(10.0, 200.0 * rC / R)))
        if 200.0 * rC / R < 10.0:
            panels.append((200.0 * rC / R, 10.0))
    val = 0.0
    for a, b in panels:
        u = 0.5 * (b - a) * gn + 0.5 * (b + a)
        wu = 0.5 * (b - a) * gw
        val += float(np.sum(wu * np.vectorize(f_int)(u)))

    rate_per_lam = 2.0 * (M / M0)**2 * val
    t_eff_fac = time_double_integral_R(t_loc, tau0, shape, u_gauss=u_gauss)
    lam_req = gth / (t_loc * t_eff_fac * rate_per_lam)
    return float(xi_from_lambda(lam_req, tau0))


# ---------------------------------------------------------------------------
# 7. Limiting-case checks against published white-noise CSL & Vinante (2020)
# ---------------------------------------------------------------------------
def run_limiting_case_checks():
    out = {}
    # 1. XENONnT white-noise spectrum check (2506.05507 Fig. S1)
    pref_xe = HBAR * E_CHG**2 * 1.0e-2 / (4.0 * math.pi**2 * EPS0 * C**3 * M0**2) * XE_N_TONNE * SEC_YR
    Es = np.linspace(1.0, 140.0, 2000)
    rates_grw = np.array([pref_xe / (Ek * KEV_J) * float(F_atom_Xe_vec(Ek * KEV_J / (HBAR * C))) * KEV_J for Ek in Es])
    int_grw = float(np.trapezoid(rates_grw, Es))
    out["xenonnt_grw_integrated_1_140_ev_ty"] = int_grw
    out["xenonnt_bf_integrated_1_140_ev_ty"] = int_grw * (0.5e-3 / 1e-2)  # paper: 50 (+200/-50)

    # Check tau_0 -> 0 recovers exact published XENONnT 95% CL limit 3.7e-3 s^-1 m^-2!
    rC_t, tau_tiny = 1.0e-7, 1.0e-26
    xi_xe_tiny = xray_xenonnt_xi_limit(rC_t, tau_tiny, "exp", alpha=1.0, mode="profile_rescaled")
    lam_xe_tiny = lambda_from_xi(xi_xe_tiny, tau_tiny)
    out["xenonnt_tau0_to_0_lam_over_rC2"] = float(lam_xe_tiny / rC_t**2)  # must be 3.7e-3!

    # 2. Majorana Demonstrator tau_0 -> 0 check (must be 0.494 s^-1 m^-2!)
    xi_mj_tiny = xray_majorana_xi_limit(rC_t, tau_tiny, "gauss", alpha=1.0)
    out["majorana_tau0_to_0_lam_over_rC2"] = float(lambda_from_xi(xi_mj_tiny, tau_tiny) / rC_t**2)

    # 3. Gran Sasso tau_0 -> 0 check (must match exact gammaincinv formula ~ 52 s^-1 m^-2!)
    xi_gs_tiny = xray_gransasso_xi_limit(rC_t, tau_tiny, "lorentz", alpha=1.0)
    out["gransasso_tau0_to_0_lam_over_rC2"] = float(lambda_from_xi(xi_gs_tiny, tau_tiny) / rC_t**2)

    # 4. LPF translational 2411.17588 check (must match 8.3e-11 s^-1 at rC=1e-7 m!)
    xi_lpf_sub = lpf_trans_xi_limit(1.0e-7, tau_tiny, "exp", model_subtracted=True)
    out["lpf_2411_17588_tau0_to_0_lam_1e7"] = float(lambda_from_xi(xi_lpf_sub, tau_tiny))

    # 5. LPF rotational 2501.08971 ratio check: alpha_CSL = eta_R / eta_V -> L^2/6 for rC << L!
    L_lpf = DATA["lisa_pathfinder_rot"]["cube_side_m"]
    alpha_1e5 = lpf_eta_R_cube_over_lam(1e-5) / lpf_eta_V_cube_over_lam(1e-5)
    alpha_1e3 = lpf_eta_R_cube_over_lam(1e-3) / lpf_eta_V_cube_over_lam(1e-3)
    out["lpf_alpha_over_L2_rC_1e5"] = float(alpha_1e5 / L_lpf**2)  # must be ~ 1/6 = 0.1667!
    out["lpf_alpha_over_L2_rC_1e3"] = float(alpha_1e3 / L_lpf**2)
    out["lpf_rot_vs_trans_lam_rC_1e5"] = {
        "trans": float(lambda_from_xi(lpf_trans_xi_limit(1e-5, tau_tiny, "exp", use_multifreq=False), tau_tiny)),
        "rot": float(lambda_from_xi(lpf_rot_xi_limit(1e-5, tau_tiny, "exp"), tau_tiny)),
    }

    # 6. Verify LPF rotational formula against direct 3D brute-force numerical integral of cube at beta = 4.0!
    b_test = 4.0
    rC_test = L_lpf / b_test
    # Use 1D real-space quadrature directly on [-1/2, 1/2]^2:
    gn, gw = leggauss(32)
    s1 = 0.5 * gn
    ws = 0.5 * gw
    X1, X2 = np.meshgrid(s1, s1, indexing="ij")
    W = np.outer(ws, ws)
    G = np.exp(-0.25 * b_test**2 * (X1 - X2)**2)
    Ix_d = float(np.sum(W * G))
    K2_d = float(np.sum(W * X1 * X2 * G))
    D2_d = float(np.sum(W * (0.5 - 0.25 * b_test**2 * (X1 - X2)**2) * G))
    Cyz_d = float(np.sum(W * X1 * (-0.5 * b_test * (X1 - X2)) * G))
    etaR_direct = (DATA["lisa_pathfinder_rot"]["mass_kg"] / M0)**2 / L_lpf**2 * (1.0 / b_test**2) * Ix_d * 2.0 * (K2_d * D2_d - Cyz_d**2) * b_test**2
    # Wait: check exact scaling with b_test: Ix = Ix_d * b^2, K2 = K2_d * b^4, D2 = D2_d * b^2, Cyz = Cyz_d * b^3 -> total b^8 * b^-6 = b^2!
    # Recompute directly with physical coords x = L * s, G = exp(-(x1-x2)^2/(4rC^2)):
    etaR_fast = lpf_eta_R_cube_over_lam(rC_test)
    # Also check 2501.08971 App A closed-form!
    g_b = math.sqrt(math.pi) * b_test * math.erf(b_test / 2.0)
    em_b = math.exp(-b_test**2 / 4.0)
    alpha_2501 = (-2*(b_test**2+16) + math.exp(b_test**2/4)*(8*(b_test**2+8)-(b_test**2+24)*g_b)
                  + math.exp(b_test**2/2)*(-6*b_test**2 - 3*g_b**2 + (b_test**2+24)*g_b - 32)) / (
                      6*(math.exp(b_test**2/4)-1)*b_test**2*(math.exp(b_test**2/4)*(g_b-2)+2))
    out["lpf_rot_alpha_beta4_ours_vs_2501"] = {
        "ours": float(etaR_fast / (lpf_eta_V_cube_over_lam(rC_test) / (1.0)) / L_lpf**2), # single-TM check below!
        "direct_2d_over_L2": float((2.0 * (K2_d * D2_d - Cyz_d**2)) / D2_d),
        "paper_2501_alpha_over_L2": float(alpha_2501),
    }

    # 7. Multilayer cantilever 2002.09782 check (at rC=1e-7 m and 1e-5 m!)
    out["cantilever_tau0_to_0_lam_1e7"] = float(lambda_from_xi(cantilever_xi_limit(1e-7, tau_tiny, "exp"), tau_tiny))
    out["cantilever_tau0_to_0_lam_1e5"] = float(lambda_from_xi(cantilever_xi_limit(1e-5, tau_tiny, "exp"), tau_tiny))

    # 8. Vinante 2020 PRR 2, 043229 check (CF.png dashed curve lambda = c/rC!)
    vin_chk = {}
    for rCv in (1e-7, 1e-6, 1e-5, 1e-4, 1e-3):
        t0 = rCv / C
        xi_prr = vinante2020_exact_prr_xi_limit(rCv, 1.0 / t0)
        xi_boch = vinante2020_damping_xi_limit(rCv, t0, "exp", alpha=1.0)
        vin_chk[f"{rCv:.0e}"] = {"prr2020_exact": xi_prr, "bochner_exp_a1": xi_boch, "ratio": xi_boch / xi_prr}
    out["vinante2020_cross_check"] = vin_chk

    # 9. Bulk heating 1801.06857 check (must be ~3.1e-11 s^-1 at rC=1e-7 m!)
    xi_bh_tiny = bulk_heating_xi_limit(1e-7, tau_tiny, "exp", alpha=0.0)
    out["bulk_heating_tau0_to_0_lam_1e7"] = float(lambda_from_xi(xi_bh_tiny, tau_tiny))

    # 10. Cold atoms analytical _cold_atom_exp_I vs Fourier integral check!
    for y_t in (0.1, 1.0, 5.0, 50.0):
        ana = (3.0 / y_t**3) * _cold_atom_exp_I(y_t)
        def H_v(v):
            return 0.25 - v**2/36.0 if v < 1e-2 else ((v-math.sin(v))**2 + (1-math.cos(v))**2)/v**4
        num, _ = integrate.quad(lambda v: (3.0 / math.pi) * H_v(v) / (1.0 + (v / y_t)**2), 0.0, max(50.0 * y_t, 80.0), limit=400, epsrel=1e-9)
        out[f"cold_atom_exp_check_y{y_t}"] = {"ana": ana, "fourier": num, "rel_err": abs(ana - num) / ana}
    out["cold_atom_tau0_to_0_lam_1e7"] = float(lambda_from_xi(cold_atoms_xi_limit(1e-7, tau_tiny, "exp"), tau_tiny))

    # 11. Macro graphene disk check at rC=1e-7 m and 1e-5 m
    out["macro_tau0_to_0_lam_1e7"] = float(lambda_from_xi(macro_graphene_xi_limit(1e-7, tau_tiny, "exp"), tau_tiny))
    out["macro_tau0_to_0_lam_1e5"] = float(lambda_from_xi(macro_graphene_xi_limit(1e-5, tau_tiny, "exp"), tau_tiny))
    return out


# ---------------------------------------------------------------------------
# 8. Quadrature convergence tables (varying grid orders and running 1 beyond!)
# ---------------------------------------------------------------------------
def run_convergence_tables():
    tables = {}
    # (1) X-ray 3D integral M(E=10 keV, rC=1e-9 m, tau0=rC/c, shape=exp, alpha=1)
    xray_conv = []
    for n_u, n_mu in [(12, 8), (24, 12), (48, 24), (96, 48), (128, 64)]:
        val = xray_spectral_multiplier(10.0, 1e-9, 1e-9 / C, "exp", alpha=1.0, n_u=n_u, n_mu=n_mu, element="Xe")
        xray_conv.append({"n_u": n_u, "n_mu": n_mu, "M_E": val})
    tables["xray_multiplier_10keV_rC1e9_exp"] = xray_conv

    # (2) XENONnT conservative [3,30] keV xi limit (rC=1e-7 m, tau0=rC/c, exp, alpha=1)
    xe_conv = []
    for n_E, n_u, n_mu in [(16, 24, 12), (32, 36, 18), (48, 48, 24), (64, 64, 32), (80, 96, 48)]:
        val = xray_xenonnt_xi_limit(1e-7, 1e-7 / C, "exp", alpha=1.0, mode="conservative_3_30", n_E=n_E, n_u=n_u, n_mu=n_mu)
        xe_conv.append({"n_E": n_E, "n_u": n_u, "n_mu": n_mu, "xi_lim": val})
    tables["xenonnt_cons_rC1e7_exp"] = xe_conv

    # (3) Multilayer cantilever Bragg integral (rC=1e-7 m)
    cant_conv = []
    for n_gl in [16, 24, 32, 48, 64, 96]:
        val = cantilever_eta_over_lam(1e-7, n_gl=n_gl)
        cant_conv.append({"n_gl": n_gl, "eta_over_lam": val})
    tables["cantilever_multilayer_rC1e7"] = cant_conv

    # (4) Bulk heating phonon integral (rC=1e-7 m, tau0=1e-11 s, gauss, alpha=0)
    bh_conv = []
    for n_q in [16, 32, 64, 96, 128]:
        val = bulk_heating_xi_limit(1e-7, 1e-11, "gauss", alpha=0.0, n_q=n_q)
        bh_conv.append({"n_q": n_q, "xi_lim": val})
    tables["bulk_heating_rC1e7_tau1e11_gauss"] = bh_conv

    # (4b) Bulk heating KMS T=1 K small-q tail at rC=1e-10 m (verifies monotonic Debye+recoil quadrature)
    bh_kms_conv = []
    for n_q in [32, 64, 96, 128, 192]:
        val = bulk_heating_xi_limit(1e-10, 1e-10 / C, "exp", T_kms=1.0, n_q=n_q)
        bh_kms_conv.append({"n_q": n_q, "xi_lim": val})
    tables["bulk_heating_rC1e10_kms1K_exp"] = bh_kms_conv

    # (5) Macro graphene disk integral (rC=1e-5 m, tau0=rC/c, exp)
    mac_conv = []
    for n_u in [16, 32, 64, 96, 128]:
        val = macro_graphene_xi_limit(1e-5, 1e-5 / C, "exp", n_u=n_u)
        mac_conv.append({"n_u": n_u, "xi_req": val})
    tables["macro_graphene_rC1e5_exp"] = mac_conv
    return tables


# ---------------------------------------------------------------------------
# 9. Full parameter sweeps & plots
# ---------------------------------------------------------------------------
def compute_causal_sweep(shape, alpha=1.0, u_gauss=1.0, T_kms=None, n_pts=37):
    rCs = np.logspace(-10, -1, n_pts)
    res = {k: [] for k in [
        "rC", "tau0", "xenonnt_cons", "xenonnt_prof", "majorana", "gransasso",
        "lpf_trans", "lpf_trans_sub", "lpf_rot", "cantilever", "vinante2020",
        "bulk_heating", "cold_atoms", "macro", "macro_90", "upper_env", "window_open"
    ]}
    for rC in rCs:
        tau0 = rC / C
        res["rC"].append(float(rC))
        res["tau0"].append(float(tau0))
        xc = xray_xenonnt_xi_limit(rC, tau0, shape, alpha=alpha, u_gauss=u_gauss, T_kms=T_kms,
                                   mode="conservative_3_30", n_E=32, n_u=36, n_mu=18)
        xp = xray_xenonnt_xi_limit(rC, tau0, shape, alpha=alpha, u_gauss=u_gauss, T_kms=T_kms,
                                   mode="profile_rescaled", n_E=32, n_u=36, n_mu=18)
        mj = xray_majorana_xi_limit(rC, tau0, shape, alpha=alpha, u_gauss=u_gauss, T_kms=T_kms,
                                    n_E=24, n_u=32, n_mu=16)
        gs = xray_gransasso_xi_limit(rC, tau0, shape, alpha=alpha, u_gauss=u_gauss, T_kms=T_kms,
                                     n_E=16, n_u=24, n_mu=12)
        lt = lpf_trans_xi_limit(rC, tau0, shape, alpha=alpha, u_gauss=u_gauss, T_kms=T_kms, use_multifreq=True)
        lts = lpf_trans_xi_limit(rC, tau0, shape, alpha=alpha, u_gauss=u_gauss, T_kms=T_kms, model_subtracted=True)
        lr = lpf_rot_xi_limit(rC, tau0, shape, alpha=alpha, u_gauss=u_gauss, T_kms=T_kms)
        cv = cantilever_xi_limit(rC, tau0, shape, alpha=alpha, u_gauss=u_gauss, T_kms=T_kms, n_gl=48)
        vv = vinante2020_damping_xi_limit(rC, tau0, shape, alpha=alpha, u_gauss=u_gauss, T_kms=T_kms)
        bh = bulk_heating_xi_limit(rC, tau0, shape, alpha=alpha, u_gauss=u_gauss, T_kms=T_kms, n_q=64)
        ca = cold_atoms_xi_limit(rC, tau0, shape, alpha=alpha, u_gauss=u_gauss, T_kms=T_kms)
        mc = macro_graphene_xi_limit(rC, tau0, shape, u_gauss=u_gauss, gamma_thresh=1.0, n_u=64)
        mc90 = macro_graphene_xi_limit(rC, tau0, shape, u_gauss=u_gauss, gamma_thresh=math.log(10.0), n_u=64)
        # Rigorous conservative upper envelope (excludes model-subtracted lts & profile-rescaled xp):
        uenv = min(xc, mj, gs, lt, lr, cv, vv, bh, ca)
        for k, v in [("xenonnt_cons", xc), ("xenonnt_prof", xp), ("majorana", mj), ("gransasso", gs),
                     ("lpf_trans", lt), ("lpf_trans_sub", lts), ("lpf_rot", lr), ("cantilever", cv),
                     ("vinante2020", vv), ("bulk_heating", bh), ("cold_atoms", ca),
                     ("macro", mc), ("macro_90", mc90), ("upper_env", uenv), ("window_open", bool(uenv > mc))]:
            res[k].append(v)
    return res


def compute_general_tau0_sweep(rC_fixed, shape="exp", alpha=1.0):
    tau0s = np.logspace(-21, 5, 53)
    res = {k: [] for k in [
        "tau0", "xenonnt_cons", "xenonnt_prof", "majorana", "lpf_trans", "lpf_rot",
        "cantilever", "vinante2020", "bulk_heating", "bulk_heating_a0", "cold_atoms", "macro", "upper_env", "ratio_upper_over_macro"
    ]}
    for tau0 in tau0s:
        xc = xray_xenonnt_xi_limit(rC_fixed, tau0, shape, alpha=alpha, mode="conservative_3_30", n_E=32, n_u=36, n_mu=18)
        xp = xray_xenonnt_xi_limit(rC_fixed, tau0, shape, alpha=alpha, mode="profile_rescaled", n_E=32, n_u=36, n_mu=18)
        mj = xray_majorana_xi_limit(rC_fixed, tau0, shape, alpha=alpha, n_E=24, n_u=32, n_mu=16)
        lt = lpf_trans_xi_limit(rC_fixed, tau0, shape, alpha=alpha, use_multifreq=True)
        lr = lpf_rot_xi_limit(rC_fixed, tau0, shape, alpha=alpha)
        cv = cantilever_xi_limit(rC_fixed, tau0, shape, alpha=alpha, n_gl=48)
        vv = vinante2020_damping_xi_limit(rC_fixed, tau0, shape, alpha=alpha)
        bh = bulk_heating_xi_limit(rC_fixed, tau0, shape, alpha=alpha, n_q=64)
        bh0 = bulk_heating_xi_limit(rC_fixed, tau0, shape, alpha=0.0, n_q=64)
        ca = cold_atoms_xi_limit(rC_fixed, tau0, shape, alpha=alpha)
        mc = macro_graphene_xi_limit(rC_fixed, tau0, shape, gamma_thresh=1.0, n_u=64)
        uenv = min(xc, mj, lt, lr, cv, vv, bh, ca)
        for k, v in [("tau0", float(tau0)), ("xenonnt_cons", xc), ("xenonnt_prof", xp), ("majorana", mj),
                     ("lpf_trans", lt), ("lpf_rot", lr), ("cantilever", cv), ("vinante2020", vv),
                     ("bulk_heating", bh), ("bulk_heating_a0", bh0), ("cold_atoms", ca), ("macro", mc),
                     ("upper_env", uenv), ("ratio_upper_over_macro", uenv / mc)]:
            res[k].append(v)
    return res


def compute_xiR_xiI_bounds(rC, tau0, shape="exp"):
    """Independent upper limits on xi_R = xi and xi_I = xi*sqrt(|alpha|) (with Bochner cone xi_I <= xi_R)."""
    # At alpha=0, X-rays/LPF/cantilever/heating bound xi_R directly.
    # For D^I alone (alpha > 0 damping), Vinante 2020 bounds xi_I = xi*sqrt(alpha) directly!
    xi_I_damp = vinante2020_damping_xi_limit(rC, tau0, shape, alpha=1.0)
    xi_I_antidamp = vinante2020_damping_xi_limit(rC, tau0, shape, alpha=-1.0)
    # Bounds on xi_R at alpha = 0, +1, -1:
    xi_R_0 = {
        "xenonnt_cons": xray_xenonnt_xi_limit(rC, tau0, shape, alpha=0.0, mode="conservative_3_30"),
        "xenonnt_prof": xray_xenonnt_xi_limit(rC, tau0, shape, alpha=0.0, mode="profile_rescaled"),
        "majorana": xray_majorana_xi_limit(rC, tau0, shape, alpha=0.0),
        "lpf_trans": lpf_trans_xi_limit(rC, tau0, shape, alpha=0.0),
        "lpf_rot": lpf_rot_xi_limit(rC, tau0, shape, alpha=0.0),
        "cantilever": cantilever_xi_limit(rC, tau0, shape, alpha=0.0),
        "bulk_heating": bulk_heating_xi_limit(rC, tau0, shape, alpha=0.0),
        "cold_atoms": cold_atoms_xi_limit(rC, tau0, shape, alpha=0.0),
    }
    xi_R_p1 = {
        "xenonnt_cons": xray_xenonnt_xi_limit(rC, tau0, shape, alpha=1.0, mode="conservative_3_30"),
        "bulk_heating": bulk_heating_xi_limit(rC, tau0, shape, alpha=1.0),
    }
    xi_R_m1 = {
        "xenonnt_cons": xray_xenonnt_xi_limit(rC, tau0, shape, alpha=-1.0, mode="conservative_3_30"),
        "bulk_heating": bulk_heating_xi_limit(rC, tau0, shape, alpha=-1.0),
    }
    mc = macro_graphene_xi_limit(rC, tau0, shape, gamma_thresh=1.0)
    return {
        "rC": rC, "tau0": tau0, "shape": shape,
        "xi_I_max_damping": xi_I_damp, "xi_I_max_antidamping": xi_I_antidamp,
        "xi_R_alpha0": xi_R_0, "xi_R_alpha_p1": xi_R_p1, "xi_R_alpha_m1": xi_R_m1,
        "macro_xi_R": mc,
    }


def make_plots(sweep_exp, sweep_gauss, sweep_lor, sweep_kms1K, sweep_exp_a0, sweep_exp_am1,
               tau_sweeps, xiRI_data):
    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.25})

    # Fig 1: Causal tau_0 = r_C / c (Exponential, alpha = +1)
    fig, ax = plt.subplots(figsize=(8.0, 5.6))
    rC = np.array(sweep_exp["rC"])
    ax.loglog(rC, sweep_exp["xenonnt_cons"], "-", lw=2.0, color="#7b2cbf", label="XENONnT SR0 (cons. 3–30 keV)")
    ax.loglog(rC, sweep_exp["xenonnt_prof"], "--", lw=1.2, color="#7b2cbf", alpha=0.7, label="XENONnT SR0 (profile-rescaled)")
    ax.loglog(rC, sweep_exp["majorana"], "-", lw=1.4, color="#3a86ff", label="Majorana Demonstrator")
    ax.loglog(rC, sweep_exp["bulk_heating"], "-", lw=1.6, color="#2a9d8f", label="Cu bulk heating (10 pW/kg)")
    ax.loglog(rC, sweep_exp["cantilever"], "-", lw=1.6, color="#e9c46a", label="Multilayer cantilever")
    ax.loglog(rC, sweep_exp["lpf_trans"], "-", lw=1.6, color="#f4a261", label="LPF translational (Feb 2017)")
    ax.loglog(rC, sweep_exp["lpf_rot"], "-", lw=1.8, color="#e76f51", label="LPF rotational (2025)")
    ax.loglog(rC, sweep_exp["vinante2020"], "-", lw=2.0, color="#d62828", label=r"Vinante 2020 damping ($\alpha=+1$)")
    ax.loglog(rC, sweep_exp["cold_atoms"], ":", lw=1.3, color="#6c757d", label=r"Cold atoms ($^{87}$Rb)")
    ax.loglog(rC, sweep_exp["macro"], "-", lw=2.0, color="#111111", label=r"Macro disk (10 $\mu$m, 10 ms)")
    uenv = np.array(sweep_exp["upper_env"])
    mac = np.array(sweep_exp["macro"])
    ax.fill_between(rC, uenv, 1e-12, color="#adb5bd", alpha=0.25)
    ax.fill_between(rC, 1e-29, mac, color="#343a40", alpha=0.18)
    ax.axhline(1e-21, color="#495057", ls="-.", lw=1.0, label=r"GW150914 peak strain ($\sim 10^{-21}$)")
    ax.set_xlim(1e-10, 1e-1)
    ax.set_ylim(1e-27, 1e-15)
    ax.set_xlabel(r"Spatial correlation length $r_C$ [m]  ($\tau_0 = r_C / c$)")
    ax.set_ylabel(r"Metric fluctuation strength $\xi$")
    ax.set_title(r"Non-Markovian CGF bounds at $\tau_0 = r_C/c$ (Exponential, $\alpha=+1$)")
    ax.legend(fontsize=7.5, loc="upper right", ncol=2, framealpha=0.9)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig1_tau0_rc_over_c.png"), dpi=160)
    plt.close(fig)

    # Fig 2: Sensitivity to temporal spectral shape at tau_0 = r_C / c
    fig, ax = plt.subplots(figsize=(8.0, 5.4))
    for sw, lbl, col, ls in [
        (sweep_exp, r"Exponential, $\alpha=+1$ (upper env.)", "#d62828", "-"),
        (sweep_exp_a0, r"Exponential, $\alpha=0$ ($D^I=0$)", "#e76f51", "--"),
        (sweep_exp_am1, r"Exponential, $\alpha=-1$ (anti-damping)", "#f4a261", ":"),
        (sweep_gauss, r"Gaussian ($u=1$), $\alpha=+1$", "#1d3557", "-"),
        (sweep_lor, r"Squared-Lorentzian, $\alpha=+1$", "#2a9d8f", "-"),
        (sweep_kms1K, r"Exponential KMS, $T=1$ K", "#7b2cbf", "-."),
    ]:
        ax.loglog(sw["rC"], sw["upper_env"], ls=ls, lw=1.8, color=col, label=lbl)
    ax.loglog(sweep_exp["rC"], sweep_exp["macro"], "-", lw=2.0, color="#111111", label="Macro (Exp.)")
    ax.loglog(sweep_gauss["rC"], sweep_gauss["macro"], "--", lw=1.2, color="#1d3557", alpha=0.6, label="Macro (Gauss.)")
    ax.set_xlim(1e-10, 1e-1)
    ax.set_ylim(1e-27, 1e-16)
    ax.set_xlabel(r"$r_C$ [m]  ($\tau_0 = r_C / c$)")
    ax.set_ylabel(r"Joint upper / lower bound on $\xi$")
    ax.set_title(r"Spectral-shape sensitivity of allowed $(\xi, r_C)$ window at $\tau_0 = r_C/c$")
    ax.legend(fontsize=8, loc="lower left", framealpha=0.9)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig2_spectral_shapes.png"), dpi=160)
    plt.close(fig)

    # Fig 3: General correlation time tau_0 at fixed r_C = 1e-7 m and 1e-5 m
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.8), sharey=True)
    for ax, rC_lbl in zip(axes, ["1e-07", "1e-05"]):
        sw = tau_sweeps[rC_lbl]
        t0 = np.array(sw["tau0"])
        ax.loglog(t0, sw["xenonnt_cons"], "-", lw=1.8, color="#7b2cbf", label="XENONnT (cons.)")
        ax.loglog(t0, sw["bulk_heating"], "-", lw=1.6, color="#2a9d8f", label=r"Cu heating ($\alpha=+1$)")
        ax.loglog(t0, sw["bulk_heating_a0"], "--", lw=1.0, color="#2a9d8f", alpha=0.6, label=r"Cu heating ($\alpha=0$)")
        ax.loglog(t0, sw["cantilever"], "-", lw=1.6, color="#e9c46a", label="Cantilever")
        ax.loglog(t0, sw["lpf_rot"], "-", lw=1.7, color="#e76f51", label="LPF rot.")
        ax.loglog(t0, sw["vinante2020"], "-", lw=1.8, color="#d62828", label="Vinante 2020")
        ax.loglog(t0, sw["cold_atoms"], ":", lw=1.4, color="#6c757d", label="Cold atoms")
        ax.loglog(t0, sw["macro"], "-", lw=2.0, color="#111111", label="Macro")
        ax.axvline(float(rC_lbl) / C, color="#495057", ls="--", lw=1.0, label=r"$\tau_0 = r_C/c$")
        ax.set_xlim(1e-21, 1e5)
        ax.set_ylim(1e-28, 1e-13)
        ax.set_xlabel(r"Correlation time $\tau_0$ [s]")
        ax.set_title(rf"$r_C = {rC_lbl}$ m (Exponential, $\alpha=+1$)")
    axes[0].set_ylabel(r"Metric fluctuation strength $\xi$")
    axes[1].legend(fontsize=7.5, loc="upper right", ncol=2, framealpha=0.9)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig3_general_tau0.png"), dpi=160)
    plt.close(fig)

    # Fig 4: Allowed (xi_R, xi_I) plane at rC=1e-5 m, tau0=rC/c (showing Bochner cone!)
    fig, ax = plt.subplots(figsize=(6.4, 5.2))
    d = xiRI_data["1e-05"]
    x_grid = np.logspace(-27, -19, 300)
    ax.loglog(x_grid, x_grid, "k--", lw=1.5, label=r"Bochner limit $\xi_I = \xi_R$ ($|\alpha|=1$)")
    ax.fill_between(x_grid, x_grid, 1e-18, color="#d62828", alpha=0.12, label="Bochner-forbidden")
    xiR_best = min(d["xi_R_alpha0"]["xenonnt_cons"], d["xi_R_alpha0"]["lpf_rot"], d["xi_R_alpha0"]["cantilever"], d["xi_R_alpha0"]["bulk_heating"])
    ax.axvline(xiR_best, color="#7b2cbf", lw=2.0, label=rf"LPF rot. upper $\xi_R$ ({xiR_best:.2e})")
    ax.axhline(d["xi_I_max_damping"], color="#d62828", lw=2.0, label=rf"Vinante 2020 $\xi_I$ ({d['xi_I_max_damping']:.2e})")
    ax.axvline(d["macro_xi_R"], color="#111111", lw=2.0, label=rf"Macro $\xi_R$ ({d['macro_xi_R']:.2e})")
    x_allow = np.logspace(math.log10(d["macro_xi_R"]), math.log10(xiR_best), 100)
    ax.fill_between(x_allow, 1e-28, np.minimum(x_allow, d["xi_I_max_damping"]), color="#2a9d8f", alpha=0.22, label="Allowed region")
    ax.set_xlim(1e-27, 1e-19)
    ax.set_ylim(1e-27, 1e-19)
    ax.set_xlabel(r"Diffusive amplitude $\xi_R = \xi$")
    ax.set_ylabel(r"Dissipative amplitude $\xi_I = \xi\sqrt{|\alpha|}$")
    ax.set_title(r"$(\xi_R, \xi_I)$ plane at $r_C = 10^{-5}$ m, $\tau_0 = r_C/c$ (Exp., $\alpha \geq 0$)")
    ax.legend(fontsize=7.5, loc="lower right", framealpha=0.92)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig4_xiR_xiI_plane.png"), dpi=160)
    plt.close(fig)


def main():
    t_start = time.time()
    print("[1/5] Running theoretical self-checks...")
    theo = run_theoretical_self_checks()
    print(f"  O_2 corrected err={theo['master_eq_corrected_O2_max_err']:.2e}, paper err={theo['master_eq_paper_O2_max_err']:.2e}")
    print(f"  HPZ finite-freq err={theo['hpz_finite_freq_max_err']:.2e}, gamma_I={theo['hpz_gamma_I_positive']:.5f}")
    print(f"  Dressed emission rel_errs: " + ", ".join(f"{k}:{v['rel_err']:.2e}" for k, v in theo["dressed_emission_ratios"].items()))
    print(f"  Bochner min(S_h): " + ", ".join(f"{k}:{v.get('min_alpha_p1', v.get('min_S')):.2e}" for k, v in theo["bochner_positivity"].items()))

    print("[2/5] Running limiting-case checks (tau_0 -> 0 & Vinante 2020)...")
    lims = run_limiting_case_checks()
    print(f"  XENONnT tau0->0: {lims['xenonnt_tau0_to_0_lam_over_rC2']:.4e} (pub: 3.7e-3)")
    print(f"  Majorana tau0->0: {lims['majorana_tau0_to_0_lam_over_rC2']:.4e} (pub: 0.494)")
    print(f"  Gran Sasso tau0->0: {lims['gransasso_tau0_to_0_lam_over_rC2']:.4e} (pub: ~52)")
    print(f"  LPF 2411.17588 tau0->0: {lims['lpf_2411_17588_tau0_to_0_lam_1e7']:.4e} (pub: 8.3e-11)")
    print(f"  LPF rot alpha/L^2 at rC=1e-5: {lims['lpf_alpha_over_L2_rC_1e5']:.5f} (theory: 0.16667)")
    print(f"  Cantilever tau0->0 at rC=1e-7: {lims['cantilever_tau0_to_0_lam_1e7']:.3e}, 1e-5: {lims['cantilever_tau0_to_0_lam_1e5']:.3e}")
    print(f"  Bulk heating tau0->0 at rC=1e-7: {lims['bulk_heating_tau0_to_0_lam_1e7']:.3e} (pub: 3.1e-11)")
    print(f"  Vinante 2020 rC=1e-5: PRR={lims['vinante2020_cross_check']['1e-05']['prr2020_exact']:.3e}, Bochner={lims['vinante2020_cross_check']['1e-05']['bochner_exp_a1']:.3e}")

    print("[3/5] Running quadrature convergence tables...")
    conv = run_convergence_tables()

    print("[4/5] Running causal (tau_0 = r_C/c) sweeps across spectral families...")
    sweep_exp = compute_causal_sweep("exp", alpha=1.0, n_pts=37)
    sweep_exp_a0 = compute_causal_sweep("exp", alpha=0.0, n_pts=37)
    sweep_exp_am1 = compute_causal_sweep("exp", alpha=-1.0, n_pts=37)
    sweep_gauss = compute_causal_sweep("gauss", alpha=1.0, u_gauss=1.0, n_pts=37)
    sweep_gauss_u0 = compute_causal_sweep("gauss", alpha=0.0, u_gauss=0.0, n_pts=37)
    sweep_lor = compute_causal_sweep("lorentz", alpha=1.0, n_pts=37)
    sweep_kms1K = compute_causal_sweep("exp", T_kms=1.0, n_pts=37)
    sweep_kms2p7 = compute_causal_sweep("exp", T_kms=2.725, n_pts=37)
    sweep_kms1mK = compute_causal_sweep("exp", T_kms=1.0e-3, n_pts=37)

    print("[5/5] Running general tau_0 and (xi_R, xi_I) sweeps & plotting...")
    tau_sweeps = {
        "1e-09": compute_general_tau0_sweep(1e-9, "exp", alpha=1.0),
        "1e-07": compute_general_tau0_sweep(1e-7, "exp", alpha=1.0),
        "1e-05": compute_general_tau0_sweep(1e-5, "exp", alpha=1.0),
        "1e-03": compute_general_tau0_sweep(1e-3, "exp", alpha=1.0),
    }
    tau_sweeps_gauss = {
        "1e-07": compute_general_tau0_sweep(1e-7, "gauss", alpha=1.0),
        "1e-05": compute_general_tau0_sweep(1e-5, "gauss", alpha=1.0),
    }
    xiRI_data = {
        "1e-07": compute_xiR_xiI_bounds(1e-7, 1e-7 / C, "exp"),
        "1e-05": compute_xiR_xiI_bounds(1e-5, 1e-5 / C, "exp"),
        "1e-03": compute_xiR_xiI_bounds(1e-3, 1e-3 / C, "exp"),
        "1e-07_tau1e-11": compute_xiR_xiI_bounds(1e-7, 1e-11, "exp"),
    }

    # Also test unequal spatial scales r_C^I >= r_C^R (Bochner requirement!)
    unequal_rC = []
    rCR = 1.0e-7
    t0_u = rCR / C
    for rCI in [1e-7, 1e-6, 1e-5, 1e-4, 1e-3]:
        xi_v = vinante2020_damping_xi_limit(rCI, t0_u, "exp", alpha=1.0)
        xi_x = xray_xenonnt_xi_limit(rCR, t0_u, "exp", alpha=1.0, mode="conservative_3_30")
        unequal_rC.append({"rC_R": rCR, "rC_I": rCI, "tau0": t0_u, "vinante_xi_I": xi_v, "xenonnt_xi_R": xi_x})

    # Pre-note: save raw json before plotting just in case, and speed up slightly by caching n_E=24 in sweeps
    def summarize_window(sw, name):
        rC = np.array(sw["rC"])
        uenv = np.array(sw["upper_env"])
        mac = np.array(sw["macro"])
        open_mask = uenv > mac
        idx_open = np.where(open_mask)[0]
        if len(idx_open) == 0:
            return {"family": name, "open": False, "max_ratio": float(np.max(uenv / mac))}
        ratios = uenv / mac
        ibest = int(np.argmax(ratios))
        return {
            "family": name, "open": True,
            "rC_min_open": float(rC[idx_open[0]]),
            "rC_max_open": float(rC[idx_open[-1]]),
            "best_rC": float(rC[ibest]),
            "best_xi_upper": float(uenv[ibest]),
            "best_xi_macro": float(mac[ibest]),
            "max_ratio_upper_over_macro": float(ratios[ibest]),
        }

    windows = [
        summarize_window(sweep_exp, "exp_alpha_p1"),
        summarize_window(sweep_exp_a0, "exp_alpha_0"),
        summarize_window(sweep_exp_am1, "exp_alpha_m1"),
        summarize_window(sweep_gauss, "gauss_u1_alpha_p1"),
        summarize_window(sweep_gauss_u0, "gauss_u0_alpha_0"),
        summarize_window(sweep_lor, "lorentz_sq_alpha_p1"),
        summarize_window(sweep_kms1K, "exp_kms_1K"),
        summarize_window(sweep_kms2p7, "exp_kms_2.725K"),
        summarize_window(sweep_kms1mK, "exp_kms_1mK"),
    ]

    make_plots(sweep_exp, sweep_gauss, sweep_lor, sweep_kms1K, sweep_exp_a0, sweep_exp_am1, tau_sweeps, xiRI_data)

    output = {
        "runtime_s": time.time() - t_start,
        "theoretical_self_checks": theo,
        "limiting_case_checks": lims,
        "convergence_tables": conv,
        "causal_windows_summary": windows,
        "causal_sweeps": {
            "exp_alpha_p1": sweep_exp,
            "exp_alpha_0": sweep_exp_a0,
            "exp_alpha_m1": sweep_exp_am1,
            "gauss_u1_alpha_p1": sweep_gauss,
            "gauss_u0_alpha_0": sweep_gauss_u0,
            "lorentz_sq_alpha_p1": sweep_lor,
            "exp_kms_1K": sweep_kms1K,
            "exp_kms_2.725K": sweep_kms2p7,
            "exp_kms_1mK": sweep_kms1mK,
        },
        "general_tau0_sweeps_exp": tau_sweeps,
        "general_tau0_sweeps_gauss": tau_sweeps_gauss,
        "xiR_xiI_bounds": xiRI_data,
        "unequal_rC_test": unequal_rC,
    }
    out_path = os.path.join(HERE, "results.json")
    with open(out_path, "w") as f:
        json.dump(output, f, indent=2)
    print(f"Done in {output['runtime_s']:.2f} s. Wrote {out_path}")
    print("\n=== Causal window summary (tau_0 = r_C / c) ===")
    for w in windows:
        if w["open"]:
            print(f"  {w['family']:20s}: rC in [{w['rC_min_open']:.2e}, {w['rC_max_open']:.2e}] m, "
                  f"widest at rC={w['best_rC']:.2e} m: xi in [{w['best_xi_macro']:.2e}, {w['best_xi_upper']:.2e}] "
                  f"(factor {w['max_ratio_upper_over_macro']:.1f})")
        else:
            print(f"  {w['family']:20s}: CLOSED (max ratio = {w['max_ratio']:.3f})")


if __name__ == "__main__":
    main()
