#!/usr/bin/env python3
"""
Generalized 1D and 2D Fermi + E_par + direct bulk heating + Coulomb thermalization
+ escape Fokker-Planck solver for source electron energy partition in impulsive
solar flares (PC-007892).

Normalizations:
  Energy W, temperature T : m_i * C_A0^2  (so beta_e = 2 * T_e0 for beta_e = 8 pi n_e T_e0 / B_0^2)
  Time t                  : tau_esc (convective / inactive-island trapping escape time)
  Dimensionless Fermi rate: Lambda = alpha_F * tau_esc = g(b_g) * tau_esc / tau_r,
                            where g(b_g) = 1 / (1 + 2 b_g^2), b_g = B_g / B_x.
"""
from __future__ import annotations

import numpy as np
from scipy import sparse, special, optimize, integrate
from scipy.sparse.linalg import spsolve


# ---------------------------------------------------------------------------
# Physical / geometric factors
# ---------------------------------------------------------------------------

def g_fermi(bg: float) -> float:
    """Guide-field curvature suppression factor g = (1 + 2 (B_g/B_x)^2)^{-1} (Arnold+21 Eq. 1)."""
    return 1.0 / (1.0 + 2.0 * bg * bg)


def maxwellian_F(W: np.ndarray, T: float) -> np.ndarray:
    """Normalized 3D isotropic Maxwellian differential energy density dN/dW."""
    x = np.asarray(W, dtype=float) / T
    # (2 / sqrt(pi)) * sqrt(x) * exp(-x) / T
    out = np.zeros_like(x)
    m = x >= 0
    out[m] = (2.0 / np.sqrt(np.pi)) * np.sqrt(x[m]) * np.exp(-np.minimum(x[m], 700.0)) / T
    return out


def kappa_F(W: np.ndarray, N_k: float, T_kM: float, kappa: float) -> np.ndarray:
    """
    Normalized 3D nonrelativistic kappa differential energy density dN/dW
    (Arnold+21 Eq. 4), parameterized by core temperature T_kM = (1/2) m_e theta^2.
    Moment temperature is T_kappa = T_kM * kappa / (kappa - 1.5), <W_k> = 1.5 * T_kappa.
    """
    x = np.asarray(W, dtype=float) / (kappa * T_kM)
    log_c = (
        np.log(max(N_k, 1e-300))
        + np.log(2.0 / np.sqrt(np.pi))
        - 1.5 * np.log(kappa * T_kM)
        + special.gammaln(kappa + 1.0)
        - special.gammaln(kappa - 0.5)
    )
    out = np.zeros_like(x)
    m = W > 0
    log_f = log_c + 0.5 * np.log(W[m]) - (kappa + 1.0) * np.log1p(x[m])
    out[m] = np.exp(np.clip(log_f, -700.0, 700.0))
    return out


def chandrasekhar_psi(x: np.ndarray) -> np.ndarray:
    """
    psi(x) = x * G(x) = 0.5 * [erf(sqrt(x)) - (2/sqrt(pi)) * sqrt(x) * exp(-x)]
           = 0.5 * gammainc(1.5, x).
    Limits: psi(x -> inf) = 0.5, psi(x -> 0) ~ (2 / (3 sqrt(pi))) * x^{3/2}.
    """
    x = np.maximum(np.asarray(x, dtype=float), 0.0)
    return 0.5 * special.gammainc(1.5, x)


# ---------------------------------------------------------------------------
# Exact analytical solutions (nu_c = 0, constant escape tau_esc = 1)
# ---------------------------------------------------------------------------

def exact_pure_fermi_F(W: np.ndarray, T_inj: float, Lambda: float) -> np.ndarray:
    """
    Exact steady-state solution of d/dW[(Lambda * W) F] + F = F_M(W; T_inj):
      F(W) = (1 / (Lambda * T_inj)) * (2 / sqrt(pi)) * x^{-p} * gamma(p + 1/2, x)
    with p = 1 + 1/Lambda, x = W / T_inj.
    Evaluated stably in log-space using scipy.special.gammainc.
    """
    W = np.asarray(W, dtype=float)
    if Lambda <= 0.0:
        return maxwellian_F(W, T_inj)
    p = 1.0 + 1.0 / Lambda
    a = p + 0.5
    x = W / T_inj
    out = np.zeros_like(x)
    m = x > 0
    xm = x[m]
    # gammainc(a, x) = gamma(a, x) / Gamma(a). For very small x/a, use asymptotic series:
    # gamma(a, x) ~ x^a * exp(-x) / a * (1 + x/(a+1) + ...)
    # Here we compute log(gammainc) carefully:
    P = special.gammainc(a, xm)
    log_F = np.empty_like(xm)
    good = P > 1e-280
    log_pref = np.log(2.0 / np.sqrt(np.pi)) - np.log(Lambda * T_inj)
    if np.any(good):
        log_F[good] = log_pref + special.gammaln(a) - p * np.log(xm[good]) + np.log(P[good])
    if np.any(~good):
        xs = xm[~good]
        # series for gamma(a, x) / x^a = e^{-x} sum_{k>=0} x^k / prod_{j=0}^k (a+j)
        s = np.ones_like(xs)
        term = np.ones_like(xs)
        for k in range(1, 25):
            term = term * xs / (a + k)
            s += term
        log_gamma_over_xa = -xs - np.log(a) + np.log(s)
        # x^{-p} * gamma(a, x) = x^{0.5} * (gamma(a, x) / x^a)
        log_F[~good] = log_pref + 0.5 * np.log(xs) + log_gamma_over_xa
    out[m] = np.exp(np.clip(log_F, -700.0, 700.0))
    return out


def exact_fermi_epar_F(W: np.ndarray, T_inj: float, Lambda: float, W_par: float,
                       n_quad: int = 128) -> np.ndarray:
    """
    Exact steady-state solution of d/dW[(Lambda * W + W_par) F] + F = F_M(W; T_inj)
    for Lambda >= 0, W_par >= 0:
      F(W) = (1 / Lambda) * (W + W_s)^{-(1 + 1/Lambda)} * int_0^W (W' + W_s)^{1/Lambda} F_M(W') dW'
    with W_s = W_par / Lambda. As Lambda -> 0, smoothly becomes pure_epar_F.
    """
    W = np.asarray(W, dtype=float)
    if Lambda <= 1e-6 and W_par > 0.0:
        return exact_pure_epar_F(W, T_inj, W_par)
    if W_par <= 0.0:
        return exact_pure_fermi_F(W, T_inj, Lambda)
    Ws = W_par / Lambda
    invL = 1.0 / Lambda
    # Gauss-Legendre on [0, 1] with substitution W' = W * t^2 to resolve sqrt(W') at 0
    nodes, weights = np.polynomial.legendre.leggauss(n_quad)
    u = 0.5 * (nodes + 1.0)
    wu = 0.5 * weights
    out = np.zeros_like(W)
    for i, w in enumerate(W):
        if w <= 0.0:
            continue
        wp = w * (u * u)
        jac = 2.0 * w * u
        fm = maxwellian_F(wp, T_inj)
        # exponentiate factor safely: ((wp + Ws) / (w + Ws))^{1/Lambda}
        log_kern = invL * (np.log(wp + Ws) - np.log(w + Ws))
        kern = np.exp(np.clip(log_kern, -700.0, 0.0))
        out[i] = np.sum(wu * jac * kern * fm) / (Lambda * (w + Ws))
    return out


def exact_pure_epar_F(W: np.ndarray, T_inj: float, W_par: float,
                      n_quad: int = 128) -> np.ndarray:
    """
    Exact steady-state solution of d/dW[W_par * F] + F = F_M(W; T_inj) for W_par > 0:
      F(W) = (1 / W_par) * int_0^W exp(-(W - W') / W_par) F_M(W') dW'.
    """
    W = np.asarray(W, dtype=float)
    if W_par <= 0.0:
        return maxwellian_F(W, T_inj)
    nodes, weights = np.polynomial.legendre.leggauss(n_quad)
    u = 0.5 * (nodes + 1.0)
    wu = 0.5 * weights
    out = np.zeros_like(W)
    for i, w in enumerate(W):
        if w <= 0.0:
            continue
        wp = w * (u * u)
        jac = 2.0 * w * u
        fm = maxwellian_F(wp, T_inj)
        kern = np.exp(-np.minimum((w - wp) / W_par, 700.0))
        out[i] = np.sum(wu * jac * kern * fm) / W_par
    return out


def exact_mean_energy(W0: float, dW_dir: float, W_par: float, Lambda: float) -> dict:
    """Exact steady-state mean energy and channel breakdown for Lambda < 1, nu_c = 0."""
    if Lambda >= 1.0:
        return {"W_mean": np.inf, "dW_tot": np.inf, "dW_dir": dW_dir,
                "dW_par": W_par, "dW_fermi": np.inf, "divergent": True}
    W_inj = W0 + dW_dir
    W_mean = (W_inj + W_par) / (1.0 - Lambda)
    dW_fermi = Lambda * W_mean
    dW_tot = W_mean - W0
    return {
        "W_mean": W_mean,
        "dW_tot": dW_tot,
        "dW_dir": dW_dir,
        "dW_par": W_par,
        "dW_fermi": dW_fermi,
        "fermi_share_of_gain": dW_fermi / dW_tot if dW_tot > 0 else 0.0,
        "direct_share_of_gain": dW_dir / dW_tot if dW_tot > 0 else 0.0,
        "epar_share_of_gain": W_par / dW_tot if dW_tot > 0 else 0.0,
        "divergent": False,
    }


def exact_gain_partition(f_E: float, f_n: float, Lambda: float, W0: float, dW_dir: float) -> float:
    """
    Exact energy-gain nonthermal partition f_nt_gain = (E_nt - N_nt * W0) / (E_tot - W0)
    for a self-similar pure-Fermi spectrum (Lambda < 1, W_par = Phi_par = nu_c = 0) with
    scale-invariant total-energy tail fraction f_E(Lambda) and tail number fraction f_n(Lambda):
      f_nt_gain(Lambda, rho) = [f_E + (f_E - (1 - Lambda) * f_n) * rho] / (1 + Lambda * rho),
    where rho = W0 / dW_dir = (3 * beta_e) / (4 * dW_dir).
    """
    if dW_dir <= 0.0:
        return (f_E - (1.0 - Lambda) * f_n) / Lambda if Lambda > 0.0 else 0.0
    rho = W0 / dW_dir
    return float((f_E + (f_E - (1.0 - Lambda) * f_n) * rho) / (1.0 + Lambda * rho))


def beta_e_firehose_crit(bg: float, tau_r_over_esc: float = 2.2,
                         dW_dir: float = 0.05, c_fh: float = 0.5) -> float:
    """
    Exact critical upstream beta_e where Lambda_cap = Lambda_geo under the firehose cap
    dW_cap(bg) = 0.5 * c_fh * (1 + bg^2):
      beta_e_crit(bg) = (4/3) * [dW_cap(bg) * (tau_r/tau_esc0 * (1 + 2 bg^2) - 1) - dW_dir].
    """
    dW_cap = 0.5 * c_fh * (1.0 + bg * bg)
    inv_lam_geo = tau_r_over_esc * (1.0 + 2.0 * bg * bg)
    return float((4.0 / 3.0) * (dW_cap * (inv_lam_geo - 1.0) - dW_dir))


def exact_aniso_fermi_F(W: np.ndarray, T_inj: float, Lambda: float,
                        n_mu: int = 128) -> np.ndarray:
    """
    Exact zero-scattering (nu_sc = 0) 2D guiding-center pure-Fermi spectrum
    averaged over isotropic injection mu_0 in [0, 1]:
      W_perp = W_0 (1 - mu_0^2) conserved, W_par = W_0 mu_0^2 exp(3 Lambda t).
    Integrating over t >= 0 with weight exp(-t) gives:
      F(W) = int_0^1 dmu_0 int_0^{W/(1-mu_0^2)} ...
    Specifically, for fixed (W_perp, W_par_0), t = (1/(3L)) ln(W_par / W_par_0) >= 0:
      F(W) = (1/(3 Lambda)) * int_0^1 (1/mu_0^2) * ...
    Derived cleanly via change of variable x = W_0 / W:
      Given W and mu_0, W_par = W - W_0(1-mu_0^2) >= W_0 mu_0^2 <=> W_0 <= W.
      With Jacobian |d(W_0, t)/d(W, W_0)| = 1 / (3 Lambda (W - W_0(1 - mu_0^2))):
      F(W) = (1/(3 Lambda)) int_0^1 dmu_0 int_0^W dW_0 F_M(W_0)
             * [W_0 mu_0^2]^{1/(3 Lambda)} * [W - W_0(1 - mu_0^2)]^{-(1 + 1/(3 Lambda))}.
    Note: at W >> T_inj, F(W) ~ W^{-(1 + 1/(3 Lambda))} (3x harder than 1D isotropic!).
    """
    W = np.asarray(W, dtype=float)
    if Lambda <= 0.0:
        return maxwellian_F(W, T_inj)
    alpha = 1.0 / (3.0 * Lambda)
    mu_n, mu_w = np.polynomial.legendre.leggauss(n_mu)
    mu0 = 0.5 * (mu_n + 1.0)
    wmu = 0.5 * mu_w
    t_n, t_w = np.polynomial.legendre.leggauss(n_mu)
    u = 0.5 * (t_n + 1.0)
    wu = 0.5 * t_w
    out = np.zeros_like(W)
    mu2 = mu0 * mu0  # (n_mu,)
    om_mu2 = 1.0 - mu2
    for i, w in enumerate(W):
        if w <= 0.0:
            continue
        # Integrate W0 in [0, min(w, 25*T_inj)] with substitution W0 = w_top * u^2
        w_top = min(w, 30.0 * T_inj)
        w0 = w_top * u * u  # (n_w,)
        jac = 2.0 * w_top * u * wu
        fm = maxwellian_F(w0, T_inj)
        # 2D broadcast: (n_w, n_mu)
        denom = w - w0[:, None] * om_mu2[None, :]
        num = w0[:, None] * mu2[None, :]
        log_k = alpha * (np.log(np.maximum(num, 1e-300)) - np.log(np.maximum(denom, 1e-300)))
        kern = np.exp(np.clip(log_k, -700.0, 0.0)) / np.maximum(denom, 1e-300)
        integrand = (jac * fm)[:, None] * kern * wmu[None, :]
        out[i] = np.sum(integrand) * alpha
    return out


# ---------------------------------------------------------------------------
# 1D Flux-Conservative Chang-Cooper Fokker-Planck Solver
# ---------------------------------------------------------------------------

def build_log_grid(N_E: int, W_min: float, W_max: float):
    """Cell-centered logarithmic energy grid with exact cell widths dW."""
    edges = np.geomspace(W_min, W_max, N_E + 1)
    dW = np.diff(edges)
    W = np.sqrt(edges[:-1] * edges[1:])
    return W, edges, dW


def chang_cooper_delta(w: np.ndarray) -> np.ndarray:
    """
    Chang-Cooper (1970) exponential weighting for flux
      J_{i+1/2} = B_{i+1/2} F_{i+1/2} - D_{i+1/2} (F_{i+1} - F_i) / dWc,
    with F_{i+1/2} = delta * F_i + (1 - delta) * F_{i+1} and w = B_{i+1/2} * dWc / D_{i+1/2}.
    Exact zero-flux condition F_{i+1}/F_i = exp(w) gives:
      delta(w) = 1 / (1 - exp(-w)) - 1 / w = 1 - (1 / w - 1 / (exp(w) - 1)) in (0, 1).
    Limits:
      w -> +inf => delta -> 1 (upwind F_i, positive drift)
      w -> -inf => delta -> 0 (upwind F_{i+1}, negative drift)
      w -> 0    => delta -> 0.5 + w/12 - w^3/720.
    Equivalently, using Bernoulli function Bern(z) = z / (exp(z) - 1):
      c_L = (D / dWc) * Bern(-w) > 0,  c_R = -(D / dWc) * Bern(w) < 0  (strict M-matrix!).
    """
    w = np.asarray(w, dtype=float)
    d = np.empty_like(w)
    small = np.abs(w) < 1e-4
    ws = w[small]
    d[small] = 0.5 + ws / 12.0 - (ws ** 3) / 720.0
    pos = (~small) & (w > 50.0)
    d[pos] = 1.0 - 1.0 / w[pos]
    neg = (~small) & (w < -50.0)
    d[neg] = -1.0 / w[neg]
    mid = (~small) & (~pos) & (~neg)
    wm = w[mid]
    d[mid] = 1.0 - (1.0 / wm - 1.0 / np.expm1(wm))
    return d


def _bernoulli(z: np.ndarray) -> np.ndarray:
    """Bernoulli function B(z) = z / (exp(z) - 1) > 0, overflow/cancellation-free."""
    z = np.asarray(z, dtype=float)
    out = np.empty_like(z)
    small = np.abs(z) < 1e-4
    zs = z[small]
    out[small] = 1.0 - 0.5 * zs + (zs * zs) / 12.0 - (zs ** 4) / 720.0
    big_pos = (~small) & (z > 500.0)
    out[big_pos] = 0.0
    big_neg = (~small) & (z < -500.0)
    out[big_neg] = -z[big_neg]
    mid = (~small) & (~big_pos) & (~big_neg)
    zm = z[mid]
    out[mid] = zm / np.expm1(zm)
    return out


def _build_1d_flux_matrix(W, edges, dW, alpha_F, W_par, nu_c, T_bg, tau_esc_arr):
    """
    Assemble sparse matrix M such that dF/dt = -M @ F + S_inj.
    Evolution equation:
      dF/dt + dJ/dW + F / tau_esc(W) = F_inj(W) / tau_inj,
    where total energy flux J = J_adv + J_c:
      J_adv = (alpha_F * W + W_par) * F
      J_c   = -D_c(W) * [dF/dW + (1/T_bg - 1/(2W)) * F]
            = B_c(W) * F - D_c(W) * dF/dW,
    with D_c(W) = 2 * nu_c * T_bg^{5/2} * W^{-1/2} * psi(W / T_bg),
         B_c(W) = -D_c(W) * (1/T_bg - 1/(2W)).
    Wait: combine advection into B_tot = (alpha_F * W + W_par) - D_c * (1/T_bg - 1/(2W))!
    Then J = B_tot * F - D_c * dF/dW.
    Check steady zero-flux equilibrium when alpha_F = W_par = 0:
      dF/dW = (B_c/D_c) F = (1/(2W) - 1/T_bg) F => F propto W^{1/2} exp(-W/T_bg)! EXACT!
    Wait: we use exact logarithmic-ratio consistency on the 1/(2W) term:
      (1/2) ln(W_{i+1}/W_i) / dW_c instead of 1/(2 W_face), so F_M is an EXACT discrete zero!
    """
    N = len(W)
    Wf = edges[1:-1]          # N-1 interior faces
    dWc = W[1:] - W[:-1]      # distance between cell centers

    # Advection speed at interior faces
    v_adv = alpha_F * Wf + W_par

    # Coulomb diffusion and equilibrium drift at interior faces
    if nu_c > 0.0:
        x_f = Wf / T_bg
        D_f = 2.0 * nu_c * (T_bg ** 2.5) * (Wf ** -0.5) * chandrasekhar_psi(x_f)
        # Exact discrete log-derivative of W^{1/2} exp(-W/T_bg):
        # ln(F_M(W_{i+1})/F_M(W_i)) / dWc = 0.5*ln(W_{i+1}/W_i)/dWc - 1/T_bg
        g_eq = 0.5 * np.log(W[1:] / W[:-1]) / dWc - 1.0 / T_bg
        B_f = v_adv + D_f * g_eq
        # Chang-Cooper exponent w = B_f * dWc / D_f
        # Safeguard tiny D_f (e.g., if v_adv >> D_f at huge W)
        ratio = np.zeros_like(B_f)
        ok = D_f > 1e-300
        ratio[ok] = np.clip(B_f[ok] * dWc[ok] / D_f[ok], -1e8, 1e8)
        # Scharfetter-Gummel / Chang-Cooper exact M-matrix coefficients (zero cancellation!)
        c_L = np.where(ok, (D_f / dWc) * _bernoulli(-ratio), np.maximum(B_f, 0.0))
        c_R = np.where(ok, -(D_f / dWc) * _bernoulli(ratio), np.minimum(B_f, 0.0))
    else:
        # Pure upwind for advection (zero diffusion, strictly positivity-preserving!)
        c_L = np.maximum(v_adv, 0.0)
        c_R = np.minimum(v_adv, 0.0)

    # Assemble M * F = (J_{i+1/2} - J_{i-1/2}) / dW_i + F_i / tau_esc_i
    # Zero-flux boundary at W_min (J_{-1/2} = 0) and zero-flux or outflow at W_max?
    # Note: strictly conservative particle balance uses J_{N-1/2} = 0, OR outflow for check.
    # For high W_max, F(W_max) is negligible anyway; we keep J_{N-1/2} = 0 and measure boundary pile-up!
    diag = np.empty(N, dtype=float)
    upper = np.zeros(N - 1, dtype=float)
    lower = np.zeros(N - 1, dtype=float)

    diag[:-1] = c_L / dW[:-1]
    diag[-1] = 0.0
    diag[1:] -= c_R / dW[1:]
    diag += 1.0 / tau_esc_arr

    upper[:] = c_R / dW[:-1]
    lower[:] = -c_L / dW[1:]

    M = sparse.diags([lower, diag, upper], [-1, 0, 1], format="csc")
    return M, c_L, c_R


def solve_1d_steady(
    N_E: int = 800,
    W_min: float = 1e-5,
    W_max: float = 200.0,
    T_e0: float = 0.0625,
    dT_dir: float = 0.0,
    Phi_par: float = 0.0,
    Lambda: float = 0.4,
    W_par: float = 0.0,
    nu_c: float = 0.0,
    T_bg: float | None = None,
    escape_mode: str = "constant",
    E_esc_ref: float = 1.0,
    self_consistent_Tbg: bool = False,
    inflow_bc: bool = False,
) -> dict:
    """
    Solve steady-state 1D Chang-Cooper Fokker-Planck equation (tau_esc0 = 1).

    Parameters:
      T_e0      : upstream electron temperature (= beta_e / 2)
      dT_dir    : direct bulk heating temperature jump at release (e.g., slow shock)
      Phi_par   : localized entry parallel potential drop (shifts F_inj by +Phi_par)
      Lambda    : alpha_F * tau_esc0 = g(b_g) * tau_esc0 / tau_r
      W_par     : distributed E_par energy gain rate * tau_esc0 (can be < 0 for trapping!)
      nu_c      : Coulomb thermal collision frequency * tau_esc0 at T_bg
      T_bg      : background electron temperature for collisions (defaults to T_e0 + dT_dir)
      escape_mode: 'constant' (tau_esc = 1) or 'free_streaming' (tau_esc = sqrt(E_esc_ref/W))
                   or 'capped_streaming' (1/tau_esc = 1 + sqrt(W/E_esc_ref))
    """
    W, edges, dW = build_log_grid(N_E, W_min, W_max)
    T_inj = T_e0 + dT_dir
    if T_bg is None:
        T_bg = T_inj

    # Injection spectrum (normalized strictly on the discrete grid so sum(S*dW) = 1)
    if Phi_par > 0.0:
        W_shift = W - Phi_par
        F_inj = np.where(W_shift > 0.0, maxwellian_F(np.maximum(W_shift, 0.0), T_inj), 0.0)
    else:
        F_inj = maxwellian_F(W, T_inj)
    norm_inj = np.sum(F_inj * dW)
    F_inj = F_inj / norm_inj
    W_inj_mean = float(np.sum(W * F_inj * dW))
    W0_mean = 1.5 * T_e0

    # Escape time profile
    if escape_mode == "constant":
        tau_esc = np.ones(N_E)
    elif escape_mode == "free_streaming":
        tau_esc = np.sqrt(E_esc_ref / W)
    elif escape_mode == "capped_streaming":
        tau_esc = 1.0 / (1.0 + np.sqrt(W / E_esc_ref))
    else:
        raise ValueError(f"Unknown escape_mode: {escape_mode}")

    # Optional exact analytical low-energy inflow J_{-1/2} = Lambda * W_min * F_M(W_min)/(1 + 1.5*Lambda)
    # for pure Fermi (nu_c = W_par = Phi_par = 0, constant escape), eliminating the W_min boundary layer.
    J_inflow = 0.0
    rhs = F_inj.copy()
    if inflow_bc and Lambda > 0.0 and nu_c == 0.0 and W_par == 0.0 and Phi_par == 0.0 and escape_mode == "constant":
        J_inflow = float(Lambda * edges[0] * maxwellian_F(np.array([edges[0]]), T_inj)[0] / (1.0 + 1.5 * Lambda))
        rhs[0] += J_inflow / dW[0]

    # Solve (with optional self-consistent T_bg = T_core loop, not typically needed at source)
    n_iter = 1
    for _ in range(15 if self_consistent_Tbg and nu_c > 0 else 1):
        M, c_L, c_R = _build_1d_flux_matrix(W, edges, dW, Lambda, W_par, nu_c, T_bg, tau_esc)
        F = spsolve(M, rhs)
        if not self_consistent_Tbg or nu_c <= 0:
            break
        # Update T_bg to thermal-bath energy balance: T_bg_new = (2/3) * <W>
        W_m = float(np.sum(W * F * dW))
        T_new = (2.0 / 3.0) * W_m
        if abs(T_new - T_bg) / T_bg < 1e-8:
            T_bg = T_new
            break
        T_bg = 0.5 * (T_bg + T_new)
        n_iter += 1

    # Diagnostics & exact discrete conservation audit
    N_tot = float(np.sum(F * dW))
    N_esc = float(np.sum((F / tau_esc) * dW))
    W_tot = float(np.sum(W * F * dW))
    W_esc = float(np.sum(W * (F / tau_esc) * dW))
    # Work done by each operator (exact discrete flux sums!)
    dWc = W[1:] - W[:-1]
    Wf = edges[1:-1]
    # Advective flux power: sum_faces J_adv * dWc = sum_faces (alpha_F Wf + W_par) * F_f * dWc
    J_tot = c_L * F[:-1] + c_R * F[1:]
    P_total_flux = float(np.sum(J_tot * dWc))
    if nu_c > 0.0:
        # Separate collision flux explicitly using the SAME Chang-Cooper face weights!
        x_f = Wf / T_bg
        D_f = 2.0 * nu_c * (T_bg ** 2.5) * (Wf ** -0.5) * chandrasekhar_psi(x_f)
        g_eq = 0.5 * np.log(W[1:] / W[:-1]) / dWc - 1.0 / T_bg
        v_adv = Lambda * Wf + W_par
        B_f = v_adv + D_f * g_eq
        ratio = np.clip(B_f * dWc / np.maximum(D_f, 1e-300), -1e8, 1e8)
        delta = chang_cooper_delta(ratio)
        F_f = delta * F[:-1] + (1.0 - delta) * F[1:]
        P_fermi = float(np.sum((Lambda * Wf) * F_f * dWc))
        P_epar = float(np.sum(W_par * F_f * dWc))
        J_coll = D_f * (F_f * g_eq - (F[1:] - F[:-1]) / dWc)
        P_coll = float(np.sum(J_coll * dWc))  # < 0 means energy transferred TO background bath
    else:
        F_f = np.where(Lambda * Wf + W_par >= 0.0, F[:-1], F[1:])
        P_fermi = float(np.sum((Lambda * Wf) * F_f * dWc))
        P_epar = float(np.sum(W_par * F_f * dWc))
        P_coll = 0.0

    # Discrete residual of PDE: M @ F - rhs
    pde_res = float(np.linalg.norm((M @ F - rhs) * dW, ord=1))
    # Energy conservation residual: W_inj_mean + W[0]*J_inflow + P_total_flux - W_esc
    energy_res = abs(W_inj_mean + W[0] * J_inflow + P_total_flux - W_esc) / max(W_esc, 1e-30)
    # Boundary mass pile-up in top bin
    top_bin_energy_frac = float((W[-1] * F[-1] * dW[-1]) / max(W_tot, 1e-30))

    return {
        "W": W,
        "edges": edges,
        "dW": dW,
        "F": F,
        "F_inj": F_inj,
        "N_tot": N_tot,
        "N_esc": N_esc,
        "particle_err": abs(N_esc - 1.0),
        "W_tot": W_tot,
        "W_esc": W_esc,
        "W0_mean": W0_mean,
        "W_inj_mean": W_inj_mean,
        "dW_dir": 1.5 * dT_dir,
        "Phi_par": Phi_par,
        "P_fermi": P_fermi,
        "P_epar": P_epar,
        "P_coll_to_bath": -P_coll,
        "P_total_flux": P_total_flux,
        "energy_err": energy_res,
        "pde_res_L1": pde_res,
        "top_bin_energy_frac": top_bin_energy_frac,
        "min_F": float(np.min(F)),
        "T_bg": T_bg,
        "n_iter": n_iter,
    }


def solve_1d_timedep(
    N_E: int = 600,
    W_min: float = 1e-5,
    W_max: float = 200.0,
    T_e0: float = 0.03125,
    t_end: float = 17.0,
    dt: float = 0.02,
    Lambda_func=None,
    dT_dir_func=None,
    W_par_func=None,
    nu_c_func=None,
    T_bg_func=None,
    tau_esc: float = np.inf,
    firehose_cap: float | None = None,
    bg_func=None,
    closed_box: bool = True,
    F_init: np.ndarray | None = None,
    save_times: list[float] | None = None,
) -> dict:
    """
    Time-dependent Backward-Euler 1D Chang-Cooper Fokker-Planck solver.
    Supports:
      - closed_box=True (Da+26 / Arnold+21 periodic domain, no particle loss, tau_esc=inf)
      - closed_box=False (open current sheet with injection F_M(T_e0 + dT_dir) and escape tau_esc)
      - time-varying guide field / Lambda(t), E_par(t), Coulomb thermalization nu_c(t)
      - optional firehose saturation cap: alpha_eff = Lambda(t) * max(0, 1 - 2*(W_mean - W0)/cap)
    """
    W, edges, dW = build_log_grid(N_E, W_min, W_max)
    n_steps = int(round(t_end / dt))
    dt_actual = t_end / n_steps

    if F_init is None:
        F = maxwellian_F(W, T_e0)
        F /= np.sum(F * dW)
    else:
        F = np.array(F_init, dtype=float)
        F /= np.sum(F * dW)

    W0 = float(np.sum(W * F * dW))
    cum_fermi = 0.0
    cum_epar = 0.0
    cum_coll_to_bath = 0.0
    history = []
    snapshots = {}
    save_set = set() if save_times is None else {int(round(ts / dt_actual)) for ts in save_times}
    I_mat = sparse.eye(N_E, format="csc")

    if 0 in save_set:
        snapshots[0.0] = F.copy()

    for k in range(1, n_steps + 1):
        t_mid = (k - 0.5) * dt_actual
        t_cur = k * dt_actual
        lam = float(Lambda_func(t_mid)) if Lambda_func else 0.0
        dT_dir = float(dT_dir_func(t_mid)) if dT_dir_func else 0.0
        wpar = float(W_par_func(t_mid)) if W_par_func else 0.0
        nuc = float(nu_c_func(t_mid)) if nu_c_func else 0.0
        Tbg = float(T_bg_func(t_mid)) if T_bg_func else (T_e0 + dT_dir)

        if firehose_cap is not None:
            W_cur = float(np.sum(W * F * dW))
            bg_val = float(bg_func(t_mid)) if bg_func else 0.0
            cap_val = firehose_cap * (1.0 + bg_val * bg_val)
            # Anisotropic parallel gain proxy
            lam *= max(0.0, 1.0 - 2.0 * max(0.0, W_cur - W0) / cap_val)

        if closed_box:
            tau_arr = np.full(N_E, 1e300)
            rhs = F
        else:
            tau_arr = np.full(N_E, tau_esc)
            Finj = maxwellian_F(W, T_e0 + dT_dir)
            Finj /= np.sum(Finj * dW)
            rhs = F + (dt_actual / tau_esc) * Finj

        M, c_L, c_R = _build_1d_flux_matrix(W, edges, dW, lam, wpar, nuc, Tbg, tau_arr)
        F_new = spsolve(I_mat + dt_actual * M, rhs)

        # Accumulate exact channel power over this step
        dWc = W[1:] - W[:-1]
        Wf = edges[1:-1]
        if nuc > 0.0:
            D_f = 2.0 * nuc * (Tbg ** 2.5) * (Wf ** -0.5) * chandrasekhar_psi(Wf / Tbg)
            g_eq = 0.5 * np.log(W[1:] / W[:-1]) / dWc - 1.0 / Tbg
            v_adv = lam * Wf + wpar
            B_f = v_adv + D_f * g_eq
            ratio = np.clip(B_f * dWc / np.maximum(D_f, 1e-300), -1e8, 1e8)
            delta = chang_cooper_delta(ratio)
            F_f = delta * F_new[:-1] + (1.0 - delta) * F_new[1:]
            J_coll = D_f * (F_f * g_eq - (F_new[1:] - F_new[:-1]) / dWc)
            p_c = float(np.sum(J_coll * dWc))
        else:
            F_f = np.where(lam * Wf + wpar >= 0.0, F_new[:-1], F_new[1:])
            p_c = 0.0
        cum_fermi += dt_actual * float(np.sum((lam * Wf) * F_f * dWc))
        cum_epar += dt_actual * float(np.sum(wpar * F_f * dWc))
        cum_coll_to_bath += -dt_actual * p_c
        F = F_new

        if k in save_set:
            snapshots[round(t_cur, 6)] = F.copy()
        if k % max(1, n_steps // 100) == 0 or k == n_steps:
            W_m = float(np.sum(W * F * dW))
            N_m = float(np.sum(F * dW))
            history.append({
                "t": t_cur, "N": N_m, "W_mean": W_m, "T_eff": (2.0 / 3.0) * W_m,
                "cum_fermi": cum_fermi, "cum_epar": cum_epar,
                "cum_coll_to_bath": cum_coll_to_bath,
            })

    W_end = float(np.sum(W * F * dW))
    N_end = float(np.sum(F * dW))
    e_err = abs((W0 + cum_fermi + cum_epar - cum_coll_to_bath) - W_end) / max(W_end, 1e-30) if closed_box else np.nan
    return {
        "W": W, "edges": edges, "dW": dW, "F": F,
        "N_end": N_end, "W0": W0, "W_end": W_end,
        "particle_err": abs(N_end - 1.0) if closed_box else np.nan,
        "energy_err": e_err,
        "cum_fermi": cum_fermi, "cum_epar": cum_epar,
        "cum_coll_to_bath": cum_coll_to_bath,
        "history": history, "snapshots": snapshots,
        "min_F": float(np.min(F)),
        "top_bin_energy_frac": float((W[-1] * F[-1] * dW[-1]) / max(W_end, 1e-30)),
    }


def solve_1d_self_thermalizing(
    W: np.ndarray,
    edges: np.ndarray,
    dW: np.ndarray,
    F_init: np.ndarray,
    t_end: float = 100.0,
    dt: float = 0.1,
    nu_c: float = 1.0,
    save_times: list[float] | None = None,
) -> dict:
    """
    Strictly energy-conserving isolated coronal-trap Coulomb self-thermalization.
    At every Backward-Euler step, solves for the unique effective bath temperature
    T_bg*(t) satisfying <W(t+dt)> == <W(0)> (zero net collisional energy exchange
    with an external reservoir), driving F(W, t) smoothly toward F_M(W; (2/3)<W>).
    """
    N_E = len(W)
    F = np.array(F_init, dtype=float)
    F /= np.sum(F * dW)
    W_target = float(np.sum(W * F * dW))
    T_eq = (2.0 / 3.0) * W_target
    I_mat = sparse.eye(N_E, format="csc")
    tau_inf = np.full(N_E, 1e300)

    n_steps = int(round(t_end / dt))
    dt_act = t_end / n_steps
    save_idx = {} if save_times is None else {int(round(ts / dt_act)): round(ts, 6) for ts in save_times}
    snapshots = {}
    Tbg_hist = {}
    if 0 in save_idx:
        snapshots[save_idx[0]] = F.copy()
        Tbg_hist[save_idx[0]] = float(2.0 * W[int(np.argmax(F))])

    def step_T(F_cur, Tbg):
        M, _, _ = _build_1d_flux_matrix(W, edges, dW, 0.0, 0.0, nu_c, Tbg, tau_inf)
        return spsolve(I_mat + dt_act * M, F_cur)

    T_prev = 0.8 * T_eq
    max_W_err = 0.0
    for k in range(1, n_steps + 1):
        def resid(Tbg):
            Fn = step_T(F, Tbg)
            return float(np.sum(W * Fn * dW)) - W_target

        # Fast tight bracket around previous step, falling back to wide bracket if needed
        lo, hi = T_prev * 0.995, T_prev * 1.025
        if resid(lo) * resid(hi) > 0.0:
            lo, hi = 0.1 * T_eq, 1.5 * T_eq
        T_star = float(optimize.brentq(resid, lo, hi, xtol=1e-12, rtol=1e-12))
        F = step_T(F, T_star)
        T_prev = T_star
        w_err = abs(float(np.sum(W * F * dW)) - W_target) / W_target
        if w_err > max_W_err:
            max_W_err = w_err
        if k in save_idx:
            snapshots[save_idx[k]] = F.copy()
            Tbg_hist[save_idx[k]] = T_star

    return {
        "W": W, "edges": edges, "dW": dW, "F": F,
        "W_target": W_target, "T_eq": T_eq,
        "max_energy_err": max_W_err,
        "particle_err": abs(float(np.sum(F * dW)) - 1.0),
        "min_F": float(np.min(F)),
        "snapshots": snapshots, "Tbg_star": Tbg_hist,
    }


# ---------------------------------------------------------------------------
# 2D Guiding-Center (W, mu) Pitch-Angle + Energy Fokker-Planck Solver
# ---------------------------------------------------------------------------

def solve_2d_steady(
    N_E: int = 160,
    N_mu: int = 32,
    W_min: float = 1e-4,
    W_max: float = 120.0,
    T_e0: float = 0.0625,
    dT_dir: float = 0.0,
    Lambda: float = 0.4,
    Lambda_bet: float = 0.0,
    nu_sc: float = 0.0,
    E_par: float = 0.0,
    v_th_over_cA: float = 1.0,
    escape_mode: str = "constant",
    E_esc_ref: float = 1.0,
) -> dict:
    """
    Steady-state 2D guiding-center Fokker-Planck equation for F(W, mu) = d^2N / (dW dmu):
      d/dW[W_dot F] + d/dmu[mu_dot F - (nu_sc/2)(1-mu^2) dF/dmu] + F/tau_esc(W, mu) = F_inj(W, mu)

    Coefficients (tau_esc0 = 1):
      W_dot  = [3 Lambda mu^2 + 1.5 Lambda_bet (1 - mu^2)] W  +  E_par * sqrt(2 W) * mu
      mu_dot = [1.5 Lambda - 0.75 Lambda_bet] mu (1 - mu^2)   +  E_par * (1 - mu^2) / sqrt(2 W)
    Notes:
      - Isotropic average of 3 Lambda mu^2 is Lambda (matches 1D exactly when nu_sc -> inf!).
      - Isotropic average of 1.5 Lambda_bet (1 - mu^2) is Lambda_bet.
      - Zero-scattering limit (nu_sc = 0, Lambda_bet = 0, E_par = 0) gives exact tail
        index p_aniso = 1 + 1/(3 Lambda) (3x harder than isotropic!).
      - escape_mode = 'constant' (tau_esc = 1) or 'parallel_loss' (1/tau_esc = 1 + |mu| sqrt(W/E_esc_ref)).
      - E_par normalized such that a thermal electron at W = 0.5 gains E_par in tau_esc0.
    """
    W, W_edges, dW = build_log_grid(N_E, W_min, W_max)
    mu_edges = np.linspace(-1.0, 1.0, N_mu + 1)
    mu = 0.5 * (mu_edges[:-1] + mu_edges[1:])
    dmu = mu_edges[1] - mu_edges[0]

    T_inj = T_e0 + dT_dir
    F_inj_W = maxwellian_F(W, T_inj)
    F_inj_W /= np.sum(F_inj_W * dW)
    # Isotropic injection: F_inj(W, mu) = 0.5 * F_inj_W(W)
    F_inj_2d = 0.5 * F_inj_W[:, None] * np.ones((1, N_mu))

    # Unknown ordering: idx(i, j) = i * N_mu + j (i in 0..N_E-1, j in 0..N_mu-1)
    n_tot = N_E * N_mu
    rows, cols, vals = [], [], []

    def add(r, c, v):
        rows.append(r)
        cols.append(c)
        vals.append(v)

    idx_grid = np.arange(n_tot).reshape(N_E, N_mu)

    # 1. W-advection (upwind across interior W faces; zero-flux at W_min, W_max)
    Wf = W_edges[1:-1]  # (N_E - 1,)
    mu_row = mu[None, :]  # (1, N_mu)
    Wdot_f = (
        (3.0 * Lambda * mu_row**2 + 1.5 * Lambda_bet * (1.0 - mu_row**2)) * Wf[:, None]
        + E_par * np.sqrt(2.0 * Wf[:, None]) * mu_row
    )
    pos_w = np.maximum(Wdot_f, 0.0)
    neg_w = np.minimum(Wdot_f, 0.0)
    # Face i+1/2 between cell i and i+1
    iL = idx_grid[:-1, :].ravel()
    iR = idx_grid[1:, :].ravel()
    dW_L = (dW[:-1, None] * np.ones((1, N_mu))).ravel()
    dW_R = (dW[1:, None] * np.ones((1, N_mu))).ravel()
    pw = pos_w.ravel()
    nw = neg_w.ravel()
    # +J_{i+1/2}/dW_i in row iL, -J_{i+1/2}/dW_{i+1} in row iR
    add(iL, iL, pw / dW_L)
    add(iL, iR, nw / dW_L)
    add(iR, iL, -pw / dW_R)
    add(iR, iR, -nw / dW_R)

    # 2. mu-advection + pitch-angle diffusion across interior mu faces (1 - mu_f^2 = 0 at +-1!)
    muf = mu_edges[1:-1]  # (N_mu - 1,)
    om_muf2 = 1.0 - muf * muf
    mudot_f = (
        (1.5 * Lambda - 0.75 * Lambda_bet) * muf[None, :] * om_muf2[None, :]
        + E_par * om_muf2[None, :] / np.sqrt(2.0 * W[:, None])
    )
    Dmu_f = 0.5 * nu_sc * om_muf2[None, :] * np.ones((N_E, 1))
    if nu_sc > 0.0:
        # Chang-Cooper in mu so zero-flux isotropic distribution stays exact when Lambda=E_par=0
        w_mu = np.clip(mudot_f * dmu / np.maximum(Dmu_f, 1e-300), -1e8, 1e8)
        ok_m = Dmu_f > 1e-300
        cL_m = np.where(ok_m, (Dmu_f / dmu) * _bernoulli(-w_mu), np.maximum(mudot_f, 0.0))
        cR_m = np.where(ok_m, -(Dmu_f / dmu) * _bernoulli(w_mu), np.minimum(mudot_f, 0.0))
    else:
        cL_m = np.maximum(mudot_f, 0.0)
        cR_m = np.minimum(mudot_f, 0.0)

    jL = idx_grid[:, :-1].ravel()
    jR = idx_grid[:, 1:].ravel()
    cmL = (cL_m / dmu).ravel()
    cmR = (cR_m / dmu).ravel()
    add(jL, jL, cmL)
    add(jL, jR, cmR)
    add(jR, jL, -cmL)
    add(jR, jR, -cmR)

    # 3. Escape diagonal
    if escape_mode == "constant":
        rate_esc = np.ones((N_E, N_mu))
    elif escape_mode == "parallel_loss":
        rate_esc = 1.0 + np.abs(mu)[None, :] * np.sqrt(W[:, None] / E_esc_ref)
    else:
        raise ValueError(f"Unknown escape_mode: {escape_mode}")
    add(idx_grid.ravel(), idx_grid.ravel(), rate_esc.ravel())

    A = sparse.coo_matrix(
        (np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
        shape=(n_tot, n_tot),
    ).tocsc()

    F_2d = spsolve(A, F_inj_2d.ravel()).reshape(N_E, N_mu)
    F_W = np.sum(F_2d, axis=1) * dmu

    N_tot = float(np.sum(F_W * dW))
    N_esc = float(np.sum(F_2d * rate_esc * dW[:, None] * dmu))
    W_tot = float(np.sum(W * F_W * dW))
    W_esc = float(np.sum(W[:, None] * rate_esc * F_2d * dW[:, None] * dmu))
    W_inj_mean = float(np.sum(W * F_inj_W * dW))
    dWc = W[1:] - W[:-1]
    J_W = pos_w * F_2d[:-1, :] + neg_w * F_2d[1:, :]
    P_W_flux = float(np.sum(J_W * dWc[:, None] * dmu))
    energy_err = abs(W_inj_mean + P_W_flux - W_esc) / max(W_esc, 1e-30)
    W_par_tot = float(np.sum(W[:, None] * (mu[None, :] ** 2) * F_2d * dW[:, None] * dmu))
    W_perp_tot = W_tot - W_par_tot
    aniso_ratio = 2.0 * W_par_tot / max(W_perp_tot, 1e-30)  # T_par / T_perp = 1 for isotropic!

    return {
        "W": W, "edges": W_edges, "dW": dW, "mu": mu, "dmu": dmu,
        "F_2d": F_2d, "F": F_W,
        "N_tot": N_tot, "N_esc": N_esc, "particle_err": abs(N_esc - 1.0),
        "W_tot": W_tot, "W_esc": W_esc, "P_W_flux": P_W_flux, "energy_err": energy_err,
        "W_par": W_par_tot, "W_perp": W_perp_tot,
        "Tpar_over_Tperp": aniso_ratio,
        "Ppar_minus_Pperp_over_Bx2_4pi": 2.0 * W_par_tot - W_perp_tot,
        "min_F": float(np.min(F_2d)),
        "top_bin_energy_frac": float((W[-1] * F_W[-1] * dW[-1]) / max(W_tot, 1e-30)),
    }


# ---------------------------------------------------------------------------
# Dual-definition thermal / nonthermal diagnostics
# ---------------------------------------------------------------------------

def single_kappa_nt_frac_renorm(kappa: float) -> float:
    """Exact nonthermal energy fraction for a single normalized kappa distribution: 3/(2 kappa)."""
    return 1.5 / kappa if kappa > 1.5 else 1.0


def single_kappa_nt_frac_h23(kappa: float) -> float:
    """
    Hoshino (2023) Eq. 12 in the nonrelativistic limit for a single kappa distribution:
      f_nt = (E_kappa - E_kappa^M) / E_kappa, where N_kappa^M keeps the SAME low-E prefactor
      n_kappa (NOT renormalized density), giving:
        E_kappa^M / E_kappa = ((kappa - 1.5)/kappa) * Gamma(kappa+1) / (Gamma(kappa-0.5) * kappa^{3/2}).
    """
    if kappa <= 1.5:
        return 1.0
    ratio_n = np.exp(special.gammaln(kappa + 1.0) - special.gammaln(kappa - 0.5) - 1.5 * np.log(kappa))
    return float(1.0 - ((kappa - 1.5) / kappa) * ratio_n)


def single_kappa_nt_frac_oka13(kappa: float) -> float:
    """
    Oka+13 / Arnold+21 Eq. 5-6 for a single kappa distribution (matching Maxwellian at W = T_kM):
      N_kM / N_k = e * Gamma(k+1)/Gamma(k-1/2) * k^{-3/2} * (1 + 1/k)^{-(k+1)},
      f_nt_E = 1 - (N_kM / N_k) * (k - 1.5) / k.
    """
    if kappa <= 1.5:
        return 1.0
    r_n = np.exp(
        1.0 + special.gammaln(kappa + 1.0) - special.gammaln(kappa - 0.5)
        - 1.5 * np.log(kappa) - (kappa + 1.0) * np.log1p(1.0 / kappa)
    )
    return float(1.0 - r_n * (kappa - 1.5) / kappa)


def fit_dual_maxwellian_kappa(W: np.ndarray, dW: np.ndarray, F: np.ndarray,
                              E0: float, T_guess: float | None = None,
                              kappa_bounds=(1.55, 60.0)) -> dict:
    """
    Fit F(W) = F_M(W; N_M, T_M) + F_kappa(W; N_k, T_kM, kappa) (Arnold+21 Eq. 4-6)
    and compute BOTH total-energy nonthermal fraction f_nt_tot AND energy-gain
    fraction f_nt_gain = (E_nt - N_nt * E0) / (E_tot - E0) (and Hoshino Eq. 14).
    Also computes direct single-kappa fit for warm-target comparison (Luo+26).
    """
    W_tot = float(np.sum(W * F * dW))
    N_tot = float(np.sum(F * dW))
    if T_guess is None:
        idx_pk = int(np.argmax(F))
        T_guess = float(np.clip(2.0 * W[idx_pk], 1e-4, W_tot))

    # Select dynamic range where F > 1e-9 * max(F) for balanced log+linear fit
    F_max = float(np.max(F))
    mask = (F > 1e-9 * F_max) & (W < 0.85 * W[-1])
    Wm = W[mask]
    Fm = F[mask]
    logFm = np.log(Fm)
    # Weight core points (linear density) + log tail evenly
    w_lin = np.sqrt(dW[mask] * Fm / np.maximum(np.sum(dW[mask] * Fm), 1e-30))
    w_log = np.ones_like(Wm) / np.sqrt(len(Wm))

    def eval_dual(params):
        frac_k, log_TM, log_TkM, log_km = params
        N_k = frac_k * N_tot
        N_M = (1.0 - frac_k) * N_tot
        T_M = np.exp(log_TM)
        T_kM = np.exp(log_TkM)
        kappa = 1.501 + np.exp(log_km)
        return N_M * maxwellian_F(Wm, T_M) + kappa_F(Wm, N_k, T_kM, kappa)

    def resid_dual(params):
        Fp = np.maximum(eval_dual(params), 1e-300)
        r_log = w_log * (np.log(Fp) - logFm)
        r_lin = 3.0 * w_lin * (Fp - Fm) / F_max
        return np.concatenate([r_log, r_lin])

    lb = [0.0, np.log(0.1 * T_guess), np.log(0.1 * T_guess), np.log(max(kappa_bounds[0] - 1.501, 1e-3))]
    ub = [1.0, np.log(5.0 * T_guess), np.log(8.0 * T_guess), np.log(kappa_bounds[1] - 1.501)]

    best = None
    for fk0 in [0.15, 0.5, 0.85]:
        for k0 in [2.5, 5.0]:
            p0 = [fk0, np.log(T_guess), np.log(1.1 * T_guess), np.log(k0 - 1.501)]
            p0 = np.clip(p0, np.array(lb) + 1e-6, np.array(ub) - 1e-6)
            res = optimize.least_squares(resid_dual, p0, bounds=(lb, ub), max_nfev=400)
            if best is None or res.cost < best.cost:
                best = res

    fk, log_TM, log_TkM, log_km = best.x
    N_k = float(fk * N_tot)
    N_M = float((1.0 - fk) * N_tot)
    T_M = float(np.exp(log_TM))
    T_kM = float(np.exp(log_TkM))
    kappa = float(1.501 + np.exp(log_km))
    T_k = T_kM * kappa / (kappa - 1.5)

    # Arnold+21 Eq. 5-6 decomposition
    r_kM = float(np.exp(
        1.0 + special.gammaln(kappa + 1.0) - special.gammaln(kappa - 0.5)
        - 1.5 * np.log(kappa) - (kappa + 1.0) * np.log1p(1.0 / kappa)
    ))
    r_kM = min(r_kM, 1.0)
    N_kM = N_k * r_kM
    N_nt_A21 = max(0.0, N_k - N_kM)
    E_k_fit = 1.5 * N_k * T_k
    E_kM_fit = 1.5 * N_kM * T_kM
    E_M_fit = 1.5 * N_M * T_M
    E_tot_fit = E_M_fit + E_k_fit
    E_nt_A21 = max(0.0, E_k_fit - E_kM_fit)
    E_th_A21 = E_M_fit + E_kM_fit
    f_nt_E_A21 = E_nt_A21 / max(E_tot_fit, 1e-30)
    f_nt_n_A21 = N_nt_A21 / max(N_tot, 1e-30)
    # Energy-gain fraction above initial E0 = 1.5 * T_e0 per electron
    dE_tot = W_tot - N_tot * E0
    dE_tot_fit = E_tot_fit - N_tot * E0
    f_nt_gain_net = (E_nt_A21 - N_nt_A21 * E0) / dE_tot if dE_tot > 1e-12 else 0.0
    f_nt_gain_net_fit = (E_nt_A21 - N_nt_A21 * E0) / dE_tot_fit if dE_tot_fit > 1e-12 else 0.0
    # Hoshino Eq. 14 variant using the dual fit: dE_int = 1.5*[N_M(T_M-T0) + N_kM(T_kM-T0)]
    dE_th_H = max(0.0, E_th_A21 - (N_M + N_kM) * E0)
    f_nt_gain_H14 = E_nt_A21 / (E_nt_A21 + dE_th_H) if (E_nt_A21 + dE_th_H) > 1e-12 else 0.0

    # Hoshino Eq. 12 variant on dual fit (subtract un-renormalized Maxwellian inside kappa)
    ratio_n_h23 = float(np.exp(
        special.gammaln(kappa + 1.0) - special.gammaln(kappa - 0.5) - 1.5 * np.log(kappa)
    ))
    E_nt_H23 = max(0.0, 1.5 * N_k * (T_k - ratio_n_h23 * T_kM))
    f_nt_E_H23 = E_nt_H23 / max(E_tot_fit, 1e-30)
    dE_int_H23 = max(0.0, 1.5 * N_M * T_M + 1.5 * N_k * ratio_n_h23 * T_kM - N_tot * E0)
    f_nt_gain_H23 = E_nt_H23 / (E_nt_H23 + dE_int_H23) if (E_nt_H23 + dE_int_H23) > 1e-12 else 0.0

    # RMS log error on fitted region
    Fp_best = np.maximum(eval_dual(best.x), 1e-300)
    rms_log_err = float(np.sqrt(np.mean((np.log(Fp_best) - logFm) ** 2)))

    # Pure single-kappa fit (warm-target comparison, Luo+26)
    def resid_1k(params):
        log_TkM1, log_km1 = params
        T1 = np.exp(log_TkM1)
        k1 = 1.501 + np.exp(log_km1)
        Fp = np.maximum(kappa_F(Wm, N_tot, T1, k1), 1e-300)
        return np.concatenate([w_log * (np.log(Fp) - logFm), 3.0 * w_lin * (Fp - Fm) / F_max])

    p1 = [np.log(T_guess), np.log(3.0)]
    res1 = optimize.least_squares(resid_1k, p1, bounds=(lb[2:], ub[2:]), max_nfev=300)
    T_kM1 = float(np.exp(res1.x[0]))
    kappa1 = float(1.501 + np.exp(res1.x[1]))
    f_nt_1k_renorm = single_kappa_nt_frac_renorm(kappa1)
    f_nt_1k_h23 = single_kappa_nt_frac_h23(kappa1)
    f_nt_1k_oka13 = single_kappa_nt_frac_oka13(kappa1)
    Fp1 = np.maximum(kappa_F(Wm, N_tot, T_kM1, kappa1), 1e-300)
    rms_log_err_1k = float(np.sqrt(np.mean((np.log(Fp1) - logFm) ** 2)))

    # Thermal bulk energy per thermal electron (Arnold+21 Fig. 4d red curve)
    W_th_per_part = E_th_A21 / max(N_M + N_kM, 1e-30)

    return {
        "N_M": N_M, "T_M": T_M, "N_k": N_k, "T_kM": T_kM, "T_k": T_k, "kappa": kappa,
        "N_nt_A21": N_nt_A21, "W_th_per_part": W_th_per_part,
        "E_tot_fit": E_tot_fit,
        "E_fit_over_W_tot": E_tot_fit / max(W_tot, 1e-30),
        "f_nt_n_A21": f_nt_n_A21,
        "f_nt_E_A21": f_nt_E_A21,
        "f_nt_E_H23_dual": f_nt_E_H23,
        "f_nt_gain_net_A21": f_nt_gain_net,
        "f_nt_gain_net_A21_fit": f_nt_gain_net_fit,
        "f_nt_gain_H14_A21": f_nt_gain_H14,
        "f_nt_gain_H23_dual": f_nt_gain_H23,
        "rms_log_err_dual": rms_log_err,
        "kappa_single": kappa1,
        "T_kM_single": T_kM1,
        "f_nt_1k_renorm": f_nt_1k_renorm,
        "f_nt_1k_h23": f_nt_1k_h23,
        "f_nt_1k_oka13": f_nt_1k_oka13,
        "rms_log_err_1k": rms_log_err_1k,
    }


def core_maxwellian_excess(W: np.ndarray, dW: np.ndarray, F: np.ndarray, E0: float,
                           T_inj: float | None = None) -> dict:
    """
    Model-independent M + tail excess over a fitted low-energy Maxwellian core.
    Fits (N_c, T_c) using the core region W <= 2.5 * W_peak with an upper-bound
    penalty so the Maxwellian core never substantially overshoots F(W).
    If T_inj is provided, also computes exact excess over unaccelerated F_M(W; T_inj).
    """
    idx_pk = int(np.argmax(F))
    W_pk = float(W[idx_pk])
    # Exact Maxwellian peak is at W = 0.5 * T_c
    T_c0 = 2.0 * W_pk
    N_tot = float(np.sum(F * dW))
    W_tot = float(np.sum(W * F * dW))
    F_max = float(F[idx_pk])

    core_mask = (W >= 0.05 * W_pk) & (W <= 2.5 * W_pk) & (F > 1e-3 * F_max)
    Wc = W[core_mask]
    Fc = F[core_mask]

    def resid(params):
        Nc = np.exp(params[0])
        Tc = np.exp(params[1])
        Fm = Nc * maxwellian_F(Wc, Tc)
        diff = (Fm - Fc) / F_max
        # Penalize overshoot 5x so Maxwellian lies beneath the nonthermal tail
        return np.where(diff > 0.0, 5.0 * diff, diff)

    res = optimize.least_squares(
        resid,
        [np.log(0.9 * N_tot), np.log(T_c0)],
        bounds=([np.log(0.05 * N_tot), np.log(0.2 * T_c0)], [np.log(1.05 * N_tot), np.log(4.0 * T_c0)]),
        max_nfev=300,
    )
    N_c, T_c = float(np.exp(res.x[0])), float(np.exp(res.x[1]))
    F_core = N_c * maxwellian_F(W, T_c)
    excess = np.maximum(0.0, F - F_core)
    N_nt = float(np.sum(excess * dW))
    E_nt = float(np.sum(W * excess * dW))
    dE_tot = W_tot - N_tot * E0
    f_nt_n = N_nt / max(N_tot, 1e-30)
    f_nt_E = E_nt / max(W_tot, 1e-30)
    f_nt_gain = (E_nt - N_nt * E0) / dE_tot if dE_tot > 1e-12 else 0.0
    out = {
        "N_c": N_c, "T_c": T_c, "N_nt_Mtail": N_nt, "E_nt_Mtail": E_nt,
        "f_nt_n_Mtail": f_nt_n, "f_nt_E_Mtail": f_nt_E, "f_nt_gain_Mtail": f_nt_gain,
    }
    if T_inj is not None:
        F_inj_ref = N_tot * maxwellian_F(W, T_inj)
        exc_inj = np.maximum(0.0, F - F_inj_ref)
        n_ei = float(np.sum(exc_inj * dW))
        e_ei = float(np.sum(W * exc_inj * dW))
        out["f_nt_n_over_Tinj"] = n_ei / max(N_tot, 1e-30)
        out["f_nt_E_over_Tinj"] = e_ei / max(W_tot, 1e-30)
        out["f_nt_gain_over_Tinj"] = (e_ei - n_ei * E0) / dE_tot if dE_tot > 1e-12 else 0.0
        out["E_nt_over_Tinj"] = e_ei
    return out


def fit_dual_maxwellian_kappa_pinned(W: np.ndarray, dW: np.ndarray, F: np.ndarray,
                                     T_M_pin: float, E0: float) -> dict:
    """
    Dual Maxwellian + kappa fit with T_M pinned to the known direct-heating
    core temperature T_M_pin = T_inj, eliminating the thermal-core-absorption
    degeneracy seen in unconstrained dual M+kappa fits of pure Fermi spectra.
    """
    W_tot = float(np.sum(W * F * dW))
    N_tot = float(np.sum(F * dW))
    F_max = float(np.max(F))
    mask = (F > 1e-8 * F_max) & (W < 0.85 * W[-1])
    Wm, Fm = W[mask], F[mask]
    logFm = np.log(Fm)

    def resid(p):
        fk = p[0]
        Tk = np.exp(p[1])
        k = 1.501 + np.exp(p[2])
        Fp = (1.0 - fk) * N_tot * maxwellian_F(Wm, T_M_pin) + kappa_F(Wm, fk * N_tot, Tk, k)
        return np.log(np.maximum(Fp, 1e-300)) - logFm

    res = optimize.least_squares(
        resid, [0.5, np.log(T_M_pin), np.log(2.0)],
        bounds=([0.0, np.log(0.2 * T_M_pin), np.log(0.05)], [1.0, np.log(5.0 * T_M_pin), np.log(60.0)]),
        max_nfev=400,
    )
    fk, TkM, k = float(res.x[0]), float(np.exp(res.x[1])), float(1.501 + np.exp(res.x[2]))
    N_k = fk * N_tot
    N_M = (1.0 - fk) * N_tot
    T_k = TkM * k / (k - 1.5)
    r_kM = float(min(1.0, np.exp(
        1.0 + special.gammaln(k + 1.0) - special.gammaln(k - 0.5)
        - 1.5 * np.log(k) - (k + 1.0) * np.log1p(1.0 / k)
    )))
    N_kM = N_k * r_kM
    N_nt = max(0.0, N_k - N_kM)
    E_tot_fit = 1.5 * N_M * T_M_pin + 1.5 * N_k * T_k
    E_nt = max(0.0, 1.5 * N_k * T_k - 1.5 * N_kM * TkM)
    E_th = E_tot_fit - E_nt
    dE_tot = W_tot - N_tot * E0
    dE_tot_fit = E_tot_fit - N_tot * E0
    dE_th_H = max(0.0, E_th - (N_M + N_kM) * E0)
    return {
        "T_M_pin": T_M_pin, "N_k": N_k, "T_kM": TkM, "kappa": k,
        "N_nt_pinned": N_nt,
        "E_nt_pinned": E_nt,
        "E_tot_fit": E_tot_fit,
        "E_fit_over_W_tot": E_tot_fit / max(W_tot, 1e-30),
        "f_nt_n_pinned": N_nt / max(N_tot, 1e-30),
        "f_nt_E_pinned": E_nt / max(E_tot_fit, 1e-30),
        "f_nt_gain_pinned": (E_nt - N_nt * E0) / dE_tot if dE_tot > 1e-12 else 0.0,
        "f_nt_gain_pinned_fit": (E_nt - N_nt * E0) / dE_tot_fit if dE_tot_fit > 1e-12 else 0.0,
        "f_nt_gain_H14_pinned": E_nt / (E_nt + dE_th_H) if (E_nt + dE_th_H) > 1e-12 else 0.0,
        "rms_log_err_pinned": float(np.sqrt(np.mean(res.fun ** 2))),
    }


def threshold_fractions(W: np.ndarray, dW: np.ndarray, F: np.ndarray,
                        W_ref: float, mult: float = 3.0) -> dict:
    """Threshold diagnostic W > mult * W_ref (Da+26 Fig. 4b uses W > 3 * W_th_late = 4.5 T_late)."""
    mask = W > mult * W_ref
    N_tot = float(np.sum(F * dW))
    W_tot = float(np.sum(W * F * dW))
    return {
        "W_cut": mult * W_ref,
        "f_n_gt_cut": float(np.sum(F[mask] * dW[mask]) / max(N_tot, 1e-30)),
        "f_E_gt_cut": float(np.sum(W[mask] * F[mask] * dW[mask]) / max(W_tot, 1e-30)),
    }


def measure_power_law_index(W: np.ndarray, F: np.ndarray, W_lo: float, W_hi: float) -> float:
    """Least-squares power-law index p in F(W) ~ W^{-p} over [W_lo, W_hi]."""
    m = (W >= W_lo) & (W <= W_hi) & (F > 1e-250)
    if np.sum(m) < 5:
        return np.nan
    slope, _ = np.polyfit(np.log(W[m]), np.log(F[m]), 1)
    return float(-slope)
