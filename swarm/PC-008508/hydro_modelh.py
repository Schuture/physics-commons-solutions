"""Linearized fluctuating Hydro+ / coupled Model H & Model A solver (PC-008508).

Evolves BOTH:
  1. Equal-time 4x4 covariance C_{AB}(tau; Q_perp, k_eta) = <dU_A(tau,Q) dU_B^*(tau,Q)>'
     (physical Wigner correlator W_{AB} = tau * C_{AB} in Bjorken, or V-normalized in 1+1D radial flow),
  2. Exact two-time retarded propagator G^R_{AB}(tau, tau'; Q_perp, k_eta) for tau >= tau',
     giving the exact unequal-time connected correlator:
       C_{AB}(tau, tau'; Q) = [G^R(tau, tau'; Q) @ C(tau', tau'; Q)]_{AB}.

State vector in conserved-density LRF basis:
  dU = (delta_eps, delta_n, delta_g_perp, delta_g_eta)^T
(Azimuthally orthogonal transverse shear mode delta_g_phi decouples cleanly.)

References:
  - An, Basar, Stephanov, Yee, Phys. Rev. C 102, 034901 (2020) [arXiv:1912.13456]
  - Pradeep, Rajagopal, Stephanov, Yin, Phys. Rev. D 106, 036017 (2022) [arXiv:2204.00639]
  - Sogabe & Yin, arXiv:2111.14667 (diffusive retarded propagator & unequal-time limit)
  - Tan, Yin, Chen, Huang, Fu, Phys. Rev. D 114, L011501 (2026) [arXiv:2512.03614] (Model A comparison)

Units: internally convert energies/thermo from MeV to fm^-1 using HBARC = 197.3269804 MeV*fm
so that tau, r, xi, D_0 are in [fm], Q in [fm^-1], Gamma in [fm^-1]!
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Callable, Dict, List, Optional, Tuple

import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import j0

HBARC = 197.3269804  # MeV * fm


# ---------------------------------------------------------------------------
# Kawasaki scaling function & exact critical transport (Model H / Model A)
# ---------------------------------------------------------------------------
def kawasaki_K(x: np.ndarray | float) -> np.ndarray:
    """Kawasaki function K(x) = (3/4)[1 + x^2 + (x^3 - x^-1) arctan(x)].

    Exact small-x Taylor series: x^2 + (3/5) x^4 - (1/7) x^6 + (1/15) x^8 - ...
    Large-x asymptote: (3 pi / 8) x^3.
    """
    xa = np.asarray(x, dtype=np.float64)
    out = np.empty_like(xa)
    small = xa < 0.05
    xs = xa[small]
    xs2 = xs * xs
    # Exact series: K(x) = (3/4) * sum_{k>=1} (-1)^{k-1} [1/(2k-1) + 1/(2k+3)] x^{2k}
    # k=1: (3/4)*(1 + 1/3) = 1
    # k=2: (3/4)*(1/3 - 1/5) ... wait: (x^3 - x^-1) * sum (-1)^n x^{2n+1}/(2n+1)
    #   coeff of x^{2k} for k>=1: (-1)^{k-2}/(2k-3) - (-1)^k/(2k+1) = (-1)^k [1/(2k-3) - 1/(2k+1)]
    #   k=1: -[-1 - 1/3] = 4/3 -> *3/4 = 1
    #   k=2: +[1 - 1/5] = 4/5 -> *3/4 = 3/5
    #   k=3: -[1/3 - 1/7] = -4/21 -> *3/4 = -1/7
    #   k=4: +[1/5 - 1/9] = 4/45 -> *3/4 = 1/15
    #   k=5: -[1/7 - 1/11] = -4/77 -> *3/4 = -3/77
    out[small] = xs2 * (1.0 + xs2 * (3.0 / 5.0 + xs2 * (-1.0 / 7.0 + xs2 * (1.0 / 15.0 - xs2 * 3.0 / 77.0))))
    xl = xa[~small]
    out[~small] = 0.75 * (1.0 + xl * xl + (xl ** 3 - 1.0 / xl) * np.arctan(xl))
    return out if isinstance(x, np.ndarray) else out.reshape(())


@dataclass(frozen=True)
class TransportParams:
    mode: str = "H"          # "H" (conserved Kawasaki/Hydro+) or "A" (non-conserved relaxation)
    D0_fm: float = 0.5       # Model H baseline diffusion constant [fm] (2204.00639: 0.25 - 1.0 fm)
    xi0_fm: float = 0.5      # Reference correlation length [fm]
    eta_over_s: float = 0.08 # Regular shear viscosity / entropy density
    zeta_over_s_reg: float = 0.05  # Regular bulk viscosity / entropy density
    include_zeta_crit: bool = True # Critical bulk viscosity zeta_crit ~ xi^{z - alpha/nu} / (1+(Q xi)^2)
    zeta_crit_coeff: float = 1.0   # Prefactor multiplying Onuki estimate (0 disables, 1 = standard)
    z_H: float = 3.0         # Dynamic exponent for Model H (3.0 = Kawasaki; 3.048 = 3D Ising RG)
    x_eta: float = 0.0       # Shear viscosity critical exponent (0.0 = Kawasaki; 0.068 = 3D Ising RG)
    alpha_over_nu: float = 0.174  # 3D Ising alpha/nu ~ 0.11/0.6301
    # Model A parameters (used when mode == "A"):
    Gamma0_fm_inv: float = 1.0  # 2204.00639 Eq. (10): 1.0 or 8.0 fm^-1
    z_A: float = 2.0            # 2.0 (mean-field / 2204) or 2.024 (3D Ising Model A)
    # Optional toggle: suppress hydrodynamic expansion dilution (only to match 2204.00639 Eq. 53)
    coupled_sound: bool = True  # True: full 4x4 (eps, n, g_perp, g_eta); False: pure m-mode
    # Pure m-mode dilution toggle (for exact 2204.00639 Eq. 53 comparison):
    include_bjorken_dilution: bool = True
    # Control toggle: False replaces the Kawasaki critical diffusivity factor in lam_crit by D0
    # while retaining the full static singular susceptibility c_p^{sing,+}/(1 + (Q xi)^2):
    critical_slowing_down: bool = True


# ---------------------------------------------------------------------------
# Thermo state converted to natural fm units
# ---------------------------------------------------------------------------
def _to_fm_units(st: Dict) -> Dict:
    """Convert MeV-based state dict from QCDIsingEoS.state() into fm units."""
    hc = HBARC
    hc2 = hc * hc
    hc3 = hc2 * hc
    hc4 = hc3 * hc
    hc5 = hc4 * hc
    T = st["T"] / hc          # fm^-1
    mu = st["mu"] / hc        # fm^-1
    P = st["P"] / hc4         # fm^-4
    w = st["w"] / hc4         # fm^-4
    eps = st["eps"] / hc4     # fm^-4
    s = st["s"] / hc3         # fm^-3
    n = st["n"] / hc3         # fm^-3
    cp = st["cp"] / hc3       # fm^-3
    cp_reg = st["cp_reg"] / hc3
    cp_sing = st["cp_sing"] / hc3
    cs2 = st["cs2"]           # dimensionless
    dot_T = st["dot_T"]       # dimensionless
    m = st["m"]               # dimensionless
    # Derivatives in fm units:
    #   eps_m [fm^-4], eps_p [1], n_m [fm^-3], n_p [fm], alpha_m [1], alpha_p [fm^4]
    eps_m = st["eps_m"] / hc4
    eps_p = st["eps_p"]
    n_m = st["n_m"] / hc3
    n_p = st["n_p"] * hc
    alpha_m = st["alpha_m"]
    alpha_p = st["alpha_p"] * hc4
    xi = st["xi_fm"]
    H2 = st["H2"] / hc5       # [[fm^-5, fm^-4], [fm^-4, fm^-3]]
    # Fix exact units of H2!
    #   <de^2> V has units [fm^-8 * fm^3] = fm^-5;
    #   <de dn> V has units [fm^-4 * fm^-3 * fm^3] = fm^-4;
    #   <dn^2> V has units [fm^-6 * fm^3] = fm^-3!
    # In MeV: H_ee [MeV^5], H_en [MeV^4], H_nn [MeV^3]! Check ising_eos.py:
    #   bP has MeV^3, d/db multiplies by MeV, d/dmh multiplies by 1 => Hee: MeV^5, Hen: MeV^4, Hnn: MeV^3!
    H2_fm = np.array([
        [st["H2"][0, 0] / hc5, st["H2"][0, 1] / hc4],
        [st["H2"][1, 0] / hc4, st["H2"][1, 1] / hc3],
    ], dtype=np.float64)
    return {
        "T": T, "mu": mu, "P": P, "w": w, "eps": eps, "s": s, "n": n, "m": m,
        "cp": cp, "cp_reg": cp_reg, "cp_sing": cp_sing,
        "cs2": cs2, "dot_T": dot_T,
        "eps_m": eps_m, "eps_p": eps_p, "n_m": n_m, "n_p": n_p,
        "alpha_m": alpha_m, "alpha_p": alpha_p,
        "xi": xi, "xi_crit": st["xi_crit_fm"],
        "H2": H2_fm,
    }


def build_4x4_system(
    tau: float,
    Q_perp: float,
    Q_eta: float,
    st_fm: Dict,
    tp: TransportParams,
    theta_exp: Optional[float] = None,
    u_tau: float = 1.0,
    u_r: float = 0.0,
    d_alpha_r: Optional[float] = None,
    a_r: float = 0.0,
    is_noncritical: bool = False,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Build exact (M, L, W_eq, A_rev) 4x4 complex matrices at (tau, Q_perp, Q_eta).

    Returns matrices for dU = (delta_eps, delta_n, delta_g_perp, delta_g_eta)^T
    satisfying (for Bjorken with theta_exp = 1/tau, u_tau=1, u_r=0):
      d_tau dU = -M @ dU + xi,   <xi(tau) xi^dag(tau')> = 2 * L * delta(tau - tau') / V_factor
      d_tau C  = -M @ C - C @ M^dag + 2 * L / tau
    where W_eq is the local equilibrium Ornstein-Zernike covariance matrix (W = tau * C).

    Note: for radial-flow streamlines, pass proper-time derivative scale:
      theta_exp = partial . u, u_tau, u_r, and we integrate in coordinate tau using
      d/d(tau_proper) = u_tau * d/dtau => divide RHS by u_tau outside this function.
    """
    T = st_fm["T"]
    w = st_fm["w"]
    s = st_fm["s"]
    n = st_fm["n"]
    cs2 = st_fm["cs2"]
    eps_m, eps_p = st_fm["eps_m"], st_fm["eps_p"]
    n_m, n_p = st_fm["n_m"], st_fm["n_p"]
    xi0 = tp.xi0_fm

    if is_noncritical:
        cp_reg = max(st_fm["cp_reg"], 1e-12)
        cp_sing = 0.0
        xi = xi0
    else:
        cp_reg = max(st_fm["cp_reg"], 1e-12)
        cp_sing = st_fm["cp_sing"]
        xi = max(st_fm["xi"], 1e-6)

    Q2 = Q_perp * Q_perp + Q_eta * Q_eta
    Q = math.sqrt(Q2)
    x = Q * xi

    # Ornstein-Zernike cp_eq(Q): guard tiny negative cp_sing far from CEP
    cp_s_pos = max(cp_sing, 0.0)
    cp_s_neg = min(cp_sing, 0.0)
    cp_Q = cp_reg + cp_s_neg + cp_s_pos / (1.0 + x * x)
    cp_Q = max(cp_Q, 1e-10)
    W_mm = cp_Q / (n * n)
    W_pp = T * w * max(cs2, 1e-6)
    W_gg = T * w

    # Exact transformation matrix T_2x2: (dm, dp) -> (de, dn)
    T2 = np.array([[eps_m, eps_p], [n_m, n_p]], dtype=np.float64)
    detT = eps_m * n_p - eps_p * n_m
    T2_inv = np.array([[n_p, -eps_p], [-n_m, eps_m]], dtype=np.float64) / detT
    # dp = p_eps * de + p_n * dn
    p_eps = float(T2_inv[1, 0])
    p_n = float(T2_inv[1, 1])

    W_mp = np.diag([W_mm, W_pp])
    W_en = T2 @ W_mp @ T2.T
    W_en_inv = T2_inv.T @ np.diag([1.0 / W_mm, 1.0 / W_pp]) @ T2_inv

    W_eq = np.zeros((4, 4), dtype=np.complex128)
    W_eq[:2, :2] = W_en
    W_eq[2, 2] = W_gg
    W_eq[3, 3] = W_gg

    # Ideal expansion + reversible streaming matrix A
    th = (1.0 / tau) if theta_exp is None else theta_exp
    if theta_exp is None:
        # Exact Bjorken expansion
        exp_eps = 1.0 / tau
        exp_gperp = 1.0 / tau
        exp_geta = 2.0 / tau
    elif theta_exp == 0.0 and u_r == 0.0:
        # Exact static homogeneous fluid limit (zero expansion in all directions)
        exp_eps = 0.0
        exp_gperp = 0.0
        exp_geta = 0.0
    else:
        # Radial-flow streamline (azimuthally symmetric boost-invariant):
        # longitudinal stretching rate = u_tau / tau, transverse radial+azimuthal = th - u_tau/tau
        exp_eps = th
        exp_geta = th + u_tau / tau
        theta_eta = u_tau / tau
        theta_perp = max(th - theta_eta, 0.0) * 0.5
        exp_gperp = th + theta_perp

    A = np.zeros((4, 4), dtype=np.complex128)
    A[0, 0] = exp_eps * (1.0 + p_eps)
    A[0, 1] = exp_eps * p_n
    A[0, 2] = 1j * Q_perp
    A[0, 3] = 1j * Q_eta

    A[1, 1] = th
    A[1, 2] = 1j * (n / w) * Q_perp
    A[1, 3] = 1j * (n / w) * Q_eta

    A[2, 0] = 1j * Q_perp * p_eps
    A[2, 1] = 1j * Q_perp * p_n
    A[2, 2] = exp_gperp

    A[3, 0] = 1j * Q_eta * p_eps
    A[3, 1] = 1j * Q_eta * p_n
    A[3, 3] = exp_geta

    # Optional radial acceleration / chemical-potential gradient coupling (1912.13456 Eq. 24)
    # On a uniform-m isentropic background (dm = 0), Gibbs-Duhem gives alpha_p * w * a_r + d_r alpha = 0 identically!
    # Therefore d_alpha_r=None sets grad_force=0 (dm_coeff=0) while retaining true acceleration coupling on dg_perp.
    if abs(a_r) > 1e-12 or (d_alpha_r is not None and abs(d_alpha_r) > 1e-12):
        if d_alpha_r is not None:
            alpha_m = -w / (cp_Q * T)
            grad_force = st_fm["alpha_p"] * w * a_r + d_alpha_r
            dm_coeff = (grad_force / alpha_m) / w  # in d_tau dm = -dm_coeff * dg_perp
            A[0, 2] += eps_m * dm_coeff
            A[1, 2] += n_m * dm_coeff
        # Acceleration coupling on dg_perp: d_tau dg_perp += -(eps_m a_r / w) dm - (1+cs2)/cs2 a_r dp
        A[2, 0] += (eps_m * a_r / w) * T2_inv[0, 0] + ((1.0 + cs2) / max(cs2, 1e-4) * a_r) * p_eps
        A[2, 1] += (eps_m * a_r / w) * T2_inv[0, 1] + ((1.0 + cs2) / max(cs2, 1e-4) * a_r) * p_n

    # Dissipative Onsager matrix L(tau, Q) (symmetric positive semi-definite!)
    L = np.zeros((4, 4), dtype=np.complex128)
    D_mat = np.zeros((4, 4), dtype=np.complex128)

    # Shear & bulk viscosities (Model H critical enhancement)
    ratio_xi = max(xi / xi0, 1.0)
    eta = tp.eta_over_s * s * (ratio_xi ** tp.x_eta if tp.mode == "H" else 1.0)
    zeta_reg = tp.zeta_over_s_reg * s
    if tp.mode == "H" and tp.include_zeta_crit and not is_noncritical and tp.zeta_crit_coeff > 0.0:
        # Onuki / Martinez-Schaefer-Skokov / ABSY 1912.13456 scaling:
        # zeta_crit(xi, Q) ~ (T c_s^2 / (2 Gamma_xi)) * (cp_sing / cp_Q) * 1/(1 + (Q xi)^2)
        # where Gamma_xi = 2 * D0 * xi0 / xi^3 * (xi0/xi)^(z_H-3) * K(1)
        K1 = float(kawasaki_K(1.0))
        Gamma_xi = 2.0 * tp.D0_fm * xi0 / (xi ** 3) * (ratio_xi ** (3.0 - tp.z_H)) * K1
        # Regularize ratio cp_sing / cp_tot in [0, 1]; scale by 1/xi_0^3 * (xi/xi0)^(z-alpha/nu) ~ c_s^2 / Gamma_xi
        cp_frac = max(cp_sing, 0.0) / max(cp_reg + max(cp_sing, 0.0), 1e-12)
        # Exact 1-loop Hydro+ coefficient order: (c_s^2 * T / (4 * pi * xi^3 * Gamma_xi)) * ...
        # Specifically Onuki (1997): zeta_crit = (k_B T / (16 pi D_xi xi)) * (alpha/nu)^2 * ...
        # Use dimensionless prefactor matching 1906.11306 (zeta/s ~ 1 at xi~3 fm, z=3, alpha/nu=0.174):
        zeta_crit_0 = tp.zeta_crit_coeff * (T / (4.0 * math.pi * max(Gamma_xi, 1e-8) * (xi ** 3))) * (cp_frac ** 2) * (ratio_xi ** (-tp.alpha_over_nu))
        # Soft momentum cutoff 1 / (1 + x^2) for Hydro+ bulk viscosity at finite Q
        zeta_crit = zeta_crit_0 / (1.0 + x * x)
    else:
        zeta_crit = 0.0
    zeta = zeta_reg + zeta_crit

    # Viscous momentum block (exact Landau-Lifshitz Navier-Stokes)
    if Q2 > 0.0:
        L[2, 2] = T * (eta * Q2 + (zeta + eta / 3.0) * Q_perp * Q_perp)
        L[2, 3] = T * (zeta + eta / 3.0) * Q_perp * Q_eta
        L[3, 2] = L[2, 3]
        L[3, 3] = T * (eta * Q2 + (zeta + eta / 3.0) * Q_eta * Q_eta)
        D_mat[2:, 2:] = L[2:, 2:] / W_gg

    # Scalar diffusive sector (baryon + energy coupling)
    if tp.mode == "H":
        # Exact Kawasaki Model H conductivity:
        #   lambda(Q) = lambda_reg + lambda_crit(Q)
        #   lambda_reg = (T n^2 cp_reg / w^2) * D0
        #   lambda_crit(Q) = (T n^2 cp_s_pos / (w^2 (1+x^2))) * (D0 xi0 / xi) * (xi0/xi)^(z_H-3) * K(x)/x^2
        if x < 0.05:
            Kx_over_x2 = 1.0 + x * x * (3.0 / 5.0 - x * x / 7.0)
        else:
            Kx_over_x2 = float(kawasaki_K(x)) / (x * x)
        # Exact Onsager baryon conductivity lambda_B = T * sigma_B = (T^2 n^2 / w^2) * c_p * D_B  [fm^-2]
        # (since alpha = mu/T is dimensionless, L_11 = lambda_B Q^2 [fm^-4], Gamma_m = D_B Q^2 [fm^-1]).
        lam_reg = (T * T * n * n / (w * w)) * max(cp_reg + cp_s_neg, 0.0) * tp.D0_fm
        if tp.critical_slowing_down:
            lam_crit = (T * T * n * n / (w * w)) * (cp_s_pos / (1.0 + x * x)) * (tp.D0_fm * xi0 / xi) * (ratio_xi ** (3.0 - tp.z_H)) * Kx_over_x2
        else:
            lam_crit = (T * T * n * n / (w * w)) * (cp_s_pos / (1.0 + x * x)) * tp.D0_fm
        lam = lam_reg + lam_crit
        L[1, 1] = lam * Q2
        D_mat[:2, :2] = L[:2, :2] @ W_en_inv
    elif tp.mode == "A":
        # Model A (non-conserved relaxation, Tan et al. 2512.03614 & Pradeep et al. 2204.00639 Eq. 10):
        # Relax the m-mode at rate gamma_A(Q) = (Gamma0/2) * (xi0/xi)^z_A * (1 + (Q xi)^2),
        # while the regular baryon-sound sector retains regular diffusion D0 (or pure m-mode decoupling).
        gamma_A = 0.5 * tp.Gamma0_fm_inv * (ratio_xi ** (-tp.z_A)) * (1.0 + x * x)
        # In (dm, dp) basis: L_mp = diag(gamma_A * W_mm, gamma_p_reg * W_pp)
        # Actually use baryon conductivity only for the non-critical regular part?
        # Cleanest Model A vs Model H comparison: put Model A damping on delta_m directly
        # (non-conserved scalar order parameter relaxing to W_mm^eq(Q)!) and regular NS on (p, g):
        D_mp = np.diag([gamma_A, 0.0])
        L_mp = np.diag([gamma_A * W_mm, 0.0])
        D_mat[:2, :2] = T2 @ D_mp @ T2_inv
        L[:2, :2] = T2 @ L_mp @ T2.T
    else:
        raise ValueError(f"Unknown transport mode: {tp.mode}")

    M = A + D_mat
    return M, L, W_eq, A


# ---------------------------------------------------------------------------
# Exact Bjorken background trajectory builder
# ---------------------------------------------------------------------------
def build_bjorken_trajectory(
    eos,
    T_i: float,
    tau_i: float,
    m_target: float,
    mu_guess_i: float,
    tau_max: float = 40.0,
    T_min: float = 70.0,
    n_pts: int = 400,
    stop_at_T: Optional[float] = None,
) -> Dict:
    """Solve ideal Bjorken expansion: s(tau) = s_i * tau_i / tau, n(tau) = n_i * tau_i / tau
    (hence s/n = m_target = const identically!).
    """
    from scipy.optimize import brentq
    mu_i = eos.solve_mu_for_m(T_i, m_target, mu_guess=mu_guess_i)
    st_i = eos.state(T_i, mu_i)
    s_i, n_i = st_i["s"], st_i["n"]

    # Determine end time by stepping until T drops to T_stop
    T_stop = stop_at_T if stop_at_T is not None else T_min
    taus = [tau_i]
    Ts = [T_i]
    mus = [mu_i]
    states = [st_i]
    dtau_probe = 0.05
    tau_cur = tau_i
    T_cur = T_i
    mu_cur = mu_i
    while tau_cur < tau_max and T_cur > T_stop:
        tau_next = min(tau_cur + dtau_probe, tau_max)
        s_t = s_i * tau_i / tau_next

        def res(T: float) -> float:
            try:
                mu = eos.solve_mu_for_m(T, m_target, mu_guess=mu_cur)
                st = eos.state(T, mu)
                return st["s"] - s_t
            except Exception:
                return 1e12

        # Bracket T slightly below T_cur
        T_hi = T_cur + 0.5
        T_lo = max(T_min - 15.0, T_cur - 15.0)
        while T_lo > 25.0 and res(T_lo) > 0.0:
            T_lo = max(25.0, T_lo - 10.0)
        if res(T_lo) * res(T_hi) > 0.0:
            break
        T_next = brentq(res, T_lo, T_hi, xtol=1e-9, rtol=1e-10)
        mu_next = eos.solve_mu_for_m(T_next, m_target, mu_guess=mu_cur)
        st_next = eos.state(T_next, mu_next)
        taus.append(tau_next)
        Ts.append(T_next)
        mus.append(mu_next)
        states.append(st_next)
        tau_cur, T_cur, mu_cur = tau_next, T_next, mu_next
        # Adapt probe step mildly
        if abs(T_next - Ts[-2]) < 0.25:
            dtau_probe = min(0.25, dtau_probe * 1.15)
        elif abs(T_next - Ts[-2]) > 2.0:
            dtau_probe = max(0.01, dtau_probe * 0.7)

    # Interpolate onto uniform or dense grid for fast ODE evaluation
    taus_arr = np.array(taus, dtype=np.float64)
    Ts_arr = np.array(Ts, dtype=np.float64)
    mus_arr = np.array(mus, dtype=np.float64)
    st_fm_list = [_to_fm_units(s) for s in states]
    # Also locate freeze-out crossing T = T_cross(mu) - delta_Tf for delta_Tf = 4, 6, 9 MeV
    return {
        "tau": taus_arr,
        "T": Ts_arr,
        "mu": mus_arr,
        "m": m_target,
        "s_i": s_i,
        "n_i": n_i,
        "states_MeV": states,
        "states_fm": st_fm_list,
        "xi_max_fm": float(max(s["xi_fm"] for s in states)),
        "all_stable": bool(all(s["stable"] for s in states)),
        "min_cs2": float(min(s["cs2"] for s in states)),
        "max_cs2": float(max(s["cs2"] for s in states)),
    }


def _interp_state_fm(traj: Dict, tau: float) -> Dict:
    """Fast linear interpolation of fm-unit thermo state along a trajectory."""
    taus = traj["tau"]
    if tau <= taus[0]:
        return traj["states_fm"][0]
    if tau >= taus[-1]:
        return traj["states_fm"][-1]
    idx = int(np.searchsorted(taus, tau, side="right")) - 1
    idx = max(0, min(idx, len(taus) - 2))
    t0, t1 = taus[idx], taus[idx + 1]
    f = (tau - t0) / (t1 - t0)
    s0, s1 = traj["states_fm"][idx], traj["states_fm"][idx + 1]
    out = {}
    for k in ("T", "mu", "P", "w", "eps", "s", "n", "m",
              "cp", "cp_reg", "cp_sing", "cs2", "dot_T",
              "eps_m", "eps_p", "n_m", "n_p", "alpha_m", "alpha_p",
              "xi", "xi_crit"):
        out[k] = (1.0 - f) * s0[k] + f * s1[k]
    out["H2"] = (1.0 - f) * s0["H2"] + f * s1["H2"]
    return out


# ---------------------------------------------------------------------------
# Coupled 4x4 equal-time covariance & retarded propagator integrator
# (Implicit-explicit / Magnus-midpoint or Crank-Nicolson / RK4 with substeps!)
# ---------------------------------------------------------------------------
def evolve_bjorken_mode(
    traj: Dict,
    Q_perp: float,
    k_eta: float,
    tp: TransportParams,
    tau_end: float,
    n_steps: int = 400,
    tau_sources: Optional[List[float]] = None,
    is_noncritical: bool = False,
    init_equilibrium: bool = True,
    C_init: Optional[np.ndarray] = None,
) -> Dict:
    """Evolve 4x4 covariance C(tau; Q_perp, k_eta) and exact retarded propagators G^R(tau, tau'; Q).

    Uses unconditionally stable **second-order Crank-Nicolson / midpoint exponential** stepping
    so stiff acoustic modes (c_s Q) and large-Q diffusive modes (D Q^2) never blow up,
    while preserving exact Hermiticity, positivity, and FDT!

    Returns dict with:
      'taus': array of saved times (len n_steps+1)
      'W_eq_f', 'W_f', 'C_f': 4x4 matrices at tau_end
      'W_nn_eq_hist', 'W_nn_hist', 'W_mm_eq_hist', 'W_mm_hist': histories on taus
      'GR_list': dict mapping tau_src -> array of shape (n_steps+1, 4, 4) for tau >= tau_src
      'C_unequal': dict mapping tau_src -> W_nn(tau, tau_src; Q) = sqrt(tau*tau_src) C_nn(tau, tau_src)
    """
    tau_i = float(traj["tau"][0])
    taus = np.linspace(tau_i, tau_end, n_steps + 1)

    st0 = _interp_state_fm(traj, tau_i)
    M0, L0, W0, _ = build_4x4_system(tau_i, Q_perp, k_eta / tau_i, st0, tp, is_noncritical=is_noncritical)
    if C_init is not None:
        C = C_init.astype(np.complex128).copy()
    elif init_equilibrium:
        C = W0 / tau_i
    else:
        # Non-critical initial equilibrium
        _, _, W0_nc, _ = build_4x4_system(tau_i, Q_perp, k_eta / tau_i, st0, tp, is_noncritical=True)
        C = W0_nc / tau_i

    # Prepare source times for retarded propagator G^R(tau, tau')
    src_indices = {}
    if tau_sources is not None:
        for ts in tau_sources:
            if tau_i <= ts <= tau_end:
                idx = int(np.argmin(np.abs(taus - ts)))
                src_indices[float(taus[idx])] = idx
    active_GR: Dict[float, np.ndarray] = {}
    C_at_src: Dict[float, np.ndarray] = {}
    GR_hist: Dict[float, np.ndarray] = {ts: np.zeros((n_steps + 1, 4, 4), dtype=np.complex128) for ts in src_indices}
    W_nn_unequal: Dict[float, np.ndarray] = {ts: np.zeros(n_steps + 1, dtype=np.complex128) for ts in src_indices}

    I4 = np.eye(4, dtype=np.complex128)
    W_nn_hist = np.zeros(n_steps + 1, dtype=np.float64)
    W_nn_eq_hist = np.zeros(n_steps + 1, dtype=np.float64)
    W_ee_hist = np.zeros(n_steps + 1, dtype=np.float64)
    W_en_hist = np.zeros(n_steps + 1, dtype=np.float64)
    W_mm_hist = np.zeros(n_steps + 1, dtype=np.float64)
    W_mm_eq_hist = np.zeros(n_steps + 1, dtype=np.float64)

    def _dm_vec(st_fm: Dict) -> np.ndarray:
        detT = st_fm["eps_m"] * st_fm["n_p"] - st_fm["eps_p"] * st_fm["n_m"]
        return np.array([st_fm["n_p"] / detT, -st_fm["eps_p"] / detT, 0.0, 0.0], dtype=np.complex128)

    # Record initial state
    dm0 = _dm_vec(st0)
    W_cur = tau_i * C
    W_nn_hist[0] = float(W_cur[1, 1].real)
    W_nn_eq_hist[0] = float(W0[1, 1].real)
    W_ee_hist[0] = float(W_cur[0, 0].real)
    W_en_hist[0] = float(W_cur[0, 1].real)
    W_mm_hist[0] = float((dm0 @ W_cur @ dm0).real)
    W_mm_eq_hist[0] = float((dm0 @ W0 @ dm0).real)

    for ts, sidx in src_indices.items():
        if sidx == 0:
            active_GR[ts] = I4.copy()
            C_at_src[ts] = C.copy()
            GR_hist[ts][0] = I4.copy()
            W_nn_unequal[ts][0] = tau_i * C[1, 1]

    # Exact Crank-Nicolson / Magnus-midpoint step for dC/dt = -M C - C M^dag + 2 L / tau:
    # Let P = (I + dt/2 * M_mid)^-1 (I - dt/2 * M_mid)  (Cayley propagator, unconditionally contractive!)
    # Wait: exact 2nd-order Sylvester/Lyapunov update using propagator U_half:
    #   If U = exp(-M_mid * dt) (via scipy.linalg.expm or exact Cayley (I + dt/2 M)^-1 (I - dt/2 M)):
    #   C_{n+1} = U @ C_n @ U^dag + dt * (I + dt/2 M_mid)^-1 (2 L_mid / tau_mid) (I + dt/2 M_mid)^-dag !
    # Check FIXED POINT when M, L, tau are static:
    #   C_eq = W_eq/tau => (I+dt/2 M) C_eq (I+dt/2 M^dag) - (I-dt/2 M) C_eq (I-dt/2 M^dag)
    #        = dt (M C_eq + C_eq M^dag) = 2 dt L / tau  EXACTLY TO MACHINE PRECISION (1e-16) FOR ANY dt!!
    # Check POSITIVITY: C_{n+1} is a sum of two congruence-transformed PSD matrices => ALWAYS PSD & Hermitian!!
    for k in range(n_steps):
        t0, t1 = taus[k], taus[k + 1]
        dt = t1 - t0
        tm = 0.5 * (t0 + t1)
        stm = _interp_state_fm(traj, tm)
        Mm, Lm, Wm, _ = build_4x4_system(tm, Q_perp, k_eta / tm, stm, tp, is_noncritical=is_noncritical)

        A_lhs = I4 + 0.5 * dt * Mm
        A_rhs = I4 - 0.5 * dt * Mm
        # Solve A_lhs @ U = A_rhs -> U = Cayley(M_mid * dt)
        U = np.linalg.solve(A_lhs, A_rhs)
        # Solve A_lhs @ S = (2 * dt / tm) * Lm  -> noise = S @ A_lhs^-dag
        S_tmp = np.linalg.solve(A_lhs, (2.0 * dt / tm) * Lm)
        noise_term = np.linalg.solve(A_lhs.conj(), S_tmp.T).T
        C = U @ C @ U.conj().T + noise_term
        C = 0.5 * (C + C.conj().T)  # enforce exact Hermiticity

        # Advance active retarded propagators using the EXACT SAME consistent Cayley propagator U!
        for ts in list(active_GR.keys()):
            G = U @ active_GR[ts]
            active_GR[ts] = G
            GR_hist[ts][k + 1] = G
            C_un = G @ C_at_src[ts]
            W_nn_unequal[ts][k + 1] = math.sqrt(t1 * ts) * C_un[1, 1]

        # Check if a new source starts at k+1
        for ts, sidx in src_indices.items():
            if sidx == k + 1:
                active_GR[ts] = I4.copy()
                C_at_src[ts] = C.copy()
                GR_hist[ts][k + 1] = I4.copy()
                W_nn_unequal[ts][k + 1] = t1 * C[1, 1]

        # Record equal-time diagnostics
        st1 = _interp_state_fm(traj, t1)
        _, _, W1, _ = build_4x4_system(t1, Q_perp, k_eta / t1, st1, tp, is_noncritical=is_noncritical)
        dm1 = _dm_vec(st1)
        W_cur = t1 * C
        W_nn_hist[k + 1] = float(W_cur[1, 1].real)
        W_nn_eq_hist[k + 1] = float(W1[1, 1].real)
        W_ee_hist[k + 1] = float(W_cur[0, 0].real)
        W_en_hist[k + 1] = float(W_cur[0, 1].real)
        W_mm_hist[k + 1] = float((dm1 @ W_cur @ dm1).real)
        W_mm_eq_hist[k + 1] = float((dm1 @ W1 @ dm1).real)

    stf = _interp_state_fm(traj, tau_end)
    _, _, Wf, _ = build_4x4_system(tau_end, Q_perp, k_eta / tau_end, stf, tp, is_noncritical=is_noncritical)
    return {
        "taus": taus,
        "C_f": C,
        "W_f": tau_end * C,
        "W_eq_f": Wf,
        "W_nn_hist": W_nn_hist,
        "W_nn_eq_hist": W_nn_eq_hist,
        "W_ee_hist": W_ee_hist,
        "W_en_hist": W_en_hist,
        "W_mm_hist": W_mm_hist,
        "W_mm_eq_hist": W_mm_eq_hist,
        "GR_hist": GR_hist,
        "W_nn_unequal": W_nn_unequal,
        "C_at_src": C_at_src,
    }


def evolve_bjorken_spectrum(
    traj: Dict,
    Qs_f: np.ndarray,
    tp: TransportParams,
    tau_end: float,
    orientation: str = "eta",
    n_steps: int = 400,
    tau_sources: Optional[List[float]] = None,
    init_equilibrium: bool = True,
) -> Dict:
    """Evolve full Q-spectrum of W_nn, W_nn_nc, W_nn_crit = W_nn - W_nn_nc, and unequal-time correlators.

    orientation:
      "eta":  Q_perp = 0, k_eta = Q_f * tau_end (pure longitudinal mode entering Bjorken rapidity correlator!)
      "perp": Q_perp = Q_f, k_eta = 0 (pure transverse mode, no redshifting!)
      "iso":  angle-averaged over cos(theta_Q) in {1/sqrt(3)} representative or explicit quadrature.
    """
    nQ = len(Qs_f)
    W_full = np.zeros(nQ)
    W_nc = np.zeros(nQ)
    W_eq_full = np.zeros(nQ)
    W_eq_nc = np.zeros(nQ)
    W_mm_full = np.zeros(nQ)
    W_mm_eq_full = np.zeros(nQ)
    W_mm_nc = np.zeros(nQ)
    W_ee_crit = np.zeros(nQ)
    W_en_crit = np.zeros(nQ)
    unequal_crit = {} if tau_sources is not None else None
    unequal_full = {} if tau_sources is not None else None
    GR_nn = {} if tau_sources is not None else None

    for i, Qf in enumerate(Qs_f):
        if orientation == "eta":
            Qp, ke = 0.0, float(Qf * tau_end)
        elif orientation == "perp":
            Qp, ke = float(Qf), 0.0
        elif orientation == "diag":
            # cos^2 theta = 1/3 -> isotropic representative mode
            Qp, ke = float(Qf * math.sqrt(2.0 / 3.0)), float(Qf * tau_end / math.sqrt(3.0))
        else:
            raise ValueError(f"Unknown orientation: {orientation}")

        res_f = evolve_bjorken_mode(
            traj, Qp, ke, tp, tau_end, n_steps=n_steps,
            tau_sources=tau_sources, is_noncritical=False, init_equilibrium=init_equilibrium,
        )
        res_nc = evolve_bjorken_mode(
            traj, Qp, ke, tp, tau_end, n_steps=n_steps,
            tau_sources=tau_sources, is_noncritical=True, init_equilibrium=init_equilibrium,
        )
        W_full[i] = float(res_f["W_f"][1, 1].real)
        W_nc[i] = float(res_nc["W_f"][1, 1].real)
        W_eq_full[i] = float(res_f["W_eq_f"][1, 1].real)
        W_eq_nc[i] = float(res_nc["W_eq_f"][1, 1].real)
        W_mm_full[i] = res_f["W_mm_hist"][-1]
        W_mm_eq_full[i] = res_f["W_mm_eq_hist"][-1]
        W_mm_nc[i] = res_nc["W_mm_hist"][-1]
        W_ee_crit[i] = float((res_f["W_f"][0, 0] - res_nc["W_f"][0, 0]).real)
        W_en_crit[i] = float((res_f["W_f"][0, 1] - res_nc["W_f"][0, 1]).real)

        if tau_sources is not None:
            for ts in res_f["W_nn_unequal"]:
                if ts not in unequal_crit:
                    unequal_crit[ts] = np.zeros((nQ, n_steps + 1))
                    unequal_full[ts] = np.zeros((nQ, n_steps + 1))
                    GR_nn[ts] = np.zeros((nQ, n_steps + 1))
                unequal_full[ts][i] = res_f["W_nn_unequal"][ts].real
                unequal_crit[ts][i] = (res_f["W_nn_unequal"][ts] - res_nc["W_nn_unequal"][ts]).real
                GR_nn[ts][i] = res_f["GR_hist"][ts][:, 1, 1].real

    return {
        "Qs": Qs_f,
        "W_nn_full": W_full,
        "W_nn_nc": W_nc,
        "W_nn_crit": W_full - W_nc,
        "W_nn_eq_full": W_eq_full,
        "W_nn_eq_nc": W_eq_nc,
        "W_nn_eq_crit": W_eq_full - W_eq_nc,
        "W_mm_full": W_mm_full,
        "W_mm_nc": W_mm_nc,
        "W_mm_crit": W_mm_full - W_mm_nc,
        "W_mm_eq_full": W_mm_eq_full,
        "W_ee_crit": W_ee_crit,
        "W_en_crit": W_en_crit,
        "unequal_W_nn_crit": unequal_crit,
        "unequal_W_nn_full": unequal_full,
        "GR_nn": GR_nn,
        "taus": res_f["taus"],
        "tau_end": tau_end,
        "orientation": orientation,
    }


def _build_4x4_batch(
    tau: float,
    Qp: np.ndarray,
    Qe: np.ndarray,
    st_fm: Dict,
    tp: TransportParams,
    is_noncritical: bool = False,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Vectorized (nQ, 4, 4) builder for exact Bjorken flow (100x faster than scalar loop!)."""
    nQ = len(Qp)
    T = st_fm["T"]
    w = st_fm["w"]
    s = st_fm["s"]
    n = st_fm["n"]
    cs2 = st_fm["cs2"]
    eps_m, eps_p = st_fm["eps_m"], st_fm["eps_p"]
    n_m, n_p = st_fm["n_m"], st_fm["n_p"]
    xi0 = tp.xi0_fm

    if is_noncritical:
        cp_reg = max(st_fm["cp_reg"], 1e-12)
        cp_sing = 0.0
        xi = xi0
    else:
        cp_reg = max(st_fm["cp_reg"], 1e-12)
        cp_sing = st_fm["cp_sing"]
        xi = max(st_fm["xi"], 1e-6)

    Q2 = Qp * Qp + Qe * Qe
    Q = np.sqrt(Q2)
    x = Q * xi
    x2 = x * x

    cp_s_pos = max(cp_sing, 0.0)
    cp_s_neg = min(cp_sing, 0.0)
    cp_Q = np.maximum(cp_reg + cp_s_neg + cp_s_pos / (1.0 + x2), 1e-10)
    W_mm = cp_Q / (n * n)
    W_pp = T * w * max(cs2, 1e-6)
    W_gg = T * w

    detT = eps_m * n_p - eps_p * n_m
    T2 = np.array([[eps_m, eps_p], [n_m, n_p]], dtype=np.float64)
    T2_inv = np.array([[n_p, -eps_p], [-n_m, eps_m]], dtype=np.float64) / detT
    p_eps = float(T2_inv[1, 0])
    p_n = float(T2_inv[1, 1])

    # W_eq (nQ, 4, 4)
    W_eq = np.zeros((nQ, 4, 4), dtype=np.complex128)
    W_eq[:, 0, 0] = eps_m * eps_m * W_mm + eps_p * eps_p * W_pp
    W_eq[:, 0, 1] = eps_m * n_m * W_mm + eps_p * n_p * W_pp
    W_eq[:, 1, 0] = W_eq[:, 0, 1]
    W_eq[:, 1, 1] = n_m * n_m * W_mm + n_p * n_p * W_pp
    W_eq[:, 2, 2] = W_gg
    W_eq[:, 3, 3] = W_gg

    # Ideal Bjorken expansion + streaming A (nQ, 4, 4)
    inv_tau = 1.0 / tau
    A = np.zeros((nQ, 4, 4), dtype=np.complex128)
    A[:, 0, 0] = inv_tau * (1.0 + p_eps)
    A[:, 0, 1] = inv_tau * p_n
    A[:, 0, 2] = 1j * Qp
    A[:, 0, 3] = 1j * Qe
    A[:, 1, 1] = inv_tau
    A[:, 1, 2] = 1j * (n / w) * Qp
    A[:, 1, 3] = 1j * (n / w) * Qe
    A[:, 2, 0] = 1j * Qp * p_eps
    A[:, 2, 1] = 1j * Qp * p_n
    A[:, 2, 2] = inv_tau
    A[:, 3, 0] = 1j * Qe * p_eps
    A[:, 3, 1] = 1j * Qe * p_n
    A[:, 3, 3] = 2.0 * inv_tau

    # Viscosities
    ratio_xi = max(xi / xi0, 1.0)
    eta = tp.eta_over_s * s * (ratio_xi ** tp.x_eta if tp.mode == "H" else 1.0)
    zeta_reg = tp.zeta_over_s_reg * s
    if tp.mode == "H" and tp.include_zeta_crit and not is_noncritical and tp.zeta_crit_coeff > 0.0:
        K1 = float(kawasaki_K(1.0))
        Gamma_xi = 2.0 * tp.D0_fm * xi0 / (xi ** 3) * (ratio_xi ** (3.0 - tp.z_H)) * K1
        cp_frac = cp_s_pos / max(cp_reg + cp_s_pos, 1e-12)
        zeta_crit_0 = tp.zeta_crit_coeff * (T / (4.0 * math.pi * max(Gamma_xi, 1e-8) * (xi ** 3))) * (cp_frac ** 2) * (ratio_xi ** (-tp.alpha_over_nu))
        zeta = zeta_reg + zeta_crit_0 / (1.0 + x2)
    else:
        zeta = np.full(nQ, zeta_reg, dtype=np.float64)

    L = np.zeros((nQ, 4, 4), dtype=np.complex128)
    D = np.zeros((nQ, 4, 4), dtype=np.complex128)
    c_bulk = zeta + eta / 3.0
    L[:, 2, 2] = T * (eta * Q2 + c_bulk * Qp * Qp)
    L[:, 2, 3] = T * c_bulk * Qp * Qe
    L[:, 3, 2] = L[:, 2, 3]
    L[:, 3, 3] = T * (eta * Q2 + c_bulk * Qe * Qe)
    D[:, 2:, 2:] = L[:, 2:, 2:] / W_gg

    if tp.mode == "H":
        Kx_over_x2 = np.where(
            x < 0.05,
            1.0 + x2 * (3.0 / 5.0 - x2 / 7.0),
            kawasaki_K(np.maximum(x, 0.05)) / np.maximum(x2, 1e-12),
        )
        # Exact Onsager baryon conductivity lambda_B = T * sigma_B = (T^2 n^2 / w^2) * c_p * D_B  [fm^-2]
        lam_reg = (T * T * n * n / (w * w)) * max(cp_reg + cp_s_neg, 0.0) * tp.D0_fm
        if tp.critical_slowing_down:
            lam_crit = (T * T * n * n / (w * w)) * (cp_s_pos / (1.0 + x2)) * (tp.D0_fm * xi0 / xi) * (ratio_xi ** (3.0 - tp.z_H)) * Kx_over_x2
        else:
            lam_crit = (T * T * n * n / (w * w)) * (cp_s_pos / (1.0 + x2)) * tp.D0_fm
        lam = lam_reg + lam_crit
        L11 = lam * Q2
        L[:, 1, 1] = L11
        # W_en_inv = T2_inv.T @ diag(1/W_mm, 1/W_pp) @ T2_inv; only column 1 needed for D[1, 0:2] = L11 * W_en_inv[1, 0:2]!
        inv_mm = 1.0 / W_mm
        inv_pp = 1.0 / W_pp
        wi10 = T2_inv[0, 1] * inv_mm * T2_inv[0, 0] + T2_inv[1, 1] * inv_pp * T2_inv[1, 0]
        wi11 = T2_inv[0, 1] * inv_mm * T2_inv[0, 1] + T2_inv[1, 1] * inv_pp * T2_inv[1, 1]
        D[:, 1, 0] = L11 * wi10
        D[:, 1, 1] = L11 * wi11
    elif tp.mode == "A":
        gamma_A = 0.5 * tp.Gamma0_fm_inv * (ratio_xi ** (-tp.z_A)) * (1.0 + x2)
        # D_2x2 = T2 @ diag(gamma_A, 0) @ T2_inv
        # L_2x2 = T2 @ diag(gamma_A * W_mm, 0) @ T2.T
        D[:, 0, 0] = gamma_A * T2[0, 0] * T2_inv[0, 0]
        D[:, 0, 1] = gamma_A * T2[0, 0] * T2_inv[0, 1]
        D[:, 1, 0] = gamma_A * T2[1, 0] * T2_inv[0, 0]
        D[:, 1, 1] = gamma_A * T2[1, 0] * T2_inv[0, 1]
        gW = gamma_A * W_mm
        L[:, 0, 0] = gW * eps_m * eps_m
        L[:, 0, 1] = gW * eps_m * n_m
        L[:, 1, 0] = L[:, 0, 1]
        L[:, 1, 1] = gW * n_m * n_m
    else:
        raise ValueError(f"Unknown transport mode: {tp.mode}")

    return A + D, L, W_eq


def evolve_bjorken_spectrum_fast(
    traj: Dict,
    Qs_f: np.ndarray,
    tp: TransportParams,
    tau_end: float,
    orientation: str = "eta",
    n_steps: int = 800,
    tau_sources: Optional[List[float]] = None,
    init_equilibrium: bool = True,
) -> Dict:
    """Vectorized batched (nQ, 4, 4) exact equivalent of evolve_bjorken_spectrum (~100x faster!)."""
    nQ = len(Qs_f)
    if orientation == "eta":
        Qp = np.zeros(nQ, dtype=np.float64)
        ke = Qs_f * tau_end
    elif orientation == "perp":
        Qp = Qs_f.copy()
        ke = np.zeros(nQ, dtype=np.float64)
    elif orientation == "diag":
        Qp = Qs_f * math.sqrt(2.0 / 3.0)
        ke = Qs_f * (tau_end / math.sqrt(3.0))
    else:
        raise ValueError(f"Unknown orientation: {orientation}")

    tau_i = float(traj["tau"][0])
    taus = np.linspace(tau_i, tau_end, n_steps + 1)
    I4 = np.broadcast_to(np.eye(4, dtype=np.complex128), (nQ, 4, 4)).copy()

    def _run_one(is_nc: bool):
        st0 = _interp_state_fm(traj, tau_i)
        _, _, W0 = _build_4x4_batch(tau_i, Qp, ke / tau_i, st0, tp, is_noncritical=is_nc)
        if init_equilibrium or is_nc:
            C = W0 / tau_i
        else:
            _, _, W0_nc = _build_4x4_batch(tau_i, Qp, ke / tau_i, st0, tp, is_noncritical=True)
            C = W0_nc / tau_i

        src_indices = {}
        if tau_sources is not None:
            for ts in tau_sources:
                if tau_i <= ts <= tau_end:
                    idx = int(np.argmin(np.abs(taus - ts)))
                    src_indices[float(taus[idx])] = idx
        active_GR: Dict[float, np.ndarray] = {}
        C_at_src: Dict[float, np.ndarray] = {}
        GR_nn = {ts: np.zeros((nQ, n_steps + 1), dtype=np.float64) for ts in src_indices}
        W_un = {ts: np.zeros((nQ, n_steps + 1), dtype=np.float64) for ts in src_indices}

        for ts, sidx in src_indices.items():
            if sidx == 0:
                active_GR[ts] = I4.copy()
                C_at_src[ts] = C.copy()
                GR_nn[ts][:, 0] = 1.0
                W_un[ts][:, 0] = (tau_i * C[:, 1, 1]).real

        for k in range(n_steps):
            t0, t1 = float(taus[k]), float(taus[k + 1])
            dt = t1 - t0
            tm = 0.5 * (t0 + t1)
            stm = _interp_state_fm(traj, tm)
            Mm, Lm, _ = _build_4x4_batch(tm, Qp, ke / tm, stm, tp, is_noncritical=is_nc)
            A_lhs = I4 + 0.5 * dt * Mm
            A_rhs = I4 - 0.5 * dt * Mm
            U = np.linalg.solve(A_lhs, A_rhs)
            S_tmp = np.linalg.solve(A_lhs, (2.0 * dt / tm) * Lm)
            noise = np.swapaxes(np.linalg.solve(A_lhs.conj(), np.swapaxes(S_tmp, 1, 2)), 1, 2)
            Uh = np.swapaxes(U.conj(), 1, 2)
            C = U @ C @ Uh + noise
            C = 0.5 * (C + np.swapaxes(C.conj(), 1, 2))

            for ts in list(active_GR.keys()):
                G = U @ active_GR[ts]
                active_GR[ts] = G
                GR_nn[ts][:, k + 1] = G[:, 1, 1].real
                W_un[ts][:, k + 1] = math.sqrt(t1 * ts) * (G @ C_at_src[ts])[:, 1, 1].real

            for ts, sidx in src_indices.items():
                if sidx == k + 1:
                    active_GR[ts] = I4.copy()
                    C_at_src[ts] = C.copy()
                    GR_nn[ts][:, k + 1] = 1.0
                    W_un[ts][:, k + 1] = (t1 * C[:, 1, 1]).real

        stf = _interp_state_fm(traj, tau_end)
        _, _, Wf = _build_4x4_batch(tau_end, Qp, ke / tau_end, stf, tp, is_noncritical=is_nc)
        return tau_end * C, Wf, GR_nn, W_un, stf

    Wf_full, Weq_full, GR_f, Wun_f, stf = _run_one(False)
    Wf_nc, Weq_nc, _, Wun_nc, _ = _run_one(True)

    detT = stf["eps_m"] * stf["n_p"] - stf["eps_p"] * stf["n_m"]
    dm = np.array([stf["n_p"] / detT, -stf["eps_p"] / detT], dtype=np.complex128)
    Wmm_f = np.einsum("a,qab,b->q", dm, Wf_full[:, :2, :2], dm).real
    Wmm_nc = np.einsum("a,qab,b->q", dm, Wf_nc[:, :2, :2], dm).real
    Wmm_eq = np.einsum("a,qab,b->q", dm, Weq_full[:, :2, :2], dm).real

    un_crit = {ts: Wun_f[ts] - Wun_nc[ts] for ts in Wun_f} if tau_sources is not None else None
    un_full = Wun_f if tau_sources is not None else None
    gr_out = GR_f if tau_sources is not None else None

    return {
        "Qs": Qs_f,
        "W_nn_full": Wf_full[:, 1, 1].real,
        "W_nn_nc": Wf_nc[:, 1, 1].real,
        "W_nn_crit": (Wf_full[:, 1, 1] - Wf_nc[:, 1, 1]).real,
        "W_nn_eq_full": Weq_full[:, 1, 1].real,
        "W_nn_eq_nc": Weq_nc[:, 1, 1].real,
        "W_nn_eq_crit": (Weq_full[:, 1, 1] - Weq_nc[:, 1, 1]).real,
        "W_mm_full": Wmm_f,
        "W_mm_nc": Wmm_nc,
        "W_mm_crit": Wmm_f - Wmm_nc,
        "W_mm_eq_full": Wmm_eq,
        "W_ee_crit": (Wf_full[:, 0, 0] - Wf_nc[:, 0, 0]).real,
        "W_en_crit": (Wf_full[:, 0, 1] - Wf_nc[:, 0, 1]).real,
        "unequal_W_nn_crit": un_crit,
        "unequal_W_nn_full": un_full,
        "GR_nn": gr_out,
        "taus": taus,
        "tau_end": tau_end,
        "orientation": orientation,
    }


def evolve_streamline_spectrum_fast(
    stream: Dict,
    Qs_f: np.ndarray,
    tp: TransportParams,
    tau_end: Optional[float] = None,
    n_steps: int = 400,
    tau_src: Optional[float] = None,
) -> Dict:
    """Vectorized batched (nQ, 4, 4) radial-flow streamline propagator along (Q_perp=0, Q_eta=Q_f).

    When tau_src is provided (tau_i <= tau_src <= tau_end), also computes the coupled unequal-time
    correlator W_nn(tau_end, tau_src; Q) = sqrt(V_end * V_src) * [G^R(tau_end, tau_src) C(tau_src)]_nn
    and its peak-to-freeze-out ratio for both full and coupled critical (full - nc) correlators.
    """
    nQ = len(Qs_f)
    taus_s = stream["tau"]
    tau_i = float(taus_s[0])
    tau_f = float(taus_s[-1]) if tau_end is None else min(float(tau_end), float(taus_s[-1]))
    taus = np.linspace(tau_i, tau_f, n_steps + 1)
    idx_s = int(np.argmin(np.abs(taus - tau_src))) if tau_src is not None else -1
    ut_arr = np.interp(taus, taus_s, stream["u_tau"])
    ur_arr = np.interp(taus, taus_s, stream["u_r"])
    th_arr = np.interp(taus, taus_s, stream["theta"])
    ar_arr = np.interp(taus, taus_s, stream["a_r"])
    ln_V = np.zeros(n_steps + 1)
    for k in range(n_steps):
        dt = taus[k + 1] - taus[k]
        ln_V[k + 1] = ln_V[k] + 0.5 * (th_arr[k] + th_arr[k + 1]) / (0.5 * (ut_arr[k] + ut_arr[k + 1])) * dt
    V_arr = tau_i * np.exp(ln_V)
    I4 = np.broadcast_to(np.eye(4, dtype=np.complex128), (nQ, 4, 4)).copy()

    def _run(is_nc: bool):
        st0 = _interp_state_fm(stream, tau_i)
        Qe0 = Qs_f * (tau_f / tau_i)
        _, _, W0 = _build_4x4_batch(tau_i, np.zeros(nQ), Qe0, st0, tp, is_noncritical=is_nc)
        C = W0 / V_arr[0]
        G = I4.copy()
        C_src = C.copy() if idx_s == 0 else None
        for k in range(n_steps):
            dt = float(taus[k + 1] - taus[k])
            tm = 0.5 * float(taus[k] + taus[k + 1])
            utm = 0.5 * float(ut_arr[k] + ut_arr[k + 1])
            urm = 0.5 * float(ur_arr[k] + ur_arr[k + 1])
            thm = 0.5 * float(th_arr[k] + th_arr[k + 1])
            arm = 0.5 * float(ar_arr[k] + ar_arr[k + 1])
            Vm = 0.5 * float(V_arr[k] + V_arr[k + 1])
            stm = _interp_state_fm(stream, tm)
            Qem = Qs_f * (tau_f / tm)
            # Reuse Bjorken batch then apply exact radial-flow expansion & acceleration adjustments:
            Mm, Lm, _ = _build_4x4_batch(tm, np.zeros(nQ), Qem, stm, tp, is_noncritical=is_nc)
            # Replace Bjorken expansion diagonals with radial-flow theta, theta_eta=ut/tau, theta_perp=(th-ut/tau)/2
            inv_t = 1.0 / tm
            detT = stm["eps_m"] * stm["n_p"] - stm["eps_p"] * stm["n_m"]
            p_eps = -stm["n_m"] / detT
            p_n = stm["eps_m"] / detT
            # Careful: T2_inv = [[n_p, -eps_p], [-n_m, eps_m]] / detT => row 1 is [-n_m, eps_m] / detT
            th_eta = utm * inv_t
            th_perp = max(thm - th_eta, 0.0) * 0.5
            Mm[:, 0, 0] += (thm - inv_t) * (1.0 + p_eps)
            Mm[:, 0, 1] += (thm - inv_t) * p_n
            Mm[:, 1, 1] += (thm - inv_t)
            Mm[:, 2, 2] += (thm + th_perp - inv_t)
            Mm[:, 3, 3] += (thm + th_eta - 2.0 * inv_t)
            # True radial acceleration coupling on dg_perp only.
            # On a uniform-m isentrope (dm = 0), alpha_p * w * a_r + d_r alpha = 0 identically (dm_coeff = 0).
            if abs(arm) > 1e-12:
                cs2 = max(stm["cs2"], 1e-4)
                Mm[:, 2, 0] += (stm["eps_m"] * arm / stm["w"]) * (stm["n_p"] / detT) + ((1.0 + cs2) / cs2 * arm) * p_eps
                Mm[:, 2, 1] += (stm["eps_m"] * arm / stm["w"]) * (-stm["eps_p"] / detT) + ((1.0 + cs2) / cs2 * arm) * p_n

            dtp = dt / utm
            A_lhs = I4 + 0.5 * dtp * Mm
            A_rhs = I4 - 0.5 * dtp * Mm
            U = np.linalg.solve(A_lhs, A_rhs)
            S_tmp = np.linalg.solve(A_lhs, (2.0 * dtp / Vm) * Lm)
            noise = np.swapaxes(np.linalg.solve(A_lhs.conj(), np.swapaxes(S_tmp, 1, 2)), 1, 2)
            C = U @ C @ np.swapaxes(U.conj(), 1, 2) + noise
            C = 0.5 * (C + np.swapaxes(C.conj(), 1, 2))
            if idx_s >= 0:
                if k + 1 > idx_s:
                    G = U @ G
                if k + 1 == idx_s:
                    C_src = C.copy()
        stf = _interp_state_fm(stream, tau_f)
        _, _, Wf = _build_4x4_batch(tau_f, np.zeros(nQ), Qs_f, stf, tp, is_noncritical=is_nc)
        if idx_s >= 0:
            W_un = math.sqrt(V_arr[-1] * V_arr[idx_s]) * (G @ C_src)[:, 1, 1].real
            W_src = V_arr[idx_s] * C_src[:, 1, 1].real
        else:
            W_un, W_src = None, None
        return V_arr[-1] * C, Wf, W_un, W_src

    Wf_full, Weq_full, Wun_f, Wsrc_f = _run(False)
    Wf_nc, Weq_nc, Wun_nc, Wsrc_nc = _run(True)
    out = {
        "W_nn_full": Wf_full[:, 1, 1].real,
        "W_nn_nc": Wf_nc[:, 1, 1].real,
        "W_nn_crit": (Wf_full[:, 1, 1] - Wf_nc[:, 1, 1]).real,
        "W_nn_eq_crit": (Weq_full[:, 1, 1] - Weq_nc[:, 1, 1]).real,
        "W_nn_eq_nc": Weq_nc[:, 1, 1].real,
        "V_f_over_V_i": float(V_arr[-1] / V_arr[0]),
    }
    if idx_s >= 0:
        out["tau_src_actual"] = float(taus[idx_s])
        out["sqrt_Vsrc_over_Vf"] = float(math.sqrt(V_arr[idx_s] / V_arr[-1]))
        out["W_un_nn_crit_tf_ts"] = Wun_f - Wun_nc
        out["W_un_nn_crit_ts_ts"] = Wsrc_f - Wsrc_nc
        out["mem_coupled_crit_W"] = (Wun_f - Wun_nc) / (Wsrc_f - Wsrc_nc)
        out["mem_coupled_crit_C"] = out["mem_coupled_crit_W"] * out["sqrt_Vsrc_over_Vf"]
    return out


# ---------------------------------------------------------------------------
# Pure scalar Hydro+ (2204.00639 Eq. 53) for exact Fig. 7 benchmark!
# ---------------------------------------------------------------------------
def evolve_2204_bjorken_phi(
    toy_eos,
    Qs: np.ndarray,
    D0_fm: float = 1.0,
    Gamma0_fm_inv: float = 1.0,
    mode: str = "H",
    tau_i: float = 1.0,
    T_i: float = 235.0,
    T_f: float = 140.0,
    n_steps: int = 800,
    include_redshift: bool = False,
) -> Dict:
    """Exact reproduction of Pradeep et al. 2204.00639 Section III Eq. (53).

    Evolves phi_Q(tau) / (Z T_f xi_0^2) on the Bjorken background of Toy2204EoS.
    Note: in 2204.00639 Eq. (4) & (23), phi_bar_Q = Z T xi^2 / (1 + (Q xi)^2),
    normalized by phi_bar_0^{nc} = Z T xi_0^2 -> phi_norm_bar = (xi/xi_0)^2 / (1 + (Q xi)^2).
    """
    from scipy.optimize import brentq
    # Find tau_f where T(tau_f) = T_f
    s_i = toy_eos.s(T_i)
    tau_f = tau_i * s_i / toy_eos.s(T_f)
    taus = np.linspace(tau_i, tau_f, n_steps + 1)
    Ts = np.array([toy_eos.bjorken_T(float(t), tau_i=tau_i, T_i=T_i) for t in taus])
    xis = np.array([toy_eos.xi_fm(float(T)) for T in Ts])
    xi0 = toy_eos.xi_0

    nQ = len(Qs)
    # Initial equilibrium: phi_norm = (xi_i/xi0)^2 / (1 + (Q_i xi_i)^2)
    Q0 = Qs * (tau_f / tau_i) if include_redshift else Qs
    phi = (xis[0] / xi0) ** 2 / (1.0 + (Q0 * xis[0]) ** 2)

    for k in range(n_steps):
        tm = 0.5 * (taus[k] + taus[k + 1])
        dt = taus[k + 1] - taus[k]
        Tm = 0.5 * (Ts[k] + Ts[k + 1])
        xim = toy_eos.xi_fm(float(Tm))
        Qm = Qs * (tau_f / tm) if include_redshift else Qs
        xm = Qm * xim
        phi_bar = (xim / xi0) ** 2 / (1.0 + xm * xm)
        if mode == "H":
            gam = (2.0 * D0_fm * xi0 / (xim ** 3)) * kawasaki_K(xm)
        else:
            gam = Gamma0_fm_inv * ((xi0 / xim) ** 2) * (1.0 + xm * xm)
        # Exact exponential integrator for constant-coeff step:
        em = np.exp(-gam * dt)
        phi = em * phi + (1.0 - em) * phi_bar

    phi_eq_f = (xis[-1] / xi0) ** 2 / (1.0 + (Qs * xis[-1]) ** 2)
    phi_eq_nc = 1.0 / (1.0 + (Qs * xi0) ** 2)
    return {
        "Qs": Qs,
        "tau_f": tau_f,
        "phi_norm": phi,
        "phi_eq_norm": phi_eq_f,
        "phi_nc_norm": phi_eq_nc,
    }


def compute_2204_omega_tilde(
    Qs: np.ndarray,
    phi_norm: np.ndarray,
    phi_eq_norm: np.ndarray,
    phi_nc_norm: np.ndarray,
    tau_f: float,
    T_f_MeV: float,
    m_A_MeV: float = 938.272,
    y_max: float = 1.0,
) -> Tuple[float, float]:
    """Compute tilde_omega_A = omega_A / omega_A^{nc} and tilde_omega_A^{eq} from 2204.00639 Eq. (62)."""
    T_f = T_f_MeV / HBARC
    m_A = m_A_MeV / HBARC
    # Trapezoidal integral over eta in [-4, 4] and Q in Qs (even function -> 2 * int_0^Qmax)
    etas = np.linspace(-4.0, 4.0, 201)
    ch = np.cosh(etas)
    w_eta = (ch ** (-2.5)) * np.exp(-2.0 * m_A * ch / T_f)
    # For each Q, compute int d eta w_eta * exp(-Q^2 tau_f^2 T_f / (m_A ch))
    K_Q = np.zeros_like(Qs)
    for i, Q in enumerate(Qs):
        if Q < 1e-12:
            sinc2 = y_max * y_max
        else:
            sinc2 = (math.sin(tau_f * Q * y_max) / (tau_f * Q)) ** 2
        gauss = np.exp(-(Q * Q * tau_f * tau_f * T_f) / (m_A * ch))
        K_Q[i] = sinc2 * float(np.trapezoid(w_eta * gauss, etas))
    num = float(np.trapezoid(K_Q * phi_norm, Qs))
    num_eq = float(np.trapezoid(K_Q * phi_eq_norm, Qs))
    den = float(np.trapezoid(K_Q * phi_nc_norm, Qs))
    return num / den, num_eq / den


def compute_2204_rapidity_correlator(
    Qs: np.ndarray,
    phi_norm: np.ndarray,
    phi_nc_norm: np.ndarray,
    tau_f: float,
    T_f_MeV: float,
    dys: np.ndarray,
    m_A_MeV: float = 938.272,
) -> np.ndarray:
    """Compute tilde_C_A(Delta y) = C_A(Delta y) / C_A^{nc}(0) from 2204.00639 Eqs. (57) & (60)."""
    T_f = T_f_MeV / HBARC
    m_A = m_A_MeV / HBARC
    etas = np.linspace(-4.0, 4.0, 161)
    ch = np.cosh(etas)
    w_eta = (ch ** (-2.5)) * np.exp(-2.0 * m_A * ch / T_f)
    # G(Q) = int d eta w_eta * exp(-Q^2 tau_f^2 T_f / (m_A ch))
    G_Q = np.array([
        float(np.trapezoid(w_eta * np.exp(-(Q * Q * tau_f * tau_f * T_f) / (m_A * ch)), etas))
        for Q in Qs
    ])
    den = float(np.trapezoid(G_Q * phi_nc_norm, Qs))
    out = np.zeros_like(dys)
    for j, dy in enumerate(dys):
        out[j] = float(np.trapezoid(G_Q * np.cos(Qs * tau_f * dy) * phi_norm, Qs)) / den
    return out


# ---------------------------------------------------------------------------
# 3D / 1D spatial Fourier transform of equal-time and unequal-time correlators
# ---------------------------------------------------------------------------
def inverse_fourier_3d_iso(Qs: np.ndarray, W_Q: np.ndarray, rs_fm: np.ndarray) -> np.ndarray:
    """Compute W_tilde(r) = int d^3Q/(2 pi)^3 exp(i Q.r) W(Q) = 1/(2 pi^2 r) int_0^inf Q sin(Qr) W(Q) dQ.

    Includes smooth optional Hann taper only if caller asks; here plain trapezoidal on dense grid.
    """
    out = np.zeros_like(rs_fm, dtype=np.float64)
    for i, r in enumerate(rs_fm):
        if r < 1e-10:
            out[i] = float(np.trapezoid(Qs * Qs * W_Q, Qs)) / (2.0 * math.pi * math.pi)
        else:
            out[i] = float(np.trapezoid(Qs * np.sin(Qs * r) * W_Q, Qs)) / (2.0 * math.pi * math.pi * r)
    return out


def inverse_fourier_1d_eta(Qs: np.ndarray, W_Q: np.ndarray, tau_f: float, d_etas: np.ndarray) -> np.ndarray:
    """1D longitudinal correlator G(Delta_eta) = 1/(pi) int_0^inf cos(Q tau_f Delta_eta) W(Q) dQ."""
    return np.array([
        float(np.trapezoid(np.cos(Qs * tau_f * de) * W_Q, Qs)) / math.pi
        for de in d_etas
    ])


# ---------------------------------------------------------------------------
# Exact 1+1D Boost-Invariant Azimuthally Symmetric Relativistic Hydro Solver
# (Conservative Kurganov-Tadmor / Rusanov finite volume in (tau, r))
# ---------------------------------------------------------------------------
class RadialHydro1p1D:
    """Ideal boost-invariant azimuthally symmetric 1+1D relativistic hydrodynamics
    with arbitrary QCD+Ising EoS P(T, mu_B)!

    Conservative variables (per unit coordinate area r d r d eta):
      U = (r tau T^{tau tau},  r tau T^{tau r},  r tau J^{tau})
    Wait: easier to store density variables q = (tau T^{tau tau}, tau T^{tau r}, tau J^{tau}):
      d_tau q + (1/r) d_r (r F(q)) = S(q)
    where:
      q0 = tau * (w gamma^2 - P),  q1 = tau * w gamma^2 v_r,  q2 = tau * n gamma,
      F0 = q1,  F1 = tau * (w gamma^2 v_r^2 + P),  F2 = tau * n gamma v_r,
      S0 = -(w gamma^2 v_r^2 * 0 + P),  S1 = tau * P / r,  S2 = 0!
    Wait: DOUBLE-CHECK geometric source terms of d_mu (sqrt(-g) T^{mu nu}) + sqrt(-g) Gamma^nu_{mu lam} T^{mu lam} = 0!
    Metric: ds^2 = d tau^2 - dr^2 - r^2 d phi^2 - tau^2 d eta^2, sqrt(-g) = r tau!
    Nonzero Christoffel symbols:
      Gamma^tau_{eta eta} = tau,  Gamma^eta_{tau eta} = 1/tau,
      Gamma^r_{phi phi} = -r,     Gamma^phi_{r phi} = 1/r.
    Therefore:
      nu = tau: d_tau (r tau T^{tt}) + d_r (r tau T^{tr}) + r tau * tau * T^{ee} = 0.
                Since T^{ee} = P / tau^2: source is -r * P -> for q0 = tau T^{tt}: S0 = -P!
      nu = r:   d_tau (r tau T^{tr}) + d_r (r tau T^{rr}) - r tau * r * T^{pp} = 0.
                Since T^{pp} = P / r^2: source is +tau * P -> for q1 = tau T^{tr}: (1/r) d_r(r F1) = +P/r * tau => S1 = tau * P / r!
      J^mu:     d_tau (r tau J^t) + d_r (r tau J^r) = 0 => S2 = 0!
    CHECK Bjorken limit (v_r=0, d_r=0):
      d_tau (tau eps) = -P  <=> d_tau eps = -(eps + P)/tau!  EXACT!
      d_tau (tau n) = 0     <=> d_tau n = -n/tau!            EXACT!
      d_r P = 0 => d_tau (tau*0) + (tau P)/r - tau P/r = 0!  EXACT!
    """

    def __init__(self, eos, r_max: float = 16.0, Nr: int = 200, cfl: float = 0.35):
        self.eos = eos
        self.r_max = r_max
        self.Nr = Nr
        self.dr = r_max / Nr
        self.r = (np.arange(Nr) + 0.5) * self.dr
        self.cfl = cfl
        self._build_eos_table()

    def _build_eos_table(self, T_min: float = 35.0, T_max: float = 320.0, mu_min: float = 0.0, mu_max: float = 900.0):
        """Precompute fast bilinear/interpolator tables (T, mu) -> (eps, n, P, cs2) for prim recovery."""
        # Actually for ideal hydro with fixed initial s/n = m0 (isentropic!), P = P(eps) and n = n(eps) is 1D!!
        # Wait: even more general, support variable (eps, n) using a 2D RegularGridInterpolator!
        from scipy.interpolate import RegularGridInterpolator
        # Wait: 1D isentropic check first — if initial condition has uniform m = s/n, then ideal hydro
        # keeps m = s/n = const EVERYWHERE in spacetime! We store 2D (eps, n) OR 1D(eps) for exact speed & stability.
        # Build 2D table only if needed; here build fast 1D isentropic table on demand in solve().
        pass

    def _build_isentropic_table(self, m_target: float, T_min: float = 35.0, T_max: float = 320.0,
                                mu_guess_mid: float = 550.0, nT: int = 220):
        from scipy.interpolate import CubicSpline
        Ts = np.linspace(T_min, T_max, nT)
        # Solve from middle outwards so mu_guess tracks smoothly
        mus = np.zeros(nT)
        eps_a = np.zeros(nT)
        n_a = np.zeros(nT)
        P_a = np.zeros(nT)
        cs2_a = np.zeros(nT)
        s_a = np.zeros(nT)

        i_mid = nT // 2
        mu_g = mu_guess_mid
        for idx in list(range(i_mid, nT)) + list(range(i_mid - 1, -1, -1)):
            if idx == i_mid - 1:
                mu_g = mus[i_mid]
            T = float(Ts[idx])
            try:
                mu = self.eos.solve_mu_for_m(T, m_target, mu_guess=mu_g, mu_min=0.5, mu_max=950.0)
            except Exception:
                mu = mu_g
            st = self.eos.state(T, mu)
            mus[idx] = mu
            eps_a[idx] = st["eps"]
            n_a[idx] = st["n"]
            P_a[idx] = st["P"]
            cs2_a[idx] = max(min(st["cs2"], 0.99), 0.01)
            s_a[idx] = st["s"]
            mu_g = mu

        # Sort by eps (monotonically increasing with T when thermodynamically stable!)
        order = np.argsort(eps_a)
        eps_s = eps_a[order]
        # Ensure strictly increasing
        mask = np.concatenate([[True], np.diff(eps_s) > 1e-8])
        eps_s = eps_s[mask]
        P_s = P_a[order][mask]
        T_s = Ts[order][mask]
        mu_s = mus[order][mask]
        n_s = n_a[order][mask]
        s_s = s_a[order][mask]
        cs2_s = cs2_a[order][mask]

        # Smooth, thermodynamically consistent barotropic tail below T_min (keeps s/n = m_target EXACT
        # and prevents outer background cells from clamping on eps_min and injecting artificial baryon number!)
        # For P = c_bar * eps with c_bar = P_0 / eps_0:
        #   w = (1 + c_bar) * eps,  n, s ~ eps^(1/(1+c_bar)),  T, mu ~ eps^(c_bar/(1+c_bar)).
        e0 = float(eps_s[0])
        p0 = max(float(P_s[0]), 1e-8)
        c_bar = max(min(p0 / e0, 0.33), 0.02)
        eps_tail = np.geomspace(1e-3 * e0, e0, 65)[:-1]
        fac = eps_tail / e0
        P_tail = p0 * fac
        ns_fac = fac ** (1.0 / (1.0 + c_bar))
        Tm_fac = fac ** (c_bar / (1.0 + c_bar))
        n_tail = float(n_s[0]) * ns_fac
        s_tail = float(s_s[0]) * ns_fac
        T_tail = float(T_s[0]) * Tm_fac
        mu_tail = float(mu_s[0]) * Tm_fac
        cs2_tail = np.full_like(eps_tail, c_bar)

        eps_s = np.concatenate([eps_tail, eps_s])
        P_s = np.concatenate([P_tail, P_s])
        T_s = np.concatenate([T_tail, T_s])
        mu_s = np.concatenate([mu_tail, mu_s])
        n_s = np.concatenate([n_tail, n_s])
        s_s = np.concatenate([s_tail, s_s])
        cs2_s = np.concatenate([cs2_tail, cs2_s])

        return {
            "eps_min": float(eps_s[0]), "eps_max": float(eps_s[-1]),
            "eps_grid": eps_s,
            "P_of_eps": P_s,
            "T_of_eps": T_s,
            "mu_of_eps": mu_s,
            "n_of_eps": n_s,
            "s_of_eps": s_s,
            "cs2_of_eps": cs2_s,
            "m_target": m_target,
            "tail_T_join": float(T_s[len(eps_tail)]),
        }

    def _eos_lookup(self, tab: Dict, eps: np.ndarray):
        eg = tab["eps_grid"]
        ec = np.clip(eps, eg[0], eg[-1])
        P = np.interp(ec, eg, tab["P_of_eps"])
        cs2 = np.interp(ec, eg, tab["cs2_of_eps"])
        T = np.interp(ec, eg, tab["T_of_eps"])
        mu = np.interp(ec, eg, tab["mu_of_eps"])
        n = np.interp(ec, eg, tab["n_of_eps"])
        return P, cs2, T, mu, n

    def _cons_to_prim(self, q0: np.ndarray, q1: np.ndarray, tau: float, tab: Dict):
        """Recover (eps, vr, P, cs2, T, mu, n) from (q0 = tau T^{tt}, q1 = tau T^{tr})."""
        M0 = np.maximum(q0 / tau, 1e-6)
        M1 = q1 / tau
        # Guarantee |M1| < M0
        cap = 0.9999 * M0
        M1 = np.clip(M1, -cap, cap)
        # Fixed-point / Newton iteration on vr = M1 / (M0 + P(eps)), eps = M0 - M1 * vr:
        eps = M0.copy()
        for _ in range(10):
            P, cs2, _, _, _ = self._eos_lookup(tab, eps)
            vr = M1 / np.maximum(M0 + P, 1e-8)
            vr = np.clip(vr, -0.995, 0.995)
            eps_new = np.maximum(M0 - M1 * vr, tab["eps_min"])
            if float(np.max(np.abs(eps_new - eps) / np.maximum(eps, 1e-6))) < 1e-9:
                eps = eps_new
                break
            eps = eps_new
        P, cs2, T, mu, n = self._eos_lookup(tab, eps)
        vr = np.clip(M1 / np.maximum(M0 + P, 1e-8), -0.995, 0.995)
        return eps, vr, P, cs2, T, mu, n

    @staticmethod
    def _minmod(a: np.ndarray, b: np.ndarray) -> np.ndarray:
        s = 0.5 * (np.sign(a) + np.sign(b))
        return s * np.minimum(np.abs(a), np.abs(b))

    def _rhs(self, q0: np.ndarray, q1: np.ndarray, tau: float, tab: Dict) -> Tuple[np.ndarray, np.ndarray]:
        Nr, dr, r = self.Nr, self.dr, self.r
        # Ghost cells: reflective symmetry at r=0 (q0 even, q1 odd); zero-gradient outflow at r=r_max
        q0_g = np.empty(Nr + 4); q1_g = np.empty(Nr + 4)
        q0_g[2:-2] = q0; q1_g[2:-2] = q1
        q0_g[1] = q0[0]; q0_g[0] = q0[1]
        q1_g[1] = -q1[0]; q1_g[0] = -q1[1]
        q0_g[-2] = q0[-1]; q0_g[-1] = q0[-1]
        q1_g[-2] = q1[-1]; q1_g[-1] = q1[-1]

        # MUSCL minmod linear reconstruction on interfaces i+1/2 (Nr+1 interfaces)
        dq0 = self._minmod(q0_g[2:-1] - q0_g[1:-2], q0_g[3:] - q0_g[2:-1])  # len Nr+1? check: 2:-1 is len Nr+1
        dq1 = self._minmod(q1_g[2:-1] - q1_g[1:-2], q1_g[3:] - q1_g[2:-1])
        # Cell i+1/2 left state from cell i (indices 1..Nr+1 in padded = cells -1..Nr-1)
        # Wait: simpler & zero off-by-one: slopes for ALL interior+1 ghost cells (indices 1..Nr+2, len Nr+2)
        s0 = self._minmod(q0_g[1:-1] - q0_g[:-2], q0_g[2:] - q0_g[1:-1])  # len Nr+2, corresponds to padded 1..Nr+2
        s1 = self._minmod(q1_g[1:-1] - q1_g[:-2], q1_g[2:] - q1_g[1:-1])
        # Interfaces j = 0..Nr lie between padded j+1 and j+2 (i.e. s index j and j+1)
        q0L = q0_g[1:Nr + 2] + 0.5 * s0[:Nr + 1]
        q0R = q0_g[2:Nr + 3] - 0.5 * s0[1:Nr + 2]
        q1L = q1_g[1:Nr + 2] + 0.5 * s1[:Nr + 1]
        q1R = q1_g[2:Nr + 3] - 0.5 * s1[1:Nr + 2]

        _, vrL, PL, cs2L, _, _, _ = self._cons_to_prim(q0L, q1L, tau, tab)
        _, vrR, PR, cs2R, _, _, _ = self._cons_to_prim(q0R, q1R, tau, tab)

        F0L = q1L
        F1L = q1L * vrL + tau * PL
        F0R = q1R
        F1R = q1R * vrR + tau * PR

        # Relativistic characteristic wave speeds: (vr +- cs) / (1 +- vr*cs)
        csL = np.sqrt(cs2L); csR = np.sqrt(cs2R)
        aL = np.maximum(np.abs((vrL + csL) / (1.0 + vrL * csL)), np.abs((vrL - csL) / (1.0 - vrL * csL)))
        aR = np.maximum(np.abs((vrR + csR) / (1.0 + vrR * csR)), np.abs((vrR - csR) / (1.0 - vrR * csR)))
        a = np.maximum(aL, aR)

        # Kurganov-Tadmor numerical flux at r_face = j * dr
        F0_f = 0.5 * (F0L + F0R) - 0.5 * a * (q0R - q0L)
        F1_f = 0.5 * (F1L + F1R) - 0.5 * a * (q1R - q1L)
        # Exact zero mass/energy flux at r=0:
        F0_f[0] = 0.0

        r_f = np.arange(Nr + 1) * dr
        # Finite-volume cylindrical divergence: (r_{i+1/2} F_{i+1/2} - r_{i-1/2} F_{i-1/2}) / (r_i * dr)
        divF0 = (r_f[1:] * F0_f[1:] - r_f[:-1] * F0_f[:-1]) / (r * dr)
        divF1 = (r_f[1:] * F1_f[1:] - r_f[:-1] * F1_f[:-1]) / (r * dr)

        _, _, P_c, _, _, _, _ = self._cons_to_prim(q0, q1, tau, tab)
        rhs0 = -divF0 - P_c
        rhs1 = -divF1 + tau * P_c / r
        return rhs0, rhs1

    def solve(
        self,
        tau_i: float,
        tau_f_max: float,
        T_center_i: float,
        m_target: float,
        mu_guess_i: float = 550.0,
        R_WS: float = 6.38,
        a_WS: float = 0.535,
        T_bg: float = 80.0,
        T_min: float = 78.0,
        dtau: float = 0.02,
        save_every: int = 5,
    ) -> Dict:
        """Evolve Glauber/Woods-Saxon initial temperature profile (zero initial vr) on isentrope m_target."""
        tab = self._build_isentropic_table(m_target, T_min=T_min, T_max=max(200.0, T_center_i + 20.0),
                                           mu_guess_mid=mu_guess_i)
        # Smooth Woods-Saxon nuclear-thickness energy density profile:
        ws = 1.0 / (1.0 + np.exp((self.r - R_WS) / a_WS))
        ws0 = 1.0 / (1.0 + math.exp(-R_WS / a_WS))
        prof = ws / ws0
        # Map center T to eps_center and background T_bg to eps_bg
        eps_c = float(np.interp(T_center_i, tab["T_of_eps"], tab["eps_grid"]))
        eps_bg = float(np.interp(T_bg, tab["T_of_eps"], tab["eps_grid"]))
        eps0 = eps_bg + (eps_c - eps_bg) * prof
        q0 = tau_i * eps0
        q1 = np.zeros_like(q0)

        n_steps = int(round((tau_f_max - tau_i) / dtau))
        dt = (tau_f_max - tau_i) / n_steps

        taus_s = [tau_i]
        T_s = []
        mu_s = []
        vr_s = []
        eps_s = []
        _, vr_c, _, _, T_c, mu_c, n_c = self._cons_to_prim(q0, q1, tau_i, tab)
        T_s.append(T_c); mu_s.append(mu_c); vr_s.append(vr_c); eps_s.append(eps0)
        gam_c = 1.0 / np.sqrt(1.0 - vr_c * vr_c)
        NB_s = [float(2.0 * math.pi * tau_i * np.sum(self.r * n_c * gam_c) * self.dr)]
        floor_hits = 0

        tau = tau_i
        for k in range(1, n_steps + 1):
            # SSP-RK2 (Heun)
            r0a, r1a = self._rhs(q0, q1, tau, tab)
            q0_1_raw = q0 + dt * r0a
            q0_1 = np.maximum(q0_1_raw, (tau + dt) * tab["eps_min"])
            q1_1 = q1 + dt * r1a
            r0b, r1b = self._rhs(q0_1, q1_1, tau + dt, tab)
            q0_raw = 0.5 * (q0 + q0_1 + dt * r0b)
            floor_hits += int(np.sum(q0_raw < (tau + dt) * tab["eps_min"]))
            q0 = np.maximum(q0_raw, (tau + dt) * tab["eps_min"])
            q1 = 0.5 * (q1 + q1_1 + dt * r1b)
            tau = tau_i + k * dt
            if k % save_every == 0 or k == n_steps:
                eps_c, vr_c, _, _, T_c, mu_c, n_c = self._cons_to_prim(q0, q1, tau, tab)
                gam_c = 1.0 / np.sqrt(1.0 - vr_c * vr_c)
                NB_s.append(float(2.0 * math.pi * tau * np.sum(self.r * n_c * gam_c) * self.dr))
                taus_s.append(tau)
                T_s.append(T_c); mu_s.append(mu_c); vr_s.append(vr_c); eps_s.append(eps_c)

        NB_arr = np.array(NB_s)
        return {
            "tau": np.array(taus_s),
            "r": self.r.copy(),
            "T": np.array(T_s),
            "mu": np.array(mu_s),
            "vr": np.array(vr_s),
            "eps": np.array(eps_s),
            "N_B": NB_arr,
            "N_B_rel_drift": float(np.max(np.abs(NB_arr - NB_arr[0])) / NB_arr[0]),
            "floor_hits": floor_hits,
            "m_target": m_target,
            "tab": tab,
            "Nr": self.Nr,
            "dtau": dt,
        }


def extract_radial_streamline(hydro: Dict, r_i: float, eos, T_stop: float = 75.0) -> Dict:
    """Trace Lagrangian fluid-cell trajectory dr/dtau = v_r(tau, r) and compute exact expansion rate theta."""
    from scipy.interpolate import RegularGridInterpolator
    taus_h = hydro["tau"]
    rs_h = hydro["r"]
    vr_itp = RegularGridInterpolator((taus_h, rs_h), hydro["vr"], bounds_error=False, fill_value=None)
    T_itp = RegularGridInterpolator((taus_h, rs_h), hydro["T"], bounds_error=False, fill_value=None)
    mu_itp = RegularGridInterpolator((taus_h, rs_h), hydro["mu"], bounds_error=False, fill_value=None)

    # Integrate dr/dtau = vr(tau, r) with RK2
    tau_fine = np.linspace(taus_h[0], taus_h[-1], 401)
    r_cur = r_i
    taus_l, rs_l, vrs_l, Ts_l, mus_l, ths_l, ars_l, ut_l, ur_l = [], [], [], [], [], [], [], [], []
    for k in range(len(tau_fine)):
        t = float(tau_fine[k])
        T_val = float(T_itp((t, max(r_cur, rs_h[0]))))
        mu_val = float(mu_itp((t, max(r_cur, rs_h[0]))))
        vr_val = 0.0 if r_cur <= 1e-6 else float(vr_itp((t, min(max(r_cur, rs_h[0]), rs_h[-1]))))
        vr_val = max(min(vr_val, 0.99), -0.99)
        gam = 1.0 / math.sqrt(1.0 - vr_val * vr_val)
        ut = gam
        ur = gam * vr_val

        # Finite-difference expansion rate theta = (1/tau) d_tau(tau u^tau) + (1/r) d_r(r u^r)
        eps_t = 0.02
        eps_r = max(0.15, rs_h[1] - rs_h[0])
        tp_ = min(t + eps_t, taus_h[-1]); tm_ = max(t - eps_t, taus_h[0])
        vr_tp = 0.0 if r_cur <= 1e-6 else float(vr_itp((tp_, min(max(r_cur, rs_h[0]), rs_h[-1]))))
        vr_tm = 0.0 if r_cur <= 1e-6 else float(vr_itp((tm_, min(max(r_cur, rs_h[0]), rs_h[-1]))))
        dut_dt = (1.0 / math.sqrt(1.0 - vr_tp**2) - 1.0 / math.sqrt(1.0 - vr_tm**2)) / max(tp_ - tm_, 1e-6)
        rp_ = min(r_cur + eps_r, rs_h[-1]); rm_ = max(r_cur - eps_r, 0.0)
        vr_rp = float(vr_itp((t, max(rp_, rs_h[0]))))
        vr_rm = 0.0 if rm_ <= 1e-6 else float(vr_itp((t, max(rm_, rs_h[0]))))
        ur_rp = vr_rp / math.sqrt(1.0 - vr_rp**2)
        ur_rm = vr_rm / math.sqrt(1.0 - vr_rm**2)
        dur_dr = (ur_rp - ur_rm) / max(rp_ - rm_, 1e-6)
        azim = (ur / r_cur) if r_cur > 0.1 else dur_dr  # L'Hopital as r -> 0!
        theta = dut_dt + ut / t + dur_dr + azim

        # Radial acceleration a_r = u^tau d_tau u^r + u^r d_r u^r
        dur_dt = (vr_tp / math.sqrt(1.0 - vr_tp**2) - vr_tm / math.sqrt(1.0 - vr_tm**2)) / max(tp_ - tm_, 1e-6)
        a_r = ut * dur_dt + ur * dur_dr

        taus_l.append(t); rs_l.append(r_cur); vrs_l.append(vr_val)
        Ts_l.append(T_val); mus_l.append(mu_val); ths_l.append(theta)
        ars_l.append(a_r); ut_l.append(ut); ur_l.append(ur)

        if T_val < T_stop and k > 2:
            break
        if k < len(tau_fine) - 1:
            dt = float(tau_fine[k + 1] - tau_fine[k])
            r_mid = max(0.0, r_cur + 0.5 * dt * vr_val)
            vr_mid = 0.0 if r_mid <= 1e-6 else float(vr_itp((t + 0.5 * dt, min(max(r_mid, rs_h[0]), rs_h[-1]))))
            r_cur = max(0.0, min(r_cur + dt * vr_mid, rs_h[-1] - 0.1))

    states_MeV = [eos.state(T, mu) for T, mu in zip(Ts_l, mus_l)]
    states_fm = [_to_fm_units(s) for s in states_MeV]
    return {
        "tau": np.array(taus_l),
        "r": np.array(rs_l),
        "vr": np.array(vrs_l),
        "u_tau": np.array(ut_l),
        "u_r": np.array(ur_l),
        "theta": np.array(ths_l),
        "a_r": np.array(ars_l),
        "T": np.array(Ts_l),
        "mu": np.array(mus_l),
        "states_MeV": states_MeV,
        "states_fm": states_fm,
        "xi_max_fm": float(max(s["xi_fm"] for s in states_MeV)),
        "r_i": r_i,
        "r_f": float(rs_l[-1]),
        "tau_f": float(taus_l[-1]),
    }


def evolve_streamline_mode(
    stream: Dict,
    Q_perp_f: float,
    Q_eta_f: float,
    tp: TransportParams,
    tau_end: Optional[float] = None,
    n_steps: int = 400,
    is_noncritical: bool = False,
) -> Dict:
    """Evolve 4x4 covariance along a 1+1D radial-flow streamline with exact LRF wavevector redshifting!"""
    taus_s = stream["tau"]
    tau_i = float(taus_s[0])
    tau_f = float(taus_s[-1]) if tau_end is None else min(float(tau_end), float(taus_s[-1]))
    taus = np.linspace(tau_i, tau_f, n_steps + 1)

    ut_arr = np.interp(taus, taus_s, stream["u_tau"])
    ur_arr = np.interp(taus, taus_s, stream["u_r"])
    th_arr = np.interp(taus, taus_s, stream["theta"])
    ar_arr = np.interp(taus, taus_s, stream["a_r"])
    r_arr = np.interp(taus, taus_s, stream["r"])

    # Exact LRF wavevector evolution backward from tau_f:
    #   Q_eta(tau) = Q_eta_f * tau_f / tau
    #   Q_perp(tau) = Q_perp_f * sqrt(r_f/r * ...) -> use comoving stretching exp(int (th - ut/tau)/2 dtau_proper)
    #   For r_i = 0, exact cylindrical symmetry gives Q_perp(tau) = Q_perp_f * exp(int_tau^{tau_f} (th - ut/tau')/(2 ut) dtau')
    ln_Qp_rel = np.zeros(n_steps + 1)
    for k in range(n_steps - 1, -1, -1):
        dt = taus[k + 1] - taus[k]
        thm = 0.5 * (th_arr[k] + th_arr[k + 1])
        utm = 0.5 * (ut_arr[k] + ut_arr[k + 1])
        tm = 0.5 * (taus[k] + taus[k + 1])
        # d(ln Q_perp) / dtau = -(th - ut/tau) / (2 * ut)
        ln_Qp_rel[k] = ln_Qp_rel[k + 1] + 0.5 * (thm - utm / tm) / utm * dt
    Qp_arr = Q_perp_f * np.exp(ln_Qp_rel)
    Qe_arr = Q_eta_f * (tau_f / taus)

    # Proper-time volume factor V_rel(tau) = exp(int_{tau_i}^tau (th / ut) dtau')
    # Check Bjorken (th=1/tau, ut=1): V_rel = tau / tau_i!
    ln_V = np.zeros(n_steps + 1)
    for k in range(n_steps):
        dt = taus[k + 1] - taus[k]
        thm = 0.5 * (th_arr[k] + th_arr[k + 1])
        utm = 0.5 * (ut_arr[k] + ut_arr[k + 1])
        ln_V[k + 1] = ln_V[k] + (thm / utm) * dt
    V_arr = tau_i * np.exp(ln_V)

    st0 = _interp_state_fm(stream, tau_i)
    _, _, W0, _ = build_4x4_system(
        tau_i, float(Qp_arr[0]), float(Qe_arr[0]), st0, tp,
        theta_exp=float(th_arr[0]), u_tau=float(ut_arr[0]), u_r=float(ur_arr[0]),
        a_r=float(ar_arr[0]), is_noncritical=is_noncritical,
    )
    C = W0 / V_arr[0]
    I4 = np.eye(4, dtype=np.complex128)
    W_nn_hist = np.zeros(n_steps + 1)
    W_nn_eq_hist = np.zeros(n_steps + 1)
    W_nn_hist[0] = float((V_arr[0] * C[1, 1]).real)
    W_nn_eq_hist[0] = float(W0[1, 1].real)

    for k in range(n_steps):
        dt = taus[k + 1] - taus[k]
        tm = 0.5 * (taus[k] + taus[k + 1])
        utm = 0.5 * (ut_arr[k] + ut_arr[k + 1])
        urm = 0.5 * (ur_arr[k] + ur_arr[k + 1])
        thm = 0.5 * (th_arr[k] + th_arr[k + 1])
        arm = 0.5 * (ar_arr[k] + ar_arr[k + 1])
        Vm = 0.5 * (V_arr[k] + V_arr[k + 1])
        stm = _interp_state_fm(stream, tm)
        Mm, Lm, _, _ = build_4x4_system(
            tm, float(0.5 * (Qp_arr[k] + Qp_arr[k + 1])), float(0.5 * (Qe_arr[k] + Qe_arr[k + 1])),
            stm, tp, theta_exp=thm, u_tau=utm, u_r=urm, a_r=arm, is_noncritical=is_noncritical,
        )
        # Convert d/d(tau_proper) to d/dtau: divide by u_tau!
        dtau_prop = dt / utm
        A_lhs = I4 + 0.5 * dtau_prop * Mm
        A_rhs = I4 - 0.5 * dtau_prop * Mm
        U = np.linalg.solve(A_lhs, A_rhs)
        S_tmp = np.linalg.solve(A_lhs, (2.0 * dtau_prop / Vm) * Lm)
        noise_term = np.linalg.solve(A_lhs.conj(), S_tmp.T).T
        C = U @ C @ U.conj().T + noise_term
        C = 0.5 * (C + C.conj().T)

        st1 = _interp_state_fm(stream, taus[k + 1])
        _, _, W1, _ = build_4x4_system(
            taus[k + 1], float(Qp_arr[k + 1]), float(Qe_arr[k + 1]),
            st1, tp, theta_exp=float(th_arr[k + 1]), u_tau=float(ut_arr[k + 1]),
            u_r=float(ur_arr[k + 1]), a_r=float(ar_arr[k + 1]), is_noncritical=is_noncritical,
        )
        W_nn_hist[k + 1] = float((V_arr[k + 1] * C[1, 1]).real)
        W_nn_eq_hist[k + 1] = float(W1[1, 1].real)

    return {
        "taus": taus,
        "V_arr": V_arr,
        "W_f": V_arr[-1] * C,
        "W_eq_f": W1,
        "W_nn_hist": W_nn_hist,
        "W_nn_eq_hist": W_nn_eq_hist,
    }
