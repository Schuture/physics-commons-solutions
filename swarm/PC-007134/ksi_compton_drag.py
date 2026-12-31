#!/usr/bin/env python3
"""
PC-007134 Part 1: Directional Compton-drag Kruskal-Schwarzschild Instability (KSI)
in an inhomogeneous relativistic pair Harris current sheet.

Solves the exact weak-drag linearized relativistic MHD quadratic eigenvalue problem
for a smooth Harris sheet B_0(y) = B_0 tanh(y / Delta_cs) z_hat,
n_0(y) = n_bg + n_cs sech^2(y / Delta_cs), illuminated from one side (+y -> -y)
by either a collimated photon beam or a uniform hemispherical accretion disk.

Key physics included:
  1. Exact covariant Compton 4-force K^mu averaged over a Maxwell-Juttner pair plasma
     (yielding static downward force F_rad(y), anisotropic linear velocity drag
     nu_x(y), nu_y(y), and exact radiative cooling power P_cool(y) from the same
     4-force via exact numerical quadrature + finite differences).
  2. Exact Klein-Nishina cross-section ratios R_tot(x'), R_M(x'), and R_cool(x') =
     R_M(x') - R_E(x') for monochromatic external photon energy x_0 = eps_ext / (m_e c^2),
     verified to <1e-15 against explicit lab-frame Lorentz-boosted scattering and to
     <5e-6 against the exact Jones (1965)/Moderski (2005) KN cooling formula.
  3. Slab optical-depth attenuation exp(-tau(y)) AND exact linearized ray-traced
     opacity perturbation delta_Phi(y) = +Phi_0(y) int_y^inf xi_y(y') kappa_0'(y') dy'.
  4. Optional magnetic tension stabilization at finite k_z (k_|| != 0).
  5. Radiative-cooling diagnostics (constant-volume Gamma_cool,V = P_cool/e_th,
     isobaric temperature/thinning rate Gamma_{Theta,P} = P_cool/(m_e c^2 Theta dG/dTheta),
     reconnection heating budget P_cool/P_rec, exact sheet-wing synchrotron compactness
     ell_{B,Delta} = (1/2) Theta_nom tau_T with <U_B>_sheet = U_{B,0}/3, and Field
     isobaric thermal stability), PLUS:
       (a) Coupled time-dependent quasi-static isobaric radiative cooling, sheet thinning,
           and cumulative KSI e-folding integration N_e = int gamma_KSI(t) dt;
       (b) Coupled 3-field linearized thermal-radiative KSI eigenproblem
           (xi_y, s*xi_y, delta_Theta_L/Theta_0) for thermally balanced heated sheets
           with exact magnetosonic isobaric compressibility chi = p_th/(p_th+B_0^2/4pi);
       (c) 1D nonlinear Lagrangian radiative-MHD collapse simulation (conserving cell
           mass and magnetic flux identically) benchmarking asymmetric +y/-y cooling,
           core pinching, dynamic magnetic compression vs radiative self-quenching,
           and instantaneous Chebyshev KSI amplification N_e(1 R/c).
  6. Exact verification against Groger, Hakobyan & Sironi (2024, arXiv:2412.09541)
     Eq. (1) top-hat dispersion relation and analytic uniform-g Harris limit.

Assumption note:
  The linear Chebyshev QEP holds the background Harris temperature profile Theta_0(y)
  fixed (valid only when Gamma_cool / gamma_KSI << 1 or an external/dissipation heating
  source balances inverse Compton cooling). All sweeps therefore report exact
  cooling-to-growth ratios and coupled isobaric-cooling e-foldings to delimit where
  hot-sheet KSI can operate before radiative cooling and thinning dominate.

Units:
  Lengths in Delta_cs (or d_0 = c/w_p0 where stated), velocities in c,
  time in Delta_cs / c, energy densities in n_bg m_e c^2.
"""

from __future__ import annotations

import json
import math
import os
from pathlib import Path
from typing import Dict, Tuple

import numpy as np
from scipy import integrate, interpolate, linalg, special

OUT_DIR = Path(__file__).resolve().parent / "data"


# ---------------------------------------------------------------------------
# 1. Exact Maxwell-Juttner thermodynamics & covariant Compton drag moments
# ---------------------------------------------------------------------------

def juttner_gamma_eff(theta: float) -> float:
    """Exact adiabatic index Gamma(Theta) for a 3D Maxwell-Juttner pair gas
    (Synge 1957: h/(n m c^2) = K_3(1/Theta)/K_2(1/Theta) = G(Theta))."""
    if theta < 1e-4:
        return 5.0 / 3.0
    if theta > 1e3:
        return 4.0 / 3.0
    x = 1.0 / theta
    # Use exponentially scaled Bessel functions to prevent under/overflow
    k2 = special.kve(2, x)
    k3 = special.kve(3, x)
    G = k3 / k2
    # Internal energy per rest mass: e = G - 1 - Theta; dG/dTheta = G'
    # Exact c_p/c_v = (dG/dTheta) / (dG/dTheta - 1)
    # Using exact identity d/dx(K_3/K_2) = -1 + (K_3/K_2)^2 - 5/x (K_3/K_2)
    dG_dTheta = (1.0 - G * G + 5.0 * theta * G) / (theta * theta)
    # Note: K_3'/K_2 - K_3 K_2'/K_2^2 with K_3' = -K_2 - 3/x K_3, K_2' = -K_3 + 2/x K_2
    # gives dG/dx = -1 + G^2 - (5/x) G; dG/dTheta = -x^2 dG/dx = x^2 (1 - G^2 + 5 G/x)
    # Check: Theta->0, G = 1 + 5/2 Theta + 15/8 Theta^2 -> dG/dTheta = 5/2 -> Gamma = 5/3.
    # Theta->inf, G = 4 Theta + 1/(2 Theta) -> dG/dTheta = 4 -> Gamma = 4/3.
    return float(dG_dTheta / (dG_dTheta - 1.0))


def juttner_enthalpy_per_mc2(theta: float) -> float:
    """Exact enthalpy per particle h / (n m_e c^2) = K_3(1/Theta)/K_2(1/Theta)."""
    if theta < 1e-4:
        return 1.0 + 2.5 * theta + 1.875 * theta * theta
    if theta > 1e3:
        return 4.0 * theta + 0.5 / theta
    x = 1.0 / theta
    return float(special.kve(3, x) / special.kve(2, x))


def juttner_dG_dTheta(theta: float) -> float:
    """Exact derivative dG/dTheta of Synge-Juttner enthalpy per rest mass
    G(Theta) = K_3(1/Theta)/K_2(1/Theta). Note c_p / k_B = dG/dTheta."""
    if theta < 1e-4:
        return 2.5 + 3.75 * theta
    if theta > 1e3:
        return 4.0 - 0.5 / (theta * theta)
    G = juttner_enthalpy_per_mc2(theta)
    return float((1.0 - G * G + 5.0 * theta * G) / (theta * theta))


def juttner_u2_mean(theta: float) -> float:
    """Exact <u^2> = <gamma^2 beta^2> for a 3D Maxwell-Juttner gas.
    Identity: <u^2> = 3 Theta * K_3(1/Theta)/K_2(1/Theta) = 3 Theta G(Theta)!
    Verify: Theta<<1 -> 3 Theta; Theta>>1 -> 12 Theta^2. Exact!"""
    return 3.0 * theta * juttner_enthalpy_per_mc2(theta)


def juttner_gamma2_mean(theta: float) -> float:
    """Exact <gamma^2> = 1 + <u^2> for a 3D Maxwell-Juttner gas."""
    return 1.0 + juttner_u2_mean(theta)


def kn_cross_section_ratio(x: float) -> float:
    """Exact Klein-Nishina total cross-section sigma_KN(x) / sigma_T,
    where x = eps' / (m_e c^2) is the photon energy in the electron rest frame."""
    if x < 1e-4:
        return 1.0 - 2.0 * x + 5.2 * x * x
    t = 1.0 + 2.0 * x
    l = math.log(t)
    term1 = ((1.0 + x) / (x * x * x)) * (2.0 * x * (1.0 + x) / t - l)
    term2 = 0.5 * l / x
    term3 = -(1.0 + 3.0 * x) / (t * t)
    return 0.75 * (term1 + term2 + term3)


_GL_MU_48, _GL_W_48 = np.polynomial.legendre.leggauss(48)


def kn_R_ratios(x: float) -> Tuple[float, float, float]:
    """Exact rest-frame Klein-Nishina cross-section ratios for incident photon
    energy x = eps'/(m_e c^2) via 48-point Gauss-Legendre quadrature:
      R_tot(x)  = sigma_KN(x)/sigma_T = (3/8) int dmu' r^2 (r + 1/r - 1 + mu'^2)
      R_M(x)    = (1/sigma_T) int (1 - r mu') dsigma_KN  (exact momentum transfer)
      R_cool(x) = R_M(x) - R_E(x) = (1/sigma_T) int r (1 - mu') dsigma_KN
    where r = 1 / (1 + x (1 - mu')) and R_E(x) = (1/sigma_T) int (1 - r) dsigma_KN.
    In the covariant 4-force:
      K^mu = sigma_T c (U_ext / m_e c^2) (k_hat . u) [ R_M(x') k_hat^mu - R_cool(x') (k_hat . u) u^mu ].
    Small-x expansions: R_tot = 1 - 2 x, R_M = 1 - 3.2 x, R_cool = 1 - 4.2 x."""
    mu, w = _GL_MU_48, _GL_W_48
    r = 1.0 / (1.0 + x * (1.0 - mu))
    dsig = 0.375 * r * r * (r + 1.0 / r - 1.0 + mu * mu)
    return (
        float(np.sum(w * dsig)),
        float(np.sum(w * (1.0 - r * mu) * dsig)),
        float(np.sum(w * r * (1.0 - mu) * dsig)),
    )


def kn_momentum_ratio(x: float) -> float:
    """Exact rest-frame KN momentum-transfer cross section R_M(x) = sigma_M/sigma_T."""
    return kn_R_ratios(x)[1]


def _kn_f_jones_exact(b: float) -> float:
    """Exact Jones (1965) / Moderski et al. (2005) isotropic KN energy-loss
    suppression factor f_KN(b) for ultra-relativistic electron b = 4 gamma x_0."""
    if b < 1e-4:
        return 1.0 - 1.575 * b
    li2_mb = float(special.spence(1.0 + b))  # scipy spence(z) = Li_2(1 - z)
    return float((9.0 / (b ** 3)) * (
        (0.5 * b + 6.0 + 6.0 / b) * math.log(1.0 + b)
        - (11.0 / 12.0 * (b ** 3) + 6.0 * (b ** 2) + 9.0 * b + 4.0) / ((1.0 + b) ** 2)
        - 2.0 + 2.0 * li2_mb
    ))


_COMPTON_SPLINE_CACHE: Dict[Tuple[float, str], Tuple] = {}
_THETA_SPLINE_GRID = np.geomspace(1e-6, 1e3, 72)
_LTHETA_SPLINE_GRID = np.log(_THETA_SPLINE_GRID)


def _get_compton_splines(x0: float, geometry: str):
    """Build (once per (x0, geometry)) exact log-log CubicSplines of
    (fy, nu_x, nu_y, tau_fac, p_cool) over Theta in [1e-6, 1e3].
    Matches un-interpolated quadrature to <1e-5 everywhere and eliminates
    any grid-quantization jitter in N_cheb convergence."""
    x_key = 0.0 if x0 <= 1e-12 else round(float(x0), 10)
    key = (x_key, geometry)
    if key not in _COMPTON_SPLINE_CACHE:
        fys, nxs, nys, tfs, pcs = [], [], [], [], []
        for th in _THETA_SPLINE_GRID:
            fy, nx, ny, tf, pc = compton_force_and_drag(float(th), x0=x_key, geometry=geometry)
            fys.append(fy); nxs.append(nx); nys.append(ny); tfs.append(tf); pcs.append(pc)
        _COMPTON_SPLINE_CACHE[key] = (
            interpolate.CubicSpline(_LTHETA_SPLINE_GRID, np.log(fys)),
            interpolate.CubicSpline(_LTHETA_SPLINE_GRID, np.log(nxs)),
            interpolate.CubicSpline(_LTHETA_SPLINE_GRID, np.log(nys)),
            interpolate.CubicSpline(_LTHETA_SPLINE_GRID, np.array(tfs)),
            interpolate.CubicSpline(_LTHETA_SPLINE_GRID, np.log(np.maximum(pcs, 1e-30))),
        )
    return _COMPTON_SPLINE_CACHE[key]


def _eval_compton_profile(
    theta: np.ndarray, x0: float, geometry: str
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Evaluate (fy, nu_x, nu_y, tau_fac, p_cool) smoothly on array theta."""
    lt = np.log(np.clip(theta, 1e-6, 1e3))
    sp_fy, sp_nx, sp_ny, sp_tf, sp_pc = _get_compton_splines(x0, geometry)
    if x0 <= 1e-12:
        # Exact analytical Thomson static force & cooling; spline-interpolated boosted drag
        u2 = np.array([juttner_u2_mean(float(t)) for t in theta])
        f_geom = 1.0 if geometry == "beam" else 0.5
        fy_p = f_geom * (1.0 + (2.0 / 3.0) * u2)
        pc_p = (4.0 / 3.0) * u2
        nux_p = np.exp(sp_nx(lt))
        nuy_p = np.exp(sp_ny(lt))
        tf_p = np.ones_like(theta)
        return fy_p, nux_p, nuy_p, tf_p, pc_p
    return (
        np.exp(sp_fy(lt)),
        np.exp(sp_nx(lt)),
        np.exp(sp_ny(lt)),
        sp_tf(lt),
        np.exp(sp_pc(lt)),
    )


def compton_force_and_drag(
    theta: float,
    x0: float = 0.0,
    geometry: str = "beam",
) -> Tuple[float, float, float, float, float]:
    """Compute exact normalized Compton radiation force, linear velocity drag,
    opacity factor, and radiative cooling power per particle (normalized to
    sigma_T * U_ext for force/drag and sigma_T * c * U_ext for cooling power;
    for 'beam', F_net = U_ext c; for 'disk' hemisphere, F_net = 0.5 U_ext c).

    Returns:
      f_y_pos : downward force coefficient |<dp_y/dt>| / (sigma_T U_ext)
      nu_x    : linear x-drag coeff -d<dp_x/dt>/d(v_x/c) / (sigma_T U_ext)
      nu_y    : linear y-drag coeff -d<dp_y/dt>/d(v_y/c) / (sigma_T U_ext)
      tau_fac : effective optical depth factor kappa / (n sigma_T)
      p_cool  : mean radiative cooling power -<dE/dt> / (sigma_T c U_ext)
    """
    if x0 <= 1e-12:
        # Exact analytical Thomson results (verified by numerical quadrature below!)
        u2 = juttner_u2_mean(theta)
        p_cool_T = (4.0 / 3.0) * u2  # exact for both beam and disk (T^00 = sum T^kk = U_ext)
        if geometry == "beam":
            # T^{00}=1, T^{0y}=-1, T^{yy}=1, T^{xx}=T^{zz}=0
            # Exact boosted ultra-rel limits: nu_x/<u^2> = 8/5, nu_y/<u^2> = 32/15 (ratio 4/3).
            f_y_pos = 1.0 + (2.0 / 3.0) * u2
            nu_x_num, nu_y_num = _thomson_drag_boosted(theta, "beam")
            return f_y_pos, nu_x_num, nu_y_num, 1.0, p_cool_T
        elif geometry == "disk":
            # Uniform hemisphere into -y: T^{00}=1, T^{0y}=-1/2, T^{ij}=delta_ij/3
            f_y_pos = 0.5 * (1.0 + (2.0 / 3.0) * u2)
            nu_x_num, nu_y_num = _thomson_drag_boosted(theta, "disk")
            return f_y_pos, nu_x_num, nu_y_num, 1.0, p_cool_T
        else:
            raise ValueError(f"Unknown geometry: {geometry}")

    # Finite Klein-Nishina photon energy x0 = eps_ext / (m_e c^2):
    # Direct integration of the exact covariant KN 4-force over Maxwell-Juttner plasma
    return _kn_force_and_drag_quad(theta, x0, geometry)


def _stress_tensor_norm(geometry: str) -> np.ndarray:
    """Normalized T^{mu nu} / U_ext in (+,-,-,-) metric for +y -> -y radiation."""
    T = np.zeros((4, 4), dtype=float)
    if geometry == "beam":
        T[0, 0] = 1.0
        T[0, 2] = T[2, 0] = -1.0
        T[2, 2] = 1.0
    elif geometry == "disk":
        T[0, 0] = 1.0
        T[0, 2] = T[2, 0] = -0.5
        T[1, 1] = T[2, 2] = T[3, 3] = 1.0 / 3.0
    else:
        raise ValueError(geometry)
    return T


def _thomson_force_bulk(theta: float, beta_bulk: np.ndarray, geometry: str) -> np.ndarray:
    """Exact lab-frame mean 3-force <dp/dt> / (sigma_T U_ext) on an isotropic
    Maxwell-Juttner plasma boosted to bulk velocity beta_bulk.
    Note: evaluate T^{mu nu} in the plasma comoving frame (Lorentz-boosted from lab!),
    compute the exact comoving mean 4-force K'^mu, and boost back to the lab frame!
    Wait: for exact covariant Lorentz transform, K^mu = Lambda^mu_nu K'^nu, and
    <dp^i/dt>_lab = <K^i / gamma_lab>."""
    # Comoving fluid averages over isotropic p' in rest frame of fluid:
    # Let u'^mu = (g, g b'), <b'_i> = 0, <b'_i b'_j> = (b'^2/3) delta_ij.
    # For T'^{mu nu} in the fluid rest frame:
    #   <K'^0> = -<g^2 (T'^{00} + T'^{kk} b'^2/3) g> + T'^{00} <g> = -<(4/3) u'^2> T'^{00}
    #            (wait: check trace T'^00 = sum T'^kk for radiation! Yes!)
    #   <K'^i> = -<(1/3) u'^2 (2 T'^{0i})> + T'^{i0} <g> (Wait: check <g^2 b'_i b'_j> = u'^2/3!)
    # Let's compute directly by transforming to fluid frame via exact Lorentz boost
    # and numerically integrating over a 2D (gamma', solid angle) grid? Wait: we can
    # write the exact closed-form integral over gamma' using <g>, <g^2>, <g^3>, <u^2 g>!
    b = np.asarray(beta_bulk, dtype=float)
    b2 = float(np.dot(b, b))
    gb = 1.0 / math.sqrt(1.0 - b2)
    # Build Lorentz boost matrix L (lab -> fluid): v' = L v
    L = np.eye(4)
    if b2 > 0.0:
        L[0, 0] = gb
        L[0, 1:4] = -gb * b
        L[1:4, 0] = -gb * b
        L[1:4, 1:4] = np.eye(3) + (gb - 1.0) / b2 * np.outer(b, b)
    T_lab = _stress_tensor_norm(geometry)
    Tp = L @ T_lab @ L.T  # comoving T'^{mu nu}

    # Exact fluid-frame averages of 3-force K'^mu / g' is comoving,
    # while lab dp^i/dt = (1/n_lab) int f' (K^i / g) d^3p = (1/(gb n')) int f' K^i (g'/g) d^3p'
    # For small |b| << 1 (exact O(b) derivative!), compute directly in lab frame:
    # Actually direct exact integral over fluid rest frame p' gives EXACT all-order result
    # because f' d^3p' / g' = invariant phase-space measure, and n_lab = gb n'!
    # Therefore <K^i / g>_lab = (1/gb) * <K^i>_fluid (since (d^3p/g) K^i = (d^3p'/g') K^i;
    # wait: (dp^i/dt) = K^i / g, and f d^3p = f' d^3p', so int (K^i/g) f d^3p = int (K^i/g) f' d^3p'
    # = int (K^i / (gb g' (1 + b.b'))) f' d^3p'!).
    # Exact analytical average for O(b) uses exact Juttner moments via Gauss-Laguerre!
    u2 = juttner_u2_mean(theta)
    # For exact 1st-order derivative in b, evaluate (1/n') int (K'^mu / g') * (1 - b.b') f' d^3p'
    # using 1D quadrature over u = p'/(m c) (trivial, ~32 pts, exact to 1e-13!).
    # Wait: even simpler! Evaluate <K^i / g>_lab over (u, mu) where mu = cos(theta_b) along b!
    if b2 == 0.0:
        f_lab = np.array([0.0, Tp[2, 0] * (1.0 + (2.0 / 3.0) * u2), 0.0])
        return f_lab
    # Exact 1D quadrature in u, exact analytical/GL in 2 angles on fluid sphere
    u_pts, w_pts = _juttner_u_quad(theta)
    # Using Fibonacci/Gauss-Legendre 6x8 angular grid (exact for degree-3 polys in b'!)
    mu_a, w_mu = np.polynomial.legendre.leggauss(6)
    phi_a = np.linspace(0.0, 2.0 * math.pi, 8, endpoint=False)
    w_phi = 1.0 / 8.0
    sin_a = np.sqrt(1.0 - mu_a * mu_a)
    # Unit vectors in fluid frame
    ux = (sin_a[:, None] * np.cos(phi_a)[None, :]).ravel()
    uy = (sin_a[:, None] * np.sin(phi_a)[None, :]).ravel()
    uz = np.repeat(mu_a, len(phi_a))
    ang_w = np.repeat(w_mu * 0.5, len(phi_a)) * w_phi  # sums to 1
    n_hat = np.stack([ux, uy, uz], axis=1)  # (48, 3)

    # Inverse boost fluid -> lab:
    Linv = L.copy()
    Linv[0, 1:4] = gb * b
    Linv[1:4, 0] = gb * b
    metric = np.array([1.0, -1.0, -1.0, -1.0])

    f_sum = np.zeros(3)
    for ui, wi in zip(u_pts, w_pts):
        gi = math.sqrt(1.0 + ui * ui)
        bi = ui / gi
        up = np.empty((len(ang_w), 4))
        up[:, 0] = gi
        up[:, 1:4] = ui * n_hat
        # covariant u'_alpha = metric * up
        up_cov = up * metric[None, :]
        # scalar S = T'^{alpha beta} u'_alpha u'_beta
        S = np.einsum("na,ab,nb->n", up_cov, Tp, up_cov)
        # vector V^mu = T'^{mu alpha} u'_alpha
        V = up_cov @ Tp.T
        Kp = -S[:, None] * up + V  # comoving K'^mu
        K_lab = Kp @ Linv.T
        g_lab = (up @ Linv.T)[:, 0]
        # Note n_lab = gb * n', so f_lab d^3p = f' d^3p' => mean per lab particle is <K_lab^i / g_lab>_f'
        f_sum += wi * np.sum(ang_w[:, None] * (K_lab[:, 1:4] / g_lab[:, None]), axis=0)
    return f_sum


def _juttner_u_quad(theta: float) -> Tuple[np.ndarray, np.ndarray]:
    """Normalized quadrature weights for 3D Maxwell-Juttner momentum u = p/(mc)."""
    # Change variable u = theta * t for large theta, sqrt(theta)*t for small theta
    # Actually log-spaced / Gauss-Legendre on [0, u_max] where gamma-1 <= 40 * theta
    g_max = 1.0 + 40.0 * theta
    u_max = math.sqrt(g_max * g_max - 1.0)
    # Use composite grid in ln(1 + u/scale) for accuracy across all Theta
    scale = min(math.sqrt(theta), theta) if theta < 1.0 else theta
    s_max = math.log1p(u_max / scale)
    t, wt = np.polynomial.legendre.leggauss(48)
    s = 0.5 * s_max * (t + 1.0)
    ds = 0.5 * s_max * wt
    u = scale * np.expm1(s)
    du = scale * np.exp(s) * ds
    g = np.sqrt(1.0 + u * u)
    # f(u) du propto u^2 exp(-(g - 1)/theta) du
    logw = 2.0 * np.log(np.maximum(u, 1e-300)) - (g - 1.0) / theta + np.log(du)
    logw -= np.max(logw)
    w = np.exp(logw)
    w /= np.sum(w)
    return u, w


def _thomson_drag_boosted(theta: float, geometry: str) -> Tuple[float, float]:
    """Exact linear velocity drag coefficients nu_x, nu_y via centered FD."""
    eps = 1e-4
    fxp = _thomson_force_bulk(theta, np.array([eps, 0.0, 0.0]), geometry)[0]
    fxm = _thomson_force_bulk(theta, np.array([-eps, 0.0, 0.0]), geometry)[0]
    nu_x = -(fxp - fxm) / (2.0 * eps)
    fyp = _thomson_force_bulk(theta, np.array([0.0, eps, 0.0]), geometry)[1]
    fym = _thomson_force_bulk(theta, np.array([0.0, -eps, 0.0]), geometry)[1]
    nu_y = -(fyp - fym) / (2.0 * eps)
    return float(nu_x), float(nu_y)


def _kn_force_and_drag_quad(
    theta: float, x0: float, geometry: str
) -> Tuple[float, float, float, float, float]:
    """Exact Klein-Nishina 4-force (radiation force, linear velocity drag,
    opacity factor, and radiative cooling power) via Maxwell-Juttner integration
    using the exact covariant quantum-recoil 4-force:
      K^mu = (k_hat . u) * [ R_M(x') k_hat^mu - R_cool(x') (k_hat . u) u^mu ],
    where R_M(x') = (1/sigma_T) int (1 - r mu') dsigma_KN and
    R_cool(x') = R_M(x') - R_E(x') = (1/sigma_T) int r (1 - mu') dsigma_KN.
    Exact to machine precision vs. explicit rest-to-lab Lorentz boost of
    Delta p^mu = k^mu - k_s^mu."""
    u_pts, w_pts = _juttner_u_quad(theta)
    if geometry == "beam":
        k_hats = np.array([[0.0, -1.0, 0.0]])
        k_ws = np.array([1.0])
    else:
        mu_k, wk = np.polynomial.legendre.leggauss(6)
        mu_k = -0.5 * (mu_k + 1.0)  # [-1, 0]
        wk = 0.5 * wk
        phi_k = np.linspace(0.0, 2.0 * math.pi, 6, endpoint=False)
        sk = np.sqrt(1.0 - mu_k * mu_k)
        k_hats = np.stack([
            (sk[:, None] * np.cos(phi_k)[None, :]).ravel(),
            np.repeat(mu_k, len(phi_k)),
            (sk[:, None] * np.sin(phi_k)[None, :]).ravel(),
        ], axis=1)
        k_ws = np.repeat(wk, len(phi_k)) / len(phi_k)

    mu_a, w_mu = np.polynomial.legendre.leggauss(6)
    phi_a = np.linspace(0.0, 2.0 * math.pi, 6, endpoint=False)
    sa = np.sqrt(1.0 - mu_a * mu_a)
    n_hat = np.stack([
        (sa[:, None] * np.cos(phi_a)[None, :]).ravel(),
        (sa[:, None] * np.sin(phi_a)[None, :]).ravel(),
        np.repeat(mu_a, len(phi_a)),
    ], axis=1)
    ang_w = np.repeat(w_mu * 0.5, len(phi_a)) / len(phi_a)
    w_ray = ang_w[:, None] * k_ws[None, :]  # (Na, Nk)

    def _mean_kn_force(beta_bulk: np.ndarray) -> Tuple[np.ndarray, float, float]:
        b = beta_bulk
        b2 = float(np.dot(b, b))
        gb = 1.0 / math.sqrt(1.0 - b2)
        f_tot = np.zeros(3)
        p_cool = 0.0
        tau_tot = 0.0
        for ui, wi in zip(u_pts, w_pts):
            gi = math.sqrt(1.0 + ui * ui)
            bi = ui / gi
            if b2 > 0.0:
                bn = n_hat @ b
                g_lab = gb * gi * (1.0 + bi * bn)
                u_lab = gi * (bi * n_hat + ((gb - 1.0) * bi * bn / b2 + gb)[:, None] * b[None, :])
            else:
                g_lab = np.full(len(ang_w), gi)
                u_lab = ui * n_hat
            b_lab = u_lab / g_lab[:, None]
            ku = g_lab[:, None] * (1.0 - b_lab @ k_hats.T)  # (Na, Nk)
            xp = ku * x0
            r_kn = _kn_tot_vec(xp)
            r_m = _kn_mom_vec(xp)
            r_c = _kn_cool_vec(xp)
            pref = w_ray * ku / g_lab[:, None]
            term_k = np.einsum("ar,ri->i", pref * r_m, k_hats)
            term_u = np.einsum("ar,ai->i", pref * ku * r_c, u_lab)
            f_tot += wi * (term_k - term_u)
            if b2 == 0.0:
                # Cooling power -<K^0 / g_lab> = -<(ku/g_lab) * (R_M - R_cool * ku * g_lab)>
                p_cool += wi * float(np.sum(pref * (-(r_m - r_c * ku * g_lab[:, None]))))
                tau_tot += wi * float(np.sum(w_ray * r_kn * (1.0 - b_lab @ k_hats.T)))
        return f_tot, tau_tot, p_cool

    f0, tau_fac, p_cool = _mean_kn_force(np.zeros(3))
    eps = 1e-4
    fxp, _, _ = _mean_kn_force(np.array([eps, 0.0, 0.0]))
    fxm, _, _ = _mean_kn_force(np.array([-eps, 0.0, 0.0]))
    fyp, _, _ = _mean_kn_force(np.array([0.0, eps, 0.0]))
    fym, _, _ = _mean_kn_force(np.array([0.0, -eps, 0.0]))
    nu_x = float(-(fxp[0] - fxm[0]) / (2.0 * eps))
    nu_y = float(-(fyp[1] - fym[1]) / (2.0 * eps))
    return float(-f0[1]), nu_x, nu_y, float(tau_fac), float(p_cool)


# Fast lookup tables for R_tot(x), R_M(x), and R_cool(x)
_KN_LX = np.linspace(-10.0, 12.0, 440)
_KN_X = np.exp(_KN_LX)
_KN_TOT_TAB, _KN_MOM_TAB, _KN_COOL_TAB = map(
    np.array, zip(*[kn_R_ratios(float(x)) for x in _KN_X])
)


def _kn_tot_vec(x: np.ndarray) -> np.ndarray:
    lx = np.log(np.maximum(x, 1e-30))
    res = np.interp(lx, _KN_LX, _KN_TOT_TAB, left=1.0, right=_KN_TOT_TAB[-1])
    return np.where(x < 1e-4, 1.0 - 2.0 * x, res)


def _kn_mom_vec(x: np.ndarray) -> np.ndarray:
    lx = np.log(np.maximum(x, 1e-30))
    res = np.interp(lx, _KN_LX, _KN_MOM_TAB, left=1.0, right=_KN_MOM_TAB[-1])
    return np.where(x < 1e-4, 1.0 - 3.2 * x, res)


def _kn_cool_vec(x: np.ndarray) -> np.ndarray:
    lx = np.log(np.maximum(x, 1e-30))
    res = np.interp(lx, _KN_LX, _KN_COOL_TAB, left=1.0, right=_KN_COOL_TAB[-1])
    return np.where(x < 1e-4, 1.0 - 4.2 * x, res)


# ---------------------------------------------------------------------------
# 2. Chebyshev spectral collocation solver for generalized KSI QEP
# ---------------------------------------------------------------------------

def cheb_diff_matrix(n: int) -> Tuple[np.ndarray, np.ndarray]:
    """Gauss-Lobatto Chebyshev nodes x in [-1, 1] (descending) and D = d/dx."""
    j = np.arange(n)
    x = np.cos(math.pi * j / (n - 1))
    c = np.ones(n)
    c[0] = 2.0
    c[-1] = 2.0
    c *= (-1.0) ** j
    X = np.tile(x[:, None], (1, n))
    dX = X - X.T
    D = (c[:, None] / c[None, :]) / (dX + np.eye(n))
    D -= np.diag(np.sum(D, axis=1))
    return x, D


def map_sinh(n: int, y_half: float, s_stretch: float = 2.5):
    """Smooth coordinate mapping z in [-1, 1] -> y in [-y_half, y_half]
    clustered near the current sheet y = 0 for rapid spectral convergence."""
    z, Dz = cheb_diff_matrix(n)
    den = math.sinh(s_stretch)
    y = y_half * np.sinh(s_stretch * z) / den
    dy_dz = y_half * s_stretch * np.cosh(s_stretch * z) / den
    Dy = np.diag(1.0 / dy_dz) @ Dz
    return y, Dy, dy_dz


def map_adaptive(n: int, k_Dt: float):
    """Adaptive sinh-Chebyshev mapping for thin sheets (k_x Delta << 1) ensuring
    both far-field decay (k_x y_half >= 6) and sheet-core resolution (dy(0) ~ 0.13)."""
    y_half = max(12.0, 6.0 / max(k_Dt, 1e-4))
    target = 4.0 / y_half
    if target >= 1.0:
        s = 0.1
    else:
        s = max(2.5, math.log(2.0 / target) + math.log(max(math.log(2.0 / target), 1.0)))
        for _ in range(12):
            f = s / math.sinh(s) - target
            df = (math.sinh(s) - s * math.cosh(s)) / (math.sinh(s) ** 2)
            s = max(0.5, s - f / df)
    return map_sinh(n, y_half, s_stretch=s)


def solve_ksi_cheb(
    k_x: float,
    rho_in: np.ndarray,
    q_rad: np.ndarray,
    Phi_rad: np.ndarray,
    nu_x: np.ndarray,
    nu_y: np.ndarray,
    y: np.ndarray,
    Dy: np.ndarray,
    dy_dz: np.ndarray,
    z_cheb: np.ndarray,
    kappa_abs: np.ndarray | None = None,
    include_delta_tau: bool = False,
    k_z: float = 0.0,
    B0: np.ndarray | None = None,
    vA_pref: float = 0.0,
) -> Tuple[float, float, np.ndarray]:
    """Solve the generalized quadratic eigenvalue problem (QEP) with s = -i omega:
        s^2 M_+ xi + s D_+ xi - K xi = 0
    subject to Dirichlet BCs xi(+-y_half) = 0, where:
        M_+ = -d_y (rho_in d_y) + k_perp^2 rho_in
        D_+ = -d_y (nu_x d_y)   + k_perp^2 nu_y
        K   = k_perp^2 (q_rad' Phi_rad - q_rad I_tau) - k_z^2 T_B
    with T_B = -d_y (vA_pref B0^2 d_y) + k_perp^2 vA_pref B0^2 (magnetic tension).

    Returns:
      gamma_max : largest Re(s) among physical modes
      omega_osc : Im(s) of that mode (0 for purely growing KSI)
      eigvec    : normalized xi_y(y) on the grid
    """
    n = len(y)
    k2 = k_x * k_x + k_z * k_z
    # Operators on full grid
    M_full = -(Dy @ (rho_in[:, None] * Dy)) + k2 * np.diag(rho_in)
    D_full = -(Dy @ (nu_x[:, None] * Dy)) + k2 * np.diag(nu_y)
    dq_dy = Dy @ q_rad
    K_full = k2 * np.diag(dq_dy * Phi_rad)

    if include_delta_tau and kappa_abs is not None:
        # Exact ray-traced opacity perturbation:
        #   delta Phi(y) = +Phi_0(y) int_y^{+y_half} xi_y(y') kappa_0'(y') dy'
        # Construct spectral cumulative integral matrix from top (+y_half, index 0) downward!
        # Note y is DESCENDING (y[0] = +y_half, y[-1] = -y_half).
        # Trapezoidal/Clenshaw integration weights in descending order via pinv of Dy?
        # Even cleaner: exact cumulative integral matrix from index 0 using D_sub^-1!
        # For g(y) = int_y^{y_top} f(y') dy': g'(y) = -f(y), g(y_top) = 0.
        dk_dy = Dy @ kappa_abs
        D_tail = -Dy[1:, 1:]
        Int_tail = np.linalg.inv(D_tail)  # maps f[1:] -> g[1:] with g[0]=0
        Int_mat = np.zeros((n, n))
        Int_mat[1:, 1:] = Int_tail
        delta_Phi_op = (Phi_rad[:, None] * Int_mat) * dk_dy[None, :]
        K_full = K_full - k2 * (q_rad[:, None] * delta_Phi_op)

    if k_z != 0.0 and B0 is not None and vA_pref > 0.0:
        b2 = B0 * B0 * vA_pref
        T_full = -(Dy @ (b2[:, None] * Dy)) + k2 * np.diag(b2)
        K_full = K_full - (k_z * k_z) * T_full

    # Restrict to interior points (Dirichlet BCs xi[0] = xi[-1] = 0)
    sl = slice(1, n - 1)
    M = M_full[sl, sl]
    D = D_full[sl, sl]
    K = K_full[sl, sl]
    m = n - 2

    has_drag = np.max(np.abs(D)) > 0.0
    if not has_drag:
        # Standard generalized eigenproblem: s^2 M xi = K xi (single eig call!)
        w_all, v_all = linalg.eig(K, M)
        s_all = np.sqrt(np.where(np.isfinite(w_all) & (np.abs(w_all) < 1e12), w_all, -1e30).astype(complex))
        ib = int(np.argmax(s_all.real))
        vec = np.zeros(n, dtype=float)
        vec[sl] = np.real(v_all[:, ib])
        vec /= max(np.max(np.abs(vec)), 1e-30)
        return float(s_all[ib].real), float(s_all[ib].imag), vec

    # Companion linearization for s^2 M xi + s D xi - K xi = 0:
    # Let v = s xi => [ 0, I; K, -D ] [xi; v] = s [ I, 0; 0, M ] [xi; v]
    A = np.zeros((2 * m, 2 * m), dtype=float)
    B = np.zeros((2 * m, 2 * m), dtype=float)
    A[:m, m:] = np.eye(m)
    A[m:, :m] = K
    A[m:, m:] = -D
    B[:m, :m] = np.eye(m)
    B[m:, m:] = M
    vals, vecs = linalg.eig(A, B)
    good = np.isfinite(vals) & (np.abs(vals) < 1e6)
    if not np.any(good):
        return 0.0, 0.0, np.zeros(n)
    vals_g = vals[good]
    vecs_g = vecs[:m, good]
    ib = int(np.argmax(vals_g.real))
    vec = np.zeros(n, dtype=float)
    vec[sl] = np.real(vecs_g[:, ib])
    vec /= max(np.max(np.abs(vec)), 1e-30)
    return float(vals_g[ib].real), float(vals_g[ib].imag), vec


# ---------------------------------------------------------------------------
# 3. Exact Top-hat Analytical Benchmark (Groger+24 Eq. 1)
# ---------------------------------------------------------------------------

def groger24_eq1_growth(k_D: float, g_D: float, h_A: float, h_B: float) -> float:
    """Exact Groger, Hakobyan & Sironi (2024, arXiv:2412.09541) Eq. (1):
        omega^4 / (k^2 g^2) = (1 - exp(-2 k D)) / (h_tilde^2 - exp(-2 k D))
    where h_tilde = (h_A + h_B) / (h_A - h_B) and D = total sheet thickness."""
    ht = (h_A + h_B) / (h_A - h_B)
    ek = math.exp(-2.0 * k_D)
    rhs = (1.0 - ek) / (ht * ht - ek)
    return math.sqrt(k_D * g_D) * (rhs ** 0.25)


def solve_tophat_exact_ode(
    k_D: float, g_D: float, h_A: float, h_B: float, eps_smooth: float = 0.02, n: int = 160
) -> Tuple[float, float, float]:
    """Cross-check Chebyshev ODE solver on a smoothed top-hat slab of total width D=1,
    uniform g, and compare to exact Groger+24 Eq. (1)."""
    y_half = 8.0
    y, Dy, dz = map_sinh(n, y_half, s_stretch=3.0)
    # Smooth top-hat of total thickness D = 1 (interfaces at y = +-0.5)
    S = 0.5 * (np.tanh((y + 0.5) / eps_smooth) - np.tanh((y - 0.5) / eps_smooth))
    h = h_B + (h_A - h_B) * S
    gam_cheb, _, _ = solve_ksi_cheb(
        k_x=k_D,
        rho_in=h,
        q_rad=g_D * h,
        Phi_rad=np.ones_like(y),
        nu_x=np.zeros_like(y),
        nu_y=np.zeros_like(y),
        y=y, Dy=Dy, dy_dz=dz, z_cheb=y,
    )
    gam_exact = groger24_eq1_growth(k_D, g_D, h_A, h_B)
    return gam_cheb, gam_exact, abs(gam_cheb - gam_exact) / gam_exact


def y_from_z(z: np.ndarray, y_half: float, s_stretch: float) -> np.ndarray:
    return y_half * np.sinh(s_stretch * z) / math.sinh(s_stretch)


def solve_smooth_uniform_g_shooting(k: float, g: float, h_fn, y_half: float = 8.0) -> float:
    """Independent shooting cross-check (Radau/DOP853 on renormalized Riccati-free
    scaled ODE: integrate (xi, v=h xi') from -y_half to +y_half with event/rescaling,
    searching cleanly around the physical KSI scale sqrt(k g))."""
    from scipy import optimize

    def shoot(s: float) -> float:
        lam = k * k * g / (s * s)
        # Split domain into 16 segments and renormalize to avoid exp(k*y) overflow!
        ys = np.linspace(-y_half, y_half, 17)
        h0, _ = h_fn(-y_half)
        st = np.array([1.0, k * h0], dtype=float)
        def rhs(y, st_):
            xi, v = st_
            h, hp = h_fn(y)
            return [v / h, (k * k * h + lam * hp) * xi]
        for j in range(16):
            sol = integrate.solve_ivp(rhs, (float(ys[j]), float(ys[j + 1])), st,
                                      rtol=1e-8, atol=1e-10, method="RK45")
            st = sol.y[:, -1]
            nrm = math.hypot(st[0], st[1]) + 1e-30
            st /= nrm
        xi_end, v_end = st[0], st[1]
        h_end, _ = h_fn(y_half)
        return (v_end / h_end + k * xi_end) / (abs(v_end / h_end) + abs(k * xi_end) + 1e-30)

    s_scale = math.sqrt(max(k * g, 1e-12))
    s_grid = np.geomspace(0.15 * s_scale, 1.5 * s_scale, 16)
    vals = [shoot(float(s)) for s in s_grid]
    for i in range(len(s_grid) - 1, 0, -1):
        if vals[i] * vals[i - 1] <= 0.0:
            return float(optimize.brentq(shoot, s_grid[i - 1], s_grid[i], xtol=1e-9))
    return 0.0


# ---------------------------------------------------------------------------
# 4. Build Harris-sheet Compton-drag profiles (smooth sech^2)
# ---------------------------------------------------------------------------

def build_harris_profiles(
    y: np.ndarray,
    sigma0: float,
    ncs_over_n0: float,
    ell_ext_Delta: float,
    tau_T_sheet: float,
    x0_ext: float,
    geometry: str = "beam",
    theta_bg: float = 1e-4,
    include_kn: bool = True,
) -> Dict[str, np.ndarray]:
    """Construct exact smooth Harris equilibrium profiles in units of:
        n_bg = 1, m_e c^2 = 1, Delta_cs = 1, c = 1.
    Here ell_ext_Delta = sigma_T * U_ext * Delta_cs / (m_e c^2)
    and tau_T_sheet = n_cs * sigma_T * Delta_cs * 2 (since int sech^2 dy = 2).
    """
    sech2 = 1.0 / np.cosh(np.clip(y, -30.0, 30.0)) ** 2
    B0 = np.tanh(y)  # normalized to B_up
    # Background cold magnetization sigma0 = B_up^2 / (4 pi n_bg m c^2)
    # => P_B = B_up^2 / (8 pi) = 0.5 * sigma0 * n_bg m c^2
    p_B_up = 0.5 * sigma0
    n_tot = 1.0 + ncs_over_n0 * sech2
    p_th = theta_bg + p_B_up * sech2  # exact pressure balance p_th + B^2/8pi = const
    theta = p_th / n_tot

    # Evaluate exact Synge-Juttner enthalpy & smooth spline Compton 4-force profiles
    x0_eff = x0_ext if include_kn else 0.0
    G = np.array([juttner_enthalpy_per_mc2(float(t)) for t in theta])
    fy_p, nux_p, nuy_p, tf_p, pc_p = _eval_compton_profile(theta, x0=x0_eff, geometry=geometry)

    # Effective inertial enthalpy density: h_0 = n*G + B^2/(4 pi) = n*G + sigma0 * tanh^2(y)
    h_0 = n_tot * G + sigma0 * (B0 * B0)

    # Optical depth profile tau(y) from top (+y_half) downward:
    # Since int_{-inf}^{inf} sech^2(y) dy = 2, sheet density gives n_bg * sigma_T * Delta_cs
    # = tau_T_sheet / (2 * ncs_over_n0)
    if tau_T_sheet > 0.0 and ncs_over_n0 > 0.0:
        n_bg_sigT_D = tau_T_sheet / (2.0 * ncs_over_n0)
    else:
        n_bg_sigT_D = 0.0
    kappa_excess = n_bg_sigT_D * (ncs_over_n0 * sech2) * tf_p
    # Exact cumulative integral from +y_half down (y is DESCENDING)
    tau = np.zeros_like(y)
    if np.max(kappa_excess) > 0.0:
        tau[1:] = integrate.cumulative_trapezoid(kappa_excess, -y)
    Phi_rad = np.exp(-tau)

    # Force density F_rad(y) = ell_ext_Delta * n_tot * fy_p * Phi_rad
    q_rad = ell_ext_Delta * n_tot * fy_p
    nu_x = ell_ext_Delta * n_tot * nux_p * Phi_rad
    nu_y = ell_ext_Delta * n_tot * nuy_p * Phi_rad
    F_rad = q_rad * Phi_rad

    # Integrated radiation force / upstream magnetic pressure P_B = sigma0/2
    eta_drag = float(integrate.trapezoid(F_rad, -y) / max(p_B_up, 1e-30))
    # Peak effective gravity g_A(0) = F_rad(0) / h_0(0) vs upstream g_B = F_rad(inf) / h_0(inf)
    idx0 = int(np.argmin(np.abs(y)))
    g_A0 = float(F_rad[idx0] / h_0[idx0])
    g_B = float((ell_ext_Delta * fy_p[0]) / (1.0 * G[0] + sigma0))

    # Exact inverse Compton cooling diagnostics evaluated at exact Harris center y=0
    # (independent of whether Chebyshev N is even or odd; note actual center temp
    # theta_0_exact = (theta_bg + sigma0/2) / (1 + ncs_over_n0), while sheet-only
    # nominal temperature is sigma0 / (2 * ncs_over_n0)).
    th0_exact = float((theta_bg + p_B_up) / (1.0 + ncs_over_n0))
    G0 = juttner_enthalpy_per_mc2(th0_exact)
    e_th0 = max(G0 - 1.0 - th0_exact, 1e-30)
    dGdT0 = juttner_dG_dTheta(th0_exact)
    u2_0 = juttner_u2_mean(th0_exact)
    pc_T0 = (4.0 / 3.0) * u2_0
    _, _, _, _, pc_0_arr = _eval_compton_profile(np.array([th0_exact]), x0=x0_eff, geometry=geometry)
    pc_0_exact = float(pc_0_arr[0])
    # Exact optical shading at y = 0 (interpolated onto y=0 if N is even)
    phi_y0 = float(np.interp(0.0, y[::-1], Phi_rad[::-1]))
    Gamma_cool_V_thomson_unsh = float(ell_ext_Delta * pc_T0 / e_th0)
    Gamma_cool_V_unsh = float(ell_ext_Delta * pc_0_exact / e_th0)
    Gamma_cool_P_unsh = float(ell_ext_Delta * pc_0_exact / max(th0_exact * dGdT0, 1e-30))
    Gamma_cool_V_center = float(Gamma_cool_V_unsh * phi_y0)
    Gamma_cool_P_center = float(Gamma_cool_P_unsh * phi_y0)

    # Column-averaged sheet cooling & thermal enthalpy (for smooth-Harris isobaric evolution)
    n_sh = ncs_over_n0 * sech2 if ncs_over_n0 > 0.0 else sech2
    N_col = max(float(integrate.trapezoid(n_sh, -y)), 1e-30)
    h_th_sheet_avg = float(integrate.trapezoid(n_sh * (G - 1.0), -y) / N_col)
    e_th_sheet_avg = max(float(integrate.trapezoid(n_sh * (G - 1.0 - theta), -y) / N_col), 1e-30)
    pc_sheet_avg = float(integrate.trapezoid(n_sh * pc_p * Phi_rad, -y) / N_col)
    Gamma_cool_V_sheet_avg = float(ell_ext_Delta * pc_sheet_avg / e_th_sheet_avg)
    # Ratio of sheet column-integrated IC cooling power to max reconnection power 4 * beta_rec * c * P_B (beta_rec=0.1)
    n_sh_phys = ncs_over_n0 * sech2 if ncs_over_n0 > 0.0 else n_tot * sech2
    P_cool_area = float(integrate.trapezoid(n_sh_phys * ell_ext_Delta * pc_p * Phi_rad, -y))
    P_rec_area = 4.0 * 0.1 * p_B_up
    P_cool_over_P_rec = float(P_cool_area / max(P_rec_area, 1e-30))

    return dict(
        y=y, B0=B0, n_tot=n_tot, p_th=p_th, theta=theta, G=G, h_0=h_0,
        q_rad=q_rad, Phi_rad=Phi_rad, tau=tau, kappa_abs=kappa_excess,
        nu_x=nu_x, nu_y=nu_y, F_rad=F_rad, p_cool=pc_p,
        eta_drag=eta_drag, g_A0=g_A0, g_B=g_B,
        theta_cs=float(theta[idx0]),
        theta_center_exact=th0_exact,
        g_ratio_A_to_B=float(g_A0 / max(g_B, 1e-30)),
        Gamma_cool_V_thomson_unsh=Gamma_cool_V_thomson_unsh,
        Gamma_cool_V_unsh=Gamma_cool_V_unsh,
        Gamma_cool_P_unsh=Gamma_cool_P_unsh,
        Gamma_cool_V_center=Gamma_cool_V_center,
        Gamma_cool_P_center=Gamma_cool_P_center,
        Gamma_cool_V_sheet_avg=Gamma_cool_V_sheet_avg,
        h_th_sheet_avg=h_th_sheet_avg,
        pc_sheet_avg=pc_sheet_avg,
        P_cool_over_P_rec=P_cool_over_P_rec,
    )


# ---------------------------------------------------------------------------
# 2b. Coupled 3-field linearized thermal-radiative KSI (heated sheets)
# ---------------------------------------------------------------------------

def solve_ksi_thermal_coupled(
    k_x: float,
    y: np.ndarray,
    Dy: np.ndarray,
    sigma0: float,
    ncs_over_n0: float,
    ell_ext_Delta: float,
    tau_T_sheet: float,
    x0_ext: float,
    geometry: str = "disk",
    include_kn: bool = True,
    closure: str = "H1",
    cool_scale: float = 1.0,
    theta_bg: float = 2e-3,
) -> Tuple[float, float, float]:
    """Exact 3-field linearized thermal-radiative KSI generalized eigenproblem
    for state vector [xi_y, v_y = s*xi_y, vartheta = delta_Theta_L / Theta_0]
    in a thermally balanced heated Harris sheet (Q_heat,0 = n_0 P_cool,0 Phi_0).

    Includes exact slow-mode magnetosonic isobaric compressibility
    div(xi) = chi(y) * vartheta, with chi = p_th,0 / (p_th,0 + B_0^2/(4 pi)),
    effective specific heat c_eff = (dG/dTheta - 1) + chi, exact logarithmic
    temperature derivatives (alpha_F, alpha_P, alpha_tau), and ray-traced
    Lagrangian flux perturbations (dPhi_L / Phi_0).
    Closures:
      H1: constant heating per particle (delta q_L = 0) -> damping alpha_P
      H2: constant volumetric heating (delta Q_L = 0)   -> damping alpha_P - chi
    Note theta_bg = 2e-3 >> Theta_Compton = x_0/4 (~1e-4 in Cyg X-1) avoids the
    unphysical cold-upstream Compton-heating sign flip while keeping beta_bg=1e-6.
    """
    n = len(y)
    k2 = k_x * k_x
    p = build_harris_profiles(
        y, sigma0=sigma0, ncs_over_n0=ncs_over_n0, ell_ext_Delta=ell_ext_Delta,
        tau_T_sheet=tau_T_sheet, x0_ext=x0_ext, geometry=geometry,
        theta_bg=theta_bg, include_kn=include_kn,
    )
    rho = p["h_0"]
    q = p["q_rad"]
    Phi = p["Phi_rad"]
    nx = p["nu_x"]
    ny = p["nu_y"]
    kap = p["kappa_abs"]
    th = p["theta"]
    p_th = p["p_th"]
    B0 = p["B0"]

    x0_eff = x0_ext if include_kn else 0.0
    eps = 1e-3
    fy0, _, _, tf0, pc0 = _eval_compton_profile(th, x0=x0_eff, geometry=geometry)
    fyp, _, _, tfp, pcp = _eval_compton_profile(th * (1.0 + eps), x0=x0_eff, geometry=geometry)
    fym, _, _, tfm, pcm = _eval_compton_profile(th * (1.0 - eps), x0=x0_eff, geometry=geometry)
    alpha_F = (fyp - fym) / (2.0 * eps * np.maximum(fy0, 1e-30))
    alpha_P = (pcp - pcm) / (2.0 * eps * np.maximum(pc0, 1e-30))
    alpha_tau = (tfp - tfm) / (2.0 * eps * np.maximum(tf0, 1e-30))

    chi = p_th / (p_th + sigma0 * (B0 * B0))
    dGdT = np.array([juttner_dG_dTheta(float(t)) for t in th])
    c_eff = (dGdT - 1.0) + chi
    Gamma_eff = cool_scale * (ell_ext_Delta * pc0 * Phi) / np.maximum(th * c_eff, 1e-30)

    M_full = -(Dy @ (rho[:, None] * Dy)) + k2 * np.diag(rho)
    D_full = -(Dy @ (nx[:, None] * Dy)) + k2 * np.diag(ny)
    dq_dy = Dy @ q
    K_full = k2 * np.diag(dq_dy * Phi)

    D_tail = -Dy[1:, 1:]
    Int_mat = np.zeros((n, n))
    Int_mat[1:, 1:] = np.linalg.inv(D_tail)

    dk_dy = Dy @ kap
    if tau_T_sheet > 0.0:
        delta_Phi_xi_over_Phi0 = Int_mat * dk_dy[None, :]
        K_full = K_full - k2 * ((q * Phi)[:, None] * delta_Phi_xi_over_Phi0)
        dPhiL_xi = delta_Phi_xi_over_Phi0 + np.diag(kap)
        dPhiL_th = -Int_mat * ((alpha_tau - chi) * kap)[None, :]
    else:
        dPhiL_xi = np.zeros((n, n))
        dPhiL_th = np.zeros((n, n))

    K_th_full = -k2 * np.diag((alpha_F - chi) * q * Phi) - k2 * ((q * Phi)[:, None] * dPhiL_th)
    CM_full = Dy @ np.diag(rho * chi)
    CD_full = Dy @ np.diag(nx * chi)

    damp_coeff = alpha_P if closure == "H1" else (alpha_P - chi)
    R_xi_full = -Gamma_eff[:, None] * dPhiL_xi
    R_th_full = -np.diag(Gamma_eff * damp_coeff) - Gamma_eff[:, None] * dPhiL_th

    sl = slice(1, n - 1)
    m = n - 2
    M = M_full[sl, sl]
    D = D_full[sl, sl]
    K = K_full[sl, sl]
    K_th = K_th_full[sl, sl]
    CM = CM_full[sl, sl]
    CD = CD_full[sl, sl]
    R_xi = R_xi_full[sl, sl]
    R_th = R_th_full[sl, sl]

    A = np.zeros((3 * m, 3 * m))
    B = np.zeros((3 * m, 3 * m))
    A[:m, m:2 * m] = np.eye(m)
    A[m:2 * m, :m] = K
    A[m:2 * m, m:2 * m] = -D
    A[m:2 * m, 2 * m:] = K_th
    A[2 * m:, :m] = R_xi
    A[2 * m:, 2 * m:] = R_th

    B[:m, :m] = np.eye(m)
    B[m:2 * m, :m] = CM @ R_xi
    B[m:2 * m, m:2 * m] = M
    B[m:2 * m, 2 * m:] = CM @ R_th + CD
    B[2 * m:, 2 * m:] = np.eye(m)

    vals, vecs = linalg.eig(A, B)
    good = np.isfinite(vals) & (np.abs(vals) < 1e4)
    vals_g = vals[good]
    vecs_g = vecs[:, good]
    ib = int(np.argmax(vals_g.real))
    s_best = vals_g[ib]
    xi_v = vecs_g[:m, ib]
    th_v = vecs_g[2 * m:, ib]
    th_ratio = float(np.max(np.abs(th_v)) / max(np.max(np.abs(xi_v)), 1e-30))
    return float(s_best.real), float(s_best.imag), th_ratio


def solve_ksi_thermal_coupled_fd(
    k_x: float,
    sigma0: float,
    ncs_over_n0: float,
    ell_ext_Delta: float,
    tau_T_sheet: float,
    x0_ext: float,
    geometry: str = "disk",
    include_kn: bool = True,
    closure: str = "H1",
    n_fd: int = 201,
    y_half: float = 12.0,
    s_stretch: float = 2.5,
    theta_bg: float = 2e-3,
) -> float:
    """Independent 2nd-order finite-difference discretization of the exact same
    3-field thermal-radiative KSI eigenproblem on a sinh-stretched grid."""
    xi = np.linspace(1.0, -1.0, n_fd)  # descending (+y_half -> -y_half)
    y = y_half * np.sinh(s_stretch * xi) / math.sinh(s_stretch)
    dxi = xi[1] - xi[0]  # negative
    dydxi = y_half * s_stretch * np.cosh(s_stretch * xi) / math.sinh(s_stretch)
    Dxi = np.zeros((n_fd, n_fd))
    Dxi[0, 0], Dxi[0, 1], Dxi[0, 2] = -1.5 / dxi, 2.0 / dxi, -0.5 / dxi
    Dxi[-1, -3], Dxi[-1, -2], Dxi[-1, -1] = 0.5 / dxi, -2.0 / dxi, 1.5 / dxi
    for i in range(1, n_fd - 1):
        Dxi[i, i - 1] = -0.5 / dxi
        Dxi[i, i + 1] = 0.5 / dxi
    Dy = np.diag(1.0 / dydxi) @ Dxi

    n = n_fd
    k2 = k_x * k_x
    p = build_harris_profiles(
        y, sigma0=sigma0, ncs_over_n0=ncs_over_n0, ell_ext_Delta=ell_ext_Delta,
        tau_T_sheet=tau_T_sheet, x0_ext=x0_ext, geometry=geometry,
        theta_bg=theta_bg, include_kn=include_kn,
    )
    rho = p["h_0"]
    q = p["q_rad"]
    Phi = p["Phi_rad"]
    nx = p["nu_x"]
    ny = p["nu_y"]
    kap = p["kappa_abs"]
    th = p["theta"]
    p_th = p["p_th"]
    B0 = p["B0"]

    x0_eff = x0_ext if include_kn else 0.0
    eps = 1e-3
    fy0, _, _, tf0, pc0 = _eval_compton_profile(th, x0=x0_eff, geometry=geometry)
    fyp, _, _, tfp, pcp = _eval_compton_profile(th * (1.0 + eps), x0=x0_eff, geometry=geometry)
    fym, _, _, tfm, pcm = _eval_compton_profile(th * (1.0 - eps), x0=x0_eff, geometry=geometry)
    alpha_F = (fyp - fym) / (2.0 * eps * np.maximum(fy0, 1e-30))
    alpha_P = (pcp - pcm) / (2.0 * eps * np.maximum(pc0, 1e-30))
    alpha_tau = (tfp - tfm) / (2.0 * eps * np.maximum(tf0, 1e-30))

    chi = p_th / (p_th + sigma0 * (B0 * B0))
    dGdT = np.array([juttner_dG_dTheta(float(t)) for t in th])
    c_eff = (dGdT - 1.0) + chi
    Gamma_eff = (ell_ext_Delta * pc0 * Phi) / np.maximum(th * c_eff, 1e-30)

    M_full = -(Dy @ (rho[:, None] * Dy)) + k2 * np.diag(rho)
    D_full = -(Dy @ (nx[:, None] * Dy)) + k2 * np.diag(ny)
    K_full = k2 * np.diag((Dy @ q) * Phi)

    # Trapezoidal cumulative integral from y[0]=+y_half downward
    Int_mat = np.zeros((n, n))
    for i in range(1, n):
        w = 0.5 * (y[i - 1] - y[i])
        Int_mat[i, :i] = Int_mat[i - 1, :i]
        Int_mat[i, i - 1] += w
        Int_mat[i, i] += w

    dk_dy = Dy @ kap
    if tau_T_sheet > 0.0:
        delta_Phi_xi_over_Phi0 = Int_mat * dk_dy[None, :]
        K_full = K_full - k2 * ((q * Phi)[:, None] * delta_Phi_xi_over_Phi0)
        dPhiL_xi = delta_Phi_xi_over_Phi0 + np.diag(kap)
        dPhiL_th = -Int_mat * ((alpha_tau - chi) * kap)[None, :]
    else:
        dPhiL_xi = np.zeros((n, n))
        dPhiL_th = np.zeros((n, n))

    K_th_full = -k2 * np.diag((alpha_F - chi) * q * Phi) - k2 * ((q * Phi)[:, None] * dPhiL_th)
    CM_full = Dy @ np.diag(rho * chi)
    CD_full = Dy @ np.diag(nx * chi)
    damp_coeff = alpha_P if closure == "H1" else (alpha_P - chi)
    R_xi_full = -Gamma_eff[:, None] * dPhiL_xi
    R_th_full = -np.diag(Gamma_eff * damp_coeff) - Gamma_eff[:, None] * dPhiL_th

    sl = slice(1, n - 1)
    m = n - 2
    A = np.zeros((3 * m, 3 * m))
    B = np.zeros((3 * m, 3 * m))
    A[:m, m:2 * m] = np.eye(m)
    A[m:2 * m, :m] = K_full[sl, sl]
    A[m:2 * m, m:2 * m] = -D_full[sl, sl]
    A[m:2 * m, 2 * m:] = K_th_full[sl, sl]
    A[2 * m:, :m] = R_xi_full[sl, sl]
    A[2 * m:, 2 * m:] = R_th_full[sl, sl]

    B[:m, :m] = np.eye(m)
    B[m:2 * m, :m] = CM_full[sl, sl] @ R_xi_full[sl, sl]
    B[m:2 * m, m:2 * m] = M_full[sl, sl]
    B[m:2 * m, 2 * m:] = CM_full[sl, sl] @ R_th_full[sl, sl] + CD_full[sl, sl]
    B[2 * m:, 2 * m:] = np.eye(m)

    vals = linalg.eigvals(A, B)
    good = np.isfinite(vals) & (np.abs(vals) < 1e4)
    return float(np.max(vals[good].real))


# ---------------------------------------------------------------------------
# 2c. 1D nonlinear Lagrangian radiative-MHD collapse + KSI snapshots
# ---------------------------------------------------------------------------

_RMHD_EOS_SPLINES: Dict[str, interpolate.CubicSpline] = {}


def _get_rmhd_eos_splines() -> Tuple[interpolate.CubicSpline, interpolate.CubicSpline, float, float, float, float]:
    if not _RMHD_EOS_SPLINES:
        th_g = np.geomspace(1e-6, 1e3, 200)
        G_g = np.array([juttner_enthalpy_per_mc2(float(t)) for t in th_g])
        eth_g = G_g - 1.0 - th_g
        _RMHD_EOS_SPLINES["th_from_eth"] = interpolate.CubicSpline(np.log(eth_g), np.log(th_g))
        _RMHD_EOS_SPLINES["G_from_th"] = interpolate.CubicSpline(np.log(th_g), np.log(G_g))
        _RMHD_EOS_SPLINES["bounds"] = (float(eth_g[0]), float(eth_g[-1]), float(th_g[0]), float(th_g[-1]))
    e0, e1, t0, t1 = _RMHD_EOS_SPLINES["bounds"]
    return _RMHD_EOS_SPLINES["th_from_eth"], _RMHD_EOS_SPLINES["G_from_th"], e0, e1, t0, t1


def _eval_ksi_on_1d_snapshot(
    yc: np.ndarray,
    n_c: np.ndarray,
    B_c: np.ndarray,
    th_c: np.ndarray,
    kap_c: np.ndarray,
    sigma0: float,
    ell_D: float,
    x0_eff: float,
    k_x: float,
    delta_eff: float,
    n_cheb: int = 80,
) -> float:
    """Evaluate exact adaptive-stretch Chebyshev KSI growth rate on a nonlinear
    1D RMHD snapshot centered on the instantaneous B_z = 0 null plane."""
    _, sp_G, _, _, t0, t1 = _get_rmhd_eos_splines()
    idx_pos = int(np.searchsorted(B_c, 0.0))
    if 0 < idx_pos < len(B_c):
        w = -B_c[idx_pos - 1] / max(B_c[idx_pos] - B_c[idx_pos - 1], 1e-30)
        y_null = float(yc[idx_pos - 1] + w * (yc[idx_pos] - yc[idx_pos - 1]))
    else:
        y_null = float(yc[int(np.argmin(np.abs(B_c)))])
    y_rel = yc - y_null
    y_half = max(12.0, 6.0 / max(k_x, 0.1))
    target_dy0 = max(0.08 * min(delta_eff, 1.0), 0.005)
    s_str = 9.0
    for s_try in np.linspace(2.5, 9.0, 27):
        if y_half * s_try * (math.pi / n_cheb) / math.sinh(s_try) <= target_dy0:
            s_str = float(s_try)
            break
    y_ch, Dy_ch, dz_ch = map_sinh(n_cheb, y_half, s_stretch=s_str)
    n_i = np.interp(y_ch, y_rel, n_c, left=n_c[0], right=n_c[-1])
    B_i = np.interp(y_ch, y_rel, B_c, left=B_c[0], right=B_c[-1])
    th_i = np.interp(y_ch, y_rel, th_c, left=th_c[0], right=th_c[-1])
    kap_i = np.interp(y_ch, y_rel, kap_c, left=0.0, right=0.0)
    tau_i = np.zeros_like(y_ch)
    if np.max(kap_i) > 0.0:
        tau_i[1:] = integrate.cumulative_trapezoid(kap_i, -y_ch)
    Phi_i = np.exp(-tau_i)
    G_i = np.exp(sp_G(np.log(np.clip(th_i, t0, t1))))
    h0_i = n_i * G_i + sigma0 * (B_i * B_i)
    fy_i, nx_i, ny_i, _, _ = _eval_compton_profile(th_i, x0=x0_eff, geometry="disk")
    g_val, _, _ = solve_ksi_cheb(
        k_x, h0_i, ell_D * n_i * fy_i, Phi_i,
        ell_D * n_i * nx_i * Phi_i, ell_D * n_i * ny_i * Phi_i,
        y_ch, Dy_ch, dz_ch, y_ch,
        kappa_abs=kap_i, include_delta_tau=(np.max(kap_i) > 0.0),
    )
    return g_val


def run_1d_lagrangian_rmhd(
    label: str,
    sigma0: float,
    ncs: float,
    ell_D: float,
    tau_T: float,
    x0: float,
    t_end: float,
    k_x: float,
    include_kn: bool = True,
    cool_on: bool = True,
    bc_mode: str = "free",
    n_cells: int = 140,
    y_box: float = 24.0,
    s_stretch: float = 2.8,
    theta_bg: float = 2e-3,
    n_snaps: int = 16,
    n_cheb: int = 80,
    unit_scale: float = 1.0,
    save_final_profile: bool = False,
    theta_ssa_wing_sync: float | None = None,
) -> Dict:
    """1D nonlinear Lagrangian radiative-MHD collapse of a one-sidedly illuminated
    Harris current sheet, conserving cell particle column dm = n*dy and magnetic
    flux B_z*dy identically, with exact Synge-Juttner EOS, covariant KN radiation
    force/drag/cooling, optional SSA-floored wing synchrotron cooling, and
    adaptive-stretch Chebyshev KSI eigenvalue evaluation."""
    sp_th, sp_G, e0, e1, t0, t1 = _get_rmhd_eos_splines()
    theta_from_eth = lambda e: np.exp(sp_th(np.log(np.clip(e, e0, e1))))
    G_from_theta = lambda th_: np.exp(sp_G(np.log(np.clip(th_, t0, t1))))
    ell_B_D = (0.5 * (sigma0 / (2.0 * ncs)) * tau_T) if (ncs > 0.0 and tau_T > 0.0) else 0.0

    xi = np.linspace(-1.0, 1.0, n_cells + 1)
    y_if = y_box * np.sinh(s_stretch * xi) / math.sinh(s_stretch)
    dy0 = np.diff(y_if)
    yc0 = 0.5 * (y_if[:-1] + y_if[1:])
    sech2 = 1.0 / np.cosh(np.clip(yc0, -30.0, 30.0)) ** 2
    B0 = np.tanh(yc0)
    n_sh0 = ncs * sech2
    n0 = 1.0 + n_sh0
    p_B_up = 0.5 * sigma0
    p_th0 = theta_bg + p_B_up * sech2
    th0 = p_th0 / n0
    eth0 = G_from_theta(th0) - 1.0 - th0

    dm = n0 * dy0
    dm_sh = n_sh0 * dy0
    flux_B = B0 * dy0
    sigT_D = (tau_T / (2.0 * ncs)) if (tau_T > 0.0 and ncs > 0.0) else 0.0
    x0_eff = x0 if include_kn else 0.0
    P_ext = theta_bg + p_B_up
    fy_bg = float(_eval_compton_profile(np.array([theta_bg]), x0=x0_eff, geometry="disk")[0][0])

    M_sh = float(np.sum(dm_sh))
    cum_m = np.cumsum(dm_sh) / M_sh
    top_mask = yc0 > 0.0
    bot_mask = yc0 < 0.0
    M_top = float(np.sum(dm_sh[top_mask]))
    M_bot = float(np.sum(dm_sh[bot_mask]))

    y = y_if.copy()
    v = np.zeros(n_cells + 1)
    eth = eth0.copy()
    t = 0.0
    E_rad_lost = 0.0
    W_bdy = 0.0
    W_rad = 0.0

    def state(y_c, v_c, eth_c):
        dy = np.maximum(np.diff(y_c), 1e-6)
        n = dm / dy
        B = flux_B / dy
        th = theta_from_eth(eth_c)
        G = G_from_theta(th)
        p_th = n * th
        p_B = 0.5 * sigma0 * (B * B)
        h_cell = n * G + sigma0 * (B * B)
        dv = np.diff(v_c)
        q_av = np.where(dv < 0.0, 1.5 * h_cell * (dv * dv) + 0.20 * h_cell * np.abs(dv), 0.0)
        Pi = p_th + p_B + q_av
        fy, _, nuy, tf, pc = _eval_compton_profile(th, x0=x0_eff, geometry="disk")
        dtau = sigT_D * dm_sh * tf
        tau_top = np.cumsum(dtau[::-1])[::-1] - 0.5 * dtau
        Phi = np.exp(-tau_top)
        kap = (dm_sh / dy) * sigT_D * tf
        F_col = ell_D * (dm * fy * Phi - dy * fy_bg * Phi)
        nu_col = ell_D * dm * nuy * Phi
        return dy, n, B, th, G, h_cell, p_th, p_B, q_av, Pi, Phi, kap, F_col, nu_col, pc

    def half_width_50(y_c):
        y25 = float(np.interp(0.25, cum_m, y_c[1:]))
        y75 = float(np.interp(0.75, cum_m, y_c[1:]))
        return (y75 - y25) / (2.0 * math.atanh(0.5))

    def total_energy(y_c, v_c, eth_c):
        dy, n, B, th, G, h_cell, p_th, p_B, *_ = state(y_c, v_c, eth_c)
        E_th = float(np.sum(dm * eth_c))
        E_B = float(np.sum(p_B * dy))
        M_node = np.zeros(n_cells + 1)
        M_node[1:-1] = 0.5 * (h_cell[:-1] * dy[:-1] + h_cell[1:] * dy[1:])
        M_node[0] = 0.5 * h_cell[0] * dy[0]
        M_node[-1] = 0.5 * h_cell[-1] * dy[-1]
        E_kin = float(0.5 * np.sum(M_node * v_c * v_c))
        return E_th, E_B, E_kin

    E_th0, E_B0, E_kin0 = total_energy(y, v, eth)
    t_snaps = np.linspace(0.0, t_end, n_snaps)
    next_snap = 0
    recs = []

    def record(t_cur):
        dy, n, B, th, G, h_cell, p_th, p_B, q_av, Pi, Phi, kap, F_col, nu_col, pc = state(y, v, eth)
        yc = 0.5 * (y[:-1] + y[1:])
        d50 = half_width_50(y)
        g_cur = _eval_ksi_on_1d_snapshot(yc, n, B, th, kap, sigma0, ell_D, x0_eff, k_x, d50, n_cheb=n_cheb)
        th_avg = float(np.sum(dm_sh * th) / M_sh)
        th_top = float(np.sum(dm_sh[top_mask] * th[top_mask]) / M_top)
        th_bot = float(np.sum(dm_sh[bot_mask] * th[bot_mask]) / M_bot)
        n_avg = float(np.sum(dm_sh * n) / M_sh)
        inull = int(np.argmin(np.abs(B)))
        yn = float(yc[inull])
        mb = (yc - yn >= -6.0) & (yc - yn <= -2.0)
        mt = (yc - yn >= 2.0) & (yc - yn <= 6.0)
        Bb = float(np.mean(np.abs(B[mb]))) if np.any(mb) else float(np.abs(B[0]))
        Bt = float(np.mean(np.abs(B[mt]))) if np.any(mt) else float(np.abs(B[-1]))
        recs.append((
            t_cur, g_cur, th_avg, d50, n_avg,
            th_top / max(th_bot, 1e-12),
            float(np.sum(F_col) / p_B_up),
            (Bb / max(Bt, 1e-12)) ** 2,
        ))

    record(0.0)
    next_snap = 1
    while t < t_end - 1e-12:
        dy, n, B, th, G, h_cell, p_th, p_B, q_av, Pi, Phi, kap, F_col, nu_col, pc = state(y, v, eth)
        dt_cfl = 0.25 * float(np.min(dy))
        G_cool_max = float(np.max(ell_D * pc * Phi / np.maximum(eth, 1e-6))) if cool_on else 0.0
        dt = min(dt_cfl, 0.15 / max(G_cool_max, 1e-12), t_end - t)
        if next_snap < len(t_snaps):
            dt = min(dt, max(t_snaps[next_snap] - t, 1e-7))

        def accel(y_c, v_c, eth_c):
            dy_, n_, B_, th_, G_, h_, p_th_, p_B_, q_av_, Pi_, Phi_, kap_, F_col_, nu_col_, pc_ = state(y_c, v_c, eth_c)
            M_node = np.zeros(n_cells + 1)
            M_node[1:-1] = 0.5 * (h_[:-1] * dy_[:-1] + h_[1:] * dy_[1:])
            M_node[0] = 0.5 * h_[0] * dy_[0]
            M_node[-1] = 0.5 * h_[-1] * dy_[-1]
            F_node = np.zeros(n_cells + 1)
            F_node[1:-1] = -(Pi_[1:] - Pi_[:-1]) - 0.5 * (F_col_[:-1] + F_col_[1:])
            F_node[0] = -(Pi_[0] - P_ext) - 0.5 * F_col_[0]
            F_node[-1] = -(P_ext - Pi_[-1]) - 0.5 * F_col_[-1]
            nu_node = np.zeros(n_cells + 1)
            nu_node[1:-1] = 0.5 * (nu_col_[:-1] + nu_col_[1:])
            nu_node[0] = 0.5 * nu_col_[0]
            nu_node[-1] = 0.5 * nu_col_[-1]
            acc = F_node / np.maximum(M_node, 1e-30)
            drg = nu_node / np.maximum(M_node, 1e-30)
            if bc_mode == "anchored_bot":
                acc[0] = 0.0
                drg[0] = 0.0
            return acc, drg, -(p_th_ + q_av_) * np.diff(v_c) / dm, Phi_, F_col_, nu_col_, B_

        def _p_cool_cell(eth_try: np.ndarray, Phi_loc: np.ndarray, B_loc: np.ndarray) -> np.ndarray:
            th_t = theta_from_eth(eth_try)
            P_ic = ell_D * _eval_compton_profile(th_t, x0=x0_eff, geometry="disk")[4] * Phi_loc
            if theta_ssa_wing_sync is not None and ell_B_D > 0.0:
                f_ssa = np.where(
                    th_t > theta_ssa_wing_sync,
                    1.0 - (theta_ssa_wing_sync / np.maximum(th_t, theta_ssa_wing_sync)) ** 2,
                    0.0,
                )
                P_sy = (4.0 / 3.0) * ell_B_D * (B_loc * B_loc) * (3.0 * th_t * G_from_theta(th_t)) * f_ssa
                return P_ic + P_sy
            return P_ic

        a1, dr1, pdv1, Phi1, _, _, B1 = accel(y, v, eth)
        v_h = np.clip((v + 0.5 * dt * a1) / (1.0 + 0.5 * dt * dr1), -0.95, 0.95)
        if bc_mode == "anchored_bot":
            v_h[0] = 0.0
        y_h = y + 0.5 * dt * v_h
        if cool_on:
            eth_h = np.maximum(eth + 0.5 * dt * pdv1, 1e-5)
            n_it1 = 4 if theta_ssa_wing_sync is not None else 2
            for _ in range(n_it1):
                P_tot_t = _p_cool_cell(eth_h, Phi1, B1)
                eth_h = np.maximum(
                    (eth + 0.5 * dt * pdv1) / (1.0 + 0.5 * dt * P_tot_t / np.maximum(eth_h, 1e-8)),
                    1e-5,
                )
        else:
            eth_h = eth0.copy()

        a2, dr2, pdv2, Phi2, F2, nu2, B2 = accel(y_h, v_h, eth_h)
        v_new = np.clip((v + dt * a2) / (1.0 + dt * dr2), -0.95, 0.95)
        if bc_mode == "anchored_bot":
            v_new[0] = 0.0
        y_new = y + 0.5 * dt * (v + v_new)
        if cool_on:
            eth_base = np.maximum(eth + dt * pdv2, 1e-5)
            eth_new = eth_base.copy()
            n_it2 = 6 if theta_ssa_wing_sync is not None else 3
            for _ in range(n_it2):
                P_tot_t = _p_cool_cell(eth_new, Phi2, B2)
                eth_new = np.maximum(
                    eth_base / (1.0 + dt * P_tot_t / np.maximum(eth_new, 1e-8)),
                    1e-5,
                )
        else:
            eth_base = eth0.copy()
            eth_new = eth0.copy()

        v_mid = 0.5 * (v + v_new)
        W_bdy += dt * P_ext * ((0.0 if bc_mode == "anchored_bot" else v_mid[0]) - v_mid[-1])
        v_cell = 0.5 * (v_mid[:-1] + v_mid[1:])
        W_rad += dt * float(np.sum((-F2 - nu2 * v_cell) * v_cell))
        E_rad_lost += float(np.sum(dm * (eth_base - eth_new)))
        y, v, eth = y_new, v_new, eth_new
        t += dt
        if next_snap < len(t_snaps) and t >= t_snaps[next_snap] - 1e-9:
            record(t)
            next_snap += 1

    E_th1, E_B1, E_kin1 = total_energy(y, v, eth)
    dE_tot = (E_th1 + E_B1 + E_kin1) - (E_th0 + E_B0 + E_kin0)
    e_bal_err = (dE_tot + E_rad_lost - W_bdy - W_rad) / max(E_th0, 1e-30) if cool_on else 0.0
    arr = np.array(recs)
    Ne_cum = np.zeros(len(arr))
    Ne_cum[1:] = integrate.cumulative_trapezoid(arr[:, 1], arr[:, 0])
    out = dict(
        label=label,
        bc_mode=bc_mode,
        cool_on=cool_on,
        n_cells=n_cells,
        y_box=y_box,
        n_cheb=n_cheb,
        t_end_out=float(t_end * unit_scale),
        Ne_total=float(Ne_cum[-1]),
        gamma_initial=float(arr[0, 1] / unit_scale),
        gamma_final=float(arr[-1, 1] / unit_scale),
        theta_sh_avg_initial=float(arr[0, 2]),
        theta_sh_avg_final=float(arr[-1, 2]),
        delta50_final=float(arr[-1, 3]),
        n_sh_avg_ratio_final=float(arr[-1, 4] / arr[0, 4]),
        asym_top_over_bot_final=float(arr[-1, 5]),
        eta_drag_initial=float(arr[0, 6]),
        eta_drag_final=float(arr[-1, 6]),
        B_bot_over_top_sq_max=float(np.max(arr[:, 7])),
        B_bot_over_top_sq_final=float(arr[-1, 7]),
        energy_balance_err=float(e_bal_err),
        trajectory=dict(
            t=(arr[:, 0] * unit_scale).tolist(),
            gamma=(arr[:, 1] / unit_scale).tolist(),
            N_e=Ne_cum.tolist(),
            theta_sh_avg=arr[:, 2].tolist(),
            delta50=arr[:, 3].tolist(),
            asym_top_over_bot=arr[:, 5].tolist(),
            eta_drag=arr[:, 6].tolist(),
            B_bot_over_top_sq=arr[:, 7].tolist(),
        ),
    )
    if save_final_profile:
        dy, n, B, th, G, h_cell, p_th, p_B, q_av, Pi, Phi, kap, F_col, nu_col, pc = state(y, v, eth)
        yc = 0.5 * (y[:-1] + y[1:])
        inull = int(np.argmin(np.abs(B)))
        y_rel = yc - float(yc[inull])
        mask = np.abs(y_rel) <= 3.5
        out["final_profile"] = dict(
            y_rel=y_rel[mask].tolist(),
            n_over_ncs=(n[mask] / max(ncs, 1e-30)).tolist(),
            theta=th[mask].tolist(),
            B=B[mask].tolist(),
            Phi=Phi[mask].tolist(),
            y0_init=yc0[np.abs(yc0) <= 3.5].tolist(),
            theta_init=th0[np.abs(yc0) <= 3.5].tolist(),
            n_over_ncs_init=(n0[np.abs(yc0) <= 3.5] / max(ncs, 1e-30)).tolist(),
        )
    return out


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    results: Dict = {}

    # ------------------------------------------------------------------
    # Test 1: Exact top-hat verification against Groger+24 Eq. (1)
    # ------------------------------------------------------------------
    tophat_tests = []
    for label, theta_cs, g_D in [
        ("Groger24_Theta5_12", 5.0 / 12.0, 0.03162278),
        ("UltraRel_Theta100", 100.0, 0.01),
        ("SubRel_Theta0.05", 0.05, 0.01),
    ]:
        # Region B: sigma0 = 10 => h_B = 1 + 10 = 11
        # Region A: p_th = sigma0/2 = 5 => n_cs = 5/theta_cs
        G_A = juttner_enthalpy_per_mc2(theta_cs)
        h_A = (5.0 / theta_cs) * G_A
        h_B = 11.0
        if label == "UltraRel_Theta100":
            # Match Groger+24 h_B = B^2/4pi = 2 p_B
            h_B = 10.0
        rows = []
        for k_D in [0.1, 0.25, 0.5, 1.0, 2.0, 4.0]:
            gc, ge, rel = solve_tophat_exact_ode(k_D, g_D, h_A, h_B, eps_smooth=0.02, n=140)
            rows.append(dict(k_D=k_D, gamma_cheb=gc, gamma_eq1=ge, rel_err=rel))
        tophat_tests.append(dict(label=label, theta_cs=theta_cs, h_A=h_A, h_B=h_B, rows=rows))

    # Exact shooting cross-check on smooth sech^2 uniform-g Harris sheet
    def h_smooth_fn(yval):
        sigma0, ncs = 10.0, 12.0
        s = 1.0 / math.cosh(min(abs(yval), 30.0))
        s2 = s * s
        th = (1e-4 + 0.5 * sigma0 * s2) / (1.0 + ncs * s2)
        G = juttner_enthalpy_per_mc2(max(th, 1e-4))
        h = (1.0 + ncs * s2) * G + sigma0 * math.tanh(yval) ** 2
        # Numerical derivative of h
        dy = 1e-5
        sp = 1.0 / math.cosh(min(abs(yval + dy), 30.0))
        sm = 1.0 / math.cosh(min(abs(yval - dy), 30.0))
        thp = (1e-4 + 0.5 * sigma0 * sp * sp) / (1.0 + ncs * sp * sp)
        thm = (1e-4 + 0.5 * sigma0 * sm * sm) / (1.0 + ncs * sm * sm)
        hp = (1.0 + ncs * sp * sp) * juttner_enthalpy_per_mc2(max(thp, 1e-4)) + sigma0 * math.tanh(yval + dy) ** 2
        hm = (1.0 + ncs * sm * sm) * juttner_enthalpy_per_mc2(max(thm, 1e-4)) + sigma0 * math.tanh(yval - dy) ** 2
        return h, (hp - hm) / (2.0 * dy)

    y80, Dy80, dz80 = map_sinh(80, 12.0, s_stretch=2.5)
    z80 = y80
    h80 = np.array([h_smooth_fn(float(yv))[0] for yv in y80])
    shoot_checks = []
    for k_D in [0.125, 0.25, 0.5, 1.0, 2.0]:
        g_D = 0.03162278
        gc, _, _ = solve_ksi_cheb(
            k_D, h80, g_D * h80, np.ones_like(y80),
            np.zeros_like(y80), np.zeros_like(y80), y80, Dy80, dz80, z80
        )
        gs = solve_smooth_uniform_g_shooting(k_D, g_D, h_smooth_fn, y_half=12.0)
        shoot_checks.append(dict(
            k_D=k_D, gamma_cheb=gc, gamma_shoot=gs,
            rel_err=abs(gc - gs) / max(gs, 1e-30)
        ))

    # ------------------------------------------------------------------
    # Test 2: Exact Thomson & KN 4-force, drag, and cooling verification
    # ------------------------------------------------------------------
    drag_tests = []
    for th in [0.01, 0.4167, 1.0, 10.0, 100.0]:
        fy_b, nux_b, nuy_b, _, pc_b = compton_force_and_drag(th, x0=0.0, geometry="beam")
        fy_d, nux_d, nuy_d, _, pc_d = compton_force_and_drag(th, x0=0.0, geometry="disk")
        u2 = juttner_u2_mean(th)
        fy_b_an = 1.0 + (2.0 / 3.0) * u2
        fy_d_an = 0.5 * fy_b_an
        fy_kn, nux_kn, nuy_kn, tf_kn, pc_kn = compton_force_and_drag(th, x0=1e-3, geometry="disk")
        drag_tests.append(dict(
            theta=th, u2_mean=u2,
            fy_beam=fy_b, fy_beam_analytic=fy_b_an,
            nu_x_beam=nux_b, nu_y_beam=nuy_b,
            fy_disk=fy_d, fy_disk_analytic=fy_d_an,
            nu_x_disk=nux_d, nu_y_disk=nuy_d,
            pcool_thomson=pc_d,
            fy_disk_KN_x1e3=fy_kn, tau_fac_KN_x1e3=tf_kn,
            pcool_disk_KN_x1e3=pc_kn,
            kn_suppression=fy_kn / fy_d,
            pcool_kn_suppression=pc_kn / pc_d,
        ))

    # Test 2b: Exact covariant KN 4-force vs explicit rest-to-lab Lorentz boost
    # and isotropic KN cooling vs exact Jones (1965)/Moderski (2005) dilogarithm
    boost_checks = []
    for g_t, bdir_t, khat_t, x0_t in [
        (1.0, [0.0, 0.0, 1.0], [0.0, -1.0, 0.0], 0.5),
        (5.0, [0.6, 0.8, 0.0], [0.0, -1.0, 0.0], 0.1),
        (200.0, [0.3, -0.5, math.sqrt(0.66)], [0.2, -0.9, math.sqrt(0.15)], 0.2 / 511.0),
    ]:
        beta_v = math.sqrt(1.0 - 1.0 / (g_t * g_t)) * np.asarray(bdir_t, float)
        b2_v = float(np.dot(beta_v, beta_v))
        u_v = np.array([g_t, *(g_t * beta_v)])
        L_b = np.eye(4)
        if b2_v > 0.0:
            L_b[0, 0] = g_t
            L_b[0, 1:] = -g_t * beta_v
            L_b[1:, 0] = -g_t * beta_v
            L_b[1:, 1:] = np.eye(3) + (g_t - 1.0) / b2_v * np.outer(beta_v, beta_v)
        Linv_b = L_b.copy()
        Linv_b[0, 1:] = g_t * beta_v
        Linv_b[1:, 0] = g_t * beta_v
        k_lab = x0_t * np.array([1.0, *khat_t])
        k_rest = L_b @ k_lab
        xp_v = float(k_rest[0])
        khat_p = k_rest[1:] / xp_v
        tmp_v = np.array([1.0, 0.0, 0.0]) if abs(khat_p[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
        e1 = np.cross(khat_p, tmp_v); e1 /= np.linalg.norm(e1)
        e2 = np.cross(khat_p, e1)
        phis_t = np.linspace(0.0, 2.0 * math.pi, 16, endpoint=False)
        dp_rest = np.zeros(4)
        for m_q, wm_q in zip(_GL_MU_48, _GL_W_48):
            r_q = 1.0 / (1.0 + xp_v * (1.0 - m_q))
            dsig_q = 0.375 * r_q * r_q * (r_q + 1.0 / r_q - 1.0 + m_q * m_q)
            sm_q = math.sqrt(max(0.0, 1.0 - m_q * m_q))
            ks_mean = np.zeros(4)
            for ph_t in phis_t:
                ds_v = m_q * khat_p + sm_q * (math.cos(ph_t) * e1 + math.sin(ph_t) * e2)
                ks_mean += (xp_v * r_q) * np.array([1.0, *ds_v]) / len(phis_t)
            dp_rest += wm_q * dsig_q * (k_rest - ks_mean)
        K_direct = (xp_v / (x0_t * x0_t)) * (Linv_b @ dp_rest)
        ku_v = xp_v / x0_t
        _, R_M_v, R_c_v = kn_R_ratios(xp_v)
        K_cov = ku_v * (R_M_v * np.array([1.0, *khat_t]) - R_c_v * ku_v * u_v)
        boost_checks.append(dict(
            gamma=g_t, x0=x0_t,
            rel_err=float(np.linalg.norm(K_direct - K_cov) / np.linalg.norm(K_direct)),
        ))

    jones_checks = []
    mk_j, wk_j = np.polynomial.legendre.leggauss(48)
    for x0_j, g_j in [(1e-4, 10.0), (1e-4, 100.0), (1e-4, 1000.0), (1e-4, 10000.0), (1e-3, 1000.0), (1e-3, 10000.0)]:
        b_j = 4.0 * g_j * x0_j
        beta_j = math.sqrt(1.0 - 1.0 / (g_j * g_j))
        dg_dt = 0.0
        for m_v, wt_v in zip(mk_j, wk_j):
            ku_j = g_j * (1.0 - beta_j * m_v)
            _, RM_j, Rc_j = kn_R_ratios(ku_j * x0_j)
            dg_dt += 0.5 * wt_v * (ku_j / g_j) * (RM_j - Rc_j * ku_j * g_j)
        f_our = dg_dt / (-(4.0 / 3.0) * (g_j * g_j - 1.0))
        f_ref = _kn_f_jones_exact(b_j)
        jones_checks.append(dict(
            x0=x0_j, gamma=g_j, b=b_j, f_our=f_our, f_jones=f_ref,
            rel_err=abs(f_our - f_ref) / f_ref,
        ))

    # Field isobaric thermal stability check d ln(n P_cool) / d ln(Theta)|_P at Cyg X-1 x0 = 0.2/511
    field_stability_cygx1 = []
    x0_cyg_chk = 0.2 / 511.0
    for th_f in [1.0, 10.0, 50.0, 100.0, 200.0, 500.0]:
        _, _, _, _, pc0_f = compton_force_and_drag(th_f, x0=x0_cyg_chk, geometry="disk")
        _, _, _, _, pc1_f = compton_force_and_drag(th_f * 1.02, x0=x0_cyg_chk, geometry="disk")
        slope_P = math.log((pc1_f / (th_f * 1.02)) / (pc0_f / th_f)) / math.log(1.02)
        field_stability_cygx1.append(dict(
            theta=th_f, pcool_KN=pc0_f, dln_nPcool_dlnTheta_at_const_P=slope_P,
            isobarically_stable=bool(slope_P > 0.0),
        ))

    results["tophat_tests"] = tophat_tests
    results["shoot_checks"] = shoot_checks
    results["drag_tests"] = drag_tests
    results["kn_exact_4force_checks"] = dict(
        boost_checks=boost_checks,
        boost_max_rel_err=max(r["rel_err"] for r in boost_checks),
        jones_cooling_checks=jones_checks,
        jones_cooling_max_rel_err=max(r["rel_err"] for r in jones_checks),
        field_stability_cygx1=field_stability_cygx1,
    )
    print("[Test 1] Top-hat Groger+24 Eq. (1) max rel err:",
          max(r["rel_err"] for t in tophat_tests for r in t["rows"]), flush=True)
    print("[Test 1b] Smooth uniform-g Cheb vs DOP853 shooting max rel err:",
          max(r["rel_err"] for r in shoot_checks), flush=True)
    print("[Test 2b] Exact KN 4-force boost max err:",
          f"{results['kn_exact_4force_checks']['boost_max_rel_err']:.2e}",
          "| Jones cooling max err:",
          f"{results['kn_exact_4force_checks']['jones_cooling_max_rel_err']:.2e}", flush=True)

    # ------------------------------------------------------------------
    # Test 3: Chebyshev spectral convergence (N = 40, 64, 96, 128)
    # ------------------------------------------------------------------
    conv_rows = []
    for n_ch in [40, 64, 96, 128, 160]:
        yc, Dyc, dzc = map_sinh(n_ch, 12.0, s_stretch=2.5)
        zc = yc
        prof = build_harris_profiles(
            yc, sigma0=10.0, ncs_over_n0=12.0, ell_ext_Delta=0.05,
            tau_T_sheet=0.2, x0_ext=1e-3, geometry="disk", include_kn=True,
        )
        g_nodrag, _, _ = solve_ksi_cheb(
            0.25, prof["h_0"], prof["q_rad"], prof["Phi_rad"],
            np.zeros_like(yc), np.zeros_like(yc), yc, Dyc, dzc, zc,
            kappa_abs=prof["kappa_abs"], include_delta_tau=False,
        )
        g_drag, _, _ = solve_ksi_cheb(
            0.25, prof["h_0"], prof["q_rad"], prof["Phi_rad"],
            prof["nu_x"], prof["nu_y"], yc, Dyc, dzc, zc,
            kappa_abs=prof["kappa_abs"], include_delta_tau=False,
        )
        g_dtau, _, _ = solve_ksi_cheb(
            0.25, prof["h_0"], prof["q_rad"], prof["Phi_rad"],
            prof["nu_x"], prof["nu_y"], yc, Dyc, dzc, zc,
            kappa_abs=prof["kappa_abs"], include_delta_tau=True,
        )
        conv_rows.append(dict(
            N_cheb=n_ch, gamma_force_only=g_nodrag,
            gamma_with_drag=g_drag, gamma_with_drag_dtau=g_dtau,
        ))
    results["convergence_N_cheb"] = conv_rows
    # Also reduce n_th interpolation inside _thomson_force_bulk? Cache made it 100x faster!
    print("[Conv] N=40->160 gamma_with_drag:",
          [round(r["gamma_with_drag"], 8) for r in conv_rows], flush=True)

    # Box-size convergence y_half = 8, 12, 18 at N=96
    box_conv = []
    for yh in [8.0, 12.0, 18.0]:
        yc, Dyc, dzc = map_sinh(96, yh, s_stretch=2.5)
        zc = yc
        prof = build_harris_profiles(
            yc, sigma0=10.0, ncs_over_n0=12.0, ell_ext_Delta=0.05,
            tau_T_sheet=0.2, x0_ext=1e-3, geometry="disk", include_kn=True,
        )
        g_drag, _, _ = solve_ksi_cheb(
            0.25, prof["h_0"], prof["q_rad"], prof["Phi_rad"],
            prof["nu_x"], prof["nu_y"], yc, Dyc, dzc, zc,
        )
        box_conv.append(dict(y_half=yh, gamma_with_drag=g_drag))
    results["convergence_y_half"] = box_conv

    # ------------------------------------------------------------------
    # Sweep A: Groger+24 striped-jet Harris sheet (sigma0=10, ncs/n0=12)
    # Compare KSI (beam vs disk, force-only vs with Compton drag,
    # tau_T=0 vs 0.5 vs 2.0, delta_tau on/off) vs RDKI & tearing rates!
    # ------------------------------------------------------------------
    n_use = 96
    y96, Dy96, dz96 = map_sinh(n_use, 12.0, s_stretch=2.5)
    z96 = y96
    k_dom = 0.25  # k * Delta_cs = 0.25 (Groger+24 dominant corrugation!)
    k_scan = np.geomspace(0.05, 4.0, 17)

    # Groger+24 reference rates (units of c / Delta_cs):
    #   Delta_cs = 40 d_0, sigma0 = 10, n_cs/n_0 = 12:
    #   beta_D = c B0 / (4 pi e n_cs Delta_cs) = sqrt(sigma0) / ((n_cs/n_0) * (Delta_cs/d_0))
    #   Note: in pair plasma J = 2 e n_e v_D => B0/(4pi Delta) = n_cs e beta_D/c
    #         (Wait: check! B0/Delta = 4pi/c * (n_cs e beta_D c) => beta_D = B0/(4pi e n_cs Delta))
    #         With d_0 = sqrt(m c^2 / (4 pi n_0 e^2)) and sqrt(sigma0) = e B0 d_0 / (m c^2):
    #         beta_D = sqrt(sigma0) * (n_0/n_cs) * (d_0/Delta_cs)!
    #   Check Groger+24 App. A: eta_RDKI <= beta_D * (c / Delta_cs).
    #   For sigma0=10, n_cs/n_0=12, Delta_cs/d_0=40: beta_D = 3.162 / (12*40) = 6.59e-3!
    #   Groger+24 fiducial KSI rate eta_g = sqrt(g_0 / Delta_cs):
    #   g_0 Delta_cs / c^2 = 0.03162 -> sqrt = 0.1778 c/Delta_cs.
    #   With k Delta = 0.25, |h_tilde| ~ 1.72 => gamma_KSI ~ 0.068 c/Delta_cs!
    #   Collisionless tearing rate in relativistic pair Harris sheet (Zelenyi & Krasnoselskikh /
    #   Sironi+16): gamma_tear ~ 0.1 * (d_cs / Delta_cs)^(3/2) * (v_A / Delta_cs)
    #   with d_cs = d_0 / sqrt(n_cs/n_0) -> for Delta_cs/d_0=40, d_cs/Delta=1/138.6 -> 6.1e-5 c/Delta!
    sigma0_j, ncs_j, D_d0_j = 10.0, 12.0, 40.0
    beta_D_j = math.sqrt(sigma0_j) / (ncs_j * D_d0_j)
    d_cs_over_D_j = 1.0 / (math.sqrt(ncs_j) * D_d0_j)
    gamma_rdki_j = beta_D_j  # upper bound in c / Delta_cs
    gamma_tear_j = 0.1 * (d_cs_over_D_j ** 1.5) * math.sqrt(sigma0_j / (1.0 + sigma0_j))
    # Also macroscopic resistive tearing (S_Delta = 1e4) & plasmoid onset (S_L = 1e5, L=10 Delta)
    gamma_tear_res_S1e4 = 0.6 * (1e4 ** -0.5)
    # Effective Groger+24 g_0 for Delta_cs = 40 d_0
    g0_D_groger = (0.1 / 400.0) * math.sqrt(sigma0_j) * D_d0_j

    ell_vals = np.geomspace(1e-4, 2.0, 22)
    sweep_jet = []
    for ell_D in ell_vals:
        prof = build_harris_profiles(
            y96, sigma0=sigma0_j, ncs_over_n0=ncs_j, ell_ext_Delta=float(ell_D),
            tau_T_sheet=0.0, x0_ext=0.0, geometry="disk", include_kn=False,
        )
        g_fo, _, _ = solve_ksi_cheb(
            k_dom, prof["h_0"], prof["q_rad"], prof["Phi_rad"],
            np.zeros_like(y96), np.zeros_like(y96), y96, Dy96, dz96, z96,
        )
        g_dr, _, _ = solve_ksi_cheb(
            k_dom, prof["h_0"], prof["q_rad"], prof["Phi_rad"],
            prof["nu_x"], prof["nu_y"], y96, Dy96, dz96, z96,
        )
        # Collimated beam comparison (same net flux F_net => U_beam = 0.5 U_disk, or same U_ext)
        prof_b = build_harris_profiles(
            y96, sigma0=sigma0_j, ncs_over_n0=ncs_j, ell_ext_Delta=float(ell_D),
            tau_T_sheet=0.0, x0_ext=0.0, geometry="beam", include_kn=False,
        )
        g_beam, _, _ = solve_ksi_cheb(
            k_dom, prof_b["h_0"], prof_b["q_rad"], prof_b["Phi_rad"],
            prof_b["nu_x"], prof_b["nu_y"], y96, Dy96, dz96, z96,
        )
        # Optically thick tau_T = 1.0 (with and without delta_tau perturbation)
        prof_t1 = build_harris_profiles(
            y96, sigma0=sigma0_j, ncs_over_n0=ncs_j, ell_ext_Delta=float(ell_D),
            tau_T_sheet=1.0, x0_ext=0.0, geometry="disk", include_kn=False,
        )
        g_t1, _, _ = solve_ksi_cheb(
            k_dom, prof_t1["h_0"], prof_t1["q_rad"], prof_t1["Phi_rad"],
            prof_t1["nu_x"], prof_t1["nu_y"], y96, Dy96, dz96, z96,
            kappa_abs=prof_t1["kappa_abs"], include_delta_tau=False,
        )
        g_t1_dt, _, _ = solve_ksi_cheb(
            k_dom, prof_t1["h_0"], prof_t1["q_rad"], prof_t1["Phi_rad"],
            prof_t1["nu_x"], prof_t1["nu_y"], y96, Dy96, dz96, z96,
            kappa_abs=prof_t1["kappa_abs"], include_delta_tau=True,
        )
        sweep_jet.append(dict(
            ell_ext_Delta=float(ell_D),
            eta_drag_disk=prof["eta_drag"],
            g_A0=prof["g_A0"],
            g_B=prof["g_B"],
            g_ratio_A_to_B=prof["g_ratio_A_to_B"],
            g_A0_over_g0_groger=prof["g_A0"] / g0_D_groger,
            gamma_disk_force_only=g_fo,
            gamma_disk_with_drag=g_dr,
            gamma_beam_with_drag=g_beam,
            gamma_disk_tau1=g_t1,
            gamma_disk_tau1_dtau=g_t1_dt,
            eta_drag_tau1=prof_t1["eta_drag"],
            Gamma_cool_V_unsh=prof["Gamma_cool_V_unsh"],
            Gamma_cool_P_unsh=prof["Gamma_cool_P_unsh"],
            Gamma_cool_V_tau1_center=prof_t1["Gamma_cool_V_center"],
            Gamma_cool_P_tau1_center=prof_t1["Gamma_cool_P_center"],
            cool_V_over_gamma_disk=prof["Gamma_cool_V_unsh"] / max(g_dr, 1e-30),
            cool_P_over_gamma_disk=prof["Gamma_cool_P_unsh"] / max(g_dr, 1e-30),
            cool_V_center_over_gamma_tau1_dtau=prof_t1["Gamma_cool_V_center"] / max(g_t1_dt, 1e-30),
            cool_P_center_over_gamma_tau1_dtau=prof_t1["Gamma_cool_P_center"] / max(g_t1_dt, 1e-30),
            P_cool_over_P_rec_disk=prof["P_cool_over_P_rec"],
        ))
    # Evaluate cooling rate per unit ell_D at BOTH actual Harris center Theta(0)=(1e-4+sigma0/2)/(1+n_cs/n_0)=5/13
    # and nominal sheet-only Theta_nom = sigma0/(2 n_cs/n_0) = 5/12 for complete transparency.
    th_j_nom = sigma0_j / (2.0 * ncs_j)
    th_j_exact = (1e-4 + 0.5 * sigma0_j) / (1.0 + ncs_j)
    e_th_j = juttner_enthalpy_per_mc2(th_j_exact) - 1.0 - th_j_exact
    dG_j = juttner_dG_dTheta(th_j_exact)
    u2_j = juttner_u2_mean(th_j_exact)
    cool_V_per_ell_j = (4.0 / 3.0) * u2_j / e_th_j
    cool_P_per_ell_j = (4.0 / 3.0) * u2_j / (th_j_exact * dG_j)
    e_th_j_nom = juttner_enthalpy_per_mc2(th_j_nom) - 1.0 - th_j_nom
    cool_V_per_ell_j_nom = (4.0 / 3.0) * juttner_u2_mean(th_j_nom) / e_th_j_nom
    results["jet_reference_rates"] = dict(
        sigma0=sigma0_j, ncs_over_n0=ncs_j, Delta_over_d0=D_d0_j,
        theta_cs=float(th_j_nom),
        theta_center_exact=float(th_j_exact),
        k_dom=k_dom, g0_D_groger=g0_D_groger,
        gamma_rdki_upper=gamma_rdki_j,
        gamma_tear_collisionless=gamma_tear_j,
        gamma_tear_resistive_S1e4=gamma_tear_res_S1e4,
        Gamma_cool_V_per_ell_D=cool_V_per_ell_j,
        Gamma_cool_P_per_ell_D=cool_P_per_ell_j,
        Gamma_cool_V_per_ell_D_nom=cool_V_per_ell_j_nom,
        # Exact Harris sheet-wing synchrotron compactness identity:
        # ell_{B,Delta} = (sigma0 / (4 n_cs/n_0)) tau_T = 0.5 * Theta_nom * tau_T,
        # with exact sheet column average <U_B>_sheet / U_{B,0} = 1/3.
        ell_B_Delta_per_tau_T=float(0.5 * th_j_nom),
        sheet_avg_UB_over_UB0=1.0 / 3.0,
    )
    results["sweep_jet"] = sweep_jet

    # Find exact onset thresholds & cooling-to-growth crossovers
    def _interp_threshold(rows, key, target):
        xs = np.array([r["ell_ext_Delta"] for r in rows])
        ys = np.array([r[key] for r in rows])
        for i in range(len(ys) - 1):
            if (ys[i] - target) * (ys[i + 1] - target) <= 0.0 and ys[i + 1] > ys[i]:
                f = (math.log(target) - math.log(max(ys[i], 1e-30))) / (
                    math.log(ys[i + 1]) - math.log(max(ys[i], 1e-30))
                )
                return float(math.exp(math.log(xs[i]) + f * (math.log(xs[i + 1]) - math.log(xs[i]))))
        return None

    ell_crit_rdki = _interp_threshold(sweep_jet, "gamma_disk_with_drag", gamma_rdki_j)
    ell_crit_res = _interp_threshold(sweep_jet, "gamma_disk_with_drag", gamma_tear_res_S1e4)
    ell_crit_coll_tear = _interp_threshold(sweep_jet, "gamma_disk_with_drag", gamma_tear_j)
    ell_crit_rdki_t1 = _interp_threshold(sweep_jet, "gamma_disk_tau1_dtau", gamma_rdki_j)
    ell_crit_res_t1 = _interp_threshold(sweep_jet, "gamma_disk_tau1_dtau", gamma_tear_res_S1e4)
    ell_coolV_eq_ksi_t0 = _interp_threshold(sweep_jet, "cool_V_over_gamma_disk", 1.0)
    ell_coolP_eq_ksi_t0 = _interp_threshold(sweep_jet, "cool_P_over_gamma_disk", 1.0)
    ell_coolV_eq_ksi_t1 = _interp_threshold(sweep_jet, "cool_V_center_over_gamma_tau1_dtau", 1.0)
    ell_coolP_eq_ksi_t1 = _interp_threshold(sweep_jet, "cool_P_center_over_gamma_tau1_dtau", 1.0)
    phi_cen_t1 = math.exp(-0.5)
    results["jet_thresholds"] = dict(
        ell_D_crit_rdki=ell_crit_rdki,
        ell_D_crit_res_S1e4=ell_crit_res,
        ell_D_crit_coll_tear=ell_crit_coll_tear,
        cool_V_over_gamma_at_res_thr=float(cool_V_per_ell_j * ell_crit_res / gamma_tear_res_S1e4),
        cool_P_over_gamma_at_res_thr=float(cool_P_per_ell_j * ell_crit_res / gamma_tear_res_S1e4),
        cool_V_over_gamma_at_rdki_thr=float(cool_V_per_ell_j * ell_crit_rdki / gamma_rdki_j),
        cool_P_over_gamma_at_rdki_thr=float(cool_P_per_ell_j * ell_crit_rdki / gamma_rdki_j),
        cool_V_nom_over_gamma_at_res_thr=float(cool_V_per_ell_j_nom * ell_crit_res / gamma_tear_res_S1e4),
        cool_V_nom_over_gamma_at_rdki_thr=float(cool_V_per_ell_j_nom * ell_crit_rdki / gamma_rdki_j),
        ell_D_crit_res_S1e4_tau1_dtau=ell_crit_res_t1,
        ell_D_crit_rdki_tau1_dtau=ell_crit_rdki_t1,
        cool_V_center_over_gamma_at_res_thr_tau1=float(cool_V_per_ell_j * phi_cen_t1 * ell_crit_res_t1 / gamma_tear_res_S1e4),
        cool_P_center_over_gamma_at_res_thr_tau1=float(cool_P_per_ell_j * phi_cen_t1 * ell_crit_res_t1 / gamma_tear_res_S1e4),
        cool_V_center_over_gamma_at_rdki_thr_tau1=float(cool_V_per_ell_j * phi_cen_t1 * ell_crit_rdki_t1 / gamma_rdki_j),
        cool_P_center_over_gamma_at_rdki_thr_tau1=float(cool_P_per_ell_j * phi_cen_t1 * ell_crit_rdki_t1 / gamma_rdki_j),
        ell_D_coolV_eq_ksi_tau0=ell_coolV_eq_ksi_t0,
        ell_D_coolP_eq_ksi_tau0=ell_coolP_eq_ksi_t0,
        ell_D_coolV_center_eq_ksi_tau1=ell_coolV_eq_ksi_t1,
        ell_D_coolP_center_eq_ksi_tau1=ell_coolP_eq_ksi_t1,
    )
    print(f"[Jet] ell_D crit (tau=0): res_S1e4={ell_crit_res:.4e} (cool_V/g={results['jet_thresholds']['cool_V_over_gamma_at_res_thr']:.3f}, "
          f"cool_P/g={results['jet_thresholds']['cool_P_over_gamma_at_res_thr']:.3f}), "
          f"rdki={ell_crit_rdki:.4e} (cool_V/g={results['jet_thresholds']['cool_V_over_gamma_at_rdki_thr']:.3f}, "
          f"cool_P/g={results['jet_thresholds']['cool_P_over_gamma_at_rdki_thr']:.3f}); "
          f"cool_V=KSI at ell_D={ell_coolV_eq_ksi_t0:.4e}")

    # ------------------------------------------------------------------
    # Dispersion relation k_x scan (showing force-only vs Compton-drag
    # overdamped saturation + optical depth + 3D magnetic tension k_z)
    # ------------------------------------------------------------------
    disp_rows = []
    for ell_case in [0.005, 0.05, 0.5]:
        prof = build_harris_profiles(
            y96, sigma0=sigma0_j, ncs_over_n0=ncs_j, ell_ext_Delta=ell_case,
            tau_T_sheet=0.0, x0_ext=0.0, geometry="disk", include_kn=False,
        )
        prof_t = build_harris_profiles(
            y96, sigma0=sigma0_j, ncs_over_n0=ncs_j, ell_ext_Delta=ell_case,
            tau_T_sheet=1.0, x0_ext=0.0, geometry="disk", include_kn=False,
        )
        k_list = []
        for kv in k_scan:
            gfo, _, _ = solve_ksi_cheb(
                float(kv), prof["h_0"], prof["q_rad"], prof["Phi_rad"],
                np.zeros_like(y96), np.zeros_like(y96), y96, Dy96, dz96, z96,
            )
            gdr, _, _ = solve_ksi_cheb(
                float(kv), prof["h_0"], prof["q_rad"], prof["Phi_rad"],
                prof["nu_x"], prof["nu_y"], y96, Dy96, dz96, z96,
            )
            gt1, _, _ = solve_ksi_cheb(
                float(kv), prof_t["h_0"], prof_t["q_rad"], prof_t["Phi_rad"],
                prof_t["nu_x"], prof_t["nu_y"], y96, Dy96, dz96, z96,
            )
            # Uniform-g Groger+24 Eq. (1) equivalent using g = g_A0
            gg = groger24_eq1_growth(
                float(kv), prof["g_A0"], float(np.max(prof["h_0"])), float(prof["h_0"][0])
            )
            k_list.append(dict(
                k_D=float(kv), gamma_force_only=gfo, gamma_with_drag=gdr,
                gamma_tau1=gt1, gamma_groger_gA0=gg,
            ))
        disp_rows.append(dict(ell_ext_Delta=ell_case, eta_drag=prof["eta_drag"], modes=k_list))
    results["dispersion_scans"] = disp_rows

    # 3D magnetic tension cutoff k_z for ell_D = 0.05, k_x = 0.25
    prof_kz = build_harris_profiles(
        y96, sigma0=sigma0_j, ncs_over_n0=ncs_j, ell_ext_Delta=0.05,
        tau_T_sheet=0.0, x0_ext=0.0, geometry="disk", include_kn=False,
    )
    kz_rows = []
    # Tension prefactor: B_up^2 / (4 pi) = sigma0 in our units!
    for kz in [0.0, 0.005, 0.01, 0.02, 0.03, 0.04, 0.06, 0.08, 0.12]:
        gkz, okz, _ = solve_ksi_cheb(
            k_dom, prof_kz["h_0"], prof_kz["q_rad"], prof_kz["Phi_rad"],
            prof_kz["nu_x"], prof_kz["nu_y"], y96, Dy96, dz96, z96,
            k_z=kz, B0=prof_kz["B0"], vA_pref=sigma0_j,
        )
        kz_rows.append(dict(k_z_D=kz, gamma=gkz, omega_osc=okz))
    results["tension_kz_scan"] = kz_rows

    # Pure thermal-inertia Compton-drag KSI (n_cs = 0, ZERO density jump!)
    prof_nodj = build_harris_profiles(
        y96, sigma0=10.0, ncs_over_n0=0.0, ell_ext_Delta=0.05,
        tau_T_sheet=0.0, x0_ext=0.0, geometry="disk", include_kn=False,
    )
    g_nodj_fo, _, _ = solve_ksi_cheb(
        0.25, prof_nodj["h_0"], prof_nodj["q_rad"], prof_nodj["Phi_rad"],
        np.zeros_like(y96), np.zeros_like(y96), y96, Dy96, dz96, z96,
    )
    g_nodj_dr, _, _ = solve_ksi_cheb(
        0.25, prof_nodj["h_0"], prof_nodj["q_rad"], prof_nodj["Phi_rad"],
        prof_nodj["nu_x"], prof_nodj["nu_y"], y96, Dy96, dz96, z96,
    )
    nodj_scan = []
    for ell_nd in [1e-5, 1e-4, 3.8e-4, 1e-3, 1e-2, 0.05]:
        p_nd = build_harris_profiles(
            y96, sigma0=10.0, ncs_over_n0=0.0, ell_ext_Delta=ell_nd,
            tau_T_sheet=0.0, x0_ext=0.0, geometry="disk", include_kn=False,
        )
        g_nd, _, _ = solve_ksi_cheb(
            0.25, p_nd["h_0"], p_nd["q_rad"], p_nd["Phi_rad"],
            p_nd["nu_x"], p_nd["nu_y"], y96, Dy96, dz96, z96,
        )
        nodj_scan.append(dict(
            ell_ext_Delta=ell_nd, eta_drag=p_nd["eta_drag"], gamma_with_drag=g_nd,
            cool_V_over_gamma=p_nd["Gamma_cool_V_unsh"] / max(g_nd, 1e-30),
            cool_P_over_gamma=p_nd["Gamma_cool_P_unsh"] / max(g_nd, 1e-30),
        ))
    results["zero_overdensity_test"] = dict(
        sigma0=10.0, ncs_over_n0=0.0, ell_ext_Delta=0.05,
        theta_cs=prof_nodj["theta_cs"],
        g_ratio_A_to_B=prof_nodj["g_ratio_A_to_B"],
        gamma_force_only=g_nodj_fo, gamma_with_drag=g_nodj_dr,
        eta_drag=prof_nodj["eta_drag"],
        Gamma_cool_V_unsh=prof_nodj["Gamma_cool_V_unsh"],
        Gamma_cool_P_unsh=prof_nodj["Gamma_cool_P_unsh"],
        cool_V_over_gamma=prof_nodj["Gamma_cool_V_unsh"] / max(g_nodj_dr, 1e-30),
        cool_P_over_gamma=prof_nodj["Gamma_cool_P_unsh"] / max(g_nodj_dr, 1e-30),
        ell_scan=nodj_scan,
    )
    print(f"[No-overdensity KSI] Theta_cs={prof_nodj['theta_cs']:.2f}, gamma_dr={g_nodj_dr:.4e}, "
          f"gA/gB={prof_nodj['g_ratio_A_to_B']:.1f}, cool_V/g={results['zero_overdensity_test']['cool_V_over_gamma']:.2f}")

    # ------------------------------------------------------------------
    # Sweep B: Cyg X-1 BH corona (Rohoza+26 2611.05307 parameters!)
    # B = 1e8 G, R = 2.5e6 cm, sigma0 = 2000, w/R = beta_rec = 0.1
    # External accretion disk photons: kT_disk = 0.2 keV (x0 = 3.91e-4)
    # Optical depth tau_T = 0.3, 1.0, 3.0; ell_disk_R = 0.01 .. 100
    # ------------------------------------------------------------------
    sigma0_c = 2000.0
    Delta_over_R = 0.05  # w = 2*Delta = 0.1 R (beta_rec = 0.1)
    x0_disk = 0.2 / 511.0  # 0.2 keV hard-state disk seed photons
    cyg_rows = []
    for tau_T in [0.3, 1.0, 3.0]:
        for theta_cs_tgt in [10.0, 50.0, 200.0]:
            ncs_c = sigma0_c / (2.0 * theta_cs_tgt)
            for ell_d_R in [0.01, 0.1, 1.0, 10.0, 100.0]:
                ell_d_D = ell_d_R * Delta_over_R
                prof = build_harris_profiles(
                    y96, sigma0=sigma0_c, ncs_over_n0=ncs_c,
                    ell_ext_Delta=ell_d_D, tau_T_sheet=tau_T,
                    x0_ext=x0_disk, geometry="disk", include_kn=True,
                )
                prof_th = build_harris_profiles(
                    y96, sigma0=sigma0_c, ncs_over_n0=ncs_c,
                    ell_ext_Delta=ell_d_D, tau_T_sheet=tau_T,
                    x0_ext=x0_disk, geometry="disk", include_kn=False,
                )
                g_fo, _, _ = solve_ksi_cheb(
                    0.5, prof["h_0"], prof["q_rad"], prof["Phi_rad"],
                    np.zeros_like(y96), np.zeros_like(y96), y96, Dy96, dz96, z96,
                )
                g_dr, _, vec_dr = solve_ksi_cheb(
                    0.5, prof["h_0"], prof["q_rad"], prof["Phi_rad"],
                    prof["nu_x"], prof["nu_y"], y96, Dy96, dz96, z96,
                    kappa_abs=prof["kappa_abs"], include_delta_tau=True,
                )
                g_th, _, _ = solve_ksi_cheb(
                    0.5, prof_th["h_0"], prof_th["q_rad"], prof_th["Phi_rad"],
                    prof_th["nu_x"], prof_th["nu_y"], y96, Dy96, dz96, z96,
                )
                gam_R = g_dr / Delta_over_R
                # Local cooling rate at the KSI eigenmode peak y_peak
                ipk = int(np.argmax(np.abs(vec_dr)))
                e_pk = max(float(prof["G"][ipk] - 1.0 - prof["theta"][ipk]), 1e-30)
                cV_pk_R = float((ell_d_D * prof["p_cool"][ipk] * prof["Phi_rad"][ipk] / e_pk) / Delta_over_R)
                cV_T_unsh_R = prof["Gamma_cool_V_thomson_unsh"] / Delta_over_R
                e_nom = juttner_enthalpy_per_mc2(theta_cs_tgt) - 1.0 - theta_cs_tgt
                cV_T_nom_R = ((4.0 / 3.0) * juttner_u2_mean(theta_cs_tgt) / e_nom) * ell_d_R
                cV_KN_unsh_R = prof["Gamma_cool_V_unsh"] / Delta_over_R
                cV_KN_cen_R = prof["Gamma_cool_V_center"] / Delta_over_R
                cP_KN_cen_R = prof["Gamma_cool_P_center"] / Delta_over_R
                cV_KN_avg_R = prof["Gamma_cool_V_sheet_avg"] / Delta_over_R
                drag_tag = "strong_drag_eta>0.3" if prof["eta_drag"] > 0.3 else "weak_drag"
                cool_tag = "cooling_dominated" if (cV_KN_cen_R / max(gam_R, 1e-30)) > 1.0 else "marginal_cooling"
                cyg_rows.append(dict(
                    tau_T=tau_T, theta_cs=theta_cs_tgt,
                    theta_center_exact=prof["theta_center_exact"],
                    ncs_over_n0=ncs_c,
                    ell_disk_R=ell_d_R, eta_drag=prof["eta_drag"],
                    g_ratio_A_to_B=prof["g_ratio_A_to_B"],
                    gamma_R_over_c_force_only=g_fo / Delta_over_R,
                    gamma_R_over_c_KN_drag_dtau=gam_R,
                    gamma_R_over_c_Thomson_drag=g_th / Delta_over_R,
                    Gamma_cool_V_thomson_unsh_R=cV_T_unsh_R,
                    Gamma_cool_V_thomson_nom_R=cV_T_nom_R,
                    Gamma_cool_V_KN_unsh_R=cV_KN_unsh_R,
                    Gamma_cool_V_KN_center_R=cV_KN_cen_R,
                    Gamma_cool_P_KN_center_R=cP_KN_cen_R,
                    Gamma_cool_V_KN_sheet_avg_R=cV_KN_avg_R,
                    Gamma_cool_V_KN_eigpeak_R=cV_pk_R,
                    cool_V_thomson_unsh_over_gamma=cV_T_unsh_R / max(gam_R, 1e-30),
                    cool_V_thomson_nom_over_gamma=cV_T_nom_R / max(gam_R, 1e-30),
                    cool_V_KN_unsh_over_gamma=cV_KN_unsh_R / max(gam_R, 1e-30),
                    cool_V_KN_center_over_gamma=cV_KN_cen_R / max(gam_R, 1e-30),
                    cool_P_KN_center_over_gamma=cP_KN_cen_R / max(gam_R, 1e-30),
                    cool_V_KN_sheet_avg_over_gamma=cV_KN_avg_R / max(gam_R, 1e-30),
                    cool_V_KN_eigpeak_over_gamma=cV_pk_R / max(gam_R, 1e-30),
                    P_cool_over_P_rec=prof["P_cool_over_P_rec"],
                    ell_B_Delta=float(0.5 * theta_cs_tgt * tau_T),
                    ell_B_R=float(0.5 * theta_cs_tgt * tau_T / Delta_over_R),
                    sync_sheet_avg_over_ic_T_unsh=float((theta_cs_tgt * tau_T) / (6.0 * ell_d_D)),
                    regime=drag_tag,
                    cooling_regime=cool_tag,
                ))
    results["sweep_cygx1"] = cyg_rows

    # ------------------------------------------------------------------
    # Sweep C: Coupled time-dependent isobaric radiative cooling, sheet
    # thinning (Delta_cs(t)/Delta_0 = Theta(t)/Theta_0 at const P_B and
    # conserved column density Sigma_N = 2 n_cs Delta_cs), and cumulative
    # KSI e-foldings N_e = int gamma_KSI(t) dt (fixed horizontal k_x)
    # ------------------------------------------------------------------
    def _run_isobaric_cooling(
        label: str, sigma0: float, ncs0: float, ell_D0: float,
        tau_T: float, x0_ext: float, k_D0: float, include_kn: bool,
        unit_scale: float = 1.0, n_cheb_cool: int = 96, n_pts: int = 24,
        competing_rates: Dict[str, float] | None = None,
    ) -> Dict:
        theta0 = sigma0 / (2.0 * ncs0)
        th_end = min(0.05 * theta0, 0.05) if theta0 > 1.0 else 0.05 * theta0
        c_max = theta0 / th_end
        if c_max > 25.0:
            n_lo = max(14, int(0.65 * n_pts))
            n_hi = max(6, n_pts - n_lo)
            comp_pts = np.unique(np.concatenate([
                np.geomspace(1.0, 12.0, n_lo),
                np.geomspace(12.0, c_max, n_hi + 1)[1:],
            ]))
        else:
            comp_pts = np.geomspace(1.0, c_max, n_pts)
        ths = theta0 / comp_pts
        gams, h_avgs, pc_avgs, etas = [], [], [], []
        for th in ths:
            scale = float(th) / theta0
            ncs_t = sigma0 / (2.0 * float(th))
            ell_Dt = ell_D0 * scale
            k_Dt = k_D0 * scale
            y_a, Dy_a, dz_a = map_adaptive(n_cheb_cool, k_Dt)
            p_a = build_harris_profiles(
                y_a, sigma0=sigma0, ncs_over_n0=ncs_t, ell_ext_Delta=ell_Dt,
                tau_T_sheet=tau_T, x0_ext=x0_ext, geometry="disk", include_kn=include_kn,
            )
            g_dim, _, _ = solve_ksi_cheb(
                k_Dt, p_a["h_0"], p_a["q_rad"], p_a["Phi_rad"],
                p_a["nu_x"], p_a["nu_y"], y_a, Dy_a, dz_a, y_a,
                kappa_abs=p_a["kappa_abs"], include_delta_tau=(tau_T > 0.0),
            )
            gams.append(g_dim / scale)  # in c / Delta_0
            h_avgs.append(p_a["h_th_sheet_avg"])
            pc_avgs.append(p_a["pc_sheet_avg"])
            etas.append(p_a["eta_drag"])
        gams_a = np.array(gams)
        h_a = np.array(h_avgs)
        pc_a = np.array(pc_avgs)
        # Energetically exact smooth-Harris isobaric cooling: dh_avg/dt = -ell_D0 * pc_avg
        # Use O(h^4) CubicSpline integration over u = ln(theta0 / theta) on a dense 400-pt mesh
        u_pts = np.log(comp_pts)
        sp_h = interpolate.CubicSpline(u_pts, h_a)
        sp_pc = interpolate.CubicSpline(u_pts, np.log(np.maximum(pc_a, 1e-30)))
        sp_g = interpolate.CubicSpline(u_pts, np.log(np.maximum(gams_a, 1e-30)))
        u_dense = np.linspace(0.0, float(u_pts[-1]), 400)
        dh_du_dense = -sp_h(u_dense, 1)  # positive since h decreases with u
        inv_rate_dense = dh_du_dense / np.maximum(ell_D0 * np.exp(sp_pc(u_dense)), 1e-30)
        g_dense = np.exp(sp_g(u_dense))
        t_dense = np.zeros_like(u_dense)
        Ne_dense = np.zeros_like(u_dense)
        t_dense[1:] = integrate.cumulative_trapezoid(inv_rate_dense, u_dense)
        Ne_dense[1:] = integrate.cumulative_trapezoid(g_dense * inv_rate_dense, u_dense)
        t_arr = np.interp(u_pts, u_dense, t_dense)
        N_e = np.interp(u_pts, u_dense, Ne_dense)
        t_out = t_arr * unit_scale
        g_out = gams_a / unit_scale  # c / R if unit_scale = Delta_0/R, else c / Delta_0
        t_dense_out = t_dense * unit_scale
        g_dense_out = g_dense / unit_scale
        u_e = 1.0  # ln(e)
        u_10 = math.log(10.0)
        out = dict(
            label=label, sigma0=sigma0, theta0=theta0, ell_D0=ell_D0,
            tau_T=tau_T, k_D0=k_D0, unit_scale=unit_scale, n_cheb=n_cheb_cool, n_pts=len(ths),
            gamma_initial=float(g_out[0]),
            gamma_at_th0_over_e=float(np.interp(u_e, u_dense, g_dense_out)),
            gamma_cold_end=float(g_out[-1]),
            t_to_th0_over_e=float(np.interp(u_e, u_dense, t_dense_out)),
            Ne_to_th0_over_e=float(np.interp(u_e, u_dense, Ne_dense)),
            t_to_0p1_th0=float(np.interp(u_10, u_dense, t_dense_out)),
            Ne_to_0p1_th0=float(np.interp(u_10, u_dense, Ne_dense)),
            Ne_at_t1=float(np.interp(1.0, t_dense_out, Ne_dense)),
            trajectory=dict(
                theta=ths.tolist(),
                t=t_out.tolist(),
                gamma=g_out.tolist(),
                N_e=N_e.tolist(),
                eta_drag=etas,
            ),
        )
        if competing_rates is not None:
            comp_dense = np.exp(u_dense)
            for cname, (g0_c, pwr) in competing_rates.items():
                Ne_c = np.zeros_like(u_dense)
                Ne_c[1:] = integrate.cumulative_trapezoid(g0_c * (comp_dense ** pwr) * inv_rate_dense, u_dense)
                out[f"Ne_{cname}_to_th0_over_e"] = float(np.interp(u_e, u_dense, Ne_c))
                out[f"Ne_{cname}_to_0p1_th0"] = float(np.interp(u_10, u_dense, Ne_c))
        return out

    jet_comp = dict(
        rdki=(gamma_rdki_j, 1.0),
        tear_res_S1e4=(gamma_tear_res_S1e4, 1.5),
        tear_coll=(gamma_tear_j, 1.75),
    )
    iso_jet = [
        _run_isobaric_cooling("jet_res_tear_thr_tau0", sigma0_j, ncs_j, ell_crit_res, 0.0, 0.0, k_dom, False, 1.0, 96, 24, jet_comp),
        _run_isobaric_cooling("jet_rdki_thr_tau0", sigma0_j, ncs_j, ell_crit_rdki, 0.0, 0.0, k_dom, False, 1.0, 96, 24, jet_comp),
        _run_isobaric_cooling("jet_mid_window_ell2e-3_tau0", sigma0_j, ncs_j, 2.0e-3, 0.0, 0.0, k_dom, False, 1.0, 96, 24, jet_comp),
        _run_isobaric_cooling("jet_strong_cool_ell0.05_tau0", sigma0_j, ncs_j, 0.05, 0.0, 0.0, k_dom, False, 1.0, 96, 24, jet_comp),
        _run_isobaric_cooling("jet_rdki_thr_tau1", sigma0_j, ncs_j, ell_crit_rdki_t1, 1.0, 0.0, k_dom, False, 1.0, 96, 24, jet_comp),
    ]
    iso_cygx1 = []
    for th_c in [10.0, 50.0, 200.0]:
        ncs_c = sigma0_c / (2.0 * th_c)
        for ell_d_R in [0.01, 0.1]:
            iso_cygx1.append(_run_isobaric_cooling(
                f"cygx1_Th{int(th_c)}_ell{ell_d_R:g}_tau1",
                sigma0_c, ncs_c, ell_d_R * Delta_over_R, 1.0, x0_disk, 0.5, True,
                unit_scale=Delta_over_R, n_cheb_cool=96, n_pts=24,
            ))
    # Resolution & trajectory-quadrature convergence check (n_cheb=96,n_pts=24 vs n_cheb=128,n_pts=36)
    conv_iso_cyg = _run_isobaric_cooling(
        "cygx1_Th200_ell0.01_tau1_ref", sigma0_c, 5.0, 0.01 * Delta_over_R,
        1.0, x0_disk, 0.5, True, unit_scale=Delta_over_R, n_cheb_cool=128, n_pts=36,
    )
    results["isobaric_cooling_ksi"] = dict(
        striped_jet=iso_jet,
        cygx1_tau1=iso_cygx1,
        convergence_check_refined=dict(
            label=conv_iso_cyg["label"],
            Ne_to_th0_over_e_head=iso_cygx1[4]["Ne_to_th0_over_e"],
            Ne_to_th0_over_e_ref=conv_iso_cyg["Ne_to_th0_over_e"],
            t_to_th0_over_e_head=iso_cygx1[4]["t_to_th0_over_e"],
            t_to_th0_over_e_ref=conv_iso_cyg["t_to_th0_over_e"],
            gamma_cold_head=iso_cygx1[4]["gamma_cold_end"],
            gamma_cold_ref=conv_iso_cyg["gamma_cold_end"],
            rel_diff_Ne=abs(conv_iso_cyg["Ne_to_th0_over_e"] - iso_cygx1[4]["Ne_to_th0_over_e"]) / iso_cygx1[4]["Ne_to_th0_over_e"],
        ),
    )
    print("[Isobaric Cooling KSI] Striped jet (to th0/e):",
          [(r["label"], round(r["Ne_to_th0_over_e"], 3), round(r["Ne_rdki_to_th0_over_e"], 2)) for r in iso_jet], flush=True)
    print("[Isobaric Cooling KSI] Cyg X-1 tau=1 (to th0/e & t=1 R/c):",
          [(r["label"], round(r["Ne_to_th0_over_e"], 3), round(r["Ne_at_t1"], 3)) for r in iso_cygx1], flush=True)

    # ------------------------------------------------------------------
    # Sweep D: Coupled 3-field linearized thermal-radiative KSI for
    # thermally balanced heated sheets (closures H1 & H2)
    # ------------------------------------------------------------------
    p_chk0 = build_harris_profiles(
        y96, sigma0=sigma0_c, ncs_over_n0=100.0, ell_ext_Delta=0.01 * Delta_over_R,
        tau_T_sheet=1.0, x0_ext=x0_disk, geometry="disk", theta_bg=2e-3, include_kn=True,
    )
    g_fix0, _, _ = solve_ksi_cheb(
        0.5, p_chk0["h_0"], p_chk0["q_rad"], p_chk0["Phi_rad"],
        p_chk0["nu_x"], p_chk0["nu_y"], y96, Dy96, dz96, z96,
        kappa_abs=p_chk0["kappa_abs"], include_delta_tau=True,
    )
    g_c0, _, _ = solve_ksi_thermal_coupled(
        0.5, y96, Dy96, sigma0_c, 100.0, 0.01 * Delta_over_R, 1.0, x0_disk,
        geometry="disk", include_kn=True, closure="H1", cool_scale=0.0, theta_bg=2e-3,
    )
    th_jet_rows = []
    for tau_T_j, ell_Dj, lbl_j in [
        (0.0, ell_crit_rdki, "jet_rdki_thr_tau0"),
        (0.0, 0.05, "jet_ell0.05_tau0"),
        (1.0, ell_crit_rdki_t1, "jet_rdki_thr_tau1"),
        (1.0, 0.05, "jet_ell0.05_tau1"),
    ]:
        pf = build_harris_profiles(
            y96, sigma0=sigma0_j, ncs_over_n0=ncs_j, ell_ext_Delta=ell_Dj,
            tau_T_sheet=tau_T_j, x0_ext=0.0, geometry="disk", theta_bg=2e-3, include_kn=False,
        )
        gf, _, _ = solve_ksi_cheb(
            k_dom, pf["h_0"], pf["q_rad"], pf["Phi_rad"], pf["nu_x"], pf["nu_y"],
            y96, Dy96, dz96, z96, kappa_abs=pf["kappa_abs"], include_delta_tau=(tau_T_j > 0.0),
        )
        g1, _, r1 = solve_ksi_thermal_coupled(
            k_dom, y96, Dy96, sigma0_j, ncs_j, ell_Dj, tau_T_j, 0.0,
            geometry="disk", include_kn=False, closure="H1", theta_bg=2e-3,
        )
        g2, _, r2 = solve_ksi_thermal_coupled(
            k_dom, y96, Dy96, sigma0_j, ncs_j, ell_Dj, tau_T_j, 0.0,
            geometry="disk", include_kn=False, closure="H2", theta_bg=2e-3,
        )
        th_jet_rows.append(dict(
            label=lbl_j, tau_T=tau_T_j, ell_D=float(ell_Dj),
            gamma_fixed_T=gf, gamma_H1=g1, gamma_H2=g2,
            rel_shift_H1_pct=(g1 / gf - 1.0) * 100.0,
            rel_shift_H2_pct=(g2 / gf - 1.0) * 100.0,
            max_th_over_xi_H1=r1, max_th_over_xi_H2=r2,
        ))
    th_cyg_rows = []
    for th_c in [10.0, 50.0, 200.0]:
        ncs_c = sigma0_c / (2.0 * th_c)
        for ell_d_R in [0.01, 0.1]:
            pf = build_harris_profiles(
                y96, sigma0=sigma0_c, ncs_over_n0=ncs_c, ell_ext_Delta=ell_d_R * Delta_over_R,
                tau_T_sheet=1.0, x0_ext=x0_disk, geometry="disk", theta_bg=2e-3, include_kn=True,
            )
            gf, _, _ = solve_ksi_cheb(
                0.5, pf["h_0"], pf["q_rad"], pf["Phi_rad"], pf["nu_x"], pf["nu_y"],
                y96, Dy96, dz96, z96, kappa_abs=pf["kappa_abs"], include_delta_tau=True,
            )
            g1, _, r1 = solve_ksi_thermal_coupled(
                0.5, y96, Dy96, sigma0_c, ncs_c, ell_d_R * Delta_over_R, 1.0, x0_disk,
                geometry="disk", include_kn=True, closure="H1", theta_bg=2e-3,
            )
            g2, _, r2 = solve_ksi_thermal_coupled(
                0.5, y96, Dy96, sigma0_c, ncs_c, ell_d_R * Delta_over_R, 1.0, x0_disk,
                geometry="disk", include_kn=True, closure="H2", theta_bg=2e-3,
            )
            th_cyg_rows.append(dict(
                theta_cs=th_c, ell_disk_R=ell_d_R,
                gamma_fixed_T_R=gf / Delta_over_R,
                gamma_H1_R=g1 / Delta_over_R,
                gamma_H2_R=g2 / Delta_over_R,
                rel_shift_H1_pct=(g1 / gf - 1.0) * 100.0,
                rel_shift_H2_pct=(g2 / gf - 1.0) * 100.0,
                max_th_over_xi_H1=r1, max_th_over_xi_H2=r2,
            ))
    th_conv = []
    for n_c in [64, 96, 128]:
        yc_, Dyc_, _ = map_sinh(n_c, 12.0, s_stretch=2.5)
        g1_, _, _ = solve_ksi_thermal_coupled(
            0.5, yc_, Dyc_, sigma0_c, 20.0, 0.01 * Delta_over_R, 1.0, x0_disk,
            geometry="disk", include_kn=True, closure="H1", theta_bg=2e-3,
        )
        g2_, _, _ = solve_ksi_thermal_coupled(
            0.5, yc_, Dyc_, sigma0_c, 20.0, 0.01 * Delta_over_R, 1.0, x0_disk,
            geometry="disk", include_kn=True, closure="H2", theta_bg=2e-3,
        )
        th_conv.append(dict(N_cheb=n_c, gamma_H1_R=g1_ / Delta_over_R, gamma_H2_R=g2_ / Delta_over_R))
    # Independent 201-node 2nd-order FD cross-check
    fd_th_checks = []
    for lbl_fd, sig_f, ncs_f, ell_f, tau_f, x0_f, kx_f, kn_f, us_f, ref_h1, ref_h2 in [
        ("jet_rdki_thr_tau1", sigma0_j, ncs_j, ell_crit_rdki_t1, 1.0, 0.0, k_dom, False, 1.0,
         th_jet_rows[2]["gamma_H1"], th_jet_rows[2]["gamma_H2"]),
        ("cygx1_Th50_ell0.01_tau1", sigma0_c, 20.0, 0.01 * Delta_over_R, 1.0, x0_disk, 0.5, True, Delta_over_R,
         th_cyg_rows[2]["gamma_H1_R"], th_cyg_rows[2]["gamma_H2_R"]),
    ]:
        fd1 = solve_ksi_thermal_coupled_fd(
            kx_f, sig_f, ncs_f, ell_f, tau_f, x0_f, "disk", kn_f, "H1", n_fd=201
        ) / us_f
        fd2 = solve_ksi_thermal_coupled_fd(
            kx_f, sig_f, ncs_f, ell_f, tau_f, x0_f, "disk", kn_f, "H2", n_fd=201
        ) / us_f
        fd_th_checks.append(dict(
            label=lbl_fd, n_fd=201,
            cheb_H1=ref_h1, fd_H1=fd1, rel_diff_H1=(fd1 - ref_h1) / ref_h1,
            cheb_H2=ref_h2, fd_H2=fd2, rel_diff_H2=(fd2 - ref_h2) / ref_h2,
        ))
    results["thermal_coupled_ksi"] = dict(
        cool_scale_zero_rel_diff=float(abs(g_c0 - g_fix0) / g_fix0),
        striped_jet=th_jet_rows,
        cygx1_tau1=th_cyg_rows,
        convergence_N_cheb=th_conv,
        fd_cross_check=fd_th_checks,
    )
    print(f"[3-Field Thermal KSI] cool=0 diff={results['thermal_coupled_ksi']['cool_scale_zero_rel_diff']:.2e}; "
          f"Jet tau=1 RDKI H1/H2={th_jet_rows[2]['rel_shift_H1_pct']:+.2f}%/{th_jet_rows[2]['rel_shift_H2_pct']:+.2f}%; "
          f"CygX1 Th=50 ell=0.01 H1/H2={th_cyg_rows[2]['rel_shift_H1_pct']:+.2f}%/{th_cyg_rows[2]['rel_shift_H2_pct']:+.2f}%", flush=True)

    # ------------------------------------------------------------------
    # Sweep E: 1D nonlinear Lagrangian radiative-MHD collapse + KSI
    # (non-reflecting y_box=24 > v_fast * 1 R/c = 20 Delta_0)
    # ------------------------------------------------------------------
    rmhd_cyg = []
    for th_c in [10.0, 50.0, 200.0]:
        ncs_c = sigma0_c / (2.0 * th_c)
        for ell_d_R in [0.01, 0.1]:
            save_prof = (abs(th_c - 50.0) < 1e-6 and abs(ell_d_R - 0.1) < 1e-6)
            rmhd_cyg.append(run_1d_lagrangian_rmhd(
                f"cygx1_Th{int(th_c)}_ell{ell_d_R:g}_tau1",
                sigma0_c, ncs_c, ell_d_R * Delta_over_R, 1.0, x0_disk,
                t_end=1.0 / Delta_over_R, k_x=0.5, include_kn=True, cool_on=True,
                bc_mode="free", n_cells=140, y_box=24.0, s_stretch=2.8,
                n_snaps=16, n_cheb=80, unit_scale=Delta_over_R,
                save_final_profile=save_prof,
            ))
    rmhd_anch_off = run_1d_lagrangian_rmhd(
        "cygx1_Th200_ell0.1_tau1_anchored_coolOFF",
        sigma0_c, 5.0, 0.1 * Delta_over_R, 1.0, x0_disk,
        t_end=1.0 / Delta_over_R, k_x=0.5, include_kn=True, cool_on=False,
        bc_mode="anchored_bot", n_cells=160, y_box=24.0, s_stretch=2.8,
        n_snaps=16, n_cheb=80, unit_scale=Delta_over_R,
    )
    rmhd_anch_on = run_1d_lagrangian_rmhd(
        "cygx1_Th200_ell0.1_tau1_anchored_coolON",
        sigma0_c, 5.0, 0.1 * Delta_over_R, 1.0, x0_disk,
        t_end=1.0 / Delta_over_R, k_x=0.5, include_kn=True, cool_on=True,
        bc_mode="anchored_bot", n_cells=160, y_box=24.0, s_stretch=2.8,
        n_snaps=16, n_cheb=80, unit_scale=Delta_over_R,
    )
    rmhd_jet_sc = run_1d_lagrangian_rmhd(
        "jet_strong_cool_ell0.05_tau0",
        sigma0_j, ncs_j, 0.05, 0.0, 0.0,
        t_end=iso_jet[3]["t_to_th0_over_e"], k_x=k_dom, include_kn=False, cool_on=True,
        bc_mode="free", n_cells=140, y_box=12.0, s_stretch=2.4,
        n_snaps=16, n_cheb=80, unit_scale=1.0,
    )
    rmhd_conv_ref = run_1d_lagrangian_rmhd(
        "cygx1_Th50_ell0.1_tau1_nc200",
        sigma0_c, 20.0, 0.1 * Delta_over_R, 1.0, x0_disk,
        t_end=1.0 / Delta_over_R, k_x=0.5, include_kn=True, cool_on=True,
        bc_mode="free", n_cells=200, y_box=24.0, s_stretch=2.8,
        n_snaps=16, n_cheb=96, unit_scale=Delta_over_R,
    )
    # SSA-floored wing synchrotron cooling check (Theta_SSA=1.0 ~ gamma_SSA=3.3, odd n_cells=141 for exact B_z=0 center cell)
    rmhd_ssa_sync = []
    for th_s, ell_s in [(10.0, 0.01), (50.0, 0.01), (50.0, 0.1)]:
        ncs_s = sigma0_c / (2.0 * th_s)
        rmhd_ssa_sync.append(run_1d_lagrangian_rmhd(
            f"cygx1_Th{int(th_s)}_ell{ell_s:g}_tau1_wingSync_ThSSA1",
            sigma0_c, ncs_s, ell_s * Delta_over_R, 1.0, x0_disk,
            t_end=1.0 / Delta_over_R, k_x=0.5, include_kn=True, cool_on=True,
            bc_mode="free", n_cells=141, y_box=24.0, s_stretch=2.8,
            n_snaps=16, n_cheb=80, unit_scale=Delta_over_R,
            theta_ssa_wing_sync=1.0,
        ))
    results["nonlinear_1d_rmhd_cooling"] = dict(
        cygx1_tau1=rmhd_cyg,
        anchored_bottom_strong_drag_check=dict(
            cool_off=rmhd_anch_off,
            cool_on=rmhd_anch_on,
        ),
        striped_jet_strong_cool=rmhd_jet_sc,
        wing_synchrotron_ssa_check=rmhd_ssa_sync,
        grid_convergence_check=dict(
            head_n140_nch80=dict(
                Ne_total=rmhd_cyg[3]["Ne_total"],
                theta_sh_avg_final=rmhd_cyg[3]["theta_sh_avg_final"],
                delta50_final=rmhd_cyg[3]["delta50_final"],
                asym_top_over_bot_final=rmhd_cyg[3]["asym_top_over_bot_final"],
                energy_balance_err=rmhd_cyg[3]["energy_balance_err"],
            ),
            ref_n200_nch96=dict(
                Ne_total=rmhd_conv_ref["Ne_total"],
                theta_sh_avg_final=rmhd_conv_ref["theta_sh_avg_final"],
                delta50_final=rmhd_conv_ref["delta50_final"],
                asym_top_over_bot_final=rmhd_conv_ref["asym_top_over_bot_final"],
                energy_balance_err=rmhd_conv_ref["energy_balance_err"],
            ),
            rel_diff_Ne=abs(rmhd_conv_ref["Ne_total"] - rmhd_cyg[3]["Ne_total"]) / rmhd_cyg[3]["Ne_total"],
        ),
    )
    print("[1D Nonlinear RMHD] Cyg X-1 tau=1 Ne(1 R/c):",
          [(r["label"], round(r["Ne_total"], 3), round(r["asym_top_over_bot_final"], 2), f"{r['energy_balance_err']:+.1e}")
           for r in rmhd_cyg], flush=True)
    print("[1D RMHD Wing Sync SSA=1] Ne(1 R/c):",
          [(r["label"], round(r["Ne_total"], 3), round(r["delta50_final"], 3)) for r in rmhd_ssa_sync], flush=True)
    print(f"[1D RMHD Anchored Th=200 ell=0.1] coolOFF: Ne={rmhd_anch_off['Ne_total']:.3f} (Bb/Bt)^2={rmhd_anch_off['B_bot_over_top_sq_final']:.3f} | "
          f"coolON: Ne={rmhd_anch_on['Ne_total']:.3f} (Bb/Bt)^2 max={rmhd_anch_on['B_bot_over_top_sq_max']:.3f} -> {rmhd_anch_on['B_bot_over_top_sq_final']:.3f}", flush=True)

    # ------------------------------------------------------------------
    # Sweep F: Robustness checks — Planck blackbody disk spectrum
    # (kT_disk = 0.2 keV, 8-pt Gauss-Legendre over u=eps/kT in [0.1, 20])
    # and short-wavelength k_x*Delta_0 = 0.25..6.0 cooling-vs-KSI scan
    # ------------------------------------------------------------------
    z_gl, w_gl = np.polynomial.legendre.leggauss(8)
    lnu = 0.5 * (math.log(20.0) - math.log(0.1)) * z_gl + 0.5 * (math.log(20.0) + math.log(0.1))
    u_bb = np.exp(lnu)
    w_bb = (15.0 / (math.pi ** 4)) * (u_bb ** 3 / np.expm1(u_bb)) * u_bb * 0.5 * (math.log(20.0) - math.log(0.1)) * w_gl
    w_bb /= np.sum(w_bb)
    planck_rows = []
    for th_c in [10.0, 50.0, 200.0]:
        ncs_c = sigma0_c / (2.0 * th_c)
        sech2_ = 1.0 / np.cosh(np.clip(y96, -30.0, 30.0)) ** 2
        B0_ = np.tanh(y96)
        n_tot_ = 1.0 + ncs_c * sech2_
        th_ = (1e-4 + 0.5 * sigma0_c * sech2_) / n_tot_
        G_ = np.array([juttner_enthalpy_per_mc2(float(t)) for t in th_])
        h0_ = n_tot_ * G_ + sigma0_c * (B0_ * B0_)
        fy_b = np.zeros_like(th_)
        nx_b = np.zeros_like(th_)
        ny_b = np.zeros_like(th_)
        tf_b = np.zeros_like(th_)
        pc_b = np.zeros_like(th_)
        for wu, uv in zip(w_bb, u_bb):
            fy_, nx_, ny_, tf_, pc_ = _eval_compton_profile(th_, x0=float(uv * x0_disk), geometry="disk")
            fy_b += wu * fy_
            nx_b += wu * nx_
            ny_b += wu * ny_
            tf_b += wu * tf_
            pc_b += wu * pc_
        kap_b = (1.0 / (2.0 * ncs_c)) * (ncs_c * sech2_) * tf_b
        tau_b = np.zeros_like(y96)
        tau_b[1:] = integrate.cumulative_trapezoid(kap_b, -y96)
        Phi_b = np.exp(-tau_b)
        th0_ex = (1e-4 + 0.5 * sigma0_c) / (1.0 + ncs_c)
        e0_ex = juttner_enthalpy_per_mc2(th0_ex) - 1.0 - th0_ex
        pc0_b = sum(
            float(wu) * float(_eval_compton_profile(np.array([th0_ex]), x0=float(uv * x0_disk), geometry="disk")[4][0])
            for wu, uv in zip(w_bb, u_bb)
        )
        phi0_b = float(np.interp(0.0, y96[::-1], Phi_b[::-1]))
        for ell_d_R in [0.01, 0.1]:
            ell_d_D = ell_d_R * Delta_over_R
            g_b, _, _ = solve_ksi_cheb(
                0.5, h0_, ell_d_D * n_tot_ * fy_b, Phi_b,
                ell_d_D * n_tot_ * nx_b * Phi_b, ell_d_D * n_tot_ * ny_b * Phi_b,
                y96, Dy96, dz96, z96, kappa_abs=kap_b, include_delta_tau=True,
            )
            g_b_R = g_b / Delta_over_R
            cV_b_R = (ell_d_D * pc0_b * phi0_b / e0_ex) / Delta_over_R
            planck_rows.append(dict(
                kT_disk_keV=0.2, theta_cs=th_c, ell_disk_R=ell_d_R,
                tau_KN_total=float(tau_b[-1]),
                gamma_R_over_c_planck=g_b_R,
                Gamma_cool_V_center_R_planck=cV_b_R,
                cool_V_center_over_gamma_planck=cV_b_R / max(g_b_R, 1e-30),
            ))
    results["cygx1_planck_bb_check"] = planck_rows

    kx_cool_rows = []
    pj_rdki = build_harris_profiles(
        y96, sigma0=sigma0_j, ncs_over_n0=ncs_j, ell_ext_Delta=ell_crit_rdki,
        tau_T_sheet=0.0, x0_ext=0.0, geometry="disk", include_kn=False,
    )
    pc_cases = [
        (th_c, ell_d_R, build_harris_profiles(
            y96, sigma0=sigma0_c, ncs_over_n0=sigma0_c / (2.0 * th_c),
            ell_ext_Delta=ell_d_R * Delta_over_R, tau_T_sheet=1.0,
            x0_ext=x0_disk, geometry="disk", include_kn=True,
        ))
        for th_c in [10.0, 50.0, 200.0] for ell_d_R in [0.01, 0.1]
    ]
    for kD_s in [0.25, 0.5, 1.0, 2.0, 4.0, 6.0]:
        gj_s, _, _ = solve_ksi_cheb(
            kD_s, pj_rdki["h_0"], pj_rdki["q_rad"], pj_rdki["Phi_rad"],
            pj_rdki["nu_x"], pj_rdki["nu_y"], y96, Dy96, dz96, z96,
        )
        row_k = dict(
            k_x_Delta=kD_s,
            jet_rdki_gamma=gj_s,
            jet_rdki_cool_V_over_gamma=pj_rdki["Gamma_cool_V_unsh"] / max(gj_s, 1e-30),
            cygx1={},
        )
        for th_c, ell_d_R, p_c in pc_cases:
            gc_s, _, _ = solve_ksi_cheb(
                kD_s, p_c["h_0"], p_c["q_rad"], p_c["Phi_rad"],
                p_c["nu_x"], p_c["nu_y"], y96, Dy96, dz96, z96,
                kappa_abs=p_c["kappa_abs"], include_delta_tau=True,
            )
            row_k["cygx1"][f"Th{int(th_c)}_ell{ell_d_R:g}"] = dict(
                gamma_R=gc_s / Delta_over_R,
                cool_V_center_over_gamma=p_c["Gamma_cool_V_center"] / max(gc_s, 1e-30),
            )
        kx_cool_rows.append(row_k)
    results["short_wavelength_cooling_check"] = kx_cool_rows
    print("[Planck BB kT=0.2 keV] Cyg X-1 cV_cen/gamma:",
          [(int(r["theta_cs"]), r["ell_disk_R"], round(r["gamma_R_over_c_planck"], 3), round(r["cool_V_center_over_gamma_planck"], 2))
           for r in planck_rows], flush=True)

    # ------------------------------------------------------------------
    # Sweep G: Direct non-autonomous 2D time-domain IVP in co-moving
    # collapse frame y_tilde = y / Delta(t) + exact L_inf propagator bound
    # (tests WKB eigenvalue integral vs non-adiabatic / non-normal growth)
    # ------------------------------------------------------------------
    def _run_comoving_2d_ivp(th0_nom: float, ell_R: float, n_ch: int = 64, n_st: int = 80) -> Dict:
        iso_r = [r for r in iso_cygx1 if r["label"] == f"cygx1_Th{int(th0_nom)}_ell{ell_R:g}_tau1"][0]
        t_tr = np.array(iso_r["trajectory"]["t"]) / Delta_over_R
        th_tr = np.array(iso_r["trajectory"]["theta"])
        sp_th_t = interpolate.CubicSpline(t_tr, np.log(th_tr))
        t_end_ivp = 1.0 / Delta_over_R
        sc_min = float(np.exp(sp_th_t(t_end_ivp))) / th0_nom
        y_i, Dy_i, _ = map_adaptive(n_ch, 0.5 * sc_min)
        ni = len(y_i)
        mi = ni - 2
        sli = slice(1, ni - 1)
        D_ti = -Dy_i[1:, 1:]
        Int_i = np.zeros((ni, ni))
        Int_i[1:, 1:] = np.linalg.inv(D_ti)
        ell_D0_i = ell_R * Delta_over_R

        def ops_ivp(tc: float):
            thc = float(np.exp(sp_th_t(min(tc, float(t_tr[-1])))))
            sc = thc / th0_nom
            kt = 0.5 * sc
            kt2 = kt * kt
            p_i = build_harris_profiles(
                y_i, sigma0=sigma0_c, ncs_over_n0=sigma0_c / (2.0 * thc),
                ell_ext_Delta=ell_D0_i * sc, tau_T_sheet=1.0,
                x0_ext=x0_disk, geometry="disk", include_kn=True,
            )
            rho = p_i["h_0"]
            q = p_i["q_rad"]
            Phi = p_i["Phi_rad"]
            nx = p_i["nu_x"]
            ny = p_i["nu_y"]
            kap = p_i["kappa_abs"]
            Mt = (-(Dy_i @ (rho[:, None] * Dy_i)) + kt2 * np.diag(rho))[sli, sli]
            Dt = ((-(Dy_i @ (nx[:, None] * Dy_i)) + kt2 * np.diag(ny))[sli, sli]) / sc
            Kf = kt2 * np.diag((Dy_i @ q) * Phi)
            dk = Dy_i @ kap
            Kf = Kf - kt2 * ((q * Phi)[:, None] * (Int_i * dk[None, :]))
            Kt = Kf[sli, sli] / (sc * sc)
            return Mt, Dt, Kt

        M0, D0, K0 = ops_ivp(0.0)
        A0 = np.zeros((2 * mi, 2 * mi))
        B0 = np.zeros((2 * mi, 2 * mi))
        A0[:mi, mi:] = np.eye(mi)
        A0[mi:, :mi] = K0
        A0[mi:, mi:] = -D0
        B0[:mi, :mi] = np.eye(mi)
        B0[mi:, mi:] = M0
        v0s, e0s = linalg.eig(A0, B0)
        gm = np.isfinite(v0s) & (np.abs(v0s) < 1e3)
        ib = int(np.argmax(v0s[gm].real))
        g0 = float(v0s[gm][ib].real)
        xi0 = e0s[:, gm][:mi, ib].real
        xi0 /= np.max(np.abs(xi0))

        dt_i = t_end_ivp / n_st
        Phi_p = np.eye(2 * mi)
        z_v = np.concatenate([xi0, g0 * xi0])
        for st in range(n_st):
            Mm, Dm, Km = ops_ivp((st + 0.5) * dt_i)
            LHS = np.zeros((2 * mi, 2 * mi))
            RHS = np.zeros((2 * mi, 2 * mi))
            LHS[:mi, :mi] = np.eye(mi)
            LHS[:mi, mi:] = -0.5 * dt_i * np.eye(mi)
            LHS[mi:, :mi] = -0.5 * dt_i * Km
            LHS[mi:, mi:] = Mm + 0.5 * dt_i * Dm
            RHS[:mi, :mi] = np.eye(mi)
            RHS[:mi, mi:] = 0.5 * dt_i * np.eye(mi)
            RHS[mi:, :mi] = 0.5 * dt_i * Km
            RHS[mi:, mi:] = Mm - 0.5 * dt_i * Dm
            S_mat = linalg.solve(LHS, RHS)
            z_v = S_mat @ z_v
            Phi_p = S_mat @ Phi_p
        return dict(
            theta_cs=th0_nom, ell_disk_R=ell_R, n_cheb=n_ch, n_steps=n_st,
            y_half_comoving=float(y_i[0]),
            Ne_WKB=float(iso_r["Ne_at_t1"]),
            ln_max_eig_v0_g0xi0=float(math.log(float(np.max(np.abs(z_v[:mi]))))),
            ln_max_eig_from_rest=float(math.log(float(np.max(np.abs(Phi_p[:mi, :mi] @ xi0))))),
            ln_Linf_all_IC_from_rest=float(math.log(float(np.max(np.sum(np.abs(Phi_p[:mi, :mi]), axis=1))))),
        )

    ivp_rows = [_run_comoving_2d_ivp(th_c, ell_R, 64, 80) for th_c in [10.0, 50.0, 200.0] for ell_R in [0.01, 0.1]]
    ivp_ref = _run_comoving_2d_ivp(50.0, 0.1, 80, 120)
    results["nonautonomous_2d_ivp"] = dict(
        cygx1_tau1=ivp_rows,
        convergence_check_Th50_ell0p1=dict(
            head_64_80=ivp_rows[3],
            ref_80_120=ivp_ref,
            rel_diff_eig_max=abs(ivp_ref["ln_max_eig_v0_g0xi0"] - ivp_rows[3]["ln_max_eig_v0_g0xi0"]) / ivp_rows[3]["ln_max_eig_v0_g0xi0"],
        ),
    )
    print("[Non-Autonomous 2D IVP] Cyg X-1 (WKB / eig_v0 / from_rest / Linf_bound):",
          [(int(r["theta_cs"]), r["ell_disk_R"], round(r["Ne_WKB"], 3),
            round(r["ln_max_eig_v0_g0xi0"], 3), round(r["ln_max_eig_from_rest"], 3),
            round(r["ln_Linf_all_IC_from_rest"], 3)) for r in ivp_rows], flush=True)

    # ------------------------------------------------------------------
    # Sweep H: Part 2 -> Part 1 Pair-Loaded Cyg X-1 Bridge (with exact
    # KN isotropic drag & cooling from Part 2's actual SSC spectrum)
    # + Striped-jet weak-cooling window closure vs sheet temperature Theta_nom
    # ------------------------------------------------------------------
    sigma_p2 = 528.564
    tau_p2 = 2.8066
    ell_ssc_p2 = 62.642
    # 10-bin energy-density-weighted Part 2 Cyg X-1 evolving_full_fb SSC spectrum
    # (covering 99.8% of internal SSC energy [0.027 keV, 11.3 MeV], <eps>_U = 185.5 keV)
    ssc_10bin = [
        (1.440688e-04, 0.042494), (3.997237e-04, 0.094742), (1.414112e-03, 0.103192),
        (5.468094e-03, 0.146125), (1.995812e-02, 0.149504), (6.814478e-02, 0.154875),
        (2.569147e-01, 0.159990), (9.207240e-01, 0.112278), (2.915236e+00, 0.030188),
        (1.033002e+01, 0.006611),
    ]
    w_sum_s = sum(w for _, w in ssc_10bin)
    ssc_10bin = [(x, w / w_sum_s) for x, w in ssc_10bin]

    bridge_rows = []
    for th_c in [10.0, 50.0, 200.0]:
        ncs_b = sigma_p2 / (2.0 * th_c)
        p_ref_b = build_harris_profiles(
            y96, sigma0=sigma_p2, ncs_over_n0=ncs_b,
            ell_ext_Delta=0.01 * Delta_over_R, tau_T_sheet=tau_p2,
            x0_ext=x0_disk, geometry="disk", include_kn=True,
        )
        th_arr_b = p_ref_b["theta"]
        nu_ssc_p = np.zeros_like(th_arr_b)
        for xb, wb in ssc_10bin:
            _, nx_s, ny_s, _, _ = _eval_compton_profile(th_arr_b, x0=xb, geometry="disk")
            nu_ssc_p += wb * 0.5 * (nx_s + ny_s)
        th0_b = p_ref_b["theta_center_exact"]
        e0_b = juttner_enthalpy_per_mc2(th0_b) - 1.0 - th0_b
        pc0_ssc = sum(
            wb * float(_eval_compton_profile(np.array([th0_b]), x0=xb, geometry="disk")[4][0])
            for xb, wb in ssc_10bin
        )
        Gcool_ssc_R = (ell_ssc_p2 * Delta_over_R * pc0_ssc / e0_b) / Delta_over_R
        for ell_d_R in [0.01, 0.1]:
            pb = build_harris_profiles(
                y96, sigma0=sigma_p2, ncs_over_n0=ncs_b,
                ell_ext_Delta=ell_d_R * Delta_over_R, tau_T_sheet=tau_p2,
                x0_ext=x0_disk, geometry="disk", include_kn=True,
            )
            gb, _, _ = solve_ksi_cheb(
                0.5, pb["h_0"], pb["q_rad"], pb["Phi_rad"],
                pb["nu_x"], pb["nu_y"], y96, Dy96, dz96, z96,
                kappa_abs=pb["kappa_abs"], include_delta_tau=True,
            )
            nu_iso_ssc = (ell_ssc_p2 * Delta_over_R) * pb["n_tot"] * nu_ssc_p
            gb_ssc, _, _ = solve_ksi_cheb(
                0.5, pb["h_0"], pb["q_rad"], pb["Phi_rad"],
                pb["nu_x"] + nu_iso_ssc, pb["nu_y"] + nu_iso_ssc,
                y96, Dy96, dz96, z96, kappa_abs=pb["kappa_abs"], include_delta_tau=True,
            )
            gb_R = gb / Delta_over_R
            gb_ssc_R = gb_ssc / Delta_over_R
            bridge_rows.append(dict(
                theta_cs=th_c, ell_disk_R=ell_d_R,
                gamma_R_over_c=gb_R,
                gamma_R_over_c_with_ssc_drag=gb_ssc_R,
                ssc_drag_suppression_factor=gb_R / max(gb_ssc_R, 1e-30),
                Gamma_cool_SSC_R=Gcool_ssc_R,
                cool_V_KN_center_over_gamma=(pb["Gamma_cool_V_center"] / Delta_over_R) / max(gb_R, 1e-30),
                cool_V_KN_unsh_over_gamma=(pb["Gamma_cool_V_unsh"] / Delta_over_R) / max(gb_R, 1e-30),
                P_cool_over_P_rec=pb["P_cool_over_P_rec"],
            ))
    results["cygx1_part2_pair_loaded_bridge"] = dict(
        sigma_eq_part2=sigma_p2,
        tau_T_part2=tau_p2,
        internal_isotropic_ell_ssc=ell_ssc_p2,
        rows=bridge_rows,
    )
    print("[Part 2->1 Bridge] sigma_eq=528.6, tau_T=2.807 gR (ext -> +SSC drag):",
          [(int(r["theta_cs"]), r["ell_disk_R"], round(r["gamma_R_over_c"], 3),
            f"{r['gamma_R_over_c_with_ssc_drag']:.2e}", f"{r['ssc_drag_suppression_factor']:.0f}x")
           for r in bridge_rows], flush=True)

    # Striped-jet weak-cooling KSI-over-RDKI window closure vs Theta_nom (sigma0=10, Delta=40 d0, tau_T=0)
    win_rows = []
    ells_w = np.geomspace(1e-5, 0.1, 18)
    for th_w in [0.20, 0.30, 5.0 / 12.0, 0.60, 0.85, 1.00, 1.60]:
        ncs_w = sigma0_j / (2.0 * th_w)
        g_rdki_w = math.sqrt(sigma0_j) / (ncs_w * D_d0_j)
        gs_w, rat_w = [], []
        for eD_w in ells_w:
            pw = build_harris_profiles(
                y96, sigma0=sigma0_j, ncs_over_n0=ncs_w, ell_ext_Delta=float(eD_w),
                tau_T_sheet=0.0, x0_ext=0.0, geometry="disk", include_kn=False,
            )
            gw, _, _ = solve_ksi_cheb(
                k_dom, pw["h_0"], pw["q_rad"], pw["Phi_rad"], pw["nu_x"], pw["nu_y"],
                y96, Dy96, dz96, z96,
            )
            gs_w.append(gw)
            rat_w.append(pw["Gamma_cool_V_unsh"] / max(gw, 1e-30))
        def _ix(arr, tgt):
            for ii in range(len(arr) - 1):
                if (arr[ii] - tgt) * (arr[ii + 1] - tgt) <= 0.0 and arr[ii + 1] > arr[ii]:
                    ff = (math.log(tgt) - math.log(arr[ii])) / (math.log(arr[ii + 1]) - math.log(arr[ii]))
                    return float(math.exp(math.log(ells_w[ii]) + ff * (math.log(ells_w[ii + 1]) - math.log(ells_w[ii]))))
            return None
        e_rd = _ix(gs_w, g_rdki_w)
        e_rs = _ix(gs_w, gamma_tear_res_S1e4)
        e_cl = _ix(rat_w, 1.0)
        r_rd = float(np.interp(math.log(e_rd), np.log(ells_w), rat_w)) if e_rd else None
        win_rows.append(dict(
            theta_nom=float(th_w), ncs_over_n0=float(ncs_w),
            gamma_rdki_upper=float(g_rdki_w),
            ell_D_rdki=e_rd, ell_D_res_S1e4=e_rs, ell_D_cool_eq_ksi=e_cl,
            cool_V_over_gamma_at_rdki=r_rd,
            window_ratio_rdki=(e_cl / e_rd) if (e_cl and e_rd) else None,
            window_ratio_res=(e_cl / e_rs) if (e_cl and e_rs) else None,
        ))
    # Interpolate exact Theta_nom where window_ratio_rdki == 1 (unheated KSI-over-RDKI window closes)
    th_close = None
    for ii in range(len(win_rows) - 1):
        w1 = win_rows[ii]["window_ratio_rdki"]
        w2 = win_rows[ii + 1]["window_ratio_rdki"]
        if w1 and w2 and (w1 - 1.0) * (w2 - 1.0) <= 0.0:
            ff = (0.0 - math.log(w1)) / (math.log(w2) - math.log(w1))
            th_close = float(math.exp(math.log(win_rows[ii]["theta_nom"]) + ff * (math.log(win_rows[ii + 1]["theta_nom"]) - math.log(win_rows[ii]["theta_nom"]))))
            break
    results["striped_jet_theta_window_closure"] = dict(
        sigma0=sigma0_j, Delta_over_d0=D_d0_j, tau_T=0.0, k_x_Delta=k_dom,
        theta_nom_rdki_window_closure=th_close,
        rows=win_rows,
    )
    print(f"[Striped-Jet Window Closure] Unheated KSI-over-RDKI window closes at Theta_nom = {th_close:.3f}; "
          f"ratios: {[(round(r['theta_nom'],2), round(r['window_ratio_rdki'],2)) for r in win_rows]}", flush=True)

    # Save eigenfunction profile for representative plot
    prof_fig = build_harris_profiles(
        y96, sigma0=10.0, ncs_over_n0=12.0, ell_ext_Delta=0.05,
        tau_T_sheet=1.0, x0_ext=0.0, geometry="disk", include_kn=False,
    )
    gam_fig, _, vec_fig = solve_ksi_cheb(
        0.25, prof_fig["h_0"], prof_fig["q_rad"], prof_fig["Phi_rad"],
        prof_fig["nu_x"], prof_fig["nu_y"], y96, Dy96, dz96, z96,
    )
    # Also without attenuation (tau=0) to show bottom-interface localization shift
    prof_fig0 = build_harris_profiles(
        y96, sigma0=10.0, ncs_over_n0=12.0, ell_ext_Delta=0.05,
        tau_T_sheet=0.0, x0_ext=0.0, geometry="disk", include_kn=False,
    )
    gam_fig0, _, vec_fig0 = solve_ksi_cheb(
        0.25, prof_fig0["h_0"], prof_fig0["q_rad"], prof_fig0["Phi_rad"],
        prof_fig0["nu_x"], prof_fig0["nu_y"], y96, Dy96, dz96, z96,
    )
    results["eigenmode_example"] = dict(
        y=y96.tolist(),
        h0=prof_fig0["h_0"].tolist(),
        F_rad_tau0=prof_fig0["F_rad"].tolist(),
        F_rad_tau1=prof_fig["F_rad"].tolist(),
        xi_tau0=vec_fig0.tolist(),
        xi_tau1=vec_fig.tolist(),
        gamma_tau0=gam_fig0,
        gamma_tau1=gam_fig,
    )

    out_path = OUT_DIR / "ksi_results.json"
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"Saved {out_path} ({out_path.stat().st_size / 1e3:.1f} KB)")


if __name__ == "__main__":
    main()
