#!/usr/bin/env python3
"""
Bounce-averaged drift-kinetic / Fokker-Planck effective electron collision operator
for coexisting Coulomb collisions, heat-flux-driven whistlers (HWI),
pressure-anisotropy-driven secondary whistlers (lion roars), oblique electron
firehose fluctuations, and magnetic-mirror trapping in high-beta ICM plasma.

Problem: PC-014710
Conventions:
  v_the = sqrt(2 T_e / m_e),  y = v / v_the,  x = y^2
  beta_e = 8 pi n_e T_e / B_0^2 = (rho_e / d_e)^2
  nu_0^B = 4 pi n_e e^4 ln(Lambda) / (m_e^2 v_the^3)
  tau_e  = 3 sqrt(pi) / (4 Z nu_0^B)           [Braginskii electron collision time]
  Lambda_c = lambda_mfp,e / L_T = v_the tau_e / L_T
  eta_HWI  = beta_e rho_e / L_T                [must satisfy eta_HWI < 1; Davies+ 2026]
  Q_force  = L_T / (v_the tau_comp)            [Choudhury & Bott 2026 Eq. (63)]
  q_fs     = n_e T_e v_the = (1/2) m_e n_e v_the^3
  kappa_SH(Z) = gamma_T(Z) n_e T_e tau_e / m_e [Spitzer-Harm: gamma_T(1)=3.203, Z=inf: 128/(3pi)=13.5812]

Units inside solver:
  All collision frequencies are normalized to nu_0^B.
  All velocities y are normalized to v_the.
  All magnetic field ratios b(s) = B(s) / B_min >= 1 with mirror ratio R = B_max / B_min.
  Spatial driving term is written for d(ln T_e)/ds = -1/L_T (so heat flows in +s direction,
  q_parallel > 0, and unstable HWI whistlers propagate in +s direction with v_w > 0).
"""

from __future__ import annotations
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.special import erf
from scipy.optimize import brentq
from dataclasses import dataclass, asdict, replace
from typing import Dict, List, Literal, Optional, Tuple


# ---------------------------------------------------------------------------
# 1. Special Coulomb functions (exact analytical, Taylor-safe at y -> 0)
# ---------------------------------------------------------------------------

def chandrasekhar_G(y: np.ndarray) -> np.ndarray:
    """G(y) = [erf(y) - (2/sqrt(pi)) y exp(-y^2)] / (2 y^2)."""
    y = np.asarray(y, dtype=np.float64)
    out = np.empty_like(y)
    small = np.abs(y) < 1e-3
    ys = y[small]
    out[small] = (2.0 / np.sqrt(np.pi)) * (ys / 3.0 - ys**3 / 5.0 + ys**5 / 14.0 - ys**7 / 54.0)
    yl = y[~small]
    out[~small] = (erf(yl) - (2.0 / np.sqrt(np.pi)) * yl * np.exp(-yl**2)) / (2.0 * yl**2)
    return out


def nu_D_ei_norm(y: np.ndarray, Z: float = 1.0) -> np.ndarray:
    """e-i pitch-angle deflection rate / nu_0^B = Z / y^3."""
    return Z / np.maximum(y, 1e-12)**3


def nu_D_ee_norm(y: np.ndarray) -> np.ndarray:
    """e-e pitch-angle deflection rate / nu_0^B = [erf(y) - G(y)] / y^3."""
    y = np.asarray(y, dtype=np.float64)
    out = np.empty_like(y)
    small = y < 1e-3
    ys = np.maximum(y[small], 1e-12)
    out[small] = (4.0 / (3.0 * np.sqrt(np.pi))) / ys**2 - (4.0 / (5.0 * np.sqrt(np.pi)))
    yl = y[~small]
    out[~small] = (erf(yl) - chandrasekhar_G(yl)) / yl**3
    return out


def make_y_grid(Ny: int, y_max: float = 6.5, power: float = 1.5) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Graded cell-centered speed grid on [0, y_max] with higher resolution near y=0
    (improves Galilean invariance of C_ee near y=0 from O(N^-1/2) to O(N^-1.5)).
    Returns (y_centers, edges, vol) where vol_i = int_{e_i}^{e_{i+1}} y^2 f_M(y) dy.
    """
    s = np.linspace(0.0, 1.0, Ny + 1)
    edges = y_max * s**power
    y = 0.5 * (edges[:-1] + edges[1:])
    # Composite 4-panel Simpson per cell for accurate volume weights
    vol = np.empty(Ny)
    pref = np.pi**(-1.5)
    for i in range(Ny):
        a, b = edges[i], edges[i + 1]
        pts = np.linspace(a, b, 9)
        vals = pts**2 * pref * np.exp(-pts**2)
        h = (b - a) / 8.0
        vol[i] = (h / 3.0) * (vals[0] + vals[-1] + 4.0 * np.sum(vals[1:-1:2]) + 2.0 * np.sum(vals[2:-2:2]))
    return y, edges, vol


def build_energy_operator(y: np.ndarray, edges: np.ndarray, vol: np.ndarray) -> np.ndarray:
    """
    Conservative self-adjoint finite-volume matrix E acting on h(y) = f_1(y) / f_M(y),
    returning (1/f_M) C_{eps,ee}[f_M h] / nu_0^B:
      C_{eps,ee}[f_1] / nu_0^B = (1/y^2) d/dy [ y G(y) f_M(y) d/dy(f_1 / f_M) ].
    Zero-flux BCs at y=0 and y=y_max; annihilates h = const to machine precision.
    """
    Ny = len(y)
    E = np.zeros((Ny, Ny))
    pref = np.pi**(-1.5)
    for i in range(Ny - 1):
        yf = edges[i + 1]
        dyf = y[i + 1] - y[i]
        Gf = float(chandrasekhar_G(np.array([yf]))[0])
        c = yf * Gf * pref * np.exp(-yf**2) / dyf
        E[i, i] -= c / vol[i]
        E[i, i + 1] += c / vol[i]
        E[i + 1, i] += c / vol[i + 1]
        E[i + 1, i + 1] -= c / vol[i + 1]
    return E


def build_Cee_field_operator(y: np.ndarray, edges: np.ndarray) -> np.ndarray:
    """
    Exact l=1 Legendre linearized e-e field-particle Rosenbluth matrix F_h acting on
    h(y) = g(y) / f_M(y), returning (1/f_M) C_{ee}^F[f_M, f_M h xi] / nu_0^B:
      C_{ee}^F / (nu_0^B f_M) = 4 pi g + (16 pi / 5)(y^-2 I_5 + y^3 J_0)
                                       - (8 pi / 3)(y^-2 I_3 + y J_0)
    where I_k(y) = int_0^y t^k g(t) dt, J_k(y) = int_y^inf t^k g(t) dt.
    """
    Ny = len(y)
    fM = np.pi**(-1.5) * np.exp(-y**2)

    def build_IJ(k: int) -> Tuple[np.ndarray, np.ndarray]:
        I_mat = np.zeros((Ny, Ny))
        J_mat = np.zeros((Ny, Ny))
        yk = y**k
        h = np.diff(y)
        for m in range(Ny - 1):
            I_mat[m + 1:, m] += 0.5 * h[m] * yk[m]
            I_mat[m + 1:, m + 1] += 0.5 * h[m] * yk[m + 1]
            J_mat[:m + 1, m] += 0.5 * h[m] * yk[m]
            J_mat[:m + 1, m + 1] += 0.5 * h[m] * yk[m + 1]
        # [0, y_0] contribution with g(t) ~ (t/y_0) g(y_0)
        I_mat[:, 0] += y[0]**(k + 1) / (k + 2)
        return I_mat, J_mat

    I0, J0 = build_IJ(0)
    I3, _ = build_IJ(3)
    I5, _ = build_IJ(5)
    inv_y2 = 1.0 / np.maximum(y, 1e-12)**2
    M_g = (
        4.0 * np.pi * np.eye(Ny)
        + (16.0 * np.pi / 5.0) * (inv_y2[:, None] * I5 + (y**3)[:, None] * J0)
        - (8.0 * np.pi / 3.0) * (inv_y2[:, None] * I3 + y[:, None] * J0)
    )
    # Convert from acting on g to acting on h = g / f_M, returning (1/f_M) C_ee^F
    # Since M_g is multiplied by f_M on left and f_M on right, f_M(y_i) cancels!
    return M_g * fM[None, :]


# ---------------------------------------------------------------------------
# 2. Mirror magnetic field profiles b(s) = B(s) / B_min
# ---------------------------------------------------------------------------

def mirror_profile(s_norm: np.ndarray, R: float, shape: str = "sin2") -> np.ndarray:
    """
    Periodic mirror profile b(s) = B(s)/B_min on s_norm in [0, 1), with min=1 and max=R.
    Shapes:
      'sin2':           1 + (R-1) sin^2(pi s)
      'secular_trough': 1 + (R-1) sin^4(pi s)   (broad low-B troughs, narrow peaks)
      'saturated_wall': 1 + (R-1) |sin(pi s)|   (broad high-B plateaus, sharp dips)
      'multimode':      bounded 3-harmonic profile normalized to [1, R]
    """
    if R <= 1.0 + 1e-12:
        return np.ones_like(s_norm)
    if shape == "sin2":
        u = np.sin(np.pi * s_norm)**2
    elif shape == "secular_trough":
        u = np.sin(np.pi * s_norm)**4
    elif shape == "saturated_wall":
        u = np.abs(np.sin(np.pi * s_norm))
    elif shape == "multimode":
        raw = (
            np.sin(np.pi * s_norm)**2
            + 0.35 * np.sin(2.0 * np.pi * s_norm + 0.4)**2
            + 0.15 * np.sin(3.0 * np.pi * s_norm + 1.1)**2
        )
        u = (raw - raw.min()) / (raw.max() - raw.min())
    else:
        raise ValueError(f"Unknown mirror shape: {shape}")
    return 1.0 + (R - 1.0) * u


def mirror_geometry_stats(R: float, shape: str = "sin2", Ns: int = 2048) -> Dict[str, float]:
    """
    Exact bounce-averaged monoenergetic Lorentz suppression S_D, passing factor S_p,
    and effective mean-free-path ratio lam_eff/lam = S_D / S_p in the asymptotic
    limit lam / l_B >> 1, matching Komarov et al. (2016) Eqs. (9), (13).
    """
    s = (np.arange(Ns) + 0.5) / Ns
    b = mirror_profile(s, R, shape)
    inv_b_avg = float(np.mean(1.0 / b))
    b_avg = float(np.mean(b))
    # Flux-tube average <B> / B_min = 1 / <1/b>_s
    b_rms = float(np.sqrt(np.mean((b / b_avg - 1.0)**2)))
    if R <= 1.0 + 1e-12:
        return {
            "R": 1.0, "shape": shape, "inv_b_avg": 1.0, "b_avg": 1.0,
            "dB_rms_over_Bavg": 0.0, "xi_c": 0.0, "f_pass_tube": 1.0,
            "S_p": 1.0, "S_D": 1.0, "lam_eff_over_lam": 1.0,
        }
    xi_c = np.sqrt(1.0 - 1.0 / R)
    # Exact Chandran-Cowley integral in eta = 1 - xi_0^2 in [0, 1/R]
    # S_D = [3 / (4 <1/b>_s)] int_0^{1/R} eta d(eta) / < sqrt(1 - eta b)/b >_s
    # Use Gauss-Legendre mapped to eliminate mild endpoint behavior near eta = 1/R
    ng = 512
    t, wt = np.polynomial.legendre.leggauss(ng)
    # Map t in [-1, 1] -> u in [0, 1], eta = (1 - u^2) / R (concentrates near 1/R!)
    u = 0.5 * (t + 1.0)
    wu = 0.5 * wt
    eta = (1.0 - u**2) / R
    d_eta = (2.0 * u / R) * wu
    denom = np.empty(ng)
    for k in range(ng):
        rad = np.maximum(1.0 - eta[k] * b, 0.0)
        denom[k] = np.mean(np.sqrt(rad) / b)
    S_D = (0.75 / inv_b_avg) * float(np.sum(eta * d_eta / denom))

    # Passing fraction in flux-tube volume average:
    # f_pass = < int_{passing} dxi / 2 >_V = < (1 - sqrt(1 - b/R)) / b >_s / <1/b>_s
    f_pass = float(np.mean((1.0 - np.sqrt(np.maximum(1.0 - b / R, 0.0))) / b) / inv_b_avg)
    # Exact S_p = 3 < (1/2) int_{passing} xi^2 dxi >_V = < (1 - (1 - b/R)^{3/2})? >
    # Careful: int_{xi_pass}^1 xi^2 dxi = (1/3)(1 - xi_pass^3), where xi_pass = sqrt(1 - b/R)
    # So S_p = 3 * < (1/3)(1 - (1 - b/R)^{3/2}) / b >_s / <1/b>_s  <-- WAIT: passing has |xi| > xi_pass!
    # So S_p = < (1 - (1 - b/R)^{3/2}) / b >_s / <1/b>_s  [check R=1 -> 1; R->inf -> 0!]
    S_p = float(np.mean((1.0 - np.maximum(1.0 - b / R, 0.0)**1.5) / b) / inv_b_avg)
    lam_eff = S_D / S_p if S_p > 0 else 0.0
    return {
        "R": float(R),
        "shape": shape,
        "inv_b_avg": inv_b_avg,
        "b_avg": b_avg,
        "dB_rms_over_Bavg": b_rms,
        "xi_c": float(xi_c),
        "f_pass_tube": f_pass,
        "S_p": S_p,
        "S_D": S_D,
        "lam_eff_over_lam": lam_eff,
    }


# ---------------------------------------------------------------------------
# 3. Wave pitch-angle scattering frequencies (all normalized to Omega_e)
# ---------------------------------------------------------------------------

def yerger_wn(k: np.ndarray, n: int) -> np.ndarray:
    """
    Model oblique-weighted HWI spectrum from Yerger et al. (2025) Eq. (64d).
    Note: raw HTML prints ((k - 0.5)/k_c)^p + 1 without clamping below k = 0.5
    (which is singular at k = 0.1 for n=-1 and complex for n=0). Consistent with
    Fig. 6 & Fig. 24 (flat spectrum for k rho_e <= 0.5, roll-off above 0.5),
    we clamp max(k - 0.5, 0.0). Normalization check: int_0^inf w_{-1}(k) dk = 0.984.
    """
    u = np.maximum(k - 0.5, 0.0)
    if n == -1:
        return 1.0 / ((u / 0.4)**3 + 1.0)
    elif n == 0:
        return 0.1 / ((u / 0.25)**2.5 + 1.0)
    elif n == 1:
        return 0.1 / ((u / 0.5)**3 + 1.0)
    return np.zeros_like(k)


def _solve_cold_whistler_roots(vpar: np.ndarray, a: float, inv_b: float, n: int) -> Tuple[np.ndarray, np.ndarray]:
    """
    Vectorized real roots of the cold-plasma whistler cyclotron resonance (Yerger Eq. 69):
        a k^2 / (1 + inv_b * k^2) - vpar * k + n = 0   (n in {-1, +1})
    Equivalently: (-vpar * inv_b) k^3 + (a + n * inv_b) k^2 - vpar k + n = 0.
    Returns (roots, valid_mask) each of shape (3, *vpar.shape).
    """
    vp = np.asarray(vpar, dtype=np.float64)
    shape = vp.shape
    vp_f = vp.ravel()
    M = len(vp_f)
    roots = np.full((3, M), -1.0, dtype=np.float64)
    valid = np.zeros((3, M), dtype=bool)

    c3 = -vp_f * inv_b
    c2 = np.full(M, a + n * inv_b, dtype=np.float64)
    c1 = -vp_f
    c0 = np.full(M, float(n), dtype=np.float64)

    # Handle |c3| < 1e-14 (vpar ~ 0): quadratic c2 k^2 + c1 k + c0 = 0
    small = np.abs(c3) < 1e-14
    if np.any(small):
        c2s, c1s, c0s = c2[small], c1[small], c0[small]
        disc = c1s * c1s - 4.0 * c2s * c0s
        ok = (np.abs(c2s) > 1e-14) & (disc > 0.0)
        sd = np.sqrt(np.maximum(disc, 0.0))
        idx_s = np.where(small)[0]
        r0 = np.where(ok, (-c1s - sd) / np.where(np.abs(c2s) > 1e-14, 2.0 * c2s, 1.0), -1.0)
        r1 = np.where(ok, (-c1s + sd) / np.where(np.abs(c2s) > 1e-14, 2.0 * c2s, 1.0), -1.0)
        roots[0, idx_s] = r0; valid[0, idx_s] = ok & (r0 > 0.0)
        roots[1, idx_s] = r1; valid[1, idx_s] = ok & (r1 > 0.0)

    # Cubic: k^3 + B k^2 + C k + D = 0
    cub = ~small
    if np.any(cub):
        idx_c = np.where(cub)[0]
        B = c2[cub] / c3[cub]
        C = c1[cub] / c3[cub]
        D = c0[cub] / c3[cub]
        p = C - B * B / 3.0
        q = 2.0 * B**3 / 27.0 - B * C / 3.0 + D
        Delta = 0.25 * q * q + (p / 3.0)**3
        shift = -B / 3.0

        # Case 1: Delta >= 0 -> 1 real root
        one = Delta >= 0.0
        if np.any(one):
            sd = np.sqrt(np.maximum(Delta[one], 0.0))
            u = np.cbrt(-0.5 * q[one] + sd)
            v = np.cbrt(-0.5 * q[one] - sd)
            r0 = u + v + shift[one]
            ii = idx_c[one]
            roots[0, ii] = r0
            valid[0, ii] = r0 > 0.0

        # Case 2: Delta < 0 -> 3 distinct real roots (trigonometric form)
        three = ~one
        if np.any(three):
            pt = p[three]
            qt = q[three]
            st = shift[three]
            rmag = 2.0 * np.sqrt(np.maximum(-pt / 3.0, 0.0))
            arg = np.clip(3.0 * qt / (pt * np.maximum(rmag, 1e-30)), -1.0, 1.0)
            phi = np.arccos(arg) / 3.0
            ii = idx_c[three]
            for m in range(3):
                rm = rmag * np.cos(phi - 2.0 * np.pi * m / 3.0) + st
                roots[m, ii] = rm
                valid[m, ii] = rm > 0.0

    return roots.reshape((3,) + shape), valid.reshape((3,) + shape)


def nu_hat_hwi(
    y: np.ndarray,
    xi: np.ndarray,
    beta_e: float,
    mode: Literal["QL", "QL_broad", "SE", "Drake21", "none"] = "QL",
    alpha_w: float = 0.23,
    eta_HWI: float = 0.16,
    c_B: float = 1.0,
    broad_factor: float = 1.0,
    kmax_hwi: Optional[float] = None,
    cold_dispersion: bool = False,
) -> np.ndarray:
    """
    Normalized HWI scattering rate nu_hat(y, xi) such that:
        nu_HWI / Omega_e = (<delta B_w^2> / B_loc^2) * nu_hat(y, xi)
    where <delta B_w^2> / B_loc^2 = c_B * eta_HWI, eta_HWI = beta_e * rho_e / L_T.

    Modes:
      'QL':       Exact Yerger et al. (2025) Eq. (64c-d) delta-function resonance
                  with Eq. (40) dispersion omega/Omega_e = (alpha_w / beta_e) k^2
                  (or cold-plasma Eq. 69 dispersion when cold_dispersion=True).
                  Optional spectral cutoff k_|| rho_e <= kmax_hwi.
      'QL_broad': Resonance-broadened Lorentzian delta_Gamma(Delta) with Dupree-like
                  width Gamma = broad_factor * k * (c_B * eta_HWI)^{1/2} (evaluated by quadrature).
      'SE':       Yerger et al. (2025) Eq. (73) semi-empirical floor scaled with wave energy:
                  nu_SE / Omega_e = (<delta B_w^2>/B_loc^2) * max[nu_hat_QL, 0.5]
                  (identical to 0.5 * eta_HWI at c_B = 1 and vanishing cleanly as c_B -> 0).
      'Drake21':  Drake et al. (2021) / Yerger Eq. (75): isotropic 0.1 * y^{4/3}.
    """
    y_arr = np.asarray(y, dtype=np.float64)[:, None]   # (Ny, 1)
    xi_arr = np.asarray(xi, dtype=np.float64)[None, :]  # (1, Nxi)
    if mode == "none":
        return np.zeros((y_arr.shape[0], xi_arr.shape[1]))
    if mode == "Drake21":
        return np.broadcast_to(0.1 * y_arr**(4.0 / 3.0), (y_arr.shape[0], xi_arr.shape[1])).copy()

    a = alpha_w / beta_e
    vpar = y_arr * xi_arr  # (Ny, Nxi)

    if mode in ("QL", "SE"):
        nu_hat = np.zeros_like(vpar)
        if not cold_dispersion:
            for n in (-1, 0, 1):
                if n == 0:
                    # a k^2 - vpar k = 0 => k = vpar / a > 0; |dDelta/dk| = |vpar|
                    pos = vpar > 1e-12
                    k0 = np.where(pos, vpar / a, 0.0)
                    if kmax_hwi is not None:
                        pos = pos & (k0 <= kmax_hwi)
                    w0 = yerger_wn(k0, 0)
                    denom = np.maximum(np.abs(vpar), 1e-4)
                    nu_hat += np.where(pos, 2.0 * np.pi * w0 / denom, 0.0)
                else:
                    # a k^2 - vpar k + n = 0
                    disc = vpar**2 - 4.0 * a * n
                    ok = disc > 0.0
                    sd = np.sqrt(np.maximum(disc, 0.0))
                    for sgn in (-1.0, 1.0):
                        kr = np.where(ok, (vpar + sgn * sd) / (2.0 * a), -1.0)
                        valid = ok & (kr > 0.0)
                        if kmax_hwi is not None:
                            valid = valid & (kr <= kmax_hwi)
                        jac = np.maximum(np.abs(2.0 * a * kr - vpar), 1e-12)
                        nu_hat += np.where(valid, 2.0 * np.pi * yerger_wn(np.maximum(kr, 0.0), n) / jac, 0.0)
        else:
            # Cold-plasma dispersion omega/Omega_e = (a k^2) / (1 + k^2 / beta_e) < alpha_w < 1
            inv_b = 1.0 / beta_e
            # n = 0: a k / (1 + inv_b k^2) = vpar => (vpar*inv_b) k^2 - a k + vpar = 0
            pos = vpar > 1e-12
            disc0 = a * a - 4.0 * vpar * vpar * inv_b
            ok0 = pos & (disc0 > 0.0)
            sd0 = np.sqrt(np.maximum(disc0, 0.0))
            for sgn in (-1.0, 1.0):
                kr = np.where(ok0, (a + sgn * sd0) / np.where(ok0, 2.0 * vpar * inv_b, 1.0), -1.0)
                valid = ok0 & (kr > 0.0)
                if kmax_hwi is not None:
                    valid = valid & (kr <= kmax_hwi)
                kr_pos = np.maximum(kr, 0.0)
                dw = 2.0 * a * kr_pos / (1.0 + inv_b * kr_pos**2)**2
                jac = np.maximum(np.abs(dw - vpar), 1e-4)
                nu_hat += np.where(valid, 2.0 * np.pi * yerger_wn(kr_pos, 0) / jac, 0.0)
            # n = -1, +1
            for n in (-1, 1):
                roots, valid_r = _solve_cold_whistler_roots(vpar, a, inv_b, n)
                for m in range(3):
                    kr = roots[m]
                    valid = valid_r[m]
                    if kmax_hwi is not None:
                        valid = valid & (kr <= kmax_hwi)
                    kr_pos = np.maximum(kr, 0.0)
                    dw = 2.0 * a * kr_pos / (1.0 + inv_b * kr_pos**2)**2
                    jac = np.maximum(np.abs(dw - vpar), 1e-12)
                    nu_hat += np.where(valid, 2.0 * np.pi * yerger_wn(kr_pos, n) / jac, 0.0)
        if mode == "SE":
            nu_hat = np.maximum(nu_hat, 0.5)
        return nu_hat

    elif mode == "QL_broad":
        # Quadrature over log-spaced k in [1e-3, k_hi] with Lorentzian resonance broadening
        # Gamma(k) = broad_factor * k * sqrt(dB^2/B^2) (Dupree ballistic trapping width k * dv_|| / v_th)
        amp = np.sqrt(c_B * eta_HWI)
        nk = 128
        k_hi = 12.0 if kmax_hwi is None else min(12.0, float(kmax_hwi))
        logk = np.linspace(np.log(1e-3), np.log(k_hi), nk)
        k = np.exp(logk)
        dk = np.gradient(logk) * k
        # Flatten vpar for vectorized evaluation in chunks to keep RAM tiny
        nu_hat = np.zeros_like(vpar)
        v_flat = vpar.ravel()
        # Gamma: Dupree width (Omega_e units): k * sqrt(dB/B) * y_perp? Use k * amp * y_perp_eff
        # Here use constant-in-v Gamma(k) = broad_factor * max(k * amp * 0.5, 1e-3)
        # Check: lim_{amp->0} Lorentzian -> delta function!
        Gamma = broad_factor * np.maximum(k * amp * 0.5, 1e-3)
        for n in (-1, 0, 1):
            wn_dk = 2.0 * np.pi * yerger_wn(k, n) * dk  # (nk,)
            # Delta = a k^2 - vpar k + n
            ak2n = a * k**2 + n
            out = np.zeros_like(v_flat)
            # Chunk over v_flat
            cs = 4096
            for i0 in range(0, len(v_flat), cs):
                vp = v_flat[i0:i0 + cs, None]
                delta = ak2n[None, :] - vp * k[None, :]
                lor = (1.0 / np.pi) * Gamma[None, :] / (delta**2 + Gamma[None, :]**2)
                out[i0:i0 + cs] = lor @ wn_dk
            nu_hat += out.reshape(vpar.shape)
        return nu_hat
    else:
        raise ValueError(f"Unknown HWI mode: {mode}")


def nu_hat_firehose_shape(y: np.ndarray, xi: np.ndarray, mode: str = "isotropic") -> np.ndarray:
    """
    Normalized pitch-angle/speed profile for oblique electron firehose scattering
    (Choudhury & Bott 2026 Sec. IV.3-IV.4). Symmetric in xi (both +-v_|| resonate
    with non-propagating / low-phase-speed oblique firehose modes at k_|| rho_e ~ 0.5).
    Normalized so pitch-angle-averaged thermal value at y=1 is O(1).
    """
    y_arr = np.asarray(y, dtype=np.float64)[:, None]
    xi_arr = np.asarray(xi, dtype=np.float64)[None, :]
    if mode == "isotropic":
        return np.ones((y_arr.shape[0], xi_arr.shape[1]))
    elif mode == "oblique_resonant":
        # Symmetric n = +-1 resonance with flat-top spectrum w_FH(k) = [((max(k-0.5,0))/0.35)^3 + 1]^-1
        # and weak Landau/mirror broadening Gamma_0 = 0.05 across xi = 0.
        vpar = np.abs(y_arr * xi_arr)
        k = np.exp(np.linspace(np.log(0.02), np.log(8.0), 96))
        logk = np.log(k)
        dk = np.gradient(logk) * k
        w_fh = 1.0 / ((np.maximum(k - 0.5, 0.0) / 0.35)**3 + 1.0)
        # Normalize so int w_fh dk = 1
        w_fh /= np.sum(w_fh * dk)
        Gamma = 0.05 + 0.15 * k
        vf = vpar.ravel()
        out = np.zeros_like(vf)
        w_dk = 2.0 * np.pi * w_fh * dk
        for i0 in range(0, len(vf), 4096):
            vp = vf[i0:i0 + 4096, None]
            # Symmetric n=+1 and n=-1
            l1 = (1.0 / np.pi) * Gamma[None, :] / ((1.0 - vp * k[None, :])**2 + Gamma[None, :]**2)
            out[i0:i0 + 4096] = l1 @ w_dk
        # Normalize thermal pitch-angle average to 1.0 for clean Q parameterization
        out2 = out.reshape(vpar.shape)
        ref = float(np.mean(out2[np.argmin(np.abs(y - 1.0)), :]))
        return out2 / max(ref, 1e-12)
    else:
        raise ValueError(f"Unknown firehose mode: {mode}")


def nu_hat_lion_roar(y: np.ndarray, xi: np.ndarray, beta_loc: float) -> np.ndarray:
    """
    Quasi-parallel secondary whistler ('lion roar') scattering driven by trapped-electron
    loss-cone anisotropy inside low-B mirror troughs (Ley et al. 2023).
    Symmetric in +-k_|| (zero net wave advection), peaked around k_|| rho_e ~ 0.6.
    """
    y_arr = np.asarray(y, dtype=np.float64)[:, None]
    xi_arr = np.asarray(xi, dtype=np.float64)[None, :]
    vpar = np.abs(y_arr * xi_arr)
    # Narrowband quasi-parallel Gaussian packet around k_0 = 0.6, sigma_k = 0.25
    k = np.linspace(0.05, 2.5, 64)
    dk = k[1] - k[0]
    wk = np.exp(-0.5 * ((k - 0.6) / 0.25)**2)
    wk /= np.sum(wk * dk)
    # Include mild cyclotron resonance width (finite wave-packet bandwidth)
    a = 1.0 / max(beta_loc, 1.0)
    Gamma = 0.08
    vf = vpar.ravel()
    out = np.zeros_like(vf)
    w_dk = 2.0 * np.pi * wk * dk
    for i0 in range(0, len(vf), 4096):
        vp = vf[i0:i0 + 4096, None]
        d = (a * k**2 - 1.0)[None, :] + vp * k[None, :]  # n=-1 symmetric in |vpar|
        out[i0:i0 + 4096] = ((1.0 / np.pi) * Gamma / (d**2 + Gamma**2)) @ w_dk
    return out.reshape(vpar.shape)


# ---------------------------------------------------------------------------
# 4. Configuration dataclass
# ---------------------------------------------------------------------------

@dataclass
class OperatorConfig:
    # Grid & numerics
    Ny: int = 64
    Nxi_half: int = 32         # grid cells on each passing branch (-1, -xi_c) and (xi_c, 1)
    Ns: int = 64               # quadrature points along mirror field period [0, 1)
    y_max: float = 6.5
    y_power: float = 1.5
    xi_power: float = 1.5      # clusters xi_0 grid near trapped-passing boundary xi_c

    # Plasma & Coulomb
    Z: float = 1.0
    include_Cee_energy: bool = True
    include_Cee_field: bool = True
    include_Coulomb: bool = True
    beta_e: float = 100.0      # evaluated at B_min (or uniform B_0 when R=1)
    Lambda_c: float = 1.0      # lambda_mfp,e / L_T  (at B_min / uniform)

    # Mirror field
    R_mirror: float = 1.0      # B_max / B_min (1.0 = uniform field)
    mirror_shape: str = "sin2"

    # Heat-flux-driven whistler (HWI)
    hwi_mode: str = "none"     # 'none', 'QL', 'QL_broad', 'SE', 'Drake21'
    c_B: float = 1.0           # <dB_w^2>/B^2 = c_B * beta_e * rho_e / L_T
    alpha_w: float = 0.23      # v_w = alpha_w * v_the / beta_e
    eta_HWI: float = 0.16      # beta_e * rho_e / L_T (for QL_broad / SE / trapped cutoff)
    broad_factor: float = 1.0
    kmax_hwi: Optional[float] = None  # optional spectral cutoff k_|| rho_e <= kmax_hwi
    cold_dispersion: bool = False     # if True, use cold-plasma Eq. (69) dispersion
    include_wave_advection: bool = True

    # Pressure-anisotropy oblique electron firehose
    Q_firehose: float = 0.0    # Q = L_T / (v_the * tau_comp); 0 = off
    c_FH: float = 1.0          # prefactor in nu_FH,0 = c_FH * beta_e / (2 tau_comp)
    fh_mode: str = "isotropic" # 'isotropic' or 'oblique_resonant'

    # Secondary trough-localized lion-roar whistlers (Ley et al. 2023)
    alpha_LR: float = 0.0      # (<dB_LR^2>/B_min^2) / (beta_e,min * rho_e,min / L_T)
    b_crit_frac: float = 0.35  # active where b(s) <= 1 + b_crit_frac * (R - 1)


# ---------------------------------------------------------------------------
# 5. Core 2D Bounce-Averaged Chapman-Enskog Solver
# ---------------------------------------------------------------------------

def make_passing_xi_grid(Nxi_half: int, xi_c: float, power: float = 1.5) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Construct full passing pitch-angle grid on [-1, -xi_c) U (xi_c, 1].
    Clusters points near +-xi_c (boundary layer of mirror trapping & 90-deg gap).
    Returns (xi_centers, edges_pos, dxi) where xi_centers has length 2*Nxi_half:
      first Nxi_half in (-1, -xi_c) [ascending],
      next  Nxi_half in (xi_c, 1)   [ascending].
    """
    t = np.linspace(0.0, 1.0, Nxi_half + 1)
    # Cluster near xi_c (t=0)
    edges_pos = xi_c + (1.0 - xi_c) * t**power
    xi_pos = 0.5 * (edges_pos[:-1] + edges_pos[1:])
    dxi_pos = np.diff(edges_pos)
    xi_neg = -xi_pos[::-1]
    dxi_neg = dxi_pos[::-1]
    xi = np.concatenate([xi_neg, xi_pos])
    dxi = np.concatenate([dxi_neg, dxi_pos])
    return xi, edges_pos, dxi


def solve_ce_2d(cfg: OperatorConfig, return_fields: bool = False) -> Dict:
    """
    Solve the flux-tube bounce-averaged 2D Chapman-Enskog equation in (y, xi_0)
    for h(y, xi_0) = f_1(y, xi_0) / f_M(y) under d(ln T_e)/ds = -1/L_T,
    enforcing zero parallel current j_parallel = 0 via ambipolar E_parallel.

    Exact equation (multiplied by b^{-1} flux-tube measure, normalized to nu_0^B,
    with physical perturbation h_phys = (v_the / (nu_0^B L_T)) * h):
      (1 / 2) d/dxi_0 [ ((1 - xi_0^2) / |xi_0|) < (|xi|/b) nu_tot(s,y,xi) >_s dh/dxi_0 ]
      + w_b(xi_0) C_{eps,ee}[h]
      + sigma |xi_0| F_ee[bar{g}_1(y)]
      = -sigma |xi_0| y (y^2 - 5/2)
        - sigma |xi_0| * 2 y * epsilon_E
        + (1 / 2) d/dxi_0 [ (1 - xi_0^2) < (1/b) nu_w(s,y,xi) (2 y v_w(s)/v_the) >_s ]

    Check uniform-B limit (b=1, xi=xi_0, w_b=1, F_ee[bar{g}_1] exact for l=1):
      - When nu_tot = nu_D_ei + nu_D_ee, d(lnT)/ds = -1/L_T:
        streaming LHS = v xi (y^2 - 5/2) (-1/L_T) f_M = -xi y (y^2 - 5/2) (v_the/L_T) f_M.
        Check sign of heat flux:
          L_xi[xi] = -2 xi => (1/2) nu_D (-2 xi) h = -xi y (y^2 - 5/2) => h > 0 at high y (y^2 > 5/2), xi > 0!
          q_|| = (1/2) m_e int d^3v v^2 (v xi) f_M h > 0 (down temperature gradient)! EXACT!
      - Check sign of ambipolar E_parallel:
          -(e E_|| / m_e) (df_M/dv_||) = +(e E_|| / T_e) v_|| f_M = +sigma |xi_0| y * eps_E * f_M
          where eps_E = (e E_|| L_T) / T_e. Wait: 2 y vs y?
          df_M / dv_|| = -(2 v_|| / v_th^2) f_M = -(v_|| / (T_e/m_e)) f_M => -(eE/m_e)(df_M/dv_||) = +(eE/T_e) v_|| f_M.
          So in dimensionless units, coefficient is +sigma |xi_0| y * eps_E (so eps_E = e E_|| L_T / T_e directly!).
      - Check sign of wave-frame term C_w[f_M]:
          C_w[f_M] = (1/2) d/dxi [ (1 - xi^2) nu_w v_w df_M/dv ]
                   = -(1/2) d/dxi [ (1 - xi^2) nu_w (v_w/v_the) (2 y) f_M ].
          Moving it from LHS to RHS gives:
            RHS_w = +(1/2) d/dxi_0 [ (1 - xi_0^2) < (1/b) nu_w (v_w/v_the) (2 y) >_s ]!
          CHECK! For constant nu_w, integrate once in xi_0 from 1:
            (1 - xi_0^2) nu_w dh/dxi_0 = +(1 - xi_0^2) nu_w (2 y v_w/v_the)
            => dh/dxi_0 = +2 y (v_w/v_the) => h_w = +2 y xi_0 (v_w/v_the) > 0 for xi_0 > 0, v_w > 0!
          That is a Maxwellian shifted to +v_w (down the temperature gradient)! EXACT!
    """
    Ny = cfg.Ny
    Nh = cfg.Nxi_half
    Nxi = 2 * Nh
    y, y_edges, y_vol = make_y_grid(Ny, cfg.y_max, cfg.y_power)
    fM = np.pi**(-1.5) * np.exp(-y**2)

    # Mirror setup
    R = cfg.R_mirror
    has_mirror = R > 1.0 + 1e-12
    xi_c = float(np.sqrt(1.0 - 1.0 / R)) if has_mirror else 0.0
    s_grid = (np.arange(cfg.Ns) + 0.5) / cfg.Ns
    b_s = mirror_profile(s_grid, R, cfg.mirror_shape)
    inv_b_avg = float(np.mean(1.0 / b_s))
    b_avg = float(np.mean(b_s))
    # Dimensionless conversion factor: nu_w_norm = (nu_w / Omega_e) * (Omega_e / nu_0^B)
    # Using beta_e * Lambda_c where Lambda_c = v_the tau_e / L_T = (3 sqrt(pi) / (4 Z)) * v_the / (nu_0^B L_T)
    # => Omega_e / nu_0^B = (4 Z / (3 sqrt(pi))) * Lambda_c * (L_T / rho_e)
    # And <dB_w^2>/B_min^2 = c_B * beta_e * (rho_e / L_T)
    # => (<dB_w^2>/B_min^2) * (Omega_e / nu_0^B) = (4 Z / (3 sqrt(pi))) * c_B * beta_e * Lambda_c
    # Notice: locally along mirror, B(s) = b(s) B_min, so:
    #   beta_loc(s) = beta_e / b(s)^2,  rho_loc(s) = rho_e / b(s),  Omega_loc(s) = b(s) Omega_e
    #   eta_loc(s) = beta_loc * rho_loc / L_T = eta_HWI / b(s)^3
    #   v_w(s) / v_the = alpha_w / beta_loc(s) = (alpha_w / beta_e) * b(s)^2
    #   (<dB_w^2>/B_loc^2) * (Omega_loc / nu_0^B) = (4 Z / (3 sqrt(pi))) * c_B * beta_e * Lambda_c / b(s)^2
    # Wait: check! In Komarov/Yerger scaling, nu_w,loc ~ Omega_loc * beta_loc * rho_loc / L_T
    # = (b Omega_e) * (beta_e / b^2) * (rho_e / (b L_T)) = (Omega_e beta_e rho_e / L_T) / b^2!
    # Check: v_w(s) * b^2 cancels 1/b^2 in wave-frame term: (1/b) * (1/b^2) * b^2 = 1/b!
    pref_wave = (4.0 * cfg.Z / (3.0 * np.sqrt(np.pi))) * cfg.Lambda_c
    # v_the / (nu_0^B L_T) in dimensionless units:
    #   Lambda_c = (3 sqrt(pi) / (4 Z)) * v_the / (nu_0^B L_T)
    vth_over_nu0L = (4.0 * cfg.Z / (3.0 * np.sqrt(np.pi))) * cfg.Lambda_c

    xi_cen, edges_pos, dxi_cen = make_passing_xi_grid(Nh, xi_c, cfg.xi_power)
    # Build face points for both branches:
    # Negative branch edges: -edges_pos[::-1] (from -1 to -xi_c), length Nh+1
    # Positive branch edges: edges_pos (from xi_c to 1), length Nh+1
    edges_neg = -edges_pos[::-1]

    # Precompute bounce averages of Coulomb + wave coefficients at cell centers & faces
    def eval_bounce_coeffs(xi0_arr: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """
        Given xi0_arr (M,) in passing domain, return:
          K_pa (Ny, M):  < (|xi(s)| / b(s)) * nu_tot(s, y, xi(s)) >_s  [in nu_0^B units]
          S_w  (Ny, M):  < (1 / b(s)) * nu_HWI(s, y, xi(s)) * (v_w(s)/v_the) >_s [in nu_0^B units]
          w_b  (M,):     < |xi0| / (b(s) * |xi(s)|) >_s
        """
        M = len(xi0_arr)
        sigma = np.sign(xi0_arr)
        xi0_abs = np.abs(xi0_arr)
        K_pa = np.zeros((Ny, M))
        S_w = np.zeros((Ny, M))
        w_b = np.zeros(M)

        # Coulomb speed-only rate (constant in s, xi)
        nu_c = np.zeros(Ny)
        if cfg.include_Coulomb:
            nu_c += nu_D_ei_norm(y, cfg.Z)
            if cfg.include_Cee_energy or cfg.include_Cee_field:
                nu_c += nu_D_ee_norm(y)
            else:
                # Even without energy/field, include e-e deflection? Keep explicit flag
                pass

        # Firehose base amplitude: nu_FH,0 / nu_0^B = c_FH * beta_e / (2 tau_comp nu_0^B)
        # Since tau_comp = L_T / (v_the Q), 1/(tau_comp nu_0^B) = Q * vth_over_nu0L
        nu_fh_base = 0.5 * cfg.c_FH * cfg.beta_e * cfg.Q_firehose * vth_over_nu0L

        # Lion-roar cutoff
        b_crit = 1.0 + cfg.b_crit_frac * (R - 1.0)

        # Quadrature over s_grid (use 1 point if no mirror!)
        s_weights = np.ones(1) if not has_mirror else np.full(cfg.Ns, 1.0 / cfg.Ns)
        b_vals = np.ones(1) if not has_mirror else b_s

        for bs, ws in zip(b_vals, s_weights):
            rad = np.maximum(1.0 - (1.0 - xi0_arr**2) * bs, 0.0)
            xi_loc = sigma * np.sqrt(rad)
            xi_abs = np.abs(xi_loc)
            w_b += ws * xi0_abs / (bs * np.maximum(xi_abs, 1e-12))

            nu_loc = nu_c[:, None] * np.ones((1, M))
            # HWI contribution
            if cfg.hwi_mode != "none" and cfg.c_B > 0.0:
                beta_loc = cfg.beta_e / bs**2
                eta_loc = cfg.eta_HWI / bs**3
                amp_hwi = pref_wave * cfg.c_B * cfg.beta_e / bs**2
                nh_hwi = nu_hat_hwi(
                    y, xi_loc, beta_loc,
                    mode=cfg.hwi_mode,
                    alpha_w=cfg.alpha_w,
                    eta_HWI=eta_loc,
                    c_B=cfg.c_B,
                    broad_factor=cfg.broad_factor,
                    kmax_hwi=cfg.kmax_hwi,
                    cold_dispersion=cfg.cold_dispersion,
                )
                nu_hwi_loc = amp_hwi * nh_hwi
                nu_loc += nu_hwi_loc
                if cfg.include_wave_advection:
                    # Wave-frame RHS divided by vth_over_nu0L so both RHS terms share units v_the / L_T
                    vw_loc = cfg.alpha_w / beta_loc
                    S_w += ws * (1.0 / bs) * nu_hwi_loc * vw_loc / vth_over_nu0L

            # Firehose contribution (active everywhere, local beta_loc = beta_e / bs^2 -> scaling 1/bs^2)
            if cfg.Q_firehose > 0.0:
                fh_shape = nu_hat_firehose_shape(y, xi_loc, cfg.fh_mode)
                nu_loc += (nu_fh_base / bs**2) * fh_shape

            # Secondary lion-roar whistlers localized to mirror troughs (bs <= b_crit, R > 1)
            if cfg.alpha_LR > 0.0 and has_mirror and bs <= b_crit:
                beta_loc = cfg.beta_e / bs**2
                amp_lr = pref_wave * cfg.alpha_LR * cfg.beta_e / bs**2
                nu_loc += amp_lr * nu_hat_lion_roar(y, xi_loc, beta_loc)

            K_pa += ws * (xi_abs / bs) * nu_loc

        return K_pa, S_w, w_b

    # Evaluate K_pa and S_w at interior faces of negative branch (1..Nh-1) and positive branch (1..Nh-1)
    # and also at the trapped-passing boundary face +-xi_c (for Dirichlet BC h(+-xi_c) = 0 when R > 1,
    # OR regular zero-flux BC when R == 1 since 1 - xi^2 = 1 != 0 at xi=0 -> wait! When R==1, xi=0 IS
    # an INTERIOR face connecting -xi_0[Nh-1] and +xi_0[Nh]! Handle R==1 seamlessly as one continuous [-1, 1] grid!)
    _, _, w_b_cen = eval_bounce_coeffs(xi_cen)

    # Compute face conductances
    if has_mirror:
        K_neg_int, S_neg_int, _ = eval_bounce_coeffs(edges_neg[1:-1])
        K_pos_int, S_pos_int, _ = eval_bounce_coeffs(edges_pos[1:-1])
        K_neg_c, S_neg_c, _ = eval_bounce_coeffs(edges_neg[-1:])
        K_pos_c, S_pos_c, _ = eval_bounce_coeffs(edges_pos[:1])
    else:
        # Continuous grid on [-1, 1], with face at xi = 0 connecting index Nh-1 and Nh
        edges_all = np.concatenate([edges_neg[:-1], edges_pos])  # length 2*Nh + 1, edges_all[Nh] = 0.0
        K_all_int, S_all_int, _ = eval_bounce_coeffs(edges_all[1:-1])

    # Build sparse matrix A for unknowns h[i * Nxi + j] (row-major: speed i, angle j)
    rows: List[int] = []
    cols: List[int] = []
    vals: List[float] = []

    def add(r: int, c: int, v: float):
        rows.append(r)
        cols.append(c)
        vals.append(v)

    # Right-hand side vectors:
    #   rhs_T: temperature-gradient streaming
    #   rhs_E: unit ambipolar electric field (eps_E = e E_|| L_T / T_e = 1)
    #   rhs_W: whistler wave-frame advection drive
    rhs_T = np.zeros(Ny * Nxi)
    rhs_E = np.zeros(Ny * Nxi)
    rhs_W = np.zeros(Ny * Nxi)

    sigma_c = np.sign(xi_cen)
    xi_abs_c = np.abs(xi_cen)

    for i in range(Ny):
        yi = y[i]
        base = i * Nxi
        for j in range(Nxi):
            idx = base + j
            rhs_T[idx] = -sigma_c[j] * xi_abs_c[j] * yi * (yi**2 - 2.5)
            rhs_E[idx] = sigma_c[j] * xi_abs_c[j] * yi

        if has_mirror:
            # Negative branch j = 0 .. Nh-1 (edges_neg[0] = -1, edges_neg[Nh] = -xi_c)
            for j in range(Nh - 1):
                xf = edges_neg[j + 1]
                dj = xi_cen[j + 1] - xi_cen[j]
                cond = 0.5 * (1.0 - xf**2) / abs(xf) * K_neg_int[i, j] / dj
                # Flux leaving cell j toward j+1 is -cond*(h_{j+1} - h_j)
                # Equation: (flux_right - flux_left)/dxi = cond*(h_{j+1} - h_j)/dxi_j
                add(base + j, base + j, -cond / dxi_cen[j])
                add(base + j, base + j + 1, cond / dxi_cen[j])
                add(base + j + 1, base + j, cond / dxi_cen[j + 1])
                add(base + j + 1, base + j + 1, -cond / dxi_cen[j + 1])
                # Wave RHS: +(1/2) d/dxi [ (1 - xf^2) * S_w * (2 yi) ]
                fw = 0.5 * (1.0 - xf**2) * S_neg_int[i, j] * (2.0 * yi)
                rhs_W[base + j] += fw / dxi_cen[j]
                rhs_W[base + j + 1] -= fw / dxi_cen[j + 1]

            # Dirichlet BC h(-xi_c) = 0 at right edge of cell Nh-1
            xf = edges_neg[-1]  # -xi_c
            dj = abs(xf - xi_cen[Nh - 1])
            cond_c = 0.5 * (1.0 - xf**2) / max(abs(xf), 1e-12) * K_neg_c[i, 0] / dj
            add(base + Nh - 1, base + Nh - 1, -cond_c / dxi_cen[Nh - 1])
            fw_c = 0.5 * (1.0 - xf**2) * S_neg_c[i, 0] * (2.0 * yi)
            rhs_W[base + Nh - 1] += fw_c / dxi_cen[Nh - 1]

            # Positive branch j = Nh .. 2*Nh-1 (edges_pos[0] = +xi_c, edges_pos[Nh] = +1)
            # Dirichlet BC h(+xi_c) = 0 at left edge of cell Nh
            xf = edges_pos[0]
            dj = abs(xi_cen[Nh] - xf)
            cond_c = 0.5 * (1.0 - xf**2) / max(abs(xf), 1e-12) * K_pos_c[i, 0] / dj
            add(base + Nh, base + Nh, -cond_c / dxi_cen[Nh])
            fw_c = 0.5 * (1.0 - xf**2) * S_pos_c[i, 0] * (2.0 * yi)
            rhs_W[base + Nh] -= fw_c / dxi_cen[Nh]

            for j in range(Nh - 1):
                jj = Nh + j
                xf = edges_pos[j + 1]
                dj = xi_cen[jj + 1] - xi_cen[jj]
                cond = 0.5 * (1.0 - xf**2) / abs(xf) * K_pos_int[i, j] / dj
                add(base + jj, base + jj, -cond / dxi_cen[jj])
                add(base + jj, base + jj + 1, cond / dxi_cen[jj])
                add(base + jj + 1, base + jj, cond / dxi_cen[jj + 1])
                add(base + jj + 1, base + jj + 1, -cond / dxi_cen[jj + 1])
                fw = 0.5 * (1.0 - xf**2) * S_pos_int[i, j] * (2.0 * yi)
                rhs_W[base + jj] += fw / dxi_cen[jj]
                rhs_W[base + jj + 1] -= fw / dxi_cen[jj + 1]
        else:
            # Uniform field: continuous [-1, 1], face j+1/2 for j = 0 .. Nxi-2
            for j in range(Nxi - 1):
                xf = edges_all[j + 1]
                dj = xi_cen[j + 1] - xi_cen[j]
                # For uniform field, K_all_int = |xf| * nu_tot => K/|xf| = nu_tot cleanly even at xf=0!
                nu_face = K_all_int[i, j] / max(abs(xf), 1e-12) if abs(xf) > 1e-12 else None
                if nu_face is None:
                    # Direct evaluation at xf = 0 without dividing by 0!
                    nu_0 = 0.0
                    if cfg.include_Coulomb:
                        nu_0 += nu_D_ei_norm(np.array([yi]), cfg.Z)[0]
                        if cfg.include_Cee_energy or cfg.include_Cee_field:
                            nu_0 += nu_D_ee_norm(np.array([yi]))[0]
                    if cfg.hwi_mode != "none" and cfg.c_B > 0.0:
                        amp_hwi = pref_wave * cfg.c_B * cfg.beta_e
                        nu_0 += amp_hwi * nu_hat_hwi(
                            np.array([yi]), np.array([0.0]), cfg.beta_e,
                            mode=cfg.hwi_mode, alpha_w=cfg.alpha_w,
                            eta_HWI=cfg.eta_HWI, c_B=cfg.c_B, broad_factor=cfg.broad_factor,
                            kmax_hwi=cfg.kmax_hwi, cold_dispersion=cfg.cold_dispersion,
                        )[0, 0]
                    if cfg.Q_firehose > 0.0:
                        nu_fh_base = 0.5 * cfg.c_FH * cfg.beta_e * cfg.Q_firehose * vth_over_nu0L
                        nu_0 += nu_fh_base * nu_hat_firehose_shape(np.array([yi]), np.array([0.0]), cfg.fh_mode)[0, 0]
                    nu_face = nu_0
                cond = 0.5 * (1.0 - xf**2) * nu_face / dj
                add(base + j, base + j, -cond / dxi_cen[j])
                add(base + j, base + j + 1, cond / dxi_cen[j])
                add(base + j + 1, base + j, cond / dxi_cen[j + 1])
                add(base + j + 1, base + j + 1, -cond / dxi_cen[j + 1])
                fw = 0.5 * (1.0 - xf**2) * S_all_int[i, j] * (2.0 * yi)
                rhs_W[base + j] += fw / dxi_cen[j]
                rhs_W[base + j + 1] -= fw / dxi_cen[j + 1]

    # Add C_{eps,ee} energy diffusion operator (diagonal in xi_0, weighted by w_b)
    if cfg.include_Coulomb and cfg.include_Cee_energy:
        E_mat = build_energy_operator(y, y_edges, y_vol)
        for j in range(Nxi):
            wj = w_b_cen[j]
            for i in range(Ny):
                r = i * Nxi + j
                add(r, r, wj * E_mat[i, i])
                if i > 0:
                    add(r, (i - 1) * Nxi + j, wj * E_mat[i, i - 1])
                if i < Ny - 1:
                    add(r, (i + 1) * Nxi + j, wj * E_mat[i, i + 1])

    # Assemble base sparse operator (before dense rank-Ny C_ee^F field term)
    A_base = sp.csc_matrix((vals, (rows, cols)), shape=(Ny * Nxi, Ny * Nxi))

    # Add tiny gauge anchor only if R==1 and C_ee_energy=True?
    # Note: for R==1, constant h(y, xi) = const is in the nullspace of A_base (even mode!).
    # Project out or anchor the even density mode weakly: -1e-12*I? Better: add tiny
    # zero-mean constraint OR handle via exact odd projection when nu is even, and
    # tiny diagonal Tikhonov 1e-14 on the constant mode (only when R==1)!
    # Check: if h = const, C_PA[h]=0, C_eps[h]=0, C_ee^F[h]=0; adding eps_g * <h>_avg * 1
    # removes ONLY the constant nullspace without affecting ANY odd/heat-flux mode to 1e-13!
    # Wait: even better, for R==1, the exact solution has int f_1 d^3v = 0, so pinning
    # node (0, 0) or adding rank-1 projection (even weight) removes the single null mode cleanly.
    if not has_mirror and cfg.include_Coulomb and cfg.include_Cee_energy:
        # Pin mean density perturbation per speed? No, C_eps mixes speeds, leaving ONE global null vector (h=1).
        # Pin single cell (i=0, j=0) or add small shift to one row (or even simpler: shift row 0 to enforce sum(w h) = 0).
        pass

    # Solve with exact C_ee^F via Woodbury / dense-reduced P1 Schur complement!
    # Because C_ee^F[h] = sigma |xi_0| * sum_k F_h[i, k] * bar_g1[k], where
    #   bar_g1[k] = (3 / 2) * sum_j (sigma_j |xi_j| dxi_j) h[k, j]  /  1
    # Let u_j = (3/2) * sigma_j * |xi_j| * dxi_j, p_j = sigma_j * |xi_j|.
    # Wait: in a mirror field, check the flux-tube moment:
    #   int dxi xi f_1(s) = int_{pass} sigma b |xi_0| f_1 dxi_0
    #   and for uniform B, sum_j (3/2) xi_j^2 dxi_j = (3/2) * (2/3) = 1.0 identically!
    # Writing (A_base + U F_h V^T) h = b:
    #   Let z = V^T h  (length Ny!), where z[k] = sum_j u_j h[k, j].
    #   Solve A_base H_rhs = [rhs_T, rhs_E, rhs_W]   (3 solves, fast!)
    #   Wait: if we need F_h, solve (I + V^T A_base^{-1} U F_h) z = V^T A_base^{-1} rhs!
    #   Building V^T A_base^{-1} U requires Ny sparse solves with same LU factor (SUPER fast for Ny=64-128!).
    lu_A = A_base
    if not has_mirror:
        # Remove the single even constant nullspace mode h = const (and speed-wise constants
        # when C_eps=False) without perturbing any odd/heat-flux mode at O(1):
        # Add a tiny unit-scale regularization -1e-10 (in nu_0^B units, independent of max_diag
        # so high-Ny cells near y=0 never amplify it!). When R=1 and nu_tot is symmetric,
        # exact odd modes are orthogonal to h=const; when nu_tot is asymmetric, 1e-10 << nu_tot
        # everywhere (even at y=6.5, nu_ei = 0.0036 >> 1e-10).
        lu_A = A_base - 1e-10 * sp.eye(Ny * Nxi, format="csc")

    lu = spla.splu(lu_A)

    # Solve base system for the 3 RHS vectors
    hT0 = lu.solve(rhs_T)
    hE0 = lu.solve(rhs_E)
    hW0 = lu.solve(rhs_W)

    if cfg.include_Coulomb and cfg.include_Cee_field:
        F_h = build_Cee_field_operator(y, y_edges)
        u_j = 1.5 * sigma_c * xi_abs_c * dxi_cen   # (Nxi,)
        p_j = sigma_c * xi_abs_c                   # (Nxi,)
        # Build G_mat[i, k] = (V^T A^{-1} U)[i, k]
        G_mat = np.zeros((Ny, Ny))
        for k in range(Ny):
            ek = np.zeros(Ny * Nxi)
            ek[k * Nxi:(k + 1) * Nxi] = p_j
            xk = lu.solve(ek).reshape(Ny, Nxi)
            G_mat[:, k] = xk @ u_j
        M_wood = np.eye(Ny) + G_mat @ F_h
        # Compute corrections: h = h0 - A^{-1} U (F_h z), where M_wood z = V^T h0
        zT = np.linalg.solve(M_wood, hT0.reshape(Ny, Nxi) @ u_j)
        zE = np.linalg.solve(M_wood, hE0.reshape(Ny, Nxi) @ u_j)
        zW = np.linalg.solve(M_wood, hW0.reshape(Ny, Nxi) @ u_j)

        def apply_corr(h0: np.ndarray, z: np.ndarray) -> np.ndarray:
            rhs_c = ((F_h @ z)[:, None] * p_j[None, :]).ravel()
            return h0 - lu.solve(rhs_c)

        hT = apply_corr(hT0, zT).reshape(Ny, Nxi)
        hE = apply_corr(hE0, zE).reshape(Ny, Nxi)
        hW = apply_corr(hW0, zW).reshape(Ny, Nxi)
    else:
        hT = hT0.reshape(Ny, Nxi)
        hE = hE0.reshape(Ny, Nxi)
        hW = hW0.reshape(Ny, Nxi)

    # Zero-current ambipolar electric field constraint (flux-tube averaged):
    #   j_|| ~ int y^3 f_M(y) dy * int_{pass} sigma |xi_0| h dxi_0 = 0
    ang_flux_w = sigma_c * xi_abs_c * dxi_cen  # (Nxi,)
    def current_moment(h: np.ndarray) -> float:
        return float(np.sum(y_vol * y * (h @ ang_flux_w)) / inv_b_avg)

    def heat_moment(h: np.ndarray) -> float:
        # q_|| / q_fs = (1/2) m_e / (n_e T_e v_the) * (2 pi / <1/b>) int y^5 f_M dy int sigma|xi_0| h dxi_0 * (v_the / (nu_0^B L_T))
        # Check coefficient:
        #   q_|| = (1/2) m_e * 2 pi * n_e v_the^3 * (v_the / (nu_0^B L_T)) / <1/b> * int y^5 f_M h dxi_0 dy
        #   Divide by q_fs = (1/2) m_e n_e v_the^3:
        #     q_|| / q_fs = 2 pi * (v_the / (nu_0^B L_T)) / <1/b> * sum(y_vol * y^3 * (h @ ang_flux_w))
        # Check uniform Spitzer-Harm limit (R=1, h = h_net):
        #   ang_flux_w on xi^1 gives int_{-1}^1 xi^2 dxi = 2/3
        #   2 pi * (2/3) * (4 Z / (3 sqrt(pi))) * Lambda_c * sum(y_vol * y^3 * h_1)
        #   = (16 sqrt(pi) Z / 9) * Lambda_c * sum(y_vol * y^3 * h_1)
        #   Compare with kappa_SH / (n_e T_e tau_e / m_e) = gamma_T(Z):
        #     q_|| / q_fs = gamma_T(Z) * (n_e T_e tau_e / m_e) * (T_e / L_T) / (n_e T_e v_the)
        #                 = gamma_T(Z) * (T_e / (m_e v_the^2)) * (v_the tau_e / L_T) = (1/2) * gamma_T(Z) * Lambda_c!
        #   Check factor: (1/2) * (32 sqrt(pi) Z / 9) = (16 sqrt(pi) Z / 9)! EXACT MATCH!!
        return float(2.0 * np.pi * vth_over_nu0L / inv_b_avg * np.sum(y_vol * y**3 * (h @ ang_flux_w)))

    jT, jE, jW = current_moment(hT), current_moment(hE), current_moment(hW)
    eps_E_T = -jT / jE
    eps_E_W = -jW / jE
    eps_E_tot = eps_E_T + eps_E_W

    h_diff = hT + eps_E_T * hE
    h_adv = hW + eps_E_W * hE
    h_tot = h_diff + h_adv

    q_diff_over_qfs = heat_moment(h_diff)
    q_adv_over_qfs = heat_moment(h_adv)
    q_tot_over_qfs = q_diff_over_qfs + q_adv_over_qfs

    # Spitzer-Harm reference (for Z, uniform B): q_SH / q_fs = 0.5 * gamma_T(Z) * Lambda_c
    # Using exact Z=1 value 3.203 (and report Braginskii 3.1616 separately in benchmarks)
    gamma_T_SH = 3.2028 if abs(cfg.Z - 1.0) < 1e-8 else 128.0 / (3.0 * np.pi)
    q_SH_over_qfs = 0.5 * gamma_T_SH * cfg.Lambda_c
    S_kappa_SH = q_tot_over_qfs / q_SH_over_qfs if q_SH_over_qfs > 0 else np.nan
    S_kappa_diff = q_diff_over_qfs / q_SH_over_qfs if q_SH_over_qfs > 0 else np.nan

    # Residual check on total solution (before F_ee correction, compute full residual)
    rhs_tot = rhs_T + eps_E_tot * rhs_E + rhs_W
    if cfg.include_Coulomb and cfg.include_Cee_field:
        z_tot = h_tot @ u_j
        lhs_tot = A_base @ h_tot.ravel() + ((F_h @ z_tot)[:, None] * p_j[None, :]).ravel()
    else:
        lhs_tot = A_base @ h_tot.ravel()
    rel_res = float(np.linalg.norm(lhs_tot - rhs_tot) / max(np.linalg.norm(rhs_tot), 1e-30))

    # Current conservation residual
    j_res = abs(current_moment(h_tot)) / max(abs(jT) + abs(jW), 1e-30)

    # Also compute exact wave-frame momentum / Joule drag term (order v_w^2) & energy-extraction ratio
    # Effective mean free path ratio: lam_eff / L_T = 2 * q_diff / (gamma_T_SH * q_fs)
    out = {
        "cfg": asdict(cfg),
        "xi_c": xi_c,
        "inv_b_avg": inv_b_avg,
        "q_diff_over_qfs": q_diff_over_qfs,
        "q_adv_over_qfs": q_adv_over_qfs,
        "q_tot_over_qfs": q_tot_over_qfs,
        "q_SH_over_qfs": q_SH_over_qfs,
        "S_kappa_SH": S_kappa_SH,
        "S_kappa_diff": S_kappa_diff,
        "beta_q_over_qfs": cfg.beta_e * q_tot_over_qfs,
        "beta_min_q_min_over_qfs": inv_b_avg * cfg.beta_e * q_tot_over_qfs,
        "beta_q_diff_over_qfs": cfg.beta_e * q_diff_over_qfs,
        "beta_q_adv_over_qfs": cfg.beta_e * q_adv_over_qfs,
        "eps_E_T": eps_E_T,
        "eps_E_W": eps_E_W,
        "eps_E_tot": eps_E_tot,
        "rel_residual": rel_res,
        "current_residual": j_res,
    }
    if return_fields:
        out["y"] = y
        out["xi"] = xi_cen
        out["h_tot"] = h_tot
        out["h_diff"] = h_diff
        out["h_adv"] = h_adv
        out["y_vol"] = y_vol
        out["dxi"] = dxi_cen
    return out


def solve_self_consistent_hwi(
    cfg: OperatorConfig,
    q_crit_beta: Optional[float] = None,
    threshold_mode: Literal["trough", "flux_avg"] = "trough",
    rtol: float = 1e-4,
    max_cB: float = 1e3,
) -> Dict:
    """
    Solve for the self-consistent HWI wave amplitude c_B >= 0 satisfying a heat-flux
    marginal-stability threshold (Yerger et al. 2025 Sec. 6.5). Along a mirror flux tube
    with q_||(s) = b(s) <1/b>_s <q_||>_V and beta_{e,loc}(s) = beta_e / b(s)^2, the local
    dimensionless flux beta_{e,loc}(s) q_||(s) / q_fs = (<1/b>_s / b(s)) beta_e <q_||>_V / q_fs
    peaks at the trough b = 1:
      - threshold_mode == 'trough' (default): beta_{e,min} q_{||,min} / q_fs = <1/b>_s beta_e <q_||>_V / q_fs <= q_crit_beta
      - threshold_mode == 'flux_avg':         beta_e <q_||>_V / q_fs <= q_crit_beta
    If the HWI-free heat flux (c_B = 0) is already at or below threshold, HWI is
    quenched (c_B_sat = 0) and the HWI-free solution is returned. Otherwise, c_B_sat > 0
    is found so that the threshold holds with equality.

    When q_crit_beta is None, it defaults to the uniform-field collisionless SE flux
    at c_B = 1 for the same (beta_e, alpha_w, kmax_hwi, cold_dispersion), ~2.12155.
    """
    if q_crit_beta is None:
        r_ref = solve_ce_2d(replace(
            cfg, R_mirror=1.0, Ns=1, hwi_mode="SE", c_B=1.0,
            include_Coulomb=False, Q_firehose=0.0, alpha_LR=0.0,
        ))
        q_crit_beta = float(r_ref["beta_q_over_qfs"])

    # Determine target flux-tube-averaged beta_e * <q_||>_V / q_fs
    if threshold_mode == "trough" and cfg.R_mirror > 1.0 + 1e-12:
        s_grid = (np.arange(cfg.Ns) + 0.5) / cfg.Ns
        inv_b_avg = float(np.mean(1.0 / mirror_profile(s_grid, cfg.R_mirror, cfg.mirror_shape)))
        target_bq = q_crit_beta / inv_b_avg
    else:
        target_bq = q_crit_beta

    # Purely collisionless HWI-only limit (no Coulomb, no FH, no LR): exact 1/c_B scaling!
    pure_hwi = (not cfg.include_Coulomb) and (cfg.Q_firehose <= 0.0) and (cfg.alpha_LR <= 0.0)
    if pure_hwi:
        try:
            r1 = solve_ce_2d(replace(cfg, c_B=1.0))
            if r1["rel_residual"] > 1e-6 or not np.isfinite(r1["beta_q_over_qfs"]):
                raise RuntimeError("singular or ill-conditioned operator")
        except Exception as e:
            return {
                "hwi_active": True,
                "converged": False,
                "error": str(e),
                "c_B_sat": float("nan"),
                "q_crit_beta": float(q_crit_beta),
                "target_bq": float(target_bq),
                "threshold_mode": threshold_mode,
                "bq_no_hwi": float("inf"),
                "bq_sat": float("nan"),
                "S_kappa_sat": float("nan"),
            }
        denom = target_bq - r1["beta_q_adv_over_qfs"]
        if denom <= 0.0 or r1["beta_q_diff_over_qfs"] <= 0.0:
            return {
                "hwi_active": True,
                "converged": False,
                "error": "advection alone exceeds threshold",
                "c_B_sat": float("nan"),
                "q_crit_beta": float(q_crit_beta),
                "target_bq": float(target_bq),
                "threshold_mode": threshold_mode,
                "bq_no_hwi": float("inf"),
                "bq_sat": float("nan"),
                "S_kappa_sat": float("nan"),
            }
        cB_sat = float(r1["beta_q_diff_over_qfs"] / denom)
        rsat = solve_ce_2d(replace(cfg, c_B=cB_sat))
        return {
            "hwi_active": True,
            "converged": True,
            "c_B_sat": cB_sat,
            "q_crit_beta": float(q_crit_beta),
            "target_bq": float(target_bq),
            "threshold_mode": threshold_mode,
            "bq_no_hwi": float("inf"),
            "bq_sat": float(rsat["beta_q_over_qfs"]),
            "bq_adv_sat": float(rsat["beta_q_adv_over_qfs"]),
            "S_kappa_sat": float(rsat["S_kappa_SH"]),
            "rel_residual": float(rsat["rel_residual"]),
        }

    # General case with background scattering (Coulomb / firehose / lion roars)
    r0 = solve_ce_2d(replace(cfg, hwi_mode="none", c_B=0.0))
    bq0 = float(r0["beta_q_over_qfs"])
    if bq0 <= target_bq:
        return {
            "hwi_active": False,
            "converged": True,
            "c_B_sat": 0.0,
            "q_crit_beta": float(q_crit_beta),
            "target_bq": float(target_bq),
            "threshold_mode": threshold_mode,
            "bq_no_hwi": bq0,
            "bq_sat": bq0,
            "bq_adv_sat": 0.0,
            "S_kappa_sat": float(r0["S_kappa_SH"]),
            "rel_residual": float(r0["rel_residual"]),
        }

    def residual(cB: float) -> float:
        r = solve_ce_2d(replace(cfg, c_B=cB))
        return float(r["beta_q_over_qfs"]) - target_bq

    hi = 0.05
    while residual(hi) > 0.0:
        hi *= 2.0
        if hi > max_cB:
            return {
                "hwi_active": True,
                "converged": False,
                "error": f"c_B exceeded max_cB={max_cB}",
                "c_B_sat": float("nan"),
                "q_crit_beta": float(q_crit_beta),
                "target_bq": float(target_bq),
                "threshold_mode": threshold_mode,
                "bq_no_hwi": bq0,
                "bq_sat": float("nan"),
                "S_kappa_sat": float("nan"),
            }
    cB_sat = float(brentq(residual, 1e-7, hi, rtol=rtol))
    rsat = solve_ce_2d(replace(cfg, c_B=cB_sat))
    return {
        "hwi_active": True,
        "converged": True,
        "c_B_sat": cB_sat,
        "q_crit_beta": float(q_crit_beta),
        "target_bq": float(target_bq),
        "threshold_mode": threshold_mode,
        "bq_no_hwi": bq0,
        "bq_sat": float(rsat["beta_q_over_qfs"]),
        "bq_adv_sat": float(rsat["beta_q_adv_over_qfs"]),
        "S_kappa_sat": float(rsat["S_kappa_SH"]),
        "rel_residual": float(rsat["rel_residual"]),
    }


# ---------------------------------------------------------------------------
# 6. Quick self-test & Spitzer-Harm benchmark when run directly
# ---------------------------------------------------------------------------

if __name__ == "__main__":
    import json
    print("=== 1. Uniform Coulomb (Z=1, inf) convergence ===")
    for Ny in [32, 64, 96, 128]:
        r1 = solve_ce_2d(OperatorConfig(Ny=Ny, Nxi_half=16, Z=1.0, beta_e=100.0, Lambda_c=1.0))
        rinf = solve_ce_2d(OperatorConfig(Ny=Ny, Nxi_half=16, Z=1e6, beta_e=100.0, Lambda_c=1.0,
                                          include_Cee_energy=False, include_Cee_field=False))
        g1 = 2.0 * r1["q_tot_over_qfs"] / 1.0
        ginf = 2.0 * rinf["q_tot_over_qfs"] / 1.0
        print(f"Ny={Ny:3d}: Z=1 gamma_T={g1:.6f} (err vs 3.203: {(g1-3.203)/3.203:+.3e}, "
              f"eps_E={r1['eps_E_tot']:.6f}, res={r1['rel_residual']:.2e}) | "
              f"Lorentz gamma_T={ginf:.6f} (err vs 128/3pi: {(ginf-128/(3*np.pi))/(128/(3*np.pi)):+.3e})")

    print("\n=== 2. Mirror-only calibration (searching R for Komarov 2016) ===")
    for shape in ["sin2", "secular_trough", "saturated_wall"]:
        for R in [1.8, 2.2, 2.6, 3.0, 3.5]:
            st = mirror_geometry_stats(R, shape)
            print(f"  {shape:14s} R={R:.1f}: dB_rms/B={st['dB_rms_over_Bavg']:.3f}, "
                  f"S_p={st['S_p']:.3f}, lam_eff/lam={st['lam_eff_over_lam']:.3f}, S_D={st['S_D']:.3f}")

    print("\n=== 3. Quick mirror + full C_ee+C_ei smoke test (R=2.5, sin2) ===")
    for Ny, Nh in [(32, 16), (64, 32)]:
        rm = solve_ce_2d(OperatorConfig(Ny=Ny, Nxi_half=Nh, R_mirror=2.5, mirror_shape="sin2",
                                        Z=1.0, beta_e=100.0, Lambda_c=1.0))
        print(f"  Ny={Ny}, Nh={Nh}: S_kappa={rm['S_kappa_SH']:.4f}, res={rm['rel_residual']:.2e}, j_res={rm['current_residual']:.2e}")

    print("\n=== 4. Quick HWI + Coulomb smoke test (beta=40, Lambda_c=1.0) ===")
    for hmode in ["QL", "QL_broad", "SE", "Drake21"]:
        rh = solve_ce_2d(OperatorConfig(Ny=64, Nxi_half=48, Z=1.0, beta_e=40.0, Lambda_c=1.0,
                                        hwi_mode=hmode, eta_HWI=0.16, c_B=1.0))
        print(f"  {hmode:8s}: beta*q_tot/qfs={rh['beta_q_over_qfs']:.4f} "
              f"(diff={rh['beta_q_diff_over_qfs']:.4f}, adv={rh['beta_q_adv_over_qfs']:.4f}), "
              f"S_kappa={rh['S_kappa_SH']:.4f}, res={rh['rel_residual']:.2e}")
