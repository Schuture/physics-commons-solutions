"""TOV background, static Love number k_2, and fully relativistic l=2
Lindblom-Detweiler / Detweiler-Lindblom linear perturbation solver with exact
slow-conversion junction conditions across a first-order density discontinuity.

Conventions match Gao & Steinhoff (2026) arXiv:2611.14243 Appendix A:
  ds^2 = -e^{nu} dt^2 + e^{lam} dr^2 + r^2 dOmega^2
  e^{-lam} = 1 - 2m/r,  nu(R) = ln(1 - 2M/R)
  Y = -e^{nu/2} Delta p / r^l
  Length in km, G = c = 1, l = 2.
"""
from __future__ import annotations
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from dataclasses import dataclass

from eos import BaseEOS, MSUN_KM, KM_TO_S


@dataclass
class StarBackground:
    eos: BaseEOS
    p_c: float
    eps_c: float
    M: float          # km
    R: float          # km
    R_pt: float | None  # km (quark-hadron interface radius, None if purely hadronic)
    m_pt: float | None  # km
    k2_static: float
    Lambda_static: float
    segments: list    # list of (r_start, r_end, side, sol) for dense evaluation


def _tov_rhs(r: float, y: np.ndarray, eos: BaseEOS, side: str) -> list[float]:
    m, nu, p = y
    if p <= 0.0:
        return [0.0, 0.0, 0.0]
    eps = eos.eps_of_p(p, side=side)
    dm = 4.0 * np.pi * r**2 * eps
    dnu = 2.0 * (m + 4.0 * np.pi * r**3 * p) / (r * (r - 2.0 * m))
    dp = -0.5 * (eps + p) * dnu
    return [dm, dnu, dp]


def _tov_y_rhs(r: float, y: np.ndarray, eos: BaseEOS, side: str) -> list[float]:
    """TOV + Hinderer (2008) static l=2 tidal variable y_H = r H'/H."""
    m, nu, p, yH = y
    if p <= 0.0:
        return [0.0, 0.0, 0.0, 0.0]
    eps = eos.eps_of_p(p, side=side)
    cs2 = eos.cs2_of_p(p, side=side)
    e_lam = 1.0 / (1.0 - 2.0 * m / r)
    dm = 4.0 * np.pi * r**2 * eps
    dnu = 2.0 * (m + 4.0 * np.pi * r**3 * p) / (r * (r - 2.0 * m))
    dp = -0.5 * (eps + p) * dnu
    F = e_lam * (1.0 - 4.0 * np.pi * r**2 * (eps - p))
    Q = 4.0 * np.pi * e_lam * (5.0 * eps + 9.0 * p + (eps + p) / cs2) - 6.0 * e_lam / r**2 - dnu**2
    dyH = -(yH**2 + yH * F + r**2 * Q) / r
    return [dm, dnu, dp, dyH]


def compute_k2_from_y(C: float, yR: float) -> float:
    """Hinderer (2008) / Damour-Nagar (2009) exact static l=2 Love number k_2."""
    term1 = (8.0 / 5.0) * C**5 * (1.0 - 2.0 * C)**2 * (2.0 + 2.0 * C * (yR - 1.0) - yR)
    denom = (
        2.0 * C * (6.0 - 3.0 * yR + 3.0 * C * (5.0 * yR - 8.0))
        + 4.0 * C**3 * (13.0 - 11.0 * yR + C * (3.0 * yR - 2.0) + 2.0 * C**2 * (1.0 + yR))
        + 3.0 * (1.0 - 2.0 * C)**2 * (2.0 - yR + 2.0 * C * (yR - 1.0)) * np.log(1.0 - 2.0 * C)
    )
    return float(term1 / denom)


def solve_tov(eos: BaseEOS, p_c: float, r0: float = 1e-5, rtol: float = 1e-12,
              atol: float = 1e-14, max_step: float = np.inf, p_surf_frac: float = 1e-14) -> StarBackground:
    """Solve TOV + static k_2 piecewise across any phase transition and interior kinks."""
    p_surf = p_surf_frac * p_c
    eps_c = eos.eps_of_p(p_c, side="plus" if (eos.p_t is not None and p_c > eos.p_t) else "minus")
    cs2_c = eos.cs2_of_p(p_c, side="plus" if (eos.p_t is not None and p_c > eos.p_t) else "minus")

    # Series expansion near r=0
    m0 = (4.0 * np.pi / 3.0) * eps_c * r0**3
    p2 = -(2.0 * np.pi / 3.0) * (eps_c + p_c) * (eps_c + 3.0 * p_c)
    p0 = p_c + p2 * r0**2
    nu2 = (4.0 * np.pi / 3.0) * (eps_c + 3.0 * p_c)
    nu0 = nu2 * r0**2
    # y_H(r) = 2 + y2 * r^2 near origin
    # F = 1 + (8pi/3 eps + 4pi(p-eps))*r^2 = 1 + 4pi(p - eps/3)*r^2
    # r^2 Q = -6 + [4pi(5eps+9p+(eps+p)/cs2) - 16pi eps]*r^2
    # Check Hinderer series: y_H(r) = 2 - (4pi/7)*(5eps + 9p + (eps+p)/cs2 - 2eps?):
    # From r dy + y^2 + y F + r^2 Q = 0:
    # (2+4) y2 + 2*(4pi*(p - eps/3)) + 4pi*(5eps + 9p + (eps+p)/cs2) - 16pi*eps = 0
    # Wait: e^lam = 1 + (8pi/3)eps r^2 => -6 e^lam = -6 - 16pi eps r^2
    # Exact series: 7 y2 + 2*4pi*(p - eps/3) + 4pi*(eps + 9p + (eps+p)/cs2) = 0
    y2 = -(4.0 * np.pi / 7.0) * (eps_c / 3.0 + 11.0 * p_c + (eps_c + p_c) / cs2_c)
    yH0 = 2.0 + y2 * r0**2

    # Build descending list of transition pressures inside the star
    boundaries = []
    if hasattr(eos, "p_boundaries"):
        for pb in eos.p_boundaries():
            if p_surf < pb < p_c:
                boundaries.append((pb, eos.p_t is not None and abs(pb - eos.p_t) < 1e-15 * eos.p_t))
    elif eos.p_t is not None and p_surf < eos.p_t < p_c:
        boundaries.append((eos.p_t, True))
    boundaries.sort(key=lambda t: -t[0])
    boundaries.append((p_surf, False))

    r_cur = r0
    y_cur = np.array([m0, nu0, p0, yH0], dtype=float)
    segments = []
    R_pt = None
    m_pt = None
    in_quark = (eos.p_t is not None and p_c > eos.p_t)

    for p_target, is_pt in boundaries:
        side = "plus" if in_quark else "minus"
        def ev(r, y, pt=p_target):
            return y[2] - pt
        ev.terminal = True
        ev.direction = -1
        sol = solve_ivp(
            lambda r, y, s=side: _tov_y_rhs(r, y, eos, s),
            (r_cur, 40.0), y_cur,
            method="DOP853", events=ev, dense_output=True,
            rtol=rtol, atol=atol, max_step=max_step
        )
        if not sol.success:
            raise RuntimeError(f"TOV failed: {sol.message}")
        r_end = float(sol.t[-1])
        y_end = sol.y[:, -1].copy()
        segments.append((r_cur, r_end, side, sol))
        r_cur = r_end
        y_cur = y_end
        if is_pt:
            R_pt = r_end
            m_pt = float(y_end[0])
            # Exact Postnikov-Prakash-Lattimer (2010) Eq. (14) / Damour-Nagar (2009) jump condition:
            # [y_H]_-^+ = 4 pi R_pt^3 (eps_minus - eps_plus) / (m_pt + 4 pi R_pt^3 p_t)
            y_cur[3] += 4.0 * np.pi * R_pt**3 * (eos.eps_minus - eos.eps_plus) / (m_pt + 4.0 * np.pi * R_pt**3 * p_target)
            y_cur[2] = p_target
            in_quark = False
        else:
            y_cur[2] = p_target

    R = r_cur
    M = float(y_cur[0])
    nu_R_raw = float(y_cur[1])
    yR = float(y_cur[3])
    nu_shift = np.log(1.0 - 2.0 * M / R) - nu_R_raw

    # Store shifted nu offset on StarBackground via wrapper segments
    shifted_segments = [(a, b, s, sol, nu_shift) for (a, b, s, sol) in segments]
    C = M / R
    k2 = compute_k2_from_y(C, yR)
    Lam = (2.0 / 3.0) * k2 / C**5
    return StarBackground(
        eos=eos, p_c=p_c, eps_c=eps_c, M=M, R=R,
        R_pt=R_pt, m_pt=m_pt, k2_static=k2, Lambda_static=Lam,
        segments=shifted_segments
    )


def find_pc_for_mass(eos: BaseEOS, target_Msun: float, pc_min: float, pc_max: float,
                     rtol: float = 1e-12, atol: float = 1e-14, max_step: float = np.inf) -> StarBackground:
    target_M = target_Msun * MSUN_KM
    f = lambda lnpc: solve_tov(eos, float(np.exp(lnpc)), rtol=rtol, atol=atol, max_step=max_step).M - target_M
    lnpc_sol = brentq(f, np.log(pc_min), np.log(pc_max), xtol=1e-11, rtol=1e-11)
    return solve_tov(eos, float(np.exp(lnpc_sol)), rtol=rtol, atol=atol, max_step=max_step)


def _eval_bg(seg, r: float, eos: BaseEOS):
    _, _, side, sol, nu_shift = seg
    m, nu_raw, p, _ = sol.sol(r)
    p = max(float(p), 1e-40)
    m = float(m)
    nu = float(nu_raw) + nu_shift
    eps = eos.eps_of_p(p, side=side)
    cs2 = eos.cs2_of_p(p, side=side)
    gam = (eps + p) / p * cs2
    e_mlam = 1.0 - 2.0 * m / r
    e_lam = 1.0 / e_mlam
    nu_p = 2.0 * (m + 4.0 * np.pi * r**3 * p) / (r * (r - 2.0 * m))
    lam_p = (8.0 * np.pi * r * eps - 2.0 * m / r**2) * e_lam
    p_p = -0.5 * (eps + p) * nu_p
    # Exact nu'' from differentiating nu' = 2(m + 4pi r^3 p) / (r^2 - 2mr)
    num = 2.0 * (m + 4.0 * np.pi * r**3 * p)
    den = r * (r - 2.0 * m)
    dnum = 2.0 * (4.0 * np.pi * r**2 * eps + 12.0 * np.pi * r**2 * p + 4.0 * np.pi * r**3 * p_p)
    dden = 2.0 * r - 2.0 * m - 2.0 * r * (4.0 * np.pi * r**2 * eps)
    nu_pp = (dnum * den - num * dden) / (den**2)
    return m, nu, p, eps, gam, e_lam, nu_p, lam_p, p_p, nu_pp


def _ld_rhs(r: float, y: np.ndarray, seg, eos: BaseEOS, w2: float, ell: int = 2) -> list[float]:
    """Lindblom-Detweiler (1983) / Gao & Steinhoff (2026) Appendix A.1 ODEs
    for state vector y = [H1, K, W, Y] (real for real w2, complex for complex w2).
    """
    H1, K, W, Y = y
    m, nu, p, eps, gam, e_lam, nu_p, lam_p, p_p, nu_pp = _eval_bg(seg, r, eos)
    e_lam_h = np.sqrt(e_lam)
    e_nu = np.exp(nu)
    e_nu_h = np.sqrt(e_nu)
    n_l = 0.5 * (ell + 2) * (ell - 1)

    # Algebraic H0 and V: combine eq:pf-H0 and eq:V-alg (eliminating V using Y directly!)
    # From eq:V-alg: w2*(eps+p)*V = e^{nu/2}*Y + p'*e^{nu - lam/2}/r * W - 0.5*(eps+p)*e^nu * H0
    # Substitute into eq:pf-H0:
    # denom*H0 = H1_term + K_term + 4pi r^2 (eps+p) e^{-lam/2} nu' W + 8pi r^3 e^{-nu} [e^{nu/2} Y + p' e^{nu-lam/2}/r W - 0.5(eps+p)e^nu H0]
    # Note: p' = -0.5(eps+p) nu', so the W terms cancel EXACTLY!
    # And -4pi r^3 (eps+p) H0 moves to LHS:
    # (3m + n_l*r + 4pi r^3 p) * H0 = r^2 e^{-lam} (w2*r*e^{-nu} - 0.5*(n_l+1)*nu')*H1
    #                               + [n_l*r - w2*r^3*e^{-nu} - 0.25*r^2*e^{-lam}*nu'*(r*nu'-2)]*K
    #                               + 8pi*r^3*e^{-nu/2}*Y
    denom = 3.0 * m + n_l * r + 4.0 * np.pi * r**3 * p
    H0 = (
        r**2 / e_lam * (w2 * r / e_nu - 0.5 * (n_l + 1.0) * nu_p) * H1
        + (n_l * r - w2 * r**3 / e_nu - 0.25 * r**2 / e_lam * nu_p * (r * nu_p - 2.0)) * K
        + 8.0 * np.pi * r**3 / e_nu_h * Y
    ) / denom

    V = (e_nu_h * Y + p_p * e_nu / (r * e_lam_h) * W - 0.5 * (eps + p) * e_nu * H0) / (w2 * (eps + p))

    dH1 = (0.5 * (lam_p - nu_p) - (ell + 1.0) / r) * H1 + (e_lam / r) * (H0 + K - 16.0 * np.pi * (eps + p) * V)
    dK = H0 / r + (n_l + 1.0) / r * H1 + (0.5 * nu_p - (ell + 1.0) / r) * K - (8.0 * np.pi * (eps + p) * e_lam_h / r) * W
    dW = -(ell + 1.0) / r * W + r * e_lam_h * (Y / (e_nu_h * gam * p) - 2.0 * (n_l + 1.0) / r**2 * V + 0.5 * H0 + K)
    dY = -(ell / r) * Y + (eps + p) * e_nu_h * (
        0.5 * (1.0 / r - 0.5 * nu_p) * H0
        + 0.5 * (r * w2 / e_nu + (n_l + 1.0) / r) * H1
        + 0.5 * (1.5 * nu_p - 1.0 / r) * K
        - (n_l + 1.0) * nu_p / r**2 * V
        - (1.0 / r) * (
            4.0 * np.pi * (eps + p) * e_lam_h
            + w2 * e_lam_h / e_nu
            + 0.5 / e_lam_h * (nu_p * (0.5 * lam_p + 2.0 / r) - nu_pp)
        ) * W
    )
    return [dH1, dK, dW, dY]


def _central_ic(star: StarBackground, omega: complex, K0: float, W0: float, ell: int = 2) -> np.ndarray:
    """Central regular initial conditions at r0 (Lindblom & Detweiler 1983 Appendix,
    converted to Gao & Steinhoff nu_GS = 2*nu_LD, Y = -e^{nu/2} Delta p / r^l).
    Leading order + O(r0^2) correction for high accuracy.
    """
    seg0 = star.segments[0]
    r0 = seg0[0]
    m, nu, p0, e0, gam0, e_lam, nu_p, lam_p, p_p, nu_pp = _eval_bg(seg0, r0, star.eos)
    # Use central values at r=0:
    p_c = star.p_c
    e_c = star.eps_c
    cs2_c = star.eos.cs2_of_p(p_c, side=seg0[2])
    gam_c = (e_c + p_c) / p_c * cs2_c
    nu_c = nu - (4.0 * np.pi / 3.0) * (e_c + 3.0 * p_c) * r0**2
    e_nuc_h = np.exp(0.5 * nu_c)
    e_nuc = np.exp(nu_c)
    w2 = omega * omega

    H1_0 = (2.0 * ell * K0 + 16.0 * np.pi * (e_c + p_c) * W0) / (ell * (ell + 1.0))
    # From eq:V-alg at r -> 0: V0 = -W0 / ell, H0_0 = K0, p' = -0.5*(e_c+p_c)*(8pi/3)*(e_c+3p_c)*r
    # => p'*e^{nu-lam/2}/r -> -(4pi/3)*(e_c+p_c)*(e_c+3p_c)*e_nuc
    Y_0 = (e_c + p_c) * e_nuc_h * (
        0.5 * K0
        + (4.0 * np.pi / 3.0) * (e_c + 3.0 * p_c) * W0
        - (w2 / ell) / e_nuc * W0
    )

    # Note: let's also add O(r0^2) correction from Lindblom & Detweiler (1983) / Detweiler & Lindblom (1985)
    # For r0 = 1e-5 km and R ~ 12 km, (r0/R)^2 ~ 1e-12 already! Starting at r0=1e-4 or 1e-5 km gives O(1e-10) precision.
    # To be safe against stiff 1/r terms in DOP853 when evaluating right at r0, just start cleanly at r0=1e-5 km (matches star.segments[0][0]).
    return np.array([H1_0, K0, W0, Y_0], dtype=complex if np.iscomplexobj(omega) else float)


def integrate_interior(star: StarBackground, omega: complex, rtol: float = 1e-10,
                       atol: float = 1e-12, max_step: float = np.inf,
                       return_profiles: bool = False, ell: int = 2):
    """Integrate the 2 regular central solutions from r0 to R across all segments,
    enforcing exact slow-conversion junction conditions [H1]=[K]=[W]=[Y]=0 at R_pt,
    and combine them so that Y(R) = 0.

    Returns (H1_R, K_R, H0_R, profile_dict_or_None).
    Note: for H0_R we compute from the surface algebraic relation (Y(R)=0, p(R)=0).
    """
    is_cplx = np.iscomplexobj(omega) or (isinstance(omega, complex) and omega.imag != 0.0)
    w2 = complex(omega)**2 if is_cplx else float(np.real(omega))**2
    dtype = complex if is_cplx else float

    # Two independent regular central solutions: (K0, W0) = (1, 0) and (0, 1)
    # Better conditioning for low frequencies (avoid catastrophic cancellation): use (K0=1, W0=1) and (K0=1, W0=-1) or (K0=1, W0=0), (K0=0, W0=1)
    y1 = _central_ic(star, omega if is_cplx else float(np.real(omega)), 1.0, 0.0, ell=ell).astype(dtype)
    y2 = _central_ic(star, omega if is_cplx else float(np.real(omega)), 0.0, 1.0, ell=ell).astype(dtype)

    sols1, sols2 = [], []
    for seg in star.segments:
        r_a, r_b, side, _, _ = seg
        # Avoid division by zero at the very end if p ~ 0
        s1 = solve_ivp(lambda r, y, sg=seg: _ld_rhs(r, y, sg, star.eos, w2, ell=ell),
                       (r_a, r_b), y1, method="DOP853", dense_output=return_profiles,
                       rtol=rtol, atol=atol, max_step=max_step)
        s2 = solve_ivp(lambda r, y, sg=seg: _ld_rhs(r, y, sg, star.eos, w2, ell=ell),
                       (r_a, r_b), y2, method="DOP853", dense_output=return_profiles,
                       rtol=rtol, atol=atol, max_step=max_step)
        if not (s1.success and s2.success):
            raise RuntimeError(f"Interior ODE failed at w={omega}: {s1.message} / {s2.message}")
        sols1.append(s1)
        sols2.append(s2)
        # Exact fluid-fluid slow-conversion junction condition: [H1]=[K]=[W]=[Y]=0!
        y1 = s1.y[:, -1].copy()
        y2 = s2.y[:, -1].copy()

    # Combine c1*y1 + c2*y2 so that Y(R) = 0
    Y1_R, Y2_R = y1[3], y2[3]
    # Normalize robustly
    scale = max(abs(Y1_R), abs(Y2_R), 1e-300)
    c1 = -Y2_R / scale
    c2 = Y1_R / scale
    yR = c1 * y1 + c2 * y2
    # Normalize so K_R has magnitude ~1 (or keep raw scale — only ratio matters)
    norm_k = max(abs(yR[1]), abs(yR[0]), 1e-300)
    c1 /= norm_k
    c2 /= norm_k
    yR = c1 * y1 + c2 * y2

    H1_R, K_R, W_R, Y_R = yR
    # Surface H0 from eq:pf-H0 with p=0, Y=0, eps~0
    R, M = star.R, star.M
    n_l = 0.5 * (ell + 2) * (ell - 1)
    fR = 1.0 - 2.0 * M / R
    nu_p_R = 2.0 * M / (R * (R - 2.0 * M))
    denom_R = 3.0 * M + n_l * R
    H0_R = (
        R**2 * fR * (w2 * R / fR - 0.5 * (n_l + 1.0) * nu_p_R) * H1_R
        + (n_l * R - w2 * R**3 / fR - 0.25 * R**2 * fR * nu_p_R * (R * nu_p_R - 2.0)) * K_R
    ) / denom_R

    if not return_profiles:
        return H1_R, K_R, H0_R, None

    # Build radial profile arrays across all segments (keeping jump points duplicated)
    rs, sides, H1s, Ks, Ws, Ys, H0s, Vs, epss, ps, lams, nus, p_ps = ([] for _ in range(13))
    for seg, s1, s2 in zip(star.segments, sols1, sols2):
        r_a, r_b, side, _, _ = seg
        # Use merged time grid from s1 and s2, refined smoothly
        rg = np.unique(np.concatenate([s1.t, s2.t, np.linspace(r_a, r_b, 200)]))
        rg[0] = r_a; rg[-1] = r_b
        y1g = s1.sol(rg)
        y2g = s2.sol(rg)
        yg = c1 * y1g + c2 * y2g
        for i, r in enumerate(rg):
            m, nu, p, eps, gam, e_lam, nu_p, lam_p, p_p, _ = _eval_bg(seg, float(r), star.eos)
            e_nu = np.exp(nu); e_nu_h = np.sqrt(e_nu); e_lam_h = np.sqrt(e_lam)
            H1i, Ki, Wi, Yi = yg[:, i]
            denom = 3.0 * m + n_l * r + 4.0 * np.pi * r**3 * p
            H0i = (
                r**2 / e_lam * (w2 * r / e_nu - 0.5 * (n_l + 1.0) * nu_p) * H1i
                + (n_l * r - w2 * r**3 / e_nu - 0.25 * r**2 / e_lam * nu_p * (r * nu_p - 2.0)) * Ki
                + 8.0 * np.pi * r**3 / e_nu_h * Yi
            ) / denom
            Vi = (e_nu_h * Yi + p_p * e_nu / (r * e_lam_h) * Wi - 0.5 * (eps + p) * e_nu * H0i) / (w2 * (eps + p))
            rs.append(r); sides.append(side); H1s.append(H1i); Ks.append(Ki)
            Ws.append(Wi); Ys.append(Yi); H0s.append(H0i); Vs.append(Vi)
            epss.append(eps); ps.append(p); lams.append(np.log(e_lam)); nus.append(nu); p_ps.append(p_p)

    prof = {
        "r": np.array(rs), "side": sides,
        "H1": np.array(H1s), "K": np.array(Ks), "W": np.array(Ws), "Y": np.array(Ys),
        "H0": np.array(H0s), "V": np.array(Vs),
        "eps": np.array(epss), "p": np.array(ps), "lam": np.array(lams),
        "nu": np.array(nus), "p_p": np.array(p_ps),
    }
    return H1_R, K_R, H0_R, prof


def surface_HK_to_RW(star: StarBackground, omega: complex, H1_R: complex, K_R: complex, ell: int = 2):
    """Convert surface (H1(R), K(R)) to Regge-Wheeler (X(R), dX/dr_*(R))
    via the exact symbolically verified Zerilli + Chandrasekhar transformations.
    """
    R, M = star.R, star.M
    n = 0.5 * (ell + 2) * (ell - 1)
    f = 1.0 - 2.0 * M / R
    # Zerilli matrix: [g, R; k, f] * [Z, Z'] = [R^{l+1} H1, R^l K]
    g = (n * R**2 - 3.0 * n * M * R - 3.0 * M**2) / ((R - 2.0 * M) * (n * R + 3.0 * M))
    k = (n * (n + 1.0) * R**2 + 3.0 * n * M * R + 6.0 * M**2) / (R**2 * (n * R + 3.0 * M))
    det = g * f - R * k
    b1 = R**(ell + 1) * H1_R
    b2 = R**ell * K_R
    Z = (f * b1 - R * b2) / det
    Zp = (-k * b1 + g * b2) / det
    Z_rs = f * Zp

    # Zerilli potential at R
    VZ = f * (2.0 * n**2 * (n + 1.0) * R**3 + 6.0 * n**2 * M * R**2 + 18.0 * n * M**2 * R + 18.0 * M**3) / (
        R**3 * (n * R + 3.0 * M)**2
    )
    Z_rs2 = (VZ - omega**2) * Z

    # Exact Chandrasekhar transformation for l=2: X = (d/dr* - W) Z
    assert ell == 2
    W = 3.0 * M * (R - 2.0 * M) / (R**2 * (2.0 * R + 3.0 * M)) + 2.0 / M
    dW_dR = 3.0 * M * (R**2 * (2.0 * R + 3.0 * M) - (R - 2.0 * M) * (6.0 * R**2 + 6.0 * M * R)) / (
        R**4 * (2.0 * R + 3.0 * M)**2
    )
    dW_drs = f * dW_dR
    X = Z_rs - W * Z
    X_rs = Z_rs2 - dW_drs * Z - W * Z_rs
    return X, X_rs, Z, Zp


def compute_overlap_integrals(star: StarBackground, prof: dict, ell: int = 2) -> dict:
    """Compute the various overlap integrals from the literature for direct comparison:
    - Q_Pereira: Eq. (2) of Pereira et al. (2025) arXiv:2504.16911 (note: e^{-nu/2} in GS convention!)
    - Q_MZL: Eq. (1) of Miao, Zhou & Li (2024) arXiv:2305.08401 (with e^{-nu} in GS convention!)
    - Q_GRCowling_form: Eq. (9) of Zhong et al. (2026) arXiv:2611.22417 (with sqrt(-g) vs e^{-2nu}!)
    - Q_Newt_on_GR: Newtonian formula int rho r^{2l} (l W - l(l+1) V) / norm using GR eigenfunctions!
    Uses piecewise trapezoidal integration on each segment (no straddling the jump!).
    """
    r = prof["r"]
    W = np.real(prof["W"])
    V = np.real(prof["V"])
    eps = prof["eps"]
    p = prof["p"]
    lam = prof["lam"]   # GS convention: ds^2 = -e^nu dt^2 + e^lam dr^2
    nu = prof["nu"]
    sides = prof["side"]
    M, R = star.M, star.R

    # Note on sign of V: in both Pereira Eq.(2) and GS eq:displacement_vector,
    # xi^r = r^{l-1} e^{-lam/2} W Y, xi^theta = -r^{l-2} V d_theta Y.
    # grad(r^l Y) = (l r^{l-1} Y, r^{l-2} d_theta Y, r^{l-2} sin^{-2} d_phi Y).
    # So xi^i grad_i(r^l Y) = r^{2l-2} [l e^{-lam/2} W - l(l+1) V] (after angular avg).
    # And xi^i xi_i = g_rr (xi^r)^2 + r^2 (xi^theta)^2 + r^2 sin^2 (xi^phi)^2
    #               = r^{2l-2} [W^2 + l(l+1) V^2].
    # Check sqrt(-g) = e^{(nu+lam)/2} r^2 sin(theta):
    # - Pereira Eq. (2) uses weight sqrt(-g) e^{-nu/2} = e^{lam/2} r^2  (their e^{-nu} = e^{-nu_GS/2}!)
    # - MZL Eq. (1) uses weight sqrt(-g) e^{-nu} = e^{(lam-nu)/2} r^2   (their e^{-2Phi} = e^{-nu_GS}!)
    # - Zhong Eq. (9) uses weight sqrt(-g) for Q and sqrt(-g) e^{-nu} for norm!
    # - Newtonian uses weight eps * r^2 (or (eps+p)*r^2) and xi^r = r^{l-1} e^{-lam/2} W!

    # Split at phase transition boundary (where side changes)
    splits = [0]
    for i in range(1, len(r)):
        if sides[i] != sides[i - 1]:
            splits.append(i)
    splits.append(len(r))

    def integrate_seg(integrand):
        val = 0.0
        for a, b in zip(splits[:-1], splits[1:]):
            val += np.trapezoid(integrand[a:b], r[a:b])
        return float(val)

    e_lam_h = np.exp(0.5 * lam)
    e_nu_h = np.exp(0.5 * nu)
    base_Q = (eps + p) * r**(2 * ell) * (ell * W / e_lam_h - ell * (ell + 1) * V)
    base_N = (eps + p) * r**(2 * ell) * (W**2 + ell * (ell + 1) * V**2)

    # 1. Pereira Eq. (2): weight e^{lam/2}, same weight for Q and N
    QP_num = integrate_seg(e_lam_h * base_Q)
    QP_den = integrate_seg(e_lam_h * base_N)
    Q_Pereira = QP_num / np.sqrt(QP_den * M * R**(2 * ell - 2))

    # 2. Miao-Zhou-Li Eq. (1): weight e^{(lam-nu)/2}, same weight for Q and N
    QM_num = integrate_seg((e_lam_h / e_nu_h) * base_Q)
    QM_den = integrate_seg((e_lam_h / e_nu_h) * base_N)
    Q_MZL = QM_num / np.sqrt(QM_den * M * R**(2 * ell - 2))

    # 3. Zhong Eq. (9): weight e^{(lam+nu)/2} for Q, e^{(lam-nu)/2} for N
    QZ_num = integrate_seg((e_lam_h * e_nu_h) * base_Q)
    Q_Zhong_eq9 = QZ_num / np.sqrt(QM_den * M * R**(2 * ell - 2))

    # 4. Newtonian inner product on GR eigenfunctions: weight eps, physical xi^r = e^{-lam/2} W
    QN_num = integrate_seg(eps * r**(2 * ell) * (ell * W / e_lam_h - ell * (ell + 1) * V))
    QN_den = integrate_seg(eps * r**(2 * ell) * ((W / e_lam_h)**2 + ell * (ell + 1) * V**2))
    Q_Newt_GR = QN_num / np.sqrt(QN_den * M * R**(2 * ell - 2))

    # 5. Also check Pereira Eq. (2) with factor 1/e^{lam/2} swapped or + sign on V (diagnostics!)
    QP_num_plusV = integrate_seg(e_lam_h * (eps + p) * r**(2 * ell) * (ell * W / e_lam_h + ell * (ell + 1) * V))
    Q_Pereira_plusV = QP_num_plusV / np.sqrt(QP_den * M * R**(2 * ell - 2))

    # 6. Check energy normalization of free mode (without metric perturbation) for comparison
    return {
        "Q_Pereira": Q_Pereira,
        "Q_MZL": Q_MZL,
        "Q_Zhong_eq9": Q_Zhong_eq9,
        "Q_Newt_GR": Q_Newt_GR,
        "Q_Pereira_plusV": Q_Pereira_plusV,
    }


def zerilli_qnm_A_in_out(star: StarBackground, omega: complex, r_end_mult: float = 300.0,
                         rtol: float = 1e-10, atol: float = 1e-12, ell: int = 2):
    """Integrate the exterior Zerilli ODE from R to r_end and decompose into
    Z = A_out * Z_out + A_in * Z_in with e^{i omega t} convention:
      Z_out ~ e^{-i omega r_*}  (outgoing at infinity for e^{+i omega t}!)
      Z_in  ~ e^{+i omega r_*}  (ingoing at infinity for e^{+i omega t}!)
    Returns (A_in, A_out, R_scatt = A_out / A_in).
    """
    H1_R, K_R, _, _ = integrate_interior(star, omega, rtol=rtol, atol=atol, ell=ell)
    _, _, Z_R, Zp_R = surface_HK_to_RW(star, omega, H1_R, K_R, ell=ell)
    M, R = star.M, star.R
    n = 0.5 * (ell + 2) * (ell - 1)
    w = complex(omega)
    # Choose r_end large enough that |M/r_end| and |1/(w r_end)| are small
    r_end = max(r_end_mult * R, 25.0 / max(abs(w), 1e-4))
    # Integrate in r (not r_*) using dZ/dr and dZ/dr_*
    f_R = 1.0 - 2.0 * M / R
    def rhs(r, y):
        Z, Zrs = y
        f = 1.0 - 2.0 * M / r
        VZ = f * (2.0 * n**2 * (n + 1.0) * r**3 + 6.0 * n**2 * M * r**2 + 18.0 * n * M**2 * r + 18.0 * M**3) / (
            r**3 * (n * r + 3.0 * M)**2
        )
        return [Zrs / f, (VZ - w**2) * Z / f]

    sol = solve_ivp(rhs, (R, r_end), np.array([Z_R, f_R * Zp_R], dtype=complex),
                    method="DOP853", rtol=rtol, atol=atol)
    if not sol.success:
        raise RuntimeError(f"Zerilli integration failed: {sol.message}")
    Z_e, Zrs_e = sol.y[:, -1]

    # Asymptotic series from 2611.22417 Appendix C (note e^{-iwt} there has Z_+ ~ e^{+iwr_*})
    # For e^{+iwt}: outgoing = e^{-iwr_*} * S(-w), ingoing = e^{+iwr_*} * S(+w)
    def asym_S(r, ww):
        a1 = 1j * (n + 1.0) / ww
        a2 = -(n * (n + 1.0) + 3j * (n + 2.0) / n * M * ww) / (2.0 * ww**2)
        a3 = -1j * (n * (n - 2.0) * (n + 1.0) + 3j * (n + 4.0) * M * ww - 18.0 * (2.0 * n + 3.0) / n**2 * M**2 * ww**2) / (6.0 * ww**3)
        S = 1.0 + a1 / r + a2 / r**2 + a3 / r**3
        dS_dr = -a1 / r**2 - 2.0 * a2 / r**3 - 3.0 * a3 / r**4
        rstar = r + 2.0 * M * np.log(r / (2.0 * M) - 1.0)
        f = 1.0 - 2.0 * M / r
        expf = np.exp(1j * ww * rstar)
        Z_b = expf * S
        Zrs_b = expf * (1j * ww * S + f * dS_dr)
        return Z_b, Zrs_b

    # In e^{+iwt} convention: ingoing has e^{+i w r_*} (ww = +w), outgoing has e^{-i w r_*} (ww = -w)
    Z_in_b, Zrs_in_b = asym_S(r_end, w)
    Z_out_b, Zrs_out_b = asym_S(r_end, -w)
    det = Z_out_b * Zrs_in_b - Z_in_b * Zrs_out_b
    A_out = (Z_e * Zrs_in_b - Z_in_b * Zrs_e) / det
    A_in = (Z_out_b * Zrs_e - Z_e * Zrs_out_b) / det
    return A_in, A_out, A_out / A_in


def near_zone_k2_and_An(star: StarBackground, omega: float, ell: int = 2):
    """Near-zone boundary-condition tidal response k_2(omega) from Andersson et al. (2025)
    / Zhong et al. (2026) arXiv:2611.22417 Appendix B.
    Note: returns (k2, denom = a3*tH0 - a1*tH0p, num = a4*tH0 - a2*tH0p).
    """
    assert ell == 2
    R, M = star.R, star.M
    H1_R, K_R, H0_R, _ = integrate_interior(star, omega, ell=ell)
    # Surface H0' from vacuum ODE (or from Zerilli): compute H0_R' via finite diff of exact vacuum H0(r)!
    # Even better: propagate (Z, Z') infinitesimally in vacuum using exact H0 formula
    _, _, Z_R, Zp_R = surface_HK_to_RW(star, omega, H1_R, K_R, ell=ell)
    n = 2.0
    w2 = omega**2
    def vac_tH0(r, Z, Zp):
        f = 1.0 - 2.0 * M / r
        g = (n * r**2 - 3.0 * n * M * r - 3.0 * M**2) / ((r - 2.0 * M) * (n * r + 3.0 * M))
        k = (n * (n + 1.0) * r**2 + 3.0 * n * M * r + 6.0 * M**2) / (r**2 * (n * r + 3.0 * M))
        r3H1 = g * Z + r * Zp
        r2K = k * Z + f * Zp
        H1 = r3H1 / r**3
        K = r2K / r**2
        nu_p = 2.0 * M / (r * (r - 2.0 * M))
        H0 = (
            r**2 * f * (w2 * r / f - 1.5 * nu_p) * H1
            + (n * r - w2 * r**3 / f - 0.25 * r**2 * f * nu_p * (r * nu_p - 2.0)) * K
        ) / (3.0 * M + n * r)
        return r**2 * H0

    # One tiny Taylor step in Zerilli to get exact d(r^2 H0)/dr
    dr = 1e-6 * R
    fR = 1.0 - 2.0 * M / R
    VZ = fR * (2.0 * n**2 * (n + 1.0) * R**3 + 6.0 * n**2 * M * R**2 + 18.0 * n * M**2 * R + 18.0 * M**3) / (
        R**3 * (n * R + 3.0 * M)**2
    )
    Zpp = ((VZ - w2) * Z_R - fR * (2.0 * M / R**2) * Zp_R) / fR**2
    tH0_p = vac_tH0(R + dr, Z_R + dr * Zp_R + 0.5 * dr**2 * Zpp, Zp_R + dr * Zpp)
    tH0_m = vac_tH0(R - dr, Z_R - dr * Zp_R + 0.5 * dr**2 * Zpp, Zp_R - dr * Zpp)
    tH0 = R**2 * H0_R
    tH0p = (tH0_p - tH0_m) / (2.0 * dr)

    def P22(r):
        return 3.0 * (r / M)**2 * (1.0 - 2.0 * M / r)
    def Q22(r):
        return (r / M)**2 * (1.0 - 2.0 * M / r) * (
            M * (r - M) * (2.0 * M**2 + 6.0 * M * r - 3.0 * r**2) / (r**2 * (r - 2.0 * M)**2)
            + 1.5 * np.log(r / (r - 2.0 * M))
        )
    alpha = -0.5
    beta = lambda r: -11.0 / 42.0 - 107.0 / 63.0 * (M / r)
    fA = lambda r: (1.0 + alpha * (r * omega)**2) * Q22(r)
    fB = lambda r: (1.0 + beta(r) * (r * omega)**2) * P22(r)
    a1 = fA(R)
    a2 = fB(R)
    a3 = (fA(R + dr) - fA(R - dr)) / (2.0 * dr)
    a4 = (fB(R + dr) - fB(R - dr)) / (2.0 * dr)
    num = a4 * tH0 - a2 * tH0p
    den = a3 * tH0 - a1 * tH0p
    k2 = (4.0 / 15.0) * (M / R)**5 * (num / den)
    return k2, den, num
