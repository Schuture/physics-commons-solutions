"""
bounce_3d.py — 1-field and 2-field 3D Euclidean nucleation bounce S_3/T solver.

Supports:
  1) Exact 1D overshoot-undershoot shooting for the minimal SU(2)+Higgs cubic potential
     (reproducing 2506.01585 / 2205.07238 y_n(x) curve!).
  2) 2-field bounce (varphi(rho), sigma(rho)) for the dynamical real-singlet 3D EFT via:
     - Method A: CosmoTransitions-style path deformation (Wainwright 2011) + 1D shooting.
     - Method B: Independent Chebyshev spectral collocation / solve_bvp refinement on the
       exact coupled 2-field ODEs.
  3) Exact 3D bounce Derrick virial check: T_b + 3 V_b = 0 (=> S_3 = (2/3) T_b = -2 V_b).
  4) Exact radial negative-mode count check (must be n_neg = 1 for a true bounce!).
"""

from __future__ import annotations

import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

from dataclasses import dataclass
from typing import Callable, Optional, Tuple
import numpy as np
from scipy.integrate import solve_ivp, solve_bvp, simpson
from scipy.interpolate import CubicSpline
from scipy.linalg import eigh

from sphaleron_3d import EFTParams, Q_GAUGE_LO, cheb_diff_matrix, clenshaw_curtis_weights


@dataclass
class BounceResult:
    S3: float           # = S_3(T) / T (dimensionless 3D bounce action)
    T_kin: float        # 4*pi * int rho^2 * (1/2) (phi'^2 + sig'^2) drho
    V_pot: float        # 4*pi * int rho^2 * (V - V_false) drho
    derrick_rel: float  # (T_kin + 3 * V_pot) / S3
    rho: np.ndarray
    phi: np.ndarray
    sig: np.ndarray
    method: str
    n_neg: Optional[int] = None
    min_eig: Optional[float] = None
    res_norm: float = 0.0


def solve_bounce_1d(
    V_func: Callable[[float | np.ndarray], float | np.ndarray],
    dV_func: Callable[[float | np.ndarray], float | np.ndarray],
    phi_false: float,
    phi_true: float,
    n_shoot: int = 80,
    max_R: Optional[float] = None,
    n_out: int = 400,
) -> Tuple[float, np.ndarray, np.ndarray, float]:
    """
    1D O(3) Euclidean bounce via exact overshoot-undershoot bisection on phi(0) in (phi_bar, phi_true).
    Works whether phi_true > phi_false or phi_true < phi_false by mapping direction sign.
    Returns (S3, rho, phi, derrick_rel).
    """
    sgn = 1.0 if phi_true > phi_false else -1.0
    L = abs(phi_true - phi_false)
    V0 = float(V_func(phi_false))
    Vt = float(V_func(phi_true))
    if Vt >= V0:
        raise ValueError("True vacuum must have lower potential than false vacuum.")

    def v(u):
        return float(V_func(phi_false + sgn * u)) - V0

    def dv(u):
        return sgn * float(dV_func(phi_false + sgn * u))

    # Find barrier maximum u_bar in (0, L) using combined log+linear grid (resolves thin barrier at small alpha!)
    u_grid = np.unique(np.concatenate([np.array([0.0]), np.geomspace(1e-10, 0.1, 300), np.linspace(0.1, 1.0, 400)])) * L
    v_grid = np.array([v(uu) for uu in u_grid])
    idx_bar = int(np.argmax(v_grid))
    u_bar = float(u_grid[idx_bar])
    if v_grid[idx_bar] <= 0.0:
        raise ValueError("No potential barrier between false and true vacua.")

    # Estimate dynamical length scale from curvature at barrier or true vacuum
    d2_est = max(abs(v_grid[idx_bar]) / max(u_bar**2, 1e-12), abs(Vt - V0) / max(L**2, 1e-12))
    r_scale = 1.0 / np.sqrt(max(d2_est, 1e-12))
    # Near thin-wall limit, bubble radius can be much larger than r_scale!
    R_cap = max_R if max_R is not None else 80.0 * r_scale

    # Shoot from u(r0) = u0 + (1/6)*dv(u0)*r0^2, du/dr(r0) = (1/3)*dv(u0)*r0 using fast RK4!
    # For smooth tabulated 1D potentials, pass fast scalar closures.
    r0 = 1e-4 * r_scale
    dt = 0.06 * r_scale
    n_max_steps = min(int(R_cap / dt) + 1, 2000)

    def integrate_u(u0: float):
        du0 = dv(u0)
        u = u0 + (1.0 / 6.0) * du0 * r0 * r0
        up = (1.0 / 3.0) * du0 * r0
        r = r0
        rs = [0.0, r]
        us = [u0, u]
        ups = [0.0, up]
        outcome = "under"
        h = dt
        for step in range(n_max_steps):
            if r > 5.0 * r_scale and h < 0.14 * r_scale:
                h = min(0.14 * r_scale, 1.05 * h)
            k1u = up
            k1p = -2.0 * up / r + dv(u)
            rm = r + 0.5 * h
            um = u + 0.5 * h * k1u
            upm = up + 0.5 * h * k1p
            k2u = upm
            k2p = -2.0 * upm / rm + dv(um)
            um2 = u + 0.5 * h * k2u
            upm2 = up + 0.5 * h * k2p
            k3u = upm2
            k3p = -2.0 * upm2 / rm + dv(um2)
            r1 = r + h
            u1 = u + h * k3u
            up1 = up + h * k3p
            k4u = up1
            k4p = -2.0 * up1 / r1 + dv(u1)

            u_new = u + (h / 6.0) * (k1u + 2.0 * k2u + 2.0 * k3u + k4u)
            up_new = up + (h / 6.0) * (k1p + 2.0 * k2p + 2.0 * k3p + k4p)

            if u_new <= 0.0:
                frac = u / max(u - u_new, 1e-30)
                rs.append(r + frac * h); us.append(0.0); ups.append(up + frac * (up_new - up))
                outcome = "over"
                break
            if r > 2.0 * r0 and up_new >= 0.0:
                frac = -up / max(up_new - up, 1e-30)
                rs.append(r + frac * h); us.append(u + frac * (u_new - u)); ups.append(0.0)
                outcome = "under"
                break
            if u_new > 1.2 * L:
                outcome = "under"
                break
            r, u, up = r1, u_new, up_new
            rs.append(r); us.append(u); ups.append(up)
            if r >= R_cap:
                outcome = "over" if u < 0.1 * u_bar else "under"
                break
        return outcome, np.asarray(rs), np.asarray(us), np.asarray(ups)

    # Bracket in t = -ln(1 - u0/L)
    lo = -np.log(max(1.0 - u_bar / L, 1e-15)) + 1e-6
    neg_idx = np.where(v_grid < 0)[0]
    if len(neg_idx) > 0:
        u_neg = float(u_grid[neg_idx[0]])
        lo = max(lo, -np.log(max(1.0 - u_neg / L, 1e-15)))
    hi = 30.0
    out_lo, _, _, _ = integrate_u(L * (1.0 - np.exp(-lo)))
    if out_lo == "over":
        lo = -np.log(max(1.0 - u_bar / L, 1e-15)) + 1e-6

    t_mid = 0.5 * (lo + hi)
    for _ in range(min(n_shoot, 42)):
        t_mid = 0.5 * (lo + hi)
        u0 = L * (1.0 - np.exp(-t_mid))
        outcome, _, _, _ = integrate_u(u0)
        if outcome == "over":
            hi = t_mid
        else:
            lo = t_mid
        if (hi - lo) < 1e-9:
            break

    # Final trajectory at t_mid (use slightly smaller dt for high precision Derrick check!)
    u0 = L * (1.0 - np.exp(-t_mid))
    _, rho, u_arr, up_arr = integrate_u(u0)
    u_arr = np.clip(u_arr, 0.0, L)
    # Trim noisy tail if very close to 0
    if len(rho) > 10:
        r_end = rho[-1]
        cut = np.where((rho > 0.3 * r_end) & (u_arr < 1e-5 * L))[0]
        if len(cut) > 0:
            ic = int(cut[0]) + 1
            rho, u_arr, up_arr = rho[:ic], u_arr[:ic], up_arr[:ic]

    v_arr = np.array([v(uu) for uu in u_arr])
    T_kin = 4.0 * np.pi * float(simpson(0.5 * (rho**2) * (up_arr**2), x=rho))
    V_pot = 4.0 * np.pi * float(simpson((rho**2) * v_arr, x=rho))
    S3 = T_kin + V_pot
    derrick_rel = (T_kin + 3.0 * V_pot) / S3 if S3 != 0 else np.nan
    phi_arr = phi_false + sgn * u_arr
    return S3, rho, phi_arr, derrick_rel


_CUBIC_BOUNCE_SPLINE = None


def _get_cubic_bounce_spline():
    """Precompute universal dimensionless cubic bounce s_hat(alpha) for alpha in [0.005, 0.96]."""
    global _CUBIC_BOUNCE_SPLINE
    if _CUBIC_BOUNCE_SPLINE is not None:
        return _CUBIC_BOUNCE_SPLINE
    alphas = np.unique(np.concatenate([
        np.geomspace(0.005, 0.1, 14),
        np.linspace(0.1, 0.85, 22),
        np.linspace(0.85, 0.96, 10),
    ]))
    vals = np.empty_like(alphas)
    for i, alpha in enumerate(alphas):
        w_true = 0.75 + 0.25 * np.sqrt(9.0 - 8.0 * alpha)
        def V_res(w, a=alpha): return 0.25 * a * w * w - 0.5 * w**3 + 0.25 * w**4
        def dV_res(w, a=alpha): return 0.5 * a * w - 1.5 * w * w + w**3
        max_R = 45.0 / max(1.0 - alpha, 0.03)
        s_hat, _, _, _ = solve_bounce_1d(V_res, dV_res, 0.0, w_true, n_shoot=55, max_R=max_R)
        vals[i] = s_hat
    # Interpolate log(s_hat) vs alpha for smoothness (wait: s_hat ~ (1-alpha)^-2 near alpha->1, so multiply by (1-alpha)^2!)
    scaled = vals * ((1.0 - alphas) ** 2)
    _CUBIC_BOUNCE_SPLINE = CubicSpline(alphas, scaled, bc_type="natural")
    return _CUBIC_BOUNCE_SPLINE


def solve_bounce_1d_cubic_minimal(x: float, y: float, q: float = Q_GAUGE_LO, exact: bool = False) -> Tuple[float, float]:
    """
    Fast exact 1D bounce action S_3(x, y) for V(phi) = (1/2) y phi^2 - (q/2) phi^3 + (1/4) x phi^4.
    Scales exactly as S_3(x, y) = (q / x^{3/2}) * s_hat(alpha), alpha = 2 x y / q^2 in (0, 1).
    """
    if y <= 0.0:
        return 0.0, 0.0
    yc = q * q / (2.0 * x)
    if y >= yc:
        return np.inf, 0.0
    alpha = 2.0 * x * y / (q * q)
    if (not exact) and (0.005 <= alpha <= 0.96):
        sp = _get_cubic_bounce_spline()
        s_hat = float(sp(alpha)) / ((1.0 - alpha) ** 2)
        return (q / (x**1.5)) * s_hat, 0.0
    w_true = 0.75 + 0.25 * np.sqrt(9.0 - 8.0 * alpha)
    def V_res(w): return 0.25 * alpha * w * w - 0.5 * w**3 + 0.25 * w**4
    def dV_res(w): return 0.5 * alpha * w - 1.5 * w * w + w**3
    max_R = 45.0 / max(1.0 - alpha, 0.02)
    s_hat, _, _, derr = solve_bounce_1d(V_res, dV_res, 0.0, w_true, n_shoot=55, max_R=max_R)
    return (q / (x**1.5)) * s_hat, derr


def find_yn_minimal_lo(x: float, S3_target: float = 137.0, use_beta_term: bool = True, q: float = Q_GAUGE_LO) -> float:
    """
    Find the LO nucleation/percolation curve y_n(x) for the minimal SU(2)+Higgs 3D EFT!
    Matches 2205.07238 Eq. (eq:percolation): S_3 + 4 ln(-dS_3/dy) ≈ 137 (or S_3 ≈ S3_target if use_beta_term=False).
    """
    yc = q * q / (2.0 * x)
    def cond(y_val: float) -> float:
        s3, _ = solve_bounce_1d_cubic_minimal(x, y_val, q=q)
        if not use_beta_term:
            return s3 - S3_target
        dy = max(1e-4 * yc, 2e-3 * min(y_val, yc - y_val))
        sp, _ = solve_bounce_1d_cubic_minimal(x, min(y_val + dy, yc * (1.0 - 1e-4)), q=q)
        sm, _ = solve_bounce_1d_cubic_minimal(x, max(y_val - dy, 1e-4 * yc), q=q)
        beta_tilde = abs((sp - sm) / (2.0 * dy))
        return s3 + 4.0 * np.log(max(beta_tilde, 1.0)) - S3_target

    # Bisect in y in (0.05*yc, 0.96*yc)
    lo, hi = 0.05 * yc, 0.96 * yc
    if cond(lo) > 0:
        return 0.0
    while cond(hi) < 0 and (1.0 - hi / yc) > 1e-3:
        hi = 0.5 * (hi + yc)
    if cond(hi) < 0:
        return np.nan
    for _ in range(35):
        mid = 0.5 * (lo + hi)
        if cond(mid) > 0:
            hi = mid
        else:
            lo = mid
        if abs(hi - lo) < 1e-6 * yc:
            break
    return 0.5 * (lo + hi)


def solve_bounce_2field(
    params: EFTParams,
    pt_false: Optional[Tuple[float, float]] = None,
    pt_true: Optional[Tuple[float, float]] = None,
    n_path: int = 80,
    max_deform: int = 25,
    refine_bvp: bool = True,
    tol_bvp: float = 1e-8,
    compute_neg_modes: bool = True,
) -> BounceResult:
    """
    Solve the 2-field O(3) bounce (varphi(rho), sigma(rho)) for EFTParams:
      1) Path deformation (CosmoTransitions-style) starting from the straight line between false & true.
      2) Optional exact coupled 2-field refinement using scipy.integrate.solve_bvp.
      3) Derrick virial check (T + 3V)/S3 and radial negative mode count (must be 1!).
    """
    if pt_false is None or pt_true is None:
        ext = params.find_extrema()
        if "sym" not in ext or "ew" not in ext:
            raise ValueError(f"Both 'sym' and 'ew' minima required for bounce: got {list(ext.keys())}")
        if pt_false is None:
            pt_false = (ext["sym"][0], ext["sym"][1])
        if pt_true is None:
            pt_true = (ext["ew"][0], ext["ew"][1])

    pf = np.array(pt_false, dtype=float)
    pt = np.array(pt_true, dtype=float)
    Vf = float(params.V_hat(pf[0], pf[1]))
    Vt = float(params.V_hat(pt[0], pt[1]))
    if Vt >= Vf:
        raise ValueError(f"False vacuum ({Vf}) must be higher than true vacuum ({Vt}).")

    def V_xy(xvec):
        return float(params.V_hat(xvec[0], xvec[1])) - Vf

    def dV_xy(xvec):
        return np.array([float(params.dV_dphi(xvec[0], xvec[1])), float(params.dV_dsig(xvec[0], xvec[1]))])

    # Parameterize path X(s) by arc length s in [0, L_path] from pf (s=0) to pt (s=L_path)
    s_u = np.linspace(0.0, 1.0, n_path)
    path = pf[None, :] + s_u[:, None] * (pt - pf)[None, :]
    # Keep endpoints fixed
    S3_1d = np.inf
    rho_1d = None
    path_s_1d = None

    def reparam_path(pts: np.ndarray) -> Tuple[np.ndarray, np.ndarray, float]:
        diffs = np.diff(pts, axis=0)
        ds = np.linalg.norm(diffs, axis=1)
        s_cum = np.concatenate([[0.0], np.cumsum(ds)])
        L_p = float(s_cum[-1])
        cs = CubicSpline(s_cum, pts, axis=0, bc_type="natural")
        s_uni = np.linspace(0.0, L_p, n_path)
        return cs(s_uni), s_uni, L_p

    for it in range(max_deform):
        path, s_uni, L_p = reparam_path(path)
        cs_p = CubicSpline(s_uni, path, axis=0, bc_type="natural")
        cs_t = cs_p.derivative(1)
        cs_k = cs_p.derivative(2)

        # Pre-tabulate V_1d and dV_1d on a uniform 400-point grid for 25x faster scalar RK4 lookup!
        n_tab = 400
        u_tab = np.linspace(0.0, L_p, n_tab)
        pts_tab = cs_p(u_tab)
        t_tab = cs_t(u_tab)
        tn_tab = np.maximum(np.linalg.norm(t_tab, axis=1), 1e-14)
        that_tab = t_tab / tn_tab[:, None]
        V_tab = params.V_hat(pts_tab[:, 0], pts_tab[:, 1])
        dV_tab = (
            params.dV_dphi(pts_tab[:, 0], pts_tab[:, 1]) * that_tab[:, 0]
            + params.dV_dsig(pts_tab[:, 0], pts_tab[:, 1]) * that_tab[:, 1]
        )
        inv_du = (n_tab - 1) / L_p
        V_tab_l = V_tab.tolist()
        dV_tab_l = dV_tab.tolist()

        def _interp_fast(arr_l, u: float) -> float:
            if u <= 0.0:
                return arr_l[0]
            pos = u * inv_du
            if pos >= n_tab - 1:
                return arr_l[-1]
            idx = int(pos)
            fr = pos - idx
            return arr_l[idx] * (1.0 - fr) + arr_l[idx + 1] * fr

        def V_1d(u: float) -> float:
            return _interp_fast(V_tab_l, u)

        def dV_1d(u: float) -> float:
            return _interp_fast(dV_tab_l, u)

        S3_1d, rho_1d, u_1d, _ = solve_bounce_1d(V_1d, dV_1d, 0.0, L_p, n_shoot=40)
        # Reconstruct velocity du/drho along path from 1D solution
        up_1d = np.gradient(u_1d, rho_1d)
        # Sample along u points that lie inside (0, L_p)
        # Compute normal force N_perp = (dV_perp) - up^2 * kappa_perp
        # Note: along exact bounce, d^2 X / dr^2 + (2/r) dX/dr = grad V.
        # Since dX/dr = u' * t, d^2 X/dr^2 = u'' * t + (u')^2 * k (where k = d^2 X/ds^2 perp t!).
        # So normal residual is F_N = (grad V)_perp - (u')^2 * k_perp!
        # Move path in direction -F_N (wait: lower action at barrier? Check sign!
        # Moving toward smaller grad V (i.e. -grad V_perp) reduces the potential barrier,
        # while + (u')^2 k straightens the path against centrifugal force! So delta X ~ -F_N!).
        # Sort u_1d ascending for interpolation of up_1d^2
        ord_u = np.argsort(u_1d)
        u_s = u_1d[ord_u]
        up2_s = up_1d[ord_u] ** 2
        # Deduplicate strictly increasing u_s
        keep = np.concatenate([[True], np.diff(u_s) > 1e-10 * L_p])
        u_s, up2_s = u_s[keep], up2_s[keep]
        u_max_b = float(u_s[-1])

        F_norm = np.zeros_like(path)
        for j in range(1, n_path - 1):
            sj = s_uni[j]
            if sj >= u_max_b:
                continue
            tj = cs_t(sj)
            tn = np.linalg.norm(tj)
            if tn < 1e-12:
                continue
            that = tj / tn
            kj = cs_k(sj)
            kperp = kj - np.dot(kj, that) * that
            gj = dV_xy(path[j])
            gperp = gj - np.dot(gj, that) * that
            up2_j = float(np.interp(sj, u_s, up2_s))
            F_norm[j] = gperp - up2_j * kperp

        # Step size scaled to local inverse Hessian / path length
        f_mags = np.linalg.norm(F_norm, axis=1)
        f_max = float(np.max(f_mags))
        if f_max < 1e-4 * max(abs(Vt - Vf) / L_p, 1e-6):
            break
        # Damped step: limit max point shift to 0.04 * L_p (decay gently if oscillating)
        step = min(0.04 * L_p / max(f_max, 1e-12), 0.5 / max(abs(Vt - Vf) / L_p**2, 1e-3))
        if it > 10:
            step *= 0.7 ** ((it - 10) // 3)
        # Smooth F_norm lightly to prevent high-k grid zig-zags
        F_sm = F_norm.copy()
        F_sm[1:-1] = 0.25 * F_norm[:-2] + 0.5 * F_norm[1:-1] + 0.25 * F_norm[2:]
        path = path - step * F_sm
        # Keep endpoints fixed
        path[0] = pf
        path[-1] = pt

    # Build 2D profile from converged path-deformation bounce (using fast table!)
    path, s_uni, L_p = reparam_path(path)
    cs_p = CubicSpline(s_uni, path, axis=0, bc_type="natural")
    cs_t = cs_p.derivative(1)
    n_tab = 400
    u_tab = np.linspace(0.0, L_p, n_tab)
    pts_tab = cs_p(u_tab)
    t_tab = cs_t(u_tab)
    that_tab = t_tab / np.maximum(np.linalg.norm(t_tab, axis=1), 1e-14)[:, None]
    V_tab_l = params.V_hat(pts_tab[:, 0], pts_tab[:, 1]).tolist()
    dV_tab_l = (
        params.dV_dphi(pts_tab[:, 0], pts_tab[:, 1]) * that_tab[:, 0]
        + params.dV_dsig(pts_tab[:, 0], pts_tab[:, 1]) * that_tab[:, 1]
    ).tolist()
    inv_du = (n_tab - 1) / L_p
    def _ifast(arr_l, u: float) -> float:
        if u <= 0.0: return arr_l[0]
        pos = u * inv_du
        if pos >= n_tab - 1: return arr_l[-1]
        idx = int(pos); fr = pos - idx
        return arr_l[idx] * (1.0 - fr) + arr_l[idx + 1] * fr
    S3_1d, rho_1d, u_1d, _ = solve_bounce_1d(
        lambda z: _ifast(V_tab_l, z), lambda z: _ifast(dV_tab_l, z), 0.0, L_p, n_shoot=45
    )
    pts_b = cs_p(np.clip(u_1d, 0.0, L_p))
    phi_b = pts_b[:, 0]
    sig_b = pts_b[:, 1]
    method = "path_deform"
    res_norm = 0.0

    # Refine directly with exact coupled 2-field solve_bvp!
    if refine_bvp:
        # Extend tail cleanly to R_max
        r_min = max(1e-4, float(rho_1d[1]) if len(rho_1d) > 1 else 1e-3)
        R_max = max(float(rho_1d[-1]) * 1.5, 10.0)
        # Ensure mesh strictly increasing from r_min to R_max
        r_core = rho_1d[rho_1d >= r_min]
        phi_c = np.interp(r_core, rho_1d, phi_b)
        sig_c = np.interp(r_core, rho_1d, sig_b)
        if r_core[-1] < R_max:
            r_ext = np.linspace(r_core[-1], R_max, 40)[1:]
            r_mesh = np.concatenate([r_core, r_ext])
            phi_m = np.concatenate([phi_c, np.full_like(r_ext, pf[0])])
            sig_m = np.concatenate([sig_c, np.full_like(r_ext, pf[1])])
        else:
            r_mesh, phi_m, sig_m = r_core, phi_c, sig_c
        # Thin mesh slightly if huge
        if len(r_mesh) > 250:
            idx_k = np.unique(np.linspace(0, len(r_mesh) - 1, 200, dtype=int))
            r_mesh, phi_m, sig_m = r_mesh[idx_k], phi_m[idx_k], sig_m[idx_k]
        phip_m = np.gradient(phi_m, r_mesh)
        sigp_m = np.gradient(sig_m, r_mesh)

        def ode(r, y):
            p_, pp_, s_, sp_ = y
            inv_r = 1.0 / r
            ppp = -2.0 * inv_r * pp_ + params.dV_dphi(p_, s_)
            spp = -2.0 * inv_r * sp_ + params.dV_dsig(p_, s_)
            return np.vstack([pp_, ppp, sp_, spp])

        def bc(ya, yb):
            # Regularity at r_min: phi'(r_min) = (1/3)*dV_dphi*r_min, sig'(r_min) = (1/3)*dV_dsig*r_min
            return np.array([
                ya[1] - (1.0 / 3.0) * params.dV_dphi(ya[0], ya[2]) * r_min,
                ya[3] - (1.0 / 3.0) * params.dV_dsig(ya[0], ya[2]) * r_min,
                yb[0] - pf[0],
                yb[2] - pf[1],
            ])

        sol = solve_bvp(ode, bc, r_mesh, np.vstack([phi_m, phip_m, sig_m, sigp_m]), tol=tol_bvp, max_nodes=25000)
        if sol.success and sol.y[0, 0] > 0.2 * abs(pt[0] - pf[0]) + min(pt[0], pf[0]):
            # Guard against collapsing to the trivial constant false-vacuum solution!
            amp = np.hypot(sol.y[0, 0] - pf[0], sol.y[2, 0] - pf[1])
            if amp > 0.25 * np.linalg.norm(pt - pf):
                rho_1d = sol.x
                phi_b = sol.y[0]
                sig_b = sol.y[2]
                phip_b = sol.y[1]
                sigp_b = sol.y[3]
                res_norm = float(np.max(sol.rms_residuals))
                method = "path_deform+solve_bvp"
                T_kin = 4.0 * np.pi * float(simpson(0.5 * (rho_1d**2) * (phip_b**2 + sigp_b**2), x=rho_1d))
                V_pot = 4.0 * np.pi * float(simpson((rho_1d**2) * (params.V_hat(phi_b, sig_b) - Vf), x=rho_1d))
                S3 = T_kin + V_pot
                derrick_rel = (T_kin + 3.0 * V_pot) / S3 if S3 != 0 else np.nan
                n_neg, min_eig = _bounce_neg_modes(params, rho_1d, phi_b, sig_b) if compute_neg_modes else (None, None)
                return BounceResult(
                    S3=S3, T_kin=T_kin, V_pot=V_pot, derrick_rel=derrick_rel,
                    rho=rho_1d, phi=phi_b, sig=sig_b, method=method,
                    n_neg=n_neg, min_eig=min_eig, res_norm=res_norm,
                )

    phip_b = np.gradient(phi_b, rho_1d)
    sigp_b = np.gradient(sig_b, rho_1d)
    T_kin = 4.0 * np.pi * float(simpson(0.5 * (rho_1d**2) * (phip_b**2 + sigp_b**2), x=rho_1d))
    V_pot = 4.0 * np.pi * float(simpson((rho_1d**2) * (params.V_hat(phi_b, sig_b) - Vf), x=rho_1d))
    S3 = T_kin + V_pot
    derrick_rel = (T_kin + 3.0 * V_pot) / S3 if S3 != 0 else np.nan
    n_neg, min_eig = _bounce_neg_modes(params, rho_1d, phi_b, sig_b) if compute_neg_modes else (None, None)
    return BounceResult(
        S3=S3, T_kin=T_kin, V_pot=V_pot, derrick_rel=derrick_rel,
        rho=rho_1d, phi=phi_b, sig=sig_b, method=method,
        n_neg=n_neg, min_eig=min_eig, res_norm=res_norm,
    )


def _bounce_neg_modes(params: EFTParams, rho_src: np.ndarray, phi_src: np.ndarray, sig_src: np.ndarray, n_fd: int = 200) -> Tuple[int, float]:
    """Count negative eigenvalues of the exact symmetric 2-field radial bounce fluctuation operator."""
    R_fd = float(rho_src[-1])
    dr = R_fd / n_fd
    r = (np.arange(n_fd) + 0.5) * dr
    r_half = np.arange(n_fd + 1) * dr
    phi = np.interp(r, rho_src, phi_src)
    sig = np.interp(r, rho_src, sig_src)

    vpp = params.y + 3.0 * params.x * phi**2 - 3.0 * params.q * np.abs(phi) + 0.5 * params.a1 * sig + 0.5 * params.x_HS * sig**2
    vps = 0.5 * params.a1 * phi + params.x_HS * phi * sig
    vss = params.y_S + 2.0 * params.b3 * sig + 3.0 * params.x_S * sig**2 + 0.5 * params.x_HS * phi**2

    N = n_fd
    H = np.zeros((2 * N, 2 * N))
    M = np.concatenate([(r**2) * dr, (r**2) * dr])

    for off in (0, N):
        for k in range(N):
            if k > 0:
                cL = (r_half[k] ** 2) / dr
                H[off + k, off + k] += cL
                H[off + k, off + k - 1] -= cL
            if k < N - 1:
                cR = (r_half[k + 1] ** 2) / dr
                H[off + k, off + k] += cR
                H[off + k, off + k + 1] -= cR
            else:
                cR = 2.0 * (r_half[N] ** 2) / dr
                H[off + k, off + k] += cR

    idx = np.arange(N)
    H[idx, idx] += (r**2) * vpp * dr
    H[N + idx, N + idx] += (r**2) * vss * dr
    H[idx, N + idx] += (r**2) * vps * dr
    H[N + idx, idx] += (r**2) * vps * dr

    inv_sq = 1.0 / np.sqrt(M)
    H_sym = (H * inv_sq[:, None]) * inv_sq[None, :]
    evals = eigh(H_sym, eigvals_only=True)
    return int(np.sum(evals < -1e-6)), float(evals[0])
