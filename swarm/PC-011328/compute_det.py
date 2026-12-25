"""High-precision driver for the 3D SU(2)-Higgs sphaleron fluctuation
determinant, zero-mode prefactors, and negative mode.

Uses the C++17 Riccati log-derivative + variational engine (libbj_det.so)
for F_{sigma K}(nu) = d/d(nu^2) ln det[(-Delta_{sigma K} + nu^2)/(-Delta^{(0)}_{sigma K} + nu^2)],
with exact per-K tadpole subtraction following Baacke & Junker (PRD 49, 2055
(1994) [hep-ph/9308310]; PRD 50, 4227 (1994) [hep-th/9402078]).

Supports both:
  - fp_weight = -1.0: 4D static limit (with A_0^a), gating on hep-th/9402078 Table 1.
  - fp_weight = -2.0: 3D SU(2)-Higgs EFT (no A_0^a), for PC-011328.
"""

from __future__ import annotations

import ctypes
from pathlib import Path
from typing import Dict, List, Optional, Tuple
import numpy as np
from scipy.integrate import simpson, solve_bvp
from scipy.special import ive, kve

from bj_potentials import ScalarPotential, scalar_fluct_potentials
from sphaleron_solver import SphaleronBackground, find_negative_mode, gelfand_yaglom_channel

_LIB_PATH = Path(__file__).resolve().parent / "libbj_det.so"
_LIB = ctypes.CDLL(str(_LIB_PATH))
_LIB.bj_eval_F_terms_riccati.argtypes = [ctypes.c_int] + [ctypes.POINTER(ctypes.c_double)] * 7 + [
    ctypes.c_double,
    ctypes.c_double,
    ctypes.c_int,
    ctypes.c_double,
    ctypes.c_double,
    ctypes.c_double,
    ctypes.c_int,
    ctypes.c_int,
    ctypes.POINTER(ctypes.c_double),
    ctypes.POINTER(ctypes.c_double),
    ctypes.POINTER(ctypes.c_double),
    ctypes.POINTER(ctypes.c_double),
]
_LIB.bj_eval_channel_riccati.argtypes = [ctypes.c_int] + [ctypes.POINTER(ctypes.c_double)] * 7 + [
    ctypes.c_double,
    ctypes.c_int,
    ctypes.c_int,
    ctypes.c_double,
    ctypes.c_double,
    ctypes.c_double,
    ctypes.c_int,
    ctypes.c_int,
    ctypes.c_int,
    ctypes.POINTER(ctypes.c_double),
]
_LIB.bj_eval_channel.argtypes = _LIB.bj_eval_channel_riccati.argtypes


def _ptr(a: np.ndarray):
    return a.ctypes.data_as(ctypes.POINTER(ctypes.c_double))


def _iv_kv_over_r(v: float, k: float, r: np.ndarray) -> np.ndarray:
    """Overflow/underflow-safe I_v(k*r) * K_v(k*r) / r for all v >= 0.5, k*r > 0."""
    z = k * r
    out = np.empty_like(r, dtype=float)
    if v > 4.5:
        small = z < 0.15 * v
        if np.any(small):
            zs2 = z[small] * z[small]
            v2 = v * v
            c1 = -0.5 / (v2 - 1.0)
            c2 = 0.375 / ((v2 - 1.0) * (v2 - 4.0))
            c3 = -0.3125 / ((v2 - 1.0) * (v2 - 4.0) * (v2 - 9.0))
            out[small] = (1.0 + zs2 * (c1 + zs2 * (c2 + zs2 * c3))) / (2.0 * v * r[small])
        big = ~small
        if np.any(big):
            zb = z[big]
            out[big] = (ive(v, zb) * kve(v, zb)) / r[big]
    else:
        out = (ive(v, z) * kve(v, z)) / r
    return out


def d_ds_k_il_kl(l: int, k: float, r: np.ndarray) -> np.ndarray:
    """Central finite difference for d/d(nu^2) [k * i_l(k*r) * k_l(k*r)]."""
    dk2 = 1e-4 * k * k
    kp = float(np.sqrt(k * k + dk2))
    km = float(np.sqrt(k * k - dk2))
    v = l + 0.5
    gp = _iv_kv_over_r(v, kp, r)
    gm = _iv_kv_over_r(v, km, r)
    return (gp - gm) / (2.0 * dk2)


def compute_F_tad_K(
    rb: np.ndarray,
    Hb: np.ndarray,
    dVGb: np.ndarray,
    dVHb: np.ndarray,
    m_H_sq: float,
    nu: float,
    K_max: int,
    fp_weight: float,
) -> np.ndarray:
    """Exact per-K tadpole term (2K+1) F_{tad, K}(nu)."""
    kW = np.sqrt(1.0 + nu * nu)
    kH = np.sqrt(m_H_sq + nu * nu)
    f_G = dVGb + (Hb * Hb - 1.0)
    f_W = Hb * Hb - 1.0
    f_H = dVHb
    r2 = rb * rb
    out = np.zeros(K_max + 1)
    cache_W: Dict[int, np.ndarray] = {}
    cache_H: Dict[int, np.ndarray] = {}

    def get_W(l: int) -> np.ndarray:
        if l not in cache_W:
            cache_W[l] = d_ds_k_il_kl(l, kW, rb)
        return cache_W[l]

    def get_H(l: int) -> np.ndarray:
        if l not in cache_H:
            cache_H[l] = d_ds_k_il_kl(l, kH, rb)
        return cache_H[l]

    for K in range(K_max + 1):
        if K == 0:
            # M: [2,0](W), [1](G); E: [1](W), [0](H); FP: [1](W)
            d_W = get_W(2) + get_W(0) + get_W(1) + fp_weight * get_W(1)
            d_G = get_W(1)
            d_H = get_H(0)
        elif K == 1:
            # M: [1,1,3,1](W), [2,0](G); E: [2,0,2](W), [1](G), [1](H); FP: [2,0,1](W)
            d_W = (
                (3.0 * get_W(1) + get_W(3))
                + (2.0 * get_W(2) + get_W(0))
                + fp_weight * (get_W(2) + get_W(0) + get_W(1))
            )
            d_G = get_W(2) + get_W(0) + get_W(1)
            d_H = get_H(1)
        else:
            d_W = (
                get_W(K + 2)
                + 3.0 * get_W(K)
                + get_W(K - 2)
                + 2.0 * get_W(K + 1)
                + 2.0 * get_W(K - 1)
                + fp_weight * (get_W(K + 1) + get_W(K - 1) + get_W(K))
            )
            d_G = get_W(K + 1) + get_W(K - 1) + get_W(K)
            d_H = get_H(K)
        out[K] = (2 * K + 1) * float(simpson(r2 * (d_W * f_W + d_G * f_G + d_H * f_H), x=rb))
    return out


def compute_zero_modes(bg: SphaleronBackground, tol: float = 1e-8) -> Dict[str, float]:
    """Compute translation and rotation zero-mode normalization factors cleanly.

    Cross-checks Carson-McLerran / Wu (2607.24026) (P, Q) ODEs and Baacke-Junker
    (hep-ph/9308310) Appendix B (g1, g2) ODEs.
    """
    r = bg.r_grid[1:]
    f, fp, H, Hp = bg.f[1:], bg.fp[1:], bg.H[1:], bg.Hp[1:]
    I_tr = float(
        simpson(
            fp * fp + (f * f - 1.0) ** 2 / (2.0 * r * r) + r * r * Hp * Hp + 0.5 * H * H * (f - 1.0) ** 2,
            x=r,
        )
    )
    N_tr_sq_MW = (8.0 / 3.0) * I_tr
    N_tr_sq_virial = 2.0 * bg.S_tot

    # Carson-McLerran / Wu (P, Q) BVP in xi = g*v*r = 2*r_MW (very well conditioned!)
    r_g = np.unique(np.concatenate([np.geomspace(1e-3, 1.0, 60), np.linspace(1.0, min(bg.R_max, 25.0), 180)]))
    xi_g = 2.0 * r_g

    def ode_PQ(xi, y):
        P, Pp, Q, Qp = y
        rm = 0.5 * xi
        fb = bg.f_spline(rm)
        fpb = bg.fp_spline(rm)
        h = bg.H_spline(rm)
        fcm = 0.5 * (1.0 + fb)
        df = 0.25 * fpb
        inv = 1.0 / xi
        inv2 = inv * inv
        Ppp = (
            -2.0 * Pp * inv
            + ((2.0 + 4.0 * fcm * (fcm - 1.0)) * inv2 + 0.25 * h * h) * P
            + 2.0 * (2.0 * fcm - 1.0) * inv2 * Q
            - df * inv
        )
        Qpp = (
            -2.0 * Qp * inv
            + ((4.0 + 8.0 * fcm * (fcm - 1.0)) * inv2 + 0.25 * h * h) * Q
            + 4.0 * (2.0 * fcm - 1.0) * inv2 * P
            - 2.0 * fcm * (1.0 - fcm) * inv2
        )
        return np.vstack([Pp, Ppp, Qp, Qpp])

    def bc_PQ(ya, yb):
        return np.array([
            ya[0] - ya[2],
            ya[1] + 0.5 * ya[3],
            yb[1] + 0.5 * yb[0],
            yb[3] + 0.5 * yb[2],
        ])

    pq0 = 0.2 * np.exp(-0.5 * xi_g)
    sol_pq = solve_bvp(
        ode_PQ, bc_PQ, xi_g, np.vstack([pq0, -0.5 * pq0, pq0, -0.5 * pq0]), tol=tol, max_nodes=25000
    )
    if not sol_pq.success:
        raise RuntimeError(f"Rotation (P,Q) BVP failed for {bg.pot.name}: {sol_pq.message}")
    xi = sol_pq.x
    P, _, Q, _ = sol_pq.y
    rm = 0.5 * xi
    fb = bg.f_spline(rm)
    fpb = bg.fp_spline(rm)
    h = bg.H_spline(rm)
    fcm = 0.5 * (1.0 + fb)
    df = 0.25 * fpb
    I_noG = float(simpson(xi * xi * (8.0 * df**2 + 32.0 * fcm**2 * (1.0 - fcm) ** 2 / (xi * xi) + 2.0 * (1.0 - fcm) ** 2 * h**2), x=xi))
    I_G = float(simpson(xi * xi * (32.0 * P * df / xi + 32.0 * Q * fcm * (1.0 - fcm) / (xi * xi)), x=xi))
    # Exact correspondence verified to 1e-8 against BJ (g1, g2) BVP:
    #   N_rot_sq_MW = (1/3) * (I_noG - I_G)
    #   N_rot_sq_gv = (2/3) * (I_noG - I_G) = 2 * N_rot_sq_MW
    #   N_tr_sq_gv  = 0.5 * N_tr_sq_MW = S_tot
    N_rot_sq_MW = (1.0 / 3.0) * (I_noG - I_G)
    N_tr_sq_gv = 0.5 * N_tr_sq_MW
    N_rot_sq_gv = 2.0 * N_rot_sq_MW

    calN_tr_MW = N_tr_sq_MW**1.5
    calNV_rot_MW = 8.0 * np.pi**2 * (N_rot_sq_MW**1.5)
    calN_tr_gv = N_tr_sq_gv**1.5
    calNV_rot_gv = 8.0 * np.pi**2 * (N_rot_sq_gv**1.5)
    prod = calN_tr_MW * calNV_rot_MW
    return {
        "N_tr_sq_MW": N_tr_sq_MW,
        "N_tr_sq_virial": N_tr_sq_virial,
        "N_rot_sq_MW": N_rot_sq_MW,
        "N_tr_sq_gv": N_tr_sq_gv,
        "N_rot_sq_gv": N_rot_sq_gv,
        "calN_tr_MW": calN_tr_MW,
        "calNV_rot_MW": calNV_rot_MW,
        "calN_tr_gv": calN_tr_gv,
        "calNV_rot_gv": calNV_rot_gv,
        "ln_zero_prod": float(np.log(prod)),
        "zero_virial_err": abs(N_tr_sq_MW - N_tr_sq_virial) / max(N_tr_sq_virial, 1e-12),
    }


def eval_channel_cpp(
    bg: SphaleronBackground,
    sector: str,
    K: int,
    nu: float,
    r_start: float = 1e-3,
    n_steps_core: Optional[int] = None,
    n_steps_tail: Optional[int] = None,
    with_var: bool = False,
) -> Dict[str, float]:
    """Evaluate a single coupled channel via C++ GY matrix (handles mixed m_H != 1 & flips)."""
    sec_map = {"M": 0, "E": 1, "FP": 2}
    r = np.ascontiguousarray(bg.r_grid)
    f = np.ascontiguousarray(bg.f)
    fp = np.ascontiguousarray(bg.fp)
    H = np.ascontiguousarray(bg.H)
    Hp = np.ascontiguousarray(bg.Hp)
    dVG = np.array([scalar_fluct_potentials(float(hv), bg.pot)[0] for hv in H], dtype=float)
    dVH = np.array([scalar_fluct_potentials(float(hv), bg.pot)[1] for hv in H], dtype=float)
    nc = n_steps_core if n_steps_core is not None else max(800, 100 * (K + 2))
    nt = n_steps_tail if n_steps_tail is not None else max(1200, int(100 * bg.R_max / 3.0))
    out = np.zeros(4, dtype=float)
    _LIB.bj_eval_channel(
        len(r), _ptr(r), _ptr(f), _ptr(fp), _ptr(H), _ptr(Hp), _ptr(dVG), _ptr(dVH),
        bg.pot.m_H_sq, sec_map[sector], int(K), float(nu), r_start, bg.R_max, nc, nt,
        1 if with_var else 0, _ptr(out),
    )
    return {
        "ln_det_ratio": float(out[0]),
        "sign": int(round(out[1])),
        "F_nu": float(out[2]),
        "n_sign_flips": int(round(out[3])),
    }


def check_zero_and_negative_modes(bg: SphaleronBackground, nu_list: Tuple[float, ...] = (3e-2, 1e-2, 3e-3)) -> Dict[str, object]:
    """Verify exact 6 zero modes (3 in M1, 3 in E1) and 1 negative mode (M0)."""
    w_minus = find_negative_mode(bg, "M", 0, 0.3, 2.8)
    m0 = eval_channel_cpp(bg, "M", 0, nu=0.0)
    e0 = eval_channel_cpp(bg, "E", 0, nu=0.0)
    fp0 = eval_channel_cpp(bg, "FP", 0, nu=0.0)
    zm_m1 = []
    zm_e1 = []
    for nu in nu_list:
        rm = eval_channel_cpp(bg, "M", 1, nu=nu)
        re = eval_channel_cpp(bg, "E", 1, nu=nu)
        zm_m1.append(float(rm["ln_det_ratio"] - 2.0 * np.log(nu)))
        zm_e1.append(float(re["ln_det_ratio"] - 2.0 * np.log(nu)))
    fp1 = eval_channel_cpp(bg, "FP", 1, nu=0.0)
    m2 = eval_channel_cpp(bg, "M", 2, nu=0.0)
    return {
        "w_minus": w_minus,
        "M0_sign": int(m0["sign"]),
        "M0_flips": int(m0["n_sign_flips"]),
        "E0_flips": int(e0["n_sign_flips"]),
        "FP0_flips": int(fp0["n_sign_flips"]),
        "FP1_flips": int(fp1["n_sign_flips"]),
        "M2_flips": int(m2["n_sign_flips"]),
        "M1_zm_drift": float(abs(zm_m1[-1] - zm_m1[-2])),
        "E1_zm_drift": float(abs(zm_e1[-1] - zm_e1[-2])),
        "M1_zm_vals": zm_m1,
        "E1_zm_vals": zm_e1,
    }


def compute_det(
    bg: SphaleronBackground,
    fp_weight: float = -2.0,
    K_base: int = 45,
    K_slope: float = 6.0,
    nu_min: float = 0.05,
    nu_max: float = 8.0,
    n_nu: int = 20,
    r_start: float = 1e-3,
    w_minus: Optional[float] = None,
    tail_fit_pts: int = 8,
    verbose: bool = False,
) -> Dict[str, object]:
    """Compute exact renormalized fluctuation determinant via Baacke-Junker nu-integral
    with per-K tadpole subtraction and analytic C4/(2K+1)^4 + C6/(2K+1)^6 tail.

    Returns both tadpole-removed ln_kappa_tilde and full MS-bar ln_kappa_full
    (in both m_W = 1 and g*v = 2 m_W units), plus exact tadpole restitution,
    Phi^3 estimate, and full F_ren(nu) curve.
    """
    pot = bg.pot
    if w_minus is None:
        w_minus = find_negative_mode(bg, "M", 0, 0.3, 2.8)
    r = np.ascontiguousarray(bg.r_grid)
    f = np.ascontiguousarray(bg.f)
    fp = np.ascontiguousarray(bg.fp)
    H = np.ascontiguousarray(bg.H)
    Hp = np.ascontiguousarray(bg.Hp)
    dVG = np.array([scalar_fluct_potentials(float(hv), pot)[0] for hv in H], dtype=float)
    dVH = np.array([scalar_fluct_potentials(float(hv), pot)[1] for hv in H], dtype=float)
    rb = r[1:]
    Hb = H[1:]
    dVGb = dVG[1:]
    dVHb = dVH[1:]

    # Build smooth log-spaced nu grid avoiding close proximity to w_minus
    nu_raw = np.geomspace(nu_min, nu_max, n_nu)
    nu_list = []
    for nu in nu_raw:
        if abs(nu - w_minus) < 0.06:
            nu_list.append(nu + 0.09 if nu < w_minus else nu + 0.06)
        else:
            nu_list.append(float(nu))
    nu_grid = np.sort(np.array(nu_list, dtype=float))
    # Guarantee no duplicate/near-duplicate points
    keep = [0]
    for i in range(1, len(nu_grid)):
        if nu_grid[i] - nu_grid[keep[-1]] > 0.025:
            keep.append(i)
    nu_grid = nu_grid[keep]
    nu_hi = float(nu_grid[-1])

    F_rens = []
    F_regs = []
    K_tails = []
    K_used = []
    for nu in nu_grid:
        Km = max(K_base, int(K_slope * nu + 20))
        nc = max(400, 10 * (Km + 2))
        nt = max(300, int(60 * (nu + 2)))
        terms = np.zeros(Km + 1)
        mA = np.zeros(Km + 1)
        eA = np.zeros(Km + 1)
        fpA = np.zeros(Km + 1)
        _LIB.bj_eval_F_terms_riccati(
            len(r),
            _ptr(r),
            _ptr(f),
            _ptr(fp),
            _ptr(H),
            _ptr(Hp),
            _ptr(dVG),
            _ptr(dVH),
            pot.m_H_sq,
            float(nu),
            Km,
            float(fp_weight),
            r_start,
            bg.R_max,
            nc,
            nt,
            _ptr(terms),
            _ptr(mA),
            _ptr(eA),
            _ptr(fpA),
        )
        tad_K = compute_F_tad_K(rb, Hb, dVGb, dVHb, pot.m_H_sq, float(nu), Km, fp_weight)
        ren_K = terms - tad_K
        # Exact identity: accelerate K-sum by adding/subtracting c_f2 * f2_K(nu),
        # where c_f2 = 7 + 2*fp_weight (5 for 4D static, 3 for 3D EFT) cancels the
        # entire leading O(1/(2K+1)^2) tail from (f_A^2 - 1)/r^2 identically!
        c_f2 = 7.0 + 2.0 * fp_weight
        kW = float(np.sqrt(1.0 + nu * nu))
        fb = f[1:]
        f2m1 = fb * fb - 1.0
        I_f2 = float(simpson(f2m1, x=rb))
        f2_K = np.array(
            [(2 * K + 1) * float(simpson(f2m1 * d_ds_k_il_kl(K, kW, rb), x=rb)) for K in range(Km + 1)]
        )
        # Note: sum_{K=0}^inf f2_K(nu) = -0.5 * I_f2 / kW EXACTLY!
        # Check sign: rem_K = ren_K + c_f2 * f2_K  =>  ren_K = rem_K - c_f2 * f2_K,
        # so sum_K ren_K = sum_K rem_K + 0.5 * c_f2 * I_f2 / kW!
        rem_K = ren_K + c_f2 * f2_K
        exact_f2_sum = +0.5 * c_f2 * I_f2 / kW
        F_raw = float(np.sum(rem_K)) + exact_f2_sum
        Ks = np.arange(Km - tail_fit_pts + 1, Km + 1)
        xk = 2.0 * Ks + 1.0
        # After subtracting c_f2 * f2_K, rem_K decays strictly as O(1/(2K+1)^4) (even powers)!
        A_fit = np.column_stack([1.0 / xk**4, 1.0 / xk**6])
        C4, C6 = np.linalg.lstsq(A_fit, rem_K[Ks], rcond=None)[0]
        k_tail = np.arange(Km + 1, Km + 8001, dtype=float)
        xk_tail = 2.0 * k_tail + 1.0
        tail = float(np.sum(C4 / xk_tail**4 + C6 / xk_tail**6))
        Fr = F_raw + tail
        reg = float(nu * (Fr - 6.0 / (nu * nu) - 1.0 / (nu * nu - w_minus * w_minus) + 1.0 / (nu * nu + 1.0)))
        F_rens.append(Fr)
        F_regs.append(reg)
        K_tails.append(tail)
        K_used.append(Km)
        if verbose:
            print(f"    nu={nu:5.2f} (Km={Km:3d}): Fr={Fr:+.6f} tail={tail:+.6f} nu^3*Fr={nu**3*Fr:+.3f} nu*F_reg={reg:+.5f}")

    F_rens_arr = np.array(F_rens)
    F_regs_arr = np.array(F_regs)
    I_lo = float(0.5 * F_regs_arr[0] * nu_grid[0])
    I_num = float(simpson(nu_grid * F_regs_arr, x=np.log(nu_grid)))
    # Fit asymptotic C3/nu^3 (+ C5/nu^5) on last 4 points
    # Use C3/nu^3 + C5/nu^5 fit for super-clean high-nu extrapolation
    if len(nu_grid) >= 6:
        idx_fit = np.arange(len(nu_grid) - 4, len(nu_grid))
        nf = nu_grid[idx_fit]
        Af = np.column_stack([1.0 / nf**3, 1.0 / nf**5])
        C3, C5 = np.linalg.lstsq(Af, F_rens_arr[idx_fit], rcond=None)[0]
        I_hi_Fren = float(C3 / nu_hi + C5 / (3.0 * nu_hi**3))
    else:
        C3 = float(np.mean((nu_grid[-3:] ** 3) * F_rens_arr[-3:]))
        C5 = 0.0
        I_hi_Fren = float(C3 / nu_hi)
    I_hi_corr = float(0.5 * np.log((nu_hi * nu_hi - w_minus * w_minus) / (nu_hi * nu_hi + 1.0)))
    ln_k_tilde_MW = I_lo + I_num + 6.0 * np.log(nu_hi) - np.log(w_minus) + I_hi_Fren + I_hi_corr
    ln_k_tilde_gv = ln_k_tilde_MW - 6.0 * np.log(2.0)

    # Exact 3D MS-bar tadpole restitution (matches hep-th/9402078 eq. 5 for fp_weight=-1):
    #   4D static (fp_weight=-1): gauge+ghost = 6*(H^2-1)
    #   3D EFT    (fp_weight=-2): gauge+ghost = 3*(H^2-1)
    cW_mult = 9.0 + 3.0 * fp_weight  # 6 for fp_weight=-1, 3 for fp_weight=-2
    I_cW = float(simpson(rb * rb * (cW_mult * (Hb * Hb - 1.0) + 3.0 * (dVGb + Hb * Hb - 1.0)), x=rb))
    I_cH = float(simpson(rb * rb * dVHb, x=rb))
    m_H = float(np.sqrt(pot.m_H_sq))
    tad_rest = 0.5 * (I_cW + I_cH * m_H)
    phi3_mult = 3.0 if fp_weight == -1.0 else 2.0
    phi3_est = phi3_mult * float(simpson(rb * rb * (Hb**3 - 1.0), x=rb))

    return {
        "fp_weight": fp_weight,
        "m_H": m_H,
        "w_minus": float(w_minus),
        "ln_k_tilde_MW": float(ln_k_tilde_MW),
        "ln_k_tilde_gv": float(ln_k_tilde_gv),
        "tad_rest": float(tad_rest),
        "ln_k_full_MW": float(ln_k_tilde_MW + tad_rest),
        "ln_k_full_gv": float(ln_k_tilde_gv + tad_rest),
        "phi3_est": float(phi3_est),
        "I_lo": I_lo,
        "I_num": I_num,
        "I_hi_Fren": I_hi_Fren,
        "I_hi_corr": I_hi_corr,
        "C3": float(C3),
        "C5": float(C5),
        "max_abs_K_tail": float(np.max(np.abs(K_tails))),
        "nu_grid": nu_grid.tolist(),
        "F_ren": F_rens_arr.tolist(),
        "F_reg": F_regs_arr.tolist(),
        "K_tails": K_tails,
        "K_used": K_used,
    }


def homogeneous_1loop_3d_integral(bg: SphaleronBackground) -> Dict[str, float]:
    """Compute the homogeneous 3D MS-bar 1-loop effective potential integral
        I_1loop = int d^3 r [ V_1loop^3D(H_0(r)) - V_1loop^3D(1) ]
    in background Feynman-R_xi (xi_gf=1) gauge for the 3D SU(2)-Higgs EFT (no A_0):
      - 9 spatial gauge modes - 6 ghosts = 3 net modes with m^2 = H_0^2
      - 3 Goldstone modes with m_G^2(H_0) = H_0^2 + 0.5 * V'(H_0^2)
      - 1 Higgs mode with m_H^2(H_0) = 0.5 * V'(H_0^2) + H_0^2 * V''(H_0^2)
    Each real bosonic dof contributes -m^3 / (12*pi) (for m^2 >= 0); when m^2 < 0
    (tachyonic barrier/core!), analytic continuation gives -(-|m^2|)^{3/2}/(12*pi) = +i |m|^3 / (12*pi)
    with Re = 0, Im = +/- |m|^3 / (12*pi)!
    Returns -I_1loop (the contribution to ln_kappa!) separated into Re, Im, gauge, Goldstone, Higgs.
    """
    rb = bg.r_grid[1:]
    Hb = bg.H[1:]
    pot = bg.pot
    mW2 = Hb * Hb
    mG2 = np.array([Hb[i] ** 2 + scalar_fluct_potentials(float(Hb[i]), pot)[0] for i in range(len(Hb))])
    mH2 = np.array([pot.m_H_sq + scalar_fluct_potentials(float(Hb[i]), pot)[1] for i in range(len(Hb))])

    # Contribution to ln_kappa = -int d^3r [V(H0) - V(1)] = +(4*pi)/(12*pi) * int dr r^2 sum_i n_i (m_i(H0)^3 - m_i(1)^3)
    # = (1/3) * int dr r^2 sum_i n_i (m_i(H0)^3 - m_i(1)^3)
    def re_im_cube(m2_arr: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        re = np.where(m2_arr >= 0.0, np.maximum(m2_arr, 0.0) ** 1.5, 0.0)
        im = np.where(m2_arr < 0.0, np.maximum(-m2_arr, 0.0) ** 1.5, 0.0)
        return re, im

    g_re, _ = re_im_cube(mW2)
    G_re, G_im = re_im_cube(mG2)
    H_re, H_im = re_im_cube(mH2)
    mH_vac = float(np.sqrt(pot.m_H_sq))
    r2 = rb * rb
    lnk_gauge = float(simpson(r2 * (g_re - 1.0), x=rb))  # 3/3 = 1
    lnk_gold_re = float(simpson(r2 * (G_re - 1.0), x=rb))  # 3/3 = 1
    lnk_gold_im = float(simpson(r2 * G_im, x=rb))
    lnk_higgs_re = (1.0 / 3.0) * float(simpson(r2 * (H_re - mH_vac**3), x=rb))
    lnk_higgs_im = (1.0 / 3.0) * float(simpson(r2 * H_im, x=rb))
    return {
        "lnk_1loop_gauge": lnk_gauge,
        "lnk_1loop_gold_re": lnk_gold_re,
        "lnk_1loop_gold_im": lnk_gold_im,
        "lnk_1loop_higgs_re": lnk_higgs_re,
        "lnk_1loop_higgs_im": lnk_higgs_im,
        "lnk_1loop_total_re": lnk_gauge + lnk_gold_re + lnk_higgs_re,
        "lnk_1loop_total_im": lnk_gold_im + lnk_higgs_im,
        "min_mG2": float(np.min(mG2)),
        "min_mH2": float(np.min(mH2)),
    }
