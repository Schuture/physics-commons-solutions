#!/usr/bin/env python3
"""
Authoritative solver for the FULL UNTRUNCATED 1-body 3D spherical Fokker-Planck equation
with the EXACT NONLOCAL Gaussian variance-QS kernel (no O(grad^4) truncation, no Taylor
expansion of v(rho_eff), no clamping of rho_eff):
    rho_K(r) = (K_3D * rho)(r),
    Var_K(rho_K)(r) = (K_3D * rho_K^2)(r) - (K_3D * rho_K)(r)^2,
    rho_eff(r) = rho_K(r) - b0 * Var_K(rho_K)(r),
    v(r) = v_bar(rho_eff(r)).

Expands psi(r, mu) = sum_l ((2l+1)/2) f_l(r) P_l(mu) up to L_max and solves stationary
J_r = v(r) f_1(r) - T d_r rho(r) = 0 for planar (R=inf), 3D vapor bubbles (R=+R_curv),
and 3D liquid droplets (R=-R_curv) to extract (sigma_V, sigma_L, sigma_cw).

Produces nonlocal_fp_check.json containing:
  1. Full nonlocal FP b0 scans at T=3.0 (b0=0..10) and T=2.0 (b0=0..6), showing the
     unclamped positive-rho_eff windows with sigma_V < 0 and sigma_cw > 0
     (T=3.0: b0 in [4.5, 6.0]; T=2.0: b0 in [2.75, 3.0]), and confirming that
     T=3.0, b0=10.0 and T=2.0, b0=6.0 have sigma_cw < 0 in the full nonlocal model.
  2. Multi-axis convergence checks (grid spacing dx, domain half-width W, angular
     cutoff L_max, bubble/droplet radius R, and combined refinement) at (T=3, b0=5),
     (T=2, b0=3), (T=3, b0=10), and (T=2, b0=6).
  3. Near-Tc asymptotic benchmark at T=4.3 (b0=0, 10) showing quantitative agreement
     (0.6% and 2.2%) between MS O(grad^4) and full nonlocal FP when xi >> sigma_s.
  4. Equal-parameter ablation at (T=3, b0=5), (T=3, b0=10), and (T=2, b0=3) plus
     current-residual decomposition at (T=3, b0=5), explaining why the truncated
     O(grad^4) MS closure disagrees quantitatively (and in the sign of sigma_V)
     with the full nonlocal FP equation at finite b0.
"""
import json
import os
import numpy as np
from scipy.linalg import solve_banded
from scipy.optimize import root

from ostwald_var_qs_theory import make_var_qs_3d_ms, solve_Ograd4_exact, v_derivs


def v_bar(x, v0=8.0, v1=1.0, rw=1.5, sw=0.5):
    return v1 + 0.5 * (v0 - v1) * (1.0 - np.tanh((x - rw) / sw))


def mu0p(x, T, v0=8.0, v1=1.0, rw=1.5, sw=0.5, tau=1.0):
    th = np.tanh((x - rw) / sw)
    v = v1 + 0.5 * (v0 - v1) * (1.0 - th)
    vp = -0.5 * (v0 - v1) * (1.0 - th * th) / sw
    return T + (tau / 6.0) * (v * v + x * v * vp)


def convolve_3d_spherical(f, x, R_curv, sigma_s):
    """Exact 3D isotropic Gaussian convolution of a radially symmetric field f(r)
    evaluated on r = R_curv + x (planar 1D when R_curv is None)."""
    dx = x[1] - x[0]
    hw = int(np.ceil(6.0 * sigma_s / dx))
    u = np.arange(-hw, hw + 1) * dx
    ker = np.exp(-0.5 * (u / sigma_s) ** 2)
    ker /= np.sum(ker)
    if R_curv is None:
        return np.convolve(np.pad(f, hw, mode="edge"), ker, mode="valid")
    r = R_curv + x
    r_pad = np.concatenate([
        r[0] - np.arange(hw, 0, -1) * dx, r, r[-1] + np.arange(1, hw + 1) * dx
    ])
    sf_pad = r_pad * np.pad(f, hw, mode="edge")
    return np.convolve(sf_pad, ker, mode="valid") / r


def solve_fl_given_v_rho(rho, v, x, R_curv, T, D_R=1.0, L_max=4):
    """Solve coupled stationary Legendre hierarchy for f_1..f_{L_max} given rho(r), v(r).
    Vectorized banded assembly (bit-for-bit identical to the nested-loop assembly)."""
    N = len(x)
    dx = x[1] - x[0]
    inv_r = np.zeros(N) if R_curv is None else 1.0 / (R_curv + x)
    v_rho = v * rho
    dv_rho = (v_rho[2:] - v_rho[:-2]) / (2.0 * dx)

    n_int = N - 2
    M = n_int * L_max
    bw = L_max + 1
    ab = np.zeros((2 * bw + 1, M))
    rhs = np.zeros(M)

    ii = np.arange(n_int)
    ir = inv_r[1:-1]
    vm = v[:-2]
    v0 = v[1:-1]
    vp = v[2:]
    inv_dx2 = 1.0 / (dx * dx)
    inv_2dx = 1.0 / (2.0 * dx)

    for l in range(1, L_max + 1):
        rows = ii * L_max + (l - 1)
        ll1 = l * (l + 1)
        ab[bw, rows] += ll1 * D_R + T * (2.0 * inv_dx2 + ll1 * ir * ir)
        ab[bw + L_max, rows[1:] - L_max] += -T * (inv_dx2 - ir[1:] / dx)
        ab[bw - L_max, rows[:-1] + L_max] += -T * (inv_dx2 + ir[:-1] / dx)

        c_m = l / (2.0 * l + 1.0)
        if l == 1:
            rhs[rows] -= c_m * dv_rho
        else:
            ab[bw + L_max + 1, rows[1:] - L_max - 1] += -c_m * vm[1:] * inv_2dx
            ab[bw - L_max + 1, rows[:-1] + L_max - 1] += +c_m * vp[:-1] * inv_2dx
            ab[bw + 1, rows - 1] += -c_m * (l - 1) * ir * v0

        if l < L_max:
            c_p = (l + 1) / (2.0 * l + 1.0)
            ab[bw + L_max - 1, rows[1:] - L_max + 1] += -c_p * vm[1:] * inv_2dx
            ab[bw - L_max - 1, rows[:-1] + L_max + 1] += +c_p * vp[:-1] * inv_2dx
            ab[bw - 1, rows + 1] += +c_p * (l + 2) * ir * v0

    sol = solve_banded((bw, bw), ab, rhs)
    f1 = np.zeros(N)
    f1[1:-1] = sol[0::L_max]
    return f1


def solve_full_nonlocal_fp(T, b0, R_curv=None, W=45.0, N=181, L_max=4, rho_init=None,
                           v0=8.0, v1=1.0, rw=1.5, sw=0.5, D_R=1.0, sigma_s=1.5,
                           mode="exact_nonlocal"):
    """Solve stationary J_r = 0 for the 1-body 3D spherical FP hierarchy.
    mode:
      - 'exact_nonlocal'     : full nonlocal rho_K - b0*Var_K(rho_K) and nonlinear v_bar(rho_eff)
      - 'nonlocal_single_var': single-smoothed rho_K - b0*(K*rho^2 - rho_K^2) and nonlinear v_bar
      - 'nonlocal_reff_lin_v': full nonlocal rho_eff with linearized v(rho) + v'(rho)*(rho_eff - rho)
      - 'local_reff_nonlin_v': O(grad^2) rho_eff = rho + s^2/2 lap(rho) - b0*s^2|grad rho|^2, nonlinear v
      - 'local_reff_lin_v'   : O(grad^2) rho_eff with linearized v(rho) + v'(rho)*delta_rho_eff
    """
    x = np.linspace(-W, W, N)
    dx = x[1] - x[0]
    s2 = sigma_s * sigma_s
    if rho_init is None:
        if T > 3.5:
            rho0 = 1.40 + 0.30 * 0.5 * (1.0 + np.tanh(x / 12.0))
        else:
            rv0, rl0 = (1.10, 2.25) if T <= 2.5 else (1.22, 2.00)
            rho0 = rv0 + (rl0 - rv0) * 0.5 * (1.0 + np.tanh(x / 4.0))
    else:
        rho0 = rho_init.copy()

    def eval_v_and_reff(rho):
        if mode == "exact_nonlocal":
            rk = convolve_3d_spherical(rho, x, R_curv, sigma_s)
            rk2 = convolve_3d_spherical(rk * rk, x, R_curv, sigma_s)
            rkk = convolve_3d_spherical(rk, x, R_curv, sigma_s)
            reff = rk - b0 * (rk2 - rkk * rkk)
            return v_bar(reff, v0, v1, rw, sw), reff
        if mode == "nonlocal_single_var":
            rk = convolve_3d_spherical(rho, x, R_curv, sigma_s)
            r2k = convolve_3d_spherical(rho * rho, x, R_curv, sigma_s)
            reff = rk - b0 * (r2k - rk * rk)
            return v_bar(reff, v0, v1, rw, sw), reff
        if mode == "nonlocal_reff_lin_v":
            rk = convolve_3d_spherical(rho, x, R_curv, sigma_s)
            rk2 = convolve_3d_spherical(rk * rk, x, R_curv, sigma_s)
            rkk = convolve_3d_spherical(rk, x, R_curv, sigma_s)
            reff = rk - b0 * (rk2 - rkk * rkk)
            v0_, vp_, _ = v_derivs(rho, v0, v1, rw, sw)
            return v0_ + vp_ * (reff - rho), reff
        rp = np.pad(rho, 1, mode="edge")
        rx = (rp[2:] - rp[:-2]) / (2.0 * dx)
        rxx = (rp[2:] - 2.0 * rp[1:-1] + rp[:-2]) / (dx * dx)
        lap = rxx + (0.0 if R_curv is None else 2.0 / (R_curv + x) * rx)
        dreff = 0.5 * s2 * lap - b0 * s2 * rx * rx
        reff = rho + dreff
        if mode == "local_reff_nonlin_v":
            return v_bar(reff, v0, v1, rw, sw), reff
        if mode == "local_reff_lin_v":
            v0_, vp_, _ = v_derivs(rho, v0, v1, rw, sw)
            return v0_ + vp_ * dreff, reff
        raise ValueError(f"Unknown mode: {mode}")

    rho_mid_pin = 0.5 * (rho0[0] + rho0[-1])

    def residual_lm(rho):
        v, _ = eval_v_and_reff(rho)
        f1 = solve_fl_given_v_rho(rho, v, x, R_curv, T, D_R=D_R, L_max=L_max)
        drho = np.zeros(N)
        drho[1:-1] = (rho[2:] - rho[:-2]) / (2.0 * dx)
        Jr = v * f1 - T * drho
        return np.concatenate([
            Jr[1:-1],
            [rho[1] - rho[0], rho[-1] - rho[-2], 0.1 * (rho[N // 2] - rho_mid_pin)]
        ])

    sol = root(residual_lm, rho0, method="lm", options={"xtol": 1e-11, "ftol": 1e-11})
    rho = sol.x
    _, reff = eval_v_and_reff(rho)
    max_res = float(np.max(np.abs(residual_lm(rho)[:-1])))
    return rho, reff, max_res


def eval_tensions(T, b0, W=45.0, N=181, L_max=4, R=400.0, rho_init=None,
                  mode="exact_nonlocal", sigma_s=1.5, sw=0.5):
    x = np.linspace(-W, W, N)
    dx = x[1] - x[0]
    rho_p, reff_p, res_p = solve_full_nonlocal_fp(
        T, b0, R_curv=None, W=W, N=N, L_max=L_max, rho_init=rho_init, mode=mode, sigma_s=sigma_s, sw=sw
    )
    rv, rl = float(rho_p[0]), float(rho_p[-1])
    drho = rl - rv
    xi = drho / (2.0 * float(np.max(np.diff(rho_p) / dx)))
    rho_b, _, res_b = solve_full_nonlocal_fp(
        T, b0, R_curv=+R, W=W, N=N, L_max=L_max, rho_init=rho_p, mode=mode, sigma_s=sigma_s, sw=sw
    )
    rho_d, _, res_d = solve_full_nonlocal_fp(
        T, b0, R_curv=-R, W=W, N=N, L_max=L_max, rho_init=rho_p, mode=mode, sigma_s=sigma_s, sw=sw
    )
    R_dout_bub = R * float(rho_b[-1] - rl)
    R_dout_drop = R * float(rho_d[0] - rv)
    sigV = -0.5 * R_dout_bub * float(mu0p(rl, T)) * drho
    sigL = +0.5 * R_dout_drop * float(mu0p(rv, T)) * drho
    sigCW = 0.5 * (sigV + sigL)
    diffs = np.diff(rho_p)
    imin = int(np.argmin(diffs))
    rec = {
        "T": T, "b0": b0, "mode": mode, "W": W, "N": N, "L_max": L_max, "R": R,
        "rv": rv, "rl": rl, "xi": xi, "sigma_s_over_xi": sigma_s / xi,
        "R_dout_bub": R_dout_bub, "R_dout_drop": R_dout_drop,
        "sigV_FP": sigV, "sigL_FP": sigL, "sigCW_FP": sigCW,
        "min_rho_eff": float(np.min(reff_p)),
        "max_dreff_over_sw": float(np.max(np.abs(reff_p - rho_p)) / sw),
        "min_drho": float(diffs[imin]), "x_min_drho": float(x[imin]),
        "res_planar": res_p, "res_bub": res_b, "res_drop": res_d,
    }
    return rec, rho_p


def current_residual_decomposition(T=3.0, b0=5.0, W=45.0, N=181, sigma_s=1.5):
    """Evaluate MS O(grad^4) vs exact stationary FP current terms on the converged
    planar local_reff_lin_v profile to quantify why O(grad^4) truncation fails at finite b0."""
    x = np.linspace(-W, W, N)
    dx = x[1] - x[0]
    s2 = sigma_s * sigma_s
    rho, _, _ = solve_full_nonlocal_fp(T, b0, R_curv=None, W=W, N=N, L_max=4, mode="local_reff_lin_v")

    def d1(f):
        g = np.zeros_like(f)
        g[1:-1] = (f[2:] - f[:-2]) / (2.0 * dx)
        return g

    def d2(f):
        g = np.zeros_like(f)
        g[1:-1] = (f[2:] - 2.0 * f[1:-1] + f[:-2]) / (dx * dx)
        return g

    rx = d1(rho)
    rxx = d2(rho)
    v0_arr, vp_arr, _ = v_derivs(rho)
    v2_arr = vp_arr * (0.5 * s2 * rxx - b0 * s2 * rx * rx)
    v_full = v0_arr + v2_arr

    f1_0 = -(1.0 / 6.0) * d1(v0_arr * rho)
    f1_v2 = -(1.0 / 6.0) * d1(v2_arr * rho)
    f1_DD = f1_0 + f1_v2
    f2_0 = -(1.0 / 15.0) * d1(v0_arr * f1_0)
    f2_1 = -(1.0 / 15.0) * d1(v_full * f1_DD)

    J1 = v0_arr * f1_0 - T * rx
    J3_DD_b0 = v0_arr * f1_v2 + v2_arr * f1_0
    J_stat_O4 = J1 + v0_arr * (f1_v2 + 0.5 * T * d2(f1_0) - (1.0 / 3.0) * d1(v0_arr * f2_0)) + v2_arr * f1_0
    dt0_r = -d1(J1)
    dt0_m1 = -(1.0 / 6.0) * d1((v0_arr + rho * vp_arr) * dt0_r)
    J_dt0 = v0_arr * (-0.5 * dt0_m1)
    J_MS_O4 = J_stat_O4 + J_dt0
    term_T_f1v2 = v0_arr * (0.5 * T * d2(f1_v2))
    term_Q2_v2 = v0_arr * (-(1.0 / 3.0) * d1(v_full * f2_1 - v0_arr * f2_0))
    J_fp_L4 = v_full * solve_fl_given_v_rho(rho, v_full, x, None, T, L_max=4) - T * rx
    J_fp_L2 = v_full * solve_fl_given_v_rho(rho, v_full, x, None, T, L_max=2) - T * rx
    J_fp_L1 = v_full * solve_fl_given_v_rho(rho, v_full, x, None, T, L_max=1) - T * rx
    sl = slice(5, -5)
    return {
        "T": T, "b0": b0, "rv_loc_lin": float(rho[0]), "rl_loc_lin": float(rho[-1]),
        "max_J1": float(np.max(np.abs(J1[sl]))),
        "max_J3_DD_b0": float(np.max(np.abs(J3_DD_b0[sl]))),
        "max_J_FP_L4": float(np.max(np.abs(J_fp_L4[sl]))),
        "max_J_FP_L2": float(np.max(np.abs(J_fp_L2[sl]))),
        "max_J_FP_L1": float(np.max(np.abs(J_fp_L1[sl]))),
        "max_J_stat_O4": float(np.max(np.abs(J_stat_O4[sl]))),
        "max_J_MS_O4": float(np.max(np.abs(J_MS_O4[sl]))),
        "max_J_dt0_term": float(np.max(np.abs(J_dt0[sl]))),
        "max_T_lap_f1v2": float(np.max(np.abs(term_T_f1v2[sl]))),
        "max_Q2_v2": float(np.max(np.abs(term_Q2_v2[sl]))),
    }


def main():
    print("=== 1. FULL NONLOCAL 3D FP SCANS (W=45, N=181, L_max=4, R=400) ===")
    scan_L4 = []
    for T, b0s in [
        (3.0, [0.0, 2.0, 4.0, 4.5, 5.0, 5.5, 6.0, 6.5, 8.0, 10.0]),
        (2.0, [0.0, 2.0, 2.5, 2.75, 3.0, 3.25, 3.5, 4.0, 6.0]),
    ]:
        prev = None
        for b0 in b0s:
            rec, prev = eval_tensions(T, b0, W=45.0, N=181, L_max=4, R=400.0, rho_init=prev)
            scan_L4.append(rec)
            print(
                f"  T={T:.1f} b0={b0:5.2f}: rv={rec['rv']:.5f} rl={rec['rl']:.5f} "
                f"sigV={rec['sigV_FP']:+.5f} sigL={rec['sigL_FP']:+.5f} sigCW={rec['sigCW_FP']:+.5f} "
                f"xi={rec['xi']:.2f} minReff={rec['min_rho_eff']:+.5f} res={rec['res_bub']:.1e}"
            )

    print("\n=== 2. MULTI-AXIS CONVERGENCE CHECKS (dx, W, L_max, R, combined) ===")
    conv_checks = {}
    conv_specs = {
        "T3.0_b5.0": (3.0, 5.0, [
            ("base", 45.0, 181, 4, 400.0),
            ("dx_0.33", 45.0, 271, 4, 400.0),
            ("dx_0.25", 45.0, 361, 4, 400.0),
            ("W_60", 60.0, 241, 4, 400.0),
            ("W_75", 75.0, 301, 4, 400.0),
            ("L_6", 45.0, 181, 6, 400.0),
            ("L_8", 45.0, 181, 8, 400.0),
            ("R_200", 45.0, 181, 4, 200.0),
            ("R_800", 45.0, 181, 4, 800.0),
            ("R_1600", 45.0, 181, 4, 1600.0),
            ("refined_W60_N481_L6_R800", 60.0, 481, 6, 800.0),
        ]),
        "T2.0_b3.0": (2.0, 3.0, [
            ("base", 45.0, 181, 4, 400.0),
            ("dx_0.33", 45.0, 271, 4, 400.0),
            ("dx_0.25", 45.0, 361, 4, 400.0),
            ("W_60", 60.0, 241, 4, 400.0),
            ("W_75", 75.0, 301, 4, 400.0),
            ("L_6", 45.0, 181, 6, 400.0),
            ("L_8", 45.0, 181, 8, 400.0),
            ("R_200", 45.0, 181, 4, 200.0),
            ("R_800", 45.0, 181, 4, 800.0),
            ("R_1600", 45.0, 181, 4, 1600.0),
            ("refined_W60_N481_L6_R800", 60.0, 481, 6, 800.0),
        ]),
        "T3.0_b10.0": (3.0, 10.0, [
            ("base", 45.0, 181, 4, 400.0),
            ("dx_0.25", 45.0, 361, 4, 400.0),
            ("W_60", 60.0, 241, 4, 400.0),
            ("W_75", 75.0, 301, 4, 400.0),
            ("L_6", 45.0, 181, 6, 400.0),
            ("L_8", 45.0, 181, 8, 400.0),
            ("R_800", 45.0, 181, 4, 800.0),
            ("refined_W60_N481_L6_R800", 60.0, 481, 6, 800.0),
        ]),
        "T2.0_b6.0": (2.0, 6.0, [
            ("base", 45.0, 181, 4, 400.0),
            ("dx_0.25", 45.0, 361, 4, 400.0),
            ("L_6", 45.0, 181, 6, 400.0),
            ("W60_R800", 60.0, 241, 4, 800.0),
        ]),
    }
    for key, (T, b0, cfgs) in conv_specs.items():
        rows = []
        print(f"\n  --- {key} ---")
        for label, W, N, L_max, R in cfgs:
            rec, _ = eval_tensions(T, b0, W=W, N=N, L_max=L_max, R=R)
            rec["label"] = label
            rows.append(rec)
            print(
                f"    {label:25s}: sigV={rec['sigV_FP']:+.6f} sigL={rec['sigL_FP']:+.6f} "
                f"sigCW={rec['sigCW_FP']:+.6f} minReff={rec['min_rho_eff']:.5f} res={rec['res_bub']:.1e}"
            )
        conv_checks[key] = rows

    print("\n=== 3. NEAR-Tc ASYMPTOTIC BENCHMARK (T=4.3, W=90, N=181, R=800) ===")
    near_tc = []
    for b0 in [0.0, 10.0]:
        f_ms = make_var_qs_3d_ms(T=4.3, b0=b0)
        r_ms = solve_Ograd4_exact(*f_ms, 1.0, 2.3, n_grid=800, M_bvp=801, sigma_s=1.5, b0=b0)
        rec_loc, _ = eval_tensions(4.3, b0, W=90.0, N=181, L_max=4, R=800.0, mode="local_reff_lin_v")
        rec_nl, _ = eval_tensions(4.3, b0, W=90.0, N=181, L_max=4, R=800.0, mode="exact_nonlocal")
        near_tc.append({
            "T": 4.3, "b0": b0,
            "MS_O4": {"rv": r_ms["rv"], "rl": r_ms["rl"], "sigV": r_ms["sigV"], "sigL": r_ms["sigL"], "sigCW": r_ms["sigCW"], "xi": r_ms["xi"]},
            "local_reff_lin_v": rec_loc,
            "exact_nonlocal": rec_nl,
        })
        print(
            f"  T=4.3 b0={b0:4.1f}: MS sigV={r_ms['sigV']:+.6f} | loc_lin={rec_loc['sigV_FP']:+.6f} | exact_nl={rec_nl['sigV_FP']:+.6f}"
        )

    print("\n=== 4. EQUAL-PARAMETER ABLATION: MS O(grad^4) -> FULL NONLOCAL FP ===")
    ablation = []
    for T, b0, rmin, rmax, N_nl_lin in [
        (3.0, 5.0, 0.9, 2.4, 181),
        (3.0, 10.0, 0.9, 2.4, 181),
        (2.0, 3.0, 0.7, 2.8, 271),
    ]:
        f_ms = make_var_qs_3d_ms(T=T, b0=b0)
        r_ms = solve_Ograd4_exact(*f_ms, rmin, rmax, n_grid=1200, M_bvp=1201, sigma_s=1.5, b0=b0)
        entry = {
            "T": T, "b0": b0,
            "MS_O4": {
                "rv": r_ms["rv"], "rl": r_ms["rl"], "xi": r_ms["xi"],
                "sigV": r_ms["sigV"], "sigL": r_ms["sigL"], "sigCW": r_ms["sigCW"],
            },
            "fp_modes": {},
        }
        print(f"  T={T:.1f} b0={b0:4.1f} MS_O4               : sigV={r_ms['sigV']:+.5f} sigL={r_ms['sigL']:+.5f} sigCW={r_ms['sigCW']:+.5f} xi={r_ms['xi']:.2f}")
        for mode in ["local_reff_lin_v", "local_reff_nonlin_v", "nonlocal_reff_lin_v", "nonlocal_single_var", "exact_nonlocal"]:
            N_use = N_nl_lin if mode == "nonlocal_reff_lin_v" else 181
            rec, _ = eval_tensions(T, b0, W=45.0, N=N_use, L_max=4, R=400.0, mode=mode)
            entry["fp_modes"][mode] = rec
            print(
                f"  T={T:.1f} b0={b0:4.1f} {mode:20s}: sigV={rec['sigV_FP']:+.5f} sigL={rec['sigL_FP']:+.5f} "
                f"sigCW={rec['sigCW_FP']:+.5f} xi={rec['xi']:.2f} res={rec['res_bub']:.1e}"
            )
        ablation.append(entry)

    decomp = current_residual_decomposition(T=3.0, b0=5.0, W=45.0, N=181)
    print("\n=== 5. CURRENT-RESIDUAL DECOMPOSITION AT (T=3.0, b0=5.0) ===")
    for k, v in decomp.items():
        if isinstance(v, float):
            print(f"  {k:18s}: {v:.4e}")

    check_L6 = [r for r in conv_checks["T3.0_b5.0"] if r["label"] == "L_6"][0]
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "nonlocal_fp_check.json")
    with open(out_path, "w") as f:
        json.dump({
            "scan_L4": scan_L4,
            "check_L6": check_L6,
            "convergence": conv_checks,
            "near_Tc_benchmark": near_tc,
            "ablation": ablation,
            "current_decomposition_T3_b5": decomp,
        }, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
