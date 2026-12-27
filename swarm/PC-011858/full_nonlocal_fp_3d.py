#!/usr/bin/env python3
"""
Independent verification of the FULL UNTRUNCATED 1-body 3D spherical Fokker-Planck equation
with the EXACT NONLOCAL Gaussian variance-QS kernel (no O(grad^4) truncation, no Taylor
expansion of v(rho_eff), no clamping of rho_eff):
    rho_K(r) = (K_3D * rho)(r),
    Var_K(rho_K)(r) = (K_3D * rho_K^2)(r) - (K_3D * rho_K)(r)^2,
    rho_eff(r) = rho_K(r) - b0 * Var_K(rho_K)(r),
    v(r) = v_bar(rho_eff(r)).

Expands psi(r, mu) = sum_l ((2l+1)/2) f_l(r) P_l(mu) up to L_max (checked at L_max=4 and 6)
and solves stationary J_r = v(r) f_1(r) - T d_r rho(r) = 0 for planar (R=inf), 3D vapor
bubbles (R=+400), and 3D liquid droplets (R=-400) to extract (sigma_V, sigma_L, sigma_cw).
Writes nonlocal_fp_check.json in the script's directory.
"""
import json
import os
import numpy as np
from scipy.linalg import solve_banded
from scipy.optimize import root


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
    """Solve coupled stationary Legendre hierarchy for f_1..f_{L_max} given rho(r), v(r)."""
    N = len(x)
    dx = x[1] - x[0]
    inv_r = np.zeros(N) if R_curv is None else 1.0 / (R_curv + x)
    dv_rho = np.zeros(N)
    v_rho = v * rho
    dv_rho[1:-1] = (v_rho[2:] - v_rho[:-2]) / (2.0 * dx)

    n_int = N - 2
    M = n_int * L_max
    bw = L_max + 1
    ab = np.zeros((2 * bw + 1, M))
    rhs = np.zeros(M)

    def add(row, col, val):
        ab[bw + row - col, col] += val

    for ii in range(n_int):
        i = ii + 1
        ir = inv_r[i]
        for l in range(1, L_max + 1):
            row = ii * L_max + (l - 1)
            ll1 = l * (l + 1)
            add(row, row, ll1 * D_R + T * (2.0 / dx**2 + ll1 * ir**2))
            if ii > 0:
                add(row, (ii - 1) * L_max + (l - 1), -T * (1.0 / dx**2 - ir / dx))
            if ii < n_int - 1:
                add(row, (ii + 1) * L_max + (l - 1), -T * (1.0 / dx**2 + ir / dx))
            c_m = l / (2.0 * l + 1.0)
            if l == 1:
                rhs[row] -= c_m * dv_rho[i]
            else:
                if ii > 0:
                    add(row, (ii - 1) * L_max + (l - 2), -c_m * v[i - 1] / (2.0 * dx))
                if ii < n_int - 1:
                    add(row, (ii + 1) * L_max + (l - 2), +c_m * v[i + 1] / (2.0 * dx))
                add(row, ii * L_max + (l - 2), -c_m * (l - 1) * ir * v[i])
            if l < L_max:
                c_p = (l + 1) / (2.0 * l + 1.0)
                if ii > 0:
                    add(row, (ii - 1) * L_max + l, -c_p * v[i - 1] / (2.0 * dx))
                if ii < n_int - 1:
                    add(row, (ii + 1) * L_max + l, +c_p * v[i + 1] / (2.0 * dx))
                add(row, ii * L_max + l, +c_p * (l + 2) * ir * v[i])

    sol = solve_banded((bw, bw), ab, rhs)
    f1 = np.zeros(N)
    f1[1:-1] = sol[0::L_max]
    return f1


def solve_full_nonlocal_fp(T, b0, R_curv=None, W=45.0, N=181, L_max=4, rho_init=None,
                           v0=8.0, v1=1.0, rw=1.5, sw=0.5, D_R=1.0, sigma_s=1.5):
    x = np.linspace(-W, W, N)
    dx = x[1] - x[0]
    if rho_init is None:
        rv0, rl0 = (1.10, 2.25) if T <= 2.5 else (1.22, 2.00)
        rho0 = rv0 + (rl0 - rv0) * 0.5 * (1.0 + np.tanh(x / 4.0))
    else:
        rho0 = rho_init.copy()

    def eval_rho_eff(rho):
        rk = convolve_3d_spherical(rho, x, R_curv, sigma_s)
        rk2 = convolve_3d_spherical(rk * rk, x, R_curv, sigma_s)
        rkk = convolve_3d_spherical(rk, x, R_curv, sigma_s)
        return rk - b0 * (rk2 - rkk * rkk)

    rho_mid_pin = 0.5 * (rho0[0] + rho0[-1])

    def residual_lm(rho):
        reff = eval_rho_eff(rho)
        v = v_bar(reff, v0, v1, rw, sw)
        f1 = solve_fl_given_v_rho(rho, v, x, R_curv, T, D_R=D_R, L_max=L_max)
        drho = np.zeros(N)
        drho[1:-1] = (rho[2:] - rho[:-2]) / (2.0 * dx)
        Jr = v * f1 - T * drho
        return np.concatenate([
            Jr[1:-1],
            [rho[1] - rho[0], rho[-1] - rho[-2], 0.1 * (rho[N // 2] - rho_mid_pin)]
        ])

    sol = root(residual_lm, rho0, method="lm", options={"xtol": 1e-10, "ftol": 1e-10})
    rho = sol.x
    reff = eval_rho_eff(rho)
    max_res = float(np.max(np.abs(residual_lm(rho)[:-1])))
    return rho, reff, max_res


def main():
    results = []
    for T, b0s in [(3.0, [0.0, 4.0, 5.0, 5.5, 6.0]), (2.0, [0.0, 2.0, 3.0])]:
        prev = None
        for b0 in b0s:
            rho_p, reff_p, res_p = solve_full_nonlocal_fp(T, b0, R_curv=None, W=45.0, N=181, L_max=4, rho_init=prev)
            prev = rho_p
            rv, rl = float(rho_p[0]), float(rho_p[-1])
            drho = rl - rv
            rho_b, reff_b, res_b = solve_full_nonlocal_fp(T, b0, R_curv=+400.0, W=45.0, N=181, L_max=4, rho_init=rho_p)
            rho_d, reff_d, res_d = solve_full_nonlocal_fp(T, b0, R_curv=-400.0, W=45.0, N=181, L_max=4, rho_init=rho_p)
            R_dout_bub = 400.0 * float(rho_b[-1] - rl)
            R_dout_drop = 400.0 * float(rho_d[0] - rv)
            sigV = -0.5 * R_dout_bub * float(mu0p(rl, T)) * drho
            sigL = +0.5 * R_dout_drop * float(mu0p(rv, T)) * drho
            sigCW = 0.5 * (sigV + sigL)
            rec = {
                "T": T, "b0": b0, "N": 181, "L_max": 4, "R": 400.0,
                "rv": rv, "rl": rl,
                "R_dout_bub": R_dout_bub, "R_dout_drop": R_dout_drop,
                "sigV_FP": sigV, "sigL_FP": sigL, "sigCW_FP": sigCW,
                "min_rho_eff": float(np.min(reff_p)),
                "min_drho": float(np.min(np.diff(rho_p))),
                "res_planar": res_p, "res_bub": res_b, "res_drop": res_d,
            }
            results.append(rec)
            print(f"T={T:.1f} b0={b0:4.1f}: rv={rv:.5f} rl={rl:.5f} sigV={sigV:+.5f} sigL={sigL:+.5f} sigCW={sigCW:+.5f} minReff={rec['min_rho_eff']:+.5f} res=({res_p:.1e},{res_b:.1e})")

    # Convergence check at T=3.0, b0=5.0 for L_max=6
    rho_p6, reff_p6, res_p6 = solve_full_nonlocal_fp(3.0, 5.0, R_curv=None, W=45.0, N=181, L_max=6)
    rv6, rl6 = float(rho_p6[0]), float(rho_p6[-1])
    rho_b6, _, res_b6 = solve_full_nonlocal_fp(3.0, 5.0, R_curv=+400.0, W=45.0, N=181, L_max=6, rho_init=rho_p6)
    rho_d6, _, res_d6 = solve_full_nonlocal_fp(3.0, 5.0, R_curv=-400.0, W=45.0, N=181, L_max=6, rho_init=rho_p6)
    sigV6 = -0.5 * 400.0 * float(rho_b6[-1] - rl6) * float(mu0p(rl6, 3.0)) * (rl6 - rv6)
    sigL6 = +0.5 * 400.0 * float(rho_d6[0] - rv6) * float(mu0p(rv6, 3.0)) * (rl6 - rv6)
    conv_L6 = {
        "T": 3.0, "b0": 5.0, "N": 181, "L_max": 6, "R": 400.0,
        "rv": rv6, "rl": rl6,
        "sigV_FP": sigV6, "sigL_FP": sigL6, "sigCW_FP": 0.5 * (sigV6 + sigL6),
        "min_rho_eff": float(np.min(reff_p6)),
        "res_planar": res_p6, "res_bub": res_b6, "res_drop": res_d6,
    }
    print(f"L_max=6 check (T=3.0, b0=5.0): sigV={sigV6:+.5f} sigL={sigL6:+.5f} sigCW={conv_L6['sigCW_FP']:+.5f} minReff={conv_L6['min_rho_eff']:+.5f}")

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "nonlocal_fp_check.json")
    with open(out_path, "w") as f:
        json.dump({"scan_L4": results, "check_L6": conv_L6}, f, indent=2)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
