#!/usr/bin/env python3
"""
Closed-center 3D spherical bubble verification of the full untruncated nonlocal
1-body Fokker-Planck equation on r in [0, R + 45] (including exact r=0 regularity
and exact 3D spherical Gaussian image term exp(-(r+r')^2/(2*sigma_s^2))).

Tests finite-radius closed 3D vapor bubbles R in {25, 40, 60, 100} at:
  - (T=3.0, b0=0.0): normal Ostwald ordering rho_out(25) < rho_out(40) < rho_out(60) < rho_out(100) < rho_L
  - (T=3.0, b0=5.0): reverse Ostwald ordering rho_out(40) > rho_out(60) > rho_out(100) > rho_L
                     with positive finite-curvature turnover below R* ~ 40
  - (T=2.0, b0=3.0): strict reverse Ostwald ordering rho_out(25) > rho_out(40) > rho_out(60) > rho_out(100) > rho_L

Writes closed_bubble_fp_check.json in the script's directory.
"""
import json
import os
import numpy as np
from scipy.linalg import solve_banded
from scipy.optimize import root

from full_nonlocal_fp_3d import mu0p, solve_full_nonlocal_fp, v_bar


def convolve_3d_closed_sphere(f, r, sigma_s):
    """Exact 3D isotropic Gaussian convolution on cell centers r_j = (j + 0.5)*dr
    with odd extension of r*f across r=0 (exact image term) and constant bulk at r > R_max."""
    dr = r[1] - r[0]
    hw = int(np.ceil(6.0 * sigma_s / dr))
    u = np.arange(-hw, hw + 1) * dr
    ker = np.exp(-0.5 * (u / sigma_s) ** 2)
    ker /= np.sum(ker)
    g = r * f
    g_left = -g[hw - 1::-1]
    r_right = r[-1] + np.arange(1, hw + 1) * dr
    g_right = r_right * f[-1]
    g_pad = np.concatenate([g_left, g, g_right])
    return np.convolve(g_pad, ker, mode="valid") / r


def solve_fl_closed_sphere(rho, v, r, T, D_R=1.0, L_max=4):
    """Stationary spherical Legendre hierarchy f_1..f_{L_max} on r_i = (i + 0.5)*dr
    with exact parity f_l(-dr/2) = (-1)^l f_l(+dr/2) at r=0 and f_l(R_max)=0."""
    N = len(r)
    dr = r[1] - r[0]
    inv_r = 1.0 / r
    vr = v * rho
    vr_pad = np.concatenate([[vr[0]], vr, [vr[-1]]])
    dvr = (vr_pad[2:] - vr_pad[:-2]) / (2.0 * dr)

    n_int = N - 1
    M = n_int * L_max
    bw = L_max + 1
    ab = np.zeros((2 * bw + 1, M))
    rhs = np.zeros(M)
    ii = np.arange(n_int)
    ir = inv_r[:n_int]
    v_pad = np.concatenate([[v[0]], v, [v[-1]]])
    vm, v0, vp = v_pad[:n_int], v[:n_int], v_pad[2:n_int + 2]
    inv_dr2 = 1.0 / (dr * dr)
    inv_2dr = 1.0 / (2.0 * dr)

    for l in range(1, L_max + 1):
        rows = ii * L_max + (l - 1)
        ll1 = l * (l + 1)
        par = -1.0 if (l % 2 == 1) else +1.0
        diag = ll1 * D_R + T * (2.0 * inv_dr2 + ll1 * ir * ir)
        diag[0] += -T * (inv_dr2 - ir[0] / dr) * par
        ab[bw, rows] += diag
        ab[bw + L_max, rows[1:] - L_max] += -T * (inv_dr2 - ir[1:] / dr)
        ab[bw - L_max, rows[:-1] + L_max] += -T * (inv_dr2 + ir[:-1] / dr)

        c_m = l / (2.0 * l + 1.0)
        if l == 1:
            rhs[rows] -= c_m * dvr[:n_int]
        else:
            par_m = -1.0 if ((l - 1) % 2 == 1) else +1.0
            ab[bw + 1, rows - 1] += -c_m * (l - 1) * ir * v0
            ab[bw + 1, rows[0] - 1] += -c_m * vm[0] * inv_2dr * par_m
            ab[bw + L_max + 1, rows[1:] - L_max - 1] += -c_m * vm[1:] * inv_2dr
            ab[bw - L_max + 1, rows[:-1] + L_max - 1] += +c_m * vp[:-1] * inv_2dr

        if l < L_max:
            c_p = (l + 1) / (2.0 * l + 1.0)
            par_p = -1.0 if ((l + 1) % 2 == 1) else +1.0
            ab[bw - 1, rows + 1] += +c_p * (l + 2) * ir * v0
            ab[bw - 1, rows[0] + 1] += -c_p * vm[0] * inv_2dr * par_p
            ab[bw + L_max - 1, rows[1:] - L_max + 1] += -c_p * vm[1:] * inv_2dr
            ab[bw - L_max - 1, rows[:-1] + L_max + 1] += +c_p * vp[:-1] * inv_2dr

    sol = solve_banded((bw, bw), ab, rhs)
    f1 = np.zeros(N)
    f1[:n_int] = sol[0::L_max]
    return f1


def solve_closed_bubble(T, b0, R_bub, dr=0.5, pad_out=45.0, L_max=4, sigma_s=1.5):
    R_max = R_bub + pad_out
    N = int(round(R_max / dr))
    r = (np.arange(N) + 0.5) * dr
    rv0, rl0 = (1.20, 2.38) if T <= 2.5 else (1.28, 2.04)
    rho0 = rv0 + (rl0 - rv0) * 0.5 * (1.0 + np.tanh((r - R_bub) / 4.0))
    i_pin = int(np.argmin(np.abs(r - R_bub)))
    rpin = 0.5 * (rv0 + rl0)

    def eval_reff(rho):
        rk = convolve_3d_closed_sphere(rho, r, sigma_s)
        rk2 = convolve_3d_closed_sphere(rk * rk, r, sigma_s)
        rkk = convolve_3d_closed_sphere(rk, r, sigma_s)
        return rk - b0 * (rk2 - rkk * rkk)

    def res_fn(rho):
        reff = eval_reff(rho)
        v = v_bar(reff)
        f1 = solve_fl_closed_sphere(rho, v, r, T, L_max=L_max)
        rho_pad = np.concatenate([[rho[0]], rho, [rho[-1]]])
        drho = (rho_pad[2:] - rho_pad[:-2]) / (2.0 * dr)
        Jr = v * f1 - T * drho
        return np.concatenate([Jr[:-1], [rho[-1] - rho[-2], 0.1 * (rho[i_pin] - rpin)]])

    sol = root(res_fn, rho0, method="lm", options={"xtol": 1e-11, "ftol": 1e-11})
    rho = sol.x
    reff = eval_reff(rho)
    max_res = float(np.max(np.abs(res_fn(rho)[:-1])))
    return r, rho, reff, max_res


def main():
    r_test = (np.arange(100) + 0.5) * 0.5
    const_err = float(np.max(np.abs(convolve_3d_closed_sphere(np.ones_like(r_test), r_test, 1.5) - 1.0)))
    print(f"Closed-sphere 3D Gaussian constant check: max|K*1 - 1| = {const_err:.2e}")

    cases = []
    for T, b0 in [(3.0, 0.0), (3.0, 5.0), (2.0, 3.0)]:
        rp, _, res_p = solve_full_nonlocal_fp(T, b0, R_curv=None, W=45.0, N=181, L_max=4)
        rv_p, rl_p = float(rp[0]), float(rp[-1])
        drho_p = rl_p - rv_p
        rows = []
        print(f"\n=== CLOSED 3D BUBBLES r in [0, R+45]: T={T:.1f}, b0={b0:.1f} (planar rv={rv_p:.6f}, rl={rl_p:.6f}) ===")
        for R_bub in [25.0, 40.0, 60.0, 100.0]:
            r, rho, reff, res = solve_closed_bubble(T, b0, R_bub, dr=0.5, pad_out=45.0, L_max=4)
            dout = float(rho[-1] - rl_p)
            sigV_R = -0.5 * R_bub * dout * float(mu0p(rl_p, T)) * drho_p
            rec = {
                "R": R_bub, "N": len(r), "rho_center": float(rho[0]), "rho_out": float(rho[-1]),
                "delta_out": dout, "R_delta_out": R_bub * dout, "sigV_eff_R": sigV_R,
                "min_rho_eff": float(np.min(reff)), "min_drho": float(np.min(np.diff(rho))),
                "max_res": res,
            }
            rows.append(rec)
            print(
                f"  R={R_bub:5.1f}: rho(0)={rec['rho_center']:.6f} rho_out={rec['rho_out']:.6f} "
                f"dout={dout:+.5e} R*dout={rec['R_delta_out']:+.5f} sigV(R)={sigV_R:+.5f} "
                f"minReff={rec['min_rho_eff']:.5f} res={res:.1e}"
            )
        cases.append({"T": T, "b0": b0, "planar_rv": rv_p, "planar_rl": rl_p, "planar_res": res_p, "bubbles": rows})

    conv_dr025 = []
    print("\n=== GRID CONVERGENCE CHECK AT R=40, dr=0.25 ===")
    for T, b0 in [(3.0, 5.0), (2.0, 3.0)]:
        rp, _, _ = solve_full_nonlocal_fp(T, b0, R_curv=None, W=45.0, N=361, L_max=4)
        rl_p = float(rp[-1])
        r, rho, reff, res = solve_closed_bubble(T, b0, 40.0, dr=0.25, pad_out=45.0, L_max=4)
        dout = float(rho[-1] - rl_p)
        conv_dr025.append({
            "T": T, "b0": b0, "R": 40.0, "dr": 0.25, "N": len(r),
            "rho_center": float(rho[0]), "planar_rl": rl_p, "delta_out": dout,
            "R_delta_out": 40.0 * dout, "min_rho_eff": float(np.min(reff)), "max_res": res,
        })
        print(f"  T={T:.1f} b0={b0:.1f} R=40 dr=0.25: dout={dout:+.6e} R*dout={40.0*dout:+.5f} minReff={np.min(reff):.5f} res={res:.1e}")

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "closed_bubble_fp_check.json")
    with open(out_path, "w") as f:
        json.dump({"const_kernel_err": const_err, "cases": cases, "convergence_dr025": conv_dr025}, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
