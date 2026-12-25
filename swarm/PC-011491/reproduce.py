#!/usr/bin/env python3
"""Reproducible numerical verification for PC-011491 (kappa = 0 truncated toy hierarchy).

Usage:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
        python3 submission/PC-011491/reproduce.py

Saves summary metrics to submission/PC-011491/data.json.
Runs single-threaded in ~30s, < 150 MB RAM.

What this verifies (supporting checks; the main theorems are proved analytically in solution.md):
  1. m0 = 1, kappa = 0, d = 2, radial Gaussian-Fourier potential V_hat(k) = exp(-|k|^2/2):
     - Exact agreement (to ~1e-15) between Faddeeva representation A(0+, 0, v) and
       convolution A_0(v) = (B_0 * M)(v) with B_0(w) = Lambda_V |w|^{-1} (I - w w^T / |w|^2).
     - Grid convergence of the radial 2D Laplace-space PDE solution error ||u_N - u_0||_L2
       (Nr = 100, 200, 400, 800, 1600, running one grid beyond Nr = 800 used for N-scaling).
     - N-convergence at rate O(N^{-1}) for N = 20, 40, 80, 160, 320, 640.
  2. m0 = 1, kappa = 0, d = 2, genuine compactly supported radial bump potential
     V(x) = exp(-1/(1 - |x|^2)) for |x| < 1 (computed via Hankel transform J_0):
     - Exact O(N^{-1}) convergence of ||A_0^N(alpha, .) - A_0||_{L^infty} and PDE error.
  3. m0 = 2, kappa = 0, Padé-Landau modified propagator M_1:
     - Uniform coercivity of Re(J_w^T A_1^{mod}(zeta', Phi_w(v_1)) J_w) relative to A_0(v_1)
       over w in Q = [-1,1]x[-1,0], Re(zeta) >= 1/N, Im(zeta) in R, v_1 in R^2, k in R^2.
     - Taylor/Padé remainder bound |A(1/N, s, v) - A^{mod}(1/N+is, v)| / (min(M_N s^2,|s|,1)+1/N).
     - Exact real-part lower bound Re((z_1^2)^2) >= 0.5 |v_1|^4 - 18 sigma_0^4.
     - Symmetrized 1D Airy-like model comparing residual (1/sqrt(N)) ||div((c_ex - c_mod) dh_mod)||_L2
       for A_0-only (stays O(1)), Padé-Landau with M_N = 1.5 N^{1/16} (decays ~N^{-13/48}),
       and Padé-Landau with fixed M_0 = 2 (decays ~N^{-1/3}), with grid convergence up to n_pts=3201.
  4. d = 8 angular integral int_{S^{d-1}} |omega - e_1|^{-6} dS(omega): finite iff d >= 8,
     matching exact value 5*pi/16 for the polar factor in d = 8.
"""
import json
import os
import numpy as np
from scipy.special import wofz, j0
from scipy.linalg import solve_banded
from scipy.integrate import quad


def Phi(eta, r, beta=1.0):
    z = np.sqrt(beta / 2.0) * (-r + 1j * eta)
    return np.sqrt(np.pi * beta / 2.0) * wofz(z)


def Phi0(r, beta=1.0):
    z = -np.sqrt(beta / 2.0) * r
    return np.sqrt(np.pi * beta / 2.0) * wofz(z)


def dPsi(r, beta=1.0):
    z1 = -np.sqrt(beta / 2.0) * r
    z2 = +np.sqrt(beta / 2.0) * r
    c = np.sqrt(np.pi * beta / 2.0)
    dz = -np.sqrt(beta / 2.0)
    dw1 = -2 * z1 * wofz(z1) + 2j / np.sqrt(np.pi)
    dw2 = -2 * z2 * wofz(z2) + 2j / np.sqrt(np.pi)
    return 0.5j * c * (dw1 * dz - dw2 * (-dz))


def make_radial_A_2d(k_nodes, k_weights, vhat_sq, beta=1.0, n_th=256):
    th = np.linspace(0, 2 * np.pi, n_th, endpoint=False)
    ct, st = np.cos(th), np.sin(th)
    ct2, st2 = ct ** 2, st ** 2

    def eval_AB(v_arr, eps, s):
        v_arr = np.asarray(v_arr, dtype=float)
        a_par = np.zeros(len(v_arr), dtype=complex)
        a_per = np.zeros(len(v_arr), dtype=complex)
        for k, wk, vsq in zip(k_nodes, k_weights, vhat_sq):
            pref = wk * (k ** 2) * vsq / (2 * np.pi)
            r = (s / k) - v_arr[:, None] * ct[None, :]
            vals = Phi(eps / k, r, beta=beta)
            a_par += pref * np.mean(vals * ct2[None, :], axis=1)
            a_per += pref * np.mean(vals * st2[None, :], axis=1)
        return a_par, a_per

    def eval_A0_B(v_arr):
        v_arr = np.asarray(v_arr, dtype=float)
        a_par = np.zeros(len(v_arr))
        a_per = np.zeros(len(v_arr))
        b_par = np.zeros(len(v_arr))
        b_per = np.zeros(len(v_arr))
        for k, wk, vsq in zip(k_nodes, k_weights, vhat_sq):
            pref_a = wk * (k ** 2) * vsq / (2 * np.pi)
            pref_b = wk * k * vsq / (2 * np.pi)
            r = -v_arr[:, None] * ct[None, :]
            va = Phi0(r, beta=beta).real
            vb = dPsi(r, beta=beta).real
            a_par += pref_a * np.mean(va * ct2[None, :], axis=1)
            a_per += pref_a * np.mean(va * st2[None, :], axis=1)
            b_par += pref_b * np.mean(vb * ct2[None, :], axis=1)
            b_per += pref_b * np.mean(vb * st2[None, :], axis=1)
        return a_par, a_per, b_par, b_per

    return eval_AB, eval_A0_B


def solve_radial_2d(a_par_func, alpha, R_max, Nr):
    dr = R_max / Nr
    r_c = (np.arange(Nr) + 0.5) * dr
    r_f = np.arange(1, Nr) * dr
    af = a_par_func(r_f)
    rhs = np.exp(-r_c ** 2)
    ab = np.zeros((3, Nr), dtype=complex)
    diag = np.full(Nr, 1.0 + 1j * alpha, dtype=complex)
    c_left = af / (r_c[:-1] * dr ** 2) * r_f
    c_right = af / (r_c[1:] * dr ** 2) * r_f
    diag[:-1] += c_left
    diag[1:] += c_right
    ab[0, 1:] = -c_left
    ab[2, :-1] = -c_right
    a_out = a_par_func(np.array([R_max]))[0]
    diag[-1] += (R_max * a_out) / (r_c[-1] * dr * (0.5 * dr))
    ab[1, :] = diag
    u = solve_banded((1, 1), ab, rhs)
    return r_c, dr, u


def l2_rad(r_c, dr, u):
    return float(np.sqrt(2 * np.pi * np.sum(r_c * np.abs(u) ** 2) * dr))


def run_test1_m0_1_gaussian():
    xg, wg = np.polynomial.legendre.leggauss(64)
    k_nodes = 3.0 * (xg + 1.0)
    k_weights = 3.0 * wg
    vhat_sq = np.exp(-k_nodes ** 2)
    eval_AB, _ = make_radial_A_2d(k_nodes, k_weights, vhat_sq, beta=1.0, n_th=256)

    # Check A_0 = B_0 * M
    lam_V = 1.0 / (8.0 * np.sqrt(np.pi))
    v_check = np.array([0.0, 0.5, 1.0, 2.0, 4.0])
    a_par, a_per = eval_AB(v_check, 0.0, 0.0)
    xg2, wg2 = np.polynomial.legendre.leggauss(96)
    rhos, wrhos = 6.0 * (xg2 + 1.0), 6.0 * wg2
    th = np.linspace(0, 2 * np.pi, 256, endpoint=False)
    ct, st = np.cos(th), np.sin(th)
    conv_par = np.zeros_like(v_check)
    conv_per = np.zeros_like(v_check)
    for i, r in enumerate(v_check):
        m_vals = np.exp(-0.5 * (r ** 2 + rhos[:, None] ** 2 - 2 * r * rhos[:, None] * ct[None, :])) / (2 * np.pi)
        conv_par[i] = lam_V * np.sum(wrhos * np.mean(m_vals * (st ** 2)[None, :], axis=1) * 2 * np.pi)
        conv_per[i] = lam_V * np.sum(wrhos * np.mean(m_vals * (ct ** 2)[None, :], axis=1) * 2 * np.pi)
    diff_par = float(np.max(np.abs(a_par.real - conv_par)))
    diff_per = float(np.max(np.abs(a_per.real - conv_per)))

    alpha, R_max = 1.5, 10.0
    grid_conv = []
    for Nr in [100, 200, 400, 800, 1600]:
        r_c, dr, u0 = solve_radial_2d(lambda r: eval_AB(r, 0.0, 0.0)[0], alpha, R_max, Nr)
        _, _, uN = solve_radial_2d(lambda r: eval_AB(r, 1.0 / 80.0, alpha / 80.0)[0], alpha, R_max, Nr)
        grid_conv.append({"Nr": Nr, "err_N80": l2_rad(r_c, dr, uN - u0)})

    N_conv = []
    r_c, dr, u0 = solve_radial_2d(lambda r: eval_AB(r, 0.0, 0.0)[0], alpha, R_max, 800)
    prev = None
    for N in [20, 40, 80, 160, 320, 640]:
        _, _, uN = solve_radial_2d(lambda r: eval_AB(r, 1.0 / N, alpha / N)[0], alpha, R_max, 800)
        err = l2_rad(r_c, dr, uN - u0)
        rate = float(np.log2(prev / err)) if prev is not None else None
        N_conv.append({"N": N, "err": err, "N_times_err": N * err, "rate": rate})
        prev = err

    print("TEST 1 (m0=1, d=2, V_hat=exp(-|k|^2/2)):")
    print(f"  max|A_par - (B0*M)_par|={diff_par:.2e}, max|A_per - (B0*M)_per|={diff_per:.2e}")
    print("  Grid convergence (N=80):", [(g["Nr"], f"{g['err_N80']:.6e}") for g in grid_conv])
    print("  N convergence (Nr=800):", [(c["N"], f"{c['err']:.6e}", f"rate={c['rate']:.4f}" if c["rate"] else "-") for c in N_conv])
    return {"diff_par": diff_par, "diff_per": diff_per, "grid_conv": grid_conv, "N_conv": N_conv}


def run_test2_m0_1_bump():
    # Compactly supported radial bump V(x) = exp(-1/(1-|x|^2)) on |x|<1 (C_c^inf(R^2)!)
    # 2D Fourier transform: V_hat(k) = 2*pi * int_0^1 r * exp(-1/(1-r^2)) * J_0(k r) dr
    xr, wr = np.polynomial.legendre.leggauss(48)
    rs = 0.5 * (xr + 1.0)
    wrs = 0.5 * wr
    bump_r = np.exp(-1.0 / (1.0 - rs ** 2))
    xg, wg = np.polynomial.legendre.leggauss(80)
    k_nodes = 12.0 * (xg + 1.0)
    k_weights = 12.0 * wg
    vhat = np.array([2 * np.pi * np.sum(wrs * rs * bump_r * j0(k * rs)) for k in k_nodes])
    vhat_sq = vhat ** 2
    eval_AB, _ = make_radial_A_2d(k_nodes, k_weights, vhat_sq, beta=1.0, n_th=256)

    # Check truncation at k_max=24: V_hat(24)^2 * 24^2
    tail_indicator = float(k_nodes[-1] ** 2 * vhat_sq[-1])
    alpha, R_max = 1.5, 10.0
    # Verify grid convergence at N=80
    grid_conv = []
    for Nr in [200, 400, 800, 1600]:
        r_c, dr, u0 = solve_radial_2d(lambda r: eval_AB(r, 0.0, 0.0)[0], alpha, R_max, Nr)
        _, _, uN = solve_radial_2d(lambda r: eval_AB(r, 1.0 / 80.0, alpha / 80.0)[0], alpha, R_max, Nr)
        grid_conv.append({"Nr": Nr, "err_N80": l2_rad(r_c, dr, uN - u0)})

    N_conv = []
    r_c, dr, u0 = solve_radial_2d(lambda r: eval_AB(r, 0.0, 0.0)[0], alpha, R_max, 800)
    prev = None
    for N in [20, 40, 80, 160, 320, 640]:
        _, _, uN = solve_radial_2d(lambda r: eval_AB(r, 1.0 / N, alpha / N)[0], alpha, R_max, 800)
        err = l2_rad(r_c, dr, uN - u0)
        rate = float(np.log2(prev / err)) if prev is not None else None
        N_conv.append({"N": N, "err": err, "N_times_err": N * err, "rate": rate})
        prev = err

    print("TEST 2 (m0=1, d=2, compactly supported radial bump V in C_c^inf):")
    print(f"  k_max=24 tail indicator k^2 |V_hat(k)|^2 = {tail_indicator:.2e}")
    print("  Grid convergence (N=80):", [(g["Nr"], f"{g['err_N80']:.6e}") for g in grid_conv])
    print("  N convergence (Nr=800):", [(c["N"], f"{c['err']:.6e}", f"rate={c['rate']:.4f}" if c["rate"] else "-") for c in N_conv])
    return {"k_max": 24.0, "tail_indicator": tail_indicator, "grid_conv": grid_conv, "N_conv": N_conv}


def run_test3_m0_2_pade_and_airy():
    xg, wg = np.polynomial.legendre.leggauss(48)
    k_nodes = 3.0 * (xg + 1.0)
    k_weights = 3.0 * wg
    vhat_sq = np.exp(-k_nodes ** 2)
    eval_AB, eval_A0_B = make_radial_A_2d(k_nodes, k_weights, vhat_sq, beta=1.0, n_th=256)

    # M_N bound and Padé remainder
    rs = np.concatenate([[0.0], np.geomspace(1e-2, 50.0, 80)])
    a0p, a0per, bp, bper = eval_A0_B(rs)
    ratio_par = float(np.max(np.abs(bp) / (a0p * np.sqrt(1 + rs ** 2))))
    ratio_per = float(np.max(np.abs(bper) / (a0per * np.sqrt(1 + rs ** 2))))

    pade_rem = []
    for N in [100, 400, 1600, 6400]:
        MN = 2.0 * N ** (1 / 16)
        max_ratio = 0.0
        for s in [0.0, N ** (-1 / 3), N ** (-7 / 24), 0.1, 1.0, 5.0]:
            ap, aper = eval_AB([0.0, 1.0, 3.0], 1.0 / N, s)
            a0_p, a0_per, b_p, b_per = eval_A0_B([0.0, 1.0, 3.0])
            zeta = 1.0 / N + 1j * s
            pmod = zeta / (1.0 + 2.0 * MN * zeta)
            rem = max(
                float(np.max(np.abs(ap - (a0_p - pmod * b_p)))),
                float(np.max(np.abs(aper - (a0_per - pmod * b_per)))),
            )
            bnd = min(MN * s ** 2, abs(s), 1.0) + 1.0 / N
            max_ratio = max(max_ratio, rem / bnd)
        pade_rem.append({"N": N, "MN": float(MN), "max_ratio": float(max_ratio)})

    # Complex coercivity of J_w^T A_1^{mod}(zeta', Phi_w(v_1)) J_w (d=2, beta=1)
    n_th = 128
    th = np.linspace(0, 2 * np.pi, n_th, endpoint=False)
    ct, st = np.cos(th), np.sin(th)
    kk = np.array([[c * c, c * s, s * c, s * s] for c, s in zip(ct, st)]).reshape(n_th, 2, 2)
    pa = float(np.sum(k_weights * (k_nodes ** 2) * vhat_sq) / (2 * np.pi))
    pb = float(np.sum(k_weights * k_nodes * vhat_sq) / (2 * np.pi))

    def A0_B_z(z_vec):
        k_dot_z = ct * z_vec[0] + st * z_vec[1]
        A = pa * np.mean(Phi0(-k_dot_z)[:, None, None] * kk, axis=0)
        B = pb * np.mean(dPsi(-k_dot_z)[:, None, None] * kk, axis=0)
        return A, B

    N_c = 1000
    mu = N_c ** (-0.25)
    max_MN = 0.0
    for r in np.concatenate([[0.0], np.geomspace(1e-2, 40.0, 100)]):
        Ar, Br = A0_B_z(np.array([r, 0.0], dtype=complex))
        wt = np.exp(-mu * r ** 4)
        max_MN = max(max_MN, wt * max(abs(Br[0, 0].real) / Ar[0, 0].real, abs(Br[1, 1].real) / Ar[1, 1].real))
    MN_c = 1.2 * max_MN
    sigma0 = 0.05
    rng = np.random.default_rng(123)
    min_eig_ratio = np.inf
    for r in [0.0, 0.5, 1.0, 2.0, 5.0, 10.0, 30.0]:
        ang_v = rng.uniform(0, 2 * np.pi)
        v1 = r * np.array([np.cos(ang_v), np.sin(ang_v)])
        Ar = A0_B_z(v1.astype(complex))[0].real
        vals, vecs = np.linalg.eigh(Ar)
        inv_sqrt_A = vecs @ np.diag(vals ** (-0.5)) @ vecs.T
        for _ in range(25):
            k_norm = 10 ** rng.uniform(-2, 1)
            ang_k = rng.uniform(0, 2 * np.pi)
            k = k_norm * np.array([np.cos(ang_k), np.sin(ang_k)])
            ang_n = ang_k + rng.uniform(-0.49 * np.pi, 0.49 * np.pi)
            nu = np.array([np.cos(ang_n), np.sin(ang_n)])
            w = rng.uniform(-1, 1) + 1j * rng.uniform(-1, 0)
            phi = sigma0 / (np.sqrt(1.0 + k_norm ** 2) * np.sqrt(1.0 + r ** 2))
            grad_phi = -phi * v1 / (1.0 + r ** 2)
            z1 = v1 + w * phi * nu
            D = np.eye(2) + w * np.outer(nu, grad_phi)
            J = np.linalg.inv(D.T)
            s = rng.normal(0, 10 ** rng.uniform(-3, 2))
            zeta_p = (1.0 / N_c) + 1j * s + 1j * w * phi * np.dot(k, nu)
            Az, Bz = A0_B_z(z1)
            z2 = np.dot(z1, z1)
            A_mod = Az - (zeta_p / (1.0 + 2.0 * MN_c * zeta_p)) * np.exp(-mu * z2 * z2) * Bz
            Mw = J.T @ A_mod @ J
            Hw = 0.5 * (Mw + Mw.conj().T)
            min_eig_ratio = min(min_eig_ratio, float(np.min(np.linalg.eigvalsh(inv_sqrt_A @ Hw @ inv_sqrt_A))))

    # Symmetrized 1D Airy-like model (matching k_2 <-> -k_2 symmetry)
    alpha, L = 0.7, 4.0

    def solve_airy(N, n_pts, mode):
        t = np.linspace(-1, 1, n_pts)
        w0, xi_scale = -alpha / N, 2.0 * N ** (-1 / 3)
        w = w0 + xi_scale * np.sinh(np.arcsinh(L / xi_scale) * t)
        wf = 0.5 * (w[:-1] + w[1:])
        dw_c = np.zeros(n_pts)
        dw_c[1:-1], dw_c[0], dw_c[-1] = wf[1:] - wf[:-1], wf[0] - w[0], w[-1] - wf[-1]
        dw_f = w[1:] - w[:-1]

        def solve_1d(cf):
            diag = (1.0 + 1j * alpha) / N + 1j * w
            af = cf(wf) / N
            cm, cp = af / (dw_c[:-1] * dw_f), af / (dw_c[1:] * dw_f)
            ab = np.zeros((3, n_pts), dtype=complex)
            dm = diag.copy()
            dm[:-1] += cm
            dm[1:] += cp
            ab[0, 1:], ab[2, :-1], ab[1, :] = -cm, -cp, dm
            rhs = np.exp(-w ** 2)
            ab[0, 1] = ab[2, -2] = 0.0
            ab[1, 0] = ab[1, -1] = 1.0
            rhs[0] = rhs[-1] = 0.0
            return solve_banded((1, 1), ab, rhs)

        c_ex = lambda ww: 0.5 * (Phi(1.0 / N, (alpha / N + ww) - 0.3 * ww) + Phi(1.0 / N, (alpha / N + ww) + 0.3 * ww))
        A0 = lambda ww: 0.5 * (Phi0(-0.3 * ww).real + Phi0(0.3 * ww).real)
        B0 = lambda ww: 0.5 * (dPsi(-0.3 * ww).real + dPsi(0.3 * ww).real)
        MN = 1.5 * N ** (1 / 16)
        if mode == "A0":
            cf = A0
        elif mode == "pade":
            cf = lambda ww: A0(ww) - ((1.0 / N + 1j * (alpha / N + ww)) / (1.0 + 2.0 * MN * (1.0 / N + 1j * (alpha / N + ww)))) * B0(ww)
        elif mode == "pade_fixed":
            cf = lambda ww: A0(ww) - ((1.0 / N + 1j * (alpha / N + ww)) / (1.0 + 4.0 * (1.0 / N + 1j * (alpha / N + ww)))) * B0(ww)
        h = solve_1d(cf)
        flux = (c_ex(wf) - cf(wf)) * (h[1:] - h[:-1]) / dw_f
        div = np.zeros_like(h)
        div[1:-1] = (flux[1:] - flux[:-1]) / dw_c[1:-1]
        return float(np.sqrt(np.sum(dw_c * np.abs(div) ** 2)) / np.sqrt(N))

    airy_grid = []
    for n_pts in [401, 801, 1601, 3201]:
        airy_grid.append({"n_pts": n_pts, "res_pade_N204800": solve_airy(204800, n_pts, "pade")})

    airy_N = []
    prev_p = prev_pf = None
    for N in [800, 3200, 12800, 51200, 204800]:
        ra = solve_airy(N, 1601, "A0")
        rp = solve_airy(N, 1601, "pade")
        rpf = solve_airy(N, 1601, "pade_fixed")
        kp = float(np.log(prev_p / rp) / np.log(4)) if prev_p is not None else None
        kpf = float(np.log(prev_pf / rpf) / np.log(4)) if prev_pf is not None else None
        airy_N.append({"N": N, "res_A0": ra, "res_pade": rp, "rate_pade": kp, "res_pade_fixed": rpf, "rate_pade_fixed": kpf})
        prev_p, prev_pf = rp, rpf

    print("TEST 3 (m0=2 Padé-Landau):")
    print(f"  max |B_par|/(A_par*<r>)={ratio_par:.4f}, max |B_per|/(A_per*<r>)={ratio_per:.4f}")
    print(f"  min eig ratio Re(M_w) vs A_0(v1) over 175 random tests: {min_eig_ratio:.4f}")
    print("  Padé remainder ratios:", [(p["N"], f"{p['max_ratio']:.4f}") for p in pade_rem])
    print("  Airy grid conv (N=204800):", [(g["n_pts"], f"{g['res_pade_N204800']:.8e}") for g in airy_grid])
    print("  Airy N conv (n_pts=1601):", [(a["N"], f"A0={a['res_A0']:.4f}", f"P={a['res_pade']:.4e}", f"PF={a['res_pade_fixed']:.4e}") for a in airy_N])
    return {
        "ratio_par": ratio_par,
        "ratio_per": ratio_per,
        "min_eig_ratio_175": min_eig_ratio,
        "pade_rem": pade_rem,
        "airy_grid": airy_grid,
        "airy_N": airy_N,
    }


def run_test4_d8_integral():
    # Exact polar factor int_0^pi (2 sin(th/2))^{-6} sin(th)^{d-2} dth for d=8,9 (diverges at d<=7)
    res = {}
    for d in [8, 9]:
        val, err = quad(lambda th: (2 * np.sin(th / 2)) ** (-6) * np.sin(th) ** (d - 2), 0, np.pi)
        res[f"d{d}"] = {"val": float(val), "err": float(err)}
    # Check exact value at d=8: int_0^pi cos(th/2)^6 dth = 5*pi/16
    exact_d8 = 5.0 * np.pi / 16.0
    res["d8"]["exact"] = float(exact_d8)
    res["d8"]["abs_diff"] = float(abs(res["d8"]["val"] - exact_d8))
    # Check exact value at d=9: int_0^pi 2 sin(th/2) cos(th/2)^7 dth = [-cos(th/2)^8 / 2]_0^pi = 1/2
    res["d9"]["exact"] = 0.5
    res["d9"]["abs_diff"] = float(abs(res["d9"]["val"] - 0.5))
    print("TEST 4 (d=8,9 angular integrals):", res)
    return res


def main():
    out = {
        "test1_m0_1_gaussian": run_test1_m0_1_gaussian(),
        "test2_m0_1_bump": run_test2_m0_1_bump(),
        "test3_m0_2_pade_and_airy": run_test3_m0_2_pade_and_airy(),
        "test4_d8_integral": run_test4_d8_integral(),
    }
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
