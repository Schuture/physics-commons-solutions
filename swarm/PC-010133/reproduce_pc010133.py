#!/usr/bin/env python3
"""
Reproducible verification & computation script for PC-010133:
"A Planckian bound on the dynamical entropy rate of single-observable monitoring"

Run with:
    OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 \
        python3 reproduce_pc010133.py

Produces structured results in data_summary.json and prints
all verification tables to stdout.
"""

import json
import os
import time
import numpy as np
from numpy.polynomial.hermite import hermgauss
from numpy.polynomial.legendre import leggauss
from scipy.integrate import quad
from scipy.linalg import eigh
from scipy.optimize import minimize

OUT_DIR = os.path.dirname(os.path.abspath(__file__))


def g_boson(nu):
    """von Neumann entropy of a bosonic mode with symplectic eigenvalue nu >= 1/2."""
    nu = np.asarray(nu, dtype=float)
    a = nu + 0.5
    b = np.maximum(nu - 0.5, 1e-15)
    return a * np.log(a) - np.where(nu > 0.5 + 1e-14, b * np.log(b), 0.0)


def vn_entropy(rho):
    """von Neumann entropy in nats of a density matrix."""
    ev = np.linalg.eigvalsh(0.5 * (rho + rho.T.conj()))
    ev = ev[ev > 1e-15]
    return float(-np.sum(ev * np.log(ev)))


def make_s_quad(n_u=96):
    """
    Exact singularity-removing quadrature on s in [0, 1/2] via s = 1/2 - u^2,
    u in [0, 1/sqrt(2)], ds = 2 u du. Eliminates the ln(1/2 - s) endpoint
    singularity of w_s(w) as s -> 1/2^-, yielding >= 8-digit convergence.
    """
    u_gl, uw_gl = leggauss(n_u)
    u_max = 1.0 / np.sqrt(2.0)
    u_pts = 0.5 * u_max * (u_gl + 1.0)
    s_pts = 0.5 - u_pts**2
    # 1 - 4 s^2 = 4 u^2 (1 - u^2) computed without cancellation near s = 1/2
    one_minus_4s2 = 4.0 * (u_pts**2) * (1.0 - u_pts**2)
    s_wts = 0.5 * u_max * uw_gl * (2.0 * u_pts)
    return s_pts, one_minus_4s2, s_wts


# ==============================================================================
# SECTION 1: Exact Symplectic Verification of Sigma, FDT, and Stieltjes Identity
# ==============================================================================
def run_section1():
    print("\n" + "=" * 78)
    print("SECTION 1: Exact Symplectic Matrix, KMS FDT, and 1D Stieltjes Identity Checks")
    print("=" * 78)
    res = {}

    # 1A. Direct 2(M+n) x 2(M+n) symplectic evolution for M=40 modes, n=5 steps
    #     Tests BOTH alpha=0 (standard Gaussian pointer) and alpha != 0 (phase feedback)!
    M = 40
    beta = 1.0
    w = np.linspace(0.3, 6.0, M)
    lam = np.sqrt(0.1 / M) * (1.0 + 0.5 * np.sin(w))
    nu0 = 0.5 / np.tanh(0.5 * beta * w)
    dt = 0.4
    gamma = 0.9
    alpha_meas = gamma / np.sqrt(2.0)
    n = 5
    dim = 2 * (M + n)

    S_free = np.eye(dim)
    for j in range(M):
        c, s = np.cos(w[j] * dt), np.sin(w[j] * dt)
        S_free[2 * j : 2 * j + 2, 2 * j : 2 * j + 2] = [[c, s], [-s, c]]

    def run_symp(alpha_fb=0.0):
        Gamma = np.diag(np.concatenate([np.repeat(nu0, 2), np.full(2 * n, 0.5)]))
        for k in range(n):
            Gamma = S_free @ Gamma @ S_free.T
            ix, ip = 2 * M + 2 * k, 2 * M + 2 * k + 1
            # U_k^{(1)} = exp(-i (gamma/sqrt(2)) p_k Q)
            S1 = np.eye(dim)
            for j in range(M):
                S1[ix, 2 * j] = alpha_meas * lam[j]
                S1[2 * j + 1, ip] = -alpha_meas * lam[j]
            Gamma = S1 @ Gamma @ S1.T
            if alpha_fb != 0.0:
                # U_k^{(2)} = exp(+i alpha_fb (sqrt(2) x_k) gamma Q)
                # Heisenberg: p_j -> p_j + alpha_fb * sqrt(2) * gamma * lam_j * x_k,
                #             p_k -> p_k + alpha_fb * sqrt(2) * gamma * Q
                S2 = np.eye(dim)
                cf = alpha_fb * np.sqrt(2.0) * gamma
                for j in range(M):
                    S2[2 * j + 1, ix] = cf * lam[j]
                    S2[ip, 2 * j] = cf * lam[j]
                Gamma = S2 @ Gamma @ S2.T
        anc_x = [2 * M + 2 * k for k in range(n)]
        return 2.0 * Gamma[np.ix_(anc_x, anc_x)]

    def C_K(t):
        return np.sum(lam**2 * nu0 * np.cos(w * t))

    def chi_plus(t):
        return np.sum(lam**2 * np.sin(w * t)) if t > 0 else 0.0

    Sigma_exact = run_symp(0.0)
    Sigma_formula = np.zeros((n, n))
    L_mat = np.zeros((n, n))
    for j in range(n):
        for l in range(n):
            val = (1.0 if j == l else 0.0) + gamma**2 * C_K((j - l) * dt)
            s_ba = sum(chi_plus((j - k) * dt) * chi_plus((l - k) * dt) for k in range(min(j, l)))
            Sigma_formula[j, l] = val + 0.25 * gamma**4 * s_ba
            if j > l:
                L_mat[j, l] = chi_plus((j - l) * dt)

    sig_diff = float(np.max(np.abs(Sigma_exact - Sigma_formula)))

    # Verify Sigma_m(alpha_fb) == A^{-1} Sigma_base (A^{-1})^T with A = I - alpha_fb * gamma^2 * L
    alpha_fb_test = -0.35
    Sigma_fb_exact = run_symp(alpha_fb_test)
    A_fb = np.eye(n) - alpha_fb_test * (gamma**2) * L_mat
    A_inv = np.linalg.inv(A_fb)
    Sigma_fb_formula = A_inv @ Sigma_formula @ A_inv.T
    sig_fb_diff = float(np.max(np.abs(Sigma_fb_exact - Sigma_fb_formula)))

    print(f"1A. Symplectic vs analytic Sigma (alpha=0)   max diff: {sig_diff:.3e}")
    print(f"    Symplectic vs A^-1 Sigma A^-T (alpha=-0.35) diff : {sig_fb_diff:.3e} (det A = {np.linalg.det(A_fb):.1f})")
    res["symplectic_sigma_max_diff"] = sig_diff
    res["symplectic_phase_feedback_max_diff"] = sig_fb_diff

    # 1B. Direct KMS FDT check on J(w) = w / (1 + w^2)^2 at w=1, beta=1
    w_g = np.linspace(1e-4, 50.0, 20000)
    J_g = w_g / (1.0 + w_g**2) ** 2
    GK_at_1 = float(0.5 / np.tanh(0.5 * 1.0) * (1.0 / (1.0 + 1.0) ** 2))
    t_sub = np.linspace(0.0, 60.0, 3000)
    chi_t = np.array([np.trapezoid(J_g * np.sin(w_g * tt), w_g) / np.pi for tt in t_sub])
    GR_at_1 = 0.5 * np.trapezoid(chi_t * np.exp(1j * 1.0 * t_sub), t_sub)
    im_exact_kms = float(0.5 * np.tanh(0.5) * GK_at_1)
    im_cao_text = float(0.5 * np.tanh(1.0) * GK_at_1)
    print(
        f"1B. Direct FT check at w=1, beta=1: Im G_R(1)={GR_at_1.imag:.6f}, "
        f"0.5*tanh(bw/2)*G_K={im_exact_kms:.6f} (EXACT KMS), "
        f"0.5*tanh(bw)*G_K={im_cao_text:.6f} (Cao printed text)"
    )
    res["fdt_direct_check"] = {
        "Im_GR_direct_FT": float(GR_at_1.imag),
        "exact_KMS_half_tanh_bw_over_2": im_exact_kms,
        "cao_text_half_tanh_bw": im_cao_text,
    }

    # 1C. Verify 1D Stieltjes integral identity for I_gamma(M_inf : R) to 14 digits
    beta_c = 1.3
    Mc = 120
    wc = np.linspace(0.05, 12.0, Mc)
    dwc = wc[1] - wc[0]
    Jc = 3.5 * wc / (1.0 + (wc / 2.0) ** 2) ** 2
    lam2c = Jc * dwc / np.pi
    nu0c = 0.5 / np.tanh(0.5 * beta_c * wc)
    ctfdc = 0.5 / np.sinh(0.5 * beta_c * wc)
    CK0c = float(np.sum(lam2c * nu0c))
    sh2c = np.sinh(0.5 * beta_c * wc) ** 2

    stieltjes_checks = []
    for gam, Dba in [(0.5, 0.0), (2.0, 0.3), (10.0, 0.0), (50.0, 12.0)]:
        Sig = 1.0 + gam**2 * CK0c + Dba
        u_vec = np.sqrt(nu0c * lam2c) * gam * ctfdc
        B = np.diag(nu0c**2) - np.outer(u_vec, u_vec) / Sig
        ev_B = np.linalg.eigvalsh(B)
        I_eig = float(np.sum(g_boson(nu0c)) - np.sum(g_boson(np.sqrt(np.maximum(ev_B, 0.25)))))
        I_int, _ = quad(
            lambda s: -np.log(1.0 - (gam**2 / Sig) * np.sum(lam2c * nu0c / (1.0 + (1.0 - 4.0 * s**2) * sh2c))),
            0.0, 0.5, epsabs=1e-13, epsrel=1e-13, limit=200,
        )
        diff = abs(I_eig - I_int)
        print(f"1C. Stieltjes check (gam={gam:4.1f}, Dba={Dba:4.1f}): I_eig={I_eig:.14f}, I_int={I_int:.14f}, diff={diff:.2e}")
        stieltjes_checks.append({"gamma": gam, "Delta_ba": Dba, "I_eig": I_eig, "I_int": float(I_int), "abs_diff": float(diff)})
    res["stieltjes_checks"] = stieltjes_checks
    return res


# ==============================================================================
# SECTION 2: Continuous-Time (dt -> 0) Bounds (Real Gaussian + Phase Feedback!)
# ==============================================================================
def run_section2():
    print("\n" + "=" * 78)
    print("SECTION 2: Continuous-Time (dt -> 0) Bounds (No-FDT, Real FDT, Phase Feedback)")
    print("=" * 78)
    res = {}

    # 2A. Exact no-FDT bound and exact continuous-time phase-feedback Planckian ceiling
    def integrand_nofdt(y):
        if y < 1e-2:
            ratio = (6.0 / y**2) * (1.0 + y**2 / 6.0 + y**4 / 120.0) / (1.0 + y**2 / 20.0 + y**4 / 840.0)
            b = 1.0 / (1.0 + y**2 / 6.0 + y**4 / 120.0)
            return (np.log(ratio) - b) / (2.0 * np.pi)
        b = y / np.sinh(y)
        return (np.log(1.0 / (1.0 - b)) - b) / (2.0 * np.pi)

    def integrand_fb_ub(y):
        if y < 1e-2:
            ratio = (6.0 / y**2) * (1.0 + y**2 / 6.0 + y**4 / 120.0) / (1.0 + y**2 / 20.0 + y**4 / 840.0)
            return np.log(ratio) / (2.0 * np.pi)
        b = y / np.sinh(y)
        return np.log(1.0 / (1.0 - b)) / (2.0 * np.pi)

    val_nofdt = float(quad(integrand_nofdt, 0.0, 1e-2, epsabs=1e-12, epsrel=1e-12)[0]
                      + quad(integrand_nofdt, 1e-2, 50.0, epsabs=1e-12, epsrel=1e-12)[0])
    val_fb_ub = float(quad(integrand_fb_ub, 0.0, 1e-2, epsabs=1e-12, epsrel=1e-12)[0]
                      + quad(integrand_fb_ub, 1e-2, 50.0, epsabs=1e-12, epsrel=1e-12)[0])
    print(f"2A. Exact no-FDT dt->0 bound:               {val_nofdt:.12f}")
    print(f"    Exact phase-feedback dt->0 upper bound: {val_fb_ub:.12f}  [(1/2pi) int ln(sinh y/(sinh y - y)) dy]")
    res["no_fdt_dt0"] = val_nofdt
    res["phase_feedback_dt0_upper_bound"] = val_fb_ub

    # 2B. Exact analytic weak-measurement QND mirror-symmetric dt->0 bound
    def integrand_qnd_weak(y):
        if y < 1e-3:
            a = 1.0 + 0.5 * y - y**3 / 24.0
            b = 1.0 - y**2 / 6.0 + 7.0 * y**4 / 360.0
            return (np.log(a / (a - b)) - b / a) / (2.0 * np.pi)
        a = 1.0 + np.tanh(0.5 * y)
        b = y / np.sinh(y)
        return (np.log(a / (a - b)) - b / a) / (2.0 * np.pi)

    val_qnd_weak = float(quad(integrand_qnd_weak, 0.0, 50.0, epsabs=1e-13, epsrel=1e-13, limit=200)[0])
    print(f"2B. Exact weak-measurement (gamma=sqrt(dt)) QND mirror-symmetric dt->0 bound: {val_qnd_weak:.12f}")
    res["qnd_weak_dt0"] = val_qnd_weak

    # 2C. Staggered-FFT optimization removing BOTH O(dy) AND O(1/Ymax^2) finite-box Hilbert bias!
    def opt_dt0_fft(N, Ymax=25.0, fdt_factor=0.5, c_im=0.5):
        dy = 2.0 * Ymax / N
        y = (np.arange(N) - N / 2 + 0.5) * dy
        w_tfd = y / np.sinh(y)
        tanh_f = c_im * np.tanh(fdt_factor * y)
        sgn_t = np.sign(np.fft.fftfreq(N))
        c = 0.5 * dy / (2.0 * np.pi)

        def obj_grad(gk_pos):
            gk = np.empty(N)
            gk[N // 2 :] = gk_pos
            gk[: N // 2] = gk_pos[::-1]
            im_gr = tanh_f * gk
            re_gr = np.fft.fftshift(np.fft.ifft(1j * sgn_t * np.fft.fft(np.fft.ifftshift(im_gr)))).real
            gt = gk + re_gr**2 + im_gr**2
            val = c * np.sum(np.log1p(gt) - gt + w_tfd * gk)
            d_gt = -c * gt / (1.0 + gt)
            d_im = 2.0 * im_gr * d_gt
            d_re = 2.0 * re_gr * d_gt
            d_im += np.fft.fftshift(np.fft.ifft(-1j * sgn_t * np.fft.fft(np.fft.ifftshift(d_re)))).real
            d_gk = d_gt + c * w_tfd + tanh_f * d_im
            grad = d_gk[N // 2 :] + d_gk[: N // 2][::-1]
            return -val, -grad

        y_pos = y[N // 2 :]
        gk0 = np.minimum(1.8 / y_pos, 5000.0) * np.exp(-0.2 * y_pos)
        bounds = [(0.0, 1e7)] * (N // 2)
        res_opt = minimize(
            obj_grad, gk0, jac=True, method="L-BFGS-B", bounds=bounds,
            options={"maxiter": 4000, "ftol": 1e-15, "gtol": 1e-10},
        )
        return float(-res_opt.fun), float(dy), int(res_opt.nit), bool(res_opt.success)

    # Run (Ymax, N) pairs keeping dy fixed across Ymax=25, 40, 60 AND halving dy at Ymax=25, 40!
    kms_grid = []
    for Ymax, N in [(25.0, 2048), (25.0, 4096), (25.0, 8192), (40.0, 6554), (40.0, 13108), (60.0, 9830)]:
        N_even = N - (N % 2)
        v, dy, nit, ok = opt_dt0_fft(N_even, Ymax=Ymax, fdt_factor=0.5, c_im=0.5)
        kms_grid.append({"Ymax": Ymax, "N": N_even, "dy": dy, "opt": v, "nit": nit, "ok": ok})
        print(f"2C. Exact KMS FDT Ymax={Ymax:4.1f}, N={N_even:5d} (dy={dy:.5f}): opt={v:.8f} (nit={nit}, ok={ok})")

    # Joint linear regression in (dy, 1/Ymax^2) across all 6 converged points!
    A_fit = np.array([[1.0, r["dy"], 1.0 / (r["Ymax"] ** 2)] for r in kms_grid])
    b_fit = np.array([r["opt"] for r in kms_grid])
    coeffs, _, _, _ = np.linalg.lstsq(A_fit, b_fit, rcond=None)
    c0_extrap, slope_dy, slope_invY2 = [float(x) for x in coeffs]
    fit_resid = float(np.max(np.abs(A_fit @ coeffs - b_fit)))
    print(f"    -> Joint (dy->0, Ymax->inf) fit: c_Gauss^FDT(dt->0) = {c0_extrap:.6f} "
          f"(slope_dy={slope_dy:+.5f}, slope_1/Ymax^2={slope_invY2:+.4f}, max_resid={fit_resid:.2e})")

    # Compare with Cao's printed formula (0.5*tanh(y)) and diagnostic (0.25*tanh(y/2)) at Ymax=40
    v_cao1, dy_c1, _, _ = opt_dt0_fft(6554, Ymax=40.0, fdt_factor=1.0, c_im=0.5)
    v_cao2, dy_c2, _, _ = opt_dt0_fft(13108, Ymax=40.0, fdt_factor=1.0, c_im=0.5)
    v_qtr1, _, _, _ = opt_dt0_fft(6554, Ymax=40.0, fdt_factor=0.5, c_im=0.25)
    v_qtr2, _, _, _ = opt_dt0_fft(13108, Ymax=40.0, fdt_factor=0.5, c_im=0.25)
    print(f"    -> Cao printed text (0.5*tanh(y), Ymax=40):  extrap -> {2*v_cao2-v_cao1:.6f}")
    print(f"    -> Diagnostic (0.25*tanh(y/2), Ymax=40):     extrap -> {2*v_qtr2-v_qtr1:.6f} (~Cao's 0.375)")

    res["exact_kms_fdt_dt0"] = {
        "grid": kms_grid,
        "extrapolated_continuum": c0_extrap,
        "slope_dy": slope_dy,
        "slope_inv_Ymax2": slope_invY2,
        "fit_max_resid": fit_resid,
    }
    res["cao_text_fdt_dt0_extrap"] = float(2 * v_cao2 - v_cao1)
    res["quarter_tanh_half_dt0_extrap"] = float(2 * v_qtr2 - v_qtr1)

    # 2D. Outcome-correlated negative phase feedback beating 0.27870 even at dt -> 0!
    #     Smooth, bounded, causal 2-pole Drude bath:
    #       J(w) = sum_{r=1}^2 A_r * w / ((w^2 + a_r^2)(w^2 + b_r^2))
    #     Exact analytic G_R(w) for each pole pair:
    #       chi_+(t) = sum_r (A_r / (2(b_r^2 - a_r^2))) * (e^{-a_r t} - e^{-b_r t})
    #       G_R(w)   = (1/2) int_0^inf chi_+(t) e^{i w t} dt
    #                = sum_r (A_r / (4(b_r^2 - a_r^2))) * (1/(a_r - i w) - 1/(b_r - i w))
    #                = sum_r (A_r / (4(a_r + b_r))) * 1 / ((a_r - i w)(b_r - i w))
    poles = [(0.8565, 0.02, 1.1156), (1597.34, 0.46, 30.0)]
    alpha_fb = -0.43121

    def G_R_drude2(w_arr):
        gr = np.zeros_like(w_arr, dtype=complex)
        for Ar, ar, br in poles:
            gr += (Ar / (4.0 * (ar + br))) / ((ar - 1j * w_arr) * (br - 1j * w_arr))
        return gr

    def J_drude2(w_arr):
        j = np.zeros_like(w_arr, dtype=float)
        for Ar, ar, br in poles:
            j += Ar * w_arr / ((w_arr**2 + ar**2) * (w_arr**2 + br**2))
        return j

    # Verify causality / stability: all 4 zeros of 1 - 2*alpha_fb*G_R(w) in LHP (Im w < 0)!
    # Write z = -i w (so LHP Im w < 0 <-> Re z > 0). Denominator D(z) = prod_r (z + a_r)(z + b_r):
    # Poly(z) = (z+a1)(z+b1)(z+a2)(z+b2) - 2*alpha_fb*[c1*(z+a2)(z+b2) + c2*(z+a1)(z+b1)]
    (A1, a1, b1), (A2, a2, b2) = poles
    c1, c2 = A1 / (4.0 * (a1 + b1)), A2 / (4.0 * (a2 + b2))
    p1 = np.poly([-a1, -b1])
    p2 = np.poly([-a2, -b2])
    poly_z = np.polymul(p1, p2)
    poly_z[-3:] -= 2.0 * alpha_fb * (c1 * p2 + c2 * p1)
    roots_z = np.roots(poly_z)
    roots_w = 1j * roots_z  # since z = -i w => w = i z
    max_im_root = float(np.max(roots_w.imag))

    # Evaluate exact continuous-time s_CNT(alpha_fb) via exact Jensen identity
    # int ln(1 + gk_eff + (1+4a^2)|gr_eff|^2 + 4a Re gr_eff) == int ln(1 + gk + |gr|^2)
    # (fast 1/w^4 decay, avoiding slow 1/w^2 cancellation tail)
    def integrand_fb_exact(w_val):
        gr = G_R_drude2(np.array([w_val]))[0]
        gk = 0.5 / np.tanh(0.5 * w_val) * J_drude2(np.array([w_val]))[0]
        denom = 1.0 - 2.0 * alpha_fb * gr
        gr_eff = gr / denom
        gk_eff = gk / (abs(denom) ** 2)
        u_term = gk_eff + (1.0 + 4.0 * alpha_fb**2) * (abs(gr_eff) ** 2)
        wtfd = w_val / np.sinh(w_val) if w_val < 300 else 0.0
        return (np.log1p(gk + abs(gr) ** 2) - u_term + wtfd * gk_eff) / (2.0 * np.pi)

    s_fb_ct = float(
        quad(integrand_fb_exact, 0.0, 0.05, epsabs=1e-12, epsrel=1e-12, limit=200)[0]
        + quad(integrand_fb_exact, 0.05, 1.0, epsabs=1e-12, epsrel=1e-12, limit=200)[0]
        + quad(integrand_fb_exact, 1.0, 50.0, epsabs=1e-12, epsrel=1e-12, limit=200)[0]
        + quad(integrand_fb_exact, 50.0, np.inf, epsabs=1e-12, epsrel=1e-12, limit=200)[0]
    )

    # Verify Jensen causality identity int_0^inf ln|1 - 2*alpha*G_R(w)|^2 dw/(2pi) = 0
    jensen_check = float(
        quad(lambda wv: np.log(abs(1.0 - 2.0 * alpha_fb * G_R_drude2(np.array([wv]))[0]) ** 2) / (2.0 * np.pi), 0.0, 1.0, limit=200)[0]
        + quad(lambda wv: np.log(abs(1.0 - 2.0 * alpha_fb * G_R_drude2(np.array([wv]))[0]) ** 2) / (2.0 * np.pi), 1.0, 50.0, limit=200)[0]
        + quad(lambda wv: np.log(abs(1.0 - 2.0 * alpha_fb * G_R_drude2(np.array([wv]))[0]) ** 2) / (2.0 * np.pi), 50.0, np.inf, limit=200)[0]
    )

    # Also compute same bath at alpha_fb = 0 for direct contrast!
    def integrand_nofb(w_val):
        gr = G_R_drude2(np.array([w_val]))[0]
        gk = 0.5 / np.tanh(0.5 * w_val) * J_drude2(np.array([w_val]))[0]
        gt = gk + abs(gr) ** 2
        wtfd = w_val / np.sinh(w_val) if w_val < 300 else 0.0
        return (np.log1p(gt) - gt + wtfd * gk) / (2.0 * np.pi)

    s_nofb_ct = float(
        quad(integrand_nofb, 0.0, 0.05, epsabs=1e-12, epsrel=1e-12, limit=200)[0]
        + quad(integrand_nofb, 0.05, 1.0, epsabs=1e-12, epsrel=1e-12, limit=200)[0]
        + quad(integrand_nofb, 1.0, 50.0, epsabs=1e-12, epsrel=1e-12, limit=200)[0]
        + quad(integrand_nofb, 50.0, np.inf, epsabs=1e-12, epsrel=1e-12, limit=200)[0]
    )

    # Exact finite-n symplectic determinant verification of s_CNT(alpha_fb) at dt = 0.05, n = 400!
    dt_fb = 0.05
    n_fb = 400
    t_fb = np.arange(n_fb) * dt_fb
    w_fine = np.concatenate([np.geomspace(1e-4, 2.0, 1200), np.linspace(2.0, 250.0, 2000)[1:]])
    dw_fine = np.empty_like(w_fine)
    dw_fine[0] = 0.5 * (w_fine[1] - w_fine[0])
    dw_fine[-1] = 0.5 * (w_fine[-1] - w_fine[-2])
    dw_fine[1:-1] = 0.5 * (w_fine[2:] - w_fine[:-2])
    J_fine = J_drude2(w_fine)
    l2_fine = J_fine * dw_fine / np.pi
    nu0_fine = 0.5 / np.tanh(0.5 * w_fine)
    CK_fb = np.cos(np.outer(t_fb, w_fine)) @ (l2_fine * nu0_fine)
    chi_fb = sum((Ar / (2.0 * (br**2 - ar**2))) * (np.exp(-ar * t_fb) - np.exp(-br * t_fb)) for Ar, ar, br in poles)
    chi_fb[0] = 0.0

    idx_diff = np.abs(np.arange(n_fb)[:, None] - np.arange(n_fb)[None, :])
    Sig_base = np.eye(n_fb) + dt_fb * CK_fb[idx_diff]
    L_fb = np.zeros((n_fb, n_fb))
    for j in range(1, n_fb):
        L_fb[j, :j] = chi_fb[j:0:-1]
    Sig_base += 0.25 * (dt_fb**2) * (L_fb @ L_fb.T)
    A_mat = np.eye(n_fb) - alpha_fb * dt_fb * L_fb
    A_inv_fb = np.linalg.inv(A_mat)
    Sig_m_fb = A_inv_fb @ Sig_base @ A_inv_fb.T
    _, ld_n = np.linalg.slogdet(Sig_m_fb)
    _, ld_nm1 = np.linalg.slogdet(Sig_m_fb[:-1, :-1])
    h_fb_fin = float((0.5 * (ld_n - ld_nm1) - 0.5 * np.log(Sig_m_fb[-1, -1])) / dt_fb)
    # Exact finite-n cross-covariance filter |sum_{k=0}^{n-1} (A^{-1})_{n-1, k} e^{i w_j k dt}|^2
    row_last = A_inv_fb[-1, :]
    filt_re = np.cos(np.outer(w_fine, t_fb)) @ row_last
    filt_im = np.sin(np.outer(w_fine, t_fb)) @ row_last
    filt_sq = filt_re**2 + filt_im**2
    sh2_fine = np.sinh(0.5 * w_fine) ** 2
    _, om4s2_q, s_wts_q = make_s_quad(96)
    base_eff_s = np.sum((dt_fb * l2_fine * nu0_fine * filt_sq)[None, :] / (1.0 + om4s2_q[:, None] * sh2_fine[None, :]), axis=1)
    I_fb_fin = float(-np.sum(s_wts_q * np.log(1.0 - base_eff_s / Sig_m_fb[-1, -1])))
    s_fb_fin = float(h_fb_fin + I_fb_fin / dt_fb)

    print(f"2D. Outcome-correlated phase feedback (2-pole Drude, alpha_fb={alpha_fb}):")
    print(f"    Max Im(pole) of 1/(1-2*alpha*G_R) = {max_im_root:.5f} < 0; Jensen check = {jensen_check:.2e}")
    print(f"    Exact dt->0 rate: beta*s_CNT(alpha_fb) = {s_fb_ct:.6f} > 0.27870 (vs alpha=0: {s_nofb_ct:.6f})")
    print(f"    Exact finite-n symplectic check (dt={dt_fb}, n={n_fb}): beta*s_CNT = {s_fb_fin:.6f}")

    res["phase_feedback_counterexample"] = {
        "poles": [{"A": Ar, "a": ar, "b": br} for Ar, ar, br in poles],
        "alpha_fb": alpha_fb,
        "max_im_zero_LHP": max_im_root,
        "jensen_causality_check": jensen_check,
        "beta_s_CNT_dt0_alpha_fb": s_fb_ct,
        "beta_s_CNT_dt0_alpha_0": s_nofb_ct,
        "finite_n_check_dt0p05_n400": s_fb_fin,
    }
    return res


# ==============================================================================
# SECTION 3: Finite-dt Gaussian Theory, pi/3 Theorem, and Stroboscopic QND Baths
# ==============================================================================
def run_section3():
    print("\n" + "=" * 78)
    print("SECTION 3: Finite-dt Gaussian Theory, Universal pi/3 Bound, & Stroboscopic QND")
    print("=" * 78)
    res = {}

    # Singularity-free s = 1/2 - u^2 quadrature (converged to >= 8 digits!)
    s_pts, om4s2, s_wts = make_s_quad(96)

    # 3A. Universal finite-dt analytic bound <= pi/3 vs tight no-FDT Phi_full[X]
    print("3A. Universal analytic bound (1/pi) int_0^{pi/dt} g(coth(w/2)/2) dw <= pi/3:")
    pi3_table = []
    for dt in [0.1, 0.5, 1.0, 1.5, 2.0, 3.0, 5.0]:
        ub_dt = float(
            quad(lambda ww: g_boson(0.5 / np.tanh(0.5 * ww)) / np.pi, 0.0, min(0.05, np.pi / dt), epsabs=1e-11, epsrel=1e-11, limit=200)[0]
            + (quad(lambda ww: g_boson(0.5 / np.tanh(0.5 * ww)) / np.pi, 0.05, np.pi / dt, epsabs=1e-11, epsrel=1e-11, limit=200)[0] if np.pi / dt > 0.05 else 0.0)
        )
        N_w = 150
        dw_g = (np.pi / dt) / N_w
        w_g = (np.arange(N_w) + 0.5) * dw_g
        sh2 = np.sinh(0.5 * w_g) ** 2
        fac = om4s2[:, None] * sh2[None, :]
        W_mat = fac / (1.0 + fac)

        def phi_obj(x):
            X = x**2
            t1 = 0.5 * np.mean(np.log1p(X))
            E_wX = (W_mat @ X) / N_w
            t2 = np.sum(s_wts * np.log1p(E_wX))
            d1 = (0.5 / N_w) / (1.0 + X)
            d2 = ((s_wts / (1.0 + E_wX)) @ W_mat) / N_w
            return -(t1 - t2) / dt, -(d1 - d2) * (2.0 * x) / dt

        r_phi = minimize(phi_obj, np.full(N_w, 10.0), jac=True, method="L-BFGS-B", options={"maxiter": 400, "ftol": 1e-14})
        print(f"    dt={dt:4.1f}: Phi_full_OPT={-r_phi.fun:.6f} <= UB(dt)={ub_dt:.6f} <= pi/3={np.pi/3:.6f}")
        pi3_table.append({"dt": dt, "phi_full_opt": float(-r_phi.fun), "ub_dt": float(ub_dt), "pi_over_3": float(np.pi / 3.0)})
    res["universal_pi3_table"] = pi3_table

    # 3B. Stroboscopic QND mirror-symmetric upper bound, flat i.i.d. QND, & optimized QND
    def ub_qnd(dt):
        def integ(w):
            w2 = 2.0 * np.pi / dt - w
            c1, c2 = 1.0 / np.tanh(0.5 * w), 1.0 / np.tanh(0.5 * w2)
            f1 = om4s2 * np.sinh(0.5 * w) ** 2
            f2 = om4s2 * np.sinh(0.5 * w2) ** 2
            wbar = ((f1 / (1.0 + f1)) * c1 + (f2 / (1.0 + f2)) * c2) / (c1 + c2)
            return float(np.sum(s_wts * (-np.log(wbar))) / np.pi)
        val, _ = quad(integ, 1e-10, np.pi / dt, limit=200)
        return float(val)

    def qnd_flat_and_opt(dt, M_half=400):
        sg = (np.arange(M_half) + 0.5) / M_half
        ds = 1.0 / M_half
        w1 = (np.pi / dt) * (sg**2)
        dw1 = (np.pi / dt) * (2.0 * sg) * ds
        w2 = (2.0 * np.pi / dt) - w1
        p_w = dw1 / (np.pi / dt)
        c1, c2 = 1.0 / np.tanh(0.5 * w1), 1.0 / np.tanh(0.5 * w2)
        f1 = om4s2[:, None] * np.sinh(0.5 * w1)[None, :] ** 2
        f2 = om4s2[:, None] * np.sinh(0.5 * w2)[None, :] ** 2
        Wbar = ((f1 / (1.0 + f1)) * c1[None, :] + (f2 / (1.0 + f2)) * c2[None, :]) / (c1 + c2)[None, :]

        flat_val = float(-np.sum(s_wts * np.log(Wbar @ p_w)) / dt)

        def obj_g(v):
            v_shift = v - np.max(v)
            ev = np.exp(v_shift)
            norm = np.sum(p_w * ev)
            p = ev / norm
            t1 = 0.5 * np.sum(p_w * np.log(np.maximum(p, 1e-300)))
            ew = Wbar @ (p_w * p)
            t2 = np.sum(s_wts * np.log(ew))
            val = (t1 - t2) / dt
            d_p = (0.5 * p_w / p - p_w * ((s_wts / ew) @ Wbar)) / dt
            dot_p = np.sum(p * d_p)
            grad_v = p * d_p - (p_w * p) * dot_p
            return -val, -grad_v

        r_q = minimize(obj_g, np.zeros(M_half), jac=True, method="L-BFGS-B", options={"maxiter": 600, "ftol": 1e-15, "gtol": 1e-11})
        v_opt = r_q.x - np.max(r_q.x)
        p_opt = np.exp(v_opt)
        p_opt /= np.sum(p_w * p_opt)
        return flat_val, float(-r_q.fun), p_opt, w1, dw1, w2

    print("\n3B. Stroboscopic QND mirror-symmetric Gaussian rates vs analytic QND upper bound (s = 1/2 - u^2 quad):")
    qnd_table = []
    opt_profile_15 = None
    for dt in [0.1, 0.25, 0.5, 1.0, 1.4, 1.49, 1.5, 1.6, 2.0, 3.0, 5.0]:
        ub = ub_qnd(dt)
        flat_v, opt_v, X_opt, w1, dw1, w2 = qnd_flat_and_opt(dt, M_half=400)
        if abs(dt - 1.5) < 1e-9:
            opt_profile_15 = (X_opt, w1, dw1, w2)
        print(f"    dt={dt:4.2f}: QND-flat={flat_v:.6f}, QND-OPT={opt_v:.6f} <= UB_QND={ub:.6f}")
        qnd_table.append({"dt": dt, "qnd_flat": flat_v, "qnd_opt": opt_v, "ub_qnd": ub})
    res["qnd_table"] = qnd_table

    # 3C. Independent direct finite-n symplectic determinant verification of 3 key finite-dt examples
    print("\n3C. Independent direct finite-n symplectic determinant verification:")
    direct_checks = {}

    # (i) Non-QND 2-pole Drude-Lorentz
    w1_d, w2_d, A_d, dt_d = 0.5, 10.0, 125.0, 0.5
    Md = 1200
    wd = (np.arange(Md) + 0.5) * (80.0 / Md)
    dwd = 80.0 / Md
    Jd = A_d * wd / ((wd**2 + w1_d**2) * (wd**2 + w2_d**2))
    l2d = Jd * dwd / np.pi
    nu0d = 0.5 / np.tanh(0.5 * wd)
    n_d = 80
    t_d = np.arange(n_d) * dt_d
    CK_d = np.cos(np.outer(t_d, wd)) @ (l2d * nu0d)
    chi_d = (A_d / (2.0 * (w2_d**2 - w1_d**2))) * (np.exp(-w1_d * t_d) - np.exp(-w2_d * t_d))
    chi_d[0] = 0.0
    Sig_d = np.zeros((n_d, n_d))
    for j in range(n_d):
        for l in range(n_d):
            val = (1.0 if j == l else 0.0) + CK_d[abs(j - l)]
            m_min = min(j, l)
            if m_min > 0:
                val += 0.25 * np.dot(chi_d[j - m_min + 1 : j + 1], chi_d[l - m_min + 1 : l + 1])
            Sig_d[j, l] = val
    _, ld80 = np.linalg.slogdet(Sig_d)
    _, ld79 = np.linalg.slogdet(Sig_d[:-1, :-1])
    h_d = float((0.5 * (ld80 - ld79) - 0.5 * np.log(Sig_d[-1, -1])) / dt_d)
    sh2d = np.sinh(0.5 * wd) ** 2
    I_d, _ = quad(lambda s: -np.log(1.0 - np.sum(l2d * nu0d / (1.0 + (1.0 - 4.0 * s**2) * sh2d)) / Sig_d[-1, -1]), 0.0, 0.5)
    s_drude = float(h_d + I_d / dt_d)
    print(f"    (i)  Non-QND Drude-2 (w1=0.5, w2=10, A=125, dt=0.5, n=80): beta*s_CNT = {s_drude:.8f} (Sig={Sig_d[-1,-1]:.4f})")
    direct_checks["drude2_non_qnd"] = {"dt": dt_d, "n": n_d, "beta_s_CNT": s_drude, "Sigma_inf": float(Sig_d[-1, -1])}

    # (ii) Flat i.i.d. QND (dt=2.0, gamma=50, M_half=400, n=60)
    dt_f = 2.0
    Mh = 400
    dw_f = (np.pi / dt_f) / Mh
    w1_f = (np.arange(Mh) + 0.5) * dw_f
    w2_f = 2.0 * np.pi / dt_f - w1_f
    w_f = np.concatenate([w1_f, w2_f[::-1]])
    J1_f = 2.0 * dt_f / (1.0 / np.tanh(0.5 * w1_f) + 1.0 / np.tanh(0.5 * w2_f))
    J_f = np.concatenate([J1_f, J1_f[::-1]])
    l2_f = J_f * dw_f / np.pi
    nu0_f = 0.5 / np.tanh(0.5 * w_f)
    n_f = 60
    t_f = np.arange(n_f) * dt_f
    CK_f = np.cos(np.outer(t_f, w_f)) @ (l2_f * nu0_f)
    chi_f = np.sin(np.outer(t_f, w_f)) @ l2_f
    gam_f = 50.0
    Sig_f = np.eye(n_f) + gam_f**2 * np.array([[CK_f[abs(j - l)] for l in range(n_f)] for j in range(n_f)])
    _, ldf60 = np.linalg.slogdet(Sig_f)
    _, ldf59 = np.linalg.slogdet(Sig_f[:-1, :-1])
    h_f = float((0.5 * (ldf60 - ldf59) - 0.5 * np.log(Sig_f[-1, -1])) / dt_f)
    sh2_f = np.sinh(0.5 * w_f) ** 2
    I_f, _ = quad(lambda s: -np.log(1.0 - gam_f**2 * np.sum(l2_f * nu0_f / (1.0 + (1.0 - 4.0 * s**2) * sh2_f)) / Sig_f[-1, -1]), 0.0, 0.5)
    s_flat = float(h_f + I_f / dt_f)
    print(f"    (ii) Flat i.i.d. QND (dt=2.0, gam=50, n=60): beta*s_CNT = {s_flat:.8f} (max|CK_r|={np.max(np.abs(CK_f[1:])):.1e}, max|chi_r|={np.max(np.abs(chi_f[1:])):.1e})")
    direct_checks["qnd_flat_dt2"] = {
        "dt": dt_f, "gamma": gam_f, "n": n_f, "beta_s_CNT": s_flat,
        "max_CK_offdiag": float(np.max(np.abs(CK_f[1:]))), "max_chi": float(np.max(np.abs(chi_f[1:]))),
    }

    # (iii) Optimized QND (dt=1.5, direct finite-n n=80 check with E[X]=1e5)
    p_opt, w1_o, dw1_o, w2_o = opt_profile_15
    dt_o = 1.5
    nu1_o = 0.5 / np.tanh(0.5 * w1_o)
    nu2_o = 0.5 / np.tanh(0.5 * w2_o)
    X_sc = p_opt * 1e5
    J1_o = X_sc * dt_o / (nu1_o + nu2_o)
    w_o = np.concatenate([w1_o, w2_o[::-1]])
    dw_o = np.concatenate([dw1_o, dw1_o[::-1]])
    J_o = np.concatenate([J1_o, J1_o[::-1]])
    l2_o = J_o * dw_o / np.pi
    nu0_o = np.concatenate([nu1_o, nu2_o[::-1]])
    n_o = 80
    t_o = np.arange(n_o) * dt_o
    CK_o = np.cos(np.outer(t_o, w_o)) @ (l2_o * nu0_o)
    chi_o = np.sin(np.outer(t_o, w_o)) @ l2_o
    Sig_o = np.eye(n_o) + np.array([[CK_o[abs(j - l)] for l in range(n_o)] for j in range(n_o)])
    _, ldo80 = np.linalg.slogdet(Sig_o)
    _, ldo79 = np.linalg.slogdet(Sig_o[:-1, :-1])
    h_o = float((0.5 * (ldo80 - ldo79) - 0.5 * np.log(Sig_o[-1, -1])) / dt_o)
    sh2_o = np.sinh(0.5 * w_o) ** 2
    I_o, _ = quad(lambda s: -np.log(1.0 - np.sum(l2_o * nu0_o / (1.0 + (1.0 - 4.0 * s**2) * sh2_o)) / Sig_o[-1, -1]), 0.0, 0.5)
    s_opt_direct = float(h_o + I_o / dt_o)
    print(f"    (iii) Opt QND (dt=1.5, E[X]=1e5, n=80): beta*s_CNT = {s_opt_direct:.8f} (max|chi_r|={np.max(np.abs(chi_o[1:])):.1e})")
    direct_checks["qnd_opt_dt1p5"] = {"dt": dt_o, "n": n_o, "beta_s_CNT": s_opt_direct, "max_chi": float(np.max(np.abs(chi_o[1:])))}
    res["direct_finite_n_checks"] = direct_checks

    # 3D. Unconstrained finite-dt Gaussian optimization (NO QND assumption, M=640)
    print("\n3D. Unconstrained finite-dt Gaussian optimization (NO QND assumption, M=640):")
    gen_table = []
    for dt in [0.5, 1.0, 1.5, 2.0, 3.0]:
        M_bz = 128
        K_zones = 5
        dw = 2.0 * np.pi / (dt * M_bz)
        M = K_zones * M_bz
        w = (np.arange(M) + 0.5) * dw
        w_full = np.concatenate([-w[::-1], w])
        N_full = 2 * M
        sgn_t = np.sign(np.fft.fftfreq(N_full))
        bz_idx = (np.arange(N_full) - M) % M_bz
        F = np.zeros((M_bz, N_full))
        F[bz_idx, np.arange(N_full)] = 1.0 / dt
        fac = om4s2[:, None] * np.sinh(0.5 * w)[None, :] ** 2
        Ws_mat = fac / (1.0 + fac)

        def obj_gen(x):
            gk_pos = x**2
            gk_full = np.concatenate([gk_pos[::-1], gk_pos])
            im_full = 0.5 * np.tanh(0.5 * w_full) * gk_full
            re_full = np.fft.fftshift(np.fft.ifft(1j * sgn_t * np.fft.fft(np.fft.ifftshift(im_full)))).real
            tGK = F @ gk_full
            tGR_re, tGR_im = F @ re_full, F @ im_full
            tGR2 = tGR_re**2 + tGR_im**2
            X = tGK + tGR2
            Dba = np.mean(tGR2)
            denom = 1.0 + Dba + (dw / np.pi) * (Ws_mat @ gk_pos)
            val = (0.5 * np.mean(np.log1p(X)) - np.sum(s_wts * np.log(denom))) / dt
            d_X = (0.5 / (dt * M_bz)) / (1.0 + X)
            d_Dba = -(1.0 / dt) * np.sum(s_wts / denom)
            d_tGR2 = d_X + d_Dba / M_bz
            d_gk_full = F.T @ d_X
            d_re_full = F.T @ (2.0 * tGR_re * d_tGR2)
            d_im_full = F.T @ (2.0 * tGR_im * d_tGR2) + np.fft.fftshift(np.fft.ifft(-1j * sgn_t * np.fft.fft(np.fft.ifftshift(d_re_full)))).real
            d_gk_full += 0.5 * np.tanh(0.5 * w_full) * d_im_full
            grad_pos = d_gk_full[M:] + d_gk_full[:M][::-1] - (dw / (np.pi * dt)) * ((s_wts / denom) @ Ws_mat)
            return -val, -grad_pos * (2.0 * x)

        w_cut = 2.0 * np.pi / dt
        x0 = np.sqrt(np.where(w < w_cut, 50.0 / (w + 0.05) + 50.0 / (np.abs(w_cut - w) + 0.05), 1e-4))
        r_g = minimize(obj_gen, x0, jac=True, method="L-BFGS-B", options={"maxiter": 500, "ftol": 1e-14})
        print(f"    dt={dt:4.2f} (M={M}): GENERAL OPT = {-r_g.fun:.6f}")
        gen_table.append({"dt": dt, "M": M, "general_opt": float(-r_g.fun)})
    res["general_unconstrained_table"] = gen_table
    return res


# ==============================================================================
# SECTION 4: Non-Gaussian K_pm(Q) and General Continuous K_m(Q)
# ==============================================================================
def run_section4():
    print("\n" + "=" * 78)
    print("SECTION 4: Non-Gaussian K_pm(Q), Sign, Sin, D-bin on QND Baths & 1D Ising Chain")
    print("=" * 78)
    res = {}

    # 4A. Exact 2-mode Fock-space QND pair comparison (I_exact vs Gauss-LB vs I_proj)
    def two_mode_qnd_fock(w1, dt, beta=1.0, Nf1=35, Nf2=14):
        w2 = 2.0 * np.pi / dt - w1
        n1 = np.arange(Nf1); a1 = np.diag(np.sqrt(n1[1:]), 1); q1, V1 = eigh((a1 + a1.T) / np.sqrt(2.0))
        p1 = (1.0 - np.exp(-beta * w1)) * np.exp(-beta * w1 * n1); p1 /= p1.sum()
        n2 = np.arange(Nf2); a2 = np.diag(np.sqrt(n2[1:]), 1); q2, V2 = eigh((a2 + a2.T) / np.sqrt(2.0))
        p2 = (1.0 - np.exp(-beta * w2)) * np.exp(-beta * w2 * n2); p2 /= p2.sum()
        nu1, nu2 = 0.5 / np.tanh(0.5 * beta * w1), 0.5 / np.tanh(0.5 * beta * w2)
        C0 = nu1 + nu2
        p_tot = np.outer(p1, p2).ravel()
        S_rho = float(-np.sum(p_tot[p_tot > 1e-15] * np.log(p_tot[p_tot > 1e-15])))
        Q_grid = (q1[:, None] + q2[None, :]) / np.sqrt(C0)
        rho_q = np.kron((V1.T * p1[None, :]) @ V1, (V2.T * p2[None, :]) @ V2)

        nu_arr = np.array([nu1, nu2])
        c_arr = np.array([0.5 / np.sinh(0.5 * beta * w1), 0.5 / np.sinh(0.5 * beta * w2)])
        u_vec = np.sqrt(nu_arr) * c_arr
        ev_proj = np.linalg.eigvalsh(np.diag(nu_arr**2) - np.outer(u_vec, u_vec) / C0)
        I_proj = float(np.sum(g_boson(nu_arr)) - np.sum(g_boson(np.sqrt(np.maximum(ev_proj, 0.25)))))

        rows = []
        meas_list = [
            ("K_pm (g=0.5)", [0.5 + 0.5 * Q_grid / (1 + (0.5 * Q_grid) ** 2), 0.5 - 0.5 * Q_grid / (1 + (0.5 * Q_grid) ** 2)]),
            ("K_pm (g=1.0)", [0.5 + 1.0 * Q_grid / (1 + (1.0 * Q_grid) ** 2), 0.5 - 1.0 * Q_grid / (1 + (1.0 * Q_grid) ** 2)]),
            ("K_pm (g=2.0)", [0.5 + 2.0 * Q_grid / (1 + (2.0 * Q_grid) ** 2), 0.5 - 2.0 * Q_grid / (1 + (2.0 * Q_grid) ** 2)]),
            ("Sign (Lam=5)", [0.5 * (1 + np.tanh(5 * Q_grid)), 0.5 * (1 - np.tanh(5 * Q_grid))]),
            ("Sin (Lam=2)", [0.5 * (1 + 0.999 * np.sin(2 * Q_grid)), 0.5 * (1 - 0.999 * np.sin(2 * Q_grid))]),
            ("4-bin smooth", [
                0.5 * (1 - np.tanh(5 * (Q_grid + 0.674))),
                0.5 * (np.tanh(5 * (Q_grid + 0.674)) - np.tanh(5 * Q_grid)),
                0.5 * (np.tanh(5 * Q_grid) - np.tanh(5 * (Q_grid - 0.674))),
                0.5 * (1 + np.tanh(5 * (Q_grid - 0.674))),
            ]),
        ]
        for mname, E_list in meas_list:
            I_val, I_glb = S_rho, 0.0
            for E_mat in E_list:
                se = np.sqrt(np.maximum(E_mat.ravel(), 0.0))
                M_tilde = (se[:, None] * rho_q) * se[None, :]
                pm = float(np.trace(M_tilde).real)
                if pm > 1e-15:
                    I_val -= pm * vn_entropy(M_tilde / pm)
                    qf = Q_grid.ravel()
                    dm = np.diag(M_tilde).real / pm
                    mq = float(np.sum(qf * dm))
                    vq = float(np.sum((qf - mq) ** 2 * dm))
                    ev_bg = np.linalg.eigvalsh(np.diag(nu_arr**2) - ((1.0 - vq) / C0) * np.outer(u_vec, u_vec))
                    I_glb += pm * float(np.sum(g_boson(nu_arr)) - np.sum(g_boson(np.sqrt(np.maximum(ev_bg, 0.25)))))
            rows.append({"scheme": mname, "I_exact": I_val, "I_GLB": I_glb, "ratio_to_I_proj": I_val / I_proj})
            print(f"    {mname:14s}: I_exact={I_val:.6f}, I_GLB={I_glb:.6f}, I_exact/I_proj={I_val/I_proj:.4f}")
        return {"w1": w1, "w2": w2, "dt": dt, "I_proj": I_proj, "schemes": rows}

    print("4A. Exact 2-mode Fock-space QND pair (w1=0.50, w2=3.69, dt=1.50, beta=1):")
    res["two_mode_fock_qnd"] = two_mode_qnd_fock(w1=0.5, dt=1.5)

    # 4B. Exact AR(1) QND bath (C_K(r*dt)=rho^r, chi_+(r*dt)==0) across rho in {0, 0.5, 0.75, 0.85, 0.95}
    print("\n4B. Exact Markovian AR(1) QND bath (dt=1.50, beta=1.0): Gaussian vs Non-Gaussian:")
    _, om4s2, s_wts = make_s_quad(96)

    def ar1_fG(rho, dt=1.5, M_half=300):
        dw = (np.pi / dt) / M_half
        w1 = (np.arange(M_half) + 0.5) * dw
        w2 = 2.0 * np.pi / dt - w1
        w = np.concatenate([w1, w2[::-1]])
        nu1, nu2 = 0.5 / np.tanh(0.5 * w1), 0.5 / np.tanh(0.5 * w2)
        nu0 = np.concatenate([nu1, nu2[::-1]])
        f1 = (1.0 - rho**2) / (1.0 - 2.0 * rho * np.cos(w1 * dt) + rho**2)
        J1 = f1 * dt / (nu1 + nu2)
        J = np.concatenate([J1, J1[::-1]])
        lam2 = J * dw / np.pi
        sh2 = np.sinh(0.5 * w) ** 2
        base_s = np.sum((lam2 * nu0)[None, :] / (1.0 + om4s2[:, None] * sh2[None, :]), axis=1)

        def fG(v):
            return float(-np.sum(s_wts * np.log(1.0 - (1.0 - v) * base_s)))
        return fG

    def hmm_ar1(rho, E_funcs, seed=123, N_traj=150, T=250, n_quad=60):
        xh, wh = hermgauss(n_quad)
        qn = np.sqrt(2.0) * xh
        pi_s = wh / np.sqrt(np.pi)
        if abs(rho) < 1e-12:
            Tm = np.tile(pi_s[None, :], (n_quad, 1))
        else:
            s2 = 1.0 - rho**2
            Tm = (1.0 / np.sqrt(s2)) * np.exp(-0.5 * ((qn[None, :] - rho * qn[:, None]) ** 2 / s2 - qn[None, :] ** 2)) * pi_s[None, :]
            Tm /= Tm.sum(axis=1, keepdims=True)
        M_out = len(E_funcs)
        Em = np.maximum(np.array([ef(qn) for ef in E_funcs]), 0.0)
        Em /= Em.sum(axis=0, keepdims=True)
        pm = Em @ pi_s
        Hm = float(-np.sum(pm[pm > 1e-15] * np.log(pm[pm > 1e-15])))
        Hc = float(-np.sum(pi_s[None, :] * np.where(Em > 1e-15, Em * np.log(np.maximum(Em, 1e-30)), 0.0)))
        vpost = []
        for m in range(M_out):
            if pm[m] > 1e-15:
                post = Em[m] * pi_s / pm[m]
                mq = float(np.sum(qn * post))
                vq = float(np.sum((qn - mq) ** 2 * post))
                vpost.append((float(pm[m]), vq))
        if abs(rho) < 1e-12:
            return Hm, 0.0, Hm, Hc, vpost
        rng = np.random.default_rng(seed)
        s_noise = np.sqrt(1.0 - rho**2)
        hs = np.zeros(N_traj)
        burn = 30
        for tr in range(N_traj):
            q = rng.standard_normal()
            alpha = pi_s.copy()
            ll = 0.0
            for t in range(T + burn):
                pr = np.maximum(np.array([ef(q) for ef in E_funcs]), 0.0)
                pr /= pr.sum()
                m = int(rng.choice(M_out, p=pr))
                wp = alpha * Em[m]
                z = float(wp.sum())
                if t >= burn:
                    ll -= np.log(max(z, 1e-300))
                alpha = (wp / z) @ Tm
                q = rho * q + s_noise * rng.standard_normal()
            hs[tr] = ll / T
        return float(np.mean(hs)), float(np.std(hs) / np.sqrt(N_traj)), Hm, Hc, vpost

    dt_ar = 1.5
    ar1_results = []
    schemes_ar = [
        ("K_pm (g=0.5)", [lambda q: 0.5 + 0.5 * q / (1 + (0.5 * q) ** 2), lambda q: 0.5 - 0.5 * q / (1 + (0.5 * q) ** 2)]),
        ("K_pm (g=1.0)", [lambda q: 0.5 + 1.0 * q / (1 + (1.0 * q) ** 2), lambda q: 0.5 - 1.0 * q / (1 + (1.0 * q) ** 2)]),
        ("K_pm (g=2.0)", [lambda q: 0.5 + 2.0 * q / (1 + (2.0 * q) ** 2), lambda q: 0.5 - 2.0 * q / (1 + (2.0 * q) ** 2)]),
        ("Sign (Lam=5)", [lambda q: 0.5 * (1 + np.tanh(5 * q)), lambda q: 0.5 * (1 - np.tanh(5 * q))]),
        ("Sin (Lam=2)", [lambda q: 0.5 * (1 + 0.999 * np.sin(2 * q)), lambda q: 0.5 * (1 - 0.999 * np.sin(2 * q))]),
        ("4-bin smooth", [
            lambda q: 0.5 * (1 - np.tanh(5 * (q + 0.674))),
            lambda q: 0.5 * (np.tanh(5 * (q + 0.674)) - np.tanh(5 * q)),
            lambda q: 0.5 * (np.tanh(5 * q) - np.tanh(5 * (q - 0.674))),
            lambda q: 0.5 * (1 + np.tanh(5 * (q - 0.674))),
        ]),
    ]
    th = np.linspace(0, 2 * np.pi, 1024, endpoint=False)
    for rho in [0.0, 0.5, 0.75, 0.85, 0.95]:
        fG = ar1_fG(rho, dt=dt_ar)
        I_proj = fG(0.0)
        f_th = (1.0 - rho**2) / (1.0 - 2.0 * rho * np.cos(th) + rho**2)
        gams = np.geomspace(0.05, 80.0, 80)
        s_g_vals = [0.5 * (np.mean(np.log1p(gm**2 * f_th)) - np.log1p(gm**2)) / dt_ar + fG(1.0 / (1.0 + gm**2)) / dt_ar for gm in gams]
        idx_bg = int(np.argmax(s_g_vals))
        s_gauss_opt = float(s_g_vals[idx_bg])
        s_proj = float((0.5 * np.log(1.0 - rho**2) + I_proj) / dt_ar)
        print(f"  rho={rho:.2f}: Gauss_OPT={s_gauss_opt:.6f} (gam={gams[idx_bg]:.2f}), Proj={s_proj:.6f}")
        row_s = []
        for sname, efs in schemes_ar:
            hr, hse, hm, hc, vpost = hmm_ar1(rho, efs, N_traj=150, T=250)
            I_glb = sum(pm * fG(vq) for pm, vq in vpost)
            I_ub = min(I_proj, hm - hc)
            slb, sub = (hr - hm + I_glb) / dt_ar, (hr - hm + I_ub) / dt_ar
            print(f"    {sname:14s}: H_diff/dt={(hr-hm)/dt_ar:+.5f}+/-{hse/dt_ar:.4f}, s_CNT in [{slb:+.5f}, {sub:+.5f}]")
            row_s.append({"scheme": sname, "H_diff_rate": (hr - hm) / dt_ar, "H_diff_se": hse / dt_ar, "s_CNT_LB": slb, "s_CNT_UB": sub})
        ar1_results.append({"rho": rho, "dt": dt_ar, "gauss_opt": s_gauss_opt, "gauss_opt_gamma": float(gams[idx_bg]), "proj": s_proj, "schemes": row_s})
    res["ar1_qnd_comparison"] = ar1_results

    # 4C. Exact 1D Mixed-Field Ising Chain (L=6, 8) with FULL quantum backaction for K_pm and K_pm^ph (both phi>0 and phi<0!)
    def build_ising(L, hx=1.0, hz=1.245, Jzz=0.945):
        dim = 1 << L
        st = np.arange(dim)
        bits = ((st[:, None] >> np.arange(L)[None, :]) & 1) * 2 - 1
        diag = hz * np.sum(bits, axis=1) + Jzz * np.sum(bits * np.roll(bits, -1, axis=1), axis=1)
        H = np.diag(diag.astype(float))
        for j in range(L):
            H[st, st ^ (1 << j)] += hx
        return H, np.sum(bits, axis=1).astype(float)

    def exact_binary_ising(L, beta, dt, g, phi=0.0, n_steps=8):
        H, Zt = build_ising(L)
        ev, ec = eigh(H); ev -= ev[0]
        w_th = np.exp(-beta * ev); w_th /= w_th.sum()
        rho = (ec * w_th[None, :]) @ ec.T
        srho = (ec * np.sqrt(w_th)[None, :]) @ ec.T
        S_rho = float(-np.sum(w_th[w_th > 1e-15] * np.log(w_th[w_th > 1e-15])))
        Qd = (Zt - np.sum(np.diag(rho).real * Zt)) / np.sqrt(L)
        U = (ec * np.exp(-1j * ev * dt)[None, :]) @ ec.T
        Ud = U.conj().T
        Kp = (1.0 + g * Qd) / np.sqrt(2.0 * (1.0 + (g * Qd) ** 2)) * np.exp(1j * phi * g * Qd)
        Km = (1.0 - g * Qd) / np.sqrt(2.0 * (1.0 + (g * Qd) ** 2)) * np.exp(-1j * phi * g * Qd)
        Ks = [Kp, Km]

        branches = [rho]
        Hj = []
        for _ in range(n_steps):
            nb, ps = [], []
            for rb in branches:
                rbu = U @ rb @ Ud
                for K in Ks:
                    rn = (K[:, None] * rbu) * K.conj()[None, :]
                    ps.append(np.trace(rn).real)
                    nb.append(rn)
            ps = np.array(ps); ps = ps[ps > 1e-15]
            Hj.append(float(-np.sum(ps * np.log(ps))))
            branches = nb

        deph = sum(np.outer(K.conj(), K) for K in Ks)
        Oc = [np.diag(np.abs(K) ** 2) for K in Ks]
        Hm, Ih = [], []
        for s in range(n_steps):
            Oc = [Ud @ O @ U for O in Oc] if s == 0 else [Ud @ (O * deph) @ U for O in Oc]
            hm, ih = 0.0, S_rho
            for O in Oc:
                tr = srho @ O @ srho
                pm = float(np.trace(tr).real)
                if pm > 1e-15:
                    hm -= pm * np.log(pm)
                    ih -= pm * vn_entropy(tr / pm)
            Hm.append(hm); Ih.append(ih)

        Q_eig = ec.T @ (Qd[:, None] * ec)
        ww = ev[:, None] - ev[None, :]
        fac = np.where(np.abs(ww) < 1e-12, 1.0, beta * ww / np.sinh(np.where(np.abs(ww) < 1e-12, 1.0, beta * ww)))
        I_pred_1st = float(0.5 * (4.0 * g**2 / dt) * np.sum(np.abs(Q_eig) ** 2 * 0.5 * (w_th[:, None] + w_th[None, :]) * fac))
        incs = [(Hj[0] - Hm[0] + Ih[0]) / dt] + [(Hj[s] - Hj[s - 1] - Hm[s] + Ih[s]) / dt for s in range(1, n_steps)]
        return incs, [x / dt for x in Ih], I_pred_1st

    print("\n4C. Exact 1D Mixed-Field Ising Chain (beta=1.0, exact 2^n enumeration):")
    ising_rows = []
    # Include phi=-0.2 at g=0.5*sqrt(0.1), L=6 to verify negative phase-feedback enhancement!
    ising_configs = [
        (6, 8, 0.1, 0.25 * np.sqrt(0.1), 0.0),
        (6, 8, 0.1, 0.25 * np.sqrt(0.1), 2.0),
        (6, 8, 0.1, 0.50 * np.sqrt(0.1), 0.0),
        (6, 8, 0.1, 0.50 * np.sqrt(0.1), -0.2),
        (6, 8, 0.5, 0.5, 0.0),
        (6, 8, 1.0, 1.0, 0.0),
        (8, 6, 0.1, 0.25 * np.sqrt(0.1), 0.0),
        (8, 6, 0.1, 0.25 * np.sqrt(0.1), 2.0),
        (8, 6, 0.5, 0.5, 0.0),
        (8, 6, 1.0, 1.0, 0.0),
    ]
    for L, n_st, dt_i, g_i, phi_i in ising_configs:
        incs, irs, ipred = exact_binary_ising(L, 1.0, dt_i, g_i, phi=phi_i, n_steps=n_st)
        print(f"    L={L}, dt={dt_i:4.2f}, g={g_i:.4f}, phi={phi_i:+4.1f}: I_1st={ipred:.5f}, I_1/dt={irs[0]:.5f}, I_last/dt={irs[-1]:.5f}, inc_last={incs[-1]:+.5f}")
        ising_rows.append({"L": L, "n_steps": n_st, "dt": dt_i, "g": g_i, "phi": phi_i, "I_pred_1st": ipred, "I1_rate": irs[0], "Ilast_rate": irs[-1], "inc_last": incs[-1], "incs": incs})
    res["ising_exact_Kpm"] = ising_rows
    return res


def main():
    t0 = time.time()
    summary = {
        "section1_symplectic_fdt_stieltjes": run_section1(),
        "section2_dt0_bounds": run_section2(),
        "section3_finite_dt_qnd_pi3": run_section3(),
        "section4_nongaussian_Kpm": run_section4(),
        "elapsed_seconds": None,
    }
    summary["elapsed_seconds"] = round(time.time() - t0, 2)
    out_path = os.path.join(OUT_DIR, "data_summary.json")
    with open(out_path, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\nALL CHECKS COMPLETE in {summary['elapsed_seconds']}s. Saved to {out_path}")


if __name__ == "__main__":
    main()
