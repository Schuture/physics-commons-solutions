#!/usr/bin/env python3
"""
Part 1: Exact Bulk Equilibrium Screening Lengths, Complete Complex Pole Census,
and Cauchy Argument-Principle Certification for Concentrated Electrolytes
(Restricted Primitive Model, Size-Asymmetric 1:1 PM, and 3:1 Multivalent PM).

Solves:
  1. Exact analytical MSA (Waisman-Lebowitz) for symmetric 1:1 RPM.
  2. Converged Ornstein-Zernike + Hypernetted-Chain (OZ+HNC) using Ng's exact
     long-range/short-range Coulomb split and Anderson acceleration.
  3. Exact complex-plane analytic continuation of Delta(k) = det[I - R^{1/2} C(k) R^{1/2}]
     and Cauchy Argument-Principle winding-number certification of zero poles in
     0 < Im(k) < kappa_Re,1 - delta.
  4. Full convergence tables in N_r and R_max, plus Stillinger-Lovett 0th & 2nd
     moment checks.
"""
import os
import json
import time
import numpy as np
from scipy.fft import dst
from scipy.special import erf, erfc
from scipy.optimize import root

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")


# =============================================================================
# 1. Exact Analytical MSA for Symmetric 1:1 RPM
# =============================================================================
def msa_rpm_params(gamma_B, rho_star):
    """Return kappa_D*a, Gamma_MSA*a, B for 1:1 RPM (units a=1)."""
    kappa_D = np.sqrt(4.0 * np.pi * gamma_B * rho_star)
    Gamma = 0.5 * (np.sqrt(1.0 + 2.0 * kappa_D) - 1.0)
    B = Gamma / (1.0 + Gamma)
    return kappa_D, Gamma, B


def msa_rpm_cqq_short(r, gamma_B, rho_star):
    """c_qq(r) + gamma_B/r on r > 0 (compact support r < 1 in MSA)."""
    _, _, B = msa_rpm_params(gamma_B, rho_star)
    out = np.zeros_like(r, dtype=np.float64)
    m = r < 1.0
    out[m] = gamma_B / r[m] - gamma_B * (2.0 * B - B * B * r[m])
    return out


def msa_rpm_f_complex(k, gamma_B, rho_star):
    """
    Exact entire function f(k) = k^2 * Delta_qq^{MSA}(k) = k^2 * (1 - rho * c_hat_qq(k))
    for symmetric 1:1 RPM (a=1).
    Derivation:
      c_qq(r) = -gamma_B/r + c_qq^rem(r), with c_qq^rem(r) = 0 for r >= 1,
      c_qq^rem(r) = gamma_B*(1/r - 2B + B^2 r) for r < 1.
      Using int_0^1 r sin(kr) c_qq^rem(r) dr:
        I0 = int_0^1 sin(kr) dr = (1 - cos k) / k
        I1 = int_0^1 r sin(kr) dr = (sin k - k cos k) / k^2
        I2 = int_0^1 r^2 sin(kr) dr = (2k sin k - (k^2 - 2) cos k - 2) / k^3
      c_hat_qq^rem(k) = (4*pi*gamma_B / k) * (I0 - 2B*I1 + B^2*I2)
      Delta_qq(k) = 1 + kappa_D^2/k^2 - rho * c_hat_qq^rem(k)
      f(k) = k^2 * Delta_qq(k) = k^2 + kappa_D^2 * (1 - k * (I0 - 2B*I1 + B^2*I2))
    Verified against series at k->0: f(0) = kappa_D^2 * (1 - 0) = kappa_D^2 > 0,
    and Stillinger-Lovett: lim_{k->0} S_qq(k)/(k^2/kappa_D^2) = 1.
    """
    kappa_D, _, B = msa_rpm_params(gamma_B, rho_star)
    k = np.asarray(k, dtype=np.complex128)
    # Use Taylor series for |k| < 1e-3 to avoid catastrophic cancellation
    small = np.abs(k) < 1e-3
    res = np.empty_like(k, dtype=np.complex128)

    if np.any(~small):
        ks = k[~small]
        sk = np.sin(ks)
        ck = np.cos(ks)
        # k * I0 = 1 - cos k
        t0 = 1.0 - ck
        # k * I1 = (sin k - k cos k) / k
        t1 = (sk - ks * ck) / ks
        # k * I2 = (2k sin k - (k^2 - 2) cos k - 2) / k^2
        t2 = (2.0 * ks * sk - (ks * ks - 2.0) * ck - 2.0) / (ks * ks)
        bracket = 1.0 - (t0 - 2.0 * B * t1 + B * B * t2)
        res[~small] = ks * ks + (kappa_D ** 2) * bracket

    if np.any(small):
        ks = k[small]
        k2 = ks * ks
        k4 = k2 * k2
        # Taylor expansions:
        # k*I0 = k^2/2 - k^4/24 + k^6/720
        # k*I1 = k^2/3 - k^4/30 + k^6/840
        # k*I2 = k^2/4 - k^4/36 + k^6/960
        t0 = k2 / 2.0 - k4 / 24.0 + (k4 * k2) / 720.0
        t1 = k2 / 3.0 - k4 / 30.0 + (k4 * k2) / 840.0
        t2 = k2 / 4.0 - k4 / 36.0 + (k4 * k2) / 960.0
        bracket = 1.0 - (t0 - 2.0 * B * t1 + B * B * t2)
        res[small] = k2 + (kappa_D ** 2) * bracket

    return res


def msa_rpm_rhqq(r, gamma_B, rho_star, N_fft=32768, R_max=160.0):
    """Exact r*h_qq(r) for 1:1 RPM MSA via fine DST inversion of exact S_qq(k)."""
    dr = R_max / N_fft
    M = N_fft - 1
    k = np.pi * np.arange(1, M + 1) / R_max
    fk = msa_rpm_f_complex(k, gamma_B, rho_star).real
    Delta = fk / (k * k)
    # h_hat_qq(k) = (S_qq(k) - 1) / rho = (1/Delta - 1) / rho
    h_hat = (1.0 / Delta - 1.0) / rho_star
    # r * h(r) = (1 / (2*pi^2)) * int_0^inf k * h_hat(k) * sin(k*r) dk
    # With DST-I: dst_k[n] = 2 * sum_{m=1}^{M} x_m sin(pi * m * n / N_fft)
    dk = np.pi / R_max
    rh_grid = (dk / (4.0 * np.pi * np.pi)) * dst(k * h_hat, type=1)
    r_grid = dr * np.arange(1, M + 1)
    return np.interp(r, r_grid, rh_grid)


# =============================================================================
# 2. Converged Multicomponent OZ + HNC Solver (Ng Split + Anderson Mixing)
# =============================================================================
def solve_hnc_pm(gamma_B, rho_species, z_species, diam_species,
                 N_grid=16384, R_max=80.0, alpha_ng=1.0,
                 tol=1e-13, max_iter=1500, anderson_m=8, mix_init=0.15,
                 gamma_init=None):
    """
    Solve M-component Primitive Model OZ+HNC to machine precision.
    Units: reference diameter a = 1.
    Returns dict with r, k, g, h, c_s, gamma_s, S_qq, residuals, SL checks.
    """
    rho = np.asarray(rho_species, dtype=np.float64)
    z = np.asarray(z_species, dtype=np.float64)
    diam = np.asarray(diam_species, dtype=np.float64)
    Mcomp = len(rho)
    assert abs(np.dot(rho, z)) < 1e-12, "Electroneutrality violated"

    dr = R_max / N_grid
    M = N_grid - 1
    r = dr * np.arange(1, M + 1)
    dk = np.pi / R_max
    k = dk * np.arange(1, M + 1)

    # Pair hard-core diameters and Ng-split potentials
    a_mat = 0.5 * (diam[:, None] + diam[None, :])
    zz = z[:, None] * z[None, :]
    erfc_ar_r = erfc(alpha_ng * r) / r
    phi_L_k = (4.0 * np.pi * gamma_B / (k * k)) * np.exp(-k * k / (4.0 * alpha_ng * alpha_ng))

    # Build pair indices (symmetric upper triangle)
    pairs = [(i, j) for i in range(Mcomp) for j in range(i, Mcomp)]
    npairs = len(pairs)

    core_mask = np.zeros((npairs, M), dtype=bool)
    u_s = np.zeros((npairs, M), dtype=np.float64)
    zz_pair = np.zeros(npairs, dtype=np.float64)
    for idx, (i, j) in enumerate(pairs):
        core_mask[idx] = r < a_mat[i, j]
        zz_pair[idx] = zz[i, j]
        u_s[idx] = zz[i, j] * gamma_B * erfc_ar_r

    if gamma_init is not None:
        gamma_s = gamma_init.copy()
    else:
        gamma_s = np.zeros((npairs, M), dtype=np.float64)

    sqrt_rho = np.sqrt(rho)
    eye_M = np.eye(Mcomp)

    def oz_step(gs):
        # HNC closure: h = -1 inside core, exp(-u_s + gs) - 1 outside
        arg = np.clip(-u_s + gs, -50.0, 50.0)
        h = np.exp(arg) - 1.0
        h[core_mask] = -1.0
        cs = h - gs

        # 3D radial FT: f_hat(k) = (4*pi/k) * int_0^inf r f(r) sin(kr) dr
        # DST-I gives 2 * sum r_n f(r_n) sin(pi n m / N_grid), so multiply by 2*pi*dr/k
        cs_hat = (2.0 * np.pi * dr / k)[None, :] * dst(r[None, :] * cs, type=1, axis=1)

        # Solve OZ at every k: [I - R^{1/2} C_hat R^{1/2}] H_sym = R^{1/2} C_hat R^{1/2}
        # Vectorized for Mcomp == 2 (exact 2x2 closed form -> blazing fast!)
        if Mcomp == 2:
            c00 = cs_hat[0] - zz_pair[0] * phi_L_k
            c01 = cs_hat[1] - zz_pair[1] * phi_L_k
            c11 = cs_hat[2] - zz_pair[2] * phi_L_k
            a00 = 1.0 - rho[0] * c00
            a11 = 1.0 - rho[1] * c11
            a01 = -rho[1] * c01
            a10 = -rho[0] * c01
            det = a00 * a11 - a01 * a10
            # H = A^{-1} C
            h00 = (a11 * c00 - a01 * c01) / det
            h01 = (a11 * c01 - a01 * c11) / det
            h11 = (-a10 * c01 + a00 * c11) / det
            gs_hat = np.vstack([h00 - cs_hat[0], h01 - cs_hat[1], h11 - cs_hat[2]])
        else:
            gs_hat = np.zeros_like(cs_hat)
            for ik in range(M):
                C = np.zeros((Mcomp, Mcomp))
                for idx, (i, j) in enumerate(pairs):
                    val = cs_hat[idx, ik] - zz_pair[idx] * phi_L_k[ik]
                    C[i, j] = val
                    C[j, i] = val
                A = eye_M - C * rho[None, :]
                H = np.linalg.solve(A, C)
                for idx, (i, j) in enumerate(pairs):
                    gs_hat[idx, ik] = H[i, j] - cs_hat[idx, ik]

        # Inverse 3D radial FT: f(r) = (1/(2*pi^2 r)) int_0^inf k f_hat(k) sin(kr) dk
        gs_new = (dk / (4.0 * np.pi * np.pi * r))[None, :] * dst(k[None, :] * gs_hat, type=1, axis=1)
        return gs_new, h, cs, cs_hat

    # Anderson acceleration
    X_hist = []
    F_hist = []
    res_norm = 1.0
    for it in range(max_iter):
        gs_out, h, cs, cs_hat = oz_step(gamma_s)
        F = gs_out - gamma_s
        res_norm = float(np.max(np.abs(F)))
        if res_norm < tol:
            gamma_s = gs_out
            break

        # Adaptive damping early on
        beta = mix_init if it < 20 or res_norm > 0.1 else 0.5
        x_flat = gamma_s.ravel()
        f_flat = F.ravel()

        if len(F_hist) >= 1 and res_norm < 1.0:
            # Anderson update
            mk = min(len(F_hist), anderson_m)
            dF = np.column_stack([f_flat - F_hist[-1 - j] for j in range(mk)])
            dX = np.column_stack([x_flat - X_hist[-1 - j] for j in range(mk)])
            try:
                # Regularized least squares
                G = dF.T @ dF + 1e-14 * np.trace(dF.T @ dF) * np.eye(mk)
                rhs = dF.T @ f_flat
                theta = np.linalg.solve(G, rhs)
                x_new = (x_flat - dX @ theta) + beta * (f_flat - dF @ theta)
            except np.linalg.LinAlgError:
                x_new = x_flat + beta * f_flat
            gamma_next = x_new.reshape(gamma_s.shape)
        else:
            gamma_next = gamma_s + beta * F

        X_hist.append(x_flat)
        F_hist.append(f_flat)
        if len(X_hist) > anderson_m + 1:
            X_hist.pop(0)
            F_hist.pop(0)

        gamma_s = gamma_next

    # Final evaluation
    _, h, cs, cs_hat = oz_step(gamma_s)
    # Reconstruct full 2x2 matrices for diagnostics
    c00 = cs_hat[0] - zz_pair[0] * phi_L_k
    c01 = cs_hat[1] - zz_pair[1] * phi_L_k
    c11 = cs_hat[2] - zz_pair[2] * phi_L_k
    a00 = 1.0 - rho[0] * c00
    a11 = 1.0 - rho[1] * c11
    a01 = -rho[1] * c01
    a10 = -rho[0] * c01
    det = a00 * a11 - a01 * a10
    h00 = (a11 * c00 - a01 * c01) / det
    h01 = (a11 * c01 - a01 * c11) / det
    h11 = (-a10 * c01 + a00 * c11) / det

    I_ion = np.dot(rho, z * z)
    kappa_D = np.sqrt(4.0 * np.pi * gamma_B * I_ion)
    S_qq = (
        z[0] ** 2 * (rho[0] + rho[0] ** 2 * h00)
        + 2.0 * z[0] * z[1] * rho[0] * rho[1] * h01
        + z[1] ** 2 * (rho[1] + rho[1] ** 2 * h11)
    ) / I_ion

    # Stillinger-Lovett 2nd moment check: S_qq(k) / (k/kappa_D)^2 -> 1 as k -> 0
    sl2_ratio = float(S_qq[0] / ((k[0] / kappa_D) ** 2))
    sl2_ratio_k2 = float(S_qq[1] / ((k[1] / kappa_D) ** 2))
    # Extrapolate to k=0 using quadratic fit in k^2: S_qq/k^2 = c0 + c2*k^2
    y1, y2 = sl2_ratio, sl2_ratio_k2
    sl2_extrap = float((4.0 * y1 - y2) / 3.0)

    # Radial charge correlation g_qq(r) = (rho_0^2 z_0^2 h_00 + 2 rho_0 rho_1 z_0 z_1 h_01 + rho_1^2 z_1^2 h_11) / (rho_0 z_0^2 + rho_1 z_1^2)^2 * ...
    # Standard definition for 1:1 symmetric: g_qq(r) = g++ + g-- - 2 g+- = h++ + h-- - 2 h+-
    # General charge-charge correlation: h_qq(r) = sum_{i,j} (rho_i z_i)(rho_j z_j) h_ij / (I_ion * rho_tot)
    # Wait: for 1:1 symmetric (rho0=rho1=rho/2, z=+1,-1, I_ion=rho):
    # h_qq_std = 0.5*(h00 + h11 - 2*h01) = h++ - h+- so that h_hat_qq = (S_qq - 1)/rho,
    # and Baker et al. Eq.(5): g_qq = g++ + g-- - 2*g+- = 2*h_qq_std.
    h_qq = (
        (rho[0] * z[0]) ** 2 * h[0]
        + 2.0 * (rho[0] * z[0]) * (rho[1] * z[1]) * h[1]
        + (rho[1] * z[1]) ** 2 * h[2]
    ) / (0.25 * (I_ion ** 2))  # equals h++ + h-- - 2 h+- for symmetric 1:1

    # Also compute exact 0th moment integral: 4*pi*int r^2 sum_j rho_j z_j h_{ij}(r) dr = -z_i
    q0_0 = 4.0 * np.pi * np.sum(r * r * (rho[0] * z[0] * h[0] + rho[1] * z[1] * h[1])) * dr
    q0_1 = 4.0 * np.pi * np.sum(r * r * (rho[0] * z[0] * h[1] + rho[1] * z[1] * h[2])) * dr

    return {
        "r": r, "k": k, "dr": dr, "dk": dk,
        "h": h, "cs": cs, "gamma_s": gamma_s,
        "h_qq": h_qq, "S_qq": S_qq,
        "kappa_D": float(kappa_D), "gamma_B": float(gamma_B),
        "rho": rho, "z": z, "diam": diam, "alpha_ng": float(alpha_ng),
        "residual": res_norm, "iters": it + 1,
        "sl2_k1": sl2_ratio, "sl2_extrap": sl2_extrap,
        "q0_err": float(max(abs(q0_0 + z[0]), abs(q0_1 + z[1]))),
    }


def solve_hnc_with_continuation(gamma_B, rho_species, z_species, diam_species,
                                N_grid=16384, R_max=80.0, tol=1e-13, n_steps=None):
    """Homotopy continuation in gamma_B (and/or rho) for high coupling/density."""
    if n_steps is None:
        max_z = max(abs(z) for z in z_species)
        eff_g = gamma_B * (max_z ** 2)
        n_steps = max(1, int(np.ceil(eff_g / 2.5)))
    gs = None
    res = None
    for s in range(1, n_steps + 1):
        frac = s / n_steps
        g_cur = gamma_B * frac
        t_cur = tol if s == n_steps else 1e-7
        res = solve_hnc_pm(
            g_cur, rho_species, z_species, diam_species,
            N_grid=N_grid, R_max=R_max, tol=t_cur, gamma_init=gs
        )
        gs = res["gamma_s"]
    return res


# =============================================================================
# 3. Complex-Plane Analytic Continuation & Cauchy Argument Principle
# =============================================================================
def hnc_eval_f_complex(k_arr, sol, channel="full"):
    """
    Evaluate analytic function f(k) = k^2 * det[I - R C(k)] in complex k-plane
    from converged HNC short-range c^s(r) using exact Fourier-sine quadrature
    with trapezoidal/Simpson rule (exact for band-limited / exponentially decaying c^s).
    For symmetric 1:1 RPM:
      channel="qq": f_qq(k) = k^2 * (1 - rho * c_hat_qq(k))
      channel="nn": f_nn(k) = 1 - rho * c_hat_nn(k)
    For general 2-component PM:
      channel="full": f(k) = k^2 * det[I - R * C_hat(k)]
    Note: c^s(r) decays as O(exp(-2 * kappa_Re,1 * r)), so the integral converges
    analytically in |Im(k)| < 2 * kappa_Re,1!
    We truncate integration at R_int where |r * c^s(r)| * exp(Im(k)*r) < 1e-16
    (or R_max/2 safely) to avoid numerical overflow of sinh(Im(k)*r) * roundoff noise!
    """
    r = sol["r"]
    dr = sol["dr"]
    cs = sol["cs"]
    rho = sol["rho"]
    z = sol["z"]
    gamma_B = sol["gamma_B"]
    alpha_ng = sol["alpha_ng"]

    k_arr = np.asarray(k_arr, dtype=np.complex128)
    max_im = float(np.max(np.abs(k_arr.imag)))

    # Safe cutoff radius where |r * c^s(r)| has decayed to noise floor (~1e-13)
    cs_env = np.max(np.abs(r[None, :] * cs), axis=0)
    sig_idx = np.where(cs_env > 1e-12)[0]
    r_sig = float(r[sig_idx[-1]]) if len(sig_idx) > 0 else 10.0
    if max_im > 1e-9:
        r_safe = min(r_sig, 22.0 / max_im)
    else:
        r_safe = r_sig
    r_cut = max(min(r_safe, float(sol["r"][-1]) * 0.5), 2.5)
    m_int = r <= r_cut
    rr = r[m_int]
    # Simpson-like weights (trapezoidal on uniform grid starting at dr, with exact endpoint handling)
    # At r = a_ij there is a discontinuity in c^s(r)! Wait: standard DST uses midpoint/grid samples;
    # to be 100% consistent with the discrete OZ grid (zero discretization mismatch!), the exact
    # discrete Fourier transform corresponding to DST-I on r_n = n*dr is:
    #   c_hat^s(k) = (4*pi*dr / k) * sum_{n=1}^{M_cut} r_n * c^s(r_n) * sin(k * r_n)
    # Let's check: at real k = k_m, this reproduces cs_hat identically to machine precision!
    rc0 = rr * cs[0, m_int]
    rc1 = rr * cs[1, m_int]
    rc2 = rr * cs[2, m_int]

    # Vectorized evaluation in chunks to keep RAM tiny
    out = np.empty(k_arr.shape, dtype=np.complex128)
    flat_k = k_arr.ravel()
    flat_out = out.ravel()
    chunk = 128
    for i0 in range(0, len(flat_k), chunk):
        kc = flat_k[i0:i0 + chunk]
        # sin(k * r) matrix: (chunk, len(rr))
        S = np.sin(np.outer(kc, rr))
        # Handle k near 0 safely: sin(k*r)/k -> r
        small = np.abs(kc) < 1e-5
        scale = np.empty_like(kc)
        scale[~small] = (4.0 * np.pi * dr) / kc[~small]
        scale[small] = 4.0 * np.pi * dr
        if np.any(small):
            S[small] = np.outer(np.ones(np.sum(small)), rr) * (
                1.0 - np.outer(kc[small] ** 2, rr ** 2) / 6.0
            )

        c00_s = scale * (S @ rc0)
        c01_s = scale * (S @ rc1)
        c11_s = scale * (S @ rc2)

        exp_arg = -(kc * kc) / (4.0 * alpha_ng * alpha_ng)
        exp_arg = np.clip(exp_arg.real, -500.0, 150.0) + 1j * exp_arg.imag
        exp_g = np.exp(exp_arg)
        # k^2 * phi_L(k) = 4*pi*gamma_B * exp(-k^2/(4*alpha^2))
        k2_phi = 4.0 * np.pi * gamma_B * exp_g

        if channel == "qq":
            # Symmetric 1:1: c_qq^s = 0.5*(c00^s - c01^s), phi_qq = phi_L (z=+1,-1 => zz_++ - zz_+- = 2 -> 0.5*2 = 1)
            cqq_s = 0.5 * (c00_s - c01_s)
            rho_tot = rho[0] + rho[1]
            # k^2 * (1 - rho*(cqq_s - phi_L)) = k^2*(1 - rho*cqq_s) + rho * k2_phi
            flat_out[i0:i0 + chunk] = kc * kc * (1.0 - rho_tot * cqq_s) + rho_tot * k2_phi
        elif channel == "nn":
            cnn_s = 0.5 * (c00_s + c01_s)
            rho_tot = rho[0] + rho[1]
            flat_out[i0:i0 + chunk] = 1.0 - rho_tot * cnn_s
        else:
            # Exact k^2 * det[I - R C(k)] with cancellation of 1/k^4 term!
            # Since C = C^s - (z z^T) * phi_L, matrix determinant lemma gives:
            # det(I - R C^s + R z z^T phi_L) = det(I - R C^s) + phi_L * [z^T adj(I - R C^s) R z]
            # Multiply by k^2:
            a00 = 1.0 - rho[0] * c00_s
            a11 = 1.0 - rho[1] * c11_s
            a01 = -rho[1] * c01_s
            a10 = -rho[0] * c01_s
            det_s = a00 * a11 - a01 * a10
            # z^T adj(A) R z = a11*(rho0 z0^2) + a00*(rho1 z1^2) - (a01*rho1 + a10*rho0)*z0*z1
            # Wait: adj(A) = [[a11, -a01], [-a10, a00]]; (R z) = [rho0 z0, rho1 z1]^T
            # Actually det(A + u v^T) = det(A) + v^T adj(A) u where u = R z = [rho0 z0, rho1 z1], v = z = [z0, z1]:
            # v^T adj(A) u = z0*(a11*rho0*z0 - a01*rho1*z1) + z1*(-a10*rho0*z0 + a00*rho1*z1)
            quad = (
                a11 * rho[0] * z[0] ** 2
                + a00 * rho[1] * z[1] ** 2
                - (a01 * rho[1] + a10 * rho[0]) * z[0] * z[1]
            )
            flat_out[i0:i0 + chunk] = kc * kc * det_s + k2_phi * quad

    return out


def cauchy_winding_number(f_func, x_min, x_max, y_min, y_max, n_seg=400):
    """
    Compute exact Cauchy Argument Principle winding number
      N = (1 / 2*pi) * Delta_C arg f(k)
    around counterclockwise rectangle [x_min, x_max] x [y_min, y_max].
    Returns (N_float, min_abs_f_on_contour, max_step_dtheta).
    """
    # Build closed contour
    t_b = np.linspace(x_min, x_max, n_seg, endpoint=False) + 1j * y_min
    t_r = x_max + 1j * np.linspace(y_min, y_max, n_seg, endpoint=False)
    t_t = np.linspace(x_max, x_min, n_seg, endpoint=False) + 1j * y_max
    t_l = x_min + 1j * np.linspace(y_max, y_min, n_seg, endpoint=False)
    contour = np.concatenate([t_b, t_r, t_t, t_l, [t_b[0]]])

    vals = f_func(contour)
    min_abs = float(np.min(np.abs(vals)))
    # Step-by-step phase differences via angle(f_{j+1} / f_j)
    ratios = vals[1:] / vals[:-1]
    dtheta = np.angle(ratios)
    max_step = float(np.max(np.abs(dtheta)))
    # Refine automatically if phase jumps > 0.3 rad
    if max_step > 0.3 and n_seg < 3200:
        return cauchy_winding_number(f_func, x_min, x_max, y_min, y_max, n_seg=n_seg * 2)
    winding = float(np.sum(dtheta) / (2.0 * np.pi))
    return winding, min_abs, max_step


def find_poles_in_rect(f_func, x_min, x_max, y_min, y_max, nx=35, ny=25):
    """Find all distinct zeros of f(k) in [x_min, x_max] x [y_min, y_max] via grid + Newton/Powell."""
    xs = np.linspace(x_min, x_max, nx)
    ys = np.linspace(y_min, y_max, ny)
    # Evaluate row-by-row in y so analytic-continuation r_cut adapts cleanly to each Im(k)
    Fgrid = np.empty((nx, ny), dtype=np.float64)
    for j, y in enumerate(ys):
        Fgrid[:, j] = np.abs(f_func(xs + 1j * y))

    # Local minima in 3x3 neighborhood + boundary-adjacent seeds
    seeds = []
    for i in range(nx):
        for j in range(ny):
            i0, i1 = max(0, i - 1), min(nx, i + 2)
            j0, j1 = max(0, j - 1), min(ny, j + 2)
            if Fgrid[i, j] <= np.min(Fgrid[i0:i1, j0:j1]) * 1.0001:
                seeds.append((xs[i], ys[j]))
    # Add pure imaginary and near-imaginary seeds explicitly (catches near-Kirkwood doublets)
    if x_min <= 0.0 <= x_max:
        for y in ys:
            seeds.append((0.0, y))
            if x_max >= 0.08:
                seeds.append((0.06, y))

    poles = []
    x_bound = max(200.0, 5.0 * max(abs(x_min), abs(x_max)))
    y_bound = max(80.0, 5.0 * max(abs(y_min), abs(y_max)))
    def obj(xy):
        if (not np.isfinite(xy[0])) or (not np.isfinite(xy[1])) or abs(xy[0]) > x_bound or abs(xy[1]) > y_bound:
            return [1e12, 1e12]
        val = f_func(np.array([xy[0] + 1j * xy[1]]))[0]
        if not (np.isfinite(val.real) and np.isfinite(val.imag)):
            return [1e12, 1e12]
        return [val.real, val.imag]

    for sx, sy in seeds:
        sol = root(obj, [sx, sy], method="hybr", tol=1e-13)
        if not sol.success:
            continue
        xr, yr = float(sol.x[0]), float(sol.x[1])
        if not (x_min - 1e-6 <= xr <= x_max + 1e-6 and y_min - 1e-6 <= yr <= y_max + 1e-6):
            continue
        res = abs(f_func(np.array([xr + 1j * yr]))[0])
        if res > 1e-9:
            continue
        if abs(xr) < 1e-9:
            xr = 0.0
        # Deduplicate
        dup = False
        for px, py, _ in poles:
            if abs(px - xr) < 1e-5 and abs(py - yr) < 1e-5:
                dup = True
                break
        if not dup:
            poles.append((xr, yr, float(res)))

    poles.sort(key=lambda p: (p[1], abs(p[0])))
    return poles


def compute_pole_residues_msa(poles, gamma_B, rho_star):
    """Compute exact amplitude A_j and phase phi_j for MSA poles:
    r*h_qq(r) = sum_j A_j exp(-kappa_Re r) cos(kappa_Im r + phi_j)
    using r*h_qq(r) = (1/(2*pi^2)) int_{-inf}^{inf} (k/2i) h_hat(k) e^{ikr} dk
                    = (1/2*pi) sum_{Im k_j > 0} Res[k * h_hat(k) * e^{ikr}]
    Since h_hat(k) = (1/Delta - 1)/rho = (k^2/f(k) - 1)/rho,
    Res_{k_j}[k * h_hat(k)] = k_j^3 / (rho * f'(k_j)).
    """
    eps = 1e-7
    out = []
    for xr, yr, _ in poles:
        if xr < -1e-7:
            continue
        kj = xr + 1j * yr
        fp = (msa_rpm_f_complex(kj + eps, gamma_B, rho_star) -
              msa_rpm_f_complex(kj - eps, gamma_B, rho_star)) / (2.0 * eps)
        res_k = (kj ** 3) / (rho_star * fp)
        # Contribution to r * g_qq(r) = 2 * r * h_qq(r):
        # For a single pure imaginary pole (xr == 0): (1/(2*pi)) * res_k * e^{-yr r} (real)
        # For a symmetric pair (+xr + i*yr, -xr + i*yr): 2 * Re[(1/(2*pi)) * res_k * e^{i xr r}] * e^{-yr r}
        # Multiply by 2 for g_qq = 2 * h_qq_std
        mult = 1.0 if abs(xr) < 1e-7 else 2.0
        coeff = (mult / np.pi) * res_k
        amp = float(np.abs(coeff))
        phi = float(np.angle(coeff))
        out.append({
            "kappa_Im": xr, "kappa_Re": yr,
            "lambda": 1.0 / yr,
            "wavelength": (2.0 * np.pi / xr) if xr > 1e-7 else np.inf,
            "amp_rgqq": amp, "phase": phi,
        })
    return out


# =============================================================================
# 4. Main Run: Convergence Study, Phase Scans & Pole Certification
# =============================================================================
def main():
    t0 = time.time()
    out_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data")
    os.makedirs(out_dir, exist_ok=True)

    results = {}

    # -------------------------------------------------------------------------
    # A. Grid & Domain Convergence Table (HNC RPM at Gamma=5.0, a/lambda_D=4.0)
    # -------------------------------------------------------------------------
    print("=== A. HNC Grid/Domain Convergence Study (RPM Gamma=5.0, a/lD=4.0) ===")
    g_conv = 5.0
    x_conv = 4.0  # a / lambda_D
    rho_conv = (x_conv ** 2) / (4.0 * np.pi * g_conv)
    conv_table = []
    for R_max in [32.0, 64.0, 128.0]:
        for N_grid in [4096, 8192, 16384, 32768]:
            if R_max == 32.0 and N_grid == 32768:
                continue
            if R_max == 128.0 and N_grid == 4096:
                continue
            sol = solve_hnc_with_continuation(
                g_conv, [0.5 * rho_conv, 0.5 * rho_conv], [1.0, -1.0], [1.0, 1.0],
                N_grid=N_grid, R_max=R_max, tol=1e-13
            )
            f_qq = lambda z: hnc_eval_f_complex(z, sol, channel="qq")
            poles = find_poles_in_rect(f_qq, 0.0, 8.0, 0.05, 2.5, nx=24, ny=16)
            k_im, k_re, p_res = poles[0]
            lam = 1.0 / k_re
            # Certify zero poles in [0, 15] x [1e-4, k_re - 0.05]
            w0, minf, _ = cauchy_winding_number(f_qq, -15.0, 15.0, 1e-4, k_re - 0.05, n_seg=300)
            row = {
                "R_max": R_max, "N_grid": N_grid, "dr": R_max / N_grid,
                "residual": sol["residual"], "sl2_extrap": sol["sl2_extrap"],
                "q0_err": sol["q0_err"],
                "kappa_Re": k_re, "kappa_Im": k_im, "lambda_over_a": lam,
                "winding_below_lead": w0, "min_abs_f": minf,
            }
            conv_table.append(row)
            print(f"  R={R_max:5.1f} N={N_grid:5d} dr={R_max/N_grid:.5f} | "
                  f"lam/a={lam:.8f} kIm={k_im:.8f} | SL2={sol['sl2_extrap']:.8f} | W0={w0:.2e}")
    results["convergence_hnc"] = conv_table

    # -------------------------------------------------------------------------
    # B. Full Symmetric 1:1 RPM Scan (MSA & HNC) across Gamma & a/lambda_D
    # -------------------------------------------------------------------------
    print("\n=== B. Symmetric 1:1 RPM Scan (MSA & HNC + Argument Principle) ===")
    rpm_scan = []
    # Cover aqueous 1:1 (Gamma=1.68, 3.5), concentrated/IL (Gamma=5.0, 8.0, 12.0)
    gammas_rpm = [1.68, 3.5, 5.0, 8.0]
    x_grid = [0.3, 0.6, 1.0, 1.3, 1.6, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 6.0, 7.0]

    for gB in gammas_rpm:
        gs_prev = None
        for x in x_grid:
            rho_tot = (x * x) / (4.0 * np.pi * gB)
            eta = (np.pi / 6.0) * rho_tot
            if eta > 0.44:
                continue  # above liquid packing limit
            # 1. Exact MSA poles + winding
            f_msa = lambda z, gB=gB, rt=rho_tot: msa_rpm_f_complex(z, gB, rt)
            p_msa = find_poles_in_rect(f_msa, 0.0, 10.0, 0.02, 4.0, nx=30, ny=20)
            msa_im, msa_re, _ = p_msa[0]
            msa_lam = 1.0 / msa_re
            w_msa_below, _, _ = cauchy_winding_number(f_msa, -20.0, 20.0, 1e-4, msa_re * 0.92, n_seg=300)
            # Also count poles up to 1.8 * msa_re
            w_msa_above, _, _ = cauchy_winding_number(f_msa, -20.0, 20.0, 1e-4, msa_re * 1.15, n_seg=300)

            # 2. Converged HNC (N=16384, R_max=64)
            if gs_prev is not None:
                sol = solve_hnc_pm(
                    gB, [0.5 * rho_tot, 0.5 * rho_tot], [1.0, -1.0], [1.0, 1.0],
                    N_grid=16384, R_max=64.0, tol=1e-13, gamma_init=gs_prev
                )
                if sol["residual"] > 1e-11:
                    sol = solve_hnc_with_continuation(
                        gB, [0.5 * rho_tot, 0.5 * rho_tot], [1.0, -1.0], [1.0, 1.0],
                        N_grid=16384, R_max=64.0, tol=1e-13
                    )
            else:
                sol = solve_hnc_with_continuation(
                    gB, [0.5 * rho_tot, 0.5 * rho_tot], [1.0, -1.0], [1.0, 1.0],
                    N_grid=16384, R_max=64.0, tol=1e-13
                )
            gs_prev = sol["gamma_s"]

            f_qq = lambda z, sol=sol: hnc_eval_f_complex(z, sol, channel="qq")
            f_nn = lambda z, sol=sol: hnc_eval_f_complex(z, sol, channel="nn")
            y_hi = min(3.0, max(1.6 * msa_re, 1.0))
            p_qq = find_poles_in_rect(f_qq, 0.0, 8.0, 0.02, y_hi, nx=24, ny=18)
            if not p_qq:
                p_qq = find_poles_in_rect(f_qq, 0.0, 8.0, 0.02, 4.2, nx=28, ny=24)
            if not p_qq:
                print(f"  G={gB} a/lD={x}: pole search failed, skipping")
                continue
            p_nn = find_poles_in_rect(f_nn, 0.0, 8.0, 0.05, 3.8, nx=24, ny=20)

            hnc_im, hnc_re, _ = p_qq[0]
            hnc_lam = 1.0 / hnc_re
            nn_im, nn_re, _ = p_nn[0] if len(p_nn) > 0 else (0.0, np.inf, 0.0)
            nn_lam = (1.0 / nn_re) if len(p_nn) > 0 else 0.0

            # Cauchy Argument Principle certificate in strip 0 < Im(k) < 0.92 * hnc_re
            w_hnc_below, minf_hnc, _ = cauchy_winding_number(
                f_qq, -20.0, 20.0, 1e-4, hnc_re * 0.92, n_seg=300
            )
            w_hnc_inc, _, _ = cauchy_winding_number(
                f_qq, -20.0, 20.0, 1e-4, min(hnc_re * 1.15, hnc_re * 1.85), n_seg=300
            )

            entry = {
                "gamma_B": gB, "a_over_lD": x, "rho_star": rho_tot, "eta": eta,
                "msa_lambda_over_a": msa_lam, "msa_lambda_over_lD": msa_lam * x,
                "msa_kIm": msa_im, "msa_kRe": msa_re,
                "msa_winding_below": w_msa_below, "msa_winding_inc": w_msa_above,
                "hnc_lambda_over_a": hnc_lam, "hnc_lambda_over_lD": hnc_lam * x,
                "hnc_kIm": hnc_im, "hnc_kRe": hnc_re,
                "hnc_nn_lambda_over_a": nn_lam, "hnc_nn_kIm": nn_im,
                "hnc_winding_below": w_hnc_below, "hnc_winding_inc": w_hnc_inc,
                "hnc_min_abs_f": minf_hnc,
                "hnc_residual": sol["residual"], "hnc_sl2": sol["sl2_extrap"],
                "n_poles_msa_found": len(p_msa), "n_poles_hnc_qq_found": len(p_qq),
                "hnc_top3_poles": [(float(a), float(b)) for a, b, _ in p_qq[:3]],
            }
            rpm_scan.append(entry)
            print(f"  G={gB:4.2f} a/lD={x:3.1f} eta={eta:.3f} | "
                  f"MSA lam/a={msa_lam:.4f} (lam/lD={msa_lam*x:.3f}) | "
                  f"HNC lam_qq/a={hnc_lam:.4f} (lam/lD={hnc_lam*x:.3f}) kIm={hnc_im:.3f} | "
                  f"lam_nn/a={nn_lam:.4f} | W_below={w_hnc_below:+.1e} W_inc={w_hnc_inc:.2f} | res={sol['residual']:.1e}")

    results["rpm_scan"] = rpm_scan

    # -------------------------------------------------------------------------
    # C. Size-Asymmetric 1:1 PM (LiCl/NaCl-like) & 3:1 Multivalent PM (LaCl3-like)
    # -------------------------------------------------------------------------
    print("\n=== C. Size-Asymmetric 1:1 PM & 3:1 Multivalent PM (HNC + Argument Principle) ===")
    asym_scan = []

    # C1: Size-asymmetric 1:1 (a_+ / a_- = 0.5, 0.67, i.e. hydrated/bare charge-density asymmetry)
    # Normalize mean diameter a_mean = (a_+ + a_-)/2 = 1.0
    for ratio in [1.0, 1.5, 2.0]:
        a_minus = 2.0 / (1.0 + ratio)
        a_plus = ratio * a_minus  # so (a_+ + a_-)/2 = 1
        for gB in [2.0, 4.0]:
            for x in [1.5, 2.5, 3.5, 4.5]:
                rho_tot = (x * x) / (4.0 * np.pi * gB)
                eta = (np.pi / 6.0) * 0.5 * rho_tot * (a_plus ** 3 + a_minus ** 3)
                if eta > 0.42:
                    continue
                sol = solve_hnc_with_continuation(
                    gB, [0.5 * rho_tot, 0.5 * rho_tot], [1.0, -1.0], [a_plus, a_minus],
                    N_grid=16384, R_max=64.0, tol=1e-12
                )
                f_full = lambda z, sol=sol: hnc_eval_f_complex(z, sol, channel="full")
                poles = find_poles_in_rect(f_full, 0.0, 8.0, 0.02, 3.0, nx=24, ny=18)
                if not poles:
                    continue
                k_im, k_re, _ = poles[0]
                w_below, minf, _ = cauchy_winding_number(
                    f_full, -20.0, 20.0, 1e-4, k_re * 0.92, n_seg=300
                )
                if abs(w_below) > 1e-6:
                    extra = find_poles_in_rect(f_full, 0.0, 4.0, 0.01, k_re * 0.96, nx=50, ny=50)
                    extra += find_poles_in_rect(f_full, 0.0, 1.5, 0.01, k_re * 0.96, nx=30, ny=30)
                    for px, py, pr in extra:
                        if not any(abs(px - qx) < 1e-5 and abs(py - qy) < 1e-5 for qx, qy, _ in poles):
                            poles.append((px, py, pr))
                    poles.sort(key=lambda p: (p[1], abs(p[0])))
                    k_im, k_re, _ = poles[0]
                    w_below, minf, _ = cauchy_winding_number(
                        f_full, -20.0, 20.0, 1e-4, k_re * 0.92, n_seg=400
                    )
                lam = 1.0 / k_re
                row = {
                    "type": "1:1_asym", "size_ratio": ratio,
                    "a_plus": a_plus, "a_minus": a_minus,
                    "gamma_B": gB, "a_over_lD": x, "eta": eta,
                    "lambda_over_a": lam, "lambda_over_lD": lam * x,
                    "kIm": k_im, "kRe": k_re,
                    "winding_below": w_below, "residual": sol["residual"],
                    "sl2": sol["sl2_extrap"],
                    "top3_poles": [(float(a), float(b)) for a, b, _ in poles[:3]],
                }
                asym_scan.append(row)
                print(f"  1:1 a+/a-={ratio:.1f} G={gB:.1f} a/lD={x:.1f} eta={eta:.3f} | "
                      f"lam/a={lam:.4f} (lam/lD={lam*x:.3f}) kIm={k_im:.3f} | W0={w_below:+.1e} | SL2={sol['sl2_extrap']:.6f}")

    # C2: 3:1 Multivalent PM (LaCl3-like: z_+ = +3, z_- = -1, rho_- = 3*rho_+)
    # Ionic strength I = (9*rho_+ + 1*3*rho_+) / 2 = 6 * rho_+, so sum rho_i z_i^2 = 12 * rho_+
    # In Tilger et al. 2026: c = 0.03 - 1.0 M LaCl3, a_mean ~ 0.284 nm (bare) or 0.45 nm (hydrated),
    # lB ~ 0.72 - 0.88 nm => Gamma = lB / a ~ 1.8 - 2.8.
    for gB in [1.8, 2.5]:
        for x in [0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5]:
            # kappa_D^2 = 4*pi*gB * 12 * rho_+
            rho_p = (x * x) / (48.0 * np.pi * gB)
            rho_m = 3.0 * rho_p
            eta = (np.pi / 6.0) * (rho_p + rho_m)
            if eta > 0.40:
                continue
            sol = solve_hnc_with_continuation(
                gB, [rho_p, rho_m], [3.0, -1.0], [1.0, 1.0],
                N_grid=16384, R_max=64.0, tol=1e-12, n_steps=12
            )
            if sol["residual"] > 1e-8:
                print(f"  3:1 G={gB} a/lD={x} did not converge (res={sol['residual']:.2e})")
                continue
            f_full = lambda z, sol=sol: hnc_eval_f_complex(z, sol, channel="full")
            poles = find_poles_in_rect(f_full, 0.0, 8.0, 0.02, 3.0, nx=24, ny=18)
            if not poles:
                print(f"  3:1 G={gB} a/lD={x} no pole found in rect")
                continue
            k_im, k_re, _ = poles[0]
            w_below, _, _ = cauchy_winding_number(
                f_full, -20.0, 20.0, 1e-4, k_re * 0.92, n_seg=300
            )
            if abs(w_below) > 1e-6:
                extra = find_poles_in_rect(f_full, 0.0, 4.0, 0.01, k_re * 0.96, nx=50, ny=50)
                extra += find_poles_in_rect(f_full, 0.0, 1.5, 0.01, k_re * 0.96, nx=30, ny=30)
                for px, py, pr in extra:
                    if not any(abs(px - qx) < 1e-5 and abs(py - qy) < 1e-5 for qx, qy, _ in poles):
                        poles.append((px, py, pr))
                poles.sort(key=lambda p: (p[1], abs(p[0])))
                k_im, k_re, _ = poles[0]
                w_below, _, _ = cauchy_winding_number(
                    f_full, -20.0, 20.0, 1e-4, k_re * 0.92, n_seg=400
                )
            lam = 1.0 / k_re
            row = {
                "type": "3:1_multivalent", "size_ratio": 1.0,
                "gamma_B": gB, "a_over_lD": x, "eta": eta,
                "lambda_over_a": lam, "lambda_over_lD": lam * x,
                "kIm": k_im, "kRe": k_re,
                "winding_below": w_below, "residual": sol["residual"],
                "sl2": sol["sl2_extrap"],
                "top3_poles": [(float(a), float(b)) for a, b, _ in poles[:3]],
            }
            asym_scan.append(row)
            print(f"  3:1 G={gB:.1f} a/lD={x:.1f} eta={eta:.3f} | "
                  f"lam/a={lam:.4f} (lam/lD={lam*x:.3f}) kIm={k_im:.3f} | W0={w_below:+.1e} | SL2={sol['sl2_extrap']:.6f}")

    results["asym_and_multivalent"] = asym_scan

    # -------------------------------------------------------------------------
    # D. Save reference high-precision HNC & MSA r*g_qq(r) profiles for Prony Audit
    # -------------------------------------------------------------------------
    print("\n=== D. Generating High-Precision Reference Profiles for Prony-BIC Audit ===")
    # Reference 1: Aqueous 7 M LiCl-like (a = 3.0 A, lB = 12.0 A -> Gamma = 4.0, a/lD = 3.5 -> lam_true ~ 3.0 A!)
    # Reference 2: Neat IL-like (a = 6.5 A, lB = 39.0 A -> Gamma = 6.0, a/lD = 5.0 -> lam_true ~ 6.0 A!)
    # Reference 3: Size-asymmetric 7 M LiCl-like (a+/a- = 1.6, Gamma = 3.5, a/lD = 3.5)
    refs = {}
    ref_specs = [
        ("aq_rpm_G4_x3.5", 4.0, 3.5, 1.0, 3.0),
        ("il_rpm_G6_x5.0", 6.0, 5.0, 1.0, 6.5),
        ("aq_apm_G3.5_x3.5", 3.5, 3.5, 1.6, 3.0),
    ]
    for name, gB, x, ratio, a_ang in ref_specs:
        rho_tot = (x * x) / (4.0 * np.pi * gB)
        a_m = 2.0 / (1.0 + ratio)
        a_p = ratio * a_m
        sol = solve_hnc_with_continuation(
            gB, [0.5 * rho_tot, 0.5 * rho_tot], [1.0, -1.0], [a_p, a_m],
            N_grid=32768, R_max=128.0, tol=1e-13
        )
        ch = "qq" if ratio == 1.0 else "full"
        f_ch = lambda z, sol=sol, ch=ch: hnc_eval_f_complex(z, sol, channel=ch)
        poles = find_poles_in_rect(f_ch, 0.0, 12.0, 0.02, 3.0, nx=30, ny=20)
        w0, _, _ = cauchy_winding_number(f_ch, -25.0, 25.0, 1e-4, poles[0][1] * 0.92, n_seg=400)
        # Save sampled profile on fine grid r/a in [0, 20]
        m_save = sol["r"] <= 20.0
        np.savez_compressed(
            os.path.join(out_dir, f"ref_{name}.npz"),
            r_over_a=sol["r"][m_save],
            r_ang=sol["r"][m_save] * a_ang,
            h_qq=sol["h_qq"][m_save],
            a_ang=a_ang, gamma_B=gB, a_over_lD=x, rho_star=rho_tot,
            poles=np.array([[p[0], p[1], p[2]] for p in poles]),
            winding_below=w0,
        )
        # Also save MSA exact poles & profile for symmetric cases
        msa_poles_info = []
        if ratio == 1.0:
            f_m = lambda z, gB=gB, rt=rho_tot: msa_rpm_f_complex(z, gB, rt)
            pm = find_poles_in_rect(f_m, 0.0, 25.0, 0.02, 8.0, nx=50, ny=30)
            msa_poles_info = compute_pole_residues_msa(pm, gB, rho_tot)
            rg_msa = 2.0 * msa_rpm_rhqq(sol["r"][m_save], gB, rho_tot)
            np.savez_compressed(
                os.path.join(out_dir, f"ref_msa_{name}.npz"),
                r_over_a=sol["r"][m_save],
                r_ang=sol["r"][m_save] * a_ang,
                rg_qq=rg_msa,
                a_ang=a_ang, gamma_B=gB, a_over_lD=x, rho_star=rho_tot,
                poles=np.array([[p["kappa_Im"], p["kappa_Re"], p["amp_rgqq"], p["phase"]]
                                for p in msa_poles_info]),
            )

        refs[name] = {
            "a_ang": a_ang, "gamma_B": gB, "a_over_lD": x, "size_ratio": ratio,
            "hnc_lead_lambda_ang": a_ang / poles[0][1],
            "hnc_lead_kIm_invA": poles[0][0] / a_ang,
            "hnc_winding_below": w0,
            "hnc_poles_first5": [(float(p[0]), float(p[1]), float(a_ang / p[1])) for p in poles[:5]],
            "msa_poles_first5": msa_poles_info[:5],
        }
        print(f"  Ref {name}: HNC lead lam = {a_ang/poles[0][1]:.4f} A (lam/a={1/poles[0][1]:.4f}), "
              f"W_below={w0:+.2e}, poles found={len(poles)}")

    results["reference_profiles"] = refs

    # -------------------------------------------------------------------------
    # E. Explicit Summary Bounds by Regime (Full 80 Points vs Concentrated a/lD >= 2.5)
    # -------------------------------------------------------------------------
    asym_11 = [r for r in asym_scan if r["type"] == "1:1_asym"]
    multi_31 = [r for r in asym_scan if r["type"] == "3:1_multivalent"]
    all_hnc_qq = [r["hnc_lambda_over_a"] for r in rpm_scan] + [r["lambda_over_a"] for r in asym_scan]
    all_w_hnc = [abs(r["hnc_winding_below"]) for r in rpm_scan] + [abs(r["winding_below"]) for r in asym_scan]
    all_w_msa = [abs(r["msa_winding_below"]) for r in rpm_scan]

    def regime_bounds(x_min):
        r_rpm = [r for r in rpm_scan if r["a_over_lD"] >= x_min]
        r_as = [r for r in asym_scan if r["a_over_lD"] >= x_min]
        return {
            "a_over_lD_min": x_min,
            "n_points": len(r_rpm) + len(r_as),
            "n_rpm": len(r_rpm),
            "n_asym_and_31": len(r_as),
            "all_oscillatory_hnc": all(r["hnc_kIm"] > 0.0 for r in r_rpm) and all(r["kIm"] > 0.0 for r in r_as),
            "max_hnc_qq_or_full_over_a": float(max([r["hnc_lambda_over_a"] for r in r_rpm] + [r["lambda_over_a"] for r in r_as])),
            "max_hnc_nn_over_a": float(max(r["hnc_nn_lambda_over_a"] for r in r_rpm)),
            "max_msa_rpm_over_a": float(max(r["msa_lambda_over_a"] for r in r_rpm)),
        }

    power_laws = {}
    for gB in gammas_rpm:
        sub = [r for r in rpm_scan if r["gamma_B"] == gB and r["a_over_lD"] >= 2.5]
        xs = np.array([r["a_over_lD"] for r in sub])
        nu_m = float(np.polyfit(np.log(xs), np.log([r["msa_lambda_over_lD"] for r in sub]), 1)[0])
        nu_h = float(np.polyfit(np.log(xs), np.log([r["hnc_lambda_over_lD"] for r in sub]), 1)[0])
        power_laws[f"Gamma_{gB}"] = {"n_points": len(sub), "nu_msa": nu_m, "nu_hnc": nu_h}

    rpm_g8_x1 = [r for r in rpm_scan if abs(r["gamma_B"] - 8.0) < 1e-6 and abs(r["a_over_lD"] - 1.0) < 1e-6]
    results["summary_bounds"] = {
        "n_total_state_points": len(rpm_scan) + len(asym_scan),
        "n_rpm": len(rpm_scan),
        "n_asym_1_1": len(asym_11),
        "n_multivalent_3_1": len(multi_31),
        "max_abs_winding_below_hnc": float(max(all_w_hnc)),
        "max_abs_winding_below_msa": float(max(all_w_msa)),
        "all_points_max_hnc_over_a": float(max(all_hnc_qq)),
        "all_46_rpm_max_hnc_nn_over_a": float(max(r["hnc_nn_lambda_over_a"] for r in rpm_scan)),
        "all_46_rpm_max_msa_over_a": float(max(r["msa_lambda_over_a"] for r in rpm_scan)),
        "all_31_max_hnc_over_a": float(max(r["lambda_over_a"] for r in multi_31)),
        "rpm_G8_x1_hnc_over_a": float(rpm_g8_x1[0]["hnc_lambda_over_a"]) if rpm_g8_x1 else None,
        "concentrated_x_ge_2.5": regime_bounds(2.5),
        "x_ge_1.3": regime_bounds(1.3),
        "power_law_exponents_x_ge_2.5": power_laws,
    }

    with open(os.path.join(out_dir, "part1_bulk_oz_poles.json"), "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nDone in {time.time() - t0:.1f}s -> {out_dir}/part1_bulk_oz_poles.json")


if __name__ == "__main__":
    main()
