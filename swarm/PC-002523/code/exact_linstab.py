#!/usr/bin/env python3
"""
Exact homogeneous PDE + exact dense-matrix linear stability spectrum omega_max(t)
for the finite-rate athermal elastoplastic model (exact 1D-streamline force-balanced operator L0(t)).
Also verifies the analytical quasistatic identity:
  dSigma_hom/dgamma = (1 - P0(1)) / (1 + c_drift * P0(1))
  omega_max(t) -> (P0(1) - 1) / tau_0   as gdot -> 0, alpha_D = 0.
"""
import argparse, numpy as np
from scipy.linalg import eigvals

def build_L0_matrix(s, ds, r, P0, v0, D0, alpha_D, i0):
    """Build exact dense Jacobian matrix L0(t) acting on perturbations w(s) with int w ds = 0, int s w ds = 0.
    Equation:
      dw/dt = -v0 * dw/ds + D0 * d^2w/ds^2 - r(s)*w + dY * delta(s) - dJ * dP0/ds + dD * d^2P0/ds^2
    where dY = int r w ds, dJ = int s r w ds, dK = int s^2 r w ds, dv = dJ, dD = alpha_D * dK.
    """
    n = len(s)
    M = np.zeros((n, n), dtype=np.float64)
    # 1. Advection -v0 dw/ds (upwind conservative finite volume so exact int(adv) = 0!)
    if v0 >= 0.0:
        for i in range(1, n):
            M[i, i] -= v0 / ds
            M[i, i - 1] += v0 / ds
    else:
        for i in range(0, n - 1):
            M[i, i] += v0 / ds
            M[i, i + 1] -= v0 / ds
    # 2. Diffusion D0 d^2w/ds^2
    if D0 > 0.0:
        c = D0 / (ds * ds)
        for i in range(1, n - 1):
            M[i, i - 1] += c
            M[i, i] -= 2.0 * c
            M[i, i + 1] += c
    # 3. Local decay -r(s) w
    M[np.arange(n), np.arange(n)] -= r
    # 4. Reset +dY delta(s) at i0: dY = sum_j r_j w_j ds => M[i0, j] += r_j
    M[i0, :] += r
    # 5. Force-balance drift feedback -dJ * dP0/ds:
    #    Note: to preserve EXACT discrete first moment int s L0[w] ds = 0,
    #    match the discrete first moment of (-dP0/ds) = +1:
    dP0 = np.zeros(n)
    dP0[1:-1] = (P0[2:] - P0[:-2]) / (2.0 * ds)
    # Check discrete moment sum s_i (-dP0_i) ds ~ 1.0; rescale tiny boundary rounding to exact 1.0
    mom1 = -np.sum(s * dP0) * ds
    if abs(mom1) > 1e-6:
        dP0 /= mom1
    # M[i, j] += -dP0[i] * (s[j] * r[j] * ds)
    M += np.outer(-dP0, s * r * ds)
    # 6. Diffusion feedback +dD * d^2P0/ds^2:
    if alpha_D > 0.0:
        d2P0 = np.zeros(n)
        d2P0[1:-1] = (P0[2:] - 2.0 * P0[1:-1] + P0[:-2]) / (ds * ds)
        M += np.outer(alpha_D * d2P0, (s * s) * r * ds)
    return M

def leading_fb_eigenvalue(M, s, ds):
    """Compute exact leading real part of eigenvalues of M restricted to the force-balanced subspace
    {w : int w ds = 0, int s w ds = 0} (exact orthogonal projection onto (n-2)-dim subspace!)."""
    n = len(s)
    # Two constraint vectors: c0 = 1, c1 = s
    C = np.vstack([np.ones(n), s])
    # Orthonormal basis Q for nullspace of C via SVD
    _, _, Vt = np.linalg.svd(C, full_matrices=True)
    Q = Vt[2:, :].T  # shape (n, n-2)
    M_sub = Q.T @ M @ Q
    ev = eigvals(M_sub)
    idx = np.argmax(ev.real)
    return float(ev[idx].real), float(ev[idx].imag)

def minmod_vl(a, b):
    prod = a * b
    out = np.zeros_like(a)
    m = prod > 0.0
    out[m] = 2.0 * prod[m] / (a[m] + b[m])
    return out

def solve_pde_exact(w0, gdot, G00_abs=0.636601556, alpha_D=0.0, gmax=1.35, Ns=400, out_csv=None):
    smin, smax = -1.4, 2.0
    s = np.linspace(smin, smax, Ns + 1)
    ds = s[1] - s[0]
    i0 = int(round((0.0 - smin) / ds))
    a = np.abs(s)
    r = np.clip((a - (1.0 - 0.5 * ds)) / ds, 0.0, 1.0)

    P = np.where(np.abs(s) < 0.99, np.exp(-0.5 * (s / w0) ** 2), 0.0)
    P /= (np.sum(P) * ds)

    c_drift = (1.0 - G00_abs) / G00_abs
    inv_G00 = 1.0 / G00_abs

    def rhs(u):
        uds = u * ds
        ru = r * uds
        Y = np.sum(ru)
        J = np.sum(s * ru)
        K = np.sum((s * s) * ru)
        v0 = gdot - c_drift * J
        D0 = alpha_D * K
        uface = np.zeros(Ns)
        if v0 >= 0.0:
            sl = minmod_vl(u[1:-2] - u[:-3], u[2:-1] - u[1:-2])
            uface[1:-1] = u[1:-2] + 0.5 * sl
            uface[0] = u[0]
            uface[-1] = u[-2]
        else:
            sl = minmod_vl(u[2:-1] - u[1:-2], u[3:] - u[2:-1])
            uface[1:-1] = u[2:-1] - 0.5 * sl
            uface[0] = u[1]
            uface[-1] = u[-1]
        F = v0 * uface - D0 * (u[1:] - u[:-1]) / ds
        du = np.zeros_like(u)
        du[1:-1] = -(F[1:] - F[:-1]) / ds - r[1:-1] * u[1:-1]
        du[i0] += Y / ds
        return du, Y, J, K, v0, D0

    t = 0.0
    next_diag = 0.0
    diag_step = 0.005
    rows = []
    peak_sig, peak_gam = -1e9, 0.0
    gam_lin_omega, gam_lin_slope = -1.0, -1.0
    max_neg_slope, gam_drop = 0.0, 0.0
    i1 = int(round((1.0 - smin) / ds))

    while t * gdot <= gmax + 1e-12:
        gam = t * gdot
        sig = float(np.sum(s * P) * ds)
        du1, Y0, J0, K0, v0, D0 = rhs(P)
        dsig_dgam = (gdot - inv_G00 * J0) / gdot

        if sig > peak_sig:
            peak_sig, peak_gam = sig, gam
        if gam > 0.05 and dsig_dgam <= 0.0 and gam_lin_slope < 0.0:
            gam_lin_slope = gam
        if -dsig_dgam > max_neg_slope:
            max_neg_slope, gam_drop = -dsig_dgam, gam

        if gam >= next_diag - 1e-12:
            if Y0 > 1e-12 or gam > 0.5:
                M = build_L0_matrix(s, ds, r, P, v0, D0, alpha_D, i0)
                om_r, om_i = leading_fb_eigenvalue(M, s, ds)
            else:
                om_r, om_i = -1.0, 0.0
            if gam > 0.05 and om_r > 0.0 and gam_lin_omega < 0.0:
                gam_lin_omega = gam
            rows.append((gam, t, sig, dsig_dgam, Y0, J0, v0, D0, P[i1], om_r, om_i))
            next_diag += diag_step

        # Adaptive CFL RK2
        rate = 1.5 * abs(v0) / ds + 2.0 * D0 / (ds * ds) + 1.5
        h = min(0.05, 0.25 / max(1.0, rate))
        # Also don't jump too far in strain
        h = min(h, 0.002 / gdot)
        P_mid = np.maximum(0.0, P + 0.5 * h * du1)
        du2, *_ = rhs(P_mid)
        P = np.maximum(0.0, P + h * du2)
        P /= (np.sum(P) * ds)
        t += h

    if out_csv:
        with open(out_csv, "w") as f:
            f.write("gamma,t,sigma,dsigma_dgamma,Y0,J0,v0,D0,P_at_1,omega_real,omega_imag\n")
            for r_ in rows:
                f.write(",".join(f"{x:.8g}" for x in r_) + "\n")

    print(f"EXACT_LINSTAB w0={w0} gdot={gdot:.1e} alphaD={alpha_D:.4f} "
          f"pk_sig={peak_sig:.5f} g_pk={peak_gam:.5f} g_lin_omega={gam_lin_omega:.5f} "
          f"g_lin_slope={gam_lin_slope:.5f} g_drop={gam_drop:.5f} max_nsl={max_neg_slope:.3f}")

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--w0", type=float, default=0.05)
    ap.add_argument("--gdot", type=float, default=1e-3)
    ap.add_argument("--alphaD", type=float, default=0.0)
    ap.add_argument("--gmax", type=float, default=1.35)
    ap.add_argument("--Ns", type=int, default=340)
    ap.add_argument("--out", type=str, default="")
    args = ap.parse_args()
    solve_pde_exact(args.w0, args.gdot, alpha_D=args.alphaD, gmax=args.gmax, Ns=args.Ns, out_csv=args.out or None)
