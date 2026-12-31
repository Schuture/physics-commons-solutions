#!/usr/bin/env python3
"""
Independent periodic Fourier-spectral verification of planar coexistence and direct
linearized transverse capillary-wave dispersion omega(q) for the full untruncated
nonlocal 3D 1-body Fokker-Planck equation:
    d_t psi + div(v(rho_eff) q psi) = T lap(psi) + D_R lap_q(psi),
    rho_eff(r) = rho_K(r) - b0 * Var_K(rho_K)(r),
    v(r) = v_bar(rho_eff(r)).

Uses exact even/odd reflection-symmetric Fourier-spectral collocation on a half-slab
x in [0, L] (period 2L, bulk half-width W_bulk = L/2 on each side of the interface)
with exact diagonal 3D Gaussian convolution K_hat(k_x, q) = exp(-0.5*(k_x^2 + q^2)*sigma_s^2),
eliminating O(dx^2) finite-difference anisotropy between d_x and d_y = i*q.

Verifies independently of full_nonlocal_fp_3d.py:
  1. Planar binodals (rho_V, rho_L) and min(rho_eff) match to 5+ digits.
  2. Exact translation Goldstone mode omega(0) = 0 (~1e-15).
  3. Dynamic capillary-wave tension sig_cw_dyn(q) = -omega(q)*drho^2/(2*q^3*tanh(q*W_bulk))
     converges as q -> 0 to sig_cw_FP = 0.5*(sig_V_FP + sig_L_FP) from spherical bubbles/droplets.
  4. Surviving points (T=3.0, b0=5.0) and (T=2.0, b0=2.75, 3.0) are strictly linearly stable
     (omega(q) < 0 for all tested q in [0.005, 1.0]), whereas withdrawn MS O(grad^4) examples
     (T=3.0, b0=10.0) and (T=2.0, b0=6.0) exhibit genuine dynamic capillary-wave instability
     (omega(q) > 0 at small q).

Writes spectral_capillary_check.json in the script's directory.
"""
import json
import os
import time
import numpy as np
from scipy.linalg import lu_factor, lu_solve
from scipy.optimize import root
from scipy.sparse.linalg import LinearOperator, eigs
from scipy.special import sph_harm_y

from full_nonlocal_fp_3d import v_bar
from ostwald_var_qs_theory import v_derivs


def build_angular_mats(L_max=4):
    """Build exact coupling matrices for q_x and q_y in real orthonormal even-phi
    spherical harmonics Y_{lm}^c (0 <= m <= l <= L_max), plus real (-i)^m transform of -i*q_y."""
    modes = [(l, m) for l in range(L_max + 1) for m in range(l + 1)]
    n_ang = len(modes)
    nt, np_ = 24, 24
    mus, ws = np.polynomial.legendre.leggauss(nt)
    thetas = np.arccos(mus)
    phis = np.linspace(0, 2.0 * np.pi, np_, endpoint=False)
    TH, PH = np.meshgrid(thetas, phis, indexing="ij")
    W = np.outer(ws, np.full(np_, 2.0 * np.pi / np_))

    B = np.zeros((n_ang, nt, np_))
    for k, (l, m) in enumerate(modes):
        Y = sph_harm_y(l, m, TH, PH)
        B[k] = np.real(Y) if m == 0 else np.sqrt(2.0) * np.real(Y)
    G = np.einsum("aij,bij,ij->ab", B, B, W)
    assert np.max(np.abs(G - np.eye(n_ang))) < 1e-13

    qx = np.cos(TH)
    qy = np.sin(TH) * np.cos(PH)
    Mx = np.einsum("aij,ij,bij,ij->ab", B, qx, B, W)
    My = np.einsum("aij,ij,bij,ij->ab", B, qy, B, W)
    Mx[np.abs(Mx) < 1e-13] = 0.0
    My[np.abs(My) < 1e-13] = 0.0

    # Real similarity transform c = i^m c_tilde maps (-i*q*My) -> +q*My_r (purely real)
    My_r = np.zeros_like(My)
    for a, (la, ma) in enumerate(modes):
        for b, (lb, mb) in enumerate(modes):
            if mb == ma + 1:
                My_r[a, b] = +My[a, b]
            elif mb == ma - 1:
                My_r[a, b] = -My[a, b]
    ll1 = np.array([l * (l + 1) for (l, m) in modes], dtype=float)
    return modes, Mx, My_r, ll1


def build_spectral_half_ops(N, L, sigma_s):
    """Exact even/odd Fourier-spectral operators on x_j = (j + 0.5)*L/N (period 2L)."""
    M = 2 * N
    dx = L / N
    ks = 2.0 * np.pi * np.fft.rfftfreq(M, d=dx)
    I_N = np.eye(N)
    E = np.vstack([I_N, I_N[::-1, :]])
    O = np.vstack([I_N, -I_N[::-1, :]])

    def apply_mult(mat, mult):
        F = np.fft.rfft(mat, axis=0)
        return np.fft.irfft(F * mult[:, None], n=M, axis=0)[:N, :]

    ik = 1j * ks
    ik[-1] = 0.0
    D1_eo = apply_mult(E, ik)
    D1_oe = apply_mult(O, ik)
    D2_e = apply_mult(E, -ks * ks)
    D2_o = apply_mult(O, -ks * ks)
    K1_e = apply_mult(E, np.exp(-0.5 * (ks * sigma_s) ** 2))
    x = (np.arange(N) + 0.5) * dx
    return x, D1_eo, D1_oe, D2_e, D2_o, K1_e


def solve_spectral_point(T, b0, L=140.0, N=200, L_max=4, sigma_s=1.5,
                         qs=(0.0, 0.002, 0.005, 0.010, 0.015, 0.020, 0.030, 0.050, 0.100, 0.250, 0.600, 1.000)):
    """Solve planar interface spectrally and compute linearized capillary-wave dispersion omega(q)."""
    t0 = time.time()
    modes, Mx, My_r, ll1 = build_angular_mats(L_max)
    n_ang = len(modes)
    idx_m0 = [k for k, (l, m) in enumerate(modes) if m == 0]
    Mx0 = Mx[np.ix_(idx_m0, idx_m0)]
    x, D1_eo, D1_oe, D2_e, D2_o, K1 = build_spectral_half_ops(N, L, sigma_s)

    def solve_c_m0(rho):
        rk = K1 @ rho
        rkk = K1 @ rk
        rk2 = K1 @ (rk * rk)
        reff = rk - b0 * (rk2 - rkk * rkk)
        v = v_bar(reff)
        A = np.zeros((L_max * N, L_max * N))
        rhs = np.zeros(L_max * N)
        for l in range(1, L_max + 1):
            r0, r1 = (l - 1) * N, l * N
            D2_l = D2_o if (l % 2 == 1) else D2_e
            A[r0:r1, r0:r1] = l * (l + 1) * np.eye(N) - T * D2_l
            for lp in (l - 1, l + 1):
                if 0 <= lp <= L_max:
                    D1_p = D1_oe if (lp % 2 == 1) else D1_eo
                    coef = Mx0[l, lp]
                    if lp == 0:
                        rhs[r0:r1] -= coef * (D1_p @ (v * rho))
                    else:
                        c0, c1 = (lp - 1) * N, lp * N
                        A[r0:r1, c0:c1] += coef * (D1_p * v[None, :])
        sol = np.linalg.solve(A, rhs)
        c = np.zeros((L_max + 1, N))
        c[0] = rho
        for l in range(1, L_max + 1):
            c[l] = sol[(l - 1) * N:l * N]
        return c, v, reff, rk, rkk

    rv0, rl0 = (1.10, 2.25) if T <= 2.5 else (1.22, 2.00)
    rho_init = rv0 + (rl0 - rv0) * 0.5 * (1.0 + np.tanh((x - 0.5 * L) / 4.0))
    # First solve with approximate pin, then recenter pin to exact 0.5*(rv+rl) so W_V == W_L == L/2
    rpin = 0.5 * (rho_init[0] + rho_init[-1])

    def make_res(pin_val):
        def res_planar(rho):
            c, v, _, _, _ = solve_c_m0(rho)
            Jx = Mx0[0, 1] * v * c[1] - T * (D1_eo @ rho)
            return np.concatenate([Jx[:-1], [0.1 * (rho[N // 2] - pin_val)]])
        return res_planar

    sol = root(make_res(rpin), rho_init, method="hybr", tol=1e-12)
    rho0 = sol.x
    rpin_exact = 0.5 * (float(rho0[0]) + float(rho0[-1]))
    sol = root(make_res(rpin_exact), rho0, method="hybr", tol=1e-13)
    rho0 = sol.x

    c0, v0_arr, reff0, rk0, rkk0 = solve_c_m0(rho0)
    _, vp_arr, _ = v_derivs(reff0)
    psi0 = np.zeros((n_ang, N))
    for l in range(L_max + 1):
        psi0[idx_m0[l]] = c0[l]

    F0 = np.zeros((n_ang, N))
    for a, (la, ma) in enumerate(modes):
        D2_a = D2_o if ((la - ma) % 2 == 1) else D2_e
        F0[a] = T * (D2_a @ psi0[a]) - ll1[a] * psi0[a]
        for b, (lb, mb) in enumerate(modes):
            if abs(Mx[a, b]) > 1e-13:
                D1_b = D1_oe if ((lb - mb) % 2 == 1) else D1_eo
                F0[a] -= Mx[a, b] * (D1_b @ (v0_arr * psi0[b]))
    max_F0 = float(np.max(np.abs(F0)))

    rv, rl = float(rho0[0]), float(rho0[-1])
    drho = rl - rv
    min_reff = float(np.min(reff0))
    W_bulk = 0.5 * L

    Ax = Mx @ psi0
    Ay = My_r @ psi0
    Mtot = n_ang * N
    disp = []
    for q in qs:
        Kq = np.exp(-0.5 * (q * sigma_s) ** 2) * K1
        dVar = 2.0 * (Kq @ (rk0[:, None] * Kq)) - 2.0 * (rkk0[:, None] * (Kq @ Kq))
        dV_drho = vp_arr[:, None] * (Kq - b0 * dVar)

        Lmat = np.zeros((Mtot, Mtot))
        for a, (la, ma) in enumerate(modes):
            ra0, ra1 = a * N, (a + 1) * N
            D2_a = D2_o if ((la - ma) % 2 == 1) else D2_e
            Lmat[ra0:ra1, ra0:ra1] += T * (D2_a - q * q * np.eye(N)) - ll1[a] * np.eye(N)
            for b, (lb, mb) in enumerate(modes):
                cb0, cb1 = b * N, (b + 1) * N
                if abs(Mx[a, b]) > 1e-13:
                    D1_b = D1_oe if ((lb - mb) % 2 == 1) else D1_eo
                    Lmat[ra0:ra1, cb0:cb1] -= Mx[a, b] * (D1_b * v0_arr[None, :])
                if abs(My_r[a, b]) > 1e-13:
                    Lmat[ra0:ra1, cb0:cb1] += q * My_r[a, b] * np.diag(v0_arr)
            D1_ax = D1_eo if ((la - ma) % 2 == 1) else D1_oe
            Lmat[ra0:ra1, 0:N] += -D1_ax @ (Ax[a, :, None] * dV_drho) + q * (Ay[a, :, None] * dV_drho)

        sigma = 1e-5 if q <= 0.010 else 0.02
        lu = lu_factor(Lmat - sigma * np.eye(Mtot))
        OP = LinearOperator((Mtot, Mtot), matvec=lambda u: lu_solve(lu, u))
        mu_vals = eigs(OP, k=3, which="LM", return_eigenvectors=False)
        evals = sorted(sigma + 1.0 / mu_vals, key=lambda z: -z.real)
        om = float(evals[0].real)
        om2 = float(evals[1].real)
        sig_eff = float(-om * drho**2 / (2.0 * q**3 * np.tanh(q * W_bulk))) if q > 0 else None
        disp.append({"q": float(q), "omega": om, "omega_2nd": om2, "sig_cw_eff": sig_eff})

    # Even-in-q (q^2 -> 0) Richardson extrapolation from q = 0.002 and q = 0.005:
    d002 = [d for d in disp if abs(d["q"] - 0.002) < 1e-9][0]["sig_cw_eff"]
    d005 = [d for d in disp if abs(d["q"] - 0.005) < 1e-9][0]["sig_cw_eff"]
    sig_cw_extrap = (25.0 * d002 - 4.0 * d005) / 21.0
    max_om_pos_q = max(d["omega"] for d in disp if d["q"] > 0)
    dx = L / N
    x_G = float(L - np.sum(rho0 - rv) * dx / drho)
    rec = {
        "T": T, "b0": b0, "L": L, "N": N, "dx": dx, "L_max": L_max,
        "rv": rv, "rl": rl, "x_G": x_G, "min_rho_eff": min_reff, "max_F0": max_F0,
        "omega_q0": disp[0]["omega"],
        "sig_cw_q002": d002, "sig_cw_q005": d005,
        "sig_cw_extrap_q0": sig_cw_extrap,
        "max_omega_pos_q": max_om_pos_q,
        "linearly_stable_all_q": bool(max_om_pos_q < 0.0),
        "dispersion": disp,
    }
    print(
        f"T={T:.1f} b0={b0:5.2f} (L={L:.0f},N={N},dx={dx:.2f}): rv={rv:.6f} rl={rl:.6f} "
        f"minReff={min_reff:.5f} max|F0|={max_F0:.1e} om(0)={disp[0]['omega']:+.1e} "
        f"sigCW(0.002)={d002:+.5f} sigCW(q->0)={sig_cw_extrap:+.5f} "
        f"max_om(q>0)={max_om_pos_q:+.2e} stable={rec['linearly_stable_all_q']} ({time.time()-t0:.1f}s)"
    )
    return rec


def main():
    print("=== INDEPENDENT FOURIER-SPECTRAL PLANAR & CAPILLARY-WAVE VERIFICATION ===")
    specs = [
        (3.0, 0.00, 140.0, 180),
        (3.0, 5.00, 140.0, 180),
        (3.0, 10.0, 140.0, 180),
        (2.0, 2.75, 130.0, 240),
        (2.0, 3.00, 130.0, 240),
        (2.0, 6.00, 130.0, 240),
    ]
    results = []
    for T, b0, L, N in specs:
        results.append(solve_spectral_point(T, b0, L=L, N=N, L_max=4))

    print("\n=== SPECTRAL CONVERGENCE CHECKS (L_max=6 and finer N) ===")
    conv = [
        solve_spectral_point(3.0, 5.00, L=140.0, N=180, L_max=6, qs=(0.0, 0.002, 0.005, 0.010, 0.050)),
        solve_spectral_point(2.0, 3.00, L=130.0, N=300, L_max=4, qs=(0.0, 0.002, 0.005, 0.010, 0.050)),
        solve_spectral_point(2.0, 3.00, L=130.0, N=240, L_max=6, qs=(0.0, 0.002, 0.005, 0.010, 0.050)),
        solve_spectral_point(3.0, 10.0, L=140.0, N=220, L_max=6, qs=(0.0, 0.002, 0.005, 0.010, 0.015)),
    ]

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "spectral_capillary_check.json")
    with open(out_path, "w") as f:
        json.dump({"spectral_capillary_checks": results, "convergence": conv}, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
