"""Standalone 2D TE/TM Rigorous Coupled-Wave Analysis (RCWA) solver.

Uses unconditionally stable Redheffer star-product S-matrix recursion, Li's inverse
factorization rule for TM polarization, analytic piecewise-constant Fourier
coefficients, and Hermitian Cholesky-reduced eigendecomposition for lossless
dielectric layers (general eigensolver fallback for lossy/complex media).

Conventions:
- Periodic along x with period Lambda; stacked along +z (light enters from z < 0).
- Time dependence exp(-i omega t); spatial exp(i(k_x x + k_z z)).
- Normal-incidence momentum-transfer efficiency (per unit sun-facing area):
    eta_x = -sum_m (R_m + T_m) * (m * lam / Lambda)
    eta_z =  sum_m R_m * (1 + cos theta_m) + sum_m T_m * (1 - cos theta_m)
  where R_m, T_m are diffraction-order powers for unit incident power.
- Ideal flat mirror tilted at optimal 35.264 deg: |eta_x| = 4/(3*sqrt(3)) = 0.76980,
  equivalent scattering angle Theta = arcsin(|eta_x|) = 50.336 deg.
"""
import math
import numpy as np
from scipy.linalg import toeplitz, eigh, cholesky, solve_triangular


def _branch_sqrt(z):
    q = np.sqrt(np.asarray(z, dtype=np.complex128))
    flip = (q.imag < -1e-14) | ((np.abs(q.imag) <= 1e-14) & (q.real < 0))
    q = np.where(flip, -q, q)
    q = np.where(q.imag < 0, q.real - 1j * q.imag, q)
    return q


def _redheffer(SA, SB):
    I = np.eye(SA[0].shape[0], dtype=np.complex128)
    S11A, S12A, S21A, S22A = SA
    S11B, S12B, S21B, S22B = SB
    D1 = np.linalg.solve(I - S11B @ S22A, S12B)
    D1_S11B = np.linalg.solve(I - S11B @ S22A, S11B)
    D2 = np.linalg.solve(I - S22A @ S11B, S21A)
    D2_S22A = np.linalg.solve(I - S22A @ S11B, S22A)
    return (
        S11A + S12A @ D1_S11B @ S21A,
        S12A @ D1,
        S21B @ D2,
        S22B + S21B @ D2_S22A @ S12B,
    )


def _toeplitz_segments(segments, M, hermitian=False):
    L = 2 * M
    c = np.zeros(2 * L + 1, dtype=np.complex128)
    if hermitian:
        k = np.arange(1, L + 1, dtype=np.float64)
        fac = -2j * np.pi * k
        for x0, x1, ev in segments:
            dx = x1 - x0
            if dx == 0:
                continue
            c[L] += ev * dx
            pos = ev * (np.exp(fac * x1) - np.exp(fac * x0)) / fac
            c[L + 1:] += pos
            c[L - 1::-1] += np.conj(pos)
        col = c[L:L + 2 * M + 1]
        return toeplitz(col, np.conj(col))
    k = np.arange(-L, L + 1, dtype=np.float64)
    knz = k != 0
    kk = k[knz]
    for x0, x1, ev in segments:
        dx = x1 - x0
        if dx == 0:
            continue
        c[L] += ev * dx
        c[knz] += ev * (np.exp(-2j * np.pi * kk * x1) - np.exp(-2j * np.pi * kk * x0)) / (-2j * np.pi * kk)
    return toeplitz(c[L:L + 2 * M + 1], c[L::-1][:2 * M + 1])


def _layer_smatrix_inv(invW, invV, q, k0d, q0):
    invV_V0 = invV * q0[None, :]
    A = invW + invV_V0
    B = invW - invV_V0
    X = np.exp(1j * q * k0d)
    invA_B = np.linalg.solve(A, B)
    XA = X[:, None] * A
    invA_XA = np.linalg.solve(A, XA)
    XB = X[:, None] * B
    invA_XB = np.linalg.solve(A, XB)
    G = A - XB @ invA_XB
    S11 = np.linalg.solve(G, XB @ invA_XA - B)
    S21 = np.linalg.solve(G, X[:, None] * (A - B @ invA_B))
    return (S11, S21, S21, S11)


def _uniform_smatrix(eps, q0, kx, k0d, pol):
    q = _branch_sqrt(eps - kx * kx)
    Vi = q if pol == "TE" else q / eps
    r = (1.0 - q0 / Vi) / (1.0 + q0 / Vi)
    x = np.exp(1j * q * k0d)
    x2 = x * x
    denom = 1.0 - r * r * x2
    s11 = r * (x2 - 1.0) / denom
    s21 = x * (1.0 - r * r) / denom
    return (np.diag(s11), np.diag(s21), np.diag(s21), np.diag(s11))


def _interface_smatrix(eps_side, q0, kx, side, pol):
    q = _branch_sqrt(eps_side - kx * kx)
    V = q if pol == "TE" else q / eps_side
    denom = np.where(np.abs(V + q0) < 1e-15, 1e-15, V + q0)
    if side == "left":
        return (
            np.diag((V - q0) / denom),
            np.diag(2.0 * q0 / denom),
            np.diag(2.0 * V / denom),
            np.diag((q0 - V) / denom),
        )
    return (
        np.diag((q0 - V) / denom),
        np.diag(2.0 * V / denom),
        np.diag(2.0 * q0 / denom),
        np.diag((V - q0) / denom),
    )


def solve_rcwa(layers, lam, Lambda, M, pol="TE", theta_inc=0.0,
               eps_sup=1.0, eps_sub=1.0, lossless_fast=True, wood_eps=1e-12):
    """Solve 1D-periodic grating diffraction by 2D TE or TM RCWA.

    layers: list of dicts with 'd' (thickness, same units as lam & Lambda) and either
            'eps_const' (scalar) or 'segments' (list of (x0, x1, eps) in [0, 1)).
    """
    k0 = 2.0 * np.pi / lam
    m = np.arange(-M, M + 1)
    N = len(m)
    esup = complex(eps_sup)
    esub = complex(eps_sub)
    kx0 = math.sqrt(esup.real) * math.sin(theta_inc)
    kx = kx0 + m * (lam / Lambda)
    q0 = _branch_sqrt(1.0 - kx * kx)
    q0 = np.where(np.abs(q0) < wood_eps, wood_eps + 0j, q0)

    Z = np.zeros((N, N), dtype=np.complex128)
    I = np.eye(N, dtype=np.complex128)
    S = (Z, I, I, Z)

    for lay in layers:
        d = lay["d"]
        if d <= 0:
            continue
        k0d = k0 * d
        if "eps_const" in lay:
            Sl = _uniform_smatrix(complex(lay["eps_const"]), q0, kx, k0d, pol)
        else:
            segs = lay["segments"]
            is_real = lossless_fast and all(abs(complex(ev).imag) == 0.0 and complex(ev).real > 0.0 for _, _, ev in segs)
            E = _toeplitz_segments(segs, M, hermitian=is_real)
            if is_real:
                if pol == "TE":
                    mat = E - np.diag(kx * kx)
                    mat = 0.5 * (mat + mat.conj().T)
                    vals, W = eigh(mat)
                    q = _branch_sqrt(vals)
                    invW = W.conj().T
                    invV = (1.0 / q)[:, None] * invW
                else:
                    inv_segs = [(x0, x1, 1.0 / ev) for x0, x1, ev in segs]
                    invE_inv = _toeplitz_segments(inv_segs, M, hermitian=True)
                    invE_inv = 0.5 * (invE_inv + invE_inv.conj().T)
                    A_eps = np.linalg.inv(invE_inv)
                    A_eps = 0.5 * (A_eps + A_eps.conj().T)
                    L_A = cholesky(A_eps, lower=True)
                    Kx = np.diag(kx)
                    B_eps = I - Kx @ np.linalg.solve(E, Kx)
                    B_eps = 0.5 * (B_eps + B_eps.conj().T)
                    H_sym = L_A.conj().T @ B_eps @ L_A
                    H_sym = 0.5 * (H_sym + H_sym.conj().T)
                    vals, u = eigh(H_sym)
                    q = _branch_sqrt(vals)
                    invL = solve_triangular(L_A, I, lower=True)
                    invW = u.conj().T @ invL
                    invV = (1.0 / q)[:, None] * (u.conj().T @ L_A.conj().T)
            else:
                if pol == "TE":
                    vals, W = np.linalg.eig(E - np.diag(kx * kx))
                    q = _branch_sqrt(vals)
                    V = W * q[None, :]
                else:
                    inv_segs = [(x0, x1, 1.0 / ev) for x0, x1, ev in segs]
                    invE_inv = _toeplitz_segments(inv_segs, M, hermitian=False)
                    A_eps = np.linalg.inv(invE_inv)
                    Kx = np.diag(kx)
                    B_eps = I - Kx @ np.linalg.solve(E, Kx)
                    vals, W = np.linalg.eig(A_eps @ B_eps)
                    q = _branch_sqrt(vals)
                    V = invE_inv @ (W * q[None, :])
                invW = np.linalg.inv(W)
                invV = np.linalg.inv(V)
            Sl = _layer_smatrix_inv(invW, invV, q, k0d, q0)
        S = _redheffer(S, Sl)

    if esup != 1.0:
        S = _redheffer(_interface_smatrix(esup, q0, kx, "left", pol), S)
    if esub != 1.0:
        S = _redheffer(S, _interface_smatrix(esub, q0, kx, "right", pol))

    r_amp = S[0][:, M]
    t_amp = S[2][:, M]
    q_sup = _branch_sqrt(esup - kx * kx)
    q_sub = _branch_sqrt(esub - kx * kx)
    if pol == "TE":
        P_inc = q_sup[M].real
        R_m = (q_sup.real / P_inc) * (np.abs(r_amp) ** 2)
        T_m = (q_sub.real / P_inc) * (np.abs(t_amp) ** 2)
    else:
        P_inc = (q_sup[M] / esup).real
        R_m = ((q_sup / esup).real / P_inc) * (np.abs(r_amp) ** 2)
        T_m = ((q_sub / esub).real / P_inc) * (np.abs(t_amp) ** 2)
    prop_r = q_sup.real > 1e-12
    prop_t = q_sub.real > 1e-12
    R_m = np.where(prop_r, np.maximum(R_m, 0.0), 0.0)
    T_m = np.where(prop_t, np.maximum(T_m, 0.0), 0.0)
    R = float(np.sum(R_m))
    T = float(np.sum(T_m))
    A = 1.0 - R - T

    n_sup = math.sqrt(esup.real)
    n_sub = math.sqrt(esub.real)
    sin_inc = kx0 / n_sup
    cos_inc = q_sup[M].real / n_sup
    sin_rm = np.where(prop_r, kx / n_sup, 0.0)
    cos_rm = np.where(prop_r, q_sup.real / n_sup, 0.0)
    sin_tm = np.where(prop_t, kx / n_sub, 0.0)
    cos_tm = np.where(prop_t, q_sub.real / n_sub, 0.0)

    eta_x = float(np.sum(R_m * (sin_inc - sin_rm) + T_m * (sin_inc - sin_tm)) + A * sin_inc)
    eta_z = float(np.sum(R_m * (cos_inc + cos_rm) + T_m * (cos_inc - cos_tm)) + A * cos_inc)

    return {"m": m, "R_m": R_m, "T_m": T_m, "R": R, "T": T, "A": A, "eta_x": eta_x, "eta_z": eta_z}


def validate_solver():
    """Validate against analytic Fresnel, oblique Airy slab, lossy metal Airy, and symmetry."""
    # 1. Oblique single-interface Fresnel
    n, th = 1.5, math.radians(37.0)
    ci, ct = math.cos(th), math.sqrt(1.0 - (math.sin(th) / n) ** 2)
    for pol, Rex in (("TE", ((ci - n * ct) / (ci + n * ct)) ** 2),
                     ("TM", ((n * ci - ct) / (n * ci + ct)) ** 2)):
        r = solve_rcwa([], 0.6, 1.5, 5, pol=pol, theta_inc=th, eps_sub=n * n)
        assert abs(r["R"] - Rex) < 1e-13 and abs(r["A"]) < 1e-13

    # 2. Lossy metal slab Airy formula
    eps_m, d, lam = -15.0 + 0.5j, 0.05, 0.6
    qm = np.sqrt(eps_m)
    k0 = 2.0 * math.pi / lam
    for pol in ("TE", "TM"):
        r01 = (1 - qm) / (1 + qm) if pol == "TE" else (1 - qm / eps_m) / (1 + qm / eps_m)
        ph = np.exp(2j * k0 * qm * d)
        ra = r01 * (1 - ph) / (1 - r01 * r01 * ph)
        ta = (1 - r01 * r01) * np.exp(1j * k0 * qm * d) / (1 - r01 * r01 * ph)
        r = solve_rcwa([{"d": d, "eps_const": eps_m}], lam, 1.0, 3, pol=pol)
        assert abs(r["R"] - abs(ra) ** 2) < 1e-13 and abs(r["T"] - abs(ta) ** 2) < 1e-13

    # 3. Oblique dielectric slab Airy formula
    eps_d, d, lam, th = 2.4 ** 2, 0.7, 0.8, math.radians(42.0)
    qx, q0s = math.sin(th), math.cos(th)
    qd = math.sqrt(eps_d - qx * qx)
    k0 = 2.0 * math.pi / lam
    for pol in ("TE", "TM"):
        r01 = (q0s - qd) / (q0s + qd) if pol == "TE" else (q0s - qd / eps_d) / (q0s + qd / eps_d)
        ph = np.exp(2j * k0 * qd * d)
        ra = r01 * (1 - ph) / (1 - r01 * r01 * ph)
        ta = (1 - r01 * r01) * np.exp(1j * k0 * qd * d) / (1 - r01 * r01 * ph)
        r = solve_rcwa([{"d": d, "eps_const": eps_d}], lam, 1.2, 4, pol=pol, theta_inc=th)
        assert abs(r["R"] - abs(ra) ** 2) < 1e-13 and abs(r["T"] - abs(ta) ** 2) < 1e-13

    # 4. Asymmetric dielectric grating: fast Hermitian vs general eigensolver & mirror flip
    s1 = [(0.0, 0.25, 4.0), (0.25, 0.45, 2.25), (0.45, 1.0, 1.0)]
    s2 = [(1.0 - x1, 1.0 - x0, ev) for x0, x1, ev in reversed(s1)]
    for pol in ("TE", "TM"):
        ra = solve_rcwa([{"d": 0.5, "segments": s1}], 0.617, 1.83, 18, pol=pol, lossless_fast=True)
        rb = solve_rcwa([{"d": 0.5, "segments": s1}], 0.617, 1.83, 18, pol=pol, lossless_fast=False)
        rc = solve_rcwa([{"d": 0.5, "segments": s2}], 0.617, 1.83, 18, pol=pol, lossless_fast=True)
        assert abs(ra["A"]) < 1e-13
        assert abs(ra["eta_x"] - rb["eta_x"]) < 1e-12
        assert abs(ra["eta_x"] + rc["eta_x"]) < 1e-12 and abs(ra["eta_z"] - rc["eta_z"]) < 1e-12

    print("RCWA self-validation PASSED (Fresnel, lossy metal Airy, oblique slab Airy, Hermitian==general, mirror symmetry, |A|<1e-13)")


if __name__ == "__main__":
    validate_solver()
