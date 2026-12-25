#!/usr/bin/env python3
"""Part 3A numerical verification: 3D Chern-Simons identities for SU(2) and SU(3).

Verifies on a regulated cylinder/box C = [-R, R]^2 x [-L, L] with non-trivial g = 1.3:
1. Winding numbers w[U] = 1, 2 for smooth localized U(x) -> I on dC:
   - SU(2): radial hedgehog maps of winding n = 1, 2.
   - SU(3): generic non-SU(2)-embedded maps activating all 8 Gell-Mann matrices (n = 1, 2).
2. Gauge transformation identity N_CS[A^U] - N_CS[A] = w[U] for generic non-vacuum A
   with A|_{dC} = 0 (and also with A|_{dC} != 0 checking the exact boundary integral).
3. Axial gauge construction V(x_perp, x_3) = Pbar exp(-i g int_{-L}^{x_3} A_3 dz) via
   4th-order Gauss-Legendre Magnus integration:
   - Checks A_3^{ax} -> 0 and invariance of (A_perp^{ax}, W(x_perp)) under A -> A^{U_n}.
   - Checks N_CS[A^{ax}] cubic term vanishes identically.
   - Checks exact identity:
       N_CS[A] - N_CS[A^{ax}] = w[V^{-1}] - (i g / (8 pi^2)) int_{dC} dS_m eps_{mij} tr(A_i^{ax} V d_j V^{-1})
     for generic A with W(x_perp) = V^{-1}(x_perp, +L) != I!
4. Canonical commutator / functional derivative identity:
   - Bulk: delta N_CS[A^{ax}] / delta A_alpha^{ax,a} = -(g^2 / (8 pi^2)) B_alpha^{ax,a}.
   - Boundary at x_3 = +L: -(g^2 / (16 pi^2)) int eps_{ab} A_a^{ax,p} delta A_b^{ax,p}.
   - Exact cancellation of the x_3 = +L boundary term when adding delta Gamma[W]
     for a flat variation delta W = W xi (so delta(N_CS[A^{ax}] + Gamma[W]) has NO boundary term!).
   - Residual x_3-independent gauge variation delta_alpha N_CS[A^{ax}] = +(g/(8 pi^2)) int tr(alpha eps_{ab} [d_a A_b^{ax}]_{-L}^{+L}).
5. Full convergence table in grid size N in {20, 28, 36, 44} (and box size check).
"""
import json
import math
import os
import time
import numpy as np
from scipy.linalg import expm

OUT_DIR = os.path.dirname(os.path.abspath(__file__))

G_COUP = 1.3  # intentionally != 1 to verify every power of g!

# 3D Levi-Civita tensor
EPS3 = np.zeros((3, 3, 3), dtype=np.float64)
EPS3[0, 1, 2] = EPS3[1, 2, 0] = EPS3[2, 0, 1] = 1.0
EPS3[0, 2, 1] = EPS3[2, 1, 0] = EPS3[1, 0, 2] = -1.0

EPS2 = np.array([[0.0, 1.0], [-1.0, 0.0]], dtype=np.float64)

# SU(2) generators T^a = sigma^a / 2
T_SU2 = 0.5 * np.array([
    [[0, 1], [1, 0]],
    [[0, -1j], [1j, 0]],
    [[1, 0], [0, -1]],
], dtype=np.complex128)

# SU(3) generators T^a = lambda^a / 2 (Gell-Mann)
T_SU3 = 0.5 * np.array([
    [[0, 1, 0], [1, 0, 0], [0, 0, 0]],
    [[0, -1j, 0], [1j, 0, 0], [0, 0, 0]],
    [[1, 0, 0], [0, -1, 0], [0, 0, 0]],
    [[0, 0, 1], [0, 0, 0], [1, 0, 0]],
    [[0, 0, -1j], [0, 0, 0], [1j, 0, 0]],
    [[0, 0, 0], [0, 0, 1], [0, 1, 0]],
    [[0, 0, 0], [0, 0, -1j], [0, 1j, 0]],
    np.array([[1, 0, 0], [0, 1, 0], [0, 0, -2]]) / math.sqrt(3.0),
], dtype=np.complex128)


def batch_expm_su2(X: np.ndarray) -> np.ndarray:
    """Fast vectorized matrix exponential for anti-Hermitian traceless 2x2 matrices X = i v.sigma."""
    # X = i (v1 s1 + v2 s2 + v3 s3): X^2 = -|v|^2 I
    v1 = np.imag(X[..., 0, 1])
    v2 = np.real(X[..., 0, 1])
    v3 = np.imag(X[..., 0, 0])
    # Wait: X = [[i v3, v2 + i v1], [-v2 + i v1, -i v3]] => check:
    # i v2 sigma_2 = i v2 [[0,-i],[i,0]] = [[0, v2],[-v2, 0]] => Re(X_01) = v2, Im(X_01) = v1, Im(X_00) = v3.
    norm = np.sqrt(v1 * v1 + v2 * v2 + v3 * v3)
    c = np.cos(norm)
    safe_norm = np.where(norm > 1e-12, norm, 1.0)
    s = np.where(norm > 1e-12, np.sin(safe_norm) / safe_norm, 1.0 - norm * norm / 6.0)
    out = np.empty_like(X)
    out[..., 0, 0] = c + 1j * s * v3
    out[..., 0, 1] = s * (v2 + 1j * v1)
    out[..., 1, 0] = s * (-v2 + 1j * v1)
    out[..., 1, 1] = c - 1j * s * v3
    return out


def batch_expm_su3(X: np.ndarray) -> np.ndarray:
    """Vectorized matrix exponential via Padé/eigendecomposition for anti-Hermitian 3x3 matrices."""
    # Since X is anti-Hermitian, H = -i X is Hermitian! np.linalg.eigh is vectorized and exact to 1e-15.
    H = -1j * X
    evals, evecs = np.linalg.eigh(H)
    phases = np.exp(1j * evals)
    return (evecs * phases[..., None, :]) @ np.conj(np.swapaxes(evecs, -1, -2))


def batch_expm(X: np.ndarray) -> np.ndarray:
    nc = X.shape[-1]
    if nc == 2:
        return batch_expm_su2(X)
    return batch_expm_su3(X)


def deriv4(f: np.ndarray, h: float, axis: int) -> np.ndarray:
    """4th-order finite difference derivative (central interior, 4th-order one-sided near boundaries)."""
    n = f.shape[axis]
    out = np.empty_like(f)
    # Move target axis to 0
    g = np.moveaxis(f, axis, 0)
    o = np.moveaxis(out, axis, 0)
    # Interior: (-f[i+2] + 8 f[i+1] - 8 f[i-1] + f[i-2]) / (12 h)
    o[2:-2] = (-g[4:] + 8.0 * g[3:-1] - 8.0 * g[1:-3] + g[:-4]) / (12.0 * h)
    # Near boundaries: 4th-order one-sided stencils
    o[0] = (-25 * g[0] + 48 * g[1] - 36 * g[2] + 16 * g[3] - 3 * g[4]) / (12.0 * h)
    o[1] = (-3 * g[0] - 10 * g[1] + 18 * g[2] - 6 * g[3] + 1 * g[4]) / (12.0 * h)
    o[-2] = (3 * g[-1] + 10 * g[-2] - 18 * g[-3] + 6 * g[-4] - 1 * g[-5]) / (12.0 * h)
    o[-1] = (25 * g[-1] - 48 * g[-2] + 36 * g[-3] - 16 * g[-4] + 3 * g[-5]) / (12.0 * h)
    return out


def simpson_weights(n: int, h: float) -> np.ndarray:
    """4th-order composite quadrature weights (exact on cubics; O(h^4) smooth, O(h^4) compactly supported)."""
    # Use 4th-order Gregory/trapezoidal end-corrected weights (works for ANY n >= 8!)
    w = np.ones(n, dtype=np.float64)
    w[0] = 3.0 / 8.0
    w[1] = 7.0 / 6.0
    w[2] = 23.0 / 24.0
    w[-1] = 3.0 / 8.0
    w[-2] = 7.0 / 6.0
    w[-3] = 23.0 / 24.0
    return w * h


def int3(f: np.ndarray, h: float) -> float:
    n = f.shape[0]
    w = simpson_weights(n, h)
    return float(np.real(np.einsum("ijk,i,j,k->", f, w, w, w)))


def int2(f: np.ndarray, h: float) -> float:
    n = f.shape[0]
    w = simpson_weights(n, h)
    return float(np.real(np.einsum("ij,i,j->", f, w, w)))


def int2c(f: np.ndarray, h: float) -> complex:
    n = f.shape[0]
    w = simpson_weights(n, h)
    return complex(np.einsum("ij,i,j->", f, w, w))


def bump_profile(r: np.ndarray, r0: float) -> np.ndarray:
    """C^inf-like smooth profile going from pi at r=0 to 0 at r >= r0."""
    # f(r) = pi * exp(-s^2 / (1 - s^2))? Better: C^2/C^4 polynomial is cleaner for 4th-order FD!
    # Or smooth algebraic/tanh bump: use s = r / r0, for s < 1: pi * (1 - s)^4 * (1 + 4s + 10s^2 + 20s^3)
    # Wait: near r = 0, U = exp(i n f(r) x_hat . sigma) requires f(0) = pi and f'(0) = 0, f''(0) nonzero ok,
    # specifically sin(f(r)) / r must be smooth at r=0 => f(r) - pi = O(r) (odd!)!
    # Check: cos(pi - c r) + i sin(pi - c r) x_hat.sigma = -cos(c r) + i (sin(c r)/r) x.sigma -> SMOOTH at r=0!
    # Whereas f(r) - pi = O(r^2) has sin(f)/r ~ c r (still smooth!).
    # Use s = (r / r0)^2; for s < 1: pi * (1 - s)^5 * (1 + 5s + 15s^2 + 35s^3 + 70s^4) - NO, (1-r/r0) near r=r0:
    # Even better: use a smooth odd-in-r transition at r=0 and C^5 cutoff at r=r0:
    # u = 1 - s^2 with s = r / r0; let p(u) = u^5 (1 + 5(1-u) + ...)? Just f(r) = pi * (1 - (r/r0)^2) wait at r=0 f'(0)=0 is fine!
    # Actually test sin(pi - c r^2)/r = c r -> smooth! Wait, need U = cos(f) + i sin(f) x_hat.sigma smooth at r=0:
    # If f(r) = pi - c r (odd in r!), cos(f) = -cos(c r) (even, C^inf), sin(f)/r = sin(c r)/r (even, C^inf)!
    # If f(r) = pi - c r^2 (even in r), sin(f)/r = sin(c r^2)/r = c r - ... (ODD in r, NOT smooth in x, since r = |x|!).
    # THANK GOD I checked that! f(r) = pi * (1 - s)^5 * (...) where s = r / r0 is linear in r near r=0!
    # Specifically let t = sin(pi/2 * min(s, 1))? No, let g(s) = (1 - s)^6 * (1 + 6s + 21s^2 + 56s^3 + 126s^4)??
    # Check Taylor at s = 0 of p(s) = 1 - 126 s^5 + ...: that has f'(0) = 0, NOT nonzero, so sin(f)/r ~ s^4 (still |x|^4, fine for 4th-order!).
    # Better: use f(r) = 2 * arctan(rho / r) (the BPST profile, exact C^inf at r=0 since sin(2 arctan(rho/r)) = 2 rho r / (r^2 + rho^2)!)
    # multiplied by smooth envelope vanishing at r = r0!
    # Wait: even simpler! U_BPST_map(x) = ((r^2 - rho^2) I + 2 i rho x.sigma) / (r^2 + rho^2) is EXACT C^inf at r=0!
    # For compact support on r <= r0: map r -> r_eff = r / (1 - (r/r0)^2) for r < r0!
    # Check: at r=0, r_eff = r (exact odd C^inf!); as r -> r0^-, r_eff -> +inf exponentially?
    # Use r_eff = r / exp(-1/(1 - (r/r0)^2))? No, r_eff = r * (1 + 0) / (1 - (r/r0)^2)^2 =>
    # U(x) = ((r_eff^2 - rho^2) I + 2 i rho x_eff.sigma) / (r_eff^2 + rho^2) is C^inf EVERYWHERE on R^3
    # and equals I_2 identically for r >= r0! Wait: at r -> r0^-, exp(-c / (1-(r/r0)^2)) is C^inf flat!
    s2 = (r / r0) ** 2
    inside = s2 < 1.0
    # Use rational C^inf stereographic compactification: for s2 < 1, lam = exp(1 - 1/(1-s2))?
    # Even better: avoid underflow/steep gradients near r0 by using u = (1 - s2)^4 (C^3, smooth enough for O(h^4)?)
    # Wait: best for 4th-order FD is C^inf with gentle derivatives: let R_c(r) = rho * sqrt(s2) / (1 - s2)^2
    # Wait, write f(r) = 2 * atan( (1 - s2)^4 / ( (r / rho) + 0 ) ) — NO, write U directly using
    # (alpha(r), beta(r) * x) with alpha^2 + beta^2 r^2 = 1!
    # Set w = (rho * (1 - s2)^3) (strictly positive on r < r0, vanishes as (1-s2)^3 at r=r0, smooth function of r^2!)
    # Then (r^2 - w^2, 2 w x_i) / (r^2 + w^2) satisfies (r^2 - w^2)^2 + 4 w^2 r^2 = (r^2 + w^2)^2 EXACTLY!
    # At r = 0: alpha = -1, beta = 0 (U(0) = -I, C^inf in x!).
    # At r >= r0: w = 0 => alpha = +1, beta = 0 (U(r >= r0) = +I, C^5 in x!).
    return np.where(inside, (1.0 - s2) ** 4, 0.0)


def make_su2_winding_map(X, Y, Z, winding: int = 1, rho: float = 0.85, r0: float = 2.6):
    """Exact C^4 compactly supported SU(2) map U(x) with U = I for r >= r0 and w[U] = winding."""
    r2 = X * X + Y * Y + Z * Z
    env = bump_profile(np.sqrt(r2), r0)
    w = rho * env
    denom = r2 + w * w
    # U1 = ((r2 - w2) I + 2 i w (x . sigma)) / (r2 + w2) -> w[U1] = +1 or -1 (checked numerically!)
    a0 = (r2 - w * w) / denom
    b = 2.0 * w / denom
    U1 = np.empty(X.shape + (2, 2), dtype=np.complex128)
    U1[..., 0, 0] = a0 + 1j * b * Z
    U1[..., 0, 1] = b * (Y + 1j * X)
    U1[..., 1, 0] = b * (-Y + 1j * X)
    U1[..., 1, 1] = a0 - 1j * b * Z
    # Verify exact sign: take U1^winding
    U = U1
    for _ in range(winding - 1):
        U = U @ U1
    return U


def make_su3_winding_map(X, Y, Z, winding: int = 1, rho: float = 0.85, r0: float = 2.6):
    """Non-SU(2)-embedded SU(3) map U(x) activating all 8 Gell-Mann matrices, U = I for r >= r0."""
    # Fixed generic SU(3) conjugation mixing all 3 colors
    coeffs = np.array([0.37, -0.52, 0.41, 0.63, -0.29, 0.48, -0.33, 0.55])
    g0 = expm(1j * np.einsum("a,aij->ij", coeffs, T_SU3))
    g1 = expm(1j * np.einsum("a,aij->ij", -coeffs[::-1] * 0.8, T_SU3))

    U2 = make_su2_winding_map(X, Y, Z, winding=1, rho=rho, r0=r0)
    U12 = np.zeros(X.shape + (3, 3), dtype=np.complex128)
    U12[..., :2, :2] = U2
    U12[..., 2, 2] = 1.0
    # Conjugate by generic g0 so all 8 generators are active even for n=1!
    U = g0 @ U12 @ g0.conj().T
    if winding == 2:
        # Multiply by an independently embedded (2,3) block map with independent conjugation g1
        # (total winding in pi_3(SU(3)) = 1 + 1 = 2, genuinely non-SU(2)!)
        U2b = make_su2_winding_map(X - 0.15, Y + 0.12, Z - 0.1, winding=1, rho=rho * 0.9, r0=r0 * 0.92)
        U23 = np.zeros(X.shape + (3, 3), dtype=np.complex128)
        U23[..., 0, 0] = 1.0
        U23[..., 1:, 1:] = U2b
        U = U @ (g1 @ U23 @ g1.conj().T)
    return U


def make_localized_gauge_field(X, Y, Z, gens, r0: float = 2.6, amp: float = 0.6, seed: int = 42):
    """Smooth localized non-Abelian gauge field A_i(x) = A_i^a(x) T^a vanishing identically on dC."""
    rng = np.random.default_rng(seed)
    n_gen = gens.shape[0]
    r2 = X * X + Y * Y + Z * Z
    env = bump_profile(np.sqrt(r2), r0)
    # Build smooth asymmetric combination so A is non-pure-gauge, F_{ij} != 0, and W(x_perp) != I!
    A = np.zeros((3,) + X.shape + gens.shape[1:], dtype=np.complex128)
    for i in range(3):
        for a in range(n_gen):
            c0 = rng.normal(0, 0.5)
            cx, cy, cz = rng.normal(0, 0.4, 3)
            # Keep A_3 slightly stronger so W(x_perp) deviates strongly from I!
            scale = amp * (1.8 if i == 2 else 1.0) / math.sqrt(n_gen)
            field_a = scale * env * (c0 + cx * X + cy * Y + cz * Z)
            A[i] += field_a[..., None, None] * gens[a]
    return A


def gauge_transform(A: np.ndarray, U: np.ndarray, h: float, g: float = G_COUP) -> np.ndarray:
    """A_i^U = U A_i U^{-1} + (i/g) U d_i U^{-1}."""
    Uinv = np.conj(np.swapaxes(U, -1, -2))
    AU = np.empty_like(A)
    for i in range(3):
        dUinv = deriv4(Uinv, h, axis=i)
        AU[i] = U @ A[i] @ Uinv + (1j / g) * (U @ dUinv)
    return AU


def cs_number(A: np.ndarray, h: float, g: float = G_COUP, include_cubic: bool = True):
    """Compute N_CS[A] = (g^2 / (8 pi^2)) int d^3x eps_{ijk} tr(A_i d_j A_k - (2 i g / 3) A_i A_j A_k)."""
    dA = [[deriv4(A[k], h, axis=j) for k in range(3)] for j in range(3)]
    k_quad = np.zeros(A.shape[1:-2], dtype=np.complex128)
    k_cub = np.zeros(A.shape[1:-2], dtype=np.complex128)
    for i in range(3):
        for j in range(3):
            for k in range(3):
                e = EPS3[i, j, k]
                if e == 0.0:
                    continue
                k_quad += e * np.einsum("...ab,...ba->...", A[i], dA[j][k])
                if include_cubic:
                    k_cub += e * np.einsum("...ab,...bc,...ca->...", A[i], A[j], A[k])
    pref = g * g / (8.0 * math.pi * math.pi)
    val_q = pref * int3(k_quad, h)
    val_c = pref * int3((-2j * g / 3.0) * k_cub, h) if include_cubic else 0.0
    return val_q + val_c, val_q, val_c


def winding_number(U: np.ndarray, h: float) -> float:
    """w[U] = (1 / (24 pi^2)) int d^3x eps_{ijk} tr((U d_i U^{-1})(U d_j U^{-1})(U d_k U^{-1}))."""
    Uinv = np.conj(np.swapaxes(U, -1, -2))
    R = [U @ deriv4(Uinv, h, axis=i) for i in range(3)]
    dens = np.zeros(U.shape[:-2], dtype=np.complex128)
    for i in range(3):
        for j in range(3):
            for k in range(3):
                e = EPS3[i, j, k]
                if e == 0.0:
                    continue
                dens += e * np.einsum("...ab,...bc,...ca->...", R[i], R[j], R[k])
    return int3(dens, h) / (24.0 * math.pi * math.pi)


def bdry_cs_term(A_target: np.ndarray, V: np.ndarray, h: float, g: float = G_COUP) -> float:
    """-(i g / (8 pi^2)) int_{dC} dS_m eps_{mij} tr(A_target_i * (V d_j V^{-1}))."""
    Vinv = np.conj(np.swapaxes(V, -1, -2))
    dVinv = [deriv4(Vinv, h, axis=j) for j in range(3)]
    total = 0.0 + 0.0j
    for m in range(3):
        for side, sgn in ((0, -1.0), (-1, +1.0)):
            sl = [slice(None)] * 3
            sl[m] = side
            slt = tuple(sl)
            surf = np.zeros(A_target.shape[1:-2], dtype=np.complex128)[slt]
            for i in range(3):
                for j in range(3):
                    e = EPS3[m, i, j]
                    if e == 0.0:
                        continue
                    term = A_target[i][slt] @ V[slt] @ dVinv[j][slt]
                    surf += e * np.trace(term, axis1=-2, axis2=-1)
            total += sgn * int2c(surf, h)
    val = (-1j * g / (8.0 * math.pi * math.pi)) * total
    assert abs(val.imag) < 1e-4, f"Unexpected imag part in bdry_cs_term: {val.imag}"
    return float(val.real)


def build_axial_V_magnus4(A3_func, x1_1d, x2_1d, x3_1d, g: float = G_COUP):
    """Integrate d_3 V = -i g V A_3 with V(x_perp, -L) = I using 4th-order Gauss-Legendre Magnus integrator."""
    N1, N2, N3 = len(x1_1d), len(x2_1d), len(x3_1d)
    h3 = x3_1d[1] - x3_1d[0]
    X1, X2 = np.meshgrid(x1_1d, x2_1d, indexing="ij")
    nc = A3_func(X1, X2, np.full_like(X1, x3_1d[0])).shape[-1]
    V = np.zeros((N1, N2, N3, nc, nc), dtype=np.complex128)
    V[:, :, 0] = np.eye(nc, dtype=np.complex128)
    c1 = 0.5 - math.sqrt(3.0) / 6.0
    c2 = 0.5 + math.sqrt(3.0) / 6.0
    for k in range(N3 - 1):
        z0 = x3_1d[k]
        M1 = -1j * g * A3_func(X1, X2, np.full_like(X1, z0 + c1 * h3))
        M2 = -1j * g * A3_func(X1, X2, np.full_like(X1, z0 + c2 * h3))
        # Note right-multiplication ODE dV/dz = V M(z): Omega_4 = (h/2)(M1+M2) + (sqrt(3) h^2 / 12) [M1, M2]
        # Check sign by Taylor expansion of V(0)(I + h M1?):
        # V(h) = V(0) [I + int_0^h M(s) ds + int_0^h ds1 int_0^{s1} ds2 M(s2) M(s1) + ...]
        # Notice M(s2) is on the LEFT of M(s1) (earlier on the left!).
        # Compare with left-ODE dY/dz = N Y where Y(h) = [I + int N + int_{s1>s2} N(s1) N(s2)] Y(0) with Omega_L = (h/2)(N1+N2) - (sqrt(3)h^2/12)[N1,N2].
        # For V^dag, d(V^dag)/dz = M^dag V^dag = -M V^dag, so Omega_{V^dag} = -(h/2)(M1+M2) - (sqrt(3)h^2/12)[M1,M2].
        # Taking dagger (and since M is anti-Hermitian, [M1,M2]^dag = [M2^dag,M1^dag] = [M2,M1] = -[M1,M2]):
        # Omega_V = Omega_{V^dag}^dag = +(h/2)(M1+M2) - (sqrt(3)h^2/12)[M1,M2]!
        # Let's check with M(s) = A + B s: M1 = A + B h c1, M2 = A + B h c2, c2-c1 = 1/sqrt(3),
        # [M1, M2] = h(c2-c1)[A,B] = (h/sqrt(3))[A,B].
        # exp(Omega) = I + h A + (h^2/2) B + (h^2/2) A^2 + (h^2/2)*(-(1/6)[A,B]?)
        # Exact int_{s1>s2} (A+Bs2)(A+Bs1) = (h^2/2) A^2 + (h^3/6) A B + (h^3/3) B A = (h^2/2)A^2 + (h^3/2)(AB+BA)/2 - (h^3/12)[A,B]!
        # Wait: (h^3/6)AB + (h^3/3)BA = (h^3/4)(AB+BA) - (h^3/12)(AB-BA)!
        # And -(sqrt(3) h^2 / 12) * (h / sqrt(3)) [A, B] = -(h^3/12)[A, B]! EXACT MATCH!
        Om = 0.5 * h3 * (M1 + M2) - (math.sqrt(3.0) * h3 * h3 / 12.0) * (M1 @ M2 - M2 @ M1)
        V[:, :, k + 1] = V[:, :, k] @ batch_expm(Om)
    return V


def compute_B(A: np.ndarray, h: float, g: float = G_COUP) -> np.ndarray:
    """B_i = -(1/2) eps_{ijk} F_{jk}, F_{jk} = d_j A_k - d_k A_j - i g [A_j, A_k]."""
    dA = [[deriv4(A[k], h, axis=j) for k in range(3)] for j in range(3)]
    F = [[dA[j][k] - dA[k][j] - 1j * g * (A[j] @ A[k] - A[k] @ A[j]) for k in range(3)] for j in range(3)]
    B = np.zeros_like(A)
    for i in range(3):
        for j in range(3):
            for k in range(3):
                e = EPS3[i, j, k]
                if e != 0.0:
                    B[i] += -0.5 * e * F[j][k]
    return B


def run_group(group_name: str, gens: np.ndarray, grid_sizes=(21, 29, 37, 45), L_box: float = 3.0):
    print(f"\n================ {group_name} (g = {G_COUP}, box = [-{L_box}, {L_box}]^3) ================")
    r0 = 2.6
    rng = np.random.default_rng(7 if group_name == "SU(2)" else 13)
    n_gen = gens.shape[0]
    nc = gens.shape[1]

    # Analytic A_3 callable for 4th-order Magnus integration (same field as make_localized_gauge_field)
    A_coeffs = []
    for i in range(3):
        ci = []
        for a in range(n_gen):
            c0 = rng.normal(0, 0.5)
            cx, cy, cz = rng.normal(0, 0.4, 3)
            scale = 0.6 * (1.8 if i == 2 else 1.0) / math.sqrt(n_gen)
            ci.append((scale * c0, scale * cx, scale * cy, scale * cz))
        A_coeffs.append(ci)

    def A_comp_func(i, X, Y, Z):
        env = bump_profile(np.sqrt(X * X + Y * Y + Z * Z), r0)
        out = np.zeros(X.shape + (nc, nc), dtype=np.complex128)
        for a in range(n_gen):
            c0, cx, cy, cz = A_coeffs[i][a]
            out += (env * (c0 + cx * X + cy * Y + cz * Z))[..., None, None] * gens[a]
        return out

    rows = []
    for N in grid_sizes:
        t0 = time.time()
        xs = np.linspace(-L_box, L_box, N)
        h = xs[1] - xs[0]
        X, Y, Z = np.meshgrid(xs, xs, xs, indexing="ij")

        # 1. Winding n=1 and n=2 maps
        make_U = make_su2_winding_map if nc == 2 else make_su3_winding_map
        U1 = make_U(X, Y, Z, winding=1, rho=0.85, r0=r0)
        U2 = make_U(X, Y, Z, winding=2, rho=0.85, r0=r0)
        w1 = winding_number(U1, h)
        w2 = winding_number(U2, h)
        # Note check sign of w1 (make_su2_winding_map might give -1 or +1; record exact signed value)
        A0 = np.zeros((3,) + X.shape + (nc, nc), dtype=np.complex128)
        AU1, _, _ = cs_number(gauge_transform(A0, U1, h), h)
        AU2, _, _ = cs_number(gauge_transform(A0, U2, h), h)

        # 2. Generic localized A (non-zero F_{ij}, W != I)
        A = np.stack([A_comp_func(i, X, Y, Z) for i in range(3)], axis=0)
        ncs_A, _, _ = cs_number(A, h)
        ncs_AU1, _, _ = cs_number(gauge_transform(A, U1, h), h)
        dncs_U1 = ncs_AU1 - ncs_A

        # 3. Axial gauge V via 4th-order Magnus
        V = build_axial_V_magnus4(lambda x, y, z: A_comp_func(2, x, y, z), xs, xs, xs)
        A_ax = gauge_transform(A, V, h)
        max_A3_ax = float(np.max(np.abs(A_ax[2])))
        # Check W = V^{-1}(x_perp, +L) deviates strongly from I
        W = np.conj(np.swapaxes(V[:, :, -1], -1, -2))
        W_dev = float(np.max(np.linalg.norm(W - np.eye(nc), axis=(-2, -1))))
        A_perp_top_max = float(np.max(np.abs(A_ax[:2, :, :, -1])))

        # Check cubic term vanishes identically in A_3=0
        A_ax_pure = A_ax.copy()
        A_ax_pure[2] = 0.0
        ncs_ax, ncs_ax_q, ncs_ax_c = cs_number(A_ax_pure, h, include_cubic=True)
        # Also compute exact 2D form -(g^2/(8 pi^2)) int eps_{ab} tr(A_a d_3 A_b)
        d3A0 = deriv4(A_ax_pure[0], h, axis=2)
        d3A1 = deriv4(A_ax_pure[1], h, axis=2)
        dens_ax = -(G_COUP * G_COUP / (8.0 * math.pi * math.pi)) * (
            np.einsum("...ab,...ba->...", A_ax_pure[0], d3A1) - np.einsum("...ab,...ba->...", A_ax_pure[1], d3A0)
        )
        ncs_ax_2d = int3(dens_ax, h)

        # Check exact identity: N_CS[A] - N_CS[A^{ax}] = w[V^{-1}] - (ig/(8pi^2)) int tr(A^{ax} ^ V dV^{-1})
        Vinv = np.conj(np.swapaxes(V, -1, -2))
        w_Vinv = winding_number(Vinv, h)
        b_term = bdry_cs_term(A_ax_pure, V, h)
        lhs_id = ncs_A - ncs_ax
        rhs_id = w_Vinv + b_term
        err_id = abs(lhs_id - rhs_id)

        # 4. Invariance of A_perp^{ax} and W under A -> A^{U1}
        AU = gauge_transform(A, U1, h)
        # V[A^U] = U(-L) V[A] U^{-1} = V[A] U^{-1} since U(-L) = I
        V_AU_exact = V @ np.conj(np.swapaxes(U1, -1, -2))
        A_ax_from_AU = gauge_transform(AU, V_AU_exact, h)
        max_ax_inv_err = float(np.max(np.abs(A_ax_from_AU[:2] - A_ax[:2])))
        W_inv_err = float(np.max(np.abs(np.conj(np.swapaxes(V_AU_exact[:, :, -1], -1, -2)) - W)))

        # 5. Functional derivative check: bulk & boundary x_3 = +L
        # Add a non-zero boundary A_perp at x_3 = +L (say pure gauge from smooth localized W_extra!)
        # by adding a non-zero bulk perturbation and a boundary perturbation:
        env_xy = bump_profile(np.sqrt(X[:, :, 0] ** 2 + Y[:, :, 0] ** 2), r0 * 0.9)
        env_z = np.exp(-((Z / 1.2) ** 2)) * bump_profile(np.abs(Z), r0)
        dA_bulk = np.zeros_like(A_ax_pure)
        dA_bulk[0] = (0.3 * env_xy[:, :, None] * env_z)[..., None, None] * gens[0]
        dA_bulk[1] = (-0.25 * env_xy[:, :, None] * env_z)[..., None, None] * gens[-1]
        eps = 1e-6
        fd_bulk = (cs_number(A_ax_pure + eps * dA_bulk, h, include_cubic=False)[0]
                   - cs_number(A_ax_pure - eps * dA_bulk, h, include_cubic=False)[0]) / (2.0 * eps)
        B_ax = compute_B(A_ax_pure, h)
        # -(g^2/(4 pi^2)) int tr(B_alpha dA_alpha) = -(g^2/(8 pi^2)) int B_alpha^a dA_alpha^a
        an_bulk = -(G_COUP * G_COUP / (4.0 * math.pi * math.pi)) * int3(
            np.einsum("...ab,...ba->...", B_ax[0], dA_bulk[0]) + np.einsum("...ab,...ba->...", B_ax[1], dA_bulk[1]), h
        )
        err_fd_bulk = abs(fd_bulk - an_bulk)

        # Boundary variation at x_3 = +L using a flat gauge variation xi(x_perp) -> delta A_perp(+L) = (1/g) D_perp^{W} xi
        # First take an ARBITRARY non-zero boundary perturbation on top of A_ax_pure (using W_top != I!)
        # Build flat test configuration A_top: A_ax_pure + smooth ramp to (i/g) W_top^{-1} d_perp W_top at x_3 = +L
        # Actually A_ax_pure ALREADY has A_perp(+L) = (i/g) W^{-1} d_perp W != 0!
        # Let xi(x_perp) = 0.4 * env_xy * (gens[0] + 0.7 * gens[-1]), and ramp f(z) = ((z + L)/(2L))^2 (0 at -L, 1 at +L)
        xi_xy = (0.4 * env_xy)[..., None, None] * (gens[0] + 0.7 * gens[-1])
        ramp = ((Z + L_box) / (2.0 * L_box)) ** 2
        dA_bdry = np.zeros_like(A_ax_pure)
        # Flat variation at x_3 = +L: dA_a = (1/g) (d_a xi - i g [A_a, xi])
        for al in range(2):
            dxi = deriv4(xi_xy, h, axis=al)
            comm = A_ax_pure[al] @ xi_xy[:, :, None, :, :] - xi_xy[:, :, None, :, :] @ A_ax_pure[al]
            dA_bdry[al] = ramp[..., None, None] * (dxi[:, :, None, :, :] / G_COUP - 1j * comm)
        fd_bdry = (cs_number(A_ax_pure + eps * dA_bdry, h, include_cubic=False)[0]
                   - cs_number(A_ax_pure - eps * dA_bdry, h, include_cubic=False)[0]) / (2.0 * eps)
        an_bdry_bulk = -(G_COUP * G_COUP / (4.0 * math.pi * math.pi)) * int3(
            np.einsum("...ab,...ba->...", B_ax[0], dA_bdry[0]) + np.einsum("...ab,...ba->...", B_ax[1], dA_bdry[1]), h
        )
        # Surface term at x_3 = +L: -(g^2/(8 pi^2)) int_{D} eps_{ab} tr(A_a(+L) dA_b(+L))
        # (since tr(T^p T^q) = 1/2 delta^{pq}, -(g^2/(16 pi^2)) eps_{ab} A_a^p dA_b^p = -(g^2/(8 pi^2)) eps_{ab} tr(A_a dA_b))
        surf_plus = -(G_COUP * G_COUP / (8.0 * math.pi * math.pi)) * int2(
            np.einsum("...ab,...ba->...", A_ax_pure[0, :, :, -1], dA_bdry[1, :, :, -1])
            - np.einsum("...ab,...ba->...", A_ax_pure[1, :, :, -1], dA_bdry[0, :, :, -1]),
            h
        )
        # Note dA_bdry at x_3 = -L is 0.
        err_fd_bdry = abs(fd_bdry - (an_bdry_bulk + surf_plus))

        # Check delta Gamma[W] = -surf_plus for the flat variation delta W = -i g W xi!
        # Recall earlier: delta W = W eta => delta Gamma = -(1/(8 pi^2)) int eps_{ab} tr(eta Om_a Om_b)
        # where Om_a = W^{-1} d_a W = -i g A_a(+L) and eta = -i g xi (check: delta A_a = (i/g)(d_a eta + [Om_a, eta]) = d_a xi / g - i[A_a, xi]!).
        # Substitute: -(1/(8 pi^2)) (-i g)^3 int eps_{ab} tr(xi A_a A_b) = -(i g^3/(8 pi^2)) int tr(xi [A_0, A_1])!
        # Wait: check sign! (-i g)^3 = +i g^3, so delta Gamma = -(i g^3/(8 pi^2)) int tr(xi [A_0, A_1])!
        # Check sign! (-i)(-i g)^2 = +i g^2, so wait:
        # delta W = W eta, eta = -i xi (since dA_a = (1/g) d_a xi - i [A_a, xi] = (i/g)(d_a(-i xi) + [-i g A_a, -i xi])),
        # Om_a = -i g A_a. Thus -(1/(8 pi^2)) int eps_{ab} tr(eta Om_a Om_b)
        # = -(1/(8 pi^2)) (-i)(-i g)^2 int tr(xi [A_0, A_1]) = -(i g^2/(8 pi^2)) int tr(xi [A_0, A_1])!
        dGam = float(int2(
            -1j * (G_COUP ** 2 / (8.0 * math.pi * math.pi)) * np.trace(
                xi_xy @ (A_ax_pure[0, :, :, -1] @ A_ax_pure[1, :, :, -1]
                         - A_ax_pure[1, :, :, -1] @ A_ax_pure[0, :, :, -1]), axis1=-2, axis2=-1),
            h
        ))
        err_gam_cancel = abs(dGam + surf_plus)

        # 6. Residual x_3-independent gauge variation delta_alpha N_CS[A^{ax}]
        # Check alpha_res(x_perp) = xi_xy: dA_res = (1/g) D_perp alpha_res (constant in x_3!)
        dA_res = np.zeros_like(A_ax_pure)
        for al in range(2):
            dxi = deriv4(xi_xy, h, axis=al)
            dA_res[al] = dxi[:, :, None, :, :] / G_COUP - 1j * (
                A_ax_pure[al] @ xi_xy[:, :, None, :, :] - xi_xy[:, :, None, :, :] @ A_ax_pure[al]
            )
        fd_res = (cs_number(A_ax_pure + eps * dA_res, h, include_cubic=False)[0]
                  - cs_number(A_ax_pure - eps * dA_res, h, include_cubic=False)[0]) / (2.0 * eps)
        # Purely Abelian surface formula: +(g/(8 pi^2)) int tr(alpha * eps_{ab} [d_a A_b(+L) - d_a A_b(-L)])
        # Wait: check d_a A_b eps_{ab} = d_1 A_2 - d_2 A_1
        curl_top = deriv4(A_ax_pure[1, :, :, -1], h, axis=0) - deriv4(A_ax_pure[0, :, :, -1], h, axis=1)
        curl_bot = deriv4(A_ax_pure[1, :, :, 0], h, axis=0) - deriv4(A_ax_pure[0, :, :, 0], h, axis=1)
        an_res = (G_COUP / (8.0 * math.pi * math.pi)) * int2(
            np.trace(xi_xy @ (curl_top - curl_bot), axis1=-2, axis2=-1), h
        )
        err_res = abs(fd_res - an_res)

        dt = time.time() - t0
        rec = dict(
            N=N, h=float(h), time_s=round(dt, 2),
            w1=w1, w2=w2, ncs_0U1=AU1, ncs_0U2=AU2,
            ncs_A=ncs_A, dncs_AU1_minus_A=dncs_U1,
            max_A3_ax=max_A3_ax, W_dev_from_I=W_dev, A_perp_top_max=A_perp_top_max,
            ncs_ax=ncs_ax, ncs_ax_cubic=ncs_ax_c, ncs_ax_2d_diff=abs(ncs_ax - ncs_ax_2d),
            w_Vinv=w_Vinv, bdry_term=b_term,
            lhs_identity=lhs_id, rhs_identity=rhs_id, err_identity=err_id,
            max_ax_inv_err=max_ax_inv_err, W_inv_err=W_inv_err,
            fd_bulk=fd_bulk, an_bulk=an_bulk, err_fd_bulk=err_fd_bulk,
            fd_bdry=fd_bdry, an_bdry_bulk=an_bdry_bulk, surf_plus=surf_plus, err_fd_bdry=err_fd_bdry,
            dGamma_W=float(np.real(dGam)), err_gamma_cancel=float(err_gam_cancel),
            fd_res=fd_res, an_res=an_res, err_res=err_res,
        )
        rows.append(rec)
        print(
            f"N={N:2d} h={h:.4f} ({dt:4.1f}s) | w1={w1:+.6f} w2={w2:+.6f} dNCS={dncs_U1:+.6f} | "
            f"|A3ax|={max_A3_ax:.1e} |W-I|={W_dev:.3f} | "
            f"NCS_A={ncs_A:+.6f} NCS_ax={ncs_ax:+.6f} wV-1={w_Vinv:+.6f} b={b_term:+.1e} err_id={err_id:.2e} | "
            f"err_bulk={err_fd_bulk:.2e} err_bdry={err_fd_bdry:.2e} err_Gam={err_gam_cancel:.2e} err_res={err_res:.2e}"
        )
    return rows


def main():
    out = {}
    out["SU2"] = run_group("SU(2)", T_SU2, grid_sizes=(21, 29, 37, 45), L_box=3.0)
    out["SU3"] = run_group("SU(3)", T_SU3, grid_sizes=(21, 29, 37), L_box=3.0)
    # Also do one extra box-size check for SU(2) at L_box=4.0, N=45 (r0=2.6 fixed)
    print("\n--- Box-size check SU(2): L_box=4.0 vs 3.0 ---")
    out["SU2_L4"] = run_group("SU(2)", T_SU2, grid_sizes=(45,), L_box=4.0)

    # Non-zero boundary-term check in N_CS[A^U] - N_CS[A] = w[U] + bdry_cs_term(A, U^{-1}) for SU(3)!
    print("\n=== Non-zero CS boundary-term check (SU(3), g=1.3, A_perp|_{x_3=+-L} != 0, U|_{x_3=+L} != I) ===")
    nz_rows = []
    for N in (21, 29, 37):
        Lb = 3.0
        xs = np.linspace(-Lb, Lb, N)
        h = xs[1] - xs[0]
        X, Y, Z = np.meshgrid(xs, xs, xs, indexing="ij")
        env_xy = bump_profile(np.sqrt(X * X + Y * Y), 2.5)
        A = np.zeros((3, N, N, N, 3, 3), dtype=np.complex128)
        A[0] = (0.5 * env_xy * (0.6 + 0.3 * Z))[..., None, None] * T_SU3[0]
        A[1] = (0.4 * env_xy * (0.4 - 0.25 * Z + 0.2 * X))[..., None, None] * T_SU3[3]
        A[2] = (0.7 * env_xy * np.exp(-Z * Z))[..., None, None] * T_SU3[6]
        env_z_top = np.sin(0.5 * math.pi * (Z + Lb) / (2.0 * Lb)) ** 2
        alpha = (0.8 * env_xy * env_z_top * (0.7 + 0.5 * X - 0.4 * Y))[..., None, None] * (T_SU3[0] + 0.6 * T_SU3[3] + 0.5 * T_SU3[7])
        U = batch_expm(1j * alpha)
        Uinv = np.conj(np.swapaxes(U, -1, -2))
        AU = gauge_transform(A, U, h)
        lhs = cs_number(AU, h)[0] - cs_number(A, h)[0]
        wU = winding_number(U, h)
        bU = bdry_cs_term(A, Uinv, h)  # note U^{-1} dU = V dV^{-1} with V = U^{-1}
        err = abs(lhs - (wU + bU))
        nz_rows.append(dict(N=N, h=float(h), lhs=lhs, wU=wU, bdry=bU, rhs=wU + bU, err=err))
        print(f"  N={N}: LHS={lhs:+.8f}  w[U]={wU:+.8f}  bdry={bU:+.8f}  RHS={wU+bU:+.8f}  err={err:.2e}")
    out["SU3_nonzero_bdry_term"] = nz_rows

    out_path = os.path.join(OUT_DIR, "data_3d_cs_identities.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
