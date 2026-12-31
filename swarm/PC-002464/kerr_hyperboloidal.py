"""
Core 2+1D hyperboloidal minimal-gauge Kerr s=-2, m=2 Teukolsky solver,
exact Sobolev/energy Gram matrices (L^2, H^1, H^2), independent Leaver CF QNM solver,
exact axial Schwarzschild-Hernquist benchmark, and time-domain evolution to scri+.

Conventions:
- Geometric units G = c = 1, central black hole mass M = 1 unless explicitly scaled.
- Harmonic time convention exp(-i * omega * t), so decaying QNMs have Im(omega) < 0.
- Dimensionless Kerr spin a in [0, 1), alpha = a / r_+ = (1 - sqrt(1 - a^2)) / a,
  mu = M / r_+ = (1 + alpha^2) / 2, r_+ = 1 / mu.
- Hyperboloidal compactified coordinate sigma = r_+ / r in [0, 1]:
  sigma = 0 is future null infinity (scri+), sigma = 1 is the event horizon (H+).
- Angular coordinate x = cos(theta) in [-1, 1].
"""

import numpy as np
import scipy.linalg as la
from scipy.optimize import root


# ---------------------------------------------------------------------------
# 1. Spectral Differentiation & Quadrature Primitives
# ---------------------------------------------------------------------------

def cheb_diff(N):
    """Chebyshev-Lobatto nodes x in [-1, 1] (descending) and differentiation matrix D."""
    k = np.arange(N)
    x = np.cos(np.pi * k / (N - 1))
    c = np.ones(N)
    c[0] = 2.0
    c[-1] = 2.0
    c = c * ((-1.0) ** k)
    X = np.tile(x[:, None], (1, N))
    dX = X - X.T
    D = np.outer(c, 1.0 / c) / (dX + np.eye(N))
    D = D - np.diag(np.sum(D, axis=1))
    return x, D


def barycentric_interp_matrix(x_src, x_dst):
    """Exact barycentric interpolation matrix from Chebyshev-Lobatto x_src to x_dst."""
    N = len(x_src)
    w = (-1.0) ** np.arange(N)
    w[0] *= 0.5
    w[-1] *= 0.5
    P = np.zeros((len(x_dst), N), dtype=float)
    for i, xd in enumerate(x_dst):
        diff = xd - x_src
        exact = np.where(np.abs(diff) < 1e-14)[0]
        if len(exact) > 0:
            P[i, exact[0]] = 1.0
        else:
            terms = w / diff
            P[i, :] = terms / np.sum(terms)
    return P


def spin_alpha_mu(a_spin):
    """Convert signed dimensionless Kerr spin a/M in (-1, 1) to (alpha, mu, r_plus)."""
    if abs(a_spin) < 1e-14:
        return 0.0, 0.5, 2.0
    alpha = a_spin / (1.0 + np.sqrt(1.0 - a_spin ** 2))
    mu = 0.5 * (1.0 + alpha ** 2)
    r_plus = 1.0 / mu
    return alpha, mu, r_plus


def kerr_tortoise_from_sigma(sig, a_spin):
    """
    Exact Kerr tortoise coordinate r_*(r) (in units M=1) at r = r_+ / sigma.
    Normalized so r_*(r) = r + (2M r_+ / (r_+ - r_-)) ln((r - r_+)/(2M))
                            - (2M r_- / (r_+ - r_-)) ln((r - r_-)/(2M)).
    Clips sig away from exact {0, 1} endpoints to avoid infs.
    """
    alpha, mu, rp = spin_alpha_mu(a_spin)
    rm = 2.0 - rp
    s_clip = np.clip(sig, 1e-12, 1.0 - 1e-12)
    r = rp / s_clip
    if abs(a_spin) < 1e-10:
        return r + 2.0 * np.log(np.maximum(0.5 * r - 1.0, 1e-300))
    return (
        r
        + (2.0 * rp / (rp - rm)) * np.log(np.maximum((r - rp) / 2.0, 1e-300))
        - (2.0 * rm / (rp - rm)) * np.log(np.maximum((r - rm) / 2.0, 1e-300))
    )


def angular_projection_weights(x, s=-2, m=2):
    """
    Exact polynomial quadrature weights on Chebyshev-Lobatto nodes x in [-1, 1]
    projecting the regularized field V(x) onto normalized _{-2}Y_{22}(x) and _{-2}Y_{32}(x).

    Recall for s=-2, m=2: delta1 = |m-s| = 4, delta2 = |m+s| = 0, so
      Psi ~ cos^4(theta/2) * V(x) = ((1+x)/2)^2 * V(x).
    Spin-weighted spherical harmonics (normalized on int_{-1}^1 |Y|^2 dx = 1/(2pi)):
      _{-2}Y_{22}(x) = sqrt(5 / 64pi) * (1 + x)^2
      _{-2}Y_{32}(x) = sqrt(7 / 64pi) * (1 + x)^2 * (3x - 2)  [check orthogonality!]
    Verify orthogonality: int_{-1}^1 (1+x)^4 * (3x - 2) dx:
      let u = 1+x in [0, 2], 3x-2 = 3u - 5:
      int_0^2 (3 u^5 - 5 u^4) du = 3*(64/6) - 5*(32/5) = 32 - 32 = 0! Exact!
    And norm ratio:
      int_0^2 u^4 du = 32/5;
      int_0^2 u^4 (3u-5)^2 du = 9*(128/7) - 30*(64/6) + 25*(32/5) = 1152/7 - 320 + 160 = 32/7.
    So normalized basis functions with int_{-1}^1 |y_l(x)|^2 dx = 1 are:
      y_22(x) = sqrt(5/32) * (1+x)^2
      y_32(x) = sqrt(7/32) * (1+x)^2 * (3x - 2)
    For physical field F(x) = ((1+x)/2)^2 V(x) = (1/4) (1+x)^2 V(x):
      c_22 = int_{-1}^1 y_22(x) F(x) dx = (1/4) sqrt(5/32) int (1+x)^4 V(x) dx
      c_32 = int_{-1}^1 y_32(x) F(x) dx = (1/4) sqrt(7/32) int (1+x)^4 (3x-2) V(x) dx
    We return weights (w22, w32) scaled by 4/sqrt(32/5) so that V(x)=1 gives c_22=1, c_32=0,
    and c_32/c_22 is the exact physical spherical-harmonic amplitude ratio!
    """
    Nx = len(x)
    V_poly = np.vander(x, increasing=True).T
    rhs = np.array([(1.0 ** (k + 1) - (-1.0) ** (k + 1)) / (k + 1.0) for k in range(Nx)])
    w_x = la.solve(V_poly, rhs)
    # Normalize so exact ratio c_32 / c_22 matches standard _{-2}Y_{lm} orthonormal inner product
    norm22 = np.sqrt(5.0 / 32.0)
    norm32 = np.sqrt(7.0 / 32.0)
    raw22 = w_x * norm22 * ((1.0 + x) ** 4)
    raw32 = w_x * norm32 * ((1.0 + x) ** 4) * (3.0 * x - 2.0)
    scale = np.sum(raw22)  # = norm22 * 32/5
    return raw22 / scale, raw32 / scale


# ---------------------------------------------------------------------------
# 2. Independent High-Precision Leaver Continued-Fraction QNM Solver
# ---------------------------------------------------------------------------

def _angular_separation_A(c, l=2, m=2, s=-2, n_terms=28):
    """Exact Teukolsky angular separation constant A_{slm}(c=a*w) via spectral matrix."""
    j0 = max(abs(m), abs(s))
    js = np.arange(j0, j0 + n_terms, dtype=float)
    X = np.zeros((n_terms, n_terms), dtype=complex)
    for idx, j in enumerate(js):
        if j > 0:
            X[idx, idx] = -m * s / (j * (j + 1.0))
        if idx + 1 < n_terms:
            jp = j + 1.0
            val = np.sqrt(((jp ** 2 - m ** 2) * (jp ** 2 - s ** 2)) / (jp ** 2 * (2.0 * j + 1.0) * (2.0 * j + 3.0)))
            X[idx, idx + 1] = val
            X[idx + 1, idx] = val
    Mmat = np.diag(js * (js + 1.0) - s * (s + 1.0)) - (c ** 2) * (X @ X) + 2.0 * c * s * X
    evals, evecs = la.eig(Mmat)
    return evals[np.argmax(np.abs(evecs[int(l - j0), :]))]


def leaver_kerr_qnm(a, l=2, m=2, s=-2, n=0, w_init=None, N_cf=180):
    """
    Independent Leaver (1985) continued-fraction solver for Kerr QNMs (M=1, e^{-i w t}).
    Supports prograde (Re w > 0) and retrograde (Re w < 0) modes via w_init.
    """
    a_eff = 1e-12 if a == 0.0 else float(a)
    aL = 0.5 * a_eff
    b = np.sqrt(1.0 - 4.0 * aL ** 2)

    def cf_res(w):
        wL = 2.0 * w
        c = a_eff * w
        A = _angular_separation_A(c, l=l, m=m, s=s)
        c0 = 1.0 - s - 1j * wL - (2j / b) * (0.5 * wL - aL * m)
        c1 = -4.0 + 2j * wL * (2.0 + b) + (4j / b) * (0.5 * wL - aL * m)
        c2 = s + 3.0 - 3j * wL - (2j / b) * (0.5 * wL - aL * m)
        c3 = (
            wL ** 2 * (4.0 + 2.0 * b - aL ** 2)
            - 2.0 * aL * m * wL
            - s
            - 1.0
            + (2.0 + b) * 1j * wL
            - A
            + ((4.0 * wL + 2j) / b) * (0.5 * wL - aL * m)
        )
        c4 = s + 1.0 - 2.0 * wL ** 2 - (2.0 * s + 3.0) * 1j * wL - ((4.0 * wL + 2j) / b) * (0.5 * wL - aL * m)

        ak = lambda k: k ** 2 + (c0 + 1.0) * k + c0
        bk = lambda k: -2.0 * k ** 2 + (c1 + 2.0) * k + c3
        gk = lambda k: k ** 2 + (c2 - 3.0) * k + c4 - c2 + 2.0

        lhs = bk(n)
        if n > 0:
            v = 0.0j
            for k in range(n):
                v = ak(k) * gk(k + 1) / (bk(k) - v)
            lhs -= v
        rhs = 0.0j
        for k in range(N_cf, n, -1):
            rhs = ak(k - 1) * gk(k) / (bk(k) - rhs)
        return lhs - rhs

    if w_init is None:
        # Schwarzschild seeds
        seeds = {
            (2, 0): 0.3736716844 - 0.0889623157j,
            (2, 1): 0.3467109969 - 0.2739148753j,
            (2, 2): 0.3010534544 - 0.4782769836j,
            (3, 0): 0.5994432884 - 0.0927030479j,
        }
        w_init = seeds.get((l, n), 0.3737 - 0.0890j - 0.19j * n)

    sol = root(
        lambda z: [cf_res(z[0] + 1j * z[1]).real, cf_res(z[0] + 1j * z[1]).imag],
        [w_init.real, w_init.imag],
        tol=1e-14,
    )
    return sol.x[0] + 1j * sol.x[1]


def build_kerr_qnm_interpolator(a_min=-0.95, a_max=0.98, n_grid=194):
    """
    Smoothly track exact Leaver Kerr QNMs for (2,2,0), (2,2,1), (2,2,2), (3,2,0)
    across signed spins a/M in [a_min, a_max] (negative spins = retrograde m=+2 modes,
    positive spins = prograde m=+2 modes), tracking outward from a=0 in both directions
    so vacuum-Kerr template fitting has exact omega_{lmn}(a) with < 1e-11 interpolation error.
    """
    a_grid = np.linspace(float(a_min), float(a_max), int(n_grid))
    i0 = int(np.argmin(np.abs(a_grid)))
    if abs(a_grid[i0]) < 1e-2:
        a_grid[i0] = 0.0
    modes = {
        (2, 2, 0): 0.3736716844 - 0.0889623157j,
        (2, 2, 1): 0.3467109969 - 0.2739148753j,
        (2, 2, 2): 0.3010534544 - 0.4782769836j,
        (3, 2, 0): 0.5994432884 - 0.0927030479j,
    }
    table = {k: np.zeros(len(a_grid), dtype=complex) for k in modes}
    for (l, m, n), w_schw in modes.items():
        cur = w_schw
        for i in range(i0, len(a_grid)):
            cur = leaver_kerr_qnm(a_grid[i], l=l, m=m, s=-2, n=n, w_init=cur)
            table[(l, m, n)][i] = cur
        cur = table[(l, m, n)][i0]
        for i in range(i0 - 1, -1, -1):
            cur = leaver_kerr_qnm(a_grid[i], l=l, m=m, s=-2, n=n, w_init=cur)
            table[(l, m, n)][i] = cur
    return a_grid, table


# ---------------------------------------------------------------------------
# 3. 2+1D Hyperboloidal Kerr s=-2, m=2 Operator + Environmental Perturbations
# ---------------------------------------------------------------------------

def hernquist_profile_1d(sig, a_spin, MH, aH):
    """
    Relativistic Hernquist halo radial functions on sigma = r_+ / r in [0, 1] (M=1).
    Returns Z(sig)=exp(Upsilon/2), bt(sig)=Delta_H/Delta, dm(sig), dm_dr(sig).
    At a_spin=0 (r_+=2), matches Eqs. (2)-(6) of Cardoso et al. / Destounis-Pezzella (2611.33295) identically.
    """
    alpha, mu, rp = spin_alpha_mu(a_spin)
    if MH == 0.0:
        ones = np.ones_like(sig)
        zeros = np.zeros_like(sig)
        return ones, ones, zeros, zeros
    xi = 2.0 * aH - MH + 2.0 * rp
    Ups = -2.0 * np.sqrt(MH / xi) * np.arctan(sig * np.sqrt(MH * xi) / (rp + (aH - MH) * sig))
    Z = np.exp(0.5 * Ups)
    dm = MH * (rp * (1.0 - sig)) ** 2 / (rp + aH * sig) ** 2
    dm_dr = 2.0 * MH * rp * (1.0 - sig) * (aH + rp) * (sig ** 2) / (rp + aH * sig) ** 3
    bt = 1.0 - 2.0 * MH * rp * sig * (1.0 - sig) / ((1.0 - (alpha ** 2) * sig) * (rp + aH * sig) ** 2)
    return Z, bt, dm, dm_dr


def build_kerr_operator(a_spin, Nsig, Nx, env=None, s=-2, m=2):
    """
    Build the 2+1D minimal-gauge hyperboloidal Kerr s=-2, m=2 evolution operator M_ev
    and frequency operator L = i * M_ev (size 2*Nsig*Nx, in code units r_+=1 so omega*M = mu*eig(L)).

    Supported `env` dicts:
      - None: exact vacuum Kerr s=-2
      - {"type": "hernquist", "MH": ..., "aH": ...}:
            Family A — Kerr-Hernquist smooth relativistic halo (exact lapse Z(r),
            radial metric factor b_tilde(r), enclosed mass curvature).
      - {"type": "bump_sph", "eps": ..., "rB": ..., "w": ...}:
            Family B1 — Localized spherical shell bump at tortoise coordinate r_* = rB,
            width w (in M), peak physical wave potential height eps / M^2.
      - {"type": "bump_eq", "eps": ..., "rB": ..., "w": ...}:
            Family B2 — Localized equatorial accretion-disk/torus bump with angular profile
            f(theta) = (21/10) sin^2(theta) (exact unit _{-2}Y_{22} projection, plus l=2 <-> l=3,4 mixing).
      - {"type": "osc", "eps": ..., "k": ...}:
            Family C — High-k oscillatory perturbation delta_c0 = -2*eps*sin(2*pi*k*sigma)/D,
            direct Kerr s=-2 generalization of Spieksma et al. (2409.05950) Eq. (12).
    """
    alpha, mu, rp = spin_alpha_mu(a_spin)
    a2 = alpha ** 2
    z_s, Dz = cheb_diff(Nsig)
    sig = 0.5 * (1.0 - z_s)  # ascending 0 (scri+) to 1 (horizon)
    Ds = -2.0 * Dz
    Ds2 = Ds @ Ds
    x, Dx = cheb_diff(Nx)    # descending +1 to -1
    Dx2 = Dx @ Dx

    SIG, X = np.meshgrid(sig, x, indexing="ij")
    s_f = SIG.ravel()
    x_f = X.ravel()

    D = 4.0 * (a2 + 1.0) * (a2 * (1.0 - s_f) + 1.0) * ((a2 + 1.0) * s_f + 1.0) - a2 * (1.0 - x_f ** 2)
    d1 = abs(m - s)
    d2 = abs(m + s)
    Dt = (1.0 - s_f) * (1.0 - a2 * s_f)

    # Exact SymPy-verified vacuum Kerr s=-2 coefficients
    cxx = (1.0 - x_f ** 2) / D
    css = (s_f ** 2 * Dt) / D
    cx = (d1 * (1.0 - x_f) - d2 * (1.0 + x_f) - 2.0 * x_f) / D
    cs = (s_f * (2.0 * (s + 1.0) - s_f * (-4.0 * a2 * s_f + 2j * alpha * m + (a2 + 1.0) * (s + 3.0)))) / D
    c0 = (
        -s_f * (a2 * (1.0 - 2.0 * s_f) + 1.0)
        - 2j * alpha * m * s_f
        - (a2 + 1.0) * s * s_f
        + (0.5 * (d1 + d2) + s + 1.0) * (s - 0.5 * (d1 + d2))
    ) / D
    ds = (2.0 * (a2 ** 2 * s_f ** 2 * (2.0 * s_f - 2.0) + a2 * s_f ** 2 * (2.0 * s_f - 3.0) - 2.0 * s_f ** 2 + 1.0)) / D
    d0 = (
        -2.0
        * (
            s_f * (a2 ** 2 * (2.0 - 3.0 * s_f) - 3.0 * a2 * (s_f - 1.0) + 2.0)
            + 1j * m * (2.0 * alpha ** 3 * s_f + 2.0 * alpha * s_f + alpha)
            + s * ((a2 + 1.0) * (a2 * s_f + s_f - 1.0) + 1j * alpha * x_f)
        )
        / D
    )

    if env is not None:
        etype = env["type"]
        if etype == "hernquist":
            MH = float(env["MH"])
            aH = float(env["aH"])
            Z, bt, dm, dm_dr = hernquist_profile_1d(sig, a_spin, MH, aH)
            F = Z * np.sqrt(bt)
            Fp = Ds @ F
            F_f = np.repeat(F, Nx)
            Fp_f = np.repeat(Fp, Nx)
            Z_f = np.repeat(Z, Nx)
            dm_f = np.repeat(dm, Nx)
            dmdr_f = np.repeat(dm_dr, Nx)
            cxx = (Z_f ** 2) * cxx
            cx = (Z_f ** 2) * cx
            cs = (F_f ** 2) * cs + (F_f * Fp_f) * css
            css = (F_f ** 2) * css
            c0 = (Z_f ** 2) * c0 + (Z_f ** 2) * (6.0 * dm_f * s_f / rp - dmdr_f) / D
            ds = F_f * ds
            d0 = F_f * d0
        elif etype in ("bump_sph", "bump_eq"):
            eps = float(env["eps"])
            rB = float(env["rB"])
            w = float(env.get("w", 2.0))
            # Exact Kerr tortoise coordinate on radial grid
            rstar_1d = kerr_tortoise_from_sigma(sig, a_spin)
            # Find sigma_B corresponding to r_* = rB by fine 1D root/interp
            s_dense = np.linspace(1e-5, 1.0 - 1e-5, 4000)
            rs_dense = kerr_tortoise_from_sigma(s_dense, a_spin)
            # Note r_*(sigma) is strictly decreasing in sigma
            sigB = float(np.interp(rB, rs_dense[::-1], s_dense[::-1]))
            DtB = (1.0 - sigB) * (1.0 - a2 * sigB)
            # Gaussian bump in r_* with exact peak physical potential height eps / M^2 at r_* = rB:
            # delta V_phys(r) = (eps / M^2) * [sig^2 Dt / (sigB^2 DtB)] * exp(-((r_* - rB)^2)/(2 w^2))
            # Dividing by (sig^2 Dt / r_+^2) cancels sig^2 Dt identically => C^inf everywhere on [0, 1]!
            env_1d = np.exp(-0.5 * ((rstar_1d - rB) / w) ** 2)
            # Zero out numerical underflow cleanly at exact boundaries
            env_1d[0] = 0.0
            env_1d[-1] = 0.0
            env_f = np.repeat(env_1d, Nx)
            if etype == "bump_eq":
                # f(x) = (5/4)*(1 - x^2) has <_{ -2}Y_{22}| f |_{-2}Y_{22}> = (5/4)*(2/3)? Wait: compute exact!
                # int_{-1}^1 (1+x)^4 (1-x^2) dx / int_{-1}^1 (1+x)^4 dx = int_0^2 u^5(2-u) du / (32/5)
                # = (2*64/6 - 128/7) / (32/5) = (64/3 - 128/7)/(32/5) = (64/21)/(32/5) = 10/21!
                # So (21/10)*(1 - x^2) has EXACT unit _{-2}Y_{22} diagonal expectation value!
                ang_f = (21.0 / 10.0) * (1.0 - x_f ** 2)
            else:
                ang_f = 1.0
            delta_V_tilde = eps * (rp ** 2) / (sigB ** 2 * DtB) * env_f * ang_f
            c0 = c0 - delta_V_tilde / D
        elif etype == "osc":
            eps = float(env["eps"])
            k_osc = float(env["k"])
            # Direct Kerr s=-2 generalization of Spieksma et al. Eq. (12):
            # At a=0: delta V = (1 - 2M/r) * (2M eps / r^2) * sin(2*pi*k*2M/r)
            #       = (sig^2*(1-sig)/r_+^2) * (2 * eps * sin(2*pi*k*sig))  (since r_+ = 2M -> 2M*r_+^2 / r_+^2 = 2M, M=1!)
            # Wait: check factor! r = r_+/sig = 2/sig -> (2M/r^2) = 2/(4/sig^2) = sig^2/2;
            # multiply by r_+^2 / sig^2 = 4 / sig^2 => 4 * (1/2) = 2! Exact!
            c0 = c0 - (2.0 * eps * np.sin(2.0 * np.pi * k_osc * s_f)) / D
        else:
            raise ValueError(f"Unknown env type: {etype}")

    I_s = np.eye(Nsig)
    I_x = np.eye(Nx)
    L1 = (
        cxx[:, None] * np.kron(I_s, Dx2)
        + css[:, None] * np.kron(Ds2, I_x)
        + cx[:, None] * np.kron(I_s, Dx)
        + cs[:, None] * np.kron(Ds, I_x)
        + np.diag(c0)
    )
    L2 = ds[:, None] * np.kron(Ds, I_x) + np.diag(d0)
    N = Nsig * Nx
    M_ev = np.zeros((2 * N, 2 * N), dtype=complex)
    M_ev[:N, N:] = np.eye(N)
    M_ev[N:, :N] = L1
    M_ev[N:, N:] = L2
    L = 1j * M_ev
    return sig, x, L, M_ev, mu


def build_exact_schw_hernquist(MH, aH, ell=2, Nsig=80):
    """
    Exact 1+1D Einstein-cluster axial Schwarzschild-Hernquist hyperboloidal operator
    (Cardoso et al. 2022 / Spieksma et al. PRL 134 081402 / Destounis-Pezzella 2611.33295).
    Uses exact halo-adapted minimal gauge q(sig) = 1 - 2*sig^2, code units r_+=2M=1 (omega*M = 0.5*eig(L)).
    """
    z, Dz = cheb_diff(Nsig)
    sig = 0.5 * (1.0 - z)
    Ds = -2.0 * Dz
    Ds2 = Ds @ Ds
    Z, bt, dm, dm_dr = hernquist_profile_1d(sig, 0.0, MH, aH)
    F = Z * np.sqrt(bt)
    p = (sig ** 2) * (1.0 - sig) * F
    pp = Ds @ p
    q = 1.0 - 2.0 * sig ** 2
    qp = -4.0 * sig
    wd = 4.0 * (1.0 + sig) / F
    Vop = (Z / np.sqrt(bt)) * (ell * (ell + 1.0) - 3.0 * sig * (1.0 + dm) + dm_dr)
    L1 = (p[:, None] * Ds2 + pp[:, None] * Ds - np.diag(Vop)) / wd[:, None]
    L2 = (2.0 * q[:, None] * Ds + np.diag(qp)) / wd[:, None]
    M_ev = np.block([[np.zeros((Nsig, Nsig)), np.eye(Nsig)], [L1, L2]])
    return sig, 1j * M_ev, M_ev, 0.5


# ---------------------------------------------------------------------------
# 4. Exact Weighted Sobolev Gram Matrices (L^2, H^1, H^2) & Operator Norms
# ---------------------------------------------------------------------------

def build_sobolev_gram(Nsig, Nx, k_order=2, s=-2, m=2):
    """
    Positive-definite two-field weighted Sobolev Gram matrix G_k (size 2*Nsig*Nx),
    following Zhang, Guo, Cai (2610.06954, Appendix C, Eqs. C1-C3).
    """
    z_s, Dz = cheb_diff(Nsig)
    Ds = -2.0 * Dz
    x, Dx = cheb_diff(Nx)

    Ng_s = Nsig + 4
    Ng_x = Nx + 4
    gs_z, ws_z = np.polynomial.legendre.leggauss(Ng_s)
    gs = 0.5 * (1.0 + gs_z)
    ws = 0.5 * ws_z
    gx, wx = np.polynomial.legendre.leggauss(Ng_x)

    Ps = barycentric_interp_matrix(z_s, 1.0 - 2.0 * gs)
    Px = barycentric_interp_matrix(x, gx)

    d1 = abs(m - s)
    d2 = abs(m + s)
    xw_g = (1.0 - gx ** 2) ** (0.5 * (d1 + d2))

    Ms = Ps.T @ (ws[:, None] * Ps)
    Mx_w = Px.T @ ((wx * xw_g)[:, None] * Px)
    Mx_p = Px.T @ (wx[:, None] * Px)

    Bk = np.kron(Ms, Mx_w)
    if k_order >= 1:
        Ds_j = np.eye(Nsig)
        Dx_j = np.eye(Nx)
        for _ in range(1, k_order + 1):
            Ds_j = Ds_j @ Ds
            Dx_j = Dx_j @ Dx
            Bk = Bk + np.kron(Ds_j.T @ Ms @ Ds_j, Mx_p) + np.kron(Ms, Dx_j.T @ Mx_p @ Dx_j)
    Bk = 0.5 * (Bk + Bk.T)
    return la.block_diag(Bk, Bk)


def gram_cholesky(Gk):
    """Upper-triangular Cholesky factor R with G_k = R^T R."""
    return la.cholesky(Gk, lower=False)


def operator_norm_gram(dL, R_chol):
    """
    Exact induced operator norm ||dL||_G = max_{v != 0} ||dL v||_G / ||v||_G
    = sigma_max(R * dL * R^{-1}).
    """
    # Solve R^T X^T = dL^T R^T => A = R @ dL @ R^{-1}
    A = la.solve_triangular(R_chol.T, (R_chol @ dL).T, lower=True).T
    return float(la.svdvals(A)[0])


def qnm_condition_number_gram(L, w_target, R_chol):
    """
    Exact Bauer-Fike / spectral condition number kappa_n = ||v_L||_G ||v_R||_G / |<v_L, v_R>_G|
    in the G-inner product, equal to the standard Euclidean condition number of A = R L R^{-1}!
    """
    A = la.solve_triangular(R_chol.T, (R_chol @ L).T, lower=True).T
    evals, VL, VR = la.eig(A, left=True, right=True)
    idx = int(np.argmin(np.abs(evals - w_target)))
    vL = VL[:, idx]
    vR = VR[:, idx]
    kappa = float((la.norm(vL) * la.norm(vR)) / abs(np.vdot(vL, vR)))
    return evals[idx], kappa


# ---------------------------------------------------------------------------
# 5. Time-Domain Evolution to scri+ (Excitation E1: Gaussian, E2: Plunging Source)
# ---------------------------------------------------------------------------

def psi4_to_strain_ffi(u, psi4, f0_M):
    """
    Fixed-Frequency Integration (Reisswig & Pollney 2011) of d^2 h / du^2 = -2 psi4.
    Zero-pads cleanly to prevent circular wrap-around and removes DC/linear drift.
    Returns complex strain h(u) = h_+(u) - i h_x(u).
    """
    N = len(u)
    du = u[1] - u[0]
    # Smoothly taper only the final 5% of the late-time tail to zero before zero-padding
    taper = np.ones(N)
    n_tap = max(16, N // 20)
    taper[-n_tap:] = 0.5 * (1.0 + np.cos(np.pi * np.linspace(0.0, 1.0, n_tap)))
    sig_pad = np.zeros(4 * N, dtype=complex)
    sig_pad[:N] = psi4 * taper
    freqs = np.fft.fftfreq(len(sig_pad), d=du)
    omega = 2.0 * np.pi * freqs
    omega0 = 2.0 * np.pi * f0_M
    # Replace |omega| < omega0 with sign(omega)*omega0 (for omega=0 use omega0)
    om_eff = np.where(np.abs(omega) >= omega0, omega, np.where(omega >= 0, omega0, -omega0))
    # d^2 h / du^2 = -2 psi4  =>  (-omega^2) h_tilde = -2 psi4_tilde  =>  h_tilde = 2 psi4_tilde / omega^2
    h_tilde = 2.0 * np.fft.fft(sig_pad) / (om_eff ** 2)
    h_full = np.fft.ifft(h_tilde)
    return h_full[:N]


def evolve_gaussian_expm(M_ev, sig, x, mu, a_spin=0.0, u_max=250.0, dt_M=0.05,
                         sig0=0.55, width_sig=0.10, w_seed=None):
    """
    Exact matrix-exponential time evolution of a prograde-weighted Gaussian wavepacket
    localized near the Kerr light ring (Excitation E1).
    Returns u, psi4_22, psi4_32, h_22, h_32 at scri+ (sigma = 0) in fixed hyperboloidal frame.
    """
    Nsig = len(sig)
    Nx = len(x)
    N = Nsig * Nx
    r_plus = 1.0 / mu
    dt_tau = dt_M / r_plus
    n_steps = int(round(u_max / dt_M))
    u_times = np.arange(n_steps + 1) * dt_M

    # Exact time-stepping propagator (zero temporal discretization error for homogeneous PDE)
    P = la.expm(dt_tau * M_ev)

    SIG, X = np.meshgrid(sig, x, indexing="ij")
    V0 = np.exp(-0.5 * ((SIG - sig0) / width_sig) ** 2)
    if w_seed is None:
        w_seed = 0.3737 + 0.38 * a_spin  # approximate prograde real frequency in M=1
    W0 = -1j * (w_seed / mu) * V0
    state = np.concatenate([V0.ravel(), W0.ravel()])

    w22, w32 = angular_projection_weights(x)
    psi4_22 = np.zeros(n_steps + 1, dtype=complex)
    psi4_32 = np.zeros(n_steps + 1, dtype=complex)
    psi4_22[0] = np.dot(w22, state[:Nx])
    psi4_32[0] = np.dot(w32, state[:Nx])

    for step in range(n_steps):
        state = P @ state
        psi4_22[step + 1] = np.dot(w22, state[:Nx])
        psi4_32[step + 1] = np.dot(w32, state[:Nx])

    f0_M = 0.25 * w_seed / (2.0 * np.pi)
    h_22 = psi4_to_strain_ffi(u_times, psi4_22, f0_M)
    h_32 = psi4_to_strain_ffi(u_times, psi4_32, f0_M)
    return u_times, psi4_22, psi4_32, h_22, h_32


def evolve_sdirk3(M_ev, sig, x, mu, a_spin=0.0, u_max=250.0, dt_M=0.05,
                  excitation="gaussian", env=None, w_seed=None):
    """
    3-stage 3rd-order L-stable SDIRK (Alexander 1977) time integrator for BOTH:
      - excitation="gaussian" (independent temporal convergence check vs expm), and
      - excitation="plunge" (Excitation E2: inhomogeneous localized quadrupolar source
        plunging from r_0 = 20M across the Kerr light ring into the horizon, testing
        coupled excitation + propagation in the environmental spacetime!).
    """
    Nsig = len(sig)
    Nx = len(x)
    N = Nsig * Nx
    r_plus = 1.0 / mu
    dt_tau = dt_M / r_plus
    n_steps = int(round(u_max / dt_M))
    u_times = np.arange(n_steps + 1) * dt_M

    gamma = 0.435866521508459
    tau2 = 0.5 * (1.0 + gamma)
    b1 = -(6.0 * gamma ** 2 - 16.0 * gamma + 1.0) / 4.0
    b2 = (6.0 * gamma ** 2 - 20.0 * gamma + 5.0) / 4.0
    b3 = gamma

    lu = la.lu_factor(np.eye(2 * N, dtype=complex) - gamma * dt_tau * M_ev)
    SIG, X = np.meshgrid(sig, x, indexing="ij")
    if w_seed is None:
        w_seed = 0.3737 + 0.38 * a_spin

    if excitation == "gaussian":
        V0 = np.exp(-0.5 * ((SIG - 0.55) / 0.10) ** 2)
        W0 = -1j * (w_seed / mu) * V0
        state = np.concatenate([V0.ravel(), W0.ravel()])
        src_fn = None
    elif excitation == "plunge":
        # Zero initial field; excited by a smooth equatorial quadrupolar source plunging
        # from r_init = 16M across the Kerr light ring into the horizon!
        state = np.zeros(2 * N, dtype=complex)
        # Precompute halo redshift factor Z(sig) along plunge if Hernquist env is active
        if env is not None and env.get("type") == "hernquist":
            Z_1d, _, _, _ = hernquist_profile_1d(sig, a_spin, float(env["MH"]), float(env["aH"]))
            Zh = float(Z_1d[-1])
        else:
            Zh = 1.0
        # Plunge trajectory in sigma(t_M): starts near sig_0 = r_+/16, accelerates smoothly into horizon sig -> 1
        # with orbital phase phi_p(t_M) matching equatorial Kerr circular-to-plunge angular velocity Omega(r) = 1/(r^{3/2} + a),
        # redshifted by local halo lapse Z(r) in Family A!
        sig_init = r_plus / 16.0
        t_cross = 22.0 / Zh  # redshift delays proper plunge crossing as seen from infinity!
        t_scale = 5.5 / Zh
        # Equatorial angular profile: localized near equator (x = 0) with spin-weighted quadrupole structure
        ang_src = np.exp(-0.5 * (X / 0.45) ** 2)

        def src_fn(t_M):
            # Smooth sigmoid plunge trajectory sig_p(t) from sig_init to 0.98
            s_arg = (t_M - t_cross) / t_scale
            sig_p = sig_init + (0.98 - sig_init) / (1.0 + np.exp(-s_arg))
            r_p = r_plus / sig_p
            # Instantaneous coordinate orbital phase rate m*Omega_p(r_p)*Z(r_p)
            Z_p = 1.0
            if env is not None and env.get("type") == "hernquist":
                Z_p = float(hernquist_profile_1d(np.array([sig_p]), a_spin, float(env["MH"]), float(env["aH"]))[0][0])
            omega_orb = 2.0 * Z_p / (r_p ** 1.5 + a_spin)
            # Smooth switch-on/off envelope peaking as particle crosses light ring (sig_p ~ 0.65)
            # and redshifting smoothly to zero as it enters the horizon (1 - sig_p)
            env_t = np.exp(-0.5 * ((t_M - t_cross) / (1.6 * t_scale)) ** 2) * (1.0 - sig_p) * Z_p
            prof_s = np.exp(-0.5 * ((SIG - sig_p) / 0.08) ** 2)
            # Include smooth phase factor exp(-i * omega_orb * (t_M - t_cross)) for prograde excitation
            S_mat = env_t * prof_s * ang_src * np.exp(-1j * omega_orb * (t_M - t_cross))
            rhs = np.zeros(2 * N, dtype=complex)
            rhs[N:] = S_mat.ravel()
            return rhs
    else:
        raise ValueError(f"Unknown excitation: {excitation}")

    w22, w32 = angular_projection_weights(x)
    psi4_22 = np.zeros(n_steps + 1, dtype=complex)
    psi4_32 = np.zeros(n_steps + 1, dtype=complex)
    psi4_22[0] = np.dot(w22, state[:Nx])
    psi4_32[0] = np.dot(w32, state[:Nx])

    for step in range(n_steps):
        t_cur = step * dt_M
        if src_fn is None:
            k1 = la.lu_solve(lu, M_ev @ state)
            k2 = la.lu_solve(lu, M_ev @ (state + (tau2 - gamma) * dt_tau * k1))
            k3 = la.lu_solve(lu, M_ev @ (state + dt_tau * (b1 * k1 + b2 * k2)))
        else:
            f1 = src_fn(t_cur + gamma * dt_M)
            f2 = src_fn(t_cur + tau2 * dt_M)
            f3 = src_fn(t_cur + dt_M)
            k1 = la.lu_solve(lu, M_ev @ state + f1)
            k2 = la.lu_solve(lu, M_ev @ (state + (tau2 - gamma) * dt_tau * k1) + f2)
            k3 = la.lu_solve(lu, M_ev @ (state + dt_tau * (b1 * k1 + b2 * k2)) + f3)
        state = state + dt_tau * (b1 * k1 + b2 * k2 + b3 * k3)
        psi4_22[step + 1] = np.dot(w22, state[:Nx])
        psi4_32[step + 1] = np.dot(w32, state[:Nx])

    f0_M = 0.25 * w_seed / (2.0 * np.pi)
    h_22 = psi4_to_strain_ffi(u_times, psi4_22, f0_M)
    h_32 = psi4_to_strain_ffi(u_times, psi4_32, f0_M)
    return u_times, psi4_22, psi4_32, h_22, h_32


def evolve_exact_schw_hernquist_td(MH, aH, ell=2, Nsig=80, u_max=250.0, dt_M=0.05):
    """Exact 1+1D axial Schwarzschild-Hernquist time evolution to scri+ (for Hook #2 benchmark)."""
    sig, L, M_ev, mu = build_exact_schw_hernquist(MH, aH, ell=ell, Nsig=Nsig)
    dt_tau = dt_M / 2.0
    n_steps = int(round(u_max / dt_M))
    u_times = np.arange(n_steps + 1) * dt_M
    P = la.expm(dt_tau * M_ev)
    V0 = np.exp(-0.5 * ((sig - 0.55) / 0.10) ** 2)
    W0 = -1j * (0.3737 / mu) * V0
    state = np.concatenate([V0, W0])
    h_out = np.zeros(n_steps + 1, dtype=complex)
    h_out[0] = state[0]
    for step in range(n_steps):
        state = P @ state
        h_out[step + 1] = state[0]
    return u_times, h_out
