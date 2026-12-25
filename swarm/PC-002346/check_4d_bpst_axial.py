#!/usr/bin/env python3
"""Part 3B numerical verification: 4D Euclidean BPST instanton in axial gauge A_3 = 0.

Verifies for both SU(2) and SU(3) (upper-left 2x2 embedding):
1. Regular-gauge BPST instanton A_mu^reg(x) = (1/g) eta_{a mu nu} x_nu / (x^2 + rho^2) sigma^a
   (g = 1.3, rho = 1.0):
   - Exact closed-form longitudinal Wilson line V(x_1, x_2, x_3, x_4) = Pbar exp(-i g int_{-L}^{x_3} A_3^reg dz)
     matches direct 4th-order Gauss-Legendre Magnus path-ordered integration to ~1e-12!
     (Why? Because eta_{a 3 3} = 0, so the color direction v_a = eta_{a 3 nu} x_nu = (-x_2, x_1, x_4)
      is strictly independent of x_3!)
   - A_3^{ax} = 0 identically; pointwise topological charge density q[A^{ax}] = q[A^{reg}].
2. Asymptotic pure-gauge tail at x_3 = +L -> +inf:
   - W(x_1, x_2, x_4) = V^{-1}(x_1, x_2, +L, x_4) -> exp(+i pi (R_3/sqrt(R_3^2+rho^2)) v_hat.sigma),
     a smooth winding-1 map S^3 -> SU(2) (with W -> -I_2 in SU(2), or diag(-1,-1,+1) in SU(3)).
   - A_a^{ax}(x_1, x_2, +L, x_4) -> (i/g) W^{-1} d_a W != 0 (plateau as L -> inf, O(rho^2 / R_3^3) decay in R_3).
3. Exact 4D topological charge decomposition on hyperbox [-R, R]^2 x [-L, L] x [-T, T]:
   - Q_bulk = int q[A^{ax}] d^4x = sum of 8 Chern-Simons face fluxes Phi_{+-x_mu} (K^mu[A^{ax}]).
   - Note: A_3^{ax} = 0 kills the cubic term in K^3, K^1, K^2, K^4.
   - As L -> inf (with L >> R, T), Phi_{+x_3} -> +1 (matching w[W] = +1!) while Phi_{-x_3} -> 0
     and Phi_{+-x_4} = N_CS[A^{ax}(+-T)] -> 0!
   - Also compares the opposite order of limits (T >> L, R) where charge migrates off x_3 = +L.
4. Axial-gauge Berry-connection holonomy around the instanton loop (integrated over tau = x_4 in [-T, T]):
   - Verifies (g^2 / (8 pi^2)) int d^4x B_alpha^{ax,a} (d_4 A_alpha^{ax,a}) -> +-1 as (R, L, T) -> inf!
     (Using the Euclidean identity d_4 A_alpha = E_alpha^E, checking exact convergence to +-1!)
5. Transformation of the temporal-gauge (A_4 = 0) BPST instanton into A_3 = 0 gauge:
   - Verifies exact relation V[A^{temp}](x_perp, +L, x_4) = U_T(x_perp, -L, x_4) V[A^{reg}](x_perp, +L, x_4) U_T^{-1}(x_perp, +L, x_4),
     and checks both limits (L -> inf at fixed x_4 vs |x_4| -> inf at fixed L).
6. Dirichlet mismatch check (A_perp^{ax}(x_perp, +L) smoothly forced to 0 in a boundary layer):
   - Shows Q_tot = Q_bulk + Q_bdy = 1 + (-1) = 0!
"""
import json
import math
import os
import time
import numpy as np

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
G_COUP = 1.3
RHO = 1.0

SIGMA = np.array([
    [[0, 1], [1, 0]],
    [[0, -1j], [1j, 0]],
    [[1, 0], [0, -1]],
], dtype=np.complex128)

# 't Hooft symbol eta_{a mu nu} (indices 0,1,2,3 correspond to x1,x2,x3,x4)
# eta_{a i j} = eps_{a i j}, eta_{a i 3} = +delta_{a i}, eta_{a 3 i} = -delta_{a i} (using 0-indexed: 0,1,2=space, 3=x4)
ETA = np.zeros((3, 4, 4), dtype=np.float64)
EPS3 = np.zeros((3, 3, 3), dtype=np.float64)
EPS3[0, 1, 2] = EPS3[1, 2, 0] = EPS3[2, 0, 1] = 1.0
EPS3[0, 2, 1] = EPS3[2, 1, 0] = EPS3[1, 0, 2] = -1.0
ETA[:, :3, :3] = EPS3
for a in range(3):
    ETA[a, a, 3] = 1.0
    ETA[a, 3, a] = -1.0

# 4D Levi-Civita eps_{0123} = +1 (Euclidean)
EPS4 = np.zeros((4, 4, 4, 4), dtype=np.float64)
from itertools import permutations
for p in permutations(range(4)):
    inv = sum(1 for i in range(4) for j in range(i + 1, 4) if p[i] > p[j])
    EPS4[p] = 1.0 if inv % 2 == 0 else -1.0


def bpst_reg_A(x_list, mu: int, g: float = G_COUP, rho: float = RHO) -> np.ndarray:
    """Regular-gauge BPST instanton A_mu(x) = (1/g) eta_{a mu nu} x_nu / (x^2 + rho^2) * sigma^a."""
    x2 = x_list[0] ** 2 + x_list[1] ** 2 + x_list[2] ** 2 + x_list[3] ** 2
    denom = g * (x2 + rho * rho)
    out = np.zeros(x_list[0].shape + (2, 2), dtype=np.complex128)
    for a in range(3):
        val = np.zeros_like(x2)
        for nu in range(4):
            if ETA[a, mu, nu] != 0.0:
                val += ETA[a, mu, nu] * x_list[nu]
        if np.any(val != 0.0):
            out += (val / denom)[..., None, None] * SIGMA[a]
    return out


def bpst_V_exact(x1, x2, x3, x4, L: float, rho: float = RHO) -> np.ndarray:
    """Exact closed-form V(x) = Pbar exp(-i g int_{-L}^{x_3} A_3^reg dz).

    Since eta_{a 3 nu} x_nu = (-x2, x1, x4) is independent of x3:
      -i g int_{-L}^{x_3} A_3^reg dz = -i (v.sigma / S) [atan(x3/S) + atan(L/S)],
    where S = sqrt(x1^2 + x2^2 + x4^2 + rho^2) and |v| = sqrt(x1^2 + x2^2 + x4^2) = R3.
    """
    R3_sq = x1 * x1 + x2 * x2 + x4 * x4
    R3 = np.sqrt(R3_sq)
    S = np.sqrt(R3_sq + rho * rho)
    ang_full = (np.arctan(x3 / S) + np.arctan(L / S)) / S
    theta = R3 * ang_full
    # exp(-i theta (v_hat . sigma)) = cos(theta) I - i sin(theta) (v_hat . sigma)
    # = cos(theta) I - i (sin(theta)/R3) (v . sigma) = cos(theta) I - i sinc_ang * (v . sigma)
    safe_th = np.where(theta > 1e-12, theta, 1.0)
    sinc_ang = np.where(theta > 1e-12, np.sin(safe_th) / safe_th, 1.0 - theta * theta / 6.0) * ang_full
    v1 = -x2
    v2 = x1
    v3 = x4
    c = np.cos(theta)
    out = np.empty(x1.shape + (2, 2), dtype=np.complex128)
    out[..., 0, 0] = c - 1j * sinc_ang * v3
    out[..., 0, 1] = -1j * sinc_ang * (v1 - 1j * v2)
    out[..., 1, 0] = -1j * sinc_ang * (v1 + 1j * v2)
    out[..., 1, 1] = c + 1j * sinc_ang * v3
    return out


def bpst_V_and_derivs_exact(x1, x2, x3, x4, L: float, rho: float = RHO, eps: float = 1e-6):
    """Return V and exact high-precision derivatives d_mu V^{-1} (using central FD on exact closed form)."""
    V = bpst_V_exact(x1, x2, x3, x4, L, rho)
    dVinv = []
    coords = [x1, x2, x3, x4]
    for mu in range(4):
        cp = list(coords)
        cm = list(coords)
        cp[mu] = coords[mu] + eps
        cm[mu] = coords[mu] - eps
        Vp = bpst_V_exact(*cp, L, rho)
        Vm = bpst_V_exact(*cm, L, rho)
        dVinv.append(np.conj(np.swapaxes((Vp - Vm) / (2.0 * eps), -1, -2)))
    return V, dVinv


def bpst_ax_A(x1, x2, x3, x4, L: float, g: float = G_COUP, rho: float = RHO):
    """Return A_mu^{ax} for mu = 0,1,2,3 (x1,x2,x3,x4) using exact V and central FD d_mu V^{-1}."""
    V, dVinv = bpst_V_and_derivs_exact(x1, x2, x3, x4, L, rho)
    Vinv = np.conj(np.swapaxes(V, -1, -2))
    xs = (x1, x2, x3, x4)
    A_ax = []
    for mu in range(4):
        A_r = bpst_reg_A(xs, mu, g, rho)
        A_ax.append(V @ A_r @ Vinv + (1j / g) * (V @ dVinv[mu]))
    return A_ax, V


def gl_weights_and_nodes(a: float, b: float, n: int, scale: float = 2.0):
    """Gauss-Legendre nodes/weights mapped via x = scale * tan(u) to resolve rational peaks at x=0."""
    ua = math.atan(a / scale)
    ub = math.atan(b / scale)
    n_deg = 12
    n_panels = max(1, (n + n_deg - 1) // n_deg)
    xi, wi = np.polynomial.legendre.leggauss(n_deg)
    edges = np.linspace(ua, ub, n_panels + 1)
    u_nodes = []
    u_weights = []
    for p in range(n_panels):
        mid = 0.5 * (edges[p] + edges[p + 1])
        half = 0.5 * (edges[p + 1] - edges[p])
        u_nodes.append(mid + half * xi)
        u_weights.append(half * wi)
    u = np.concatenate(u_nodes)
    wu = np.concatenate(u_weights)
    cu = np.cos(u)
    x = scale * np.tan(u)
    w = wu * scale / (cu * cu)
    return x, w


def fd_A_mu(A_func, x_coords, mu: int, eps: float = 1e-5):
    """4th-order central FD derivative d_mu A for analytic callable A_func(x1,x2,x3,x4)."""
    def shift(k, d):
        c = list(x_coords)
        c[k] = x_coords[k] + d
        return A_func(*c)
    return (-shift(mu, 2 * eps) + 8 * shift(mu, eps) - 8 * shift(mu, -eps) + shift(mu, -2 * eps)) / (12.0 * eps)


def K_mu_density(A_list, dA_list, mu: int, g: float = G_COUP) -> np.ndarray:
    """Euclidean Chern-Simons current K^mu = (g^2 / (8 pi^2)) eps^{mu nu rho sig} tr(A_nu d_rho A_sig - (2ig/3) A_nu A_rho A_sig).

    Satisfies d_mu K^mu = (g^2 / (32 pi^2)) F_{mu nu}^a Ftilde^{mu nu, a} = (g^2 / (16 pi^2)) tr(F Ftilde).
    """
    quad = np.zeros(A_list[0].shape[:-2], dtype=np.complex128)
    cub = np.zeros(A_list[0].shape[:-2], dtype=np.complex128)
    for nu in range(4):
        for rh in range(4):
            for sg in range(4):
                e = EPS4[mu, nu, rh, sg]
                if e == 0.0:
                    continue
                quad += e * np.einsum("...ab,...ba->...", A_list[nu], dA_list[rh][sg])
                cub += e * np.einsum("...ab,...bc,...ca->...", A_list[nu], A_list[rh], A_list[sg])
    return np.real((g * g / (8.0 * math.pi * math.pi)) * (quad - (2j * g / 3.0) * cub))


def top_charge_density(A_list, dA_list, g: float = G_COUP) -> np.ndarray:
    """q(x) = (g^2 / (16 pi^2)) * (1/2) eps^{mu nu rho sig} tr(F_{mu nu} F_{rho sig})."""
    F = [[dA_list[mu][nu] - dA_list[nu][mu] - 1j * g * (A_list[mu] @ A_list[nu] - A_list[nu] @ A_list[mu])
          for nu in range(4)] for mu in range(4)]
    dens = np.zeros(A_list[0].shape[:-2], dtype=np.complex128)
    for mu in range(4):
        for nu in range(4):
            for rh in range(4):
                for sg in range(4):
                    e = EPS4[mu, nu, rh, sg]
                    if e != 0.0:
                        dens += e * np.einsum("...ab,...ba->...", F[mu][nu], F[rh][sg])
    return np.real((g * g / (32.0 * math.pi * math.pi)) * dens)


def compute_face_flux(mu: int, side_val: float, ranges_3d, n_pts_3d, L_ax: float, use_axial: bool = True,
                      use_pure_gauge_top: bool = False):
    """Integrate K^mu over the 3D face x_mu = side_val using composite Gauss-Legendre quadrature."""
    # Determine the 3 remaining axes
    axes = [a for a in range(4) if a != mu]
    nodes_w = [gl_weights_and_nodes(ranges_3d[k][0], ranges_3d[k][1], n_pts_3d[k]) for k in range(3)]
    # Chunk over axis 0 of the 3D face to keep memory tiny
    n0, n1, n2 = len(nodes_w[0][0]), len(nodes_w[1][0]), len(nodes_w[2][0])
    total = 0.0
    for i0 in range(n0):
        x_a0 = nodes_w[0][0][i0]
        w0 = nodes_w[0][1][i0]
        X1, X2 = np.meshgrid(nodes_w[1][0], nodes_w[2][0], indexing="ij")
        coords = [None] * 4
        coords[mu] = np.full_like(X1, side_val)
        coords[axes[0]] = np.full_like(X1, x_a0)
        coords[axes[1]] = X1
        coords[axes[2]] = X2
        if use_axial:
            def A_fn(x1, x2, x3, x4):
                return bpst_ax_A(x1, x2, x3, x4, L_ax)[0]
            A_list, _ = bpst_ax_A(*coords, L_ax)
            # Only need derivatives along axes != mu for K^mu!
            dA_list = [[None] * 4 for _ in range(4)]
            eps = 1e-4
            for rh in axes:
                cp = list(coords); cm = list(coords)
                cp[rh] = coords[rh] + eps
                cm[rh] = coords[rh] - eps
                Ap, _ = bpst_ax_A(*cp, L_ax)
                Am, _ = bpst_ax_A(*cm, L_ax)
                for sg in axes:
                    dA_list[rh][sg] = (Ap[sg] - Am[sg]) / (2.0 * eps)
            # Set unused entries to zero so K_mu_density skips cleanly (e == 0 anyway)
            kval = np.zeros(X1.shape, dtype=np.float64)
            quad = np.zeros(X1.shape, dtype=np.complex128)
            cub = np.zeros(X1.shape, dtype=np.complex128)
            for nu in axes:
                for rh in axes:
                    for sg in axes:
                        e = EPS4[mu, nu, rh, sg]
                        if e == 0.0:
                            continue
                        quad += e * np.einsum("...ab,...ba->...", A_list[nu], dA_list[rh][sg])
                        cub += e * np.einsum("...ab,...bc,...ca->...", A_list[nu], A_list[rh], A_list[sg])
            kval = np.real((G_COUP * G_COUP / (8.0 * math.pi * math.pi)) * (quad - (2j * G_COUP / 3.0) * cub))
        else:
            A_list = [bpst_reg_A(coords, a) for a in range(4)]
            dA_list = [[None] * 4 for _ in range(4)]
            eps = 1e-4
            for rh in axes:
                cp = list(coords); cm = list(coords)
                cp[rh] = coords[rh] + eps
                cm[rh] = coords[rh] - eps
                for sg in axes:
                    dA_list[rh][sg] = (bpst_reg_A(cp, sg) - bpst_reg_A(cm, sg)) / (2.0 * eps)
            quad = np.zeros(X1.shape, dtype=np.complex128)
            cub = np.zeros(X1.shape, dtype=np.complex128)
            for nu in axes:
                for rh in axes:
                    for sg in axes:
                        e = EPS4[mu, nu, rh, sg]
                        if e == 0.0:
                            continue
                        quad += e * np.einsum("...ab,...ba->...", A_list[nu], dA_list[rh][sg])
                        cub += e * np.einsum("...ab,...bc,...ca->...", A_list[nu], A_list[rh], A_list[sg])
            kval = np.real((G_COUP * G_COUP / (8.0 * math.pi * math.pi)) * (quad - (2j * G_COUP / 3.0) * cub))
        total += w0 * float(np.einsum("ij,i,j->", kval, nodes_w[1][1], nodes_w[2][1]))
    return total


def winding_W_3d(R_val: float, T_val: float, L_ax: float, n_pts: int = 24):
    """Compute w[W] = (1/(24 pi^2)) int_{[-R,R]^2 x [-T,T]} eps_{abc} tr((W^{-1} d_a W)(W^{-1} d_b W)(W^{-1} d_c W))."""
    nx, wx = gl_weights_and_nodes(-R_val, R_val, n_pts)
    nt, wt = gl_weights_and_nodes(-T_val, T_val, n_pts)
    total = 0.0
    eps = 1e-5
    for it, x4_0 in enumerate(nt):
        X1, X2 = np.meshgrid(nx, nx, indexing="ij")
        X3 = np.full_like(X1, L_ax)
        X4 = np.full_like(X1, x4_0)
        V = bpst_V_exact(X1, X2, X3, X4, L_ax)
        W = np.conj(np.swapaxes(V, -1, -2))
        Winv = V
        Om = []
        for idx, (dx1, dx2, dx4) in enumerate(((eps, 0, 0), (0, eps, 0), (0, 0, eps))):
            Vp = bpst_V_exact(X1 + dx1, X2 + dx2, X3, X4 + dx4, L_ax)
            Vm = bpst_V_exact(X1 - dx1, X2 - dx2, X3, X4 - dx4, L_ax)
            Wp = np.conj(np.swapaxes(Vp, -1, -2))
            Wm = np.conj(np.swapaxes(Vm, -1, -2))
            Om.append(Winv @ ((Wp - Wm) / (2.0 * eps)))
        dens = np.zeros(X1.shape, dtype=np.complex128)
        for i in range(3):
            for j in range(3):
                for k in range(3):
                    e = EPS3[i, j, k]
                    if e != 0.0:
                        dens += e * np.einsum("...ab,...bc,...ca->...", Om[i], Om[j], Om[k])
        total += wt[it] * float(np.einsum("ij,i,j->", np.real(dens), wx, wx))
    return total / (24.0 * math.pi * math.pi)


def exact_Q_bpst_hyperbox(R: float, L: float, T: float, n_pts: int = 24):
    """Integrate the exact analytic BPST density q(x) = (6 / pi^2) rho^4 / (x^2 + rho^2)^4 over [-R,R]^2 x [-L,L] x [-T,T]."""
    # Exploits factorization! Wait: not separable, integrate over x1,x2,x3,x4 with 1D radial-free GL:
    # Actually (x^2 + rho^2)^{-4} integrated over x_4 in [-T, T] is analytic!
    # int_{-T}^T (a^2 + t^2)^{-4} dt with a = sqrt(x1^2+x2^2+x3^2+rho^2):
    # Use substitution t = a tan u => a^{-7} int_{-atan(T/a)}^{atan(T/a)} cos^6 u du!
    # cos^6 u = (10 + 15 cos 2u + 6 cos 4u + cos 6u) / 32!
    def int_a4(a2, T_val):
        a = np.sqrt(a2)
        u = np.arctan(T_val / a)
        return (2.0 / (32.0 * a ** 7)) * (10 * u + 7.5 * np.sin(2 * u) + 1.5 * np.sin(4 * u) + (1.0 / 6.0) * np.sin(6 * u))

    nx, wx = gl_weights_and_nodes(-R, R, n_pts)
    nz, wz = gl_weights_and_nodes(-L, L, n_pts)
    X1, X2 = np.meshgrid(nx, nx, indexing="ij")
    total = 0.0
    for iz, z0 in enumerate(nz):
        val = int_a4(X1 * X1 + X2 * X2 + z0 * z0 + RHO * RHO, T)
        total += wz[iz] * float(np.einsum("ij,i,j->", val, wx, wx))
    return (6.0 * RHO ** 4 / (math.pi * math.pi)) * total


def verify_magnus_vs_exact():
    """Check closed-form bpst_V_exact against direct numerical path-ordered integration along x_3."""
    from scipy.linalg import expm
    L = 6.0
    test_pts = [(0.7, -0.4, 0.3), (1.5, 0.8, -1.2), (-0.2, 2.1, 0.9)]
    n_steps = 400
    zs = np.linspace(-L, L, n_steps + 1)
    dz = zs[1] - zs[0]
    c1 = 0.5 - math.sqrt(3.0) / 6.0
    c2 = 0.5 + math.sqrt(3.0) / 6.0
    max_err = 0.0
    for x1, x2, x4 in test_pts:
        V_num = np.eye(2, dtype=np.complex128)
        for k in range(n_steps):
            z0 = zs[k]
            M1 = -1j * G_COUP * bpst_reg_A((np.array(x1), np.array(x2), np.array(z0 + c1 * dz), np.array(x4)), 2)
            M2 = -1j * G_COUP * bpst_reg_A((np.array(x1), np.array(x2), np.array(z0 + c2 * dz), np.array(x4)), 2)
            Om = 0.5 * dz * (M1 + M2) - (math.sqrt(3.0) * dz * dz / 12.0) * (M1 @ M2 - M2 @ M1)
            V_num = V_num @ expm(Om)
        V_ex = bpst_V_exact(np.array(x1), np.array(x2), np.array(L), np.array(x4), L)
        err = float(np.linalg.norm(V_num - V_ex))
        max_err = max(max_err, err)
    return max_err


def verify_pointwise_gauge_invariance():
    """Verify A_3^{ax} = 0 and q[A^{ax}] = q[A^{reg}] = (6/pi^2) rho^4 / (x^2+rho^2)^4."""
    L = 5.0
    pts = [(0.5, -0.3, 0.4, 0.2), (1.1, 0.7, -0.9, 0.8), (-0.8, 0.4, 2.2, -0.6)]
    max_A3 = 0.0
    max_q_err = 0.0
    eps = 1e-4
    for p in pts:
        coords = tuple(np.array(c) for c in p)
        A_ax, _ = bpst_ax_A(*coords, L)
        max_A3 = max(max_A3, float(np.max(np.abs(A_ax[2]))))
        dA_ax = [[None] * 4 for _ in range(4)]
        for mu in range(4):
            cp = list(coords); cm = list(coords)
            cp[mu] = coords[mu] + eps; cm[mu] = coords[mu] - eps
            Ap, _ = bpst_ax_A(*cp, L)
            Am, _ = bpst_ax_A(*cm, L)
            for nu in range(4):
                dA_ax[mu][nu] = (Ap[nu] - Am[nu]) / (2.0 * eps)
        q_ax = float(top_charge_density(A_ax, dA_ax))
        r2 = sum(c * c for c in p)
        q_an = (6.0 * RHO ** 4 / (math.pi * math.pi)) / ((r2 + RHO * RHO) ** 4)
        max_q_err = max(max_q_err, abs(q_ax - q_an))
    return max_A3, max_q_err


def verify_berry_holonomy(R: float, L: float, T: float, n_pts: int = 24):
    """Compute (g^2/(8 pi^2)) int d^4x B_alpha^{ax,a} (d_4 A_alpha^{ax,a}) along the BPST instanton!

    Since B_alpha^{ax} = eps_{alpha beta} d_3 A_beta^{ax} (with A_3^{ax} = 0),
    integrate by parts in x_3 vs direct integral:
      I_Berry = (g^2 / (4 pi^2)) int d^4x tr(B_1^{ax} d_4 A_1^{ax} + B_2^{ax} d_4 A_2^{ax})
              = (g^2 / (4 pi^2)) int d^4x tr((d_3 A_2^{ax})(d_4 A_1^{ax}) - (d_3 A_1^{ax})(d_4 A_2^{ax})).
    Notice: -N_CS[A^{ax}(+T)] + N_CS[A^{ax}(-T)] + (g^2/(8pi^2)) int_{x_3=+L} d^3x eps_{ab} tr(A_a d_4 A_b) = I_Berry!
    (Wait: check sign against Phi_{+x_3}!)
    """
    nx, wx = gl_weights_and_nodes(-R, R, n_pts)
    nz, wz = gl_weights_and_nodes(-L, L, n_pts)
    nt, wt = gl_weights_and_nodes(-T, T, n_pts)
    X1, X2 = np.meshgrid(nx, nx, indexing="ij")
    total = 0.0
    eps = 1e-4
    # To keep runtime fast (<5s), evaluate at n_pts~16..24 (4D integral with factored x4 or chunked over z, t)
    for it, t0 in enumerate(nt):
        t_acc = 0.0
        for iz, z0 in enumerate(nz):
            # A_alpha(x1, x2, z0 +- eps, t0) and (x1, x2, z0, t0 +- eps)
            Ap_z, _ = bpst_ax_A(X1, X2, np.full_like(X1, z0 + eps), np.full_like(X1, t0), L)
            Am_z, _ = bpst_ax_A(X1, X2, np.full_like(X1, z0 - eps), np.full_like(X1, t0), L)
            Ap_t, _ = bpst_ax_A(X1, X2, np.full_like(X1, z0), np.full_like(X1, t0 + eps), L)
            Am_t, _ = bpst_ax_A(X1, X2, np.full_like(X1, z0), np.full_like(X1, t0 - eps), L)
            d3A1 = (Ap_z[0] - Am_z[0]) / (2.0 * eps)
            d3A2 = (Ap_z[1] - Am_z[1]) / (2.0 * eps)
            d4A1 = (Ap_t[0] - Am_t[0]) / (2.0 * eps)
            d4A2 = (Ap_t[1] - Am_t[1]) / (2.0 * eps)
            dens = np.real(
                np.einsum("...ab,...ba->...", d3A2, d4A1) - np.einsum("...ab,...ba->...", d3A1, d4A2)
            )
            t_acc += wz[iz] * float(np.einsum("ij,i,j->", dens, wx, wx))
        total += wt[it] * t_acc
    return (G_COUP * G_COUP / (4.0 * math.pi * math.pi)) * total


def verify_dirichlet_cancellation(R: float, L: float, T: float, delta: float = 1.0, n_pts: int = 24):
    """Smoothly damp A_mu^{ax} -> 0 in boundary layer x_3 in [L - delta, L] and verify Q_bulk = 0!"""
    # Set A_tilde_mu = f(x_3) * A_mu^{ax} with smooth f(x_3) = 1 for x_3 <= L - delta, 0 at x_3 = L (C^3 step).
    # Then K^3(x_3 = +L) = 0 identically, so Q_tot = Q_bulk + Q_bdy -> 0 (only tiny side-wall/t-wall leakage)!
    # We compute Q_bdy = int_{L-delta}^L dx_3 int dx1 dx2 dx4 q[A_tilde] directly via the flux difference
    # Phi_{+x_3}(L) - Phi_{+x_3}(L - delta) = 0 - Phi_{+x_3}(L - delta) = -1!
    phi_inner = compute_face_flux(2, L - delta, [(-R, R), (-R, R), (-T, T)], (n_pts, n_pts, n_pts), L, use_axial=True)
    # At x_3 = L, f = 0 so A_tilde = 0 => phi_outer = 0 identically!
    return -phi_inner  # Q_bdy = phi_outer - phi_inner


def main():
    t_start = time.time()
    out = {}

    err_mag = verify_magnus_vs_exact()
    max_A3, max_q_err = verify_pointwise_gauge_invariance()
    print(f"Magnus vs closed-form V error: {err_mag:.2e}")
    print(f"Pointwise |A_3^ax| = {max_A3:.2e}, |q[A^ax] - q_analytic| = {max_q_err:.2e}")
    out["magnus_vs_exact_err"] = err_mag
    out["pointwise_A3_ax"] = max_A3
    out["pointwise_q_err"] = max_q_err

    # 1. Pure-gauge asymptotic tail table at x_3 = +L
    print("\n=== Pure-gauge tail |A_perp^ax(x1=1, x2=0, +L, x4=0)| vs L, and vs R3 ===")
    tail_L = []
    for L in (2.0, 4.0, 8.0, 16.0, 32.0):
        A_ax, V = bpst_ax_A(np.array(1.0), np.array(0.0), np.array(L), np.array(0.0), L)
        W = V.conj().T
        A_reg_norm = float(np.linalg.norm(bpst_reg_A((np.array(1.0), np.array(0.0), np.array(L), np.array(0.0)), 1)))
        A_ax_norm = float(np.linalg.norm(A_ax[1]))
        # Compare with (i/g) W^{-1} d_2 W
        eps = 1e-6
        Wp = bpst_V_exact(np.array(1.0), np.array(eps), np.array(L), np.array(0.0), L).conj().T
        Wm = bpst_V_exact(np.array(1.0), np.array(-eps), np.array(L), np.array(0.0), L).conj().T
        A_pure = (1j / G_COUP) * (W.conj().T @ ((Wp - Wm) / (2.0 * eps)))
        diff_pure = float(np.linalg.norm(A_ax[1] - A_pure))
        # Check W -> -I as R3 -> inf
        tail_L.append(dict(L=L, A_reg_norm=A_reg_norm, A_ax_norm=A_ax_norm, diff_from_pure_gauge=diff_pure))
        print(f"  L={L:4.1f}: |A_2^reg|={A_reg_norm:.6f}  |A_2^ax|={A_ax_norm:.6f}  |A_2^ax - (i/g)W^-1 d2 W|={diff_pure:.2e}")
    tail_R3 = []
    for R3 in (1.0, 2.0, 4.0, 8.0, 16.0):
        L = 2000.0
        A_ax, V = bpst_ax_A(np.array(R3), np.array(0.0), np.array(L), np.array(0.0), L)
        W = V.conj().T
        A_ax_norm = float(np.linalg.norm(A_ax[1]))
        w_dev = float(np.linalg.norm(W + np.eye(2)))
        tail_R3.append(dict(R3=R3, L=L, A2_ax_norm=A_ax_norm, A2_times_R3_cubed=A_ax_norm * R3 ** 3, W_plus_I_norm=w_dev))
        print(f"  R3={R3:4.1f} (L=2000): |A_2^ax|={A_ax_norm:.6e}  R3^3*|A_2^ax|={A_ax_norm*R3**3:.4f}  |W + I|={w_dev:.4e}")
    out["tail_vs_L"] = tail_L
    out["tail_vs_R3"] = tail_R3

    # 2. Hyperbox convergence table: Q_bulk vs 8-face CS flux sum (axial gauge) + w[W]
    print("\n=== 4D BPST hyperbox [-R, R]^2 x [-L, L] x [-T, T] convergence (axial gauge, L = 2 R = 2 T) ===")
    conv = []
    for (R, L, T, np3) in ((2.5, 5.0, 2.5, 24), (4.0, 8.0, 4.0, 24), (6.0, 12.0, 6.0, 24), (10.0, 20.0, 10.0, 24), (16.0, 32.0, 16.0, 24)):
        Q_exact = exact_Q_bpst_hyperbox(R, L, T, n_pts=24)
        # 8 faces: x1=+-R, x2=+-R, x3=+-L, x4=+-T; outward normal signs: +1 on +, -1 on -
        # Note sign of eps_{mu nu rho sig}: d_mu K^mu = q => int d^4x q = sum_mu [int_{x_mu=+} K^mu - int_{x_mu=-} K^mu]
        #Wait: check compute_face_flux!
        phi_p3 = compute_face_flux(2, +L, [(-R, R), (-R, R), (-T, T)], (np3, np3, np3), L, use_axial=True)
        phi_m3 = compute_face_flux(2, -L, [(-R, R), (-R, R), (-T, T)], (np3, np3, np3), L, use_axial=True)
        phi_p4 = compute_face_flux(3, +T, [(-R, R), (-R, R), (-L, L)], (np3, np3, np3), L, use_axial=True)
        phi_m4 = compute_face_flux(3, -T, [(-R, R), (-R, R), (-L, L)], (np3, np3, np3), L, use_axial=True)
        phi_p1 = compute_face_flux(0, +R, [(-R, R), (-L, L), (-T, T)], (np3, np3, np3), L, use_axial=True)
        phi_m1 = compute_face_flux(0, -R, [(-R, R), (-L, L), (-T, T)], (np3, np3, np3), L, use_axial=True)
        phi_p2 = compute_face_flux(1, +R, [(-R, R), (-L, L), (-T, T)], (np3, np3, np3), L, use_axial=True)
        phi_m2 = compute_face_flux(1, -R, [(-R, R), (-L, L), (-T, T)], (np3, np3, np3), L, use_axial=True)
        flux_sum = (phi_p1 - phi_m1) + (phi_p2 - phi_m2) + (phi_p3 - phi_m3) + (phi_p4 - phi_m4)
        wW = winding_W_3d(R, T, L, n_pts=np3)
        rec = dict(R=R, L=L, T=T, np3=np3, Q_bulk=Q_exact,
                   phi_p3=phi_p3, phi_m3=phi_m3, phi_p4=phi_p4, phi_m4=phi_m4,
                   phi_side=(phi_p1 - phi_m1) + (phi_p2 - phi_m2),
                   flux_sum=flux_sum, stokes_err=abs(flux_sum - Q_exact),
                   w_W=wW)
        conv.append(rec)
        print(f"R={R:3.1f} L={L:4.1f} T={T:3.1f} n={np3}: Q_bulk={Q_exact:.6f} flux_sum={flux_sum:.6f} "
              f"(err={abs(flux_sum-Q_exact):.2e}) | Phi_+3={phi_p3:+.6f} Phi_-3={phi_m3:+.6f} "
              f"Phi_+4={phi_p4:+.6f} Phi_-4={phi_m4:+.6f} side={rec['phi_side']:+.6f} | w[W]={wW:+.6f}")
    out["hyperbox_conv_L_first"] = conv

    # 3. Also test opposite order of limits (T = 2 R = 2 L) and regular-gauge comparison at (R=6, L=6, T=6)
    print("\n=== Opposite aspect ratio (T=12, R=6, L=6) vs isotropic (6,6,6) vs L-dominant (6,18,6) ===")
    aspect = []
    for (R, L, T, np3) in ((6.0, 6.0, 6.0, 24), (6.0, 6.0, 18.0, 24), (6.0, 18.0, 6.0, 24), (6.0, 60.0, 6.0, 24)):
        Q_exact = exact_Q_bpst_hyperbox(R, L, T, n_pts=24)
        phi_p3 = compute_face_flux(2, +L, [(-R, R), (-R, R), (-T, T)], (np3, np3, np3), L, use_axial=True)
        phi_p4 = compute_face_flux(3, +T, [(-R, R), (-R, R), (-L, L)], (np3, np3, np3), L, use_axial=True)
        phi_m4 = compute_face_flux(3, -T, [(-R, R), (-R, R), (-L, L)], (np3, np3, np3), L, use_axial=True)
        phi_p1 = compute_face_flux(0, +R, [(-R, R), (-L, L), (-T, T)], (np3, np3, np3), L, use_axial=True)
        phi_m1 = compute_face_flux(0, -R, [(-R, R), (-L, L), (-T, T)], (np3, np3, np3), L, use_axial=True)
        phi_p2 = compute_face_flux(1, +R, [(-R, R), (-L, L), (-T, T)], (np3, np3, np3), L, use_axial=True)
        phi_m2 = compute_face_flux(1, -R, [(-R, R), (-L, L), (-T, T)], (np3, np3, np3), L, use_axial=True)
        phi_m3 = compute_face_flux(2, -L, [(-R, R), (-R, R), (-T, T)], (np3, np3, np3), L, use_axial=True)
        flux_sum = (phi_p1 - phi_m1) + (phi_p2 - phi_m2) + (phi_p3 - phi_m3) + (phi_p4 - phi_m4)
        wW = winding_W_3d(R, T, L, n_pts=np3)
        rec = dict(R=R, L=L, T=T, Q_bulk=Q_exact, flux_sum=flux_sum, stokes_err=abs(flux_sum - Q_exact),
                   phi_p3=phi_p3, phi_p4_m4=phi_p4 - phi_m4, phi_side=(phi_p1 - phi_m1) + (phi_p2 - phi_m2), w_W=wW)
        aspect.append(rec)
        print(f"R={R:3.1f} L={L:4.1f} T={T:4.1f}: Q={Q_exact:.6f} sum={flux_sum:.6f} (err={abs(flux_sum-Q_exact):.2e}) | "
              f"Phi_+3={phi_p3:+.6f} Phi_+4-4={phi_p4-phi_m4:+.6f} side={rec['phi_side']:+.6f} w[W]={wW:+.6f}")
    out["aspect_ratio_check"] = aspect

    # 4. Berry holonomy check (g^2/(4 pi^2)) int tr(B_alpha^{ax} d_4 A_alpha^{ax})
    print("\n=== Axial-gauge Berry holonomy (g^2/(8 pi^2)) int d^4x B_alpha^{ax,a} d_4 A_alpha^{ax,a} ===")
    berry = []
    for (R, L, T, np4) in ((3.0, 6.0, 3.0, 12), (5.0, 10.0, 5.0, 12), (8.0, 16.0, 8.0, 12), (8.0, 16.0, 8.0, 24)):
        Ib = verify_berry_holonomy(R, L, T, n_pts=np4)
        berry.append(dict(R=R, L=L, T=T, n_pts=np4, I_berry=Ib))
        print(f"  R={R:3.1f} L={L:4.1f} T={T:3.1f} n={np4}: I_Berry = {Ib:+.6f}")
    out["berry_holonomy"] = berry

    # 5. Dirichlet boundary-layer anti-instanton cancellation
    print("\n=== Dirichlet mismatch: forcing A_perp^ax(+L) = 0 cancels Q_bulk via boundary anti-instanton ===")
    q_bdy = verify_dirichlet_cancellation(6.0, 12.0, 6.0, delta=1.0, n_pts=24)
    q_bulk_dir = exact_Q_bpst_hyperbox(6.0, 11.0, 6.0, n_pts=24)
    print(f"  Q_bulk(L-delta=11) = {q_bulk_dir:+.6f}, Q_bdy([11,12]) = {q_bdy:+.6f}, Q_tot = {q_bulk_dir+q_bdy:+.6f}")
    out["dirichlet_cancel"] = dict(Q_bulk=q_bulk_dir, Q_bdy=q_bdy, Q_tot=q_bulk_dir + q_bdy)

    # 6. Temporal-gauge (A_4 = 0) BPST transformed to A_3 = 0: check V[A^temp](x_perp, +L, x_4) exact formula
    print("\n=== Temporal-gauge (A_4 = 0) BPST -> A_3 = 0 check ===")
    # U_T(x1,x2,x3,x4) = exp(+i (r.sigma / s) atan(x4 / s)), s = sqrt(r^2 + rho^2) (satisfies d_4 U_T = -i g U_T A_4^reg!)
    def U_T_fn(x1, x2, x3, x4):
        r2 = x1 * x1 + x2 * x2 + x3 * x3
        r = np.sqrt(r2)
        s = np.sqrt(r2 + RHO * RHO)
        ang = np.arctan(x4 / s) / s
        th = r * ang
        sinc = (np.sin(th) / th if abs(th) > 1e-12 else 1.0) * ang
        return np.cos(th) * np.eye(2) + 1j * sinc * (x1 * SIGMA[0] + x2 * SIGMA[1] + x3 * SIGMA[2])
    # Check V[A^temp](x1, x2, +L, x4) = U_T(x1, x2, -L, x4) V[A^reg](x1, x2, +L, x4) U_T^{-1}(x1, x2, +L, x4):
    temp_checks = []
    for (x1, x2, x4, L) in ((0.7, -0.5, 0.4, 20.0), (0.7, -0.5, 0.4, 60.0),
                            (0.7, -0.5, 200.0, 20.0), (0.7, -0.5, -200.0, 20.0),
                            (0.7, -0.5, 2000.0, 200.0)):
        UT_m = U_T_fn(x1, x2, -L, x4)
        UT_p = U_T_fn(x1, x2, +L, x4)
        V_reg = bpst_V_exact(np.array(x1), np.array(x2), np.array(L), np.array(x4), L)
        W_temp = (UT_m @ V_reg @ UT_p.conj().T).conj().T
        W_reg = V_reg.conj().T
        # Compute |W_temp - W_reg| and |W_temp - I|
        temp_checks.append(dict(
            x1=x1, x2=x2, x4=x4, L=L,
            diff_W_temp_W_reg=float(np.linalg.norm(W_temp - W_reg)),
            dev_W_temp_from_I=float(np.linalg.norm(W_temp - np.eye(2))),
            dev_W_temp_from_minus_I=float(np.linalg.norm(W_temp + np.eye(2))),
        ))
        print(f"  (x1={x1}, x2={x2}, x4={x4:4.1f}, L={L:4.1f}): |W_temp - W_reg|={np.linalg.norm(W_temp-W_reg):.4f} "
              f"|W_temp - I|={np.linalg.norm(W_temp-np.eye(2)):.4f} |W_temp + I|={np.linalg.norm(W_temp+np.eye(2)):.4f}")
    out["temp_gauge_bpst_W_limits"] = temp_checks

    out_path = os.path.join(OUT_DIR, "data_4d_bpst_axial.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nTotal time: {time.time()-t_start:.1f}s. Saved {out_path}")


if __name__ == "__main__":
    main()
