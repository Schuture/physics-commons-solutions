"""Hyperboloidal harmonic-gauge coupled metric-scalar QNM solver (M=1).

Solves the coupled linearized field equations of shift-symmetric sGB and dCS gravity:
    R_mu^nu[g] + zeta * S_mu^nu[g, vartheta] = 0,
    Box_g vartheta + Q_q[g] = 0,
to O(zeta = alpha^2/M^4 = (ell/M)^4) on exact spectral rotating BH backgrounds
(from background.py) in horizon-regular ingoing Kerr coordinates (v, r, theta, phi_in)
with hyperboloidal slicing factor A(r) = exp(i*omega*F_zeta(r)) / r.

In harmonic gauge C_mu^(B)[h] = nabla_B^nu h_{mu nu} - (1/2) nabla_{B,mu} h = 0:
    L^red_{mu nu}[h] - 2*zeta*S^(1)_{mu nu}[h, dv] = 0,
where L^red_{mu nu}[h] = Box_B h_{mu nu} + 2 R^B_{mu a nu b} h^{ab} - 2 R^B_{a (mu} h^a_{nu)}.

Computes BOTH:
  - Gravity-led coupled shifts omega_g^(1) (axial-led and polar-led)
  - Scalar-led coupled shifts omega_s^(1) = omega_s,test^(1) + omega_s,coup^(1)
and independently checks the harmonic gauge constraint C_mu^(B) and full linearized field eqs.
"""
import numpy as np
from math import factorial as fac
from itertools import combinations_with_replacement
from scipy.linalg import lu_factor, lu_solve
from scipy.special import roots_legendre
from numpy.polynomial import chebyshev as ch
from numpy import einsum as es

import background as bg

PAIRS = list(combinations_with_replacement(range(4), 2))
U_SYM = np.zeros((4, 4, 10))
for _k, (_i, _j) in enumerate(PAIRS):
    U_SYM[_i, _j, _k] = U_SYM[_j, _i, _k] = 1.0
II, JJ = np.array(PAIRS).T


# ---------------------------------------------------------------------------
# Spin-weighted real angular basis (valid for ALL m >= 0, s in {-2,-1,0,1,2})
# ---------------------------------------------------------------------------

def swsh_real(m, s, k, x):
    """Normalized real spin-weighted spherical harmonic factor (no e^{im phi}, no Condon-Shortley phase).
    k >= 0 indexes ell = max(|m|, |s|) + k.
    Returns (Y, dY/dtheta, d2Y/dtheta2) on x = cos(theta).
    Satisfies Y(m, s, k, -x) = (-1)^k Y(m, -s, k, x).
    """
    x = np.asarray(x)
    A = abs(m + s)
    B = abs(m - s)

    def J(n, a, b):
        if n < 0:
            return x * 0
        p = x * 0 + 1
        if n == 0:
            return p
        q = (a - b + (a + b + 2) * x) / 2
        for j in range(2, n + 1):
            u = 2 * j + a + b
            p, q = q, ((u - 1) * (u * (u - 2) * x + a * a - b * b) * q
                       - 2 * (j + a - 1) * (j + b - 1) * u * p) / (2 * j * (j + a + b) * (u - 2))
        return q

    P = J(k, A, B)
    d = (k + A + B + 1) / 2 * J(k - 1, A + 1, B + 1)
    dd = (k + A + B + 1) * (k + A + B + 2) / 4 * J(k - 2, A + 2, B + 2)
    norm = np.sqrt((2 * k + A + B + 1) * float(fac(k) * fac(k + A + B))
                   / float(2 ** (A + B + 1) * fac(k + A) * fac(k + B)))
    # (1-x)^{A/2} (1+x)^{B/2}
    h = norm * (1 - x) ** (A / 2) * (1 + x) ** (B / 2)
    f = -A / (2 * (1 - x)) + B / (2 * (1 + x))
    fp = -A / (2 * (1 - x) ** 2) - B / (2 * (1 + x) ** 2)
    sin_t = np.sqrt(1 - x * x)
    Y = h * P
    dY = -h * sin_t * (f * P + d)
    ddY = h * ((1 - x * x) * ((fp + f * f) * P + 2 * f * d + dd) - x * (f * P + d))
    return Y, dY, ddY


def tensor_angular_basis(m, K, x, par):
    """Build 10-component real tensor angular basis in reflection sector par in {0 (polar-led), 1 (axial-led)}.
    For each spin-weight channel, keeps 2*K modes (or K modes in each s=0 channel) -> 10*K basis functions.
    Returns (V, dV_dth, ddV_dth2) of shape (Q, 10, 10*K), and labels list.
    """
    cd = np.result_type(x, 1j)
    Z = np.eye(4, dtype=cd)
    Z[2:, 2:] = np.array([[1, -1j], [1, 1j]]) / np.sqrt(x.dtype.type(2))
    R = es('iu,jv,ijb->uvb', Z, Z, U_SYM)[II, JJ]  # (10, 10)
    L = []
    labels = []
    # Note: for m < |s|, ell_min = max(m, |s|). To keep exact pairing and avoid missing low-ell modes:
    # We keep k = 0..2K-1 for s != 0 (parity (-1)^{k + max(m, |s|) - m}), and s=0: (-1)^k = (-1)^par.
    # Let's check exact reflection parity under theta -> pi - theta!
    # Under theta -> pi - theta: dtheta -> -dtheta, so E_s -> (-1)^s E_{-s}?
    # Specifically, Z[2] = (e_th + i e_ph)/sqrt(2) -> (-e_th + i e_ph)/sqrt(2) = -Z[3].
    # Thus for s=1 (one angular index): E_1 -> -E_{-1}; for s=2: E_2 -> +E_{-2}.
    # In general, E_s -> (-1)^s E_{-s}!
    # And swsh_real(m, s, k, -x) = (-1)^k swsh_real(m, -s, k, x) (since |m+s| and |m-s| swap!).
    # Therefore, E_s Y_{m,s,k} + eta*(-1)^{k+s} E_{-s} Y_{m,-s,k} transforms by eta = (-1)^par!
    # Check: (E_s Y_s + eta*(-1)^{k+s} E_{-s} Y_{-s}) -> (-1)^s E_{-s} (-1)^k Y_{-s} + eta*(-1)^{k+s} (-1)^s E_s (-1)^k Y_s
    #        = eta * (E_s Y_s + eta*(-1)^{k+s} E_{-s} Y_{-s})! EXACT for ALL m >= 0, s in {1, 2}!
    # For s=0 (component (0,0), (0,1), (1,1), (2,3)): E_0 -> +E_0 and Y_0(-x) = (-1)^k Y_0(x), so keep k = par, par+2, ...!
    for i, j in [(0, 0), (0, 1), (1, 1), (2, 3), (0, 2), (1, 2), (2, 2)]:
        s = int(i == 2) + int(j == 2) - int(j == 3)
        ks = range(par, 2 * K, 2) if s == 0 else range(2 * K)
        for k in ks:
            P = np.array(swsh_real(m, s, k, x))[:, :, None] * R[:, PAIRS.index((i, j))]
            if s:
                neg = (i if i < 2 else 3, 3)
                P = P + (-1) ** (k + s + par) * np.array(swsh_real(m, -s, k, x))[:, :, None] * R[:, PAIRS.index(neg)]
                P = P / np.sqrt(x.dtype.type(2))
            P = P / np.sqrt(x.dtype.type(2 if i != j else 1))
            L.append(P)
            labels.append((i, j, k))
    arr = np.stack(L, axis=-1)  # (3, Q, 10, 10*K)
    return arr[0], arr[1], arr[2], labels


def scalar_angular_basis(m, K, x, scalar_par):
    """Build K real scalar angular basis functions Y_{m, 0, k} with (-1)^k = (-1)^{scalar_par}.
    Returns (V, dV_dth, ddV_dth2) of shape (Q, K), and k_vals.
    """
    ks = list(range(scalar_par, 2 * K, 2))
    out = [np.array(swsh_real(m, 0, k, x)) for k in ks]
    arr = np.stack(out, axis=-1)  # (3, Q, K)
    return arr[0], arr[1], arr[2], ks


def radial_gauss_grid(N, dtype=np.float64):
    """Chebyshev-Gauss nodes on y = r_+/r in (0, 1) and spectral differentiation matrices d, d^2."""
    pi = np.arccos(dtype(-1))
    t = pi * (np.arange(N + 1, dtype=dtype) + dtype(0.5)) / (N + 1)
    weights = (-1) ** np.arange(N + 1) * np.sin(t)
    z = np.cos(t)
    y = (1 + z) / 2
    d = weights[None, :] / weights[:, None] / (y[:, None] - y[None, :] + np.eye(N + 1, dtype=dtype))
    d -= np.diag(d.sum(axis=1))
    return y, d, d @ d


def radial_phase(r, rp, w, c_inf=0.0, zeta=0.0, dM=0.0):
    """v = d/dr log(A), dv = d^2/dr^2 log(A) for A(r) = exp(i*w*F_zeta(r)) / r,
    with F_zeta(r) = 2*(1 + 0.5*zeta*c_inf)*r + 4*(1 + zeta*dM)*log(r).
    """
    b = 2.0 * (1.0 + 0.5 * zeta * c_inf) + 4.0 * (1.0 + zeta * dM) / r
    bp = -4.0 * (1.0 + zeta * dM) / r ** 2
    return 1j * w * b - 1.0 / r, 1j * w * bp + 1.0 / r ** 2


# ---------------------------------------------------------------------------
# Generic covariant tensor & scalar wave operator blocks from metric jets
# ---------------------------------------------------------------------------

def _measures(r, t):
    """Scale factors l_mu = (1, 1, r, r*sin(t)) and L_{u, mu} = d_u log l_mu, J_{u,v,mu} = d_u d_v log l_mu."""
    n = len(r)
    dtype = r.dtype
    d = np.stack([np.ones(n, dtype=dtype), np.ones(n, dtype=dtype), r, r * np.sin(t)], axis=1)
    L = np.zeros((n, 4, 4), dtype=dtype)
    L[:, 1, 2:] = 1.0 / r[:, None]
    L[:, 2, 3] = 1.0 / np.tan(t)
    J = np.zeros((n, 4, 4, 4), dtype=dtype)
    J[:, 1, 1, 2:] = -1.0 / r[:, None] ** 2
    J[:, 2, 2, 3] = -1.0 / np.sin(t) ** 2
    return d, L, J


def _rep_sym2(A):
    """Lift covector matrix A[p,...,i,j] to symmetric 2-tensor basis (10x10)."""
    C = es('p...ik,kjb->p...ijb', A, U_SYM)
    return (C + C.swapaxes(-3, -2))[..., II, JJ, :]


def general_reduced_tensor_blocks(g, ginv, dg, ddg, r, t):
    """Compute exact reduced Ricci operator (multiplied by -2 * Sigma):
        L^red_{mu nu}[h] = Box h_{mu nu} + 2 R_{mu a nu b} h^{ab} - 2 R_{a (mu} h^a_{nu)}
    acting on scaled components u_{mu nu} where h_{mu nu} = l_mu l_nu u_{mu nu} (before factoring A(r)).
    Returns (C2[p, u, v], B1[p, u, i, j], F0[p, i, j]) so that:
        Sigma * L^red(u) / (l_mu l_nu) = C2^{uv} d_u d_v u + B1^u d_u u + F0 u.
    Note: for Kerr (Ric=0), matches METRICS harmonic.py identically!
    """
    G, dG, Riem_u, Ric, Ric_mix = bg.curvature_from_jets(g, ginv, dg, ddg)
    S = g[:, 2, 2]
    si = ginv * S[:, None, None]  # Sigma * g^{uv}
    d, L, J = _measures(r, t)
    # Connection acting on scaled covector: nabla_u (l_i w_i) / l_i = d_u w_i + (L_{u,i} d^j_i - b^j_{u,i}) w_j
    b = G.transpose(0, 2, 3, 1) * (d[:, None, None, :] / d[:, None, :, None])  # [p, u, i, j] = G^j_{ui} * l_j / l_i
    A_cov = L[..., None] * np.eye(4, dtype=g.dtype) - b
    A = _rep_sym2(A_cov)  # [p, u, 10, 10]
    # Note: Sigma * g^{uv} (d_u + A_u)(d_v + A_v) u - Sigma * g^{uv} G^k_{uv} (d_k + A_k) u
    #   = si^{uv} d_u d_v u + (2 si^{uv} A_v - si^{mn} G^u_{mn} I) d_u u + (si^{uv} d_u A_v + si^{uv} A_u A_v - si^{mn} G^k_{mn} A_k) u
    # Notice: for Kerr, si^{mn} G^k_{mn} is exact! Compute it generally for ANY metric g:
    gG = es('puv,pkuv->pk', si, G)  # Sigma * g^{uv} G^k_{uv}
    B1 = 2.0 * es('puv,pvij->puij', si, A) - gG[:, :, None, None] * np.eye(10, dtype=g.dtype)[None, None, :, :]
    # Derivative d_u A_cov: d_u (L_{v,i} d^j_i - G^j_{vi} l_j / l_i)
    # Only u in (1, 2) are nonzero!
    dA_cov = J[..., None] * np.eye(4, dtype=g.dtype) - (
        dG.transpose(0, 1, 3, 4, 2) * (d[:, None, None, None, :] / d[:, None, None, :, None])
        + b[:, None, :, :, :] * (L[:, :, None, None, :] - L[:, :, None, :, None])
    )
    # Contract si^{uv} d_u A_cov_v:
    # (Wait: careful about index ordering of dG! dG[p, u, j, v, i] = d_u Gamma^j_{vi}.
    #  Check transpose(0,1,3,4,2): axis 0=p, 1=u, 2=v, 3=i, 4=j. YES!)
    sdA = _rep_sym2(es('puv,puvij->pij', si, dA_cov)[:, None, :, :])[:, 0]
    F0 = sdA + es('puv,puik,pvkj->pij', si, A, A) - es('pk,pkij->pij', gG, A)

    # +2 Sigma R_{mu a nu b} h^{ab}
    R_down = es('pia,pajkl->pijkl', g, Riem_u)
    R_up2 = es('pijab,pak,pbl->pijkl', R_down, ginv, ginv, optimize=True)  # R_{i j}{}^{k l}
    # Wait: R_{mu a nu b} h^{ab} = R_down[mu, a, nu, b] g^{ak} g^{bl} h_{kl}
    K_t = es('pianb,pak,pbl->pin kl' if False else 'pianb,pak,pbl->pinkl', R_down, ginv, ginv, optimize=True)
    dr = d[:, II] * d[:, JJ]
    F0 = F0 + 2.0 * es('pakl,klz->paz', K_t[:, II, JJ], U_SYM) * (dr[:, None, :] / dr[:, :, None]) * S[:, None, None]

    # -2 Sigma R_{a (mu} h^a_{nu)} = -Sigma (R^k_mu h_{k nu} + R^k_nu h_{k mu})
    # Note: zero on Kerr, nonzero on g^(B) at O(zeta)!
    ric_term = _rep_sym2(-Ric_mix.swapaxes(1, 2)[:, None, :, :])[:, 0]  # -R^j_i acting on covector -> symmetrized!
    # Wait: check sign! R^k_mu h_{k nu} + R^k_nu h_{k mu}: on covector w_i -> R^j_i w_j, lifted by _rep_sym2 gives sum over both indices!
    # Include scale factor l_j / l_i:
    ric_sc = -Ric_mix * (d[:, None, :] / d[:, :, None])
    F0 = F0 + _rep_sym2(ric_sc[:, None, :, :])[:, 0] * S[:, None, None]
    return si, B1, F0


def general_scalar_wave_blocks(g, ginv, dg, ddg):
    """Return (si[p, u, v], B1[p, u]) such that Sigma * Box f = si^{uv} d_u d_v f + B1^u d_u f."""
    G, _, _, _, _ = bg.curvature_from_jets(g, ginv, dg, ddg)
    S = g[:, 2, 2]
    si = ginv * S[:, None, None]
    B1 = -es('puv,pkuv->pk', si, G)
    return si, B1


def general_constraint_blocks(g, ginv, dg, ddg, r, t):
    """Compute harmonic gauge constraint C_mu = nabla^nu h_{mu nu} - 1/2 nabla_mu h
    acting on scaled u_{ab} where h_{ab} = l_a l_b u_{ab} (before factoring A(r)).
    Returns (D1[p, u, mu, ab], D0[p, mu, ab]) so C_mu / l_mu = D1^u d_u u + D0 u.
    """
    G, _, _, _, _ = bg.curvature_from_jets(g, ginv, dg, ddg)
    d, L, _ = _measures(r, t)
    # nabla_v h_{mu n} = d_v h_{mu n} - G^k_{v mu} h_{k n} - G^k_{v n} h_{mu k}
    # Contract with g^{vn}:
    # C_mu = g^{vn} nabla_v h_{mu n} - 1/2 g^{ab} nabla_mu h_{ab}
    # For h_{ab} = l_a l_b u_{ab}, d_v h_{ab} = l_a l_b (d_v u_{ab} + (L_{v,a} + L_{v,b}) u_{ab})
    # Divide by l_mu:
    dr = d[:, II] * d[:, JJ]  # (p, 10)
    # D1[p, v, mu, z]: derivative d_v u_z
    # First term: g^{vn} d_v h_{mu n} / l_mu = sum_z g^{vn} (l_n * U[mu, n, z]) d_v u_z
    # Second term: -1/2 d^v_mu g^{ab} d_v h_{ab} / l_mu = -1/2 d^v_mu sum_z g^{ab} (l_a l_b U[a, b, z]) / l_mu d_v u_z
    D1 = es('pvn,pn,mnz->pvmz', ginv, d, U_SYM, optimize=True)
    trace_vec = es('pab,pa,pb,abz->pz', ginv, d, d, U_SYM, optimize=True)  # g^{ab} l_a l_b U_{abz}
    for mu in range(4):
        D1[:, mu, mu, :] -= 0.5 * trace_vec / d[:, mu:mu + 1]
    # D0: non-derivative terms from L and G
    D0 = es('pvn,pn,pvm,mnz->pmz', ginv, d, L, U_SYM, optimize=True)
    D0 += es('pvn,pn,pvn,mnz->pmz', ginv, d, L, U_SYM, optimize=True)
    # Wait: -g^{vn} (G^k_{v mu} h_{k n} + G^k_{v n} h_{mu k}) / l_mu
    D0 -= es('pvn,pkmv,pk,pn,knz->pmz', ginv, G, d, d, U_SYM, optimize=True) / d[:, :, None]
    D0 -= es('pvn,pkvn,pk,mkz->pmz', ginv, G, d, U_SYM, optimize=True)
    # -1/2 g^{ab} (L_{mu,a} + L_{mu,b}) h_{ab} / l_mu + g^{ab} G^k_{mu a} h_{k b} / l_mu
    D0 -= 0.5 * es('pab,pma,pa,pb,abz->pmz', ginv, L, d, d, U_SYM, optimize=True) / d[:, :, None]
    D0 -= 0.5 * es('pab,pmb,pa,pb,abz->pmz', ginv, L, d, d, U_SYM, optimize=True) / d[:, :, None]
    D0 += es('pab,pkma,pk,pb,kbz->pmz', ginv, G, d, d, U_SYM, optimize=True) / d[:, :, None]
    return D1, D0


# ---------------------------------------------------------------------------
# Assemble discrete matrix operator for a given background metric & frequency
# ---------------------------------------------------------------------------

def _apply_radial_phase_to_op(C2, B1, F0, r, rp, m, w, c_inf=0.0, zeta=0.0, dM=0.0):
    """Given operator C2^{uv} d_u d_v + B1^u d_u + F0 acting on f = A(r) e^{-iwv + im phi} u(y, theta),
    return effective operator coefficients acting on u(r, theta):
      (C_rr, C_rt, C_tt, B_r, B_t, Z_0)
    where A(r) = exp(i*w*F_zeta(r)) / r, d_v -> -iw, d_phi -> im.
    """
    v, dv = radial_phase(r, rp, w, c_inf=c_inf, zeta=zeta, dM=dM)
    iw = -1j * w
    im = 1j * m
    # Compute effective derivatives on u:
    # d_0 f = iw f, d_3 f = im f, d_1 f = (d_r + v) f, d_2 f = d_th f
    # d_1^2 f = (d_r^2 + 2v d_r + v^2 + dv) f
    is_mat = (B1.ndim == 4)
    if is_mat:
        I = np.eye(F0.shape[-1], dtype=np.result_type(F0, w))
        # C2: (p, 4, 4), B1: (p, 4, nf, nf), F0: (p, nf, nf)
        Z = (F0
             + iw * B1[:, 0] + im * B1[:, 3] + v[:, None, None] * B1[:, 1]
             + (C2[:, 0, 0] * iw * iw + 2 * C2[:, 0, 3] * iw * im + C2[:, 3, 3] * im * im
                + 2 * C2[:, 0, 1] * iw * v + 2 * C2[:, 1, 3] * im * v
                + C2[:, 1, 1] * (v * v + dv))[:, None, None] * I)
        Br = B1[:, 1] + (2 * C2[:, 0, 1] * iw + 2 * C2[:, 1, 3] * im + 2 * C2[:, 1, 1] * v)[:, None, None] * I
        Bt = B1[:, 2] + (2 * C2[:, 0, 2] * iw + 2 * C2[:, 2, 3] * im + 2 * C2[:, 1, 2] * v)[:, None, None] * I
    else:
        # Scalar operator: B1 is (p, 4), F0 is None
        Z = (iw * B1[:, 0] + im * B1[:, 3] + v * B1[:, 1]
             + C2[:, 0, 0] * iw * iw + 2 * C2[:, 0, 3] * iw * im + C2[:, 3, 3] * im * im
             + 2 * C2[:, 0, 1] * iw * v + 2 * C2[:, 1, 3] * im * v
             + C2[:, 1, 1] * (v * v + dv))
        Br = B1[:, 1] + 2 * C2[:, 0, 1] * iw + 2 * C2[:, 1, 3] * im + 2 * C2[:, 1, 1] * v
        Bt = B1[:, 2] + 2 * C2[:, 0, 2] * iw + 2 * C2[:, 2, 3] * im + 2 * C2[:, 1, 2] * v
    return C2[:, 1, 1], 2 * C2[:, 1, 2], C2[:, 2, 2], Br, Bt, Z


class CoupledQNMSolver:
    """Hyperboloidal harmonic-gauge coupled metric-scalar QNM solver."""

    def __init__(self, bg_obj, m, N, K, metric_par=0, Q=None, grid_cache=None):
        self.bg = bg_obj
        self.a = bg_obj['a']
        self.rp = bg_obj['rp']
        self.theory = bg_obj['theory']
        self.c_inf = bg_obj['c_inf']
        self.dM_ADM = bg_obj.get('dM_ADM', 0.0)
        self.m = m
        self.N = N
        self.K = K
        self.metric_par = metric_par
        # sGB scalar is parity-even (same parity as polar-led), dCS pseudoscalar is parity-odd
        self.scalar_par = metric_par if self.theory == 'sGB' else (1 - metric_par)
        if Q is None:
            Q = grid_cache['Q'] if grid_cache is not None else max(24, 2 * K + 12)
        self.Q = Q

        # Radial Chebyshev-Gauss grid y = rp / r
        self.y, self.d, self.dd = radial_gauss_grid(N)
        self.r_grid = self.rp / self.y
        self.dy = -self.rp / self.r_grid ** 2
        self.ddy = -2.0 * self.dy / self.r_grid

        # Angular Gauss-Legendre grid x = cos(theta)
        xg, wt = roots_legendre(Q)
        self.x = xg
        self.wt = wt
        self.th_grid = np.arccos(xg)

        # Tensor angular basis (Q, 10, 10*K) and scalar angular basis (Q, K)
        self.Vg, self.Tg, self.TTg, self.g_labels = tensor_angular_basis(m, K, xg, metric_par)
        self.Vs, self.Ts, self.TTs, self.s_labels = scalar_angular_basis(m, K, xg, self.scalar_par)
        self.ng = len(self.g_labels)  # 10*K
        self.ns = len(self.s_labels)  # K
        self.nr = N + 1

        # Galerkin projection matrices
        fw = np.where(II == JJ, 1.0, 2.0)[None, :, None]
        self.proj_g = (self.Vg.conj() * wt[:, None, None] * fw).reshape(Q * 10, self.ng).T
        self.proj_s = (self.Vs.conj() * wt[:, None]).T  # (ns, Q)

        # Flatten meshgrid (N+1, Q)
        RR, TT = np.meshgrid(self.r_grid, self.th_grid, indexing='ij')
        self.rr_f = RR.ravel()
        self.tt_f = TT.ravel()
        self.n_p = len(self.rr_f)

        if grid_cache is not None:
            for key in ('g0', 'gi0', 'dg0', 'ddg0', 'v0', 'vd0', 'vdd0',
                        'C2_g0', 'B1_g0', 'F0_g0', 'C2_s0', 'B1_s0',
                        'dC2_g', 'dB1_g', 'dF0_g', 'dC2_s', 'dB1_s',
                        'JS_v1', 'JS_v2', 'JS_g0', 'JS_g1', 'JS_g2',
                        'JQ_g0', 'JQ_g1', 'JQ_g2', 'JR_g0', 'JR_g1', 'JR_g2',
                        'd_sc', 'L_sc', 'J_sc'):
                setattr(self, key, grid_cache[key])
            return

        # Precompute Kerr (zeta=0) and exact complex-step background metric jets (zeta = 1j*eps_z)
        self.g0, self.gi0, self.dg0, self.ddg0, self.v0, self.vd0, self.vdd0 = \
            bg.bg_bl_to_ingoing_jets(bg_obj, self.rr_f, self.tt_f, zeta=0.0)
        self.g0 = self.g0.real; self.gi0 = self.gi0.real
        self.dg0 = self.dg0.real; self.ddg0 = self.ddg0.real
        self.v0 = self.v0.real; self.vd0 = self.vd0.real; self.vdd0 = self.vdd0.real

        # Precompute Kerr operator blocks
        self.C2_g0, self.B1_g0, self.F0_g0 = general_reduced_tensor_blocks(
            self.g0, self.gi0, self.dg0, self.ddg0, self.rr_f, self.tt_f)
        self.C2_s0, self.B1_s0 = general_scalar_wave_blocks(self.g0, self.gi0, self.dg0, self.ddg0)

        # Precompute d/dzeta background operator blocks via exact complex step!
        ez = 1e-12
        gz, giz, dgz, ddgz, _, _, _ = bg.bg_bl_to_ingoing_jets(bg_obj, self.rr_f, self.tt_f, zeta=1j * ez)
        C2z, B1z, F0z = general_reduced_tensor_blocks(gz, giz, dgz, ddgz, self.rr_f, self.tt_f)
        self.dC2_g = C2z.imag / ez
        self.dB1_g = B1z.imag / ez
        self.dF0_g = F0z.imag / ez
        C2sz, B1sz = general_scalar_wave_blocks(gz, giz, dgz, ddgz)
        self.dC2_s = C2sz.imag / ez
        self.dB1_s = B1sz.imag / ez

        # Precompute linearized source Jacobians at each node for (S_g, S_s, Q_g)!
        self._precompute_source_jacobians()

    def export_grid_cache(self):
        """Export m/parity-independent precomputed background & Jacobian tensors for reuse."""
        keys = ('Q', 'g0', 'gi0', 'dg0', 'ddg0', 'v0', 'vd0', 'vdd0',
                'C2_g0', 'B1_g0', 'F0_g0', 'C2_s0', 'B1_s0',
                'dC2_g', 'dB1_g', 'dF0_g', 'dC2_s', 'dB1_s',
                'JS_v1', 'JS_v2', 'JS_g0', 'JS_g1', 'JS_g2',
                'JQ_g0', 'JQ_g1', 'JQ_g2', 'JR_g0', 'JR_g1', 'JR_g2',
                'd_sc', 'L_sc', 'J_sc')
        return {k: getattr(self, k) for k in keys}

    def _precompute_source_jacobians(self):
        """Compute pointwise Jacobians of:
           - S^1_{mu nu} = delta(g_{mu a} S^a_nu) wrt scaled metric jet (u, du, ddu) and scaled scalar jet (us, dus, ddus)
           - E_v^1 = delta(Box v + Q) wrt scaled metric jet (u, du, ddu)
        in ingoing Kerr coordinates (v, r, theta, phi_in) on Kerr background (g0, v0).
        Using centered FD with Richardson extrapolation (or exact linear diff for scalar!).
        Notice we express derivatives in coordinate indices (0=v, 1=r, 2=th, 3=ph).
        For scaled metric u_{ab}: h_{ab} = l_a l_b u_{ab} (before phase factor A).
        We differentiate wrt:
          - h_jet: 10 components of h, 4*10 of dh, 10*10 of ddh -> actually contract only needed entries!
        Specifically, store exact pointwise derivatives wrt:
          - dh_val[p, 10] (h_{ab})
          - dh_d1[p, 4, 10] (d_u h_{ab})
          - dh_d2[p, 10_uv, 10] (d_u d_v h_{ab}, with uv in PAIRS)
          - dv_d1[p, 4] (d_u dv)
          - dv_d2[p, 10_uv] (d_u d_v dv)
        """
        n = self.n_p
        g0, gi0, dg0, ddg0 = self.g0, self.gi0, self.dg0, self.ddg0
        v0, vd0, vdd0 = self.v0, self.vd0, self.vdd0
        S_dim = g0[:, 2, 2]
        # Base evaluation of S_{mu nu} = S_mu^alpha g_{alpha nu} and Ev = Box v + Q
        # Note: ingoing Kerr (v, r, theta, phi_in) has opposite orientation to BL (t, r, chi, phi),
        # so eps_sign = -1.0 is REQUIRED for dCS (det J = -sin theta < 0)!
        def eval_SE(g, dg, ddg, v, vd, vdd):
            # analytic block/general inverse
            gi = np.linalg.inv(g)
            Smix, Ev = bg.source_tensor_mixed(self.theory, g, gi, dg, ddg, v, vd, vdd, eps_sign=-1.0)
            # Smix is S_mu^alpha (first index DOWN, second index UP) -> lower second index: S_{mu nu} = S_mu^alpha g_{alpha nu}!
            Sdn = es('pma,pan->pmn', Smix, g)
            # Also return Ricci tensor Ric_{mu nu} for exact unreduced -2 R^(1) operator!
            _, _, _, Ric, _ = bg.curvature_from_jets(g, gi, dg, ddg)
            return Sdn[:, II, JJ], Ev, Ric[:, II, JJ]

        # Perturb metric in coordinate components h_{ab}:
        # Keep track of scale factors l_a = (1, 1, r, r*sin(th))!
        # Better: differentiate wrt h_{ab} directly (since h_0 = l_a l_b u, we apply product rule for l_a l_b analytically — zero extra FD cost!).
        # Actually, for speed: h_{ab} has 10 components, dh has 40, ddh has 100 -> 150 directions * 2 = 300 calls to source_tensor_mixed?
        # Wait: vectorized over ALL n_p points simultaneously! One call takes ~5 ms -> 300 calls = 1.5 s!!
        # Let's verify how fast and ALSO use step=1e-6 * typical scale (note h_ab ~ l_a l_b!).
        # Even better: perturb in SCALED frame units (e_ab = l_a l_b, so step is O(1e-6) uniformly across all r and theta!).
        d_sc, _, _ = _measures(self.rr_f, self.tt_f)  # (n, 4)
        l_pair = d_sc[:, II] * d_sc[:, JJ]  # (n, 10)
        # Note: in S_{mu nu}, multiply by (-2 * Sigma) / (l_mu l_nu) to match L^red!
        fac_S = (-2.0 * S_dim)[:, None] / l_pair  # (n, 10)
        # In Ev = Box v + Q, multiply by Sigma!
        fac_E = S_dim  # (n,)

        # Wait: scale the perturbations of d_u h and d_u d_v h by l_pair (NOT d_u l_pair), using coordinate partial derivatives:
        # We want dS/dh_{ab}, dS/d(d_u h_{ab}), dS/d(d_u d_v h_{ab}) in SCALED metric units:
        #   Let hh_{ab} = l_a l_b * tilde_h_{ab}, etc.
        #   So perturb g by eps * l_a l_b, dg by eps * l_a l_b, ddg by eps * l_a l_b!
        # Wait: if we perturb g_{ab} -> g_{ab} + eps*l_a l_b, note g_{ab} scales like l_a l_b, so eps=1e-6 is perfectly scaled!
        # For d_r g_{ab}, it scales like l_a l_b / r, so perturb by eps * l_a l_b / r!
        # For d_th g_{ab}, it scales like l_a l_b!
        # Even simpler: check with complex-step? No, source_tensor_mixed works cleanly with complex dtype!
        # WAIT: source_tensor_mixed supports COMPLEX STEP directly!! Zero truncation error, HALF the calls (150 instead of 300), 15-digit exact!!
        # Let's double check: in source_tensor_mixed, np.linalg.det(g) and np.sqrt(-det) work on complex128!
        eps = 1e-20
        # 1) Scalar perturbation dv (only 1st & 2nd derivs enter S_s; shift-symmetric -> 0th deriv doesn't enter!)
        self.JS_v1 = np.zeros((n, 10, 4))
        self.JS_v2 = np.zeros((n, 10, 10))
        for u in range(4):
            sc = 1.0 / self.rr_f if u == 1 else np.ones(n)
            vdp = vd0.astype(complex); vdp[:, u] += 1j * eps * sc
            Sp, _, _ = eval_SE(g0.astype(complex), dg0.astype(complex), ddg0.astype(complex),
                               v0.astype(complex), vdp, vdd0.astype(complex))
            self.JS_v1[:, :, u] = (Sp.imag / (eps * sc[:, None])) * fac_S
        for k, (u, v_i) in enumerate(PAIRS):
            sc = np.ones(n)
            if u == 1: sc = sc / self.rr_f
            if v_i == 1: sc = sc / self.rr_f
            vddp = vdd0.astype(complex)
            if u == v_i:
                vddp[:, u, u] += 1j * eps * sc
            else:
                vddp[:, u, v_i] += 1j * eps * sc
                vddp[:, v_i, u] += 1j * eps * sc
            Sp, _, _ = eval_SE(g0.astype(complex), dg0.astype(complex), ddg0.astype(complex),
                               v0.astype(complex), vd0.astype(complex), vddp)
            self.JS_v2[:, :, k] = (Sp.imag / (eps * sc[:, None])) * fac_S
        # Wait: note that for u != v_i, perturbing BOTH vddp[u, v_i] and vddp[v_i, u] gives d/d(d_u d_v f) directly (since d_u d_v f = d_v d_u f)!

        # 2) Metric perturbation h (gives S_g, Q_g, AND exact unreduced -2 R^(1) simultaneously!)
        self.JS_g0 = np.zeros((n, 10, 10))
        self.JS_g1 = np.zeros((n, 10, 4, 10))
        self.JS_g2 = np.zeros((n, 10, 10, 10))
        self.JQ_g0 = np.zeros((n, 10))
        self.JQ_g1 = np.zeros((n, 4, 10))
        self.JQ_g2 = np.zeros((n, 10, 10))
        self.JR_g0 = np.zeros((n, 10, 10))
        self.JR_g1 = np.zeros((n, 10, 4, 10))
        self.JR_g2 = np.zeros((n, 10, 10, 10))

        gc = g0.astype(complex); dgc = dg0.astype(complex); ddgc = ddg0.astype(complex)
        vc = v0.astype(complex); vdc = vd0.astype(complex); vddc = vdd0.astype(complex)

        for kab, (a_i, b_i) in enumerate(PAIRS):
            lp = l_pair[:, kab]
            # 0th deriv
            gp = gc.copy()
            if a_i == b_i:
                gp[:, a_i, a_i] += 1j * eps * lp
            else:
                gp[:, a_i, b_i] += 1j * eps * lp
                gp[:, b_i, a_i] += 1j * eps * lp
            Sp, Ep, Rp = eval_SE(gp, dgc, ddgc, vc, vdc, vddc)
            self.JS_g0[:, :, kab] = (Sp.imag / eps) * fac_S
            self.JQ_g0[:, kab] = (Ep.imag / eps) * fac_E
            self.JR_g0[:, :, kab] = (Rp.imag / eps) * fac_S

            # 1st deriv
            for u in range(4):
                dgp = dgc.copy()
                if a_i == b_i:
                    dgp[:, u, a_i, a_i] += 1j * eps * lp
                else:
                    dgp[:, u, a_i, b_i] += 1j * eps * lp
                    dgp[:, u, b_i, a_i] += 1j * eps * lp
                Sp, Ep, Rp = eval_SE(gc, dgp, ddgc, vc, vdc, vddc)
                self.JS_g1[:, :, u, kab] = (Sp.imag / eps) * fac_S
                self.JQ_g1[:, u, kab] = (Ep.imag / eps) * fac_E
                self.JR_g1[:, :, u, kab] = (Rp.imag / eps) * fac_S

            # 2nd deriv
            for kuv, (u, v_i) in enumerate(PAIRS):
                ddgp = ddgc.copy()
                if u == v_i:
                    if a_i == b_i:
                        ddgp[:, u, u, a_i, a_i] += 1j * eps * lp
                    else:
                        ddgp[:, u, u, a_i, b_i] += 1j * eps * lp
                        ddgp[:, u, u, b_i, a_i] += 1j * eps * lp
                else:
                    if a_i == b_i:
                        ddgp[:, u, v_i, a_i, a_i] += 1j * eps * lp
                        ddgp[:, v_i, u, a_i, a_i] += 1j * eps * lp
                    else:
                        ddgp[:, u, v_i, a_i, b_i] += 1j * eps * lp
                        ddgp[:, u, v_i, b_i, a_i] += 1j * eps * lp
                        ddgp[:, v_i, u, a_i, b_i] += 1j * eps * lp
                        ddgp[:, v_i, u, b_i, a_i] += 1j * eps * lp
                Sp, Ep, Rp = eval_SE(gc, dgc, ddgp, vc, vdc, vddc)
                self.JS_g2[:, :, kuv, kab] = (Sp.imag / eps) * fac_S
                self.JQ_g2[:, kuv, kab] = (Ep.imag / eps) * fac_E
                self.JR_g2[:, :, kuv, kab] = (Rp.imag / eps) * fac_S

        # Store L, J for applying product rule h = l_a l_b * (A * u) when projecting!
        self.d_sc = d_sc
        _, self.L_sc, self.J_sc = _measures(self.rr_f, self.tt_f)

    # -----------------------------------------------------------------------
    # Build discrete Galerkin-collocation matrices at frequency w
    # -----------------------------------------------------------------------

    def _project_tensor_op(self, C_rr, C_rt, C_tt, Br, Bt, Z):
        """Project (C_rr d_rr + C_rt d_r d_th + C_tt d_tt + Br d_r + Bt d_th + Z) onto tensor angular basis.
        Returns full matrix of shape (nr*ng, nr*ng).
        """
        nr, Q, ng = self.nr, self.Q, self.ng
        V, T, TT = self.Vg, self.Tg, self.TTg
        dy, ddy, d, dd = self.dy, self.ddy, self.d, self.dd
        proj = self.proj_g
        # Reshape (nr, Q, ...)
        C_rr = C_rr.reshape(nr, Q)
        C_rt = C_rt.reshape(nr, Q)
        C_tt = C_tt.reshape(nr, Q)
        Br = Br.reshape(nr, Q, 10, 10)
        Bt = Bt.reshape(nr, Q, 10, 10)
        Z = Z.reshape(nr, Q, 10, 10)
        # Note: C_rr, C_rt, C_tt are scalar multipliers (identity on 10 components)
        def pmat(X):
            return proj @ X.reshape(nr, Q * 10, ng)

        # Coefficient of d_yy u: C_rr * dy^2
        # Coefficient of d_y u:  (C_rr * ddy + Br * dy) + C_rt * dy * d_th
        # Coefficient of u:      Z + Bt * d_th + C_tt * d_th^2
        M_rr = pmat((C_rr * (dy ** 2)[:, None])[:, :, None, None] * V[None, :, :, :])
        M_r = pmat(es('pqab,qbc->pqac', Br, V) * dy[:, None, None, None]
                   + (C_rr * ddy[:, None])[:, :, None, None] * V[None, :, :, :]
                   + (C_rt * dy[:, None])[:, :, None, None] * T[None, :, :, :])
        M_0 = pmat(es('pqab,qbc->pqac', Z, V)
                   + es('pqab,qbc->pqac', Bt, T)
                   + C_tt[:, :, None, None] * TT[None, :, :, :])
        # Combine with radial differentiation matrices d, dd
        Mat = d[:, None, :, None] * M_r[:, :, None, :] + dd[:, None, :, None] * M_rr[:, :, None, :]
        idx = np.arange(nr)
        Mat[idx, :, idx, :] += M_0
        return Mat.reshape(nr * ng, nr * ng)

    def _project_scalar_op(self, C_rr, C_rt, C_tt, Br, Bt, Z):
        """Project scalar wave operator onto scalar angular basis -> (nr*ns, nr*ns)."""
        nr, Q, ns = self.nr, self.Q, self.ns
        V, T, TT = self.Vs, self.Ts, self.TTs
        dy, ddy, d, dd = self.dy, self.ddy, self.d, self.dd
        proj = self.proj_s
        C_rr = C_rr.reshape(nr, Q); C_rt = C_rt.reshape(nr, Q); C_tt = C_tt.reshape(nr, Q)
        Br = Br.reshape(nr, Q); Bt = Bt.reshape(nr, Q); Z = Z.reshape(nr, Q)

        M_rr = proj @ ((C_rr * (dy ** 2)[:, None])[:, :, None] * V[None, :, :])
        M_r = proj @ ((Br * dy[:, None] + C_rr * ddy[:, None])[:, :, None] * V[None, :, :]
                      + (C_rt * dy[:, None])[:, :, None] * T[None, :, :])
        M_0 = proj @ (Z[:, :, None] * V[None, :, :] + Bt[:, :, None] * T[None, :, :]
                      + C_tt[:, :, None] * TT[None, :, :])
        Mat = d[:, None, :, None] * M_r[:, :, None, :] + dd[:, None, :, None] * M_rr[:, :, None, :]
        idx = np.arange(nr)
        Mat[idx, :, idx, :] += M_0
        return Mat.reshape(nr * ns, nr * ns)

    def build_E0(self, w, deriv_w=False):
        """Kerr reduced tensor wave operator E_0(w) [or dE_0/dw]."""
        if not deriv_w:
            C_rr, C_rt, C_tt, Br, Bt, Z = _apply_radial_phase_to_op(
                self.C2_g0, self.B1_g0, self.F0_g0, self.rr_f, self.rp, self.m, w)
            return self._project_tensor_op(C_rr, C_rt, C_tt, Br, Bt, Z)
        eps = 1e-6
        return (self.build_E0(w + eps) - self.build_E0(w - eps)) / (2 * eps)

    def build_dE_dzeta(self, w):
        """d/dzeta of reduced tensor wave operator on g^(B)(zeta) at zeta=0, INCLUDING dF_zeta/dzeta!"""
        h = 1e-7
        Cp = _apply_radial_phase_to_op(
            self.C2_g0 + h * self.dC2_g, self.B1_g0 + h * self.dB1_g, self.F0_g0 + h * self.dF0_g,
            self.rr_f, self.rp, self.m, w, c_inf=self.c_inf, zeta=h, dM=self.dM_ADM)
        Cm = _apply_radial_phase_to_op(
            self.C2_g0 - h * self.dC2_g, self.B1_g0 - h * self.dB1_g, self.F0_g0 - h * self.dF0_g,
            self.rr_f, self.rp, self.m, w, c_inf=self.c_inf, zeta=-h, dM=self.dM_ADM)
        diffs = [(a - b) / (2 * h) for a, b in zip(Cp, Cm)]
        return self._project_tensor_op(*diffs)

    def build_Qs(self, w, deriv_w=False):
        """Kerr scalar wave operator Q_s(w) [or dQ_s/dw]."""
        if not deriv_w:
            C_rr, C_rt, C_tt, Br, Bt, Z = _apply_radial_phase_to_op(
                self.C2_s0, self.B1_s0, None, self.rr_f, self.rp, self.m, w)
            return self._project_scalar_op(C_rr, C_rt, C_tt, Br, Bt, Z)
        eps = 1e-6
        return (self.build_Qs(w + eps) - self.build_Qs(w - eps)) / (2 * eps)

    def build_dQs_dzeta(self, w):
        """Test-scalar background operator Q_s^(1)(w) = d/dzeta [Box_{g^(B)}] (matches Husken 2604.02214!)."""
        h = 1e-7
        Cp = _apply_radial_phase_to_op(
            self.C2_s0 + h * self.dC2_s, self.B1_s0 + h * self.dB1_s, None,
            self.rr_f, self.rp, self.m, w, c_inf=self.c_inf, zeta=h, dM=self.dM_ADM)
        Cm = _apply_radial_phase_to_op(
            self.C2_s0 - h * self.dC2_s, self.B1_s0 - h * self.dB1_s, None,
            self.rr_f, self.rp, self.m, w, c_inf=self.c_inf, zeta=-h, dM=self.dM_ADM)
        diffs = [(a - b) / (2 * h) for a, b in zip(Cp, Cm)]
        return self._project_scalar_op(*diffs)

    def _build_source_block(self, w, J0, J1, J2, mode):
        """Convert coordinate-jet Jacobians (J0, J1, J2) acting on A(r) e^{-iwv+im phi} l_a l_b u
        into a Galerkin-collocation matrix!
        mode: 'Sg' (10->10), 'Ss' (1->10), 'Qg' (10->1).
        """
        v, dv = radial_phase(self.rr_f, self.rp, w)
        iw = -1j * w
        im = 1j * self.m
        n = self.n_p
        nr, Q = self.nr, self.Q
        dy, ddy, d, dd = self.dy, self.ddy, self.d, self.dd

        # Coefficient of (d_yy, d_y, d_th, d_y d_th, d_th^2, 1) in coordinate derivatives of (A * e^{...} * f):
        # For each component index c in 0..9 (metric) or scalar (L=0, J=0):
        def deriv_weights(La, Ja):
            # La: (n, 4) = d_u log(scale), Ja: (n, 4, 4) = d_u d_v log(scale)
            # First deriv: d_u (e^{phase} scale * u) / (e^{phase} scale) = (p_u + La_u) u + d_u u
            # where p_u = (iw, v, 0, im)
            p1 = np.zeros((n, 4), dtype=complex)
            p1[:, 0] = iw; p1[:, 1] = v; p1[:, 3] = im
            q1 = p1 + La  # coefficient of u in d_u f
            # Second deriv: d_u d_v f / f = (q1_u q1_v + dp_{uv} + Ja_{uv}) u + q1_u d_v u + q1_v d_u u + d_u d_v u
            dp = np.zeros((n, 4, 4), dtype=complex)
            dp[:, 1, 1] = dv
            q2_0 = q1[:, :, None] * q1[:, None, :] + dp + Ja  # coeff of u
            return q1, q2_0

        if mode == 'Ss':
            # J0=None, J1: (n, 10, 4), J2: (n, 10, 10_uv)
            q1, q2_0 = deriv_weights(np.zeros((n, 4)), np.zeros((n, 4, 4)))
            # Collect coeffs of (1, d_r, d_th, d_rr, d_rt, d_tt) -> each (n, 10)
            c0 = es('pou,pu->po', J1, q1)
            cr = J1[:, :, 1].astype(complex)
            ct = J1[:, :, 2].astype(complex)
            crr = np.zeros((n, 10), dtype=complex)
            crt = np.zeros((n, 10), dtype=complex)
            ctt = np.zeros((n, 10), dtype=complex)
            for kuv, (u, vi) in enumerate(PAIRS):
                jk = J2[:, :, kuv]
                c0 += jk * q2_0[:, u, vi:vi + 1]
                if u == 1:
                    cr += jk * q1[:, vi:vi + 1]
                if vi == 1:
                    cr += jk * q1[:, u:u + 1]
                if u == 2:
                    ct += jk * q1[:, vi:vi + 1]
                if vi == 2:
                    ct += jk * q1[:, u:u + 1]
                if (u, vi) == (1, 1):
                    crr += jk
                elif (u, vi) == (1, 2):
                    crt += jk
                elif (u, vi) == (2, 2):
                    ctt += jk
            # Convert r -> y
            dy_s = np.repeat(dy, Q)[:, None]
            ddy_s = np.repeat(ddy, Q)[:, None]
            C_yy = (crr * (dy_s ** 2)).reshape(nr, Q, 10)
            C_y = (cr * dy_s + crr * ddy_s).reshape(nr, Q, 10)
            C_yt = (crt * dy_s).reshape(nr, Q, 10)
            C_0 = c0.reshape(nr, Q, 10)
            C_t = ct.reshape(nr, Q, 10)
            C_tt = ctt.reshape(nr, Q, 10)
            # Project: input is scalar (ns), output is tensor (ng)
            Vs, Ts, TTs = self.Vs, self.Ts, self.TTs
            proj = self.proj_g
            M_yy = proj @ (C_yy[:, :, :, None] * Vs[None, :, None, :]).reshape(nr, Q * 10, self.ns)
            M_y = proj @ (C_y[:, :, :, None] * Vs[None, :, None, :] + C_yt[:, :, :, None] * Ts[None, :, None, :]).reshape(nr, Q * 10, self.ns)
            M_0 = proj @ (C_0[:, :, :, None] * Vs[None, :, None, :] + C_t[:, :, :, None] * Ts[None, :, None, :] + C_tt[:, :, :, None] * TTs[None, :, None, :]).reshape(nr, Q * 10, self.ns)
            Mat = d[:, None, :, None] * M_y[:, :, None, :] + dd[:, None, :, None] * M_yy[:, :, None, :]
            idx = np.arange(nr); Mat[idx, :, idx, :] += M_0
            return Mat.reshape(nr * self.ng, nr * self.ns)

        # Metric input modes: 'Sg' (10->10) or 'Qg' (10->1)
        out_dim = 10 if mode == 'Sg' else 1
        c0 = np.zeros((n, out_dim, 10), dtype=complex)
        cr = np.zeros((n, out_dim, 10), dtype=complex)
        ct = np.zeros((n, out_dim, 10), dtype=complex)
        crr = np.zeros((n, out_dim, 10), dtype=complex)
        crt = np.zeros((n, out_dim, 10), dtype=complex)
        ctt = np.zeros((n, out_dim, 10), dtype=complex)

        if mode == 'Qg':
            J0 = J0[:, None, :]; J1 = J1[:, None, :, :]; J2 = J2[:, None, :, :]

        # For each metric input component kab=(a,b), scale factor is l_a * l_b, so log deriv is L_a + L_b!
        for kab, (ai, bi) in enumerate(PAIRS):
            La = self.L_sc[:, :, ai] + self.L_sc[:, :, bi]
            Ja = self.J_sc[:, :, :, ai] + self.J_sc[:, :, :, bi]
            q1, q2_0 = deriv_weights(La, Ja)
            c0[:, :, kab] += J0[:, :, kab] + es('pou,pu->po', J1[:, :, :, kab], q1)
            cr[:, :, kab] += J1[:, :, 1, kab]
            ct[:, :, kab] += J1[:, :, 2, kab]
            for kuv, (u, vi) in enumerate(PAIRS):
                jk = J2[:, :, kuv, kab]
                c0[:, :, kab] += jk * q2_0[:, u, vi:vi + 1]
                if u == 1:
                    cr[:, :, kab] += jk * q1[:, vi:vi + 1]
                if vi == 1:
                    cr[:, :, kab] += jk * q1[:, u:u + 1]
                if u == 2:
                    ct[:, :, kab] += jk * q1[:, vi:vi + 1]
                if vi == 2:
                    ct[:, :, kab] += jk * q1[:, u:u + 1]
                if (u, vi) == (1, 1):
                    crr[:, :, kab] += jk
                elif (u, vi) == (1, 2):
                    crt[:, :, kab] += jk
                elif (u, vi) == (2, 2):
                    ctt[:, :, kab] += jk

        # Convert r -> y
        dy_m = np.repeat(dy, Q)[:, None, None]
        ddy_m = np.repeat(ddy, Q)[:, None, None]
        C_yy = (crr * dy_m ** 2).reshape(nr, Q, out_dim, 10)
        C_y = (cr * dy_m + crr * ddy_m).reshape(nr, Q, out_dim, 10)
        C_yt = (crt * dy_m).reshape(nr, Q, out_dim, 10)
        C_0 = c0.reshape(nr, Q, out_dim, 10)
        C_t = ct.reshape(nr, Q, out_dim, 10)
        C_tt = ctt.reshape(nr, Q, out_dim, 10)

        Vg, Tg, TTg = self.Vg, self.Tg, self.TTg
        if mode == 'Sg':
            proj = self.proj_g
            M_yy = proj @ es('pqab,qbc->pqac', C_yy, Vg).reshape(nr, Q * 10, self.ng)
            M_y = proj @ (es('pqab,qbc->pqac', C_y, Vg) + es('pqab,qbc->pqac', C_yt, Tg)).reshape(nr, Q * 10, self.ng)
            M_0 = proj @ (es('pqab,qbc->pqac', C_0, Vg) + es('pqab,qbc->pqac', C_t, Tg) + es('pqab,qbc->pqac', C_tt, TTg)).reshape(nr, Q * 10, self.ng)
            Mat = d[:, None, :, None] * M_y[:, :, None, :] + dd[:, None, :, None] * M_yy[:, :, None, :]
            idx = np.arange(nr); Mat[idx, :, idx, :] += M_0
            return Mat.reshape(nr * self.ng, nr * self.ng)
        else:
            proj = self.proj_s
            M_yy = proj @ es('pqb,qbc->pqc', C_yy[:, :, 0, :], Vg)
            M_y = proj @ (es('pqb,qbc->pqc', C_y[:, :, 0, :], Vg) + es('pqb,qbc->pqc', C_yt[:, :, 0, :], Tg))
            M_0 = proj @ (es('pqb,qbc->pqc', C_0[:, :, 0, :], Vg) + es('pqb,qbc->pqc', C_t[:, :, 0, :], Tg) + es('pqb,qbc->pqc', C_tt[:, :, 0, :], TTg))
            Mat = d[:, None, :, None] * M_y[:, :, None, :] + dd[:, None, :, None] * M_yy[:, :, None, :]
            idx = np.arange(nr); Mat[idx, :, idx, :] += M_0
            return Mat.reshape(nr * self.ns, nr * self.ng)

    def build_coupling_blocks(self, w):
        """Return (Sg, Ss, Qg) at frequency w."""
        Sg = self._build_source_block(w, self.JS_g0, self.JS_g1, self.JS_g2, 'Sg')
        Ss = self._build_source_block(w, None, self.JS_v1, self.JS_v2, 'Ss')
        Qg = self._build_source_block(w, self.JQ_g0, self.JQ_g1, self.JQ_g2, 'Qg')
        return Sg, Ss, Qg

    # -----------------------------------------------------------------------
    # Solve Kerr QNM (bordered Newton) and O(zeta) coupled shifts!
    # -----------------------------------------------------------------------

    def solve_kerr_grav(self, w_guess, x_init=None, ell=None, tol=1e-12, maxit=20):
        """Solve E_0(w) v_g = 0 by bordered Newton-Raphson."""
        if x_init is None:
            x = np.zeros((self.nr, self.ng), dtype=complex)
            k0 = 0 if ell is None else max(0, ell - max(self.m, 2))
            idx_l = self.g_labels.index((2, 2, k0))
            x[:, idx_l] = 1.0
            x = x.ravel()
        else:
            x = np.array(x_init, dtype=complex).ravel()
        w = complex(w_guess)
        pin = int(np.argmax(np.abs(x)))
        x /= x[pin]
        for it in range(maxit):
            M = self.build_E0(w)
            f = M @ x
            dM = self.build_E0(w, deriv_w=True)
            J = M.copy()
            J[:, pin] = dM @ x
            scale = 1.0 / np.max(np.abs(J), axis=1)
            J *= scale[:, None]
            lu, piv = lu_factor(np.asfortranarray(J), overwrite_a=True, check_finite=False)
            dz = lu_solve((lu, piv), -scale * f, check_finite=False)
            dw = dz[pin]; dz[pin] = 0.0
            x += dz; w += dw
            if not np.isfinite(w) or abs(w) > 10:
                raise RuntimeError(f"Kerr grav Newton diverged: w={w}")
            if it > 0 and abs(dw) < tol and np.max(np.abs(dz)) < max(tol * 1e3, 1e-12) * max(1.0, np.max(np.abs(x))):
                break
        res = float(np.max(np.abs(self.build_E0(w) @ x)) / (np.max(np.abs(x)) + 1e-30))
        return w, x, res

    def solve_kerr_scalar(self, w_guess, x_init=None, ell=None, tol=1e-12, maxit=20):
        """Solve Q_s(w) v_s = 0 by bordered Newton-Raphson."""
        if x_init is None:
            x = np.zeros((self.nr, self.ns), dtype=complex)
            k0 = 0 if ell is None else (ell - self.m)
            # Find matching index in s_labels
            if k0 in self.s_labels:
                x[:, self.s_labels.index(k0)] = 1.0
            else:
                x[:, 0] = 1.0
            x = x.ravel()
        else:
            x = np.array(x_init, dtype=complex).ravel()
        w = complex(w_guess)
        pin = int(np.argmax(np.abs(x)))
        x /= x[pin]
        for it in range(maxit):
            M = self.build_Qs(w)
            f = M @ x
            dM = self.build_Qs(w, deriv_w=True)
            J = M.copy()
            J[:, pin] = dM @ x
            scale = 1.0 / np.max(np.abs(J), axis=1)
            J *= scale[:, None]
            lu, piv = lu_factor(np.asfortranarray(J), overwrite_a=True, check_finite=False)
            dz = lu_solve((lu, piv), -scale * f, check_finite=False)
            dw = dz[pin]; dz[pin] = 0.0
            x += dz; w += dw
            if not np.isfinite(w) or abs(w) > 10:
                raise RuntimeError(f"Kerr scalar Newton diverged: w={w}")
            if it > 0 and abs(dw) < tol and np.max(np.abs(dz)) < max(tol * 1e3, 1e-12) * max(1.0, np.max(np.abs(x))):
                break
        res = float(np.max(np.abs(self.build_Qs(w) @ x)) / (np.max(np.abs(x)) + 1e-30))
        return w, x, res

    def harmonic_constraint_defect(self, w, vg):
        """Evaluate relative harmonic gauge defect eps_C = ||C_mu / l_mu|| / ||u|| on Kerr."""
        D1, D0 = general_constraint_blocks(self.g0, self.gi0, self.dg0, self.ddg0, self.rr_f, self.tt_f)
        v, _ = radial_phase(self.rr_f, self.rp, w)
        iw = -1j * w; im = 1j * self.m
        # Apply phase to D1
        D0_eff = D0 + iw * D1[:, 0] + v[:, None, None] * D1[:, 1] + im * D1[:, 3]
        Dr_eff = D1[:, 1]
        Dt_eff = D1[:, 2]
        # Reconstruct u(r, theta), d_r u, d_th u on grid
        u_coef = vg.reshape(self.nr, self.ng)
        du_coef = self.dy[:, None] * (self.d @ u_coef)
        u_val = es('pa,qba->pqb', u_coef, self.Vg)
        dur_val = es('pa,qba->pqb', du_coef, self.Vg)
        dut_val = es('pa,qba->pqb', u_coef, self.Tg)
        nr, Q = self.nr, self.Q
        C_val = (es('pqmb,pqb->pqm', D0_eff.reshape(nr, Q, 4, 10), u_val)
                 + es('pqmb,pqb->pqm', Dr_eff.reshape(nr, Q, 4, 10), dur_val)
                 + es('pqmb,pqb->pqm', Dt_eff.reshape(nr, Q, 4, 10), dut_val))
        # Quadrature norm (exclude outermost nodes y<0.01, y>0.99? use all Gauss interior!)
        norm_C = np.sqrt(np.sum(np.abs(C_val) ** 2 * self.wt[None, :, None]))
        norm_u = np.sqrt(np.sum(np.abs(u_val) ** 2 * self.wt[None, :, None]))
        return float(norm_C / (norm_u + 1e-30))

    def compute_gravity_led_shift(self, w0, vg):
        """Compute exact O(zeta) coupled gravity-led frequency shift omega_g^(1)
        plus breakdown into:
          - dw_bg:   background metric deformation dE/dzeta
          - dw_Sg:   direct source coupling S_g (holding delta_vartheta = 0)
          - dw_Ss:   dynamical scalar backreaction S_s * v_s^(0)
        """
        E0 = self.build_E0(w0)
        dE0 = self.build_E0(w0, deriv_w=True)
        Qs = self.build_Qs(w0)
        dE_z = self.build_dE_dzeta(w0)
        Sg, Ss, Qg = self.build_coupling_blocks(w0)

        # Solve scalar response Qs v_s = -Qg v_g
        rhs_s = -(Qg @ vg)
        sc_s = 1.0 / np.max(np.abs(Qs), axis=1)
        lu_s, piv_s = lu_factor(np.asfortranarray(Qs * sc_s[:, None]), overwrite_a=True, check_finite=False)
        vs = lu_solve((lu_s, piv_s), sc_s * rhs_s, check_finite=False)
        s_res = float(np.max(np.abs(Qs @ vs - rhs_s)) / (np.max(np.abs(rhs_s)) + 1e-30))

        # Bordered Newton Jacobian for E0 dv + dw dE0 vg = -rhs
        pin = int(np.argmax(np.abs(vg)))
        J = E0.copy()
        J[:, pin] = dE0 @ vg
        sc_g = 1.0 / np.max(np.abs(J), axis=1)
        J *= sc_g[:, None]
        lu_g, piv_g = lu_factor(np.asfortranarray(J), overwrite_a=True, check_finite=False)

        def solve_rhs(rhs):
            z = lu_solve((lu_g, piv_g), -sc_g * rhs, check_finite=False)
            dw = complex(z[pin])
            dv = z.copy(); dv[pin] = 0.0
            return dw, dv

        rhs_bg = dE_z @ vg
        rhs_Sg = Sg @ vg
        rhs_Ss = Ss @ vs
        dw_bg, dv_bg = solve_rhs(rhs_bg)
        dw_Sg, dv_Sg = solve_rhs(rhs_Sg)
        dw_Ss, dv_Ss = solve_rhs(rhs_Ss)
        dw_tot = dw_bg + dw_Sg + dw_Ss
        dv_tot = dv_bg + dv_Sg + dv_Ss

        # Also check residual of the linearized equation AND harmonic gauge defect eps_C0
        eps_C0 = self.harmonic_constraint_defect(w0, vg)
        lin_res = float(np.max(np.abs(E0 @ dv_tot + dw_tot * (dE0 @ vg) + (rhs_bg + rhs_Sg + rhs_Ss)))
                        / (np.max(np.abs(rhs_bg + rhs_Sg + rhs_Ss)) + 1e-30))
        return {
            'w0': complex(w0),
            'dw_total': complex(dw_tot),
            'dw_bg': complex(dw_bg),
            'dw_Sg': complex(dw_Sg),
            'dw_Ss': complex(dw_Ss),
            'eps_C0': eps_C0,
            'scalar_resp_res': s_res,
            'lin_eq_res': lin_res,
            'vg': vg, 'vs': vs, 'dv': dv_tot,
        }

    def build_unreduced_R1(self, w):
        """Exact unreduced linearized Einstein operator (-2 Sigma R_{mu nu}^(1) / (l_mu l_nu))."""
        return self._build_source_block(w, self.JR_g0, self.JR_g1, self.JR_g2, 'Sg')

    def compute_scalar_led_shift(self, w0, vs, gauge_rcond=1e-8, use_unreduced=True, check_irg=False, check_harmonic=False):
        """Compute exact O(zeta) coupled scalar-led frequency shift omega_s^(1)
        splitting cleanly into:
          - dw_test: background-metric shift Q_s^(1) (comparable to Husken 2604.02214!)
          - dw_coup: dynamical metric-scalar backreaction Q_g * v_g^(1)

        Uses the EXACT unreduced linearized Einstein equation -2 R^(1)[v_g^(1)] = -2 S_s[v_s]
        by default (zero harmonic-gauge Fredholm obstruction from h = g_{mu nu} phi_s in sGB!),
        with optional ingoing radiation gauge (h_{r mu}=0) and harmonic-gauge cross-checks.
        """
        Qs = self.build_Qs(w0)
        dQs = self.build_Qs(w0, deriv_w=True)
        dQs_z = self.build_dQs_dzeta(w0)
        Sg, Ss, Qg = self.build_coupling_blocks(w0)
        rhs_g = -(Ss @ vs)

        # Bordered Newton Jacobian for scalar operator
        pin = int(np.argmax(np.abs(vs)))
        J = Qs.copy()
        J[:, pin] = dQs @ vs
        sc_s = 1.0 / np.max(np.abs(J), axis=1)
        J *= sc_s[:, None]
        lu_s, piv_s = lu_factor(np.asfortranarray(J), overwrite_a=True, check_finite=False)

        def solve_rhs(rhs):
            z = lu_solve((lu_s, piv_s), -sc_s * rhs, check_finite=False)
            dw = complex(z[pin])
            dv = z.copy(); dv[pin] = 0.0
            return dw, dv

        dw_test, _ = solve_rhs(dQs_z @ vs)

        # Solve induced metric perturbation via exact unreduced -2 R^(1) vg1 = -2 Ss vs
        Rmat = self.build_unreduced_R1(w0) if use_unreduced else self.build_E0(w0)
        sc_r = 1.0 / (np.max(np.abs(Rmat), axis=1) + 1e-30)
        vg1, _, rank, sv = np.linalg.lstsq(Rmat * sc_r[:, None], sc_r * rhs_g, rcond=gauge_rcond)
        g_res = float(np.max(np.abs(Rmat @ vg1 - rhs_g)) / (np.max(np.abs(rhs_g)) + 1e-30))
        dw_coup, _ = solve_rhs(Qg @ vg1)

        out = {
            'w0': complex(w0),
            'dw_total': complex(dw_test + dw_coup),
            'dw_test': complex(dw_test),
            'dw_coup': complex(dw_coup),
            'grav_resp_res': g_res,
            'method': 'unreduced_R1' if use_unreduced else 'harmonic_E0',
            'rank': int(rank),
            'dim': int(Rmat.shape[1]),
            'vs': vs, 'vg1': vg1,
        }

        if check_irg:
            keep_irg = [c for c, (i, j, k) in enumerate(self.g_labels) if 1 not in (i, j)]
            idx_irg = (np.arange(self.nr)[:, None] * self.ng + np.array(keep_irg)[None, :]).ravel()
            R_irg = Rmat[:, idx_irg]
            x_irg, _, rk_irg, sv_irg = np.linalg.lstsq(R_irg * sc_r[:, None], sc_r * rhs_g, rcond=1e-10)
            vg_irg = np.zeros(self.nr * self.ng, dtype=complex)
            vg_irg[idx_irg] = x_irg
            dw_irg, _ = solve_rhs(Qg @ vg_irg)
            out['dw_coup_irg'] = complex(dw_irg)
            out['irg_res'] = float(np.max(np.abs(Rmat @ vg_irg - rhs_g)) / (np.max(np.abs(rhs_g)) + 1e-30))
            out['irg_smin_rel'] = float(sv_irg[-1] / (sv_irg[0] + 1e-30))

        if check_harmonic:
            E0 = self.build_E0(w0)
            sc_e = 1.0 / (np.max(np.abs(E0), axis=1) + 1e-30)
            vg_h, _, rk_h, sv_h = np.linalg.lstsq(E0 * sc_e[:, None], sc_e * rhs_g, rcond=gauge_rcond)
            dw_h, _ = solve_rhs(Qg @ vg_h)
            out['dw_coup_harm'] = complex(dw_h)
            out['harm_res'] = float(np.max(np.abs(E0 @ vg_h - rhs_g)) / (np.max(np.abs(rhs_g)) + 1e-30))
            out['harm_smin_rel'] = [float(x / (sv_h[0] + 1e-30)) for x in sv_h[-4:]]
            out['eps_C1_harm'] = self.harmonic_constraint_defect(w0, vg_h)

        return out


def run_validation_tests():
    import time
    t0 = time.time()
    print("=== Validation 1: dCS a=0 (compare exact Chung-Lam-Yunes 2025: -0.2461427 - 0.1255990j) ===")
    sd0 = bg.solve_scalar_bg(0.0, 'dCS', Nz=30, Nl=6)
    bd0 = bg.solve_metric_bg(sd0, Nz=30, Nl=6, fix_adm=True)
    for par, name in [(1, 'axial-led'), (0, 'polar-led')]:
        sol = CoupledQNMSolver(bd0, m=2, N=22, K=6, metric_par=par)
        w0, vg, res = sol.solve_kerr_grav(0.37367168 - 0.08896232j, ell=2)
        out = sol.compute_gravity_led_shift(w0, vg)
        print(f"  dCS a=0 {name}: w0={w0:.10f}, res={res:.2e}, eps_C0={out['eps_C0']:.2e}")
        print(f"    dw_total = {out['dw_total']:.8f}  (bg={out['dw_bg']:.6f}, Sg={out['dw_Sg']:.6f}, Ss={out['dw_Ss']:.6f})")

    print("\n=== Validation 2: sGB a=0 (axial & polar (2,2,0)) ===")
    ss0 = bg.solve_scalar_bg(0.0, 'sGB', Nz=32, Nl=6)
    bs0 = bg.solve_metric_bg(ss0, Nz=32, Nl=6, fix_adm=True)
    for par, name in [(1, 'axial-led'), (0, 'polar-led')]:
        sol = CoupledQNMSolver(bs0, m=2, N=24, K=6, metric_par=par)
        w0, vg, res = sol.solve_kerr_grav(0.37367168 - 0.08896232j, ell=2)
        out = sol.compute_gravity_led_shift(w0, vg)
        print(f"  sGB a=0 {name}: w0={w0:.10f}, res={res:.2e}, eps_C0={out['eps_C0']:.2e}")
        print(f"    dw_total = {out['dw_total']:.8f}  (bg={out['dw_bg']:.6f}, Sg={out['dw_Sg']:.6f}, Ss={out['dw_Ss']:.6f})")

    print("\n=== Validation 3: sGB & dCS a=0.5 (2,2,0) scalar-led vs Husken 2604.02214 ===")
    # Husken 2604.02214 CSV exact test-scalar shifts at a=0.5, (2,2,0):
    #   dCS: -0.041427369386 + ... (let's read full imag from CSV in test script)
    #   sGB: +0.201456077686 + ...
    for th in ['dCS', 'sGB']:
        s5 = bg.solve_scalar_bg(0.5, th, Nz=36, Nl=10)
        b5 = bg.solve_metric_bg(s5, Nz=36, Nl=10, fix_adm=True)
        # scalar-led l=m=2 is even -> metric_par=0 for sGB, 1 for dCS
        mpar = 0 if th == 'sGB' else 1
        sol = CoupledQNMSolver(b5, m=2, N=24, K=6, metric_par=mpar)
        w0s, vs, ress = sol.solve_kerr_scalar(0.58 - 0.09j, ell=2)
        outs = sol.compute_scalar_led_shift(w0s, vs)
        print(f"  {th} a=0.5 scalar (2,2,0): w0={w0s:.10f}, res={ress:.2e}, eps_C1={outs['eps_C1']:.2e}")
        print(f"    dw_test={outs['dw_test']:.10f}, dw_coup={outs['dw_coup']:.10f}, dw_tot={outs['dw_total']:.10f}")
    print(f"\nElapsed: {time.time() - t0:.2f}s")


if __name__ == '__main__':
    run_validation_tests()
